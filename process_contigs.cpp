#include "process_contigs.h"

#include <zlib.h>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "htslib/kseq.h"

KSEQ_INIT(gzFile, gzread)

namespace {

// Encode one uppercase DNA base into its 2-bit value.
bool EncodeBaseTo2Bit(char base, std::uint8_t& encoded_base) {
    switch (base) {
        case 'A':
            encoded_base = 0;
            return true;
        case 'C':
            encoded_base = 1;
            return true;
        case 'G':
            encoded_base = 2;
            return true;
        case 'T':
            encoded_base = 3;
            return true;
        default:
            return false;
    }
}

// Uppercase FASTA bases and treat standard IUPAC ambiguity codes as N.
// Leave other characters unchanged so AppendContig still rejects invalid input.
std::string NormalizeFastaSequence(const char* sequence, std::size_t length) {
    std::string normalized;
    normalized.resize(length);
    for (std::size_t i = 0; i < length; ++i) {
        const char base = static_cast<char>(std::toupper(static_cast<unsigned char>(sequence[i])));
        switch (base) {
            case 'R': case 'Y': case 'S': case 'W': case 'K':
            case 'M': case 'B': case 'D': case 'H': case 'V':
                normalized[i] = 'N';
                break;
            default:
                normalized[i] = base;
                break;
        }
    }
    return normalized;
}

// Store one input FASTA sequence as one contig and record all contiguous N regions.
bool AppendContig(
    const std::string& contig_name,
    const std::string& normalized_sequence,
    FastaSummary& summary,
    std::string& error_message) {
    if (normalized_sequence.empty()) {
        return true;
    }

    ContigInfo contig;
    contig.name = contig_name;
    contig.length = static_cast<std::int64_t>(normalized_sequence.size());

    std::string packable_sequence = normalized_sequence;
    std::size_t pos = 0;
    while (pos < packable_sequence.size()) {
        const char base = packable_sequence[pos];
        if (base == 'N') {
            const std::size_t region_start = pos;
            while (pos < packable_sequence.size() && packable_sequence[pos] == 'N') {
                packable_sequence[pos] = 'A';
                ++pos;
            }
            NRegion region;
            region.start = static_cast<std::int64_t>(region_start);
            region.end = static_cast<std::int64_t>(pos);
            contig.n_regions.push_back(region);
            summary.total_n_bases += region.end - region.start;
            ++summary.total_n_regions;
            continue;
        }
        if (base != 'A' && base != 'C' && base != 'G' && base != 'T') {
            error_message =
                "contig " + contig_name +
                " contains unsupported base '" + std::string(1, base) +
                "' at zero-based position " + std::to_string(pos);
            return false;
        }
        ++pos;
    }

    if (!PackSequenceTo2Bit(packable_sequence, contig.packed_sequence, error_message)) {
        return false;
    }

    summary.total_bases += contig.length;
    summary.contigs.push_back(std::move(contig));
    return true;
}

DensePerBaseSupport MakeZeroDensePerBaseSupport() {
    return DensePerBaseSupport{};
}

}  // namespace

// Read the FASTA file and retain every input sequence as one contig.
bool ReadFastaSummary(const std::string& fasta_path, FastaSummary& summary, std::string& error_message) {
    gzFile fasta_file = gzopen(fasta_path.c_str(), "r");
    if (fasta_file == nullptr) {
        error_message = "failed to open FASTA: " + fasta_path;
        return false;
    }

    summary = FastaSummary{};
    kseq_t* seq_reader = kseq_init(fasta_file);
    int read_result = 0;
    while ((read_result = kseq_read(seq_reader)) >= 0) {
        ++summary.input_sequence_count;
        if (!AppendContig(
                seq_reader->name.s,
                NormalizeFastaSequence(seq_reader->seq.s, seq_reader->seq.l),
                summary,
                error_message)) {
            kseq_destroy(seq_reader);
            gzclose(fasta_file);
            return false;
        }
    }

    kseq_destroy(seq_reader);
    gzclose(fasta_file);

    if (read_result < -1) {
        error_message = "failed while reading FASTA: " + fasta_path;
        return false;
    }
    if (summary.input_sequence_count == 0) {
        error_message = "no sequences found in FASTA: " + fasta_path;
        return false;
    }
    if (summary.contigs.empty()) {
        error_message = "FASTA contains no non-empty contig sequence: " + fasta_path;
        return false;
    }

    error_message.clear();
    return true;
}

// Write contiguous N regions as BED3: contig, zero-based start, exclusive end.
bool WriteNRegionsBed(
    const FastaSummary& summary,
    const std::string& output_path,
    std::string& error_message) {
    std::ofstream out(output_path.c_str());
    if (!out) {
        error_message = "failed to open N-region BED for writing: " + output_path;
        return false;
    }

    for (std::size_t contig_i = 0; contig_i < summary.contigs.size(); ++contig_i) {
        const ContigInfo& contig = summary.contigs[contig_i];
        for (std::size_t region_i = 0; region_i < contig.n_regions.size(); ++region_i) {
            const NRegion& region = contig.n_regions[region_i];
            out << contig.name << '\t' << region.start << '\t' << region.end << '\n';
        }
    }
    if (!out.good()) {
        error_message = "failed while writing N-region BED: " + output_path;
        return false;
    }

    error_message.clear();
    return true;
}

// Allocate one per-base support track for each stored contig.
void InitializePerBaseSupportTable(const FastaSummary& fasta_summary, PerBaseSupportTable& support_table) {
    ClearPerBaseSupportTable(support_table);
    support_table.tracks.reserve(fasta_summary.contigs.size());

    for (const ContigInfo& contig : fasta_summary.contigs) {
        ContigSupportTrack track;
        track.contig_name = contig.name;
        track.contig_length = contig.length;
        track.n_regions = contig.n_regions;
        track.dense_per_base.resize(static_cast<std::size_t>(contig.length));
        track.mismatch_observations.clear();
        track.normalized_insertions.clear();
        track.normalized_deletions.clear();
        track.deletion_prefix_max_end.clear();
        track.normalized_clips.clear();
    track.alignment_clip_pairs.clear();
        track.matched_intervals.clear();
        track.insertion_sequence_pool.clear();

        const std::size_t track_index = support_table.tracks.size();
        support_table.contig_name_to_index[track.contig_name] = track_index;
        support_table.tracks.push_back(std::move(track));
    }
}

// Clear all support tracks and contig-name indices.
void ClearPerBaseSupportTable(PerBaseSupportTable& support_table) {
    support_table.tracks.clear();
    support_table.mapq0_evidence_tracks.clear();
    support_table.contig_name_to_index.clear();
    support_table.read_names_by_id.clear();
    support_table.read_name_to_id.clear();
}

// Reset every allocated per-base support track to zero counts.
void ResetPerBaseSupportTable(PerBaseSupportTable& support_table) {
    for (ContigSupportTrack& track : support_table.tracks) {
        ResetContigSupportTrack(track);
    }
    for (ContigSupportTrack& track : support_table.mapq0_evidence_tracks) {
        ResetContigSupportTrack(track);
    }
}

// Reset one support track in place without releasing its storage.
void ResetContigSupportTrack(ContigSupportTrack& track) {
    std::fill(track.dense_per_base.begin(), track.dense_per_base.end(), MakeZeroDensePerBaseSupport());
    std::fill(track.secondary_coverage.begin(), track.secondary_coverage.end(), 0);
    std::fill(track.mapq0_coverage.begin(), track.mapq0_coverage.end(), 0);
    std::fill(track.mapq0_primary_coverage.begin(), track.mapq0_primary_coverage.end(), 0);
    track.mismatch_observations.clear();
    track.normalized_insertions.clear();
    track.normalized_deletions.clear();
    track.deletion_prefix_max_end.clear();
    track.normalized_clips.clear();
    track.alignment_clip_pairs.clear();
    track.matched_intervals.clear();
    track.alignment_reference_paths.clear();
    track.alignment_reference_blocks.clear();
    track.insertion_sequence_pool.clear();
}

bool GetOrCreateReadId(
    PerBaseSupportTable& support_table,
    const std::string& read_name,
    ReadId& read_id,
    std::string& error_message) {
    const std::unordered_map<std::string, ReadId>::const_iterator existing =
        support_table.read_name_to_id.find(read_name);
    if (existing != support_table.read_name_to_id.end()) {
        read_id = existing->second;
        return true;
    }
    if (support_table.read_names_by_id.size() >=
        static_cast<std::size_t>(std::numeric_limits<ReadId>::max())) {
        error_message = "too many unique BAM read names for 32-bit read IDs";
        return false;
    }

    read_id = static_cast<ReadId>(support_table.read_names_by_id.size());
    support_table.read_names_by_id.push_back(read_name);
    support_table.read_name_to_id.emplace(read_name, read_id);
    return true;
}

const std::string* FindReadName(
    const PerBaseSupportTable& support_table,
    ReadId read_id) {
    const std::size_t index = static_cast<std::size_t>(read_id);
    if (index >= support_table.read_names_by_id.size()) {
        return nullptr;
    }
    return &support_table.read_names_by_id[index];
}

// Find a mutable support track by contig name.
ContigSupportTrack* FindContigSupportTrack(PerBaseSupportTable& support_table, const std::string& contig_name) {
    const auto iter = support_table.contig_name_to_index.find(contig_name);
    if (iter == support_table.contig_name_to_index.end()) {
        return nullptr;
    }
    return &support_table.tracks[iter->second];
}

// Find a read-only support track by contig name.
const ContigSupportTrack* FindContigSupportTrack(const PerBaseSupportTable& support_table, const std::string& contig_name) {
    const auto iter = support_table.contig_name_to_index.find(contig_name);
    if (iter == support_table.contig_name_to_index.end()) {
        return nullptr;
    }
    return &support_table.tracks[iter->second];
}

// Return mutable dense per-base support for one zero-based contig position.
DensePerBaseSupport* GetDensePerBaseSupport(ContigSupportTrack& track, std::size_t zero_based_pos) {
    if (zero_based_pos >= track.dense_per_base.size()) {
        return nullptr;
    }
    return &track.dense_per_base[zero_based_pos];
}

// Return read-only dense per-base support for one zero-based contig position.
const DensePerBaseSupport* GetDensePerBaseSupport(const ContigSupportTrack& track, std::size_t zero_based_pos) {
    if (zero_based_pos >= track.dense_per_base.size()) {
        return nullptr;
    }
    return &track.dense_per_base[zero_based_pos];
}

// Look up mutable dense per-base support by contig name and zero-based position.
DensePerBaseSupport* GetDensePerBaseSupport(
    PerBaseSupportTable& support_table,
    const std::string& contig_name,
    std::size_t zero_based_pos) {
    ContigSupportTrack* track = FindContigSupportTrack(support_table, contig_name);
    if (track == nullptr) {
        return nullptr;
    }
    return GetDensePerBaseSupport(*track, zero_based_pos);
}

// Look up read-only dense per-base support by contig name and zero-based position.
const DensePerBaseSupport* GetDensePerBaseSupport(
    const PerBaseSupportTable& support_table,
    const std::string& contig_name,
    std::size_t zero_based_pos) {
    const ContigSupportTrack* track = FindContigSupportTrack(support_table, contig_name);
    if (track == nullptr) {
        return nullptr;
    }
    return GetDensePerBaseSupport(*track, zero_based_pos);
}

// Count all allocated per-base support slots across contigs.
std::uint64_t CountAllocatedPositions(const PerBaseSupportTable& support_table) {
    std::uint64_t total_positions = 0;
    for (const ContigSupportTrack& track : support_table.tracks) {
        total_positions += static_cast<std::uint64_t>(track.dense_per_base.size());
    }
    return total_positions;
}

// Pack an A/C/G/T sequence into 2-bit storage.
bool PackSequenceTo2Bit(
    const std::string& sequence,
    std::vector<std::uint8_t>& packed_sequence,
    std::string& error_message) {
    packed_sequence.assign((sequence.size() + 3) / 4, 0);

    for (std::size_t i = 0; i < sequence.size(); ++i) {
        std::uint8_t encoded_base = 0;
        if (!EncodeBaseTo2Bit(sequence[i], encoded_base)) {
            error_message = "sequence contains non-ACGT base that cannot be packed into 2-bit storage";
            packed_sequence.clear();
            return false;
        }

        const std::size_t byte_index = i / 4;
        const std::size_t bit_offset = (i % 4) * 2;
        packed_sequence[byte_index] |= static_cast<std::uint8_t>(encoded_base << bit_offset);
    }

    error_message.clear();
    return true;
}

// Decode one base from a 2-bit packed sequence at a zero-based position.
char DecodeBaseFrom2Bit(
    const std::vector<std::uint8_t>& packed_sequence,
    std::size_t zero_based_pos) {
    if (packed_sequence.empty()) {
        return 'N';
    }

    const std::size_t byte_index = zero_based_pos / 4;
    const std::size_t bit_offset = (zero_based_pos % 4) * 2;
    const std::uint8_t encoded_base =
        static_cast<std::uint8_t>((packed_sequence[byte_index] >> bit_offset) & 0x3);

    switch (encoded_base) {
        case 0:
            return 'A';
        case 1:
            return 'C';
        case 2:
            return 'G';
        case 3:
            return 'T';
        default:
            return 'N';
    }
}

// Decode a full 2-bit packed sequence back into a string.
std::string DecodeSequenceFrom2Bit(
    const std::vector<std::uint8_t>& packed_sequence,
    std::int64_t sequence_length) {
    std::string sequence;
    if (sequence_length <= 0) {
        return sequence;
    }

    sequence.resize(static_cast<std::size_t>(sequence_length));
    for (std::size_t i = 0; i < static_cast<std::size_t>(sequence_length); ++i) {
        sequence[i] = DecodeBaseFrom2Bit(packed_sequence, i);
    }
    return sequence;
}
