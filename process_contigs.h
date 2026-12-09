#ifndef XGAPFILL_PROCESS_CONTIGS_H
#define XGAPFILL_PROCESS_CONTIGS_H

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

struct NRegion {
    std::int64_t start = 0; // zero-based, inclusive
    std::int64_t end = 0;   // zero-based, exclusive
};

struct ContigInfo {
    std::string name;
    std::vector<std::uint8_t> packed_sequence;
    std::int64_t length = 0;
    std::vector<NRegion> n_regions;
};

struct FastaSummary {
    std::vector<ContigInfo> contigs;
    std::int64_t input_sequence_count = 0;
    std::int64_t total_bases = 0;
    std::int64_t total_n_bases = 0;
    std::int64_t total_n_regions = 0;
};

struct DensePerBaseSupport {
    std::uint16_t span_cov = 0;
};

using ReadId = std::uint32_t;

constexpr std::uint32_t kClipBoundaryTolerance = 10;
constexpr std::uint32_t kInsertionBoundaryTolerance = 10;
constexpr std::uint32_t kDeletionBoundaryTolerance = 10;
constexpr std::uint32_t kInsertionSiteTolerance = 5;
constexpr std::uint32_t kDeletionSiteTolerance = 5;

struct MismatchObservation {
    std::uint32_t position = 0;
    char observed_base = 'N';
    ReadId read_id = 0;
};

struct NormalizedInsertionEvent {
    std::uint32_t boundary = 0;        // zero-based reference boundary
    std::uint32_t sequence_offset = 0; // offset in insertion_sequence_pool
    std::uint32_t sequence_length = 0;
    ReadId read_id = 0;
};

struct NormalizedDeletionEvent {
    std::uint32_t start = 0; // zero-based, inclusive
    std::uint32_t end = 0;   // zero-based, exclusive
    ReadId read_id = 0;
};

enum class ClipSide : std::uint8_t { kAlignmentStart, kAlignmentEnd };

struct NormalizedClipEvent {
    std::string sequence; // Optional soft clip, in BAM/reference orientation.
    std::uint32_t boundary = 0; // zero-based reference boundary
    std::uint32_t soft_length = 0;
    std::uint32_t hard_length = 0;
    ReadId read_id = 0;
    ClipSide side = ClipSide::kAlignmentStart;
    std::int64_t query_start = 0; // forward read coordinates, inclusive
    std::int64_t query_end = 0;   // forward read coordinates, exclusive
    bool reverse = false;
};

struct ReadMatchInterval {
    std::uint32_t start = 0; // zero-based, inclusive
    std::uint32_t end = 0;   // zero-based, exclusive
    ReadId read_id = 0;
};

struct ReferenceMatchBlock {
    std::uint32_t start = 0, end = 0;
};

// One M/=/X/I/D path from one alignment; N/clipping delimit separate paths.
struct AlignmentReferencePath {
    std::uint32_t start = 0, end = 0;
    ReadId read_id = 0;
    std::size_t block_offset = 0, block_count = 0;
    bool clipped_start = false, clipped_end = false;
    // Internal path breaks (e.g. N) cannot be used as natural read ends.
    bool natural_start = true, natural_end = true;
};

// Immutable paired endpoints from ONE accepted BAM alignment (audit only).
struct AlignmentClipPair {
    ReadId read_id = 0;
    std::uint32_t start = 0, end = 0;
    std::uint32_t left_soft = 0, left_hard = 0, right_soft = 0, right_hard = 0;
    bool reverse = false;
};

struct ContigSupportTrack {
    bool collect_clip_sequences = false;
    std::string contig_name;
    std::int64_t contig_length = 0;
    std::vector<NRegion> n_regions;
    std::vector<DensePerBaseSupport> dense_per_base;
    std::vector<std::uint16_t> mapq0_coverage;
    // MAPQ=0 primary M/=/X coverage, used only for dataset depth estimation.
    std::vector<std::uint16_t> mapq0_primary_coverage;
    std::vector<std::uint16_t> secondary_coverage;
    std::vector<MismatchObservation> mismatch_observations;
    std::vector<NormalizedInsertionEvent> normalized_insertions;
    std::vector<NormalizedDeletionEvent> normalized_deletions;
    std::vector<std::uint32_t> deletion_prefix_max_end;
    std::vector<NormalizedClipEvent> normalized_clips;
    std::vector<AlignmentClipPair> alignment_clip_pairs;
    std::vector<ReadMatchInterval> matched_intervals;
    std::vector<AlignmentReferencePath> alignment_reference_paths;
    std::vector<ReferenceMatchBlock> alignment_reference_blocks;
    std::vector<char> insertion_sequence_pool;
};

// Owns the per-base support arrays for all contigs so BAM events can be
// accumulated directly during a single scan without storing per-read summaries.
struct PerBaseSupportTable {
    std::vector<ContigSupportTrack> tracks;
    // Same sparse evidence representation and shared ReadId namespace as tracks.
    // Only populated for haplotype-resolved mode; no duplicate dense arrays.
    // MAPQ=0 coverage remains in tracks[i].mapq0_coverage.
    std::vector<ContigSupportTrack> mapq0_evidence_tracks;
    std::unordered_map<std::string, std::size_t> contig_name_to_index;
    std::vector<std::string> read_names_by_id;
    std::unordered_map<std::string, ReadId> read_name_to_id;
};

// Read the input FASTA while retaining every input sequence as one contig.
bool ReadFastaSummary(const std::string& fasta_path, FastaSummary& summary, std::string& error_message);
// Write all contiguous N regions in BED3 format.
bool WriteNRegionsBed(
    const FastaSummary& summary,
    const std::string& output_path,
    std::string& error_message);

// Allocate one per-base support track for each stored contig.
void InitializePerBaseSupportTable(const FastaSummary& fasta_summary, PerBaseSupportTable& support_table);
// Release all contig support tracks and name indices.
void ClearPerBaseSupportTable(PerBaseSupportTable& support_table);
// Reset all per-base support counters while keeping allocated storage.
void ResetPerBaseSupportTable(PerBaseSupportTable& support_table);
// Reset one contig support track to zero counts.
void ResetContigSupportTrack(ContigSupportTrack& track);
// Return a stable integer ID for one BAM query name.
bool GetOrCreateReadId(
    PerBaseSupportTable& support_table,
    const std::string& read_name,
    ReadId& read_id,
    std::string& error_message);
// Resolve one integer read ID back to its BAM query name.
const std::string* FindReadName(
    const PerBaseSupportTable& support_table,
    ReadId read_id);
// Find a mutable contig support track by contig name.
ContigSupportTrack* FindContigSupportTrack(PerBaseSupportTable& support_table, const std::string& contig_name);
// Find a read-only contig support track by contig name.
const ContigSupportTrack* FindContigSupportTrack(const PerBaseSupportTable& support_table, const std::string& contig_name);
// Get mutable dense per-base support at a zero-based contig position.
DensePerBaseSupport* GetDensePerBaseSupport(ContigSupportTrack& track, std::size_t zero_based_pos);
// Get read-only dense per-base support at a zero-based contig position.
const DensePerBaseSupport* GetDensePerBaseSupport(const ContigSupportTrack& track, std::size_t zero_based_pos);
// Get mutable dense per-base support by contig name and zero-based position.
DensePerBaseSupport* GetDensePerBaseSupport(
    PerBaseSupportTable& support_table,
    const std::string& contig_name,
    std::size_t zero_based_pos);
// Get read-only dense per-base support by contig name and zero-based position.
const DensePerBaseSupport* GetDensePerBaseSupport(
    const PerBaseSupportTable& support_table,
    const std::string& contig_name,
    std::size_t zero_based_pos);
// Count total allocated per-base positions across all contigs.
std::uint64_t CountAllocatedPositions(const PerBaseSupportTable& support_table);

// Pack an A/C/G/T sequence into 2-bit storage.
bool PackSequenceTo2Bit(
    const std::string& sequence,
    std::vector<std::uint8_t>& packed_sequence,
    std::string& error_message);
// Decode one base from a 2-bit packed sequence at a zero-based position.
char DecodeBaseFrom2Bit(
    const std::vector<std::uint8_t>& packed_sequence,
    std::size_t zero_based_pos);
// Decode a full 2-bit packed sequence back into a string.
std::string DecodeSequenceFrom2Bit(
    const std::vector<std::uint8_t>& packed_sequence,
    std::int64_t sequence_length);

#endif
