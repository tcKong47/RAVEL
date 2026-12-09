#include "process_bam.h"
#include "deletion_overlap.h"
#include "kthread.h"
#include "ktime.h"
#include "alignment_reference.h"

#include <htslib/sam.h>

#include <algorithm>
#include <cstddef>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#if defined(__SSE2__)
#include <emmintrin.h>
#endif

namespace {

inline void SaturatingIncrementU16(std::uint16_t& value) {
    if (value != std::numeric_limits<std::uint16_t>::max()) {
        ++value;
    }
}

bool HasExplicitEqXInCigar(const bam1_t* record);
bool AdvanceOneMdReferencePosition(
    const bam1_t* record,
    std::uint32_t& cigar_index,
    std::int64_t& cigar_offset,
    std::int64_t& ref_pos,
    std::int64_t& query_pos,
    char* observed_base);
bool AdvanceMdReferencePositions(
    const bam1_t* record,
    std::int64_t count,
    std::uint32_t& cigar_index,
    std::int64_t& cigar_offset,
    std::int64_t& ref_pos,
    std::int64_t& query_pos);
ReadAlignmentCategory GetReadAlignmentCategory(const bam1_t* record);
int GetEffectiveAlignmentLengthFromCigar(const bam1_t* record);
int GetQueryAlignedBasesFromCigar(const bam1_t* record);
std::int64_t GetFullQuerySpanFromCigar(const bam1_t* record);
void GetQueryAlignedIntervalFromCigar(const bam1_t* record, std::int64_t& query_start, std::int64_t& query_end);
bool PassesDivergenceAlignmentFilters(const bam1_t* record, int effective_aln_length, const EvidenceExtractionConfig& config);
bool PassesPerBaseSupportAlignmentFilters(const bam1_t* record, int effective_aln_length, const EvidenceExtractionConfig& config);
int GetSubstitutionCount(const bam1_t* record, std::string& error_message);
void CountIndelBasesFromCigar(const bam1_t* record, std::int64_t& insertion_bases, std::int64_t& deletion_bases);
std::int64_t GetReferenceSpanFromCigar(const bam1_t* record);
bool AccumulateAlignmentEventsOnResolvedTrack(
    const bam1_t* record,
    ContigSupportTrack& track,
    std::int64_t ref_offset,
    ReadId read_id,
    std::string& error_message);
void AccumulateMatchedCoverage(std::vector<std::uint16_t>& depth, std::size_t track_length,
                               std::int64_t ref_pos, const std::uint32_t* cigar,
                               std::size_t n_cigar);

struct BamRecordBatch {
    std::vector<bam1_t*> records;
};

struct SupportRecordTask {
    bam1_t* record = NULL;
    std::int64_t ref_offset = 0;
    ReadId read_id = 0;
    bool mapq0_coverage_only = false;
    bool collect_mapq0_read_evidence = false;
};

struct TrackProjection {
    int track_index = -1;
    std::int64_t reference_start = 0;
    std::int64_t reference_end = -1;
    std::int64_t ref_offset = 0;
};

struct BamProcessedBatch {
    BamRecordBatch* source_batch = NULL;
    BamSummary summary;
    std::vector<ReadAlignmentDivergence> divergence_alignments;
    std::vector<std::vector<SupportRecordTask> > support_records_by_track;
    std::int64_t total_records = 0;
    std::int64_t passed_support_records = 0;
};

constexpr std::uint64_t kCigarTimingSampleStride = 1024;

struct SampledCigarTiming {
    std::uint64_t calls = 0, bases = 0, samples = 0, sampled_bases = 0;
    double sampled_seconds = 0.0;
    double EstimatedSeconds() const {
        return samples == 0 ? 0.0 : sampled_seconds *
            static_cast<double>(calls) / static_cast<double>(samples);
    }
    void Merge(const SampledCigarTiming& other) {
        calls += other.calls;
        bases += other.bases;
        samples += other.samples;
        sampled_bases += other.sampled_bases;
        sampled_seconds += other.sampled_seconds;
    }
};

struct AlignmentEventTiming {
    double clip_seconds = 0.0;
    double cigar_range_seconds = 0.0;
    double mismatch_seconds = 0.0;
    SampledCigarTiming match_ranges, insertion_events, deletion_events;
    double match_interval_sample_seconds = 0.0, coverage_sample_seconds = 0.0;
    double insertion_decode_sample_seconds = 0.0, insertion_store_sample_seconds = 0.0;
    void Merge(const AlignmentEventTiming& other) {
        clip_seconds += other.clip_seconds;
        cigar_range_seconds += other.cigar_range_seconds;
        mismatch_seconds += other.mismatch_seconds;
        match_ranges.Merge(other.match_ranges);
        insertion_events.Merge(other.insertion_events);
        deletion_events.Merge(other.deletion_events);
        match_interval_sample_seconds += other.match_interval_sample_seconds;
        coverage_sample_seconds += other.coverage_sample_seconds;
        insertion_decode_sample_seconds += other.insertion_decode_sample_seconds;
        insertion_store_sample_seconds += other.insertion_store_sample_seconds;
    }
};

thread_local AlignmentEventTiming g_alignment_event_timing;

bool SampleCigarCall(SampledCigarTiming& timing, std::uint64_t bases) {
    timing.bases += bases;
    const bool sampled = timing.calls++ % kCigarTimingSampleStride == 0;
    if (sampled) {
        ++timing.samples;
        timing.sampled_bases += bases;
    }
    return sampled;
}

// Counts must span the whole BAM, including other contigs and short alignments.
struct SecondaryReadState {
    bool seen_primary = false;
    bool seen_secondary = false;
    bool excluded = false;
};
struct PendingSecondary {
    std::string name;
    int tid;
    std::int64_t start;
    std::vector<std::uint32_t> cigar;
};

struct BamPipelineShared {
    samFile* bam_file = NULL;
    sam_hdr_t* header = NULL;
    EvidenceExtractionConfig config;
    std::unordered_map<std::string, SecondaryReadState> secondary_read_states;
    std::vector<PendingSecondary> pending_secondaries;
    BamSummary* global_summary = NULL;
    DivergenceProfile* global_divergence = NULL;
    PerBaseSupportTable* global_support_table = NULL;
    std::string* error_message = NULL;
    std::int64_t* total_records = NULL;
    std::int64_t* passed_support_records = NULL;
    std::vector<std::vector<TrackProjection> > tid_to_track_projections;
    int batch_size = 1000;
    bool failed = false;
    double step0_seconds = 0.0;
    double step0_alloc_seconds = 0.0;
    double step0_read_seconds = 0.0;
    std::uint64_t step0_alloc_calls = 0;
    std::uint64_t step0_read_calls = 0;
    double step1_seconds = 0.0;
    double step2_seconds = 0.0;
    double step2_pre_kt_for_seconds = 0.0;
    double step2_kt_for_seconds = 0.0;
    std::int64_t step0_batches = 0;
    std::int64_t step1_batches = 0;
    std::int64_t step2_batches = 0;
    AlignmentEventTiming alignment_timing;
};

void ObserveSecondaryEligibility(BamPipelineShared& shared, const bam1_t* record) {
    const int flags = record->core.flag;
    const bool secondary = (flags & BAM_FSECONDARY) != 0;
    if (!secondary && (flags & (BAM_FSUPPLEMENTARY | BAM_FUNMAP))) return;
    const char* name = bam_get_qname(record);
    SecondaryReadState& state = shared.secondary_read_states[name];
    bool& seen = secondary ? state.seen_secondary : state.seen_primary;
    state.excluded |= seen || record->core.qual != 0 || (flags & BAM_FUNMAP);
    seen = true;
    if (!secondary || state.excluded ||
        GetEffectiveAlignmentLengthFromCigar(record) < shared.config.min_aln_len_strict) return;
    const auto* cigar = bam_get_cigar(record);
    shared.pending_secondaries.push_back({name, record->core.tid, record->core.pos,
        std::vector<std::uint32_t>(cigar, cigar + record->core.n_cigar)});
}

void FinalizeSecondaryCoverage(BamPipelineShared& shared) {
    for (const auto& alignment : shared.pending_secondaries) {
        const auto& state = shared.secondary_read_states.at(alignment.name);
        if (state.excluded || !state.seen_primary || alignment.tid < 0 ||
            static_cast<std::size_t>(alignment.tid) >= shared.tid_to_track_projections.size()) continue;
        for (const auto& projection : shared.tid_to_track_projections[alignment.tid]) {
            auto& track = shared.global_support_table->tracks[projection.track_index];
            AccumulateMatchedCoverage(track.secondary_coverage, track.dense_per_base.size(),
                alignment.start - projection.ref_offset, alignment.cigar.data(), alignment.cigar.size());
        }
    }
    shared.secondary_read_states.clear();
    shared.pending_secondaries.clear();
}

void DestroyBamRecordBatch(BamRecordBatch* batch) {
    if (batch == NULL) return;
    for (std::size_t i = 0; i < batch->records.size(); ++i) {
        if (batch->records[i] != NULL) bam_destroy1(batch->records[i]);
    }
    delete batch;
}

void DestroyBamProcessedBatch(BamProcessedBatch* batch) {
    if (batch == NULL) return;
    std::unordered_set<bam1_t*> destroyed_records;
    for (std::size_t track_i = 0; track_i < batch->support_records_by_track.size(); ++track_i) {
        for (std::size_t task_i = 0; task_i < batch->support_records_by_track[track_i].size(); ++task_i) {
            bam1_t* record = batch->support_records_by_track[track_i][task_i].record;
            if (record != NULL && destroyed_records.insert(record).second) {
                bam_destroy1(record);
            }
        }
    }
    if (batch->source_batch != NULL) {
        for (std::size_t i = 0; i < batch->source_batch->records.size(); ++i) {
            bam1_t* record = batch->source_batch->records[i];
            if (record != NULL && destroyed_records.insert(record).second) {
                bam_destroy1(record);
            }
        }
        delete batch->source_batch;
        batch->source_batch = NULL;
    }
    delete batch;
}

void MergeBamSummary(const BamSummary& local, BamSummary& global) {
    global.total_records += local.total_records;
    global.mapped_records += local.mapped_records;
    global.unmapped_records += local.unmapped_records;
    global.primary_records += local.primary_records;
    global.supplementary_records += local.supplementary_records;
    global.secondary_records += local.secondary_records;
    global.mapq0_primary_records += local.mapq0_primary_records;
    global.mapq0_supplementary_records += local.mapq0_supplementary_records;
    global.total_read_bases_sum += local.total_read_bases_sum;
}

void CollectDivergenceAlignmentFromRecord(const bam1_t* record, std::vector<ReadAlignmentDivergence>& out) {
    const int query_aligned_bases = GetQueryAlignedBasesFromCigar(record);
    std::int64_t query_start = 0;
    std::int64_t query_end = 0;
    GetQueryAlignedIntervalFromCigar(record, query_start, query_end);
    std::string substitution_error_message;
    const int substitution_count = GetSubstitutionCount(record, substitution_error_message);
    if (query_aligned_bases > 0 && substitution_count >= 0) {
        std::int64_t insertion_bases = 0;
        std::int64_t deletion_bases = 0;
        CountIndelBasesFromCigar(record, insertion_bases, deletion_bases);
        ReadAlignmentDivergence divergence_record;
        divergence_record.read_name = bam_get_qname(record);
        divergence_record.query_start = query_start;
        divergence_record.query_end = query_end;
        divergence_record.substitution_rate = static_cast<double>(substitution_count) / static_cast<double>(query_aligned_bases);
        divergence_record.insertion_bases = insertion_bases;
        divergence_record.deletion_bases = deletion_bases;
        divergence_record.indel_bases = insertion_bases + deletion_bases;
        divergence_record.indel_rate = static_cast<double>(divergence_record.indel_bases) / static_cast<double>(query_aligned_bases);
        divergence_record.edit_rate = static_cast<double>(substitution_count + divergence_record.indel_bases) / static_cast<double>(query_aligned_bases);
        divergence_record.alignment_category = GetReadAlignmentCategory(record);
        divergence_record.query_length = GetFullQuerySpanFromCigar(record);
        out.push_back(divergence_record);
    }
}

bool ProcessBamRecordIntoBatchResult(
    bam1_t* record,
    const std::vector<std::vector<TrackProjection> >& tid_to_track_projections,
    const EvidenceExtractionConfig& config,
    PerBaseSupportTable& support_table,
    BamProcessedBatch& result,
    bool& retained_for_support_task,
    std::string& error_message) {
    ++result.summary.total_records;
    if ((record->core.flag & BAM_FUNMAP) != 0) ++result.summary.unmapped_records;
    else ++result.summary.mapped_records;
    if ((record->core.flag & BAM_FSECONDARY) != 0) ++result.summary.secondary_records;
    else if ((record->core.flag & BAM_FSUPPLEMENTARY) != 0) ++result.summary.supplementary_records;
    else if ((record->core.flag & BAM_FUNMAP) == 0) ++result.summary.primary_records;
    const bool primary_mapped_record = (record->core.flag & BAM_FUNMAP) == 0 &&
                                      (record->core.flag & BAM_FSECONDARY) == 0 &&
                                      (record->core.flag & BAM_FSUPPLEMENTARY) == 0;
    if (primary_mapped_record) {
        const std::int64_t read_bases = GetFullQuerySpanFromCigar(record);
        if (read_bases > 0) {
            result.summary.total_read_bases_sum += static_cast<std::uint64_t>(read_bases);
        }
    }
    ++result.total_records;

    const int effective_aln_length = GetEffectiveAlignmentLengthFromCigar(record);
    const bool pass_divergence_filters = PassesDivergenceAlignmentFilters(record, effective_aln_length, config);
    const bool pass_per_base_support_filters = PassesPerBaseSupportAlignmentFilters(record, effective_aln_length, config);
    const bool mapq0_coverage_only =
        (record->core.flag & (BAM_FUNMAP | BAM_FSECONDARY)) == 0 &&
        record->core.qual == 0 && effective_aln_length >= config.min_aln_len_strict;
    const bool collect_mapq0_read_evidence = mapq0_coverage_only &&
        config.collect_mapq0_read_evidence &&
        (config.use_supplementary_alignment || !(record->core.flag & BAM_FSUPPLEMENTARY));

    if (pass_divergence_filters) {
        CollectDivergenceAlignmentFromRecord(record, result.divergence_alignments);
    }
    const int tid = record->core.tid;
    const std::vector<TrackProjection>* candidate_track_projections = NULL;
    if (tid >= 0 && tid < static_cast<int>(tid_to_track_projections.size())) {
        candidate_track_projections = &tid_to_track_projections[static_cast<std::size_t>(tid)];
    }
    const std::int64_t record_ref_start = record->core.pos;
    const std::int64_t record_ref_span = GetReferenceSpanFromCigar(record);
    const std::int64_t record_ref_end = record_ref_start + std::max<std::int64_t>(record_ref_span, 0);

    retained_for_support_task = false;
    bool read_id_assigned = false;
    ReadId read_id = 0;
    if (pass_per_base_support_filters || mapq0_coverage_only) {
        if (pass_per_base_support_filters) ++result.passed_support_records;
        if (candidate_track_projections != NULL) {
            for (std::size_t i = 0; i < candidate_track_projections->size(); ++i) {
                const TrackProjection& projection = (*candidate_track_projections)[i];
                const int track_idx = projection.track_index;
                if (track_idx < 0 ||
                    static_cast<std::size_t>(track_idx) >= result.support_records_by_track.size() ||
                    static_cast<std::size_t>(track_idx) >= support_table.tracks.size()) {
                    continue;
                }
                if (record_ref_span <= 0 ||
                    record_ref_end <= projection.reference_start ||
                    record_ref_start >= projection.reference_end) {
                    continue;
                }
                if ((pass_per_base_support_filters || collect_mapq0_read_evidence) && !read_id_assigned) {
                    if (!GetOrCreateReadId(
                            support_table,
                            bam_get_qname(record),
                            read_id,
                            error_message)) {
                        return false;
                    }
                    read_id_assigned = true;
                }
                SupportRecordTask task;
                task.record = record;
                task.ref_offset = projection.ref_offset;
                task.read_id = read_id;
                task.mapq0_coverage_only = mapq0_coverage_only;
                task.collect_mapq0_read_evidence = collect_mapq0_read_evidence;
                result.support_records_by_track[static_cast<std::size_t>(track_idx)].push_back(task);
                retained_for_support_task = true;
            }
        }
        if (mapq0_coverage_only && retained_for_support_task) {
            if ((record->core.flag & BAM_FSUPPLEMENTARY) != 0) {
                ++result.summary.mapq0_supplementary_records;
            } else {
                ++result.summary.mapq0_primary_records;
            }
        }
    }
    return true;
}

struct TrackBucketWorkerData {
    const BamProcessedBatch* batch = NULL;
    const sam_hdr_t* header = NULL;
    const EvidenceExtractionConfig* config = NULL;
    PerBaseSupportTable* support_table = NULL;
    std::string* error_message = NULL;
    bool* failed = NULL;
    std::vector<AlignmentEventTiming>* timings_by_track = NULL;
};

void ProcessOneTrackBucket(void* data, long track_index, int worker_id) {
    (void)worker_id;
    TrackBucketWorkerData* ctx = static_cast<TrackBucketWorkerData*>(data);
    if (ctx == NULL || ctx->batch == NULL || ctx->config == NULL || ctx->support_table == NULL || ctx->error_message == NULL || ctx->failed == NULL) return;
    if (*ctx->failed) return;
    const std::size_t idx = static_cast<std::size_t>(track_index);
    if (idx >= ctx->batch->support_records_by_track.size() || idx >= ctx->support_table->tracks.size()) return;
    const std::vector<SupportRecordTask>& tasks = ctx->batch->support_records_by_track[idx];
    g_alignment_event_timing = AlignmentEventTiming{};
    ContigSupportTrack& track = ctx->support_table->tracks[idx];
    for (std::size_t i = 0; i < tasks.size(); ++i) {
        if (tasks[i].record == NULL) continue;
        if (tasks[i].mapq0_coverage_only) {
            const auto* record = tasks[i].record;
            AccumulateMatchedCoverage(track.mapq0_coverage, track.dense_per_base.size(),
                record->core.pos - tasks[i].ref_offset, bam_get_cigar(record), record->core.n_cigar);
            if ((record->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) == 0) {
                AccumulateMatchedCoverage(track.mapq0_primary_coverage, track.dense_per_base.size(),
                    record->core.pos - tasks[i].ref_offset, bam_get_cigar(record), record->core.n_cigar);
            }
            if (tasks[i].collect_mapq0_read_evidence &&
                !AccumulateAlignmentEventsOnResolvedTrack(record,
                    ctx->support_table->mapq0_evidence_tracks.at(idx),
                    tasks[i].ref_offset, tasks[i].read_id, *ctx->error_message)) {
                *ctx->failed = true;
                return;
            }
        } else if (!AccumulateAlignmentEventsOnResolvedTrack(
                       tasks[i].record, track, tasks[i].ref_offset,
                       tasks[i].read_id, *ctx->error_message)) {
            *ctx->failed = true;
            return;
        }
    }
    if (ctx->timings_by_track != NULL) {
        (*ctx->timings_by_track)[idx] = g_alignment_event_timing;
    }
}

void* BamAccumulatePipelineWorker(void* shared_data, int step, void* input) {
    BamPipelineShared* shared = static_cast<BamPipelineShared*>(shared_data);
    if (shared == NULL || shared->failed) return NULL;

    if (step == 0) {
        const double t0 = realtime();
        BamRecordBatch* batch = new BamRecordBatch();
        batch->records.reserve(static_cast<std::size_t>(shared->batch_size));
        double alloc_seconds = 0.0;
        double read_seconds = 0.0;
        std::uint64_t alloc_calls = 0;
        std::uint64_t read_calls = 0;
        for (int i = 0; i < shared->batch_size; ++i) {
            const double alloc_start = realtime();
            bam1_t* record = bam_init1();
            alloc_seconds += realtime() - alloc_start;
            ++alloc_calls;
            if (record == NULL) {
                *shared->error_message = "failed to allocate BAM record for pipeline batch";
                shared->failed = true;
                DestroyBamRecordBatch(batch);
                return NULL;
            }
            const double read_start = realtime();
            const int read_status = sam_read1(shared->bam_file, shared->header, record);
            read_seconds += realtime() - read_start;
            ++read_calls;
            if (read_status < -1) {
                *shared->error_message = "failed while reading BAM records";
                shared->failed = true;
                bam_destroy1(record);
                DestroyBamRecordBatch(batch);
                return NULL;
            }
            if (read_status < 0) {
                bam_destroy1(record);
                break;
            }
            batch->records.push_back(record);
        }
        if (batch->records.empty()) {
            delete batch;
            return NULL;
        }
        shared->step0_seconds += (realtime() - t0);
        shared->step0_alloc_seconds += alloc_seconds;
        shared->step0_read_seconds += read_seconds;
        shared->step0_alloc_calls += alloc_calls;
        shared->step0_read_calls += read_calls;
        shared->step0_batches += 1;
        return batch;
    }

    if (step == 1) {
        const double t0 = realtime();
        BamRecordBatch* batch = static_cast<BamRecordBatch*>(input);
        if (batch == NULL) return NULL;
        BamProcessedBatch* result = new BamProcessedBatch();
        result->source_batch = batch;
        result->divergence_alignments.reserve(batch->records.size());
        result->support_records_by_track.resize(shared->global_support_table->tracks.size());
        for (std::size_t i = 0; i < batch->records.size(); ++i) {
            bam1_t* record = batch->records[i];
            if (record == NULL) continue;
            ObserveSecondaryEligibility(*shared, record);
            bool retained_for_support_task = false;
            if (!ProcessBamRecordIntoBatchResult(
                    record,
                    shared->tid_to_track_projections,
                    shared->config,
                    *shared->global_support_table,
                    *result,
                    retained_for_support_task,
                    *shared->error_message)) {
                shared->failed = true;
                bam_destroy1(record);
                batch->records[i] = NULL;
                DestroyBamProcessedBatch(result);
                return NULL;
            }
            if (!retained_for_support_task) {
                bam_destroy1(record);
            }
            batch->records[i] = NULL;
        }
        shared->step1_seconds += (realtime() - t0);
        shared->step1_batches += 1;
        return result;
    }

    if (step == 2) {
        const double t0 = realtime();
        BamProcessedBatch* batch = static_cast<BamProcessedBatch*>(input);
        if (batch == NULL) return NULL;
        const double t2_pre0 = realtime();
        MergeBamSummary(batch->summary, *shared->global_summary);
        *shared->total_records += batch->total_records;
        *shared->passed_support_records += batch->passed_support_records;
        shared->global_divergence->alignments.insert(shared->global_divergence->alignments.end(), batch->divergence_alignments.begin(), batch->divergence_alignments.end());
        TrackBucketWorkerData worker_data;
        worker_data.batch = batch;
        worker_data.header = shared->header;
        worker_data.config = &shared->config;
        worker_data.support_table = shared->global_support_table;
        worker_data.error_message = shared->error_message;
        worker_data.failed = &shared->failed;
        std::vector<AlignmentEventTiming> timings_by_track(
            batch->support_records_by_track.size());
        worker_data.timings_by_track = &timings_by_track;
        const int support_threads = shared->config.pipeline_threads > 0 ? shared->config.pipeline_threads : 1;
        shared->step2_pre_kt_for_seconds += (realtime() - t2_pre0);
        const double t2_kt0 = realtime();
        kt_for(support_threads, ProcessOneTrackBucket, &worker_data, static_cast<long>(batch->support_records_by_track.size()));
        shared->step2_kt_for_seconds += (realtime() - t2_kt0);
        for (const auto& timing : timings_by_track) {
            shared->alignment_timing.Merge(timing);
        }
        DestroyBamProcessedBatch(batch);
        shared->step2_seconds += (realtime() - t0);
        shared->step2_batches += 1;
        return NULL;
    }

    return input;
}

// Classify each divergence alignment as primary, supplementary, or secondary from its BAM flags.
ReadAlignmentCategory GetReadAlignmentCategory(const bam1_t* record) {
    const std::uint16_t flag = record->core.flag;
    if ((flag & BAM_FSECONDARY) != 0) {
        return ReadAlignmentCategory::kSecondary;
    }
    if ((flag & BAM_FSUPPLEMENTARY) != 0) {
        return ReadAlignmentCategory::kSupplementary;
    }
    return ReadAlignmentCategory::kPrimary;
}

void CountIndelBasesFromCigar(
    const bam1_t* record,
    std::int64_t& insertion_bases,
    std::int64_t& deletion_bases) {
    insertion_bases = 0;
    deletion_bases = 0;
    if (record == NULL) return;
    const std::uint32_t* cigar = bam_get_cigar(record);
    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[i]);
        const std::int64_t cigar_len = static_cast<std::int64_t>(bam_cigar_oplen(cigar[i]));
        if (cigar_op == BAM_CINS) {
            insertion_bases += cigar_len;
        } else if (cigar_op == BAM_CDEL) {
            deletion_bases += cigar_len;
        }
    }
}

// Return whether this divergence alignment belongs to the primary/supplementary coverage set.
bool IsPrimaryOrSupplementaryAlignment(const ReadAlignmentDivergence& rec) {
    return rec.alignment_category == ReadAlignmentCategory::kPrimary ||
           rec.alignment_category == ReadAlignmentCategory::kSupplementary;
}

// Return whether this divergence alignment belongs to the secondary fallback coverage set.
bool IsSecondaryAlignment(const ReadAlignmentDivergence& rec) {
    return rec.alignment_category == ReadAlignmentCategory::kSecondary;
}

// Return whether a divergence alignment covers the given query subinterval.
bool CoversQuerySegment(const ReadAlignmentDivergence& rec, std::int64_t segment_start, std::int64_t segment_end) {
    if (segment_end <= segment_start) {
        return false;
    }
    if (rec.query_end <= rec.query_start) {
        return false;
    }
    return rec.query_start < segment_end && rec.query_end > segment_start;
}

// Check whether a record passes the current mapping-type filters.
bool PassesAlignmentTypeFilters(const bam1_t* record, const EvidenceExtractionConfig& config) {
    const std::uint16_t flag = record->core.flag;
    if ((flag & BAM_FUNMAP) != 0) {
        return false;
    }

    const bool is_secondary = (flag & BAM_FSECONDARY) != 0;
    const bool is_supplementary = (flag & BAM_FSUPPLEMENTARY) != 0;

    if (is_secondary && !config.use_secondary_alignment) {
        return false;
    }
    if (is_supplementary && !config.use_supplementary_alignment) {
        return false;
    }
    return true;
}

// Reference-consuming ops advance along the reference sequence.
bool CigarOpConsumesReference(std::uint32_t cigar_op) {
    switch (cigar_op) {
        case BAM_CMATCH:      // M
        case BAM_CEQUAL:      // =
        case BAM_CDIFF:       // X
        case BAM_CDEL:        // D
        case BAM_CREF_SKIP:   // N
            return true;
        case BAM_CINS:        // I
        case BAM_CSOFT_CLIP:  // S
        case BAM_CHARD_CLIP:  // H
        case BAM_CPAD:        // P
            return false;
        default:
            // Conservatively treat unrecognized ops as non-consuming until
            // explicit handling is added.
            return false;
    }
}

// Query-consuming ops advance along the read/query sequence.
bool CigarOpConsumesQuery(std::uint32_t cigar_op) {
    switch (cigar_op) {
        case BAM_CMATCH:      // M
        case BAM_CEQUAL:      // =
        case BAM_CDIFF:       // X
        case BAM_CINS:        // I
        case BAM_CSOFT_CLIP:  // S
            return true;
        case BAM_CDEL:        // D
        case BAM_CREF_SKIP:   // N
        case BAM_CHARD_CLIP:  // H
        case BAM_CPAD:        // P
            return false;
        default:
            // Conservatively treat unrecognized ops as non-consuming until
            // explicit handling is added.
            return false;
    }
}

// Effective alignment length for strict filtering. Count operations that
// participate in the actual alignment block and ignore clipping.
// Supported explicitly:
//   M, =, X, I, D are counted
//   S, H are ignored
// Less common ops such as N/P are skipped conservatively for now.
// Compute the strict alignment length used by the main BAM filters.
int GetEffectiveAlignmentLengthFromCigar(const bam1_t* record) {
    const std::uint32_t* cigar = bam_get_cigar(record);
    int effective_length = 0;

    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[i]);
        const int cigar_len = static_cast<int>(bam_cigar_oplen(cigar[i]));
        const bool consumes_ref = CigarOpConsumesReference(cigar_op);
        const bool consumes_query = CigarOpConsumesQuery(cigar_op);

        switch (cigar_op) {
            case BAM_CMATCH:      // M
            case BAM_CEQUAL:      // =
            case BAM_CDIFF:       // X
            case BAM_CINS:        // I
            case BAM_CDEL:        // D
                effective_length += cigar_len;
                break;
            case BAM_CSOFT_CLIP:  // S
            case BAM_CHARD_CLIP:  // H
                break;
            case BAM_CREF_SKIP:   // N
            case BAM_CPAD:        // P
                // Keep these out of the current strict-length metric until
                // spliced/padded alignments are handled explicitly.
                (void)consumes_ref;
                (void)consumes_query;
                break;
            default:
                // Conservatively ignore unsupported/unknown ops for now.
                (void)consumes_ref;
                (void)consumes_query;
                break;
        }
    }

    return effective_length;
}

int GetQueryAlignedBasesFromCigar(const bam1_t* record) {
    const std::uint32_t* cigar = bam_get_cigar(record);
    int query_aligned_bases = 0;
    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[i]);
        const int cigar_len = static_cast<int>(bam_cigar_oplen(cigar[i]));
        switch (cigar_op) {
            case BAM_CMATCH:
            case BAM_CEQUAL:
            case BAM_CDIFF:
            case BAM_CINS:
                query_aligned_bases += cigar_len;
                break;
            default:
                break;
        }
    }
    return query_aligned_bases;
}

// Compute the total read span in normalized query coordinates.
// Count M/=/X/I/S/H toward the full query length:
// - S/H do not participate in alignment, but determine its relative position on the read.
// - This maps mixed forward/reverse primary, supplementary, and secondary alignments into one read coordinate system.
std::int64_t GetFullQuerySpanFromCigar(const bam1_t* record) {
    const std::uint32_t* cigar = bam_get_cigar(record);
    std::int64_t query_span = 0;
    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[i]);
        const std::int64_t cigar_len = static_cast<std::int64_t>(bam_cigar_oplen(cigar[i]));
        switch (cigar_op) {
            case BAM_CMATCH:
            case BAM_CEQUAL:
            case BAM_CDIFF:
            case BAM_CINS:
            case BAM_CSOFT_CLIP:
            case BAM_CHARD_CLIP:
                query_span += cigar_len;
                break;
            default:
                break;
        }
    }
    return query_span;
}

// Normalize the alignment query interval to the forward read coordinate system.
// Forward strand: keep the original [start, end) interval.
// Reverse strand: map to [query_span - end, query_span - start).
void GetQueryAlignedIntervalFromCigar(const bam1_t* record, std::int64_t& query_start, std::int64_t& query_end) {
    const std::uint32_t* cigar = bam_get_cigar(record);
    query_start = 0;
    query_end = 0;
    bool seen_aligned_op = false;
    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[i]);
        const std::int64_t cigar_len = static_cast<std::int64_t>(bam_cigar_oplen(cigar[i]));
        if (!seen_aligned_op) {
            if (cigar_op == BAM_CSOFT_CLIP || cigar_op == BAM_CHARD_CLIP) {
                query_start += cigar_len;
                query_end += cigar_len;
                continue;
            }
            if (cigar_op == BAM_CMATCH || cigar_op == BAM_CEQUAL || cigar_op == BAM_CDIFF || cigar_op == BAM_CINS) {
                seen_aligned_op = true;
                query_end += cigar_len;
                continue;
            }
        } else if (cigar_op == BAM_CMATCH || cigar_op == BAM_CEQUAL || cigar_op == BAM_CDIFF || cigar_op == BAM_CINS) {
            query_end += cigar_len;
        }
    }

    if ((record->core.flag & BAM_FREVERSE) != 0) {
        const std::int64_t query_span = GetFullQuerySpanFromCigar(record);
        const std::int64_t forward_query_start = query_span - query_end;
        const std::int64_t forward_query_end = query_span - query_start;
        query_start = forward_query_start;
        query_end = forward_query_end;
    }
}

// Return whether this alignment may contribute to divergence statistics.
// Secondary alignments are allowed here, but unmapped status, MAPQ, and effective aligned length must still pass strict thresholds.
bool PassesDivergenceAlignmentFilters(
    const bam1_t* record,
    int effective_aln_length,
    const EvidenceExtractionConfig& config) {
    if (!PassesAlignmentTypeFilters(record, config)) {
        return false;
    }
    if (record->core.qual < config.min_mapq_strict) {
        return false;
    }
    if (effective_aln_length < config.min_aln_len_strict) {
        return false;
    }
    return true;
}

// Return whether this alignment may contribute to per-base support statistics.
// Unlike divergence statistics, this explicitly excludes secondary alignments and keeps only primary/supplementary ones.
bool PassesPerBaseSupportAlignmentFilters(
    const bam1_t* record,
    int effective_aln_length,
    const EvidenceExtractionConfig& config) {
    const std::uint16_t flag = record->core.flag;
    if ((flag & BAM_FUNMAP) != 0) {
        return false;
    }

    const bool is_secondary = (flag & BAM_FSECONDARY) != 0;
    const bool is_supplementary = (flag & BAM_FSUPPLEMENTARY) != 0;

    // Never include secondary alignments in per-base support statistics.
    if (is_secondary) {
        return false;
    }
    if (is_supplementary && !config.use_supplementary_alignment) {
        return false;
    }
    if (record->core.qual < config.min_mapq_strict) {
        return false;
    }
    if (effective_aln_length < config.min_aln_len_strict) {
        return false;
    }
    return true;
}

// Collect mismatch reference positions from explicit X CIGAR operations.
std::vector<std::int64_t> CollectExplicitXMismatchPositions(const bam1_t* record, std::int64_t ref_offset = 0) {
    std::vector<std::int64_t> positions;
    const std::uint32_t* cigar = bam_get_cigar(record);
    std::int64_t ref_pos = record->core.pos - ref_offset;

    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[i]);
        const std::int64_t cigar_len = static_cast<std::int64_t>(bam_cigar_oplen(cigar[i]));

        switch (cigar_op) {
            case BAM_CDIFF:
                for (std::int64_t offset = 0; offset < cigar_len; ++offset) {
                    positions.push_back(ref_pos + offset);
                }
                ref_pos += cigar_len;
                break;
            case BAM_CMATCH:
            case BAM_CEQUAL:
            case BAM_CDEL:
            case BAM_CREF_SKIP:
                ref_pos += cigar_len;
                break;
            case BAM_CINS:
            case BAM_CSOFT_CLIP:
            case BAM_CHARD_CLIP:
            case BAM_CPAD:
            default:
                break;
        }
    }

    return positions;
}

// Recover mismatch reference positions from the MD tag.
bool CollectMdMismatchPositions(
    const bam1_t* record,
    std::vector<std::int64_t>& positions,
    std::string& error_message,
    std::int64_t ref_offset = 0) {
    positions.clear();

    const std::uint8_t* md_tag = bam_aux_get(record, "MD");
    if (md_tag == nullptr) {
        return true;
    }

    const char* md_string = bam_aux2Z(md_tag);
    if (md_string == nullptr) {
        error_message = "MD tag is present but not a string";
        return false;
    }

    std::uint32_t cigar_index = 0;
    std::int64_t cigar_offset = 0;
    std::int64_t ref_pos = record->core.pos - ref_offset;
    std::int64_t query_pos = 0;
    std::int64_t pending_match_count = 0;

    for (std::size_t i = 0; md_string[i] != '\0'; ++i) {
        const char md_char = md_string[i];

        if (std::isdigit(static_cast<unsigned char>(md_char)) != 0) {
            pending_match_count = pending_match_count * 10 + (md_char - '0');
            continue;
        }

        if (pending_match_count > 0) {
            if (!AdvanceMdReferencePositions(
                    record,
                    pending_match_count,
                    cigar_index,
                    cigar_offset,
                    ref_pos,
                    query_pos)) {
                error_message = "MD tag traversal ran past the CIGAR alignment";
                return false;
            }
            pending_match_count = 0;
        }

        if (md_char == '^') {
            ++i;
            while (md_string[i] != '\0' && std::isalpha(static_cast<unsigned char>(md_string[i])) != 0) {
                if (!AdvanceOneMdReferencePosition(
                        record,
                        cigar_index,
                        cigar_offset,
                        ref_pos,
                        query_pos,
                        nullptr)) {
                    error_message = "MD deletion traversal ran past the CIGAR alignment";
                    return false;
                }
                ++i;
            }
            --i;
            continue;
        }

        if (std::isalpha(static_cast<unsigned char>(md_char)) != 0) {
            positions.push_back(ref_pos);
            if (!AdvanceOneMdReferencePosition(
                    record,
                    cigar_index,
                    cigar_offset,
                    ref_pos,
                    query_pos,
                    nullptr)) {
                error_message = "MD mismatch traversal ran past the CIGAR alignment";
                return false;
            }
        }
    }

    if (pending_match_count > 0) {
        if (!AdvanceMdReferencePositions(
                record,
                pending_match_count,
                cigar_index,
                cigar_offset,
                ref_pos,
                query_pos)) {
            error_message = "MD trailing-match traversal ran past the CIGAR alignment";
            return false;
        }
        pending_match_count = 0;
    }

    return true;
}

int GetSubstitutionCount(const bam1_t* record, std::string& error_message) {
    error_message.clear();
    if (HasExplicitEqXInCigar(record)) {
        return static_cast<int>(CollectExplicitXMismatchPositions(record).size());
    }
    std::vector<std::int64_t> mismatch_positions;
    if (!CollectMdMismatchPositions(record, mismatch_positions, error_message)) {
        return -1;
    }
    return static_cast<int>(mismatch_positions.size());
}

double ComputeQuantile(std::vector<double> values, double q) {
    if (values.empty()) return 0.0;
    if (q <= 0.0) q = 0.0;
    if (q >= 1.0) q = 1.0;
    std::sort(values.begin(), values.end());
    const std::size_t idx = static_cast<std::size_t>(q * static_cast<double>(values.size() - 1));
    return values[idx];
}

double ComputeAlignmentSubstitutionRateQuantile(const DivergenceProfile& divergence_profile, double q) {
    std::vector<double> values;
    values.reserve(divergence_profile.alignments.size());
    for (std::size_t i = 0; i < divergence_profile.alignments.size(); ++i) values.push_back(divergence_profile.alignments[i].substitution_rate);
    return ComputeQuantile(values, q);
}

void BuildReadDivergenceSummaries(DivergenceProfile& divergence_profile) {
    divergence_profile.read_summaries.clear();
    divergence_profile.high_div_read_names.clear();
    divergence_profile.partial_aligned_read_names.clear();
    std::unordered_map<std::string, std::vector<const ReadAlignmentDivergence*> > grouped;
    for (std::size_t i = 0; i < divergence_profile.alignments.size(); ++i) {
        grouped[divergence_profile.alignments[i].read_name].push_back(&divergence_profile.alignments[i]);
    }

    for (std::unordered_map<std::string, std::vector<const ReadAlignmentDivergence*> >::const_iterator it = grouped.begin(); it != grouped.end(); ++it) {
        const std::string& read_name = it->first;
        const std::vector<const ReadAlignmentDivergence*>& recs = it->second;

        // Partition in query coordinates instead of coarsely merging whole alignment intervals.
        // Use every alignment query_start/query_end as a partition boundary.
        std::vector<std::int64_t> breakpoints;
        breakpoints.reserve(recs.size() * 2);
        std::int64_t read_length = 0;
        for (std::size_t j = 0; j < recs.size(); ++j) {
            const ReadAlignmentDivergence& rec = *recs[j];
            read_length = std::max(read_length, rec.query_length);
            if (rec.query_end <= rec.query_start) {
                continue;
            }
            breakpoints.push_back(rec.query_start);
            breakpoints.push_back(rec.query_end);
        }

        if (read_length > 0) {
            breakpoints.push_back(0);
            breakpoints.push_back(read_length);
        }

        if (breakpoints.empty()) {
            ReadDivergenceSummary summary;
            summary.read_name = read_name;
            divergence_profile.read_summaries.push_back(summary);
            continue;
        }

        std::sort(breakpoints.begin(), breakpoints.end());
        breakpoints.erase(std::unique(breakpoints.begin(), breakpoints.end()), breakpoints.end());

        std::int64_t covered_query_bases = 0;
        std::int64_t ps_covered_bases = 0;
        std::int64_t secondary_only_bases = 0;
        std::int64_t unmapped_query_bases = 0;
        std::int64_t high_div_bases = 0;
        double weighted_sub_rate_sum = 0.0;
        double weighted_indel_rate_sum = 0.0;
        double weighted_edit_rate_sum = 0.0;
        std::int64_t weighted_bases = 0;

        for (std::size_t bp_idx = 0; bp_idx + 1 < breakpoints.size(); ++bp_idx) {
            const std::int64_t segment_start = breakpoints[bp_idx];
            const std::int64_t segment_end = breakpoints[bp_idx + 1];
            const std::int64_t segment_length = segment_end - segment_start;
            if (segment_length <= 0) {
                continue;
            }

            bool has_primary_or_supplementary = false;
            bool has_secondary = false;
            double max_ps_substitution_rate = 0.0;
            double max_secondary_substitution_rate = 0.0;
            double selected_ps_indel_rate = 0.0;
            double selected_ps_edit_rate = 0.0;
            double selected_secondary_indel_rate = 0.0;
            double selected_secondary_edit_rate = 0.0;

            for (std::size_t j = 0; j < recs.size(); ++j) {
                const ReadAlignmentDivergence& rec = *recs[j];
                if (!CoversQuerySegment(rec, segment_start, segment_end)) {
                    continue;
                }

                if (IsPrimaryOrSupplementaryAlignment(rec)) {
                    if (!has_primary_or_supplementary || rec.substitution_rate > max_ps_substitution_rate) {
                        max_ps_substitution_rate = rec.substitution_rate;
                        selected_ps_indel_rate = rec.indel_rate;
                        selected_ps_edit_rate = rec.edit_rate;
                    }
                    has_primary_or_supplementary = true;
                    continue;
                }

                if (IsSecondaryAlignment(rec)) {
                    if (!has_secondary || rec.substitution_rate > max_secondary_substitution_rate) {
                        max_secondary_substitution_rate = rec.substitution_rate;
                        selected_secondary_indel_rate = rec.indel_rate;
                        selected_secondary_edit_rate = rec.edit_rate;
                    }
                    has_secondary = true;
                }
            }

            // Representative error-rate selection rules:
            // 1) If primary/supplementary alignments cover the subinterval, use their maximum substitution rate.
            // 2) Fall back to the maximum secondary substitution rate only when primary/supplementary alignments provide no coverage.
            // Also classify every subinterval as PS-covered, secondary-only, or uncovered.
            bool is_covered = false;
            bool is_ps_covered = false;
            bool is_secondary_only = false;
            double representative_substitution_rate = 0.0;
            double representative_indel_rate = 0.0;
            double representative_edit_rate = 0.0;
            if (has_primary_or_supplementary) {
                is_covered = true;
                is_ps_covered = true;
                representative_substitution_rate = max_ps_substitution_rate;
                representative_indel_rate = selected_ps_indel_rate;
                representative_edit_rate = selected_ps_edit_rate;
            } else if (has_secondary) {
                is_covered = true;
                is_secondary_only = true;
                representative_substitution_rate = max_secondary_substitution_rate;
                representative_indel_rate = selected_secondary_indel_rate;
                representative_edit_rate = selected_secondary_edit_rate;
            }
            if (!is_covered) {
                unmapped_query_bases += segment_length;
                continue;
            }

            covered_query_bases += segment_length;
            if (is_ps_covered) {
                ps_covered_bases += segment_length;
            }
            if (is_secondary_only) {
                secondary_only_bases += segment_length;
            }

            weighted_sub_rate_sum += representative_substitution_rate * static_cast<double>(segment_length);
            weighted_indel_rate_sum += representative_indel_rate * static_cast<double>(segment_length);
            weighted_edit_rate_sum += representative_edit_rate * static_cast<double>(segment_length);
            weighted_bases += segment_length;
            if (representative_substitution_rate >= divergence_profile.divergence_rate_threshold_p95) {
                high_div_bases += segment_length;
            }
        }

        if (read_length > 0 && covered_query_bases + unmapped_query_bases != read_length) {
            // Robustness adjustment: if unusual boundaries cause a small discrepancy from read_length,
            // use read_length as authoritative and assign the remainder as unmapped.
            unmapped_query_bases = std::max<std::int64_t>(0, read_length - covered_query_bases);
        }

        ReadDivergenceSummary summary;
        summary.read_name = read_name;
        summary.read_length = read_length;
        summary.covered_query_bases = covered_query_bases;
        summary.ps_covered_bases = ps_covered_bases;
        summary.secondary_only_bases = secondary_only_bases;
        summary.unmapped_query_bases = unmapped_query_bases;
        summary.high_div_bases = high_div_bases;
        summary.high_div_fraction = summary.covered_query_bases > 0 ? static_cast<double>(summary.high_div_bases) / static_cast<double>(summary.covered_query_bases) : 0.0;
        // Compute overall_substitution_rate as a weighted average of the final representative error rates across query partitions,
        // matching the updated high_div_bases definition.
        summary.overall_substitution_rate = weighted_bases > 0 ? (weighted_sub_rate_sum / static_cast<double>(weighted_bases)) : 0.0;
        summary.overall_indel_rate = weighted_bases > 0 ? (weighted_indel_rate_sum / static_cast<double>(weighted_bases)) : 0.0;
        summary.overall_edit_rate = weighted_bases > 0 ? (weighted_edit_rate_sum / static_cast<double>(weighted_bases)) : 0.0;
        summary.has_over_50_percent_high_div = summary.high_div_fraction > 0.5;

        // Partial-read mapping no longer depends only on secondary_only_fraction,
        // but checks whether more than 50% of the read is not covered by primary/supplementary alignments,
        // covering both long secondary-only segments and long unmapped regions.
        summary.secondary_only_fraction = summary.read_length > 0 ? static_cast<double>(summary.secondary_only_bases) / static_cast<double>(summary.read_length) : 0.0;
        summary.unmapped_fraction = summary.read_length > 0 ? static_cast<double>(summary.unmapped_query_bases) / static_cast<double>(summary.read_length) : 0.0;
        summary.non_ps_fraction = summary.read_length > 0 ? static_cast<double>(summary.secondary_only_bases + summary.unmapped_query_bases) / static_cast<double>(summary.read_length) : 0.0;
        summary.is_partial_mapped_read = summary.non_ps_fraction > 0.5;

        if (summary.has_over_50_percent_high_div) divergence_profile.high_div_read_names.insert(summary.read_name);
        if (summary.is_partial_mapped_read) divergence_profile.partial_aligned_read_names.insert(summary.read_name);

        divergence_profile.read_summaries.push_back(summary);
    }

    std::sort(divergence_profile.read_summaries.begin(), divergence_profile.read_summaries.end(), [](const ReadDivergenceSummary& a, const ReadDivergenceSummary& b) {
        return a.read_name < b.read_name;
    });
}

// Add span coverage across one matched reference range.
void AddSpanAndBaseRange(
    ContigSupportTrack& track,
    std::int64_t ref_pos,
    std::int64_t length,
    ReadId read_id) {
    auto& timing = g_alignment_event_timing;
    const bool sampled = SampleCigarCall(
        timing.match_ranges, length > 0 ? static_cast<std::uint64_t>(length) : 0);
    double sample_start = sampled ? realtime() : 0.0;
    const std::int64_t interval_start = std::max<std::int64_t>(0, ref_pos);
    const std::int64_t interval_end = std::min<std::int64_t>(
        track.contig_length,
        ref_pos + length);
    if (interval_start < interval_end &&
        interval_end <= static_cast<std::int64_t>(
            std::numeric_limits<std::uint32_t>::max())) {
        if (!track.matched_intervals.empty() &&
            track.matched_intervals.back().read_id == read_id &&
            track.matched_intervals.back().end ==
                static_cast<std::uint32_t>(interval_start)) {
            track.matched_intervals.back().end =
                static_cast<std::uint32_t>(interval_end);
        } else {
            ReadMatchInterval interval;
            interval.start = static_cast<std::uint32_t>(interval_start);
            interval.end = static_cast<std::uint32_t>(interval_end);
            interval.read_id = read_id;
            track.matched_intervals.push_back(interval);
        }
    }
    if (sampled) {
        const double now = realtime();
        timing.match_interval_sample_seconds += now - sample_start;
        sample_start = now;
    }
    // Clip the covered range once, then walk the contiguous support array.
    // This preserves the old per-position behavior for out-of-bounds ranges.
    const std::int64_t coverage_start = std::max<std::int64_t>(0, ref_pos);
    const std::int64_t coverage_end = std::min<std::int64_t>(
        static_cast<std::int64_t>(track.dense_per_base.size()), ref_pos + length);
    if (coverage_start < coverage_end) {
        DensePerBaseSupport* support = track.dense_per_base.data() + coverage_start;
        std::size_t remaining = static_cast<std::size_t>(
            coverage_end - coverage_start);
#if defined(__SSE2__)
        static_assert(sizeof(DensePerBaseSupport) == sizeof(std::uint16_t),
            "SSE2 coverage requires one uint16_t per support position");
        static_assert(offsetof(DensePerBaseSupport, span_cov) == 0,
            "SSE2 coverage requires span_cov at the start of each position");
        const __m128i one = _mm_set1_epi16(1);
        while (remaining >= 8) {
            __m128i depths = _mm_loadu_si128(
                reinterpret_cast<const __m128i*>(support));
            depths = _mm_adds_epu16(depths, one);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(support), depths);
            support += 8;
            remaining -= 8;
        }
#endif
        while (remaining > 0) {
            SaturatingIncrementU16(support->span_cov);
            ++support;
            --remaining;
        }
    }
    if (sampled) timing.coverage_sample_seconds += realtime() - sample_start;
}

void AddMismatchObservation(
    std::vector<MismatchObservation>& observations,
    std::uint32_t position,
    char observed_base,
    ReadId read_id) {
    MismatchObservation observation;
    observation.position = position;
    observation.observed_base = observed_base;
    observation.read_id = read_id;
    observations.push_back(observation);
}

void AddMismatchAtPosition(
    ContigSupportTrack& track,
    std::size_t zero_based_pos,
    char observed_base,
    ReadId read_id) {
    // Sparse MAPQ=0 tracks have contig metadata but no duplicate dense array.
    if (track.contig_length <= 0 ||
        zero_based_pos >= static_cast<std::uint64_t>(track.contig_length) ||
        zero_based_pos > std::numeric_limits<std::uint32_t>::max()) {
        return;
    }
    const std::uint32_t position = static_cast<std::uint32_t>(zero_based_pos);
    AddMismatchObservation(
        track.mismatch_observations,
        position,
        observed_base,
        read_id);
}

void AddNormalizedDeletion(
    ContigSupportTrack& track,
    std::int64_t ref_pos,
    std::int64_t length,
    ReadId read_id) {
    const std::int64_t end = ref_pos + length;
    if (length <= 0 || ref_pos < 0 || end > track.contig_length ||
        end > static_cast<std::int64_t>(
            std::numeric_limits<std::uint32_t>::max())) {
        return;
    }
    auto& timing = g_alignment_event_timing.deletion_events;
    const bool sampled = SampleCigarCall(timing, static_cast<std::uint64_t>(length));
    const double sample_start = sampled ? realtime() : 0.0;
    NormalizedDeletionEvent event;
    event.start = static_cast<std::uint32_t>(ref_pos);
    event.end = static_cast<std::uint32_t>(end);
    event.read_id = read_id;
    track.normalized_deletions.push_back(event);
    if (sampled) timing.sampled_seconds += realtime() - sample_start;
}

char QueryBaseAt(const bam1_t* record, std::int64_t query_pos) {
    if (record == nullptr || query_pos < 0 ||
        query_pos >= record->core.l_qseq) {
        return 'N';
    }
    const std::uint8_t* query_sequence = bam_get_seq(record);
    return seq_nt16_str[bam_seqi(query_sequence, query_pos)];
}

// Add mismatch observations across one explicit-X reference/query range.
void AddMismatchRange(
    const bam1_t* record,
    ContigSupportTrack& track,
    std::int64_t ref_pos,
    std::int64_t query_pos,
    std::int64_t length,
    ReadId read_id) {
    for (std::int64_t offset = 0; offset < length; ++offset) {
        const std::size_t zero_based_pos = static_cast<std::size_t>(ref_pos + offset);
        AddMismatchAtPosition(
            track,
            zero_based_pos,
            QueryBaseAt(record, query_pos + offset),
            read_id);
    }
}

bool AddNormalizedInsertion(
    const bam1_t* record,
    ContigSupportTrack& track,
    std::int64_t boundary,
    std::int64_t query_pos,
    std::int64_t ins_length,
    ReadId read_id,
    std::string& error_message) {
    if (ins_length <= 0 || boundary < 0 || boundary > track.contig_length) {
        return true;
    }
    if (record == NULL || query_pos < 0 ||
        query_pos + ins_length > record->core.l_qseq) {
        error_message = "insertion sequence lies outside the BAM query sequence";
        return false;
    }
    if (boundary > static_cast<std::int64_t>(
                       std::numeric_limits<std::uint32_t>::max()) ||
        track.insertion_sequence_pool.size() >
            static_cast<std::size_t>(
                std::numeric_limits<std::uint32_t>::max()) ||
        static_cast<std::uint64_t>(track.insertion_sequence_pool.size()) +
                static_cast<std::uint64_t>(ins_length) >
            static_cast<std::uint64_t>(
                std::numeric_limits<std::uint32_t>::max())) {
        error_message = "normalized insertion storage exceeds 32-bit offsets";
        return false;
    }

    auto& timing = g_alignment_event_timing;
    const bool sampled = SampleCigarCall(
        timing.insertion_events, static_cast<std::uint64_t>(ins_length));
    double sample_start = sampled ? realtime() : 0.0;
    NormalizedInsertionEvent event;
    event.boundary = static_cast<std::uint32_t>(boundary);
    event.sequence_offset = static_cast<std::uint32_t>(
        track.insertion_sequence_pool.size());
    event.sequence_length = static_cast<std::uint32_t>(ins_length);
    event.read_id = read_id;

    if (sampled) {
        const double now = realtime();
        timing.insertion_store_sample_seconds += now - sample_start;
        sample_start = now;
    }
    const std::uint8_t* query_sequence = bam_get_seq(record);
    for (std::int64_t i = 0; i < ins_length; ++i) {
        const int code = bam_seqi(query_sequence, query_pos + i);
        track.insertion_sequence_pool.push_back(seq_nt16_str[code]);
    }
    if (sampled) {
        const double now = realtime();
        timing.insertion_decode_sample_seconds += now - sample_start;
        sample_start = now;
    }
    track.normalized_insertions.push_back(event);
    if (sampled) timing.insertion_store_sample_seconds += realtime() - sample_start;
    return true;
}

void AddNormalizedClip(
    ContigSupportTrack& track,
    std::int64_t boundary,
    std::uint32_t soft_length,
    std::uint32_t hard_length,
    ReadId read_id,
    ClipSide side,
    std::int64_t query_start,
    std::int64_t query_end,
    bool reverse, const bam1_t* record) {
    if ((soft_length == 0 && hard_length == 0) || boundary < 0 ||
        boundary > track.contig_length ||
        boundary > static_cast<std::int64_t>(
                       std::numeric_limits<std::uint32_t>::max())) {
        return;
    }
    NormalizedClipEvent event;
    event.boundary = static_cast<std::uint32_t>(boundary);
    event.soft_length = soft_length;
    event.hard_length = hard_length;
    event.read_id = read_id;
    event.side = side;
    event.query_start = query_start;
    event.query_end = query_end;
    event.reverse = reverse;
    if (track.collect_clip_sequences && soft_length > 0 &&
        soft_length <= static_cast<std::uint32_t>(record->core.l_qseq)) {
        const auto* sequence = bam_get_seq(record);
        const std::uint32_t offset = side == ClipSide::kAlignmentStart
            ? 0 : record->core.l_qseq - soft_length;
        event.sequence.reserve(soft_length);
        for (std::uint32_t i = 0; i < soft_length; ++i)
            event.sequence.push_back(seq_nt16_str[bam_seqi(sequence, offset + i)]);
    }
    track.normalized_clips.push_back(event);
}

// Compute the total reference span implied by the CIGAR string.
std::int64_t GetReferenceSpanFromCigar(const bam1_t* record) {
    const std::uint32_t* cigar = bam_get_cigar(record);
    std::int64_t reference_span = 0;

    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[i]);
        const std::int64_t cigar_len = static_cast<std::int64_t>(bam_cigar_oplen(cigar[i]));
        if (CigarOpConsumesReference(cigar_op)) {
            reference_span += cigar_len;
        }
    }

    return reference_span;
}

// Check whether the alignment uses explicit = or X CIGAR operations.
bool HasExplicitEqXInCigar(const bam1_t* record) {
    const std::uint32_t* cigar = bam_get_cigar(record);
    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[i]);
        if (cigar_op == BAM_CEQUAL || cigar_op == BAM_CDIFF) {
            return true;
        }
    }
    return false;
}

// Accumulate mismatch allele observations from explicit X CIGAR operations.
void AddExplicitXMismatches(
    const bam1_t* record,
    ContigSupportTrack& track,
    std::int64_t ref_offset,
    ReadId read_id) {
    const std::uint32_t* cigar = bam_get_cigar(record);
    std::int64_t ref_pos = record->core.pos - ref_offset;
    std::int64_t query_pos = 0;

    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[i]);
        const std::int64_t cigar_len = static_cast<std::int64_t>(bam_cigar_oplen(cigar[i]));

        switch (cigar_op) {
            case BAM_CDIFF:  // X
                AddMismatchRange(
                    record,
                    track,
                    ref_pos,
                    query_pos,
                    cigar_len,
                    read_id);
                ref_pos += cigar_len;
                query_pos += cigar_len;
                break;
            case BAM_CMATCH:     // M
            case BAM_CEQUAL:     // =
                ref_pos += cigar_len;
                query_pos += cigar_len;
                break;
            case BAM_CDEL:       // D
            case BAM_CREF_SKIP:  // N
                ref_pos += cigar_len;
                break;
            case BAM_CINS:       // I
            case BAM_CSOFT_CLIP: // S
                query_pos += cigar_len;
                break;
            case BAM_CHARD_CLIP: // H
            case BAM_CPAD:       // P
            default:
                break;
        }
    }
}

// Advance one reference step while traversing MD and CIGAR together.
bool AdvanceOneMdReferencePosition(
    const bam1_t* record,
    std::uint32_t& cigar_index,
    std::int64_t& cigar_offset,
    std::int64_t& ref_pos,
    std::int64_t& query_pos,
    char* observed_base) {
    const std::uint32_t* cigar = bam_get_cigar(record);
    if (observed_base != nullptr) *observed_base = 'N';

    while (cigar_index < record->core.n_cigar) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[cigar_index]);
        const std::int64_t cigar_len = static_cast<std::int64_t>(bam_cigar_oplen(cigar[cigar_index]));

        if (cigar_offset >= cigar_len) {
            ++cigar_index;
            cigar_offset = 0;
            continue;
        }

        switch (cigar_op) {
            case BAM_CMATCH:     // M
            case BAM_CEQUAL:     // =
            case BAM_CDIFF:      // X
                if (observed_base != nullptr) {
                    if (query_pos < 0 || query_pos >= record->core.l_qseq) {
                        return false;
                    }
                    *observed_base = QueryBaseAt(record, query_pos);
                }
                ++query_pos;
                ++cigar_offset;
                ++ref_pos;
                if (cigar_offset == cigar_len) {
                    ++cigar_index;
                    cigar_offset = 0;
                }
                return true;
            case BAM_CDEL:       // D
                ++cigar_offset;
                ++ref_pos;
                if (cigar_offset == cigar_len) {
                    ++cigar_index;
                    cigar_offset = 0;
                }
                return true;
            case BAM_CINS:       // I
            case BAM_CSOFT_CLIP: // S
                query_pos += cigar_len - cigar_offset;
                ++cigar_index;
                cigar_offset = 0;
                break;
            case BAM_CHARD_CLIP: // H
            case BAM_CPAD:       // P
                ++cigar_index;
                cigar_offset = 0;
                break;
            case BAM_CREF_SKIP:  // N
                ref_pos += cigar_len - cigar_offset;
                ++cigar_index;
                cigar_offset = 0;
                break;
            default:
                ++cigar_index;
                cigar_offset = 0;
                break;
        }
    }

    return false;
}

// Equivalent to count calls to AdvanceOneMdReferencePosition(..., nullptr).
// Preserve the existing permissive MD/CIGAR behavior, including D/X handling.
// Do not traverse trailing I/S/N/H/P once count reaches zero.
bool AdvanceMdReferencePositions(
    const bam1_t* record,
    std::int64_t count,
    std::uint32_t& cigar_index,
    std::int64_t& cigar_offset,
    std::int64_t& ref_pos,
    std::int64_t& query_pos) {
    if (count < 0) return false;
    const std::uint32_t* cigar = bam_get_cigar(record);
    while (count > 0) {
        if (cigar_index >= record->core.n_cigar) return false;
        const std::uint32_t op = bam_cigar_op(cigar[cigar_index]);
        const std::int64_t length = bam_cigar_oplen(cigar[cigar_index]);
        if (cigar_offset >= length) {
            ++cigar_index;
            cigar_offset = 0;
            continue;
        }
        const std::int64_t remaining = length - cigar_offset;
        switch (op) {
            case BAM_CMATCH:
            case BAM_CEQUAL:
            case BAM_CDIFF:
            case BAM_CDEL: {
                const std::int64_t take = std::min(count, remaining);
                ref_pos += take;
                if (op != BAM_CDEL) query_pos += take;
                cigar_offset += take;
                count -= take;
                if (cigar_offset == length) {
                    ++cigar_index;
                    cigar_offset = 0;
                }
                break;
            }
            case BAM_CINS:
            case BAM_CSOFT_CLIP:
                query_pos += remaining;
                ++cigar_index;
                cigar_offset = 0;
                break;
            case BAM_CREF_SKIP:
                ref_pos += remaining;
                ++cigar_index;
                cigar_offset = 0;
                break;
            default: // H/P and unknown ops: match the original single-step helper.
                ++cigar_index;
                cigar_offset = 0;
                break;
        }
    }
    return true;
}

// Accumulate mismatch allele observations from the MD tag when only M is present.
bool AddMdTagMismatches(
    const bam1_t* record,
    ContigSupportTrack& track,
    std::int64_t ref_offset,
    ReadId read_id,
    std::string& error_message) {
    const std::uint8_t* md_tag = bam_aux_get(record, "MD");
    if (md_tag == nullptr) {
        // If an M-only alignment has no MD tag, do not infer mismatch alleles.
        return true;
    }

    const char* md_string = bam_aux2Z(md_tag);
    if (md_string == nullptr) {
        error_message = "MD tag is present but not a string";
        return false;
    }

    std::uint32_t cigar_index = 0;
    std::int64_t cigar_offset = 0;
    std::int64_t ref_pos = record->core.pos - ref_offset;
    std::int64_t query_pos = 0;
    std::int64_t pending_match_count = 0;

    for (std::size_t i = 0; md_string[i] != '\0'; ++i) {
        const char md_char = md_string[i];

        if (std::isdigit(static_cast<unsigned char>(md_char)) != 0) {
            pending_match_count = pending_match_count * 10 + (md_char - '0');
            continue;
        }

        if (pending_match_count > 0) {
            if (!AdvanceMdReferencePositions(
                    record,
                    pending_match_count,
                    cigar_index,
                    cigar_offset,
                    ref_pos,
                    query_pos)) {
                error_message = "MD tag traversal ran past the CIGAR alignment";
                return false;
            }
            pending_match_count = 0;
        }

        if (md_char == '^') {
            ++i;
            while (md_string[i] != '\0' && std::isalpha(static_cast<unsigned char>(md_string[i])) != 0) {
                if (!AdvanceOneMdReferencePosition(
                        record,
                        cigar_index,
                        cigar_offset,
                        ref_pos,
                        query_pos,
                        nullptr)) {
                    error_message = "MD deletion traversal ran past the CIGAR alignment";
                    return false;
                }
                ++i;
            }
            --i;
            continue;
        }

        if (std::isalpha(static_cast<unsigned char>(md_char)) != 0) {
            const std::int64_t mismatch_ref_pos = ref_pos;
            char observed_base = 'N';
            if (!AdvanceOneMdReferencePosition(
                    record,
                    cigar_index,
                    cigar_offset,
                    ref_pos,
                    query_pos,
                    &observed_base)) {
                error_message = "MD mismatch traversal ran past the CIGAR alignment";
                return false;
            }
            if (mismatch_ref_pos >= 0 &&
                mismatch_ref_pos < track.contig_length) {
                AddMismatchAtPosition(
                    track,
                    static_cast<std::size_t>(mismatch_ref_pos),
                    observed_base,
                    read_id);
            }
        }
    }

    if (pending_match_count > 0) {
        if (!AdvanceMdReferencePositions(
                record,
                pending_match_count,
                cigar_index,
                cigar_offset,
                ref_pos,
                query_pos)) {
            error_message = "MD trailing-match traversal ran past the CIGAR alignment";
            return false;
        }
        pending_match_count = 0;
    }

    return true;
}

bool MismatchObservationLess(
    const MismatchObservation& lhs,
    const MismatchObservation& rhs) {
    if (lhs.position != rhs.position) {
        return lhs.position < rhs.position;
    }
    if (lhs.observed_base != rhs.observed_base) {
        return lhs.observed_base < rhs.observed_base;
    }
    return lhs.read_id < rhs.read_id;
}

bool SameMismatchObservation(
    const MismatchObservation& lhs,
    const MismatchObservation& rhs) {
    return lhs.position == rhs.position &&
           lhs.observed_base == rhs.observed_base &&
           lhs.read_id == rhs.read_id;
}

void SortAndDeduplicateMismatchObservations(
    std::vector<MismatchObservation>& observations) {
    std::sort(
        observations.begin(),
        observations.end(),
        MismatchObservationLess);
    observations.erase(
        std::unique(
            observations.begin(),
            observations.end(),
            SameMismatchObservation),
        observations.end());
}

void FinalizeEvidenceTracks(std::vector<ContigSupportTrack>& tracks) {
    for (std::size_t i = 0; i < tracks.size(); ++i) {
        ContigSupportTrack& track = tracks[i];
        SortAndDeduplicateMismatchObservations(
            track.mismatch_observations);

        std::sort(
            track.normalized_insertions.begin(),
            track.normalized_insertions.end(),
            [&track](const NormalizedInsertionEvent& lhs,
                     const NormalizedInsertionEvent& rhs) {
                if (lhs.boundary != rhs.boundary) {
                    return lhs.boundary < rhs.boundary;
                }
                if (lhs.sequence_length != rhs.sequence_length) {
                    return lhs.sequence_length < rhs.sequence_length;
                }
                const char* lhs_sequence =
                    track.insertion_sequence_pool.data() +
                    lhs.sequence_offset;
                const char* rhs_sequence =
                    track.insertion_sequence_pool.data() +
                    rhs.sequence_offset;
                if (std::lexicographical_compare(
                    lhs_sequence,
                    lhs_sequence + lhs.sequence_length,
                    rhs_sequence,
                    rhs_sequence + rhs.sequence_length)) {
                    return true;
                }
                if (std::lexicographical_compare(
                        rhs_sequence,
                        rhs_sequence + rhs.sequence_length,
                        lhs_sequence,
                        lhs_sequence + lhs.sequence_length)) {
                    return false;
                }
                return lhs.read_id < rhs.read_id;
            });
        track.normalized_insertions.erase(
            std::unique(
                track.normalized_insertions.begin(),
                track.normalized_insertions.end(),
                [&track](const NormalizedInsertionEvent& lhs,
                         const NormalizedInsertionEvent& rhs) {
                    if (lhs.boundary != rhs.boundary ||
                        lhs.read_id != rhs.read_id ||
                        lhs.sequence_length != rhs.sequence_length) {
                        return false;
                    }
                    const char* lhs_sequence =
                        track.insertion_sequence_pool.data() +
                        lhs.sequence_offset;
                    const char* rhs_sequence =
                        track.insertion_sequence_pool.data() +
                        rhs.sequence_offset;
                    return std::equal(
                        lhs_sequence,
                        lhs_sequence + lhs.sequence_length,
                        rhs_sequence);
                }),
            track.normalized_insertions.end());

        std::vector<char> compact_insertion_sequences;
        compact_insertion_sequences.reserve(
            track.insertion_sequence_pool.size());
        for (std::size_t event_i = 0;
             event_i < track.normalized_insertions.size();
             ++event_i) {
            NormalizedInsertionEvent& event =
                track.normalized_insertions[event_i];
            const std::uint32_t old_offset = event.sequence_offset;
            event.sequence_offset = static_cast<std::uint32_t>(
                compact_insertion_sequences.size());
            compact_insertion_sequences.insert(
                compact_insertion_sequences.end(),
                track.insertion_sequence_pool.begin() + old_offset,
                track.insertion_sequence_pool.begin() + old_offset +
                    event.sequence_length);
        }
        track.insertion_sequence_pool.swap(compact_insertion_sequences);

        std::sort(
            track.normalized_deletions.begin(),
            track.normalized_deletions.end(),
            [](const NormalizedDeletionEvent& lhs,
               const NormalizedDeletionEvent& rhs) {
                if (lhs.start != rhs.start) return lhs.start < rhs.start;
                if (lhs.end != rhs.end) return lhs.end < rhs.end;
                return lhs.read_id < rhs.read_id;
            });
        track.normalized_deletions.erase(
            std::unique(
                track.normalized_deletions.begin(),
                track.normalized_deletions.end(),
                [](const NormalizedDeletionEvent& lhs,
                   const NormalizedDeletionEvent& rhs) {
                    return lhs.start == rhs.start &&
                           lhs.end == rhs.end &&
                           lhs.read_id == rhs.read_id;
                }),
            track.normalized_deletions.end());
        BuildDeletionOverlapIndex(track);

        std::sort(
            track.normalized_clips.begin(),
            track.normalized_clips.end(),
            [](const NormalizedClipEvent& lhs,
               const NormalizedClipEvent& rhs) {
                if (lhs.boundary != rhs.boundary) {
                    return lhs.boundary < rhs.boundary;
                }
                if (lhs.soft_length != rhs.soft_length) {
                    return lhs.soft_length < rhs.soft_length;
                }
                if (lhs.hard_length != rhs.hard_length) {
                    return lhs.hard_length < rhs.hard_length;
                }
                if (lhs.read_id != rhs.read_id) return lhs.read_id < rhs.read_id;
                if (lhs.side != rhs.side) return lhs.side < rhs.side;
                if (lhs.query_start != rhs.query_start) {
                    return lhs.query_start < rhs.query_start;
                }
                if (lhs.query_end != rhs.query_end) {
                    return lhs.query_end < rhs.query_end;
                }
                return lhs.reverse < rhs.reverse;
            });
        track.normalized_clips.erase(
            std::unique(
                track.normalized_clips.begin(),
                track.normalized_clips.end(),
                [](const NormalizedClipEvent& lhs,
                   const NormalizedClipEvent& rhs) {
                    return lhs.boundary == rhs.boundary &&
                           lhs.soft_length == rhs.soft_length &&
                           lhs.hard_length == rhs.hard_length &&
                           lhs.read_id == rhs.read_id &&
                           lhs.side == rhs.side &&
                           lhs.query_start == rhs.query_start &&
                           lhs.query_end == rhs.query_end &&
                           lhs.reverse == rhs.reverse;
                }),
            track.normalized_clips.end());

        std::sort(
            track.matched_intervals.begin(),
            track.matched_intervals.end(),
            [](const ReadMatchInterval& lhs,
               const ReadMatchInterval& rhs) {
                if (lhs.start != rhs.start) return lhs.start < rhs.start;
                if (lhs.end != rhs.end) return lhs.end < rhs.end;
                return lhs.read_id < rhs.read_id;
            });
        track.matched_intervals.erase(
            std::unique(
                track.matched_intervals.begin(),
                track.matched_intervals.end(),
                [](const ReadMatchInterval& lhs,
                   const ReadMatchInterval& rhs) {
                    return lhs.start == rhs.start &&
                           lhs.end == rhs.end &&
                           lhs.read_id == rhs.read_id;
                }),
            track.matched_intervals.end());
    }
}


}  // namespace

// Scan the BAM once and accumulate evidence into the contig support table.
bool AccumulateBamEvents(
    const std::string& bam_path,
    const EvidenceExtractionConfig& config,
    BamSummary& summary,
    DivergenceProfile& divergence_profile,
    PerBaseSupportTable& support_table,
    std::string& error_message) {
    if (config.collect_mapq0_read_evidence) {
        auto& auxiliary = support_table.mapq0_evidence_tracks;
        if (auxiliary.empty()) {
            auxiliary.resize(support_table.tracks.size());
            for (std::size_t i = 0; i < auxiliary.size(); ++i) {
                auxiliary[i].contig_name = support_table.tracks[i].contig_name;
                auxiliary[i].contig_length = support_table.tracks[i].contig_length;
                auxiliary[i].n_regions = support_table.tracks[i].n_regions;
            }
        }
        if (auxiliary.size() != support_table.tracks.size()) {
            error_message = "MAPQ=0 evidence tracks differ from primary track layout";
            return false;
        }
        for (std::size_t i = 0; i < auxiliary.size(); ++i) {
            if (auxiliary[i].contig_name != support_table.tracks[i].contig_name ||
                auxiliary[i].contig_length != support_table.tracks[i].contig_length) {
                error_message = "MAPQ=0 evidence contig metadata mismatch";
                return false;
            }
            auxiliary[i].collect_clip_sequences = support_table.tracks[i].collect_clip_sequences;
        }
    }
    samFile* bam_file = sam_open(bam_path.c_str(), "r");
    if (bam_file == nullptr) {
        error_message = "failed to open BAM with htslib: " + bam_path;
        return false;
    }
    if (config.bgzf_threads > 1) {
        hts_set_threads(bam_file, config.bgzf_threads);
    }

    sam_hdr_t* header = sam_hdr_read(bam_file);
    if (header == nullptr) {
        sam_close(bam_file);
        error_message = "failed to read BAM header: " + bam_path;
        return false;
    }
    summary = BamSummary{};
    divergence_profile = DivergenceProfile{};
    summary.reference_count = header->n_targets;

    std::int64_t total_records = 0;
    std::int64_t passed_filter_records = 0;
    BamPipelineShared pipeline_shared;
    pipeline_shared.bam_file = bam_file;
    pipeline_shared.header = header;
    pipeline_shared.config = config;
    pipeline_shared.global_summary = &summary;
    pipeline_shared.global_divergence = &divergence_profile;
    pipeline_shared.global_support_table = &support_table;
    pipeline_shared.error_message = &error_message;
    pipeline_shared.total_records = &total_records;
    pipeline_shared.passed_support_records = &passed_filter_records;
    pipeline_shared.batch_size = config.bam_batch_size > 0 ? config.bam_batch_size : 1000;
    pipeline_shared.failed = false;
    pipeline_shared.tid_to_track_projections.assign(static_cast<std::size_t>(header->n_targets), std::vector<TrackProjection>());
    for (int tid = 0; tid < header->n_targets; ++tid) {
        const std::unordered_map<std::string, std::size_t>::const_iterator it =
            support_table.contig_name_to_index.find(header->target_name[tid]);
        if (it != support_table.contig_name_to_index.end()) {
            const ContigSupportTrack& track = support_table.tracks[it->second];
            const hts_pos_t bam_contig_length = sam_hdr_tid2len(header, tid);
            if (bam_contig_length != track.contig_length) {
                error_message = "BAM/FASTA contig length mismatch for '" +
                    track.contig_name + "': BAM=" + std::to_string(bam_contig_length) +
                    ", FASTA=" + std::to_string(track.contig_length);
                sam_hdr_destroy(header);
                sam_close(bam_file);
                return false;
            }
            TrackProjection projection;
            projection.track_index = static_cast<int>(it->second);
            projection.reference_start = 0;
            projection.reference_end = track.contig_length;
            projection.ref_offset = 0;
            pipeline_shared.tid_to_track_projections[static_cast<std::size_t>(tid)].push_back(projection);
        }
    }

    const int pipeline_threads = config.pipeline_threads;
    kt_pipeline(pipeline_threads, BamAccumulatePipelineWorker, &pipeline_shared, 3);
    sam_hdr_destroy(header);
    sam_close(bam_file);

    if (pipeline_shared.failed) {
        if (error_message.empty()) error_message = "failed while processing BAM records: " + bam_path;
        return false;
    }
    FinalizeSecondaryCoverage(pipeline_shared);
    FinalizeEvidenceTracks(support_table.tracks);
    FinalizeEvidenceTracks(support_table.mapq0_evidence_tracks);
    divergence_profile.divergence_rate_threshold_p95 = ComputeAlignmentSubstitutionRateQuantile(divergence_profile, 0.95);
    BuildReadDivergenceSummaries(divergence_profile);
    return true;
}

namespace {

void AccumulateMatchedCoverage(std::vector<std::uint16_t>& depth, std::size_t track_length,
                               std::int64_t ref_pos, const std::uint32_t* cigar,
                               std::size_t n_cigar) {
    if (depth.empty()) depth.resize(track_length, 0);
    for (std::size_t i = 0; i < n_cigar; ++i) {
        const std::uint32_t op = bam_cigar_op(cigar[i]);
        const std::int64_t length = bam_cigar_oplen(cigar[i]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            const std::int64_t begin = std::max<std::int64_t>(0, ref_pos);
            const std::int64_t end = std::min<std::int64_t>(
                depth.size(), ref_pos + length);
            if (begin < end) {
                std::uint16_t* coverage = depth.data() + begin;
                std::size_t remaining = static_cast<std::size_t>(end - begin);
#if defined(__SSE2__)
                const __m128i one = _mm_set1_epi16(1);
                while (remaining >= 8) {
                    __m128i values = _mm_loadu_si128(
                        reinterpret_cast<const __m128i*>(coverage));
                    values = _mm_adds_epu16(values, one);
                    _mm_storeu_si128(reinterpret_cast<__m128i*>(coverage), values);
                    coverage += 8;
                    remaining -= 8;
                }
#endif
                while (remaining > 0) {
                    SaturatingIncrementU16(*coverage);
                    ++coverage;
                    --remaining;
                }
            }
            ref_pos += length;
        } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
            ref_pos += length;
        }
    }
}

// Accumulate all supported CIGAR and mismatch events for one alignment.
bool AccumulateAlignmentEventsOnResolvedTrack(
    const bam1_t* record,
    ContigSupportTrack& track,
    std::int64_t ref_offset,
    ReadId read_id,
    std::string& error_message) {
    if (record == nullptr) {
        error_message = "record is null";
        return false;
    }

    const std::uint32_t* cigar = bam_get_cigar(record);
    const std::int64_t alignment_start_ref_pos = record->core.pos - ref_offset;
    const std::int64_t reference_span = GetReferenceSpanFromCigar(record);
    const std::int64_t alignment_end_boundary =
        alignment_start_ref_pos + std::max<std::int64_t>(reference_span, 0);
    std::int64_t query_start = 0;
    std::int64_t query_end = 0;
    GetQueryAlignedIntervalFromCigar(record, query_start, query_end);
    const bool reverse = (record->core.flag & BAM_FREVERSE) != 0;

    const double t_clip0 = realtime();
    std::uint32_t left_soft_length = 0;
    std::uint32_t left_hard_length = 0;
    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t op = bam_cigar_op(cigar[i]);
        if (op == BAM_CSOFT_CLIP) {
            left_soft_length += bam_cigar_oplen(cigar[i]);
        } else if (op == BAM_CHARD_CLIP) {
            left_hard_length += bam_cigar_oplen(cigar[i]);
        } else {
            break;
        }
    }
    AddNormalizedClip(
        track,
        alignment_start_ref_pos,
        left_soft_length,
        left_hard_length,
        read_id,
        ClipSide::kAlignmentStart,
        query_start,
        query_end,
        reverse, record);

    std::uint32_t right_soft_length = 0;
    std::uint32_t right_hard_length = 0;
    for (std::uint32_t i = record->core.n_cigar; i > 0; --i) {
        const std::uint32_t op = bam_cigar_op(cigar[i - 1]);
        if (op == BAM_CSOFT_CLIP) {
            right_soft_length += bam_cigar_oplen(cigar[i - 1]);
        } else if (op == BAM_CHARD_CLIP) {
            right_hard_length += bam_cigar_oplen(cigar[i - 1]);
        } else {
            break;
        }
    }
    AddNormalizedClip(
        track,
        alignment_end_boundary,
        right_soft_length,
        right_hard_length,
        read_id,
        ClipSide::kAlignmentEnd,
        query_start,
        query_end,
        reverse, record);
    g_alignment_event_timing.clip_seconds += (realtime() - t_clip0);

    std::int64_t ref_pos = alignment_start_ref_pos;
    std::int64_t query_pos = 0;
    AlignmentReferencePathBuilder insertion_paths(track, read_id);
    const std::size_t first_alignment_path = track.alignment_reference_paths.size();
    const double t_cigar0 = realtime();
    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        const std::uint32_t cigar_op = bam_cigar_op(cigar[i]);
        const std::int64_t cigar_len = static_cast<std::int64_t>(bam_cigar_oplen(cigar[i]));

        if (cigar_op == BAM_CMATCH || cigar_op == BAM_CEQUAL || cigar_op == BAM_CDIFF)
            insertion_paths.AddMatch(ref_pos, ref_pos + cigar_len);
        else if (cigar_op != BAM_CDEL && cigar_op != BAM_CINS) insertion_paths.Flush();

        switch (cigar_op) {
            case BAM_CMATCH:   // M
            case BAM_CEQUAL:   // =
            case BAM_CDIFF:    // X
                AddSpanAndBaseRange(track, ref_pos, cigar_len, read_id);
                ref_pos += cigar_len;
                query_pos += cigar_len;
                break;
            case BAM_CDEL:     // D
                AddNormalizedDeletion(track, ref_pos, cigar_len, read_id);
                ref_pos += cigar_len;
                break;
            case BAM_CINS:     // I
                if (!AddNormalizedInsertion(
                        record,
                        track,
                        ref_pos,
                        query_pos,
                        cigar_len,
                        read_id,
                        error_message)) {
                    return false;
                }
                query_pos += cigar_len;
                break;
            case BAM_CSOFT_CLIP:  // S
                query_pos += cigar_len;
                break;
            case BAM_CHARD_CLIP:  // H
                break;
            case BAM_CREF_SKIP:   // N
                // Conservative first version: advance across the skipped
                // reference region without counting it as supported.
                ref_pos += cigar_len;
                break;
            case BAM_CPAD:        // P
                break;
            default:
                // Keep unknown ops non-fatal for now; just do not accumulate
                // support until explicit handling is added.
                break;
        }
    }
    insertion_paths.Flush();
    // Terminal clip evidence belongs only to this alignment's terminal path.
    if (track.alignment_reference_paths.size() > first_alignment_path) {
        auto& first = track.alignment_reference_paths[first_alignment_path];
        auto& last = track.alignment_reference_paths.back();
        for (std::size_t i = first_alignment_path; i < track.alignment_reference_paths.size(); ++i) {
            auto& path = track.alignment_reference_paths[i];
            path.natural_start = &path == &first && !(left_soft_length || left_hard_length);
            path.natural_end = &path == &last && !(right_soft_length || right_hard_length);
        }
        first.clipped_start = first.start == alignment_start_ref_pos &&
            (left_soft_length || left_hard_length);
        last.clipped_end = last.end == alignment_end_boundary &&
            (right_soft_length || right_hard_length);
    }
    // Keep immutable paired endpoints before later CLIP normalization. N-separated
    // alignments cannot be a single continuous flanking path.
    if (track.alignment_reference_paths.size() == first_alignment_path + 1 &&
        (left_soft_length || left_hard_length || right_soft_length || right_hard_length)) {
        AlignmentClipPair pair;
        pair.read_id = read_id;
        pair.start = alignment_start_ref_pos;
        pair.end = alignment_end_boundary;
        pair.left_soft = left_soft_length; pair.left_hard = left_hard_length;
        pair.right_soft = right_soft_length; pair.right_hard = right_hard_length;
        pair.reverse = reverse;
        track.alignment_clip_pairs.push_back(pair);
    }
    g_alignment_event_timing.cigar_range_seconds += (realtime() - t_cigar0);

    const double t_mismatch0 = realtime();
    if (HasExplicitEqXInCigar(record)) {
        AddExplicitXMismatches(record, track, ref_offset, read_id);
    } else if (!AddMdTagMismatches(record, track, ref_offset, read_id, error_message)) {
        return false;
    }
    g_alignment_event_timing.mismatch_seconds += (realtime() - t_mismatch0);

    error_message.clear();
    return true;
}

}  // namespace

DatasetDepthEstimate EstimateDatasetDepthFromSupportTable(const PerBaseSupportTable& support_table)
{
    DatasetDepthEstimate estimate;
    // Each input track saturates at 65535; their sum needs a wider histogram.
    std::vector<std::uint64_t> hist(131071, 0);
    std::uint64_t cov_sum = 0;

    for (std::size_t track_idx = 0; track_idx < support_table.tracks.size(); ++track_idx)
    {
        const ContigSupportTrack& track = support_table.tracks[track_idx];
        std::size_t n_region_idx = 0;
        for (std::size_t pos = 0; pos < track.dense_per_base.size(); ++pos)
        {
            while (n_region_idx < track.n_regions.size() &&
                   track.n_regions[n_region_idx].end <= static_cast<std::int64_t>(pos))
            {
                ++n_region_idx;
            }
            if (n_region_idx < track.n_regions.size() &&
                track.n_regions[n_region_idx].start <= static_cast<std::int64_t>(pos) &&
                static_cast<std::int64_t>(pos) < track.n_regions[n_region_idx].end)
            {
                continue;
            }

            const std::uint32_t mapq0_primary = track.mapq0_primary_coverage.empty()
                ? 0 : track.mapq0_primary_coverage[pos];
            const std::uint32_t cov =
                static_cast<std::uint32_t>(track.dense_per_base[pos].span_cov) + mapq0_primary;
            ++hist[static_cast<std::size_t>(cov)];
            ++estimate.total_bases;
            cov_sum += cov;
            if (cov > 0)
            {
                ++estimate.covered_bases;
            }
        }
    }

    if (estimate.total_bases == 0)
    {
        return estimate;
    }

    estimate.covered_fraction = static_cast<double>(estimate.covered_bases) / static_cast<double>(estimate.total_bases);
    estimate.mean_depth = static_cast<double>(cov_sum) / static_cast<double>(estimate.total_bases);

    auto percentile_from_hist = [&](std::uint64_t rank) -> std::uint32_t {
        std::uint64_t seen = 0;
        for (std::size_t cov = 0; cov < hist.size(); ++cov)
        {
            seen += hist[cov];
            if (seen > rank)
            {
                return static_cast<std::uint32_t>(cov);
            }
        }
        return static_cast<std::uint32_t>(hist.size() - 1);
    };

    estimate.p05_depth = percentile_from_hist((estimate.total_bases * 5) / 100);
    estimate.p50_depth = percentile_from_hist(estimate.total_bases / 2);
    estimate.p95_depth = percentile_from_hist((estimate.total_bases * 95) / 100);

    if (estimate.covered_bases > 0)
    {
        const std::uint64_t covered_rank = hist[0] + estimate.covered_bases / 2;
        estimate.covered_p50_depth = percentile_from_hist(covered_rank);
    }

    std::uint64_t trimmed_bases = 0;
    std::uint64_t trimmed_cov_sum = 0;
    for (std::size_t cov = estimate.p05_depth; cov <= estimate.p95_depth && cov < hist.size(); ++cov)
    {
        trimmed_bases += hist[cov];
        trimmed_cov_sum += static_cast<std::uint64_t>(cov) * hist[cov];
        if (cov == hist.size() - 1)
        {
            break;
        }
    }
    estimate.trimmed_mean_depth_5_95 = trimmed_bases > 0 ? static_cast<double>(trimmed_cov_sum) / static_cast<double>(trimmed_bases) : 0.0;

    return estimate;
}
