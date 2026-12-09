#ifndef XGAPFILL_PROCESS_BAM_H
#define XGAPFILL_PROCESS_BAM_H

#include <cstdint>
#include <string>
#include <unordered_set>
#include <vector>

#include "process_contigs.h"

struct EvidenceExtractionConfig {
    int min_mapq_strict = 1;
    int min_aln_len_strict = 500;
    bool use_secondary_alignment = false;
    bool use_supplementary_alignment = true;
    // Store MAPQ=0 primary/supplementary evidence separately from signal inputs.
    bool collect_mapq0_read_evidence = false;
    int bgzf_threads = 2;
    int pipeline_threads = 4;
    int bam_batch_size = 1000;
};

struct BamSummary {
    std::int32_t reference_count = 0;
    std::int64_t total_records = 0;
    std::int64_t mapped_records = 0;
    std::int64_t unmapped_records = 0;
    std::int64_t primary_records = 0;
    std::int64_t supplementary_records = 0;
    std::int64_t secondary_records = 0;
    std::int64_t mapq0_primary_records = 0;
    std::int64_t mapq0_supplementary_records = 0;
    std::uint64_t total_read_bases_sum = 0;
};

enum class ReadAlignmentCategory {
    kPrimary = 0,
    kSupplementary = 1,
    kSecondary = 2
};

struct ReadAlignmentDivergence {
    std::string read_name;
    std::int64_t query_start = 0;
    std::int64_t query_end = 0;
    double substitution_rate = 0.0;
    std::int64_t insertion_bases = 0;
    std::int64_t deletion_bases = 0;
    std::int64_t indel_bases = 0;
    double indel_rate = 0.0;
    double edit_rate = 0.0;
    ReadAlignmentCategory alignment_category = ReadAlignmentCategory::kPrimary;
    std::int64_t query_length = 0;
};

struct ReadDivergenceSummary {
    std::string read_name;
    std::int64_t read_length = 0;
    std::int64_t covered_query_bases = 0;
    std::int64_t ps_covered_bases = 0;
    std::int64_t secondary_only_bases = 0;
    std::int64_t unmapped_query_bases = 0;
    std::int64_t high_div_bases = 0;
    double high_div_fraction = 0.0;
    double overall_substitution_rate = 0.0;
    double overall_indel_rate = 0.0;
    double overall_edit_rate = 0.0;
    double secondary_only_fraction = 0.0;
    double unmapped_fraction = 0.0;
    double non_ps_fraction = 0.0;
    bool has_over_50_percent_high_div = false;
    bool is_partial_mapped_read = false;
};

struct DivergenceProfile {
    std::vector<ReadAlignmentDivergence> alignments;
    double divergence_rate_threshold_p95 = 0.0;
    std::vector<ReadDivergenceSummary> read_summaries;
    std::unordered_set<std::string> high_div_read_names;
    std::unordered_set<std::string> partial_aligned_read_names;
};

struct DatasetDepthEstimate {
    std::uint64_t total_bases = 0;
    std::uint64_t covered_bases = 0;
    double covered_fraction = 0.0;
    double mean_depth = 0.0;
    double trimmed_mean_depth_5_95 = 0.0;
    std::uint32_t p05_depth = 0;
    std::uint32_t p50_depth = 0;
    std::uint32_t p95_depth = 0;
    std::uint32_t covered_p50_depth = 0;
};

bool AccumulateBamEvents(
    const std::string& bam_path,
    const EvidenceExtractionConfig& config,
    BamSummary& summary,
    DivergenceProfile& divergence_profile,
    PerBaseSupportTable& support_table,
    std::string& error_message);

DatasetDepthEstimate EstimateDatasetDepthFromSupportTable(
    const PerBaseSupportTable& support_table);

#endif
