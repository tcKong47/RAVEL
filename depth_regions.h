#ifndef RAVEL_DEPTH_REGIONS_H
#define RAVEL_DEPTH_REGIONS_H

#include <cstdint>
#include <string>
#include <vector>

#include "process_contigs.h"

enum class DepthRegionType { kLcr, kHcr };

struct DepthRegion {
    std::uint64_t region_id = 0;
    std::uint32_t contig_id = 0;
    std::uint32_t start = 0;
    std::uint32_t end = 0;
    DepthRegionType type = DepthRegionType::kLcr;
    double mean_depth = 0.0;
    double mapq0_mean_depth = 0.0;
    std::uint32_t combined_min_depth = 0;
    std::uint64_t combined_low_bases = 0;
    std::uint32_t longest_low_run = 0;
    std::uint64_t combined_zero_bases = 0;
    std::uint32_t longest_zero_run = 0;
    std::vector<ReferenceMatchBlock> residual_low_regions;
    double background_depth = 0.0;
    double depth_ratio = 0.0;
    double low_or_high_base_fraction = 0.0;
    double left_flank_depth = 0.0;
    double right_flank_depth = 0.0;
    bool reliable_background = false;
    bool all_sites_balanced = false;
    bool filtered_from_final = false;
    // Combined mean is globally normal and no base remains globally low.
    bool combined_depth_fully_recovered = false;
    // N-gap bridging does not manufacture zero-depth evidence. Coverage
    // statistics describe only the original (non-N) member intervals.
    std::vector<std::uint64_t> n_gap_member_ids;
    std::vector<ReferenceMatchBlock> n_gap_intervals;
    std::uint64_t n_gap_bases = 0;
};

struct ContigDepthRegions {
    std::string contig_name;
    std::vector<DepthRegion> regions;
};

struct DepthRegionTable {
    std::vector<ContigDepthRegions> contigs;
    std::uint64_t total_regions = 0;
};

struct DepthRegionConfig {
    std::uint32_t window_size = 1000;
    std::uint32_t window_step = 200;
    std::uint32_t min_region_length = 1000;
    std::uint32_t max_gap = 200;
    std::uint32_t flank_size = 5000;
    std::uint32_t flank_buffer = 200;
    std::uint32_t min_flank_bases = 1000;
    double global_lcr_ratio = 0.2;
    double global_hcr_ratio = 2.5;
    double local_lcr_ratio = 0.5;
    double local_hcr_ratio = 1.7;
    double min_base_fraction = 0.9;
};

struct DepthRegionSummary {
    std::uint64_t lcr_count = 0;
    std::uint64_t hcr_count = 0;
    std::uint64_t lcr_bases = 0;
    std::uint64_t hcr_bases = 0;
    std::uint64_t unreliable_background_count = 0;
};

bool DetectAndWriteDepthRegions(
    const PerBaseSupportTable& support_table,
    double global_depth,
    const DepthRegionConfig& config,
    const std::string& output_path,
    DepthRegionTable& region_table,
    DepthRegionSummary& summary,
    std::string& error_message);

bool AnnotateLcrMapq0Depth(
    const PerBaseSupportTable& support_table,
    DepthRegionTable& region_table,
    double global_depth,
    const DepthRegionConfig& config,
    std::string& error_message);

bool MergeLcrAcrossNGaps(const FastaSummary& fasta,
    DepthRegionTable& regions,
    std::uint64_t& merged_pairs, std::string& error_message);

#endif
