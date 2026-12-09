#ifndef RAVEL_NORMAL_SPANNING_AUDIT_H
#define RAVEL_NORMAL_SPANNING_AUDIT_H

#include <cstdint>
#include <string>
#include <vector>

#include "site_pair_analysis.h"

constexpr std::uint32_t kMaxNormalSpanningEventGap = 20000;

struct ChainSupportGap {
    std::string contig;
    std::uint32_t start;
    std::uint32_t end;
};

struct NormalSpanningAuditSummary {
    std::uint64_t local_reference_filtered_pairs = 0;
    std::uint64_t checked_regions = 0;
    std::uint64_t zero_support_intervals = 0;
    std::uint64_t skipped_distant_pairs = 0;
    std::vector<ChainSupportGap> chain_support_gaps;
};

bool AddChainSupportGapsToBed(const std::string& path,
    const NormalSpanningAuditSummary& summary, std::uint64_t& added,
    std::string& error_message, bool internal_rescue = false);

bool RemoveContainedMisassemblyRecords(const std::string& path,
    std::uint64_t& removed, std::uint64_t& retained, std::string& error_message);

bool AnalyzeNormalSpanningSupport(
    const std::string& misassembly_bed_path,
    const PerBaseSupportTable& support_table,
    const VariantSiteTable& site_table,
    const SiteDagTable& dag_table,
    const SiteChainTable& chain_table,
    const DepthRegionTable& depth_regions,
    const LcrMultiBridgeTable& bridges,
    NormalSpanningAuditSummary& summary,
    std::string& error_message,
    std::uint64_t local_reference_threshold = 3);

#endif
