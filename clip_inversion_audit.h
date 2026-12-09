#ifndef RAVEL_CLIP_INVERSION_AUDIT_H
#define RAVEL_CLIP_INVERSION_AUDIT_H
#include "signal_detection.h"
struct SiteChainTable;

struct AcceptedClipInversion {
    std::string contig, clip1_locus, clip2_locus;
    std::uint64_t start = 0, end = 0, support = 0;
};

struct ClipInversionAuditSummary {
    std::vector<AcceptedClipInversion> accepted;

    std::uint64_t clips=0, unresolved_clips=0, pairs=0, passed_pairs=0;
    std::uint64_t observation_pairs=0, threshold=0;
    std::uint64_t multi_destination_clips=0;
};

bool DetectClipInversions(const std::string& bed_path,
    const PerBaseSupportTable& support, const VariantSiteTable& sites,
    double expected_copy_depth, ClipInversionAuditSummary& summary, std::string& error);

struct FinalMisassemblySummary {
    std::uint64_t original_records=0, long_records_removed=0, clip_records_replaced=0;
    std::uint64_t inversions_added=0, long_inversions_skipped=0, final_records=0;
    std::uint64_t multi_chain_merge_groups=0, multi_chain_records_merged=0;
    std::uint64_t short_multi_chains_removed=0;
    std::uint64_t overlap_records_merged=0, contained_records_removed=0;
    std::uint64_t expansions=0, collapses=0, misjoins=0, inversions=0, errors=0;
};

// Input and output may share a path; replace through a temporary file.
// Replace only the exact CHAIN/CLIP
// endpoints of accepted PASS pairs; all final spans must be < 10,000,000 bp.
bool WriteFinalMisassemblyBed(const std::string& original_bed_path,
    const std::vector<AcceptedClipInversion>& accepted_inversions, const std::string& output_bed_path,
    FinalMisassemblySummary& summary, std::string& error,
    const SiteChainTable* chains = nullptr);
#endif
