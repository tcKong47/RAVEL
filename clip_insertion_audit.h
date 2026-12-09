#ifndef RAVEL_CLIP_INSERTION_AUDIT_H
#define RAVEL_CLIP_INSERTION_AUDIT_H
#include "signal_detection.h"
struct ClipInsertionAuditSummary {
    std::uint64_t deferred_sites=0, joint_pairs=0, joint_passed_pairs=0, joint_dropped=0, joint_retained=0, final_intervals=0;
    std::uint64_t pairs = 0, observations = 0, compared = 0, unavailable = 0;
    std::uint64_t passed_pairs = 0, merged_pairs = 0;
    std::uint64_t transferred_reads = 0, residual_clips_removed = 0, same_boundary_removed = 0;
};
// Update BED/site evidence in place. Prefix is only for haplotype-mode output.
bool MergeClipInsertions(const std::string& bed_path,
    const PerBaseSupportTable& support, VariantSiteTable& sites,
    ClipInsertionAuditSummary& summary, std::string& error);
#endif
