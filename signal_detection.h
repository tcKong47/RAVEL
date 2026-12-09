#ifndef RAVEL_SIGNAL_DETECTION_H
#define RAVEL_SIGNAL_DETECTION_H

#include <cstdint>
#include <string>
#include <vector>

#include "process_contigs.h"

// Small insertions do not contradict a long target insertion's reference allele.
inline std::size_t InsertionReferenceNoiseLimit(std::size_t target_length) {
    return target_length < 50 ? 0 : (target_length / 10 < 10 ? target_length / 10 : 10);
}

struct SignalDetectionConfig {
    int threads = 16;
    int ploidy = 1;
    bool haplotype_resolved = false;
    double min_support_fraction = 0.8;
    double global_min_support_fraction = 0.2;
    double absolute_floor_fraction = 0.0;
    std::uint64_t absolute_min_support = 3;
};

enum class VariantSiteType {
    kMismatch = 0,
    kInsertion = 1,
    kDeletion = 2,
    kClip = 3
};

std::size_t AuditBoundedEditDistance(const std::string& a, const std::string& b,
    std::size_t limit);

struct VariantSite {
    std::uint64_t site_id = 0;
    std::uint32_t contig_id = 0;
    VariantSiteType type = VariantSiteType::kMismatch;
    std::uint32_t start = 0;
    std::uint32_t end = 0;
    std::uint32_t boundary = 0;
    bool joint_deferred = false;
    bool joint_output = false;
    char reference_base = 'N';
    char variant_base = 'N';
    std::string variant_sequence;
    std::uint64_t support = 0;
    std::uint64_t local_coverage = 0;
    double local_expected_depth = 0.0;
    std::uint64_t local_min_support = 0;
    std::uint64_t effective_min_support = 0;
    std::uint64_t softclip_count = 0;
    std::uint64_t softclip_bases = 0;
    std::uint64_t hardclip_count = 0;
    std::uint64_t hardclip_bases = 0;
    std::vector<ReadId> variant_read_ids;
    // Other alleles at a short insertion's normalized boundary.
    std::vector<ReadId> insertion_conflict_read_ids;
    std::vector<ReadId> clip_start_read_ids;
    std::vector<ReadId> clip_end_read_ids;
    std::vector<std::size_t> clip_event_indices;
    std::vector<NormalizedClipEvent> joint_clip_observations;
};

struct ContigVariantSites {
    std::string contig_name;
    std::vector<VariantSite> sites;
    std::vector<VariantSite> deferred_ins_clip;
};

struct VariantSiteTable {
    std::vector<ContigVariantSites> contigs;
    std::uint64_t total_sites = 0;
};

struct SignalDetectionSummary {
    double global_depth = 0.0;
    double expected_copy_depth = 0.0;
    double min_support_fraction = 0.0;
    double global_min_support_fraction = 0.0;
    std::uint64_t global_min_support = 0;
    std::uint64_t absolute_floor = 0;

    std::uint64_t mismatch_sites = 0;
    std::uint64_t insertion_sites = 0;
    std::uint64_t deletion_sites = 0;
    std::uint64_t clip_sites = 0;

    std::uint64_t multiallelic_mismatch_sites = 0;
    std::uint64_t multiallelic_insertion_sites = 0;
};

struct StaggeredDeletionSummary {
    std::uint64_t groups = 0;
    std::uint64_t events = 0;
    std::uint64_t normalized_events = 0;
    std::uint64_t deduplicated_events = 0;
};

bool NormalizeStaggeredDeletions(
    const FastaSummary& fasta_summary,
    PerBaseSupportTable& support_table,
    StaggeredDeletionSummary& summary,
    std::string& error_message);

bool DetectSignificantSignals(
    const FastaSummary& fasta_summary,
    const PerBaseSupportTable& support_table,
    double global_depth,
    const SignalDetectionConfig& config,
    VariantSiteTable& site_table,
    SignalDetectionSummary& summary,
    std::string& error_message);

#endif
