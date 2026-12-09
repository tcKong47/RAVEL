#ifndef RAVEL_SITE_PAIR_ANALYSIS_H
#define RAVEL_SITE_PAIR_ANALYSIS_H

#include <cstdint>
#include <limits>
#include <string>
#include <iosfwd>
#include <utility>
#include <vector>
#include <unordered_set>

#include "depth_regions.h"
#include "process_contigs.h"
#include "signal_detection.h"

class AlignmentReferenceIndex;
// Original site alleles plus exact raw target alleles from the optional track.
// Used for reference conflict checks only; does not change site support.
std::vector<ReadId> ReferenceTargetVariantReads(
    const VariantSite& site, const ContigSupportTrack* mapq0_track = nullptr);
struct ReferenceWindowEvidence {
    std::unordered_set<ReadId> left_variant, right_variant;
    // Actual path identity prevents cross-alignment stitching in local audits.
    std::unordered_set<const AlignmentReferencePath*> eligible_paths, reference_paths;
    std::unordered_set<ReadId> left_reference, right_reference, shared_path_reads;
    std::vector<ReadMatchInterval> reference_path_matches;
    std::unordered_set<ReadId> spanning_reads;
    std::vector<ReadMatchInterval> eligible_path_matches;
    // Whole, individually qualified alignment paths; internal I/D do not split them.
    // Kept separate from matched blocks so existing site/chain logic is unchanged.
    std::vector<ReadMatchInterval> eligible_path_spans, reference_path_spans;
};
ReferenceWindowEvidence CollectReferenceWindowEvidence(
    const ContigSupportTrack& track, const AlignmentReferenceIndex& paths,
    const VariantSite& left, const VariantSite& right,
    std::vector<std::int32_t>& read_bit_index,
    const ContigSupportTrack* mapq0_track = nullptr,
    const AlignmentReferenceIndex* mapq0_paths = nullptr);

constexpr std::uint32_t kMaxSitePairDistance = 10000;
constexpr std::uint32_t kSiteCoreWindowSize = 10000;
constexpr std::uint64_t kMinSitePairCoverage = 5;
constexpr double kMinSitePairLinkageRatio = 0.90;
constexpr std::uint64_t kMinSitePairAltCoverage = 4;
constexpr double kMinSitePairAltFraction = 0.99;
constexpr double kIncomingEdgeRelativeWeight = 0.90;
constexpr double kChainEdgeWeightLambda = 1.0;
constexpr std::uint32_t kLcrClipBoundaryTolerance = 1000;
constexpr std::uint32_t kMaxLcrClipDistance = 150000;
constexpr std::uint32_t kMinSingletonEventLength = 50;
constexpr std::uint32_t kTerminalLcrDistance = 1000;
constexpr std::uint32_t kTerminalMultiChainDistance = 1000;
constexpr std::uint32_t kTerminalClipDistance = 1000;
constexpr std::uint32_t kLcrNearbyEventDistance = 10000;
constexpr std::uint32_t kLcrMultiBoundaryTolerance = 10000;
constexpr double kMinLcrClipSharedFraction = 0.50;
constexpr std::int64_t kMaxLcrClipQueryGap = 1000;
constexpr std::int64_t kMaxLcrClipQueryOverlap = 200;

enum class SiteDagEdgeKind : std::uint8_t { kLocal, kLcrClip };

struct SiteDagNode {
    std::uint64_t site_id = 0;
    std::uint32_t site_index = 0;
    std::uint32_t start = 0;
    std::uint32_t end = 0;
    std::uint32_t position = 0;
    VariantSiteType type = VariantSiteType::kMismatch;
};

struct SiteDagEdge {
    std::uint32_t src_index = 0;
    std::uint32_t dst_index = 0;
    double weight = 0.0;
    std::uint64_t n_cov = 0; // Unique reads callable at both endpoints, always retained.
    std::uint32_t lcr_data_index = std::numeric_limits<std::uint32_t>::max();
    bool active = true;
    SiteDagEdgeKind kind = SiteDagEdgeKind::kLocal;
};

static_assert(sizeof(SiteDagEdge) <= 32, "DAG computation edges must stay compact");

// Sparse metadata: ordinary local edges never allocate one of these records.
struct SiteDagLcrEdgeData {
    std::uint64_t lcr_id = 0;
    std::uint64_t shared_clip_reads = 0;
    double shared_clip_fraction = 0.0;
};

struct ContigSiteDag {
    std::string contig_name;
    std::vector<SiteDagNode> nodes;
    std::vector<SiteDagEdge> edges;
    std::vector<SiteDagLcrEdgeData> lcr_edge_data;
    std::uint32_t index_builds = 0;
    std::vector<std::vector<std::uint32_t> > out_edge_indices;
    std::vector<std::vector<std::uint32_t> > in_edge_indices;
};

struct SiteDagTable {
    std::vector<ContigSiteDag> contigs;
    std::uint64_t total_nodes = 0;
    std::uint64_t total_edges = 0;
};

struct SiteChain {
    std::uint32_t chain_id = 0;
    bool is_singleton = false;
    bool has_lcr_clip_edge = false; // Preserve CLIP-LCR-CLIP evidence for final classification.
    std::vector<std::uint32_t> node_indices;
    std::vector<std::uint32_t> edge_indices;
    double score = 0.0;
    double total_edge_weight = 0.0;
    double average_edge_weight = 0.0;
    std::uint32_t start = 0;
    std::uint32_t end = 0;
    VariantSiteType singleton_type = VariantSiteType::kMismatch;
    std::uint64_t effective_length = 0;
    double reference_support = -1.0; // Unknown, or singleton count / multi-node mean.
};

struct ContigSiteChains {
    std::string contig_name;
    std::vector<SiteChain> multi_node_chains;
    std::vector<SiteChain> reference_filtered_multi_chains;
    std::vector<SiteChain> containment_filtered_multi_chains;
    std::vector<SiteChain> singleton_chains;
    std::vector<std::pair<std::uint32_t, std::uint32_t> > dropped_multi_intervals;
    // Internal high-variant sites rescued from tolerance-based reference DROPs.
    std::vector<std::pair<std::uint32_t, std::uint32_t> > tolerated_high_variant_gaps;
    std::vector<std::uint8_t> filtered_sites;
};

struct SiteChainTable {
    std::vector<ContigSiteChains> contigs;
    std::uint64_t total_multi_node_chains = 0;
    std::uint64_t total_singleton_chains = 0;
};

enum class LcrMultiBridgeKind { kBoth, kLeft, kRight };

struct LcrMultiBridge {
    std::vector<std::uint32_t> left_member_chain_ids;
    std::vector<std::uint32_t> right_member_chain_ids;
    LcrMultiBridgeKind kind = LcrMultiBridgeKind::kBoth;
    std::size_t contig_index = 0;
    std::uint64_t lcr_id = 0;
    std::uint32_t lcr_start = 0;
    std::uint32_t lcr_end = 0;
    std::uint32_t left_chain_id = 0;
    std::uint32_t left_start = 0;
    std::uint32_t left_end = 0;
    std::uint32_t right_chain_id = 0;
    std::uint32_t right_start = 0;
    std::uint32_t right_end = 0;
    std::int64_t left_gap = 0;
    std::int64_t right_gap = 0;
};

struct LcrMultiBridgeTable {
    std::vector<LcrMultiBridge> bridges;
};

struct SitePairAnalysisSummary {
    std::uint64_t windows_processed = 0;
    std::uint64_t site_vectors_built = 0;
    std::uint64_t pairs_evaluated = 0;
    std::uint64_t max_local_reads = 0;
    std::uint64_t candidate_edges = 0;
    std::uint64_t active_edges = 0;
    std::uint64_t index_builds = 0;
    // Includes the final unsuccessful search on each contig. Node scans count
    // actual list entries (including pending removals); full scans show the
    // equivalent old whole-contig work. Edge scans include skipped sources.
    std::uint64_t dp_calls = 0;
    std::uint64_t dp_nodes_scanned = 0;
    std::uint64_t dp_full_scan_nodes = 0;
    std::uint64_t dp_available_nodes = 0;
    std::uint64_t dp_nodes_recomputed = 0;
    std::uint64_t dp_nodes_reused = 0;
    // Incoming-list sizes at all live destinations before the dirty check;
    // equivalent to full recomputation with the existing stable compaction.
    std::uint64_t dp_full_recompute_edge_visits = 0;
    // Outgoing entries inspected while marking live descendants after removal.
    std::uint64_t dp_affected_mark_edges = 0;
    double dp_affected_mark_seconds = 0.0; // Subset of dp_seconds.
    std::uint64_t dp_edges_scanned = 0;
    // Mutually exclusive categories of actual incoming-edge visits. Relaxed
    // means candidate-score evaluation, not necessarily a predecessor update.
    std::uint64_t dp_edges_relaxed = 0;
    std::uint64_t dp_edges_skipped_removed_source = 0;
    std::uint64_t dp_edges_skipped_other = 0;
    // Original incoming degrees for the same available destinations/DP calls.
    std::uint64_t dp_full_edge_scan_equivalent = 0;
    double dp_seconds = 0.0; // Initialization, searches and marking; subset of chain_extract_seconds.
    // Incoming-only restoration after temporary DP compaction; also a subset
    // of chain_extract_seconds, separate from dp_seconds.
    double in_index_restore_seconds = 0.0;
    // Non-overlapping wall times accumulated across contigs/windows.
    double vector_build_seconds = 0.0;
    double pair_build_seconds = 0.0;
    double prune_index_seconds = 0.0;
    double chain_extract_seconds = 0.0;
    double reference_filter_seconds = 0.0;
    double lcr_pair_seconds = 0.0;
    double output_seconds = 0.0;
    double other_seconds = 0.0;
    double total_seconds = 0.0;
    std::uint64_t multi_node_chains = 0;
    std::uint64_t singleton_chains = 0;
    std::uint64_t filtered_short_singletons = 0;
    std::uint64_t filtered_reference_singleton_clips = 0;
    std::uint64_t filtered_reference_multi_chains = 0;
    std::uint64_t filtered_reference_multi_sites = 0;
    std::uint64_t tolerated_high_variant_site_rows = 0;
    std::uint64_t filtered_contained_multi_chains = 0;
    std::uint64_t filtered_contained_multi_sites = 0;
    std::uint64_t filtered_ont_short_two_site_chains = 0;
    double containment_filter_seconds = 0.0;
    std::uint64_t min_reference_support = 0;
    double reference_filter_index_seconds = 0.0;
    double reference_filter_evidence_seconds = 0.0;
    double reference_filter_decision_seconds = 0.0;
    double reference_filter_total_seconds = 0.0;
    std::uint64_t min_concordant_support = 0;
    std::uint64_t lcr_clip_pairs = 0;
};

// Empty pair/DAG output paths disable only those diagnostic files. Pair
// statistics, DAG construction, chain extraction and filtering still run.
bool FilterContainedMultiChains(const ContigSiteDag& dag, ContigSiteChains& chains,
    SitePairAnalysisSummary& summary);

void FilterOntShortTwoSiteChains(const ContigSiteDag& dag,
    const ContigVariantSites& sites, ContigSiteChains& chains,
    bool ont, SitePairAnalysisSummary& summary);

std::uint64_t AdaptiveChainReferenceThreshold(double expected_copy_depth,
    double mean_local_callable_coverage, double effective_ploidy);

bool ComputeAndWriteLocalSitePairStatistics(
    const VariantSiteTable& site_table,
    const PerBaseSupportTable& support_table,
    const DepthRegionTable& depth_regions,
    double expected_copy_depth,
    const std::string& chain_output_path,
    SiteDagTable& dag_table,
    SiteChainTable& chain_table,
    SitePairAnalysisSummary& summary,
    std::string& error_message,
    double effective_ploidy = 1.0,
    bool ont = false);

bool FilterLcrForFinalMisassembly(
    const FastaSummary& fasta_summary,
    DepthRegionTable& depth_regions,
    const SiteChainTable& chain_table,
    double global_depth,
    const DepthRegionConfig& config,
    std::uint64_t& filtered_count,
    std::string& error_message,
    bool haplotype_resolved = false);

void AnnotateLcrSiteBalance(DepthRegionTable& depths, const VariantSiteTable& sites);

bool DetectLcrMultiBridges(
    const FastaSummary& fasta_summary,
    const DepthRegionTable& depth_regions,
    const SiteChainTable& chain_table,
    LcrMultiBridgeTable& bridge_table,
    std::string& error_message,
    bool haplotype_resolved = false);

bool WriteCandidateMisassemblyBed(
    const FastaSummary& fasta_summary,
    const DepthRegionTable& depth_regions,
    const SiteChainTable& chain_table,
    const std::string& output_path,
    std::uint64_t& interval_count,
    std::string& error_message,
    const LcrMultiBridgeTable* bridges = nullptr);

bool AnnotateMisassemblySupport(const std::string& path,
    const VariantSiteTable& sites, const SiteDagTable& dags,
    const SiteChainTable& chains, std::string& error, const PerBaseSupportTable* support = nullptr);

bool FilterMisassemblySupportDifference(const std::string& path, double global_depth,
    std::uint64_t& removed, std::uint64_t& retained, std::string& error);

bool FilterSingletonInsertionReference(const std::string& path, double global_depth,
    std::uint64_t& removed, std::uint64_t& retained, std::string& error);

bool FilterShortStandaloneLcr(const std::string& path, const FastaSummary& fasta,
    const DepthRegionTable& depths, std::uint64_t& checked,
    std::uint64_t& removed, std::uint64_t& retained, std::string& error);

#endif
