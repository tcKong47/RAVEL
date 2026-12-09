#include "site_pair_analysis.h"
#include "alignment_reference.h"
#include "deletion_overlap.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

using DagClock = std::chrono::steady_clock;

double DagElapsedSeconds(DagClock::time_point start) {
    return std::chrono::duration<double>(DagClock::now() - start).count();
}

struct LocalSiteBitVectors {
    const VariantSite* site = NULL;
    std::vector<std::uint64_t> bv1;
    std::vector<std::uint64_t> bv2;
};

const char* SiteTypeName(VariantSiteType type) {
    switch (type) {
        case VariantSiteType::kMismatch: return "MISMATCH";
        case VariantSiteType::kInsertion: return "INSERTION";
        case VariantSiteType::kDeletion: return "DELETION";
        case VariantSiteType::kClip: return "CLIP";
    }
    return "UNKNOWN";
}

std::uint64_t SiteEffectiveLength(const VariantSite& site) {
    switch (site.type) {
        case VariantSiteType::kMismatch: return 1;
        case VariantSiteType::kInsertion: return site.variant_sequence.size();
        case VariantSiteType::kDeletion: return site.end - site.start;
        case VariantSiteType::kClip: return 0;
    }
    return 0;
}

bool FilterShortSingleton(const VariantSite& site) {
    return site.type != VariantSiteType::kClip &&
           SiteEffectiveLength(site) < kMinSingletonEventLength;
}



bool IntervalSpansBoundary(const ReadMatchInterval& interval,
                           std::uint32_t boundary,
                           std::uint32_t tolerance) {
    if (boundary < tolerance) return false;
    const std::uint64_t right =
        static_cast<std::uint64_t>(boundary) + tolerance;
    return interval.start <= boundary - tolerance &&
           static_cast<std::uint64_t>(interval.end) >= right;
}

bool IntervalReliablyObservesSite(const ReadMatchInterval& interval,
                                  const VariantSite& site) {
    switch (site.type) {
        case VariantSiteType::kMismatch:
            return interval.start <= site.boundary &&
                   interval.end > site.boundary;
        case VariantSiteType::kInsertion:
            return IntervalSpansBoundary(
                interval, site.boundary, kInsertionBoundaryTolerance);
        case VariantSiteType::kClip:
            return IntervalSpansBoundary(
                interval, site.boundary, kClipBoundaryTolerance);
        case VariantSiteType::kDeletion:
            return interval.start <= site.start && interval.end >= site.end;
    }
    return false;
}

// One alignment path may contain internal I/D. A deletion reference allele
// must still have matched bases at both ends of the queried reference span.
// A D covering the whole site, N, clipping, or two alignments cannot prove it.
bool PathReliablyObservesSite(const ContigSupportTrack& track,
    const AlignmentReferenceIndex& paths, const AlignmentReferencePath& path,
    const VariantSite& site) {
    if (site.type == VariantSiteType::kInsertion)
        return paths.Observes(path, site.boundary, InsertionReferenceNoiseLimit(site.variant_sequence.size()));
    if (site.type == VariantSiteType::kDeletion && site.end-site.start >= 50)
        return paths.ObservesLongDeletion(path, site.start, site.end,
            InsertionReferenceNoiseLimit(site.end-site.start));
    bool left = false, right = false;
    for (std::size_t i = 0; i < path.block_count; ++i) {
        const auto& block = track.alignment_reference_blocks[path.block_offset + i];
        if (site.type == VariantSiteType::kDeletion) {
            if (site.start >= site.end) return false;
            left |= block.start <= site.start && block.end > site.start;
            right |= block.start < site.end && block.end >= site.end;
        } else {
            ReadMatchInterval m; m.start=block.start; m.end=block.end; m.read_id=path.read_id;
            if (IntervalReliablyObservesSite(m, site)) return true;
        }
    }
    return site.type == VariantSiteType::kDeletion && left && right;
}

void ClearReadBit(ReadId read_id,
                  const std::vector<std::int32_t>& bit_index_by_read_id,
                  std::vector<std::uint64_t>& bits) {
    if (read_id >= bit_index_by_read_id.size()) return;
    const std::int32_t bit_index = bit_index_by_read_id[read_id];
    if (bit_index < 0) return;
    bits[static_cast<std::size_t>(bit_index) >> 6] &=
        ~(std::uint64_t(1) << (static_cast<std::size_t>(bit_index) & 63));
}

void SetReadBit(ReadId read_id,
                const std::vector<std::int32_t>& bit_index_by_read_id,
                std::vector<std::uint64_t>& bits) {
    if (read_id >= bit_index_by_read_id.size()) return;
    const std::int32_t bit_index = bit_index_by_read_id[read_id];
    if (bit_index < 0) return;
    bits[static_cast<std::size_t>(bit_index) >> 6] |=
        std::uint64_t(1) << (static_cast<std::size_t>(bit_index) & 63);
}

void ClearConflictingMismatchReads(
    const ContigSupportTrack& track, const VariantSite& site,
    const std::vector<std::int32_t>& bit_index_by_read_id,
    std::vector<std::uint64_t>& informative_bits) {
    const std::vector<MismatchObservation>& events = track.mismatch_observations;
    std::vector<MismatchObservation>::const_iterator it = std::lower_bound(
        events.begin(), events.end(), site.boundary,
        [](const MismatchObservation& event, std::uint32_t position) {
            return event.position < position;
        });
    while (it != events.end() && it->position == site.boundary) {
        ClearReadBit(it->read_id, bit_index_by_read_id, informative_bits);
        ++it;
    }
}

void ClearConflictingInsertionReads(
    const ContigSupportTrack& track, const VariantSite& site,
    const std::vector<std::int32_t>& bit_index_by_read_id,
    std::vector<std::uint64_t>& informative_bits) {
    const bool short_insertion = !site.variant_sequence.empty() && site.variant_sequence.size() < 50;
    const std::uint32_t tolerance = short_insertion ? 0 : kInsertionSiteTolerance;
    for (ReadId id : site.insertion_conflict_read_ids)
        ClearReadBit(id, bit_index_by_read_id, informative_bits);
    const std::uint32_t low = site.boundary > tolerance
        ? site.boundary - tolerance : 0;
    std::vector<NormalizedInsertionEvent>::const_iterator it = std::lower_bound(
        track.normalized_insertions.begin(), track.normalized_insertions.end(),
        low,
        [](const NormalizedInsertionEvent& event, std::uint32_t boundary) {
            return event.boundary < boundary;
        });
    while (it != track.normalized_insertions.end() &&
           static_cast<std::uint64_t>(it->boundary) <=
               static_cast<std::uint64_t>(site.boundary) +
                   tolerance) {
        if (it->sequence_length > InsertionReferenceNoiseLimit(site.variant_sequence.size()))
            ClearReadBit(it->read_id, bit_index_by_read_id, informative_bits);
        ++it;
    }
}

template<class Visitor>
void VisitLongDeletionConflicts(const ContigSupportTrack& track, const VariantSite& site,
                                Visitor visit, std::uint32_t low = 0,
                                std::uint32_t high = UINT32_MAX) {
    const auto start=std::max(site.start,low);
    const auto end=std::min(site.end,high);
    const auto limit=InsertionReferenceNoiseLimit(site.end-site.start);
    VisitOverlappingDeletions(track, start, end,
        [&](const NormalizedDeletionEvent& e) {
            if (e.end-e.start > limit)
                visit(e.read_id);
        });
    auto it=std::lower_bound(track.normalized_insertions.begin(), track.normalized_insertions.end(), start,
        [](const NormalizedInsertionEvent& e, std::uint32_t p) { return e.boundary<p; });
    for (; it!=track.normalized_insertions.end() && it->boundary<=end && it->boundary<high; ++it)
        if (it->sequence_length>limit) visit(it->read_id);
}

void ClearConflictingDeletionReads(
    const ContigSupportTrack& track, const VariantSite& site,
    const std::vector<std::int32_t>& bit_index_by_read_id,
    std::vector<std::uint64_t>& informative_bits) {
    if (site.end - site.start < 50) {
        VisitOverlappingDeletions(track, site.start, site.end,
            [&](const NormalizedDeletionEvent& e) {
                ClearReadBit(e.read_id, bit_index_by_read_id, informative_bits);
            });
        return;
    }
    VisitLongDeletionConflicts(track, site, [&](ReadId id) {
        ClearReadBit(id, bit_index_by_read_id, informative_bits);
    });
}

void ClearConflictingClipReads(
    const ContigSupportTrack& track, const VariantSite& site,
    const std::vector<std::int32_t>& bit_index_by_read_id,
    std::vector<std::uint64_t>& informative_bits) {
    const std::uint32_t low = site.boundary > kClipBoundaryTolerance
        ? site.boundary - kClipBoundaryTolerance : 0;
    std::vector<NormalizedClipEvent>::const_iterator it = std::lower_bound(
        track.normalized_clips.begin(), track.normalized_clips.end(), low,
        [](const NormalizedClipEvent& event, std::uint32_t boundary) {
            return event.boundary < boundary;
        });
    while (it != track.normalized_clips.end() &&
           static_cast<std::uint64_t>(it->boundary) <=
               static_cast<std::uint64_t>(site.boundary) +
                   kClipBoundaryTolerance) {
        ClearReadBit(it->read_id, bit_index_by_read_id, informative_bits);
        ++it;
    }
}

void ClearSiteConflicts(const ContigSupportTrack& track, const VariantSite& site,
    const std::vector<std::int32_t>& indices, std::vector<std::uint64_t>& bits) {
    switch (site.type) {
        case VariantSiteType::kMismatch: ClearConflictingMismatchReads(track, site, indices, bits); break;
        case VariantSiteType::kInsertion: ClearConflictingInsertionReads(track, site, indices, bits); break;
        case VariantSiteType::kDeletion: ClearConflictingDeletionReads(track, site, indices, bits); break;
        case VariantSiteType::kClip: ClearConflictingClipReads(track, site, indices, bits); break;
    }
}

void BuildSiteBitVectors(
    const ContigSupportTrack& track, const VariantSite& site,
    const std::vector<const ReadMatchInterval*>& active_intervals,
    const std::vector<std::int32_t>& bit_index_by_read_id,
    std::size_t word_count, LocalSiteBitVectors& result,
    const AlignmentReferenceIndex* insertion_paths = nullptr) {
    result.site = &site;
    result.bv1.assign(word_count, 0);
    result.bv2.assign(word_count, 0);
    const bool use_alignment_paths = site.type == VariantSiteType::kInsertion &&
        insertion_paths != nullptr && !insertion_paths->Empty();
    for (std::size_t i = 0; i < active_intervals.size() && !use_alignment_paths; ++i) {
        const ReadMatchInterval& interval = *active_intervals[i];
        if (IntervalReliablyObservesSite(interval, site)) {
            SetReadBit(interval.read_id, bit_index_by_read_id, result.bv1);
        }
    }
    if (site.type == VariantSiteType::kInsertion && insertion_paths != nullptr) {
        for (const auto* path : insertion_paths->Find(site.boundary, InsertionReferenceNoiseLimit(site.variant_sequence.size())))
            SetReadBit(path->read_id, bit_index_by_read_id, result.bv1);
    }
    if (site.type == VariantSiteType::kDeletion && insertion_paths != nullptr && !insertion_paths->Empty()) {
        for (const auto* path : insertion_paths->FindOverlapping(site.start, site.end))
            if (PathReliablyObservesSite(track, *insertion_paths, *path, site))
                SetReadBit(path->read_id, bit_index_by_read_id, result.bv1);
    }
    ClearSiteConflicts(track, site, bit_index_by_read_id, result.bv1);
    for (std::size_t i = 0; i < site.variant_read_ids.size(); ++i) {
        const ReadId read_id = site.variant_read_ids[i];
        SetReadBit(read_id, bit_index_by_read_id, result.bv1);
        SetReadBit(read_id, bit_index_by_read_id, result.bv2);
    }
}

std::uint64_t PopCount(std::uint64_t value) {
#if defined(__GNUC__) || defined(__clang__)
    return static_cast<std::uint64_t>(__builtin_popcountll(value));
#else
    std::uint64_t count = 0;
    while (value != 0) { value &= value - 1; ++count; }
    return count;
#endif
}

struct SitePairCounts {
    std::uint64_t n00 = 0;
    std::uint64_t n01 = 0;
    std::uint64_t n10 = 0;
    std::uint64_t n11 = 0;
    std::uint64_t n_cov = 0;
    std::uint64_t support = 0;
};

SitePairCounts ComputePairCounts(const LocalSiteBitVectors& lhs,
                                 const LocalSiteBitVectors& rhs) {
    SitePairCounts counts;
    for (std::size_t word_i = 0; word_i < lhs.bv1.size(); ++word_i) {
        const std::uint64_t valid = lhs.bv1[word_i] & rhs.bv1[word_i];
        const std::uint64_t lhs_variant = lhs.bv2[word_i];
        const std::uint64_t rhs_variant = rhs.bv2[word_i];
        counts.n00 += PopCount(valid & ~lhs_variant & ~rhs_variant);
        counts.n01 += PopCount(valid & ~lhs_variant & rhs_variant);
        counts.n10 += PopCount(valid & lhs_variant & ~rhs_variant);
        counts.n11 += PopCount(valid & lhs_variant & rhs_variant);
    }
    counts.n_cov = counts.n00 + counts.n01 + counts.n10 + counts.n11;
    counts.support = counts.n00 + counts.n11;
    return counts;
}

// Extra reference evidence for local pairing only. Keep the path, since a
// supplementary alignment of the same read may cover the partner separately.
struct NearDeletionPaths {
    std::vector<const AlignmentReferencePath*> left, right;
};

bool ReadBit(const std::vector<std::uint64_t>& bits, std::size_t index) {
    return (bits[index >> 6] >> (index & 63)) & 1;
}

void CollectNearDeletionPaths(const ContigSupportTrack& track, const AlignmentReferenceIndex& paths,
        const LocalSiteBitVectors& full, const std::vector<std::int32_t>& indices,
        NearDeletionPaths& partial, const ContigSupportTrack* other_track = nullptr) {
    const auto& site = *full.site;
    const auto limit = InsertionReferenceNoiseLimit(site.end - site.start);
    std::unordered_set<ReadId> conflicts;
    VisitLongDeletionConflicts(track, site, [&](ReadId id) { conflicts.insert(id); });
    if (other_track) VisitLongDeletionConflicts(*other_track, site, [&](ReadId id) { conflicts.insert(id); });
    for (const auto* path : paths.FindOverlapping(site.start, site.end)) {
        const auto index = indices[path->read_id];
        if (index < 0 || ReadBit(full.bv1, index) || conflicts.count(path->read_id)) continue;
        if (path->end < site.end && path->natural_end && !path->clipped_end &&
                paths.Observes(*path, site.start, limit)) partial.left.push_back(path);
        if (path->start > site.start && path->natural_start && !path->clipped_start &&
                paths.Observes(*path, site.end, limit)) partial.right.push_back(path);
    }
}

bool PathReachesPartner(const ContigSupportTrack& track, const AlignmentReferenceIndex& paths,
        const AlignmentReferencePath& path, const VariantSite& other, bool variant) {
    if (!variant) return PathReliablyObservesSite(track, paths, path, other);
    if (other.type == VariantSiteType::kClip) {
        const auto near = [&](std::uint32_t p) {
            return std::max(p, other.boundary) - std::min(p, other.boundary) <= kClipBoundaryTolerance;
        };
        return (path.clipped_start && near(path.start)) || (path.clipped_end && near(path.end));
    }
    if (other.type == VariantSiteType::kDeletion) {
        // A subalignment merely spanning the partner coordinates can belong
        // to a different mapping of the same read. Require a compatible D.
        for (std::size_t i = 1; i < path.block_count; ++i) {
            const auto start = track.alignment_reference_blocks[path.block_offset + i - 1].end;
            const auto end = track.alignment_reference_blocks[path.block_offset + i].start;
            if (end > start &&
                    std::max(start, other.start) - std::min(start, other.start) <= kDeletionSiteTolerance &&
                    std::max(end, other.end) - std::min(end, other.end) <= kDeletionSiteTolerance)
                return true;
        }
        return false;
    }
    if (other.type == VariantSiteType::kInsertion)
        return paths.Observes(path, other.boundary, InsertionReferenceNoiseLimit(other.variant_sequence.size()));
    return PathReliablyObservesSite(track, paths, path, other);
}

void AddNearDeletionCounts(const ContigSupportTrack& track, const AlignmentReferenceIndex& paths,
        const std::vector<std::int32_t>& indices, const NearDeletionPaths& lhs,
        const NearDeletionPaths& rhs, const LocalSiteBitVectors& left,
        const LocalSiteBitVectors& right, SitePairCounts& counts,
        std::unordered_set<ReadId>* shared_added = nullptr) {
    // Only disjoint sites have an external, unambiguous near breakpoint.
    if (left.site->end > right.site->start || (lhs.right.empty() && rhs.left.empty())) return;
    std::unordered_set<ReadId> local_added;
    auto& added = shared_added ? *shared_added : local_added;
    const auto add = [&](const AlignmentReferencePath* path, bool deletion_on_left) {
        const auto id = path->read_id;
        if (added.count(id)) return;
        const auto index = indices[id];
        const auto& partner = deletion_on_left ? right : left;
        const bool variant = ReadBit(partner.bv2, index);
        if (ReadBit(partner.bv1, index)) {
            if (!PathReachesPartner(track, paths, *path, *partner.site, variant)) return;
        } else {
            // Two partial DELs can share one path that begins inside the
            // left DEL and ends inside the right DEL.
            if (!deletion_on_left || std::find(rhs.left.begin(), rhs.left.end(), path) == rhs.left.end()) return;
        }
        added.insert(id);
        ++counts.n_cov;
        if (!variant) { ++counts.n00; ++counts.support; }
        else if (deletion_on_left) ++counts.n01;
        else ++counts.n10;
    };
    for (const auto* path : lhs.right) add(path, true);
    for (const auto* path : rhs.left) add(path, false);
}

bool PairPassesLinkageFilter(const SitePairCounts& counts,
                             std::uint64_t min_concordant_support) {
    if (counts.n_cov == 0) return false;
    const double ratio = static_cast<double>(counts.support) /
                         static_cast<double>(counts.n_cov);
    const double alt_fraction = static_cast<double>(counts.n11) /
                                static_cast<double>(counts.n_cov);
    return (counts.n_cov >= kMinSitePairCoverage &&
            (counts.n11 >= min_concordant_support ||
             (counts.n00 >= min_concordant_support && counts.n11 >= 3)) &&
            ratio >= kMinSitePairLinkageRatio) ||
           (counts.n_cov >= kMinSitePairAltCoverage &&
            alt_fraction > kMinSitePairAltFraction);
}

bool PairPassesCoincidentInsertionMismatch(
    const VariantSite& lhs, const VariantSite& rhs,
    const SitePairCounts& counts, std::uint64_t min_concordant_support) {
    if (lhs.type != VariantSiteType::kInsertion ||
        rhs.type != VariantSiteType::kMismatch ||
        lhs.boundary != rhs.boundary || lhs.end != rhs.start ||
        counts.n11 < std::max<std::uint64_t>(5, min_concordant_support) ||
        !PairPassesLinkageFilter(counts, min_concordant_support)) {
        return false;
    }
    const std::size_t max_variant_reads = std::max(
        lhs.variant_read_ids.size(), rhs.variant_read_ids.size());
    return max_variant_reads > 0 &&
        static_cast<double>(counts.n11) /
            static_cast<double>(max_variant_reads) >= 0.8;
}

void InitializeContigDag(const ContigVariantSites& contig_sites,
                         ContigSiteDag& dag) {
    dag = ContigSiteDag{};
    dag.contig_name = contig_sites.contig_name;
    dag.nodes.reserve(contig_sites.sites.size());
    for (std::size_t site_i = 0; site_i < contig_sites.sites.size(); ++site_i) {
        const VariantSite& site = contig_sites.sites[site_i];
        SiteDagNode node;
        node.site_id = site.site_id;
        node.site_index = static_cast<std::uint32_t>(site_i);
        node.start = site.start;
        node.end = site.end;
        node.position = site.boundary;
        node.type = site.type;
        dag.nodes.push_back(node);
    }
}

void AppendDagEdge(std::uint32_t src_index, std::uint32_t dst_index,
                   const SitePairCounts& counts,
                   ContigSiteDag& dag) {
    SiteDagEdge edge;
    edge.src_index = src_index;
    edge.dst_index = dst_index;
    edge.n_cov = counts.n_cov;
    edge.weight = static_cast<double>(counts.support) /
                  static_cast<double>(counts.n_cov);
    dag.edges.push_back(edge);

}

void RebuildDagEdgeIndices(ContigSiteDag& dag) {
    ++dag.index_builds;
    dag.out_edge_indices.assign(
        dag.nodes.size(), std::vector<std::uint32_t>());
    dag.in_edge_indices.assign(
        dag.nodes.size(), std::vector<std::uint32_t>());
    for (std::size_t edge_i = 0; edge_i < dag.edges.size(); ++edge_i) {
        const SiteDagEdge& edge = dag.edges[edge_i];
        if (!edge.active || edge.src_index >= dag.nodes.size() ||
            edge.dst_index >= dag.nodes.size()) {
            continue;
        }
        dag.out_edge_indices[edge.src_index].push_back(
            static_cast<std::uint32_t>(edge_i));
        dag.in_edge_indices[edge.dst_index].push_back(
            static_cast<std::uint32_t>(edge_i));
    }
}

void PruneWeakIncomingEdges(ContigSiteDag& dag) {
    std::vector<double> max_in_weight(dag.nodes.size(), -1.0);
    for (std::size_t edge_i = 0; edge_i < dag.edges.size(); ++edge_i) {
        const SiteDagEdge& edge = dag.edges[edge_i];
        if (!edge.active || edge.dst_index >= dag.nodes.size()) continue;
        max_in_weight[edge.dst_index] = std::max(
            max_in_weight[edge.dst_index], edge.weight);
    }
    for (std::size_t edge_i = 0; edge_i < dag.edges.size(); ++edge_i) {
        SiteDagEdge& edge = dag.edges[edge_i];
        if (!edge.active || edge.dst_index >= dag.nodes.size()) continue;
        const double best = max_in_weight[edge.dst_index];
        if (best >= 0.0 &&
            edge.weight + 1e-12 < best * kIncomingEdgeRelativeWeight) {
            edge.active = false;
        }
    }
    RebuildDagEdgeIndices(dag);
}

class MatchedIntervalIndex {
public:
    explicit MatchedIntervalIndex(const ContigSupportTrack& track)
        : insertion_paths(track), intervals_(track.matched_intervals),
          prefix_max_end_(intervals_.size(), 0) {
        std::uint32_t max_end = 0;
        for (std::size_t i = 0; i < intervals_.size(); ++i) {
            max_end = std::max(max_end, intervals_[i].end);
            prefix_max_end_[i] = max_end;
        }
    }

    void AddOverlapping(std::uint32_t start, std::uint32_t end,
                        std::vector<const ReadMatchInterval*>& out) const {
        const std::vector<ReadMatchInterval>::const_iterator upper =
            std::lower_bound(intervals_.begin(), intervals_.end(), end,
                [](const ReadMatchInterval& interval, std::uint32_t pos) {
                    return interval.start < pos;
                });
        std::size_t i = static_cast<std::size_t>(upper - intervals_.begin());
        while (i > 0) {
            --i;
            if (prefix_max_end_[i] <= start) break;
            if (intervals_[i].end > start) out.push_back(&intervals_[i]);
        }
    }

    AlignmentReferenceIndex insertion_paths;

private:
    const std::vector<ReadMatchInterval>& intervals_;
    std::vector<std::uint32_t> prefix_max_end_;
};

std::uint32_t BoundaryLow(std::uint32_t boundary, std::uint32_t tolerance) {
    return boundary > tolerance ? boundary - tolerance : 0;
}

std::uint32_t BoundaryHigh(std::uint32_t boundary, std::uint32_t tolerance) {
    return static_cast<std::uint32_t>(std::min<std::uint64_t>(
        static_cast<std::uint64_t>(boundary) + tolerance,
        std::numeric_limits<std::uint32_t>::max()));
}

std::vector<std::uint32_t> FindClipCandidates(
    const std::vector<VariantSite>& sites,
    const ContigSiteDag& dag,
    const std::vector<std::uint8_t>& used,
    std::uint32_t boundary,
    ClipSide side) {
    std::vector<std::uint32_t> candidates;
    const std::uint32_t low = BoundaryLow(boundary, kLcrClipBoundaryTolerance);
    std::vector<VariantSite>::const_iterator it =
        std::lower_bound(sites.begin(), sites.end(), low,
            [](const VariantSite& site, std::uint32_t pos) {
                return site.boundary < pos;
            });
    for (; it != sites.end() &&
           static_cast<std::uint64_t>(it->boundary) <=
               static_cast<std::uint64_t>(boundary) + kLcrClipBoundaryTolerance;
         ++it) {
        const std::size_t index = static_cast<std::size_t>(it - sites.begin());
        if (it->type != VariantSiteType::kClip || used[index] ||
            !dag.in_edge_indices[index].empty() ||
            !dag.out_edge_indices[index].empty()) continue;
        const std::vector<ReadId>& reads = side == ClipSide::kAlignmentEnd
            ? it->clip_end_read_ids : it->clip_start_read_ids;
        if (!reads.empty()) candidates.push_back(static_cast<std::uint32_t>(index));
    }
    std::sort(candidates.begin(), candidates.end(),
        [&sites, boundary](std::uint32_t lhs, std::uint32_t rhs) {
            const std::uint32_t a = sites[lhs].boundary;
            const std::uint32_t b = sites[rhs].boundary;
            const std::uint32_t da = a > boundary ? a - boundary : boundary - a;
            const std::uint32_t db = b > boundary ? b - boundary : boundary - b;
            return da != db ? da < db : a < b;
        });
    return candidates;
}

using ClipEventLookup =
    std::unordered_map<ReadId, std::vector<const NormalizedClipEvent*> >;

ClipEventLookup ClipEventsAtSite(
    const ContigSupportTrack& track,
    const VariantSite& site,
    ClipSide side) {
    ClipEventLookup events;
    const std::vector<ReadId>& reads = side == ClipSide::kAlignmentEnd
        ? site.clip_end_read_ids : site.clip_start_read_ids;
    const std::uint32_t low = BoundaryLow(site.boundary, kClipBoundaryTolerance);
    std::vector<NormalizedClipEvent>::const_iterator it =
        std::lower_bound(track.normalized_clips.begin(),
            track.normalized_clips.end(), low,
            [](const NormalizedClipEvent& event, std::uint32_t pos) {
                return event.boundary < pos;
            });
    for (; it != track.normalized_clips.end() &&
           static_cast<std::uint64_t>(it->boundary) <=
               static_cast<std::uint64_t>(site.boundary) + kClipBoundaryTolerance;
         ++it) {
        if (it->side == side &&
            std::binary_search(reads.begin(), reads.end(), it->read_id)) {
            events[it->read_id].push_back(&*it);
        }
    }
    return events;
}

bool QuerySegmentsAgree(
    const NormalizedClipEvent& left,
    const NormalizedClipEvent& right) {
    if (left.reverse != right.reverse ||
        left.query_start >= left.query_end ||
        right.query_start >= right.query_end) return false;
    const std::int64_t gap = left.reverse
        ? left.query_start - right.query_end
        : right.query_start - left.query_end;
    return gap >= -kMaxLcrClipQueryOverlap &&
           gap <= kMaxLcrClipQueryGap;
}

std::uint64_t CountVerifiedSharedClips(
    const ContigSupportTrack& track,
    const VariantSite& left,
    const VariantSite& right) {
    const ClipEventLookup left_events =
        ClipEventsAtSite(track, left, ClipSide::kAlignmentEnd);
    const ClipEventLookup right_events =
        ClipEventsAtSite(track, right, ClipSide::kAlignmentStart);
    std::uint64_t shared = 0;
    for (ClipEventLookup::const_iterator it = left_events.begin();
         it != left_events.end(); ++it) {
        const ClipEventLookup::const_iterator found = right_events.find(it->first);
        if (found == right_events.end()) continue;
        bool agrees = false;
        for (const NormalizedClipEvent* l : it->second) {
            for (const NormalizedClipEvent* r : found->second) {
                if (QuerySegmentsAgree(*l, *r)) {
                    agrees = true;
                    break;
                }
            }
            if (agrees) break;
        }
        if (agrees) ++shared;
    }
    return shared;
}

SitePairCounts ComputeDistantPairCounts(
    const ContigSupportTrack& track,
    const MatchedIntervalIndex& index,
    const VariantSite& left,
    const VariantSite& right,
    std::vector<std::int32_t>& bit_index_by_read_id) {
    std::vector<const ReadMatchInterval*> intervals;
    index.AddOverlapping(BoundaryLow(left.boundary, kClipBoundaryTolerance),
        BoundaryHigh(left.boundary, kClipBoundaryTolerance), intervals);
    index.AddOverlapping(BoundaryLow(right.boundary, kClipBoundaryTolerance),
        BoundaryHigh(right.boundary, kClipBoundaryTolerance), intervals);
    std::vector<ReadId> read_ids;
    for (const ReadMatchInterval* interval : intervals) {
        read_ids.push_back(interval->read_id);
    }
    read_ids.insert(read_ids.end(), left.variant_read_ids.begin(),
                    left.variant_read_ids.end());
    read_ids.insert(read_ids.end(), right.variant_read_ids.begin(),
                    right.variant_read_ids.end());
    std::sort(read_ids.begin(), read_ids.end());
    read_ids.erase(std::unique(read_ids.begin(), read_ids.end()), read_ids.end());
    for (std::size_t i = 0; i < read_ids.size(); ++i) {
        bit_index_by_read_id[read_ids[i]] = static_cast<std::int32_t>(i);
    }
    const std::size_t word_count = (read_ids.size() + 63) / 64;
    LocalSiteBitVectors left_bits;
    LocalSiteBitVectors right_bits;
    BuildSiteBitVectors(track, left, intervals, bit_index_by_read_id,
                        word_count, left_bits);
    BuildSiteBitVectors(track, right, intervals, bit_index_by_read_id,
                        word_count, right_bits);
    const SitePairCounts counts = ComputePairCounts(left_bits, right_bits);
    for (ReadId read_id : read_ids) bit_index_by_read_id[read_id] = -1;
    return counts;
}

std::uint64_t AddLcrClipEdges(
    const ContigSupportTrack& track,
    const std::vector<VariantSite>& sites,
    const ContigDepthRegions& depth_regions,
    double expected_copy_depth,
    std::vector<std::int32_t>& bit_index_by_read_id,
    ContigSiteDag& dag) {
    if (sites.size() < 2 ||
        std::none_of(depth_regions.regions.begin(), depth_regions.regions.end(),
            [](const DepthRegion& region) {
                return region.type == DepthRegionType::kLcr;
            })) return 0;
    const std::uint64_t min_shared = std::max<std::uint64_t>(
        5, static_cast<std::uint64_t>(std::ceil(expected_copy_depth * 0.2)));
    std::vector<std::uint8_t> used(sites.size(), 0);
    std::uint64_t added = 0;
    const MatchedIntervalIndex match_index(track);
    for (const DepthRegion& region : depth_regions.regions) {
        if (region.type != DepthRegionType::kLcr) continue;
        const std::vector<std::uint32_t> left_candidates =
            FindClipCandidates(sites, dag, used, region.start,
                               ClipSide::kAlignmentEnd);
        const std::vector<std::uint32_t> right_candidates =
            FindClipCandidates(sites, dag, used, region.end,
                               ClipSide::kAlignmentStart);
        std::uint32_t best_left = 0;
        std::uint32_t best_right = 0;
        std::uint32_t best_offset = std::numeric_limits<std::uint32_t>::max();
        std::uint64_t best_shared = 0;
        double best_fraction = 0.0;
        bool found = false;
        for (std::uint32_t left_i : left_candidates) {
            const VariantSite& left = sites[left_i];
            for (std::uint32_t right_i : right_candidates) {
                const VariantSite& right = sites[right_i];
                if (right.boundary <= left.boundary) continue;
                const std::uint32_t distance = right.boundary - left.boundary;
                if (distance < kMaxSitePairDistance ||
                    distance > kMaxLcrClipDistance) continue;
                const std::uint32_t left_offset = left.boundary > region.start
                    ? left.boundary - region.start : region.start - left.boundary;
                const std::uint32_t right_offset = right.boundary > region.end
                    ? right.boundary - region.end : region.end - right.boundary;
                const std::uint32_t offset = left_offset + right_offset;
                if (found && offset > best_offset) continue;
                const std::uint64_t shared =
                    CountVerifiedSharedClips(track, left, right);
                const std::size_t min_support = std::min(
                    left.clip_end_read_ids.size(),
                    right.clip_start_read_ids.size());
                const double fraction = static_cast<double>(shared) / min_support;
                if (shared < min_shared ||
                    fraction < kMinLcrClipSharedFraction) continue;
                if (!found || offset < best_offset ||
                    (offset == best_offset && shared > best_shared)) {
                    best_left = left_i;
                    best_right = right_i;
                    best_offset = offset;
                    best_shared = shared;
                    best_fraction = fraction;
                    found = true;
                }
            }
        }
        if (!found) continue;
        const SitePairCounts counts = ComputeDistantPairCounts(
            track, match_index, sites[best_left], sites[best_right],
            bit_index_by_read_id);
        AppendDagEdge(best_left, best_right, counts, dag);
        SiteDagEdge& edge = dag.edges.back();
        edge.kind = SiteDagEdgeKind::kLcrClip;
        SiteDagLcrEdgeData lcr_data;
        lcr_data.lcr_id = region.region_id;
        lcr_data.shared_clip_reads = best_shared;
        lcr_data.shared_clip_fraction = best_fraction;
        edge.lcr_data_index = static_cast<std::uint32_t>(dag.lcr_edge_data.size());
        dag.lcr_edge_data.push_back(lcr_data);
        edge.weight = best_fraction;
        used[best_left] = 1;
        used[best_right] = 1;
        ++added;
    }
    return added;
}

struct BestDagPath {
    std::vector<std::uint32_t> node_indices;
    std::vector<std::uint32_t> edge_indices;
    double score = 0.0;
    bool valid = false;
};

// One workspace per contig, reused for every greedy best-path search.
// Removed nodes retain stale state but are never read as DP predecessors.
struct DagDpWorkspace {
    explicit DagDpWorkspace(const ContigSiteDag& dag)
        : dp(dag.nodes.size(), 0.0), chain_length(dag.nodes.size(), 0),
          predecessor_node(dag.nodes.size(), -1),
          predecessor_edge(dag.nodes.size(), -1),
          original_incoming_counts(dag.nodes.size(), 0),
          dirty(dag.nodes.size(), 1) {
        for (std::size_t i = 0; i < dag.nodes.size(); ++i)
            original_incoming_counts[i] = dag.in_edge_indices[i].size();
        dirty_queue.reserve(dag.nodes.size());
    }

    std::vector<double> dp;
    std::vector<std::uint32_t> chain_length;
    std::vector<std::int32_t> predecessor_node;
    std::vector<std::int32_t> predecessor_edge;
    // Snapshot degrees, not edge lists, for the uncompressed scan equivalent.
    std::vector<std::uint64_t> original_incoming_counts;
    // First search computes every available node. Later searches recompute all
    // live descendants of removed nodes, retaining exact state elsewhere.
    std::vector<std::uint8_t> dirty;
    std::vector<std::uint32_t> dirty_queue;
};

void MarkDagAffectedSuccessors(
    const ContigSiteDag& dag,
    const std::vector<std::uint32_t>& removed_nodes,
    const std::vector<std::uint8_t>& node_available,
    DagDpWorkspace& workspace,
    SitePairAnalysisSummary& summary) {
    workspace.dirty_queue.clear();
    const auto mark_successors = [&](std::uint32_t source) {
        if (source >= dag.out_edge_indices.size()) return;
        const auto& outgoing = dag.out_edge_indices[source];
        summary.dp_affected_mark_edges += outgoing.size();
        for (auto edge_i : outgoing) {
            if (edge_i >= dag.edges.size()) continue;
            const auto& edge = dag.edges[edge_i];
            if (!edge.active || edge.dst_index >= node_available.size() ||
                !node_available[edge.dst_index] || workspace.dirty[edge.dst_index])
                continue;
            workspace.dirty[edge.dst_index] = 1;
            workspace.dirty_queue.push_back(edge.dst_index);
        }
    };
    // All chain nodes have already been removed. Seed from each of them, so
    // skipping a deleted intermediate cannot hide any affected live successor.
    for (auto node_i : removed_nodes) mark_successors(node_i);
    for (std::size_t read = 0; read < workspace.dirty_queue.size(); ++read)
        mark_successors(workspace.dirty_queue[read]);
}

bool IsBetterPathState(double lhs_score, std::uint32_t lhs_length,
                       std::int32_t lhs_predecessor, double rhs_score,
                       std::uint32_t rhs_length,
                       std::int32_t rhs_predecessor) {
    const double epsilon = 1e-12;
    if (lhs_score > rhs_score + epsilon) return true;
    if (lhs_score + epsilon < rhs_score) return false;
    if (lhs_length != rhs_length) return lhs_length > rhs_length;
    return lhs_predecessor >= 0 &&
           (rhs_predecessor < 0 || lhs_predecessor < rhs_predecessor);
}

BestDagPath FindBestMultiNodePath(
    ContigSiteDag& dag,
    const std::vector<std::uint8_t>& node_available,
    std::vector<std::uint32_t>& active_nodes,
    DagDpWorkspace& workspace,
    SitePairAnalysisSummary& summary) {
    BestDagPath result;
    const std::size_t node_count = dag.nodes.size();
    ++summary.dp_calls;
    summary.dp_full_scan_nodes += node_count;
    const std::size_t scan_count = active_nodes.size();
    summary.dp_nodes_scanned += scan_count;
    auto& dp = workspace.dp;
    auto& chain_length = workspace.chain_length;
    auto& predecessor_node = workspace.predecessor_node;
    auto& predecessor_edge = workspace.predecessor_edge;
    std::size_t best_end = node_count;
    double best_score = -1.0;
    std::uint32_t best_length = 0;

    std::size_t retained = 0;
    for (std::size_t read = 0; read < scan_count; ++read) {
        const std::uint32_t node_i = active_nodes[read];
        if (!node_available[node_i]) continue;
        // Stable compaction is fused with DP: retained <= read, so unread
        // entries are untouched and the original topological order is kept.
        active_nodes[retained++] = node_i;
        ++summary.dp_available_nodes;
        auto& incoming = dag.in_edge_indices[node_i];
        const std::size_t incoming_count = incoming.size();
        // Equivalent work of the preceding full-recompute implementation,
        // after its existing incoming-list compaction. Clean lists contain no
        // newly removed sources: any such source would mark this node dirty.
        summary.dp_full_recompute_edge_visits += incoming_count;
        summary.dp_full_edge_scan_equivalent += workspace.original_incoming_counts[node_i];
        if (workspace.dirty[node_i]) {
            ++summary.dp_nodes_recomputed;
            summary.dp_edges_scanned += incoming_count;
            std::uint64_t skipped_removed_source = 0, skipped_other = 0;
            std::size_t retained_incoming = 0;
            dp[node_i] = 1.0;
            chain_length[node_i] = 1;
            // Recompute from scratch, including both backtracking fields.
            predecessor_node[node_i] = -1;
            predecessor_edge[node_i] = -1;
            for (std::size_t in_i = 0; in_i < incoming_count; ++in_i) {
                const std::uint32_t edge_i = incoming[in_i];
                if (edge_i >= dag.edges.size()) {
                    ++skipped_other;
                    continue;
                }
                const SiteDagEdge& edge = dag.edges[edge_i];
                if (!edge.active || edge.src_index >= node_count) {
                    ++skipped_other;
                    continue;
                }
                if (!node_available[edge.src_index]) {
                    ++skipped_removed_source;
                    continue;
                }
                // Retain the exact original scoring/tie order.
                if (retained_incoming != in_i)
                    incoming[retained_incoming] = edge_i;
                ++retained_incoming;
                const double candidate_score = dp[edge.src_index] + 1.0 +
                    kChainEdgeWeightLambda * edge.weight;
                const std::uint32_t candidate_length =
                    chain_length[edge.src_index] + 1;
                if (IsBetterPathState(
                        candidate_score, candidate_length,
                        static_cast<std::int32_t>(edge.src_index), dp[node_i],
                        chain_length[node_i], predecessor_node[node_i])) {
                    dp[node_i] = candidate_score;
                    chain_length[node_i] = candidate_length;
                    predecessor_node[node_i] =
                        static_cast<std::int32_t>(edge.src_index);
                    predecessor_edge[node_i] = static_cast<std::int32_t>(edge_i);
                }
            }
            incoming.resize(retained_incoming);
            // Aggregate once per destination, without per-edge clocks.
            summary.dp_edges_skipped_removed_source += skipped_removed_source;
            summary.dp_edges_skipped_other += skipped_other;
            summary.dp_edges_relaxed += incoming_count - skipped_removed_source - skipped_other;
            workspace.dirty[node_i] = 0;
        } else {
            ++summary.dp_nodes_reused;
        }
        // Every live endpoint still participates in the original ordered fold.
        // In particular, epsilon-based ties must not be replaced by a heap.
        if (chain_length[node_i] < 2) continue;
        const bool better_end = best_end == node_count ||
            IsBetterPathState(
                dp[node_i], chain_length[node_i],
                static_cast<std::int32_t>(node_i), best_score, best_length,
                static_cast<std::int32_t>(best_end));
        if (better_end) {
            best_end = node_i;
            best_score = dp[node_i];
            best_length = chain_length[node_i];
        }
    }
    active_nodes.resize(retained);
    if (best_end == node_count) return result;

    std::int32_t current = static_cast<std::int32_t>(best_end);
    while (current >= 0) {
        result.node_indices.push_back(static_cast<std::uint32_t>(current));
        const std::int32_t edge_i = predecessor_edge[current];
        if (edge_i >= 0) {
            result.edge_indices.push_back(static_cast<std::uint32_t>(edge_i));
        }
        current = predecessor_node[current];
    }
    std::reverse(result.node_indices.begin(), result.node_indices.end());
    std::reverse(result.edge_indices.begin(), result.edge_indices.end());
    result.score = best_score;
    result.valid = result.node_indices.size() >= 2 &&
                   !result.edge_indices.empty();
    return result;
}

SiteChain BuildMultiNodeChain(const ContigSiteDag& dag,
                              const BestDagPath& path,
                              std::uint32_t chain_id) {
    SiteChain chain;
    chain.chain_id = chain_id;
    chain.node_indices = path.node_indices;
    chain.edge_indices = path.edge_indices;
    chain.score = path.score;
    for (std::size_t i = 0; i < chain.edge_indices.size(); ++i) {
        chain.total_edge_weight += dag.edges[chain.edge_indices[i]].weight;
        if (dag.edges[chain.edge_indices[i]].kind == SiteDagEdgeKind::kLcrClip)
            chain.has_lcr_clip_edge = true;
    }
    chain.average_edge_weight = chain.edge_indices.empty() ? 0.0 :
        chain.total_edge_weight /
            static_cast<double>(chain.edge_indices.size());
    chain.start = std::numeric_limits<std::uint32_t>::max();
    chain.end = 0;
    for (std::size_t i = 0; i < chain.node_indices.size(); ++i) {
        const SiteDagNode& node = dag.nodes[chain.node_indices[i]];
        chain.start = std::min(chain.start, node.start);
        chain.end = std::max(chain.end, node.end);
    }
    chain.effective_length = chain.end - chain.start;
    return chain;
}

// Restore only incoming indices after their temporary DP compaction. Existing
// capacity is sufficient; outgoing indices, edge records and index_builds stay
// unchanged. Use the same membership/order as RebuildDagEdgeIndices.
void RestoreDagIncomingIndices(ContigSiteDag& dag) {
    for (auto& incoming : dag.in_edge_indices) incoming.clear();
    for (std::size_t edge_i = 0; edge_i < dag.edges.size(); ++edge_i) {
        const auto& edge = dag.edges[edge_i];
        if (!edge.active || edge.src_index >= dag.nodes.size() ||
            edge.dst_index >= dag.nodes.size()) continue;
        dag.in_edge_indices[edge.dst_index].push_back(
            static_cast<std::uint32_t>(edge_i));
    }
}

void AddSingletonChain(std::size_t node_i, const ContigSiteDag& dag,
                       const ContigVariantSites& contig_sites, ContigSiteChains& chains,
                       SitePairAnalysisSummary& summary, std::uint32_t& next_chain_id) {
    const VariantSite& site =
        contig_sites.sites[dag.nodes[node_i].site_index];
    if (FilterShortSingleton(site)) {
        ++summary.filtered_short_singletons;
        chains.filtered_sites[dag.nodes[node_i].site_index] = 1;
        return;
    }
    SiteChain chain;
    chain.chain_id = next_chain_id++;
    chain.is_singleton = true;
    chain.node_indices.push_back(static_cast<std::uint32_t>(node_i));
    chain.score = 1.0;
    chain.start = dag.nodes[node_i].start;
    chain.end = dag.nodes[node_i].end;
    chain.singleton_type = site.type;
    chain.effective_length = SiteEffectiveLength(site);
    chains.singleton_chains.push_back(chain);
}

void ExtractContigChains(ContigSiteDag& dag,
                         const ContigVariantSites& contig_sites,
                         ContigSiteChains& chains,
                         SitePairAnalysisSummary& summary) {
    chains = ContigSiteChains{};
    chains.contig_name = dag.contig_name;
    chains.filtered_sites.assign(contig_sites.sites.size(), 0);
    std::vector<std::uint8_t> node_available(dag.nodes.size(), 1);
    std::uint32_t next_chain_id = 1;
    for (std::size_t edge_i = 0; edge_i < dag.edges.size(); ++edge_i) {
        const SiteDagEdge& edge = dag.edges[edge_i];
        if (!edge.active || edge.kind != SiteDagEdgeKind::kLcrClip ||
            !node_available[edge.src_index] ||
            !node_available[edge.dst_index]) continue;
        BestDagPath path;
        path.node_indices.push_back(edge.src_index);
        path.node_indices.push_back(edge.dst_index);
        path.edge_indices.push_back(static_cast<std::uint32_t>(edge_i));
        path.score = 2.0 + edge.weight;
        path.valid = true;
        chains.multi_node_chains.push_back(
            BuildMultiNodeChain(dag, path, next_chain_id++));
        node_available[edge.src_index] = 0;
        node_available[edge.dst_index] = 0;
    }
    // Keep the one-time allocation in the DP timing, as it was before reuse.
    const auto workspace_start = DagClock::now();
    DagDpWorkspace workspace(dag);
    std::vector<std::uint32_t> active_nodes;
    active_nodes.reserve(dag.nodes.size());
    for (std::size_t node_i = 0; node_i < dag.nodes.size(); ++node_i) {
        if (node_available[node_i]) active_nodes.push_back(static_cast<std::uint32_t>(node_i));
    }
    summary.dp_seconds += DagElapsedSeconds(workspace_start);
    while (true) {
        const auto dp_start = DagClock::now();
        const BestDagPath path = FindBestMultiNodePath(
            dag, node_available, active_nodes, workspace, summary);
        summary.dp_seconds += DagElapsedSeconds(dp_start);
        if (!path.valid) break;
        chains.multi_node_chains.push_back(
            BuildMultiNodeChain(dag, path, next_chain_id++));
        for (std::size_t i = 0; i < path.node_indices.size(); ++i) {
            node_available[path.node_indices[i]] = 0;
        }
        const auto mark_start = DagClock::now();
        MarkDagAffectedSuccessors(dag, path.node_indices, node_available,
                                  workspace, summary);
        const double mark_seconds = DagElapsedSeconds(mark_start);
        summary.dp_affected_mark_seconds += mark_seconds;
        summary.dp_seconds += mark_seconds;
    }
    for (std::size_t node_i = 0; node_i < dag.nodes.size(); ++node_i) {
        if (!node_available[node_i]) continue;
        AddSingletonChain(node_i, dag, contig_sites, chains, summary, next_chain_id);
    }
    // The returned DAG must retain its original complete adjacency. Account for
    // restoration in chain_extract_seconds, separately from DP search time.
    const auto restore_start = DagClock::now();
    RestoreDagIncomingIndices(dag);
    summary.in_index_restore_seconds += DagElapsedSeconds(restore_start);
}

std::unordered_set<ReadId> WindowReferenceReads(
    const ContigSupportTrack& track, const MatchedIntervalIndex& index,
    const VariantSite& lhs, const VariantSite& rhs,
    std::vector<std::int32_t>& bit_index_by_read_id) {
    std::vector<const ReadMatchInterval*> spanning;
    std::vector<ReadId> read_ids;
    std::vector<ReadMatchInterval> path_matches;
    if (!index.insertion_paths.Empty()) {
        const auto observes = [&](const AlignmentReferencePath& path, const VariantSite& site) {
            return PathReliablyObservesSite(track, index.insertion_paths, path, site);
        };
        for (const auto* path : index.insertion_paths.FindOverlapping(lhs.start, lhs.end)) {
            if (path->read_id >= bit_index_by_read_id.size() ||
                !observes(*path, lhs) || !observes(*path, rhs)) continue;
            read_ids.push_back(path->read_id);
            for (std::size_t i = 0; i < path->block_count; ++i) {
                const auto& b = track.alignment_reference_blocks[path->block_offset + i];
                ReadMatchInterval match;
                match.start = b.start; match.end = b.end; match.read_id = path->read_id;
                if (IntervalReliablyObservesSite(match, lhs) ||
                    IntervalReliablyObservesSite(match, rhs)) path_matches.push_back(match);
            }
        }
    } else {
        // Conservative fallback for synthetic support tables without CIGAR paths.
        // Never stitch separate match intervals on this fallback path.
        std::vector<const ReadMatchInterval*> overlapping;
        index.AddOverlapping(lhs.start, lhs.end, overlapping);
        for (const auto* interval : overlapping) {
            if (IntervalReliablyObservesSite(*interval, lhs) &&
                IntervalReliablyObservesSite(*interval, rhs) &&
                interval->read_id < bit_index_by_read_id.size()) {
                spanning.push_back(interval);
                read_ids.push_back(interval->read_id);
            }
        }
    }
    for (const auto& match : path_matches) spanning.push_back(&match);
    std::sort(read_ids.begin(), read_ids.end());
    read_ids.erase(std::unique(read_ids.begin(), read_ids.end()), read_ids.end());
    for (std::size_t i = 0; i < read_ids.size(); ++i) {
        bit_index_by_read_id[read_ids[i]] = static_cast<std::int32_t>(i);
    }
    const std::size_t words = (read_ids.size() + 63) / 64;
    LocalSiteBitVectors lhs_bits, rhs_bits;
    BuildSiteBitVectors(track, lhs, spanning, bit_index_by_read_id,
                        words, lhs_bits, &index.insertion_paths);
    BuildSiteBitVectors(track, rhs, spanning, bit_index_by_read_id,
                        words, rhs_bits, &index.insertion_paths);
    std::unordered_set<ReadId> reference_reads;
    for (std::size_t i = 0; i < read_ids.size(); ++i) {
        const std::uint64_t mask = std::uint64_t(1) << (i & 63);
        const std::size_t word = i >> 6;
        if ((lhs_bits.bv1[word] & rhs_bits.bv1[word] & mask) &&
            !(lhs_bits.bv2[word] & mask) &&
            !(rhs_bits.bv2[word] & mask)) {
            reference_reads.insert(read_ids[i]);
        }
        bit_index_by_read_id[read_ids[i]] = -1;
    }
    return reference_reads;
}

// MAPQ=0 has raw observations but does not participate in site discovery.
// Recognize exact target alleles for the callable denominator only. Other
// alleles/ambiguous offsets still veto reference support through the ordinary
// conflict rules; they are never promoted to reference by absence from a site.
std::vector<ReadId> RawTargetVariantReads(const ContigSupportTrack& track,
                                        const VariantSite& site) {
    std::vector<ReadId> ids;
    switch (site.type) {
        case VariantSiteType::kMismatch: {
            auto it = std::lower_bound(track.mismatch_observations.begin(), track.mismatch_observations.end(), site.boundary,
                [](const MismatchObservation& e, std::uint32_t p) { return e.position < p; });
            for (; it != track.mismatch_observations.end() && it->position == site.boundary; ++it)
                if (it->observed_base == site.variant_base) ids.push_back(it->read_id);
            break;
        }
        case VariantSiteType::kInsertion: {
            auto it = std::lower_bound(track.normalized_insertions.begin(), track.normalized_insertions.end(), site.boundary,
                [](const NormalizedInsertionEvent& e, std::uint32_t p) { return e.boundary < p; });
            for (; it != track.normalized_insertions.end() && it->boundary == site.boundary; ++it)
                if (!site.variant_sequence.empty() && it->sequence_length == site.variant_sequence.size() &&
                    static_cast<std::size_t>(it->sequence_offset) + it->sequence_length <= track.insertion_sequence_pool.size() &&
                    std::equal(site.variant_sequence.begin(), site.variant_sequence.end(),
                               track.insertion_sequence_pool.begin() + it->sequence_offset)) ids.push_back(it->read_id);
            break;
        }
        case VariantSiteType::kDeletion: {
            auto it = std::lower_bound(track.normalized_deletions.begin(), track.normalized_deletions.end(), site.start,
                [](const NormalizedDeletionEvent& e, std::uint32_t p) { return e.start < p; });
            for (; it != track.normalized_deletions.end() && it->start == site.start; ++it)
                if (it->end == site.end) ids.push_back(it->read_id);
            break;
        }
        case VariantSiteType::kClip: {
            auto it = std::lower_bound(track.normalized_clips.begin(), track.normalized_clips.end(),
                BoundaryLow(site.boundary, kClipBoundaryTolerance),
                [](const NormalizedClipEvent& e, std::uint32_t p) { return e.boundary < p; });
            for (; it != track.normalized_clips.end() && it->boundary <= BoundaryHigh(site.boundary, kClipBoundaryTolerance); ++it)
                ids.push_back(it->read_id);
            break;
        }
    }
    return ids;
}

struct ChainReferenceWindow {
    std::unordered_set<ReadId> ge1_reference, zero_reference, reference;
    std::uint64_t n_cov = 0;
};

// Per-contig indexes borrow the two sparse tracks; no merged event/path copy.
// Used by chain/singleton reference filtering and their audits; site discovery
// and DAG construction remain on the primary track.
class ChainReferenceEvidenceIndex {
public:
    const ContigSupportTrack& track;
    const ContigSupportTrack* zero;
    MatchedIntervalIndex primary;
    std::unique_ptr<MatchedIntervalIndex> auxiliary;

    ChainReferenceEvidenceIndex(const ContigSupportTrack& t, const ContigSupportTrack* z)
        : track(t), zero(z), primary(t), auxiliary(z ? new MatchedIntervalIndex(*z) : nullptr) {}

    ChainReferenceWindow Collect(const VariantSite& left, const VariantSite& right,
                                std::vector<std::int32_t>& indices) const {
        ChainReferenceWindow result;
        result.ge1_reference = WindowReferenceReads(track, primary, left, right, indices);
        result.reference = result.ge1_reference;
        if (!zero) return result; // Legacy caller retains its DAG n_cov.
        result.zero_reference = WindowReferenceReads(*zero, *auxiliary, left, right, indices);
        result.reference.insert(result.zero_reference.begin(), result.zero_reference.end());

        std::vector<const ReadMatchInterval*> main_matches, zero_matches;
        const auto start = std::min(left.start, right.start), end = std::max(left.end, right.end);
        primary.AddOverlapping(start, end, main_matches);
        auxiliary->AddOverlapping(start, end, zero_matches);
        const auto left_alt = RawTargetVariantReads(*zero, left);
        const auto right_alt = RawTargetVariantReads(*zero, right);
        std::vector<ReadId> ids;
        for (const auto* m : main_matches) ids.push_back(m->read_id);
        for (const auto* m : zero_matches) ids.push_back(m->read_id);
        // Variant reads can have no matched block inside a long DEL.
        for (const auto* v : {&left.variant_read_ids, &right.variant_read_ids, &left_alt, &right_alt})
            ids.insert(ids.end(), v->begin(), v->end());
        ids.insert(ids.end(), result.reference.begin(), result.reference.end());
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        ids.erase(std::lower_bound(ids.begin(), ids.end(), indices.size()), ids.end());
        for (std::size_t i = 0; i < ids.size(); ++i) indices[ids[i]] = i;
        const auto words = (ids.size() + 63) / 64;
        const auto state = [&](const VariantSite& site, const std::vector<ReadId>& raw_alt) {
            LocalSiteBitVectors a, b;
            BuildSiteBitVectors(track, site, main_matches, indices, words, a, &primary.insertion_paths);
            BuildSiteBitVectors(*zero, site, zero_matches, indices, words, b, &auxiliary->insertion_paths);
            for (std::size_t w = 0; w < words; ++w) {
                a.bv1[w] |= b.bv1[w];
                a.bv2[w] |= b.bv2[w];
            }
            // An alternate mapping of the same read must not restore reference
            // support vetoed by an observation in the other MAPQ track.
            ClearSiteConflicts(track, site, indices, a.bv1);
            ClearSiteConflicts(*zero, site, indices, a.bv1);
            for (auto id : raw_alt) SetReadBit(id, indices, a.bv2);
            for (std::size_t w = 0; w < words; ++w) a.bv1[w] |= a.bv2[w];
            return a;
        };
        const auto l = state(left, left_alt), r = state(right, right_alt);
        auto counts = ComputePairCounts(l, r);
        std::unordered_set<ReadId> added_partial;
        const auto add_partial = [&](const ContigSupportTrack& t, const MatchedIntervalIndex& index,
                                     const ContigSupportTrack& other) {
            NearDeletionPaths lp, rp;
            if (left.type == VariantSiteType::kDeletion && left.end - left.start >= 50)
                CollectNearDeletionPaths(t, index.insertion_paths, l, indices, lp, &other);
            if (right.type == VariantSiteType::kDeletion && right.end - right.start >= 50)
                CollectNearDeletionPaths(t, index.insertion_paths, r, indices, rp, &other);
            AddNearDeletionCounts(t, index.insertion_paths, indices, lp, rp, l, r, counts, &added_partial);
        };
        add_partial(track, primary, *zero);
        add_partial(*zero, *auxiliary, track);
        result.n_cov = counts.n_cov;
        for (auto it = result.reference.begin(); it != result.reference.end();) {
            const auto bit = *it < indices.size() ? indices[*it] : -1;
            if (bit < 0 || !ReadBit(l.bv1, bit) || !ReadBit(r.bv1, bit) ||
                ReadBit(l.bv2, bit) || ReadBit(r.bv2, bit)) it = result.reference.erase(it);
            else ++it;
        }
        for (auto id : ids) indices[id] = -1;
        return result;
    }
};

bool FilterSingletonClips(const ContigSupportTrack& track, const ContigVariantSites& sites,
    const ContigSiteDag& dag,
    std::uint64_t threshold, std::vector<std::int32_t>& bits,
    ContigSiteChains& chains, bool ont) {
    AlignmentReferenceIndex paths(track);
    std::vector<const VariantSite*> sorted;
    for (const auto& s : sites.sites) sorted.push_back(&s);
    std::sort(sorted.begin(), sorted.end(), [](const VariantSite* a, const VariantSite* b) {
        return a->start < b->start;
    });
    std::vector<std::uint32_t> max_end;
    for (const auto* s : sorted)
        max_end.push_back(std::max(s->end, max_end.empty() ? 0u : max_end.back()));
    std::vector<const VariantSite*> clip_by_boundary;
    for (const auto& s : sites.sites)
        if (s.type==VariantSiteType::kClip) clip_by_boundary.push_back(&s);
    std::sort(clip_by_boundary.begin(),clip_by_boundary.end(),
        [](const VariantSite* a,const VariantSite* b){return a->boundary<b->boundary;});
    std::vector<SiteChain> retained;
    for (auto& chain : chains.singleton_chains) {
        if (chain.singleton_type != VariantSiteType::kClip) { retained.push_back(chain); continue; }
        const auto site_index=dag.nodes[chain.node_indices.front()].site_index;
        const auto& clip=sites.sites[site_index];
        constexpr std::uint32_t kReferenceSiteRadius = 100;
        std::uint32_t left_radius=kReferenceSiteRadius, right_radius=kReferenceSiteRadius;
        const VariantSite* left_limit=nullptr;
        const VariantSite* right_limit=nullptr;
        const auto candidate_low=clip.boundary>kReferenceSiteRadius ? clip.boundary-kReferenceSiteRadius:0;
        auto candidate=std::lower_bound(clip_by_boundary.begin(),clip_by_boundary.end(),candidate_low,
            [](const VariantSite* s,std::uint32_t p){return s->boundary<p;});
        for (;candidate!=clip_by_boundary.end() &&
             static_cast<std::uint64_t>((*candidate)->boundary)<=static_cast<std::uint64_t>(clip.boundary)+kReferenceSiteRadius;
             ++candidate) {
            const auto* other=*candidate;
            if (ont || other==&clip || other->support<=clip.support || other->boundary==clip.boundary) continue;
            const bool same_direction=(!clip.clip_start_read_ids.empty() && !other->clip_start_read_ids.empty()) ||
                (!clip.clip_end_read_ids.empty() && !other->clip_end_read_ids.empty());
            if (!same_direction) continue;
            if (other->boundary<clip.boundary && (!left_limit || other->boundary>left_limit->boundary))
                left_limit=other;
            if (other->boundary>clip.boundary && (!right_limit || other->boundary<right_limit->boundary))
                right_limit=other;
        }
        if (left_limit) left_radius=clip.boundary-left_limit->boundary-1;
        if (right_limit) right_radius=right_limit->boundary-clip.boundary-1;
        const auto low=clip.boundary>left_radius ? clip.boundary-left_radius:0;
        // Half-open: retain positions through strong_boundary-1, exclude strong_boundary.
        // Without a limiter preserve the original [p-100,p+100) convention.
        const auto high=static_cast<std::uint32_t>(std::min<std::uint64_t>(track.contig_length,
            right_limit ? right_limit->boundary : static_cast<std::uint64_t>(clip.boundary)+right_radius));
        // ONT mode counts only geometrically spanning paths, without allele checks.
        std::vector<const VariantSite*> nearby;
        if (!ont) nearby.push_back(&clip);
        auto upper=std::lower_bound(sorted.begin(),sorted.end(),high,
            [](const VariantSite* s,std::uint32_t end) { return s->start<end; });
        std::size_t pos=upper-sorted.begin();
        while (pos) {
            --pos;
            if (max_end[pos]<=low) break;
            if (!ont && sorted[pos]!=&clip && sorted[pos]!=left_limit && sorted[pos]!=right_limit && sorted[pos]->end>low) nearby.push_back(sorted[pos]);
        }
        // A DEL extending beyond the CLIP window contributes only local evidence.
        std::map<const VariantSite*, std::unordered_set<ReadId>> local_del_conflicts;
        for (const auto* s : nearby) {
            if (s->type != VariantSiteType::kDeletion || s->end-s->start < 50 ||
                (s->start >= low && s->end < high)) continue;
            auto& excluded=local_del_conflicts[s];
            excluded.insert(s->variant_read_ids.begin(),s->variant_read_ids.end());
            VisitLongDeletionConflicts(track,*s,[&](ReadId id){ excluded.insert(id); },low,high);
        }
        std::map<ReadId,std::string> decisions;
        std::unordered_set<ReadId> spanning, reference;
        // Every related site must be observable on the same path, not another SA record.
        for (const auto* path : paths.FindOverlapping(low,high)) {
            const auto id=path->read_id;
            if (id>=bits.size()) continue;
            if (!paths.Observes(*path,clip.boundary)) {
                if (!decisions.count(id)) decisions[id]="NOT_SPANNING";
                continue;
            }
            spanning.insert(id);
            std::string decision="REFERENCE_SUPPORT";
            bits[id]=0;
            for (const auto* s : nearby) {
                const auto local=local_del_conflicts.find(s);
                if (local!=local_del_conflicts.end()) {
                    const auto noise=InsertionReferenceNoiseLimit(s->end-s->start);
                    if (local->second.count(id)) {
                        decision="VARIANT_OR_CONFLICT:"+std::to_string(s->site_id);
                        break;
                    }
                    if ((s->start>=low && !paths.Observes(*path,s->start,noise)) ||
                        (s->end<high && !paths.Observes(*path,s->end,noise))) {
                        decision="UNINFORMATIVE_SITE:"+std::to_string(s->site_id);
                        break;
                    }
                    continue;
                }
                bool observes=false;
                if (s->type==VariantSiteType::kClip || s->type==VariantSiteType::kInsertion)
                    observes=paths.Observes(*path,s->boundary, InsertionReferenceNoiseLimit(s->variant_sequence.size()));
                else if (s->type==VariantSiteType::kDeletion)
                    observes=PathReliablyObservesSite(track,paths,*path,*s);
                else for (std::size_t j=0;j<path->block_count;++j) {
                    const auto& b=track.alignment_reference_blocks[path->block_offset+j];
                    ReadMatchInterval m; m.start=b.start; m.end=b.end; m.read_id=id;
                    if (IntervalReliablyObservesSite(m,*s)) { observes=true; break; }
                }
                if (!observes) { decision="UNINFORMATIVE_SITE:"+std::to_string(s->site_id); break; }
                // Geometry was verified above. Reuse site-specific allele/conflict rules.
                ReadMatchInterval evidence; evidence.read_id=id;
                evidence.start=0; evidence.end=static_cast<std::uint32_t>(track.contig_length);
                std::vector<const ReadMatchInterval*> active{&evidence};
                LocalSiteBitVectors state;
                BuildSiteBitVectors(track,*s,active,bits,1,state);
                if ((state.bv2[0]&1) || !(state.bv1[0]&1)) {
                    decision=(s->type==VariantSiteType::kClip ? "CLIP_CONFLICT:" : "VARIANT_OR_CONFLICT:")+
                        std::to_string(s->site_id); break;
                }
            }
            bits[id]=-1;
            if (decision=="REFERENCE_SUPPORT") reference.insert(id);
            if (!reference.count(id)) decisions[id]=decision;
            else decisions[id]="REFERENCE_SUPPORT";
        }
        const bool drop=reference.size()>=threshold;
        chain.reference_support=reference.size();
        if (drop) chains.filtered_sites[site_index]=1;
        else retained.push_back(chain);
    }
    chains.singleton_chains.swap(retained);
    return true;
}

// At least 99% of sites meet their reference minimum OR at most one fails.
// Integer division gives the exact inclusive 1% limit without rounding error.
bool ReferenceChainDropEligible(std::size_t node_count, std::size_t low_sites,
    double mean_reference, std::uint64_t threshold) {
    return node_count > 0 && low_sites <= node_count &&
        (low_sites <= 1 || low_sites <= node_count / 100) &&
        mean_reference >= threshold;
}

bool SparseReferenceChainDropEligible(const std::vector<std::uint64_t>& n_ref,
    bool allowed_types, double mean_distance, bool has_lcr_clip) {
    return !has_lcr_clip && allowed_types && n_ref.size() >= 2 &&
        mean_distance > 5000.0 &&
        std::all_of(n_ref.begin(), n_ref.end(), [](std::uint64_t n) { return n >= 1; });
}

std::vector<std::uint64_t> LocalReferenceMinima(const std::vector<std::uint32_t>& starts) {
    std::vector<std::uint64_t> minima(starts.size(), 3);
    for (std::size_t i=1; i<starts.size(); ++i) {
        if (static_cast<std::int64_t>(starts[i])-starts[i-1] > 5000) {
            minima[i-1]=2;
            minima[i]=2;
        }
    }
    return minima;
}

struct PartialDeletionRead {
    ReadId id;
    bool left;
    std::uint64_t bases;
    std::vector<std::pair<std::uint32_t, std::uint32_t>> blocks;
};

std::uint64_t SharedCoveredBases(const PartialDeletionRead& left, const PartialDeletionRead& right) {
    std::uint64_t shared = 0;
    std::size_t i = 0, j = 0;
    while (i < left.blocks.size() && j < right.blocks.size()) {
        const auto& a = left.blocks[i];
        const auto& b = right.blocks[j];
        const auto start = std::max(a.first, b.first);
        const auto end = std::min(a.second, b.second);
        if (start < end) shared += end - start;
        if (a.second <= b.second) ++i;
        else ++j;
    }
    return shared;
}

std::size_t PartialDeletionSupport(const ContigSupportTrack& track, const AlignmentReferenceIndex& paths,
                                   const VariantSite& site, const std::unordered_set<ReadId>& full_reads,
                                   const ContigSupportTrack* zero = nullptr,
                                   const AlignmentReferenceIndex* zero_paths = nullptr) {
    const auto length = site.end - site.start;
    const auto limit = InsertionReferenceNoiseLimit(length);
    std::unordered_set<ReadId> excluded(site.variant_read_ids.begin(), site.variant_read_ids.end());
    VisitLongDeletionConflicts(track, site, [&](ReadId id) { excluded.insert(id); });
    if (zero) VisitLongDeletionConflicts(*zero, site, [&](ReadId id) { excluded.insert(id); });
    std::map<ReadId, PartialDeletionRead> best;
    const auto collect = [&](const ContigSupportTrack& track, const AlignmentReferenceIndex& paths) {
        for (const auto* path : paths.FindOverlapping(site.start, site.end)) {
            if (excluded.count(path->read_id) || full_reads.count(path->read_id)) continue;
            const bool left = paths.Observes(*path, site.start, limit);
            const bool right = paths.Observes(*path, site.end, limit);
            if (left == right) continue;
            PartialDeletionRead read{path->read_id, left, 0, {}};
            for (std::size_t i = 0; i < path->block_count; ++i) {
                const auto& block = track.alignment_reference_blocks[path->block_offset + i];
                const auto start = std::max(site.start, block.start);
                const auto end = std::min(site.end, block.end);
                if (start < end) {
                    read.blocks.emplace_back(start, end);
                    read.bases += end - start;
                }
            }
            auto it = best.find(read.id);
            if (it == best.end() || read.bases > it->second.bases ||
                (read.bases == it->second.bases && read.left && !it->second.left))
                best[read.id] = std::move(read);
        }
    };
    collect(track, paths);
    if (zero && zero_paths) collect(*zero, *zero_paths);
    std::vector<PartialDeletionRead> left, right;
    for (auto& entry : best)
        (entry.second.left ? left : right).push_back(std::move(entry.second));
    std::sort(left.begin(), left.end(), [](const PartialDeletionRead& a, const PartialDeletionRead& b) {
        return a.bases != b.bases ? a.bases > b.bases : a.id < b.id;
    });
    std::sort(right.begin(), right.end(), [](const PartialDeletionRead& a, const PartialDeletionRead& b) {
        return a.bases != b.bases ? a.bases < b.bases : a.id < b.id;
    });
    const std::uint64_t required = 9ULL * length / 10 + 1;
    std::size_t count = 0;
    for (const auto& a : left) {
        if (a.bases >= required) {
            ++count;
            continue;
        }
        auto it = std::lower_bound(right.begin(), right.end(), required - a.bases,
            [](const PartialDeletionRead& r, std::uint64_t n) { return r.bases < n; });
        for (; it != right.end(); ++it) {
            if (a.bases + it->bases - SharedCoveredBases(a, *it) >= required) {
                right.erase(it);
                ++count;
                break;
            }
        }
    }
    return count;
}

bool FilterReferenceSupportedChains(
    const ContigSupportTrack& track,
    const ContigSupportTrack* mapq0_track, const ContigVariantSites& contig_sites, const ContigSiteDag& dag,
    double expected_copy_depth, double effective_ploidy,
    std::vector<std::int32_t>& bit_index_by_read_id,
    ContigSiteChains& chains, SitePairAnalysisSummary& summary) {
    typedef std::chrono::steady_clock Clock;
    const Clock::time_point filter_start = Clock::now();
    const ChainReferenceEvidenceIndex evidence(track, mapq0_track);
    const auto& index = evidence.primary;
    summary.reference_filter_index_seconds +=
        std::chrono::duration<double>(Clock::now() - filter_start).count();
    std::vector<SiteChain> retained;
    retained.reserve(chains.multi_node_chains.size());
    const std::size_t original_count = chains.multi_node_chains.size();
    // Extraction assigns consecutive IDs to multi-node chains, then singletons.
    std::uint32_t next_chain_id = 1;
    for (const auto& chain : chains.multi_node_chains)
        next_chain_id = std::max(next_chain_id, chain.chain_id + 1);
    for (const auto& chain : chains.singleton_chains)
        next_chain_id = std::max(next_chain_id, chain.chain_id + 1);
    for (std::size_t chain_i = 0; chain_i < chains.multi_node_chains.size();
         ++chain_i) {
        const Clock::time_point evidence_start = Clock::now();
        SiteChain chain = std::move(chains.multi_node_chains[chain_i]);
        bool has_lcr_clip = false;
        for (std::size_t i = 0; i < chain.edge_indices.size(); ++i) {
            if (dag.edges[chain.edge_indices[i]].kind ==
                SiteDagEdgeKind::kLcrClip) has_lcr_clip = true;
        }
        double mean_local_coverage = 0.0;
        for (auto edge_index : chain.edge_indices)
            mean_local_coverage += dag.edges[edge_index].n_cov;
        if (!chain.edge_indices.empty()) mean_local_coverage /= chain.edge_indices.size();
        const double global_threshold = expected_copy_depth * 0.2;
        double local_threshold = mean_local_coverage / effective_ploidy * 0.2;
        std::uint64_t threshold = AdaptiveChainReferenceThreshold(
            expected_copy_depth, mean_local_coverage, effective_ploidy);
        std::vector<std::uint64_t> n_ref(chain.node_indices.size(), 0);
        // Counts only: reuse collected windows without retaining their read sets.
        std::vector<std::pair<std::uint64_t, std::uint64_t>> window_counts(chain.edge_indices.size());
        std::vector<std::uint64_t> ge1_ref(n_ref.size(), 0), added_ref(n_ref.size(), 0), lost_ref(n_ref.size(), 0);
        double mean_ref = 0.0;
        bool drop = false;
        std::size_t low_reference_sites = 0, original_low_reference_sites = 0;
        std::vector<std::uint32_t> node_starts;
        bool sparse_types = true;
        double mean_node_distance = 0.0;
        std::uint32_t previous_start = 0;
        for (std::size_t i=0; i<chain.node_indices.size(); ++i) {
            const auto& site = contig_sites.sites[dag.nodes[chain.node_indices[i]].site_index];
            node_starts.push_back(site.start);
            if (site.type != VariantSiteType::kMismatch &&
                site.type != VariantSiteType::kInsertion &&
                site.type != VariantSiteType::kDeletion) sparse_types = false;
            if (i) mean_node_distance += static_cast<double>(site.start) - previous_start;
            previous_start = site.start;
        }
        if (chain.node_indices.size() >= 2)
            mean_node_distance /= chain.node_indices.size() - 1;
        const auto local_minima = LocalReferenceMinima(node_starts);
        bool sparse_drop = false, local_drop = false;
        if (!has_lcr_clip) {
            std::unordered_set<ReadId> previous, previous_ge1;
            double combined_cov = 0.0;
            const auto record = [&](std::size_t node, std::unordered_set<ReadId> combined,
                                    std::unordered_set<ReadId> ge1,
                                    const std::unordered_set<ReadId>& next,
                                    const std::unordered_set<ReadId>& next_ge1) {
                combined.insert(next.begin(), next.end());
                ge1.insert(next_ge1.begin(), next_ge1.end());
                n_ref[node] = combined.size(); ge1_ref[node] = ge1.size();
                for (auto id : combined) if (!ge1.count(id)) ++added_ref[node];
                for (auto id : ge1) if (!combined.count(id)) ++lost_ref[node];
            };
            for (std::size_t i = 0; i < chain.edge_indices.size(); ++i) {
                const VariantSite& lhs = contig_sites.sites[
                    dag.nodes[chain.node_indices[i]].site_index];
                const VariantSite& rhs = contig_sites.sites[
                    dag.nodes[chain.node_indices[i + 1]].site_index];
                auto window = evidence.Collect(lhs, rhs, bit_index_by_read_id);
                window_counts[i] = {mapq0_track ? window.n_cov : dag.edges[chain.edge_indices[i]].n_cov,
                                    window.reference.size()};
                combined_cov += window.n_cov;
                record(i, previous, previous_ge1, window.reference, window.ge1_reference);
                if (i + 1 == chain.edge_indices.size())
                    record(i + 1, {}, {}, window.reference, window.ge1_reference);
                previous.swap(window.reference);
                previous_ge1.swap(window.ge1_reference);
            }
            if (mapq0_track && !chain.edge_indices.empty()) {
                mean_local_coverage = combined_cov / chain.edge_indices.size();
                local_threshold = mean_local_coverage / effective_ploidy * 0.2;
                threshold = AdaptiveChainReferenceThreshold(expected_copy_depth, mean_local_coverage, effective_ploidy);
            }
            std::uint64_t total = 0;
            for (std::size_t i = 0; i < n_ref.size(); ++i) {
                total += n_ref[i];
                if (n_ref[i] < 3) ++original_low_reference_sites;
                if (n_ref[i] < local_minima[i]) ++low_reference_sites;
            }
            mean_ref = static_cast<double>(total) / n_ref.size();
        }
        const Clock::time_point decision_start = Clock::now();
        summary.reference_filter_evidence_seconds +=
            std::chrono::duration<double>(decision_start - evidence_start).count();
        if (!has_lcr_clip) {
            chain.reference_support=mean_ref;
            sparse_drop = SparseReferenceChainDropEligible(n_ref, sparse_types,
                mean_node_distance, has_lcr_clip);
            drop = sparse_drop || ReferenceChainDropEligible(n_ref.size(), low_reference_sites, mean_ref, threshold);
            local_drop = drop && !sparse_drop && !ReferenceChainDropEligible(
                n_ref.size(), original_low_reference_sites, mean_ref, threshold);
        }
        const bool split = chain_i < original_count && !has_lcr_clip && !drop &&
            mean_ref >= threshold && low_reference_sites > 0 &&
            low_reference_sites < n_ref.size();
        // Internal high-coverage sites in tolerance-based DROPs
        // become standalone GAP candidates, without restoring the dropped chain.
        // V/C >= 199/200, using integer arithmetic without multiplication overflow.
        if (drop && !sparse_drop && !has_lcr_clip && low_reference_sites > 0) {
            for (std::size_t i = 0; i < n_ref.size(); ++i) {
                if (n_ref[i] >= local_minima[i]) continue;
                const auto& site = contig_sites.sites[dag.nodes[chain.node_indices[i]].site_index];
                const auto v = site.support, c = site.local_coverage;
                if (!c || v > c || v < c - c / 200) continue;
                ++summary.tolerated_high_variant_site_rows;
                const double min_gap_coverage = expected_copy_depth * effective_ploidy * 1.8;
                if (i > 0 && i + 1 < n_ref.size() &&
                    window_counts[i - 1].first > min_gap_coverage &&
                    window_counts[i].first > min_gap_coverage) {
                    chains.tolerated_high_variant_gaps.emplace_back(site.start, site.end);
                }
            }
        }

        if (split) {
            // Queue each multi-node run for one ordinary filter pass using only
            // its internal edges. The parent is neither retained nor a DROP interval.
            for (std::size_t begin = 0; begin < n_ref.size();) {
                std::size_t end = begin + 1;
                const bool low = n_ref[begin] < local_minima[begin];
                while (end < n_ref.size() && (n_ref[end] < local_minima[end]) == low) ++end;
                if (end == begin + 1) {
                    AddSingletonChain(chain.node_indices[begin], dag, contig_sites,
                                      chains, summary, next_chain_id);
                } else {
                    BestDagPath path;
                    path.node_indices.assign(chain.node_indices.begin() + begin,
                                             chain.node_indices.begin() + end);
                    path.edge_indices.assign(chain.edge_indices.begin() + begin,
                                             chain.edge_indices.begin() + end - 1);
                    path.score = 1.0;
                    for (auto edge : path.edge_indices)
                        path.score += 1.0 + kChainEdgeWeightLambda * dag.edges[edge].weight;
                    chains.multi_node_chains.push_back(BuildMultiNodeChain(dag, path, next_chain_id++));
                }
                begin = end;
            }
        } else if (drop) {
            chains.reference_filtered_multi_chains.push_back(chain);
            ++summary.filtered_reference_multi_chains;
            summary.filtered_reference_multi_sites += chain.node_indices.size();
            chains.dropped_multi_intervals.push_back(
                std::make_pair(chain.start, chain.end));
            for (std::size_t i = 0; i < chain.node_indices.size(); ++i) {
                chains.filtered_sites[dag.nodes[chain.node_indices[i]].site_index] = 1;
            }
        } else retained.push_back(chain);
        summary.reference_filter_decision_seconds +=
            std::chrono::duration<double>(Clock::now() - decision_start).count();
    }
    chains.multi_node_chains.swap(retained);
    for (auto& chain : chains.singleton_chains) {
        if (chain.singleton_type == VariantSiteType::kClip) continue;
        const auto& site=contig_sites.sites[dag.nodes[chain.node_indices.front()].site_index];
        const bool indel = site.type == VariantSiteType::kInsertion || site.type == VariantSiteType::kDeletion;
        const auto full_reads = indel && mapq0_track
            ? evidence.Collect(site,site,bit_index_by_read_id).reference
            : WindowReferenceReads(track,index,site,site,bit_index_by_read_id);
        chain.reference_support = full_reads.size();
        if (site.type == VariantSiteType::kDeletion && site.end - site.start >= 50)
            chain.reference_support += PartialDeletionSupport(track, index.insertion_paths, site, full_reads,
                mapq0_track, evidence.auxiliary ? &evidence.auxiliary->insertion_paths : nullptr);
    }
    std::sort(chains.dropped_multi_intervals.begin(),
              chains.dropped_multi_intervals.end());
    std::size_t merged_count = 0;
    for (std::size_t i = 0; i < chains.dropped_multi_intervals.size(); ++i) {
        const std::pair<std::uint32_t, std::uint32_t>& interval =
            chains.dropped_multi_intervals[i];
        if (merged_count > 0 &&
            interval.first < chains.dropped_multi_intervals[merged_count - 1].second) {
            chains.dropped_multi_intervals[merged_count - 1].second = std::max(
                chains.dropped_multi_intervals[merged_count - 1].second,
                interval.second);
        } else {
            chains.dropped_multi_intervals[merged_count++] = interval;
        }
    }
    chains.dropped_multi_intervals.resize(merged_count);
    summary.reference_filter_total_seconds +=
        std::chrono::duration<double>(Clock::now() - filter_start).count();
    return true;
}

std::uint64_t ChainReadSupport(
    const ContigSiteDag& dag, const std::vector<VariantSite>& sites,
    const SiteChain& chain) {
    if (chain.node_indices.empty()) return 0;
    if (chain.is_singleton) {
        const VariantSite& site =
            sites[dag.nodes[chain.node_indices[0]].site_index];
        return std::unordered_set<ReadId>(
            site.variant_read_ids.begin(), site.variant_read_ids.end()).size();
    }
    if (chain.edge_indices.size() == 1 &&
        dag.edges[chain.edge_indices[0]].kind == SiteDagEdgeKind::kLcrClip) {
        return dag.lcr_edge_data.at(
            dag.edges[chain.edge_indices[0]].lcr_data_index).shared_clip_reads;
    }
    const VariantSite& first =
        sites[dag.nodes[chain.node_indices[0]].site_index];
    std::unordered_set<ReadId> shared(
        first.variant_read_ids.begin(), first.variant_read_ids.end());
    for (std::size_t i = 1; i < chain.node_indices.size() && !shared.empty(); ++i) {
        const VariantSite& site =
            sites[dag.nodes[chain.node_indices[i]].site_index];
        std::unordered_set<ReadId> current(
            site.variant_read_ids.begin(), site.variant_read_ids.end());
        for (auto read = shared.begin(); read != shared.end();) {
            if (current.count(*read) == 0) read = shared.erase(read);
            else ++read;
        }
    }
    return shared.size();
}

bool WriteOneChain(std::FILE* output, const ContigSiteDag& dag,
                   const std::vector<VariantSite>& sites,
                   const SiteChain& chain) {
    const std::string effective_length =
        chain.is_singleton && chain.singleton_type == VariantSiteType::kClip
            ? "." : std::to_string(chain.effective_length);
    if (std::fprintf(output,
            "%s\t%u\t%s\t%zu\t%zu\t%u\t%u\t%s\t%.6f\t%.6f\t",
            dag.contig_name.c_str(), chain.chain_id,
            chain.is_singleton ? "SINGLE_NODE" : "MULTI_NODE",
            chain.node_indices.size(), chain.edge_indices.size(),
            chain.start, chain.end, effective_length.c_str(), chain.score,
            chain.average_edge_weight) < 0) {
        return false;
    }
    for (std::size_t i = 0; i < chain.node_indices.size(); ++i) {
        if (i > 0 && std::fputc(',', output) == EOF) return false;
        const SiteDagNode& node = dag.nodes[chain.node_indices[i]];
        if (std::fprintf(output, "%llu",
                static_cast<unsigned long long>(node.site_id)) < 0) {
            return false;
        }
    }
    if (std::fputc('\t', output) == EOF) return false;
    for (std::size_t i = 0; i < chain.node_indices.size(); ++i) {
        if (i > 0 && std::fputc(',', output) == EOF) return false;
        const SiteDagNode& node = dag.nodes[chain.node_indices[i]];
        if (std::fprintf(
                output, "%llu|%s:%u-%u|%s",
                static_cast<unsigned long long>(node.site_id),
                dag.contig_name.c_str(), node.start, node.end,
                SiteTypeName(node.type)) < 0) {
            return false;
        }
    }
    return std::fprintf(output, "\t%llu\n",
        static_cast<unsigned long long>(
            ChainReadSupport(dag, sites, chain))) >= 0;
}

bool WriteContigChains(std::FILE* output, const ContigSiteDag& dag,
                       const std::vector<VariantSite>& sites,
                       const ContigSiteChains& chains) {
    for (std::size_t i = 0; i < chains.multi_node_chains.size(); ++i) {
        if (!WriteOneChain(output, dag, sites, chains.multi_node_chains[i])) {
            return false;
        }
    }
    for (std::size_t i = 0; i < chains.singleton_chains.size(); ++i) {
        if (!WriteOneChain(output, dag, sites, chains.singleton_chains[i])) {
            return false;
        }
    }
    return true;
}




}  // namespace

std::vector<ReadId> ReferenceTargetVariantReads(
    const VariantSite& site, const ContigSupportTrack* mapq0_track) {
    auto ids = site.variant_read_ids;
    if (mapq0_track) {
        const auto extra = RawTargetVariantReads(*mapq0_track, site);
        ids.insert(ids.end(), extra.begin(), extra.end());
    }
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    return ids;
}

ReferenceWindowEvidence CollectReferenceWindowEvidence(
    const ContigSupportTrack& track, const AlignmentReferenceIndex& paths,
    const VariantSite& left, const VariantSite& right,
    std::vector<std::int32_t>& read_bit_index,
    const ContigSupportTrack* mapq0_track, const AlignmentReferenceIndex* mapq0_paths) {
    if (mapq0_track && mapq0_paths) {
        auto result = CollectReferenceWindowEvidence(track, paths, left, right, read_bit_index);
        auto extra = CollectReferenceWindowEvidence(*mapq0_track, *mapq0_paths, left, right, read_bit_index);
        const auto unite = [](std::unordered_set<ReadId>& a, const std::unordered_set<ReadId>& b) {
            a.insert(b.begin(), b.end());
        };
        unite(result.left_reference, extra.left_reference);
        unite(result.right_reference, extra.right_reference);
        unite(result.left_variant, extra.left_variant);
        unite(result.right_variant, extra.right_variant);
        const auto raw_left = RawTargetVariantReads(*mapq0_track, left);
        const auto raw_right = RawTargetVariantReads(*mapq0_track, right);
        result.left_variant.insert(raw_left.begin(), raw_left.end());
        result.right_variant.insert(raw_right.begin(), raw_right.end());
        const auto veto = [&](const VariantSite& site, std::unordered_set<ReadId>& refs,
                              const std::unordered_set<ReadId>& variants) {
            std::vector<ReadId> ids(refs.begin(), refs.end());
            std::vector<std::uint64_t> bits((ids.size()+63)/64, ~std::uint64_t(0));
            for (std::size_t i=0; i<ids.size(); ++i) read_bit_index[ids[i]]=i;
            ClearSiteConflicts(track, site, read_bit_index, bits);
            ClearSiteConflicts(*mapq0_track, site, read_bit_index, bits);
            for (std::size_t i=0; i<ids.size(); ++i) {
                if (!ReadBit(bits, i) || variants.count(ids[i])) refs.erase(ids[i]);
                read_bit_index[ids[i]]=-1;
            }
        };
        veto(left, result.left_reference, result.left_variant);
        veto(right, result.right_reference, result.right_variant);
        unite(result.shared_path_reads, extra.shared_path_reads);
        unite(result.spanning_reads, extra.spanning_reads);
        result.eligible_paths.insert(extra.eligible_paths.begin(), extra.eligible_paths.end());
        result.reference_paths.insert(extra.reference_paths.begin(), extra.reference_paths.end());
        const auto both_ref = [&](ReadId id) {
            return result.left_reference.count(id) && result.right_reference.count(id);
        };
        for (auto it=result.reference_paths.begin(); it!=result.reference_paths.end();) {
            if (!both_ref((*it)->read_id)) it=result.reference_paths.erase(it); else ++it;
        }
        const auto append = [](std::vector<ReadMatchInterval>& a, const std::vector<ReadMatchInterval>& b) {
            a.insert(a.end(), b.begin(), b.end());
        };
        append(result.eligible_path_matches, extra.eligible_path_matches);
        append(result.eligible_path_spans, extra.eligible_path_spans);
        append(result.reference_path_matches, extra.reference_path_matches);
        append(result.reference_path_spans, extra.reference_path_spans);
        for (auto* spans : {&result.reference_path_matches, &result.reference_path_spans})
            spans->erase(std::remove_if(spans->begin(), spans->end(),
                [&](const ReadMatchInterval& m) { return !both_ref(m.read_id); }), spans->end());
        return result;
    }
    ReferenceWindowEvidence result;
    result.left_variant.insert(left.variant_read_ids.begin(), left.variant_read_ids.end());
    result.right_variant.insert(right.variant_read_ids.begin(), right.variant_read_ids.end());
    std::vector<ReadMatchInterval> matches, shared, shared_spans;
    std::unordered_set<ReadId> observes_left, observes_right;
    const auto observes = [&](const AlignmentReferencePath& path, const VariantSite& site) {
        return PathReliablyObservesSite(track, paths, path, site);
    };
    const auto record = [&](ReadId id, bool l, bool r, const std::vector<ReadMatchInterval>& blocks) {
        if (id >= read_bit_index.size()) return;
        if (l) observes_left.insert(id);
        if (r) observes_right.insert(id);
        if (l || r) matches.insert(matches.end(), blocks.begin(), blocks.end());
        if (l && r) {
            result.shared_path_reads.insert(id);
            shared.insert(shared.end(), blocks.begin(), blocks.end());
        }
    };
    if (!paths.Empty()) {
        for (const auto* path : paths.FindOverlapping(std::min(left.start, right.start), std::max(left.end, right.end))) {
            const bool l = observes(*path, left), r = observes(*path, right);
            // Callability is geometric evidence on THIS path, not membership in
            // a read-level variant set (which may come from another alignment).
            const auto callable = [&](const VariantSite& site, bool reference_geometry) {
                if (reference_geometry) return true;
                if (site.type == VariantSiteType::kDeletion)
                    return path->start < site.start && path->end > site.end;
                if (site.type == VariantSiteType::kClip) {
                    const auto near = [&](std::uint32_t p) {
                        return std::max(p, site.boundary) - std::min(p, site.boundary)
                            <= kClipBoundaryTolerance;
                    };
                    return (path->clipped_start && near(path->start)) ||
                           (path->clipped_end && near(path->end));
                }
                return false;
            };
            const bool eligible = callable(left, l) && callable(right, r);
            if (!l && !r && !eligible) continue;
            std::vector<ReadMatchInterval> blocks;
            for (std::size_t i = 0; i < path->block_count; ++i) {
                const auto& b = track.alignment_reference_blocks[path->block_offset + i];
                ReadMatchInterval m; m.start = b.start; m.end = b.end; m.read_id = path->read_id;
                blocks.push_back(m);
            }
            if (eligible) {
                result.spanning_reads.insert(path->read_id);
                result.eligible_paths.insert(path);
                result.eligible_path_matches.insert(result.eligible_path_matches.end(), blocks.begin(), blocks.end());
                ReadMatchInterval span; span.start=path->start; span.end=path->end; span.read_id=path->read_id;
                result.eligible_path_spans.push_back(span);
            }
            if (l && r) {
                ReadMatchInterval span; span.start=path->start; span.end=path->end; span.read_id=path->read_id;
                shared_spans.push_back(span);
                result.reference_paths.insert(path);
            }
            record(path->read_id, l, r, blocks);
        }
    } else {
        // Synthetic tables without paths retain a conservative single-match fallback.
        for (const auto& m : track.matched_intervals) {
            if (IntervalReliablyObservesSite(m, left) && IntervalReliablyObservesSite(m, right)) {
                result.spanning_reads.insert(m.read_id);
                result.eligible_path_matches.push_back(m);
                result.eligible_path_spans.push_back(m);
                shared_spans.push_back(m);
            }
            record(m.read_id, IntervalReliablyObservesSite(m, left),
                IntervalReliablyObservesSite(m, right), {m});
        }
    }
    std::vector<ReadId> ids(observes_left.begin(), observes_left.end());
    ids.insert(ids.end(), observes_right.begin(), observes_right.end());
    std::sort(ids.begin(), ids.end()); ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    for (std::size_t i = 0; i < ids.size(); ++i) read_bit_index[ids[i]] = i;
    std::vector<const ReadMatchInterval*> pointers;
    for (const auto& m : matches) pointers.push_back(&m);
    LocalSiteBitVectors lbits, rbits;
    BuildSiteBitVectors(track, left, pointers, read_bit_index, (ids.size()+63)/64, lbits, &paths);
    BuildSiteBitVectors(track, right, pointers, read_bit_index, (ids.size()+63)/64, rbits, &paths);
    for (std::size_t i = 0; i < ids.size(); ++i) {
        const std::uint64_t mask = std::uint64_t(1) << (i % 64);
        if (observes_left.count(ids[i]) && (lbits.bv1[i/64] & mask) && !(lbits.bv2[i/64] & mask)) result.left_reference.insert(ids[i]);
        if (observes_right.count(ids[i]) && (rbits.bv1[i/64] & mask) && !(rbits.bv2[i/64] & mask)) result.right_reference.insert(ids[i]);
        read_bit_index[ids[i]] = -1;
    }
    for (auto it=result.reference_paths.begin(); it!=result.reference_paths.end();) {
        if (!result.left_reference.count((*it)->read_id) || !result.right_reference.count((*it)->read_id))
            it=result.reference_paths.erase(it);
        else ++it;
    }
    for (const auto& m : shared)
        if (result.left_reference.count(m.read_id) && result.right_reference.count(m.read_id))
            result.reference_path_matches.push_back(m);
    for (const auto& m : shared_spans)
        if (result.left_reference.count(m.read_id) && result.right_reference.count(m.read_id))
            result.reference_path_spans.push_back(m);
    return result;
}

bool FilterContainedMultiChains(const ContigSiteDag& dag, ContigSiteChains& chains,
    SitePairAnalysisSummary& summary) {
    const auto started=DagClock::now();
    // Only individually reference-filtered parents are evidence. Do not use
    // the merged dropped interval union, or recursively promote removed children.
    std::vector<const SiteChain*> parents;
    for(const auto& chain:chains.reference_filtered_multi_chains) parents.push_back(&chain);
    std::sort(parents.begin(),parents.end(),[](const SiteChain* a,const SiteChain* b) {
        if(a->start!=b->start) return a->start<b->start;
        if(a->end!=b->end) return a->end>b->end;
        return a->chain_id<b->chain_id;
    });
    std::vector<const SiteChain*> prefix;
    for(const auto* parent:parents)
        prefix.push_back(prefix.empty() || parent->end>prefix.back()->end?parent:prefix.back());
    std::vector<SiteChain> kept;
    for(const auto& chain:chains.multi_node_chains) {
        auto it=std::upper_bound(parents.begin(),parents.end(),chain.start,
            [](std::uint32_t start,const SiteChain* p){return start<p->start;});
        const SiteChain* parent=it==parents.begin()?nullptr:prefix[it-parents.begin()-1];
        if(parent && !(parent->end>=chain.end &&
            (parent->start<chain.start || parent->end>chain.end))) parent=nullptr;
        if(parent) {
            chains.containment_filtered_multi_chains.push_back(chain);
            ++summary.filtered_contained_multi_chains;
            summary.filtered_contained_multi_sites+=chain.node_indices.size();
            for(auto node:chain.node_indices) chains.filtered_sites.at(dag.nodes.at(node).site_index)=1;
        } else {
            kept.push_back(chain);
        }
    }
    chains.multi_node_chains.swap(kept);
    summary.containment_filter_seconds+=DagElapsedSeconds(started);
    return true;
}

void FilterOntShortTwoSiteChains(const ContigSiteDag& dag,
    const ContigVariantSites& sites, ContigSiteChains& chains,
    bool ont, SitePairAnalysisSummary& summary) {
    if (!ont) return;
    std::vector<SiteChain> kept;
    std::vector<std::size_t> removed_sites;
    for (const auto& chain : chains.multi_node_chains) {
        bool drop = chain.node_indices.size() == 2;
        if (drop) {
            for (auto node : chain.node_indices) {
                const auto& site = sites.sites.at(dag.nodes.at(node).site_index);
                // CLIP length is undefined; an empty insertion is also not evidence
                // of a short event. Never substitute its BED span for INS length.
                const auto length = SiteEffectiveLength(site);
                if (site.type == VariantSiteType::kClip || length == 0 || length >= 30)
                    drop = false;
            }
        }
        if (!drop) { kept.push_back(chain); continue; }
        ++summary.filtered_ont_short_two_site_chains;

        for (auto node : chain.node_indices) {
            const auto index = dag.nodes.at(node).site_index;
            removed_sites.push_back(index);

        }

    }
    chains.multi_node_chains.swap(kept);
    // Do not recycle these nodes as singletons or as reference-filtered chains.
    // If a node is shared with a retained chain, preserve that assignment.
    if (removed_sites.empty()) return;
    std::unordered_set<std::size_t> retained_sites;
    for (const auto& chain : chains.multi_node_chains)
        for (auto node : chain.node_indices) retained_sites.insert(dag.nodes.at(node).site_index);
    for (const auto& chain : chains.singleton_chains)
        for (auto node : chain.node_indices) retained_sites.insert(dag.nodes.at(node).site_index);
    for (auto index : removed_sites)
        if (!retained_sites.count(index)) chains.filtered_sites.at(index) = 1;
    return;
}

std::uint64_t AdaptiveChainReferenceThreshold(double expected_copy_depth,
    double mean_local_callable_coverage, double effective_ploidy) {
    const double threshold = std::ceil(std::min(expected_copy_depth * 0.2,
        mean_local_callable_coverage / effective_ploidy * 0.2));
    return static_cast<std::uint64_t>(std::min(10.0, std::max(3.0, threshold)));
}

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
    double effective_ploidy, bool ont) {
    if (!std::isfinite(effective_ploidy) || effective_ploidy <= 0) {
        error_message = "effective ploidy must be positive";
        return false;
    }
    summary = SitePairAnalysisSummary{};
    const auto analysis_start = DagClock::now();
    dag_table = SiteDagTable{};
    chain_table = SiteChainTable{};
    if (site_table.contigs.size() != support_table.tracks.size() ||
        site_table.contigs.size() != depth_regions.contigs.size()) {
        error_message = "site, support, and depth-region tables differ in count";
        return false;
    }
    if (!support_table.mapq0_evidence_tracks.empty()) {
        if (support_table.mapq0_evidence_tracks.size() != support_table.tracks.size()) {
            error_message = "MAPQ=0 evidence and primary tracks differ in count"; return false;
        }
        for (std::size_t i = 0; i < support_table.tracks.size(); ++i)
            if (support_table.mapq0_evidence_tracks[i].contig_name != support_table.tracks[i].contig_name ||
                support_table.mapq0_evidence_tracks[i].contig_length != support_table.tracks[i].contig_length) {
                error_message = "MAPQ=0 evidence contig metadata mismatch"; return false;
            }
    }
    if (!std::isfinite(expected_copy_depth) || expected_copy_depth <= 0.0) {
        error_message = "expected copy depth must be > 0 for DAG filtering";
        return false;
    }
    if (support_table.read_names_by_id.size() >
        static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
        error_message = "too many reads for a 32-bit local bit index";
        return false;
    }
    summary.min_concordant_support = std::max<std::uint64_t>(
        1, static_cast<std::uint64_t>(
            std::floor(expected_copy_depth * 0.2)));
    summary.min_reference_support = std::max<std::uint64_t>(
        3, static_cast<std::uint64_t>(
            std::ceil(expected_copy_depth * 0.2)));

    std::FILE* chain_output = std::fopen(chain_output_path.c_str(), "w");
    if (chain_output == NULL) {

        error_message = "failed to open site-chain output: " +
                        chain_output_path;
        return false;
    }
    const auto close_outputs = [&]() {

        std::fclose(chain_output);
    };

    std::fprintf(chain_output,
        "#contig\tchain_id\tchain_type\tnode_count\tedge_count\tstart\tend"
        "\teffective_length\tscore\taverage_edge_weight\tsite_ids\tnode_details"
        "\tread_support\n");

    std::vector<std::int32_t> bit_index_by_read_id(
        support_table.read_names_by_id.size(), -1);
    dag_table.contigs.resize(site_table.contigs.size());
    chain_table.contigs.resize(site_table.contigs.size());
    for (std::size_t contig_i = 0; contig_i < site_table.contigs.size();
         ++contig_i) {
        const ContigVariantSites& contig_sites = site_table.contigs[contig_i];
        const ContigSupportTrack& track = support_table.tracks[contig_i];
        const std::vector<VariantSite>& sites = contig_sites.sites;
        if (contig_sites.contig_name != track.contig_name) {
            close_outputs();
            error_message = "site table and support tracks differ in order";
            return false;
        }
        if (contig_sites.contig_name !=
            depth_regions.contigs[contig_i].contig_name) {
            close_outputs();
            error_message = "site and depth-region tables differ in order";
            return false;
        }
        if (sites.size() > static_cast<std::size_t>(
                std::numeric_limits<std::int32_t>::max())) {
            close_outputs();
            error_message =
                "too many sites on one contig for 32-bit DP indices";
            return false;
        }
        for (std::size_t site_i = 1; site_i < sites.size(); ++site_i) {
            if (sites[site_i].boundary < sites[site_i - 1].boundary) {
                close_outputs();
                error_message = "variant sites are not sorted by boundary";
                return false;
            }
        }

        ContigSiteDag& dag = dag_table.contigs[contig_i];
        InitializeContigDag(contig_sites, dag);
        dag_table.total_nodes += dag.nodes.size();

        const auto index_start = DagClock::now();
        const AlignmentReferenceIndex insertion_paths(track);
        summary.vector_build_seconds += DagElapsedSeconds(index_start);
        std::size_t interval_cursor = 0;
        std::vector<const ReadMatchInterval*> active_intervals;
        std::size_t core_begin = 0;
        while (core_begin < sites.size()) {
            const auto vector_start = DagClock::now();
            const std::uint32_t core_start =
                (sites[core_begin].boundary / kSiteCoreWindowSize) *
                kSiteCoreWindowSize;
            const std::uint64_t core_end =
                static_cast<std::uint64_t>(core_start) + kSiteCoreWindowSize;
            const std::uint64_t work_end = core_end + kMaxSitePairDistance;
            std::size_t core_end_i = core_begin;
            while (core_end_i < sites.size() &&
                   static_cast<std::uint64_t>(sites[core_end_i].boundary) <
                       core_end) ++core_end_i;
            std::size_t work_end_i = core_end_i;
            while (work_end_i < sites.size() &&
                   static_cast<std::uint64_t>(sites[work_end_i].boundary) <
                       work_end) ++work_end_i;

            active_intervals.erase(
                std::remove_if(active_intervals.begin(), active_intervals.end(),
                    [core_start](const ReadMatchInterval* interval) {
                        return interval->end <= core_start;
                    }),
                active_intervals.end());
            while (interval_cursor < track.matched_intervals.size() &&
                   static_cast<std::uint64_t>(
                       track.matched_intervals[interval_cursor].start) <
                       work_end) {
                const ReadMatchInterval& interval =
                    track.matched_intervals[interval_cursor++];
                if (interval.end > core_start) active_intervals.push_back(&interval);
            }

            std::vector<ReadId> local_read_ids;
            local_read_ids.reserve(active_intervals.size());
            for (std::size_t i = 0; i < active_intervals.size(); ++i)
                local_read_ids.push_back(active_intervals[i]->read_id);
            for (std::size_t site_i = core_begin; site_i < work_end_i; ++site_i) {
                local_read_ids.insert(local_read_ids.end(),
                    sites[site_i].variant_read_ids.begin(),
                    sites[site_i].variant_read_ids.end());
                if (sites[site_i].type == VariantSiteType::kInsertion) {
                    for (const auto* path : insertion_paths.Find(sites[site_i].boundary, InsertionReferenceNoiseLimit(sites[site_i].variant_sequence.size())))
                        local_read_ids.push_back(path->read_id);
                } else if (sites[site_i].type == VariantSiteType::kDeletion) {
                    for (const auto* path : insertion_paths.FindOverlapping(sites[site_i].start, sites[site_i].end))
                        if (PathReliablyObservesSite(track, insertion_paths, *path, sites[site_i]))
                            local_read_ids.push_back(path->read_id);
                }
            }
            std::sort(local_read_ids.begin(), local_read_ids.end());
            local_read_ids.erase(
                std::unique(local_read_ids.begin(), local_read_ids.end()),
                local_read_ids.end());
            summary.max_local_reads = std::max<std::uint64_t>(
                summary.max_local_reads, local_read_ids.size());
            for (std::size_t i = 0; i < local_read_ids.size(); ++i)
                bit_index_by_read_id[local_read_ids[i]] =
                    static_cast<std::int32_t>(i);

            const std::size_t word_count = (local_read_ids.size() + 63) / 64;
            std::vector<NearDeletionPaths> near_deletions(work_end_i - core_begin);
            std::vector<LocalSiteBitVectors> site_vectors(work_end_i - core_begin);
            for (std::size_t site_i = core_begin; site_i < work_end_i; ++site_i) {
                BuildSiteBitVectors(track, sites[site_i], active_intervals,
                    bit_index_by_read_id, word_count,
                    site_vectors[site_i - core_begin], &insertion_paths);
                if (sites[site_i].type == VariantSiteType::kDeletion &&
                        sites[site_i].end - sites[site_i].start >= 50)
                    CollectNearDeletionPaths(track, insertion_paths, site_vectors[site_i - core_begin],
                        bit_index_by_read_id, near_deletions[site_i - core_begin]);
                ++summary.site_vectors_built;
            }
            summary.vector_build_seconds += DagElapsedSeconds(vector_start);
            const auto pair_start = DagClock::now();
            for (std::size_t lhs_i = core_begin; lhs_i < core_end_i; ++lhs_i) {
                for (std::size_t rhs_i = lhs_i + 1; rhs_i < work_end_i; ++rhs_i) {
                    const std::uint32_t distance =
                        sites[rhs_i].boundary - sites[lhs_i].boundary;
                    if (distance >= kMaxSitePairDistance) break;
                    SitePairCounts counts = ComputePairCounts(
                        site_vectors[lhs_i - core_begin],
                        site_vectors[rhs_i - core_begin]);
                    AddNearDeletionCounts(track, insertion_paths, bit_index_by_read_id,
                        near_deletions[lhs_i - core_begin], near_deletions[rhs_i - core_begin],
                        site_vectors[lhs_i - core_begin], site_vectors[rhs_i - core_begin], counts);
                    ++summary.pairs_evaluated;
                    if ((distance > 0 && PairPassesLinkageFilter(
                            counts, summary.min_concordant_support)) ||
                        (distance == 0 && rhs_i == lhs_i + 1 &&
                         PairPassesCoincidentInsertionMismatch(
                             sites[lhs_i], sites[rhs_i], counts,
                             summary.min_concordant_support))) {
                        AppendDagEdge(
                            static_cast<std::uint32_t>(lhs_i),
                            static_cast<std::uint32_t>(rhs_i),
                            counts, dag);
                    }
                }
            }
            summary.pair_build_seconds += DagElapsedSeconds(pair_start);
            for (std::size_t i = 0; i < local_read_ids.size(); ++i)
                bit_index_by_read_id[local_read_ids[i]] = -1;
            ++summary.windows_processed;
            core_begin = core_end_i;
        }

        // Pruning consumes only edges and rebuilds the adjacency indices itself.
        auto prune_start = DagClock::now();
        PruneWeakIncomingEdges(dag);
        summary.prune_index_seconds += DagElapsedSeconds(prune_start);
        const auto lcr_start = DagClock::now();
        summary.lcr_clip_pairs += AddLcrClipEdges(
            track, sites, depth_regions.contigs[contig_i],
            expected_copy_depth, bit_index_by_read_id, dag);
        summary.lcr_pair_seconds += DagElapsedSeconds(lcr_start);
        prune_start = DagClock::now();
        PruneWeakIncomingEdges(dag);
        summary.prune_index_seconds += DagElapsedSeconds(prune_start);
        summary.index_builds += dag.index_builds;
        summary.candidate_edges += dag.edges.size();
        dag_table.total_edges += dag.edges.size();
        for (std::size_t edge_i = 0; edge_i < dag.edges.size(); ++edge_i) {
            if (dag.edges[edge_i].active) ++summary.active_edges;
        }

        ContigSiteChains& chains = chain_table.contigs[contig_i];
        const auto chain_start = DagClock::now();
        ExtractContigChains(dag, contig_sites, chains, summary);
        summary.chain_extract_seconds += DagElapsedSeconds(chain_start);
        const auto reference_start = DagClock::now();
        if (!FilterReferenceSupportedChains(
                track, support_table.mapq0_evidence_tracks.empty() ? nullptr :
                    &support_table.mapq0_evidence_tracks[contig_i], contig_sites, dag,
                expected_copy_depth, effective_ploidy, bit_index_by_read_id,
                chains, summary)) {
            close_outputs();
            error_message = "failed filtering reference-supported chains";
            return false;
        }
        summary.reference_filter_seconds += DagElapsedSeconds(reference_start);
        if (!FilterContainedMultiChains(dag, chains, summary)) {
            close_outputs(); error_message="failed filtering contained chains"; return false;
        }
        // Remove before chain output and all downstream LCR bridge detection.
        FilterOntShortTwoSiteChains(dag, contig_sites, chains, ont, summary);
        const auto singleton_count=chains.singleton_chains.size();
        if (!FilterSingletonClips(track, contig_sites, dag,
                summary.min_reference_support,
                bit_index_by_read_id, chains, ont)) {
            close_outputs(); error_message="failed filtering singleton CLIPs"; return false;
        }
        summary.filtered_reference_singleton_clips += singleton_count-chains.singleton_chains.size();
        summary.multi_node_chains += chains.multi_node_chains.size();
        summary.singleton_chains += chains.singleton_chains.size();
        chain_table.total_multi_node_chains +=
            chains.multi_node_chains.size();
        chain_table.total_singleton_chains +=
            chains.singleton_chains.size();

        const auto output_start = DagClock::now();

        if (!WriteContigChains(chain_output, dag, sites, chains)) {
            close_outputs();
            error_message = "failed while writing site-chain output: " +
                            chain_output_path;
            return false;
        }
        summary.output_seconds += DagElapsedSeconds(output_start);
    }

    const auto close_start = DagClock::now();
    const int chain_close_status = std::fclose(chain_output);
    summary.output_seconds += DagElapsedSeconds(close_start);
    if (chain_close_status != 0) {
        error_message = "failed to close one or more site-analysis outputs";
        return false;
    }
    summary.total_seconds = DagElapsedSeconds(analysis_start);
    summary.other_seconds = std::max(0.0, summary.total_seconds -
        summary.vector_build_seconds - summary.pair_build_seconds -
        summary.prune_index_seconds - summary.chain_extract_seconds -
        summary.reference_filter_seconds - summary.containment_filter_seconds - summary.lcr_pair_seconds -
        summary.output_seconds);
    error_message.clear();
    return true;
}

bool FilterShortStandaloneLcr(const std::string& path, const FastaSummary& fasta,
    const DepthRegionTable& depths, std::uint64_t& checked,
    std::uint64_t& removed, std::uint64_t& retained, std::string& error) {
    checked = removed = retained = 0;
    const std::string temporary = path + ".short_lcr_filter.tmp";

    using Span = std::pair<std::uint64_t, std::uint64_t>;
    std::map<std::string, std::map<Span, std::vector<const DepthRegion*> > > index;
    std::map<std::string, std::int64_t> lengths;
    for (const auto& contig : fasta.contigs) lengths[contig.name] = contig.length;
    for (const auto& contig : depths.contigs)
        for (const auto& region : contig.regions)
            if (region.type == DepthRegionType::kLcr)
                index[contig.contig_name][Span(region.start, region.end)].push_back(&region);
    std::ifstream input(path);
    if (!input) { error = "failed opening BED for short-LCR filter: " + path; return false; }
    std::ofstream output(temporary);
    const auto fail = [&](const std::string& message) {
        output.close();  std::remove(temporary.c_str());
        checked = removed = retained = 0; error = message; return false;
    };
    if (!output) return fail("failed opening short-LCR filter outputs");
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#') { output << line << '\n'; continue; }
        std::istringstream row(line);
        std::vector<std::string> fields; std::string field;
        while (row >> field) fields.push_back(field);
        if (fields.size() != 7) return fail("expected seven columns in final BED: " + line);
        bool drop = false;
        if (fields[3] == "LCR" && fields[4] == "LCR") {
            std::uint64_t start = 0, end = 0;
            const auto coordinate = [](const std::string& text, std::uint64_t& value) {
                if (text.empty() || text.find_first_not_of("0123456789") != std::string::npos) return false;
                std::istringstream number(text);
                return static_cast<bool>(number >> value) && number.peek() == std::char_traits<char>::eof();
            };
            const auto length = lengths.find(fields[0]);
            if (!coordinate(fields[1], start) || !coordinate(fields[2], end) ||
                start >= end || length == lengths.end() || length->second <= 0 ||
                end > static_cast<std::uint64_t>(length->second))
                return fail("invalid standalone LCR coordinates: " + line);
            const auto contig = index.find(fields[0]);
            if (contig == index.end()) return fail("missing depth contig for standalone LCR: " + line);
            const auto found = contig->second.find(Span(start, end));
            if (found == contig->second.end() || found->second.size() != 1)
                return fail("standalone LCR must match exactly one depth region: " + line);
            const auto& region = *found->second.front();
            const bool whole = start == 0 && end == static_cast<std::uint64_t>(length->second);
            const bool n_bridged = region.n_gap_member_ids.size() >= 2 && region.n_gap_bases >= 10;
            drop = !whole && !n_bridged && region.longest_zero_run < 10;
            ++checked;
        }
        if (drop) ++removed;
        else { ++retained; output << line << '\n'; }
    }
    const bool read_ok = input.eof(); input.close(); output.close(); 
    if (!read_ok || !output) return fail("failed reading/writing short-LCR filter outputs");
    if (std::rename(temporary.c_str(), path.c_str()) != 0)
        return fail("failed replacing final BED after short-LCR filter");
    error.clear(); return true;
}

bool FilterMisassemblySupportDifference(const std::string& path, double global_depth,
    std::uint64_t& removed, std::uint64_t& retained, std::string& error) {
    removed=retained=0;
    if (!std::isfinite(global_depth) || global_depth<=0) {
        error="invalid depth for support-difference filter"; return false;
    }
    std::ifstream input(path);
    if (!input) { error="failed opening support-annotated BED: "+path; return false; }
    const auto temporary=path+".support_filter.tmp";
    std::ofstream output(temporary);
    const auto fail=[&](const std::string& message) {
        output.close();  std::remove(temporary.c_str());
        removed=retained=0; error=message; return false;
    };
    if (!output) return fail("failed opening support-difference outputs");
    const double threshold=global_depth*0.9;
    std::string line;
    while (std::getline(input,line)) {
        if (line.empty() || line[0]=='#') { output << line << '\n'; continue; }
        std::istringstream row(line);
        std::vector<std::string> fields; std::string field;
        while (row>>field) fields.push_back(field);
        if (fields.size()!=7) return fail("expected seven columns in support-annotated BED: "+line);
        double values[2]={0,0};
        bool missing=false;
        for (unsigned i=0;i<2;++i) {
            if (fields[5+i]==".") { missing=true; continue; }
            std::istringstream number(fields[5+i]);
            if (!(number>>values[i]) || (number>>field) || !std::isfinite(values[i]) || values[i]<0)
                return fail("invalid support value in BED: "+line);
        }
        const double difference=values[1]-values[0];
        const bool drop=!missing && difference>threshold;
        if (drop) ++removed;
        else { ++retained; output << line << '\n'; }
    }
    const bool read_ok=input.eof(); input.close(); output.close(); 
    if (!read_ok || !output) return fail("failed reading/writing support-difference outputs");
    if (std::rename(temporary.c_str(),path.c_str())!=0) return fail("failed replacing final BED after support-difference filter");
    error.clear(); return true;
}

bool FilterSingletonInsertionReference(const std::string& path, double global_depth,
    std::uint64_t& removed, std::uint64_t& retained, std::string& error) {
    removed=retained=0;
    if (!std::isfinite(global_depth) || global_depth<=0) {
        error="invalid depth for insertion-reference filter"; return false;
    }
    std::ifstream input(path);
    if (!input) { error="failed opening support-annotated BED: "+path; return false; }
    const auto temporary=path+".insertion_reference.tmp";
    std::ofstream output(temporary);
    const auto fail=[&](const std::string& message) {
        output.close();  std::remove(temporary.c_str());
        removed=retained=0; error=message; return false;
    };
    if (!output) return fail("failed opening insertion-reference outputs");
    const double global_variant_threshold = global_depth * 0.8;
    const double global_ref_threshold = global_depth * 0.2;
    std::string line;
    while (std::getline(input,line)) {
        if (line.empty() || line[0]=='#') { output << line << '\n'; continue; }
        std::istringstream row(line);
        std::vector<std::string> fields; std::string field;
        while (row>>field) fields.push_back(field);
        if (fields.size()!=7) return fail("expected seven columns in support-annotated BED: "+line);
        double values[2]={0,0};
        bool missing=false;
        for (unsigned i=0;i<2;++i) {
            if (fields[5+i]==".") { missing=true; continue; }
            std::istringstream number(fields[5+i]);
            if (!(number>>values[i]) || (number>>field) || !std::isfinite(values[i]) || values[i]<0)
                return fail("invalid support value in BED: "+line);
        }
        const bool eligible=fields[3]=="CHAIN" &&
            (fields[4]=="INSERTION" || fields[4]=="DELETION");
        const double local_threshold=(values[0]+values[1])*0.8;
        const double variant_threshold = std::max(3.0, std::min(global_variant_threshold, local_threshold));
        const double ref_threshold = std::min(5.0, std::min(global_ref_threshold, local_threshold));
        const bool low_variant = values[0] <= variant_threshold;
        const bool high_reference = values[1] >= ref_threshold;
        const bool drop = eligible && (missing || low_variant || high_reference);
        if (drop) ++removed;
        else { ++retained; output << line << '\n'; }
    }
    const bool read_ok=input.eof(); input.close(); output.close(); 
    if (!read_ok || !output) return fail("failed reading/writing insertion-reference outputs");
    if (std::rename(temporary.c_str(),path.c_str())!=0) return fail("failed replacing final BED after insertion-reference filter");
    error.clear(); return true;
}

bool AnnotateMisassemblySupport(const std::string& path,
    const VariantSiteTable& sites, const SiteDagTable& dags,
    const SiteChainTable& chains, std::string& error, const PerBaseSupportTable* support) {
    if (sites.contigs.size()!=chains.contigs.size() || dags.contigs.size()!=chains.contigs.size()) {
        error="inconsistent tables for final BED support"; return false;
    }
    struct Evidence {
        std::uint32_t start,end;
        std::string type;
        std::uint64_t variant;
        double reference;
    };
    std::map<std::string,std::vector<Evidence>> by_contig;
    for (std::size_t ci=0;ci<chains.contigs.size();++ci) {
        const auto& c=chains.contigs[ci];
        if (c.contig_name!=sites.contigs[ci].contig_name || c.contig_name!=dags.contigs[ci].contig_name) {
            error="inconsistent contig order for final BED support"; return false;
        }
        auto& entries=by_contig[c.contig_name];
        const auto add=[&](const SiteChain& chain) {
            entries.push_back({chain.start,chain.end,
                chain.is_singleton ? SiteTypeName(chain.singleton_type) : "MULTI_CHAIN",
                ChainReadSupport(dags.contigs[ci],sites.contigs[ci].sites,chain),chain.reference_support});
        };
        for (const auto& chain : c.singleton_chains) add(chain);
        for (const auto& chain : c.multi_node_chains) add(chain);
    }
    // Late rescued sites have no chain node; annotate them directly using the
    // same per-site reference evidence as the reference-read audit.
    std::map<std::string,std::vector<Evidence>> joint_evidence;
    if(support) {
        std::vector<std::int32_t> bits(support->read_names_by_id.size(),-1);
        for(std::size_t ci=0;ci<sites.contigs.size();++ci) {
            const auto& contig=sites.contigs[ci];
            bool any=false;
            for(const auto& site:contig.sites) any=any || site.joint_output;
            for(const auto& site:contig.deferred_ins_clip) any=any || site.joint_output;
            if(!any) continue;
            const auto& track=support->tracks[ci];
            const auto* zero=support->mapq0_evidence_tracks.empty()?nullptr:&support->mapq0_evidence_tracks[ci];
            const ChainReferenceEvidenceIndex evidence(track,zero);
            const auto& index=evidence.primary;
            const auto add_joint=[&](const VariantSite& site) {
                if(!site.joint_output) return;
                const bool indel=site.type==VariantSiteType::kInsertion || site.type==VariantSiteType::kDeletion;
                const auto refs=indel && zero ? evidence.Collect(site,site,bits).reference
                    : WindowReferenceReads(track,index,site,site,bits);
                joint_evidence[contig.contig_name].push_back({site.start,site.end,
                    SiteTypeName(site.type),site.support,static_cast<double>(refs.size())});
            };
            for(const auto& site:contig.sites) add_joint(site);
            for(const auto& site:contig.deferred_ins_clip) add_joint(site);
        }
    }
    std::ifstream in(path);
    if (!in) { error="failed opening BED for support annotation: "+path; return false; }
    const std::string temporary=path+".support.tmp";
    std::ofstream out(temporary);
    out << "#contig\tstart\tend\tsource\ttype\tvariant_read_support\treference_support\n";
    std::string line;
    while (std::getline(in,line)) {
        if (line.empty() || line[0]=='#') continue;
        std::istringstream row(line);
        std::vector<std::string> fields;
        std::string field;
        while (row>>field) fields.push_back(field);
        if (fields.size()!=5 && fields.size()!=7) {
            out.close(); std::remove(temporary.c_str()); error="invalid final BED support row: "+line; return false;
        }
        std::uint64_t start=0,end=0;
        std::istringstream coordinates(fields[1]+" "+fields[2]);
        if (!(coordinates>>start>>end) || start>=end) {
            out.close(); std::remove(temporary.c_str()); error="invalid final BED support coordinates"; return false;
        }
        const std::string paired=";PAIRED_INS_CLIP";
        std::string type=fields[4];
        const bool is_paired=type.size()>=paired.size() && type.compare(type.size()-paired.size(),paired.size(),paired)==0;
        if (is_paired) type.resize(type.size()-paired.size());
        const Evidence* match=nullptr;
        std::size_t overlapping=0, exact_matches=0;
        const bool pure_singleton = fields[3]=="CHAIN" && !is_paired &&
            (type=="INSERTION" || type=="DELETION" || type=="CLIP" || type=="MISMATCH");
        if (fields[3]=="CHAIN" || (is_paired && (fields[3]=="CHAIN+CLIP" || fields[3]=="CHAIN+INSERTION"))) {
            for (const auto& e : by_contig[fields[0]]) {
                if (e.start<end && e.end>start) ++overlapping;
                if (e.start==start && e.end==end && e.type==type) { match=&e; ++exact_matches; }
            }
        }
        if(fields[3]=="CHAIN" || is_paired) {
            const Evidence* rescued=nullptr; std::size_t count=0;
            for(const auto& evidence:joint_evidence[fields[0]])
                if(evidence.start==start && evidence.end==end && evidence.type==type) {rescued=&evidence;++count;}
            if(count==1) {match=rescued;overlapping=1;exact_matches=1;}
            else if(count>1 && pure_singleton) {match=nullptr;exact_matches=count;}
        }
        for (std::size_t i=0;i<5;++i) out << (i ? "\t" : "") << fields[i];
        // A pure singleton has its own exact evidence. Other enclosing chains
        // (including terminal chains omitted from BED) must not erase it.
        if (match && ((pure_singleton || type=="MULTI_CHAIN") ? exact_matches==1 : overlapping==1)) {
            out << '\t' << match->variant << '\t';
            if (match->reference<0) out << '.';
            else out << std::fixed << std::setprecision(6) << match->reference;
        } else out << "\t.\t.";
        out << '\n';
    }
    const bool read_ok=in.eof();
    in.close(); out.close();
    if (!read_ok || !out || std::rename(temporary.c_str(),path.c_str())!=0) {
        std::remove(temporary.c_str()); error="failed writing final BED support annotation"; return false;
    }
    error.clear(); return true;
}



void AnnotateLcrSiteBalance(DepthRegionTable& depths, const VariantSiteTable& site_table) {
    for (std::size_t i = 0; i < depths.contigs.size(); ++i) {
        const auto& sites = site_table.contigs.at(i).sites;
        for (auto& region : depths.contigs[i].regions) {
            if (region.type != DepthRegionType::kLcr) continue;
            std::size_t callable = 0, balanced_count = 0;
            auto it = std::lower_bound(sites.begin(), sites.end(), region.start,
                [](const VariantSite& site, std::uint32_t p) { return site.boundary < p; });
            for (; it != sites.end() && it->boundary < region.end; ++it) {
                const auto& site = *it;
                if (site.type == VariantSiteType::kClip || !site.local_coverage) continue;
                if (site.type != VariantSiteType::kInsertion &&
                    (site.start < region.start || site.end > region.end)) continue;
                const std::uint64_t v = site.variant_read_ids.size(), n = site.local_coverage;
                ++callable;
                if (v >= 2 && v <= n && n-v >= 2 && 2*n <= 5*v && 5*v <= 3*n)
                    ++balanced_count;
            }
            region.all_sites_balanced = callable > 0 && balanced_count == callable;
        }
    }
}

bool DetectLcrMultiBridges(
    const FastaSummary& fasta_summary,
    const DepthRegionTable& depth_regions,
    const SiteChainTable& chain_table,
    LcrMultiBridgeTable& bridge_table,
    std::string& error_message,
    bool haplotype_resolved) {
    bridge_table = LcrMultiBridgeTable{};
    if (fasta_summary.contigs.size() != depth_regions.contigs.size() ||
        depth_regions.contigs.size() != chain_table.contigs.size()) {
        error_message = "contig count mismatch in LCR multi-chain detection";
        return false;
    }

    const std::size_t missing = std::numeric_limits<std::size_t>::max();
    struct Candidate {
        std::size_t region_index;
        std::size_t left_index;
        std::size_t right_index;
        std::uint32_t offset;
        double score;
        std::int64_t left_gap;
        std::int64_t right_gap;
    };
    for (std::size_t contig_i = 0; contig_i < depth_regions.contigs.size(); ++contig_i) {
        const ContigDepthRegions& depth = depth_regions.contigs[contig_i];
        const ContigSiteChains& chains = chain_table.contigs[contig_i];
        const ContigInfo& contig = fasta_summary.contigs[contig_i];
        if (depth.contig_name != chains.contig_name || depth.contig_name != contig.name ||
            contig.length < 0) {
            error_message = "contig order mismatch in LCR multi-chain detection";
            return false;
        }
        std::vector<SiteChain> multi = chains.multi_node_chains;
        std::vector<std::vector<std::size_t> > members(multi.size());
        for (std::size_t i=0; i<multi.size(); ++i) members[i].push_back(i);
        std::vector<std::pair<std::uint32_t, std::size_t> > by_end;
        std::vector<std::pair<std::uint32_t, std::size_t> > by_start;
        by_end.reserve(multi.size());
        by_start.reserve(multi.size());
        for (std::size_t i = 0; i < multi.size(); ++i) {
            if (multi[i].start >= multi[i].end ||
                multi[i].end > static_cast<std::uint64_t>(contig.length)) {
                error_message = "invalid multi-node chain in LCR bridge detection";
                return false;
            }
            by_end.push_back(std::make_pair(multi[i].end, i));
            by_start.push_back(std::make_pair(multi[i].start, i));
        }
        std::sort(by_end.begin(), by_end.end());
        std::sort(by_start.begin(), by_start.end());
        std::vector<Candidate> candidates;
        for (std::size_t region_i = 0; region_i < depth.regions.size(); ++region_i) {
            const DepthRegion& region = depth.regions[region_i];
            if (region.type != DepthRegionType::kLcr) continue;
            if (region.start >= region.end ||
                region.end > static_cast<std::uint64_t>(contig.length)) {
                error_message = "invalid LCR interval in bridge detection";
                return false;
            }
            if (region.start <= kTerminalLcrDistance ||
                static_cast<std::uint64_t>(contig.length) - region.end <=
                    kTerminalLcrDistance) continue;
            const std::uint32_t left_low = region.start > kLcrMultiBoundaryTolerance
                ? region.start - kLcrMultiBoundaryTolerance : 0;
            const std::uint32_t left_high = static_cast<std::uint32_t>(
                std::min<std::uint64_t>(region.start +
                    static_cast<std::uint64_t>(kLcrMultiBoundaryTolerance),
                    std::numeric_limits<std::uint32_t>::max()));
            const std::uint32_t right_low = region.end > kLcrMultiBoundaryTolerance
                ? region.end - kLcrMultiBoundaryTolerance : 0;
            const std::uint32_t right_high = static_cast<std::uint32_t>(
                std::min<std::uint64_t>(region.end +
                    static_cast<std::uint64_t>(kLcrMultiBoundaryTolerance),
                    std::numeric_limits<std::uint32_t>::max()));
            const auto left_begin = std::lower_bound(by_end.begin(), by_end.end(),
                std::make_pair(left_low, std::size_t(0)));
            const auto left_limit = std::upper_bound(by_end.begin(), by_end.end(),
                std::make_pair(left_high, std::numeric_limits<std::size_t>::max()));
            const auto right_begin = std::lower_bound(by_start.begin(), by_start.end(),
                std::make_pair(right_low, std::size_t(0)));
            const auto right_limit = std::upper_bound(by_start.begin(), by_start.end(),
                std::make_pair(right_high, std::numeric_limits<std::size_t>::max()));
            // Complete-link groups: every member must overlap every other member
            // by at least half the shorter ORIGINAL chain, not the growing union.
            auto group_side = [&](bool left_side) {
                std::vector<std::size_t> eligible;
                auto begin = left_side ? left_begin : right_begin;
                auto limit = left_side ? left_limit : right_limit;
                for (auto it=begin; it!=limit; ++it) {
                    const auto& c=multi[it->second];
                    if (haplotype_resolved && region.combined_depth_fully_recovered &&
                        c.end-c.start < 50 &&
                        (left_side ? (c.start<region.start && c.end<region.end)
                                   : (c.start>region.start && c.end>region.end))) {
                        // Reject short sides before grouping their coordinates.
                        continue;
                    }
                    if (left_side ? (c.start<region.start && c.end<region.end)
                                  : (c.start>region.start && c.end>region.end))
                        eligible.push_back(it->second);
                }
                auto distance = [&](std::size_t i) {
                    return std::abs(left_side ? static_cast<std::int64_t>(region.start)-multi[i].end
                                             : static_cast<std::int64_t>(multi[i].start)-region.end);
                };
                std::sort(eligible.begin(), eligible.end(), [&](std::size_t x,std::size_t y) {
                    if(distance(x)!=distance(y)) return distance(x)<distance(y);
                    if(multi[x].score!=multi[y].score) return multi[x].score>multi[y].score;
                    return multi[x].chain_id<multi[y].chain_id;
                });
                std::vector<std::vector<std::size_t> > groups;
                for(auto i:eligible) {
                    bool added=false;
                    for(auto& group:groups) {
                        bool fits=true;
                        for(auto j:group) {
                            const auto lo=std::max(multi[i].start,multi[j].start);
                            const auto hi=std::min(multi[i].end,multi[j].end);
                            const auto shorter=std::min(multi[i].end-multi[i].start,multi[j].end-multi[j].start);
                            if(hi<=lo || 2ULL*(hi-lo)<shorter) { fits=false; break; }
                        }
                        if(fits) { group.push_back(i); added=true; break; }
                    }
                    if(!added) groups.push_back({i});
                }
                std::vector<std::size_t> result;
                for(const auto& group:groups) {
                    if(group.size()==1) { result.push_back(group[0]); continue; }
                    SiteChain merged=multi[group[0]];
                    // Keep the nearest member as representative; node count is unique.
                    for(std::size_t k=1;k<group.size();++k) {
                        const auto& c=multi[group[k]];
                        merged.start=std::min(merged.start,c.start);
                        merged.end=std::max(merged.end,c.end);
                        merged.score=std::max(merged.score,c.score);
                        merged.node_indices.insert(merged.node_indices.end(),c.node_indices.begin(),c.node_indices.end());
                    }
                    std::sort(merged.node_indices.begin(),merged.node_indices.end());
                    merged.node_indices.erase(std::unique(merged.node_indices.begin(),merged.node_indices.end()),merged.node_indices.end());
                    result.push_back(multi.size()); multi.push_back(merged); members.push_back(group);
                }
                return result;
            };
            const auto left_groups=group_side(true);
            const auto right_groups=group_side(false);
            for(auto i:left_groups) {
                const auto gap=static_cast<std::int64_t>(region.start)-multi[i].end;
                candidates.push_back({region_i,i,missing,static_cast<std::uint32_t>(std::abs(gap)),multi[i].score,gap,0});
            }
            for(auto i:right_groups) {
                const auto gap=static_cast<std::int64_t>(multi[i].start)-region.end;
                candidates.push_back({region_i,missing,i,static_cast<std::uint32_t>(std::abs(gap)),multi[i].score,0,gap});
            }
            for(auto li:left_groups) for(auto ri:right_groups) {
                if(multi[li].end>multi[ri].start) continue;
                bool shared=false;
                for(auto l:members[li]) for(auto r:members[ri]) if(l==r) shared=true;
                if(shared) continue;
                const auto lg=static_cast<std::int64_t>(region.start)-multi[li].end;
                const auto rg=static_cast<std::int64_t>(multi[ri].start)-region.end;
                candidates.push_back({region_i,li,ri,static_cast<std::uint32_t>(std::abs(lg)+std::abs(rg)),
                    multi[li].score+multi[ri].score,lg,rg});
            }
        }

        std::sort(candidates.begin(), candidates.end(),
            [&depth, &multi, missing](const Candidate& a, const Candidate& b) {
                const bool both_a=a.left_index!=missing && a.right_index!=missing;
                const bool both_b=b.left_index!=missing && b.right_index!=missing;
                if (both_a!=both_b) return both_a;
                if (a.offset != b.offset) return a.offset < b.offset;
                if (a.score != b.score) return a.score > b.score;
                if (depth.regions[a.region_index].start !=
                    depth.regions[b.region_index].start)
                    return depth.regions[a.region_index].start <
                           depth.regions[b.region_index].start;
                const auto ai=a.left_index!=missing?a.left_index:a.right_index;
                const auto bi=b.left_index!=missing?b.left_index:b.right_index;
                if (multi[ai].start!=multi[bi].start) return multi[ai].start<multi[bi].start;
                if (multi[ai].chain_id!=multi[bi].chain_id) return multi[ai].chain_id<multi[bi].chain_id;
                if (a.right_index!=b.right_index) return a.right_index<b.right_index;
                return a.region_index<b.region_index;
            });
        std::vector<std::uint8_t> used_chains(multi.size(), 0);
        std::vector<std::uint8_t> used_regions(depth.regions.size(), 0);
        std::vector<Candidate> selected;
        for (const Candidate& candidate : candidates) {
            auto is_used = [&](std::size_t i) {
                if(i==missing) return false;
                for(auto m:members[i]) if(used_chains[m]) return true;
                return false;
            };
            if(used_regions[candidate.region_index] || is_used(candidate.left_index) || is_used(candidate.right_index)) continue;
            used_regions[candidate.region_index]=1;
            if(candidate.left_index!=missing) for(auto m:members[candidate.left_index]) used_chains[m]=1;
            if(candidate.right_index!=missing) for(auto m:members[candidate.right_index]) used_chains[m]=1;
            selected.push_back(candidate);
        }
        std::sort(selected.begin(), selected.end(),
            [&depth](const Candidate& a, const Candidate& b) {
                return depth.regions[a.region_index].start <
                       depth.regions[b.region_index].start;
            });
        for (const Candidate& candidate : selected) {
            const DepthRegion& region = depth.regions[candidate.region_index];
            const SiteChain* left=candidate.left_index==missing?nullptr:&multi[candidate.left_index];
            const SiteChain* right=candidate.right_index==missing?nullptr:&multi[candidate.right_index];
            LcrMultiBridge bridge;
            bridge.kind=left && right?LcrMultiBridgeKind::kBoth:left?LcrMultiBridgeKind::kLeft:LcrMultiBridgeKind::kRight;
            bridge.contig_index=contig_i; bridge.lcr_id=region.region_id;
            bridge.lcr_start=region.start; bridge.lcr_end=region.end;
            if(left) { bridge.left_chain_id=left->chain_id; bridge.left_start=left->start; bridge.left_end=left->end; }
            if(right) { bridge.right_chain_id=right->chain_id; bridge.right_start=right->start; bridge.right_end=right->end; }
            if(left) for(auto m:members[candidate.left_index]) bridge.left_member_chain_ids.push_back(multi[m].chain_id);
            if(right) for(auto m:members[candidate.right_index]) bridge.right_member_chain_ids.push_back(multi[m].chain_id);
            bridge.left_gap=candidate.left_gap; bridge.right_gap=candidate.right_gap;
            bridge_table.bridges.push_back(bridge);
        }
    }

    return true;
}

bool FilterLcrForFinalMisassembly(
    const FastaSummary& fasta_summary,
    DepthRegionTable& depth_regions,
    const SiteChainTable& chain_table,
    double global_depth,
    const DepthRegionConfig& config,
    std::uint64_t& filtered_count,
    std::string& error_message,
    bool haplotype_resolved) {
    filtered_count = 0;
    if (fasta_summary.contigs.size() != depth_regions.contigs.size() ||
        depth_regions.contigs.size() != chain_table.contigs.size() ||
        !std::isfinite(global_depth) || global_depth <= 0.0) {
        error_message = "invalid contig tables or global depth for LCR filtering";
        return false;
    }
    for (std::size_t i = 0; i < depth_regions.contigs.size(); ++i) {
        ContigDepthRegions& depth = depth_regions.contigs[i];
        const ContigSiteChains& chains = chain_table.contigs[i];
        const ContigInfo& contig = fasta_summary.contigs[i];
        if (depth.contig_name != chains.contig_name || depth.contig_name != contig.name ||
            contig.length < 0) {
            error_message = "contig order mismatch in LCR filtering";
            return false;
        }
        std::vector<std::uint32_t> multi_starts;
        std::vector<std::uint32_t> multi_ends;
        std::vector<std::uint32_t> long_multi_starts, long_multi_ends;
        std::vector<std::uint32_t> clip_starts;
        std::vector<std::uint32_t> clip_ends;
        for (const SiteChain& chain : chains.multi_node_chains) {
            multi_starts.push_back(chain.start);
            multi_ends.push_back(chain.end);
            if (chain.end-chain.start >= 50) {
                long_multi_starts.push_back(chain.start);
                long_multi_ends.push_back(chain.end);
            }
        }
        for (const SiteChain& chain : chains.singleton_chains) {
            if (chain.singleton_type != VariantSiteType::kClip) continue;
            clip_starts.push_back(chain.start);
            clip_ends.push_back(chain.end);
        }
        std::sort(multi_starts.begin(), multi_starts.end());
        std::sort(multi_ends.begin(), multi_ends.end());
        std::sort(long_multi_starts.begin(), long_multi_starts.end());
        std::sort(long_multi_ends.begin(), long_multi_ends.end());
        std::sort(clip_starts.begin(), clip_starts.end());
        std::sort(clip_ends.begin(), clip_ends.end());
        const auto count_nearby = [](const std::vector<std::uint32_t>& starts,
                                     const std::vector<std::uint32_t>& ends,
                                     std::uint32_t left, std::uint64_t right) {
            const std::size_t begun = std::upper_bound(starts.begin(), starts.end(), right) - starts.begin();
            const std::size_t ended = std::lower_bound(ends.begin(), ends.end(), left) - ends.begin();
            return begun - ended;
        };
        for (DepthRegion& region : depth.regions) {
            if (region.type != DepthRegionType::kLcr) continue;
            if (region.start >= region.end || region.end > static_cast<std::uint64_t>(contig.length)) {
                error_message = "invalid LCR interval in filtering: " + depth.contig_name;
                return false;
            }
            const std::uint32_t left = region.start > kLcrNearbyEventDistance
                ? region.start - kLcrNearbyEventDistance : 0;
            const std::uint64_t right = std::min<std::uint64_t>(
                contig.length, static_cast<std::uint64_t>(region.end) + kLcrNearbyEventDistance);
            const std::size_t all_multi_count = count_nearby(multi_starts, multi_ends, left, right);
            const bool restrict_short = haplotype_resolved && region.combined_depth_fully_recovered;
            const std::size_t multi_count = restrict_short
                ? count_nearby(long_multi_starts, long_multi_ends, left, right) : all_multi_count;
            const std::size_t clip_count = count_nearby(clip_starts, clip_ends, left, right);
            const double combined = region.mean_depth + region.mapq0_mean_depth;
            const double global_low = global_depth * config.global_lcr_ratio;
            const double global_high = global_depth * config.global_hcr_ratio;
            const bool normal = combined > global_low && combined < global_high;
            const bool whole_contig = region.start == 0 &&
                region.end == static_cast<std::uint64_t>(contig.length);
            region.filtered_from_final = region.all_sites_balanced || (!whole_contig &&
                region.residual_low_regions.empty() && normal && multi_count == 0 && clip_count == 0);
            if (region.filtered_from_final) ++filtered_count;
        }
    }

    return true;
}

bool WriteCandidateMisassemblyBed(
    const FastaSummary& fasta_summary,
    const DepthRegionTable& depth_regions,
    const SiteChainTable& chain_table,
    const std::string& output_path,
    std::uint64_t& interval_count,
    std::string& error_message,
    const LcrMultiBridgeTable* bridges) {
    interval_count = 0;
    if (fasta_summary.contigs.size() != depth_regions.contigs.size() ||
        depth_regions.contigs.size() != chain_table.contigs.size()) {
        error_message = "FASTA, depth-region, and chain tables differ in contig count";
        return false;
    }

    struct Interval {
        std::string contig;
        std::uint32_t start;
        std::uint32_t end;
        std::uint8_t sources;
        std::uint8_t types;
    };
    const std::uint8_t kChain = 1;
    const std::uint8_t kLcr = 2;
    const std::uint8_t kHcr = 4;
    const std::uint8_t kBridge = 8;
    const std::uint8_t kLcrType = 1;
    const std::uint8_t kMultiType = 2;
    const std::uint8_t kMismatchType = 4;
    const std::uint8_t kInsertionType = 8;
    const std::uint8_t kDeletionType = 16;
    const std::uint8_t kClipType = 32;
    const std::uint8_t kHcrType = 64;
    const std::uint8_t kBridgeType = 128;
    std::vector<Interval> intervals;

    for (std::size_t contig_i = 0; contig_i < depth_regions.contigs.size();
         ++contig_i) {
        const ContigDepthRegions& depth = depth_regions.contigs[contig_i];
        const ContigSiteChains& chains = chain_table.contigs[contig_i];
        const ContigInfo& contig = fasta_summary.contigs[contig_i];
        if (depth.contig_name != chains.contig_name ||
            depth.contig_name != contig.name || contig.length < 0) {
            error_message = "FASTA, depth-region, and chain tables differ in contig order or length";
            return false;
        }
        std::unordered_set<std::uint64_t> bridged_lcr_ids;
        std::unordered_set<std::uint32_t> bridged_chain_ids;
        if (bridges != nullptr) {
            std::unordered_set<std::uint64_t> balanced_ids;
            for (const auto& region : depth.regions)
                if (region.all_sites_balanced) balanced_ids.insert(region.region_id);
            for (const LcrMultiBridge& bridge : bridges->bridges) {
                if (bridge.contig_index != contig_i) continue;
                const bool has_left=bridge.kind!=LcrMultiBridgeKind::kRight;
                const bool has_right=bridge.kind!=LcrMultiBridgeKind::kLeft;
                if (bridge.lcr_start>=bridge.lcr_end || bridge.lcr_end>static_cast<std::uint64_t>(contig.length) ||
                    (has_left && (!bridge.left_chain_id || bridge.left_start>=bridge.left_end ||
                        bridge.left_start>=bridge.lcr_start || bridge.left_end>=bridge.lcr_end)) ||
                    (has_right && (!bridge.right_chain_id || bridge.right_start>=bridge.right_end ||
                        bridge.right_start<=bridge.lcr_start || bridge.right_end<=bridge.lcr_end ||
                        bridge.right_end>static_cast<std::uint64_t>(contig.length))) ||
                    (has_left && has_right && bridge.left_end>bridge.right_start)) {
                    error_message="LCR multi-bridge has an invalid interval"; return false;
                }
                bridged_lcr_ids.insert(bridge.lcr_id);
                if(has_left) bridged_chain_ids.insert(bridge.left_chain_id);
                if(has_right) bridged_chain_ids.insert(bridge.right_chain_id);
                bridged_chain_ids.insert(bridge.left_member_chain_ids.begin(),bridge.left_member_chain_ids.end());
                bridged_chain_ids.insert(bridge.right_member_chain_ids.begin(),bridge.right_member_chain_ids.end());
                // Suppress the assembled bridge as a unit, including its member chains.
                if (balanced_ids.count(bridge.lcr_id)) continue;
                intervals.push_back({depth.contig_name,
                    has_left?bridge.left_start:bridge.lcr_start,
                    has_right?bridge.right_end:bridge.lcr_end,kBridge,kBridgeType});
            }
        }
        for (const DepthRegion& region : depth.regions) {
            if (region.start >= region.end ||
                static_cast<std::uint64_t>(region.end) >
                    static_cast<std::uint64_t>(contig.length)) {
                error_message = "depth region has an empty or invalid interval";
                return false;
            }
            if (region.type == DepthRegionType::kHcr) {
                const std::vector<std::pair<std::uint32_t, std::uint32_t> >&
                    dropped = chains.dropped_multi_intervals;
                const auto it = std::lower_bound(
                    dropped.begin(), dropped.end(), region.start,
                    [](const std::pair<std::uint32_t, std::uint32_t>& interval,
                       std::uint32_t start) { return interval.second <= start; });
                if (it != dropped.end() && it->first < region.end) continue;
                intervals.push_back({depth.contig_name, region.start, region.end,
                                     kHcr, kHcrType});
            } else {
                if (bridged_lcr_ids.count(region.region_id) != 0) continue;
                if (region.filtered_from_final) continue;
                const bool covers_whole_contig =
                    region.start == 0 && region.end ==
                        static_cast<std::uint64_t>(contig.length);
                if (!covers_whole_contig &&
                    (region.start <= kTerminalLcrDistance ||
                     static_cast<std::uint64_t>(contig.length) - region.end <=
                         kTerminalLcrDistance)) continue;
                intervals.push_back({depth.contig_name, region.start, region.end,
                                     kLcr, kLcrType});
            }
        }
        for (const SiteChain& chain : chains.multi_node_chains) {
            if (chain.start >= chain.end ||
                chain.end > static_cast<std::uint64_t>(contig.length)) {
                error_message = "multi-node chain has an empty or invalid interval";
                return false;
            }
            if (bridged_chain_ids.count(chain.chain_id) != 0) continue;
            // Filter before merging so a terminal chain cannot extend another event.
            // Unlike LCR, whole-contig multi-node chains have no exemption.
            if (chain.start <= kTerminalMultiChainDistance ||
                static_cast<std::uint64_t>(contig.length) - chain.end <=
                    kTerminalMultiChainDistance) continue;
            intervals.push_back({chains.contig_name, chain.start, chain.end,
                                 kChain, kMultiType});
        }
        for (const SiteChain& chain : chains.singleton_chains) {
            if (chain.start >= chain.end) {
                error_message = "single-node chain has an empty or invalid interval";
                return false;
            }
            if (chain.singleton_type == VariantSiteType::kClip &&
                (chain.start <= kTerminalClipDistance ||
                 chain.end >= static_cast<std::uint64_t>(contig.length) ||
                 static_cast<std::uint64_t>(contig.length) - chain.end <= kTerminalClipDistance)) continue;
            std::uint8_t type = 0;
            switch (chain.singleton_type) {
                case VariantSiteType::kMismatch: type = kMismatchType; break;
                case VariantSiteType::kInsertion: type = kInsertionType; break;
                case VariantSiteType::kDeletion: type = kDeletionType; break;
                case VariantSiteType::kClip: type = kClipType; break;
            }
            intervals.push_back({chains.contig_name, chain.start, chain.end,
                                 kChain, type});
        }
    }
    std::sort(intervals.begin(), intervals.end(),
        [](const Interval& lhs, const Interval& rhs) {
            if (lhs.contig != rhs.contig) return lhs.contig < rhs.contig;
            if (lhs.start != rhs.start) return lhs.start < rhs.start;
            if (lhs.end != rhs.end) return lhs.end < rhs.end;
            return lhs.sources < rhs.sources;
        });

    std::FILE* output = std::fopen(output_path.c_str(), "w");
    if (output == NULL) {
        error_message = "failed to open merged misassembly BED: " + output_path;
        return false;
    }
    if (std::fprintf(output, "#contig\tstart\tend\tsource\ttype\n") < 0) {
        std::fclose(output);
        error_message = "failed to write merged misassembly BED header";
        return false;
    }
    const auto write_interval = [&](const Interval& interval) {
        std::string source;
        if (interval.sources & kChain) source = "CHAIN";
        if (interval.sources & kLcr) {
            if (!source.empty()) source += '+';
            source += "LCR";
        }
        if (interval.sources & kHcr) {
            if (!source.empty()) source += '+';
            source += "HCR";
        }
        if (interval.sources & kBridge) {
            if (!source.empty()) source += '+';
            source += "LCR_MULTI_BRIDGE";
        }
        std::string types;
        const auto append_type = [&](std::uint8_t flag, const char* name) {
            if (!(interval.types & flag)) return;
            if (!types.empty()) types += ';';
            types += name;
        };
        append_type(kLcrType, "LCR");
        append_type(kHcrType, "HCR");
        append_type(kBridgeType, "LCR_MULTI_BRIDGE");
        append_type(kMultiType, "MULTI_CHAIN");
        append_type(kMismatchType, "MISMATCH");
        append_type(kInsertionType, "INSERTION");
        append_type(kDeletionType, "DELETION");
        append_type(kClipType, "CLIP");
        return std::fprintf(output, "%s\t%u\t%u\t%s\t%s\n",
            interval.contig.c_str(), interval.start, interval.end, source.c_str(),
            types.c_str()) >= 0;
    };
    for (const Interval& interval : intervals) {
        if (!write_interval(interval)) {
            std::fclose(output);
            error_message = "failed to write merged misassembly BED: " + output_path;
            return false;
        }
        ++interval_count;
    }
    if (std::fclose(output) != 0) {
        error_message = "failed to close merged misassembly BED: " + output_path;
        return false;
    }
    error_message.clear();
    return true;
}
