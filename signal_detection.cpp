#include "signal_detection.h"
#include "kthread.h"
#include "ktime.h"
#include "alignment_reference.h"
#include "deletion_overlap.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {

struct JointCandidateContext {
    std::set<std::uint32_t> insertion_boundaries, clip_boundaries;
    std::vector<VariantSite>* deferred = nullptr;
    std::uint64_t windows=0, coverage_rejected=0;
};
thread_local JointCandidateContext* joint_context = nullptr;

struct SignalTiming {
    double mismatch = 0.0, insertion = 0.0, deletion = 0.0, clip = 0.0;
    double coverage = 0.0, insertion_normalize = 0.0;
    double insertion_sort = 0.0, insertion_cluster = 0.0;
    double coverage_index = 0.0, aggregation = 0.0;
    std::uint64_t coverage_calls = 0, scanned_intervals = 0;
    std::uint64_t early_skipped = 0;
    std::uint64_t insertion_windows_skipped = 0, insertion_cluster_calls = 0;
    double cluster_grouping = 0.0, cluster_read_index = 0.0;
    double cluster_ambiguity = 0.0, cluster_support = 0.0;
    double cluster_sort = 0.0, cluster_assignment = 0.0, edit_distance = 0.0;
    std::uint64_t cluster_groups = 0, single_group_windows = 0;
    std::uint64_t max_cluster_groups = 0, max_sequence_length = 0;
    std::uint64_t compatibility_queries = 0, self_queries = 0;
    std::uint64_t short_rejects = 0, length_rejects = 0;
    std::uint64_t distinct_pairs = 0, edit_calls = 0, distinct_edit_pairs = 0;
    std::uint64_t edit_pair_queries = 0, edit_cache_hits = 0;
    std::uint64_t max_cache_entries = 0;

    void Merge(const SignalTiming& other) {
        mismatch += other.mismatch;
        insertion += other.insertion;
        deletion += other.deletion;
        clip += other.clip;
        coverage += other.coverage;
        insertion_normalize += other.insertion_normalize;
        insertion_sort += other.insertion_sort;
        insertion_cluster += other.insertion_cluster;
        coverage_index += other.coverage_index;
        aggregation += other.aggregation;
        coverage_calls += other.coverage_calls;
        scanned_intervals += other.scanned_intervals;
        early_skipped += other.early_skipped;
        insertion_windows_skipped += other.insertion_windows_skipped;
        insertion_cluster_calls += other.insertion_cluster_calls;
        cluster_grouping += other.cluster_grouping;
        cluster_read_index += other.cluster_read_index;
        cluster_ambiguity += other.cluster_ambiguity;
        cluster_support += other.cluster_support;
        cluster_sort += other.cluster_sort;
        cluster_assignment += other.cluster_assignment;
        edit_distance += other.edit_distance;
        cluster_groups += other.cluster_groups;
        single_group_windows += other.single_group_windows;
        max_cluster_groups = std::max(max_cluster_groups, other.max_cluster_groups);
        max_sequence_length = std::max(max_sequence_length, other.max_sequence_length);
        compatibility_queries += other.compatibility_queries;
        self_queries += other.self_queries;
        short_rejects += other.short_rejects;
        length_rejects += other.length_rejects;
        distinct_pairs += other.distinct_pairs;
        edit_calls += other.edit_calls;
        distinct_edit_pairs += other.distinct_edit_pairs;
        edit_pair_queries += other.edit_pair_queries;
        edit_cache_hits += other.edit_cache_hits;
        max_cache_entries = std::max(max_cache_entries, other.max_cache_entries);
    }
};

struct InsertionGroupPairHash {
    std::size_t operator()(const std::pair<std::size_t, std::size_t>& key) const {
        const std::size_t first = std::hash<std::size_t>()(key.first);
        const std::size_t second = std::hash<std::size_t>()(key.second);
        return first ^ (second + static_cast<std::size_t>(0x9e3779b9U) +
                        (first << 6) + (first >> 2));
    }
};

thread_local SignalTiming signal_timing;

class SignalScopedTimer {
public:
    explicit SignalScopedTimer(double& seconds)
        : seconds_(seconds), start_(realtime()) {}
    ~SignalScopedTimer() { seconds_ += realtime() - start_; }
private:
    double& seconds_;
    double start_;
};

bool SkipLowSupport(const VariantSite& site) {
    if (site.support > 3) return false;

    ++signal_timing.early_skipped;
    return true;
}



bool PositionIsInNRegion(
    const std::vector<NRegion>& regions,
    std::uint32_t position) {
    const std::int64_t pos = static_cast<std::int64_t>(position);
    std::size_t left = 0;
    std::size_t right = regions.size();
    while (left < right) {
        const std::size_t mid = left + (right - left) / 2;
        if (regions[mid].start <= pos) {
            left = mid + 1;
        } else {
            right = mid;
        }
    }
    if (left == 0) return false;
    const NRegion& candidate = regions[left - 1];
    return candidate.start <= pos && pos < candidate.end;
}

bool IntervalOverlapsNRegion(
    const std::vector<NRegion>& regions,
    std::uint32_t start,
    std::uint32_t end) {
    if (start >= end || regions.empty()) return false;

    const std::int64_t interval_start = static_cast<std::int64_t>(start);
    const std::int64_t interval_end = static_cast<std::int64_t>(end);
    std::size_t left = 0;
    std::size_t right = regions.size();
    while (left < right) {
        const std::size_t mid = left + (right - left) / 2;
        if (regions[mid].end <= interval_start) {
            left = mid + 1;
        } else {
            right = mid;
        }
    }
    return left < regions.size() && regions[left].start < interval_end;
}

bool CoordinatesAreWithinTolerance(
    std::uint32_t lhs,
    std::uint32_t rhs,
    std::uint32_t tolerance) {
    return lhs >= rhs ? lhs - rhs <= tolerance : rhs - lhs <= tolerance;
}

bool IsCanonicalBase(char base) {
    return base == 'A' || base == 'C' || base == 'G' || base == 'T';
}





class LocalCoverageIndex {
public:
    explicit LocalCoverageIndex(const ContigSupportTrack& track)
        : track_(track), insertion_paths_(track), intervals_(track.matched_intervals),
          prefix_max_end_(track.matched_intervals.size(), 0) {
        std::uint32_t max_end = 0;
        for (std::size_t i = 0; i < intervals_.size(); ++i) {
            max_end = std::max(max_end, intervals_[i].end);
            prefix_max_end_[i] = max_end;
        }
    }

    void AddReadsCovering(
        std::uint32_t start,
        std::uint32_t end,
        std::unordered_set<ReadId>& read_ids) const {
        if (start >= end || intervals_.empty()) return;
        const std::vector<ReadMatchInterval>::const_iterator upper =
            std::upper_bound(
                intervals_.begin(),
                intervals_.end(),
                start,
                [](std::uint32_t position, const ReadMatchInterval& interval) {
                    return position < interval.start;
                });
        std::size_t i = static_cast<std::size_t>(
            upper - intervals_.begin());
        while (i > 0) {
            --i;
            if (prefix_max_end_[i] < end) break;
            ++signal_timing.scanned_intervals;
            const ReadMatchInterval& interval = intervals_[i];
            if (interval.end >= end) read_ids.insert(interval.read_id);
        }
    }

    void AddDeletionReads(std::uint32_t start, std::uint32_t end,
                          std::unordered_set<ReadId>& reads) const {
        const auto limit=InsertionReferenceNoiseLimit(end-start);
        if (end-start>=50 && !insertion_paths_.Empty()) {
            for (const auto* path : insertion_paths_.FindOverlapping(start,end))
                if (insertion_paths_.ObservesLongDeletion(*path,start,end,limit)) reads.insert(path->read_id);
        } else AddReadsCovering(start,end,reads);
        VisitOverlappingDeletions(track_,start,end,[&](const NormalizedDeletionEvent& e) {
            if (end-start<50 || e.end-e.start>limit) reads.erase(e.read_id);
        });
        if (end-start>=50) {
            auto it=std::lower_bound(track_.normalized_insertions.begin(),track_.normalized_insertions.end(),start,
                [](const NormalizedInsertionEvent& e,std::uint32_t p) { return e.boundary<p; });
            for (;it!=track_.normalized_insertions.end() && it->boundary<=end;++it)
                if(it->sequence_length>limit) reads.erase(it->read_id);
        }
    }

    void AddInsertionReads(std::uint32_t boundary,
                           std::unordered_set<ReadId>& reads,
                           std::size_t target_length) const {
        const bool short_insertion = target_length > 0 && target_length < 50;
        if (insertion_paths_.Empty() && boundary >= kInsertionBoundaryTolerance &&
            static_cast<std::uint64_t>(boundary) + kInsertionBoundaryTolerance <=
                std::numeric_limits<std::uint32_t>::max())
            AddReadsCovering(boundary - kInsertionBoundaryTolerance,
                            boundary + kInsertionBoundaryTolerance, reads);
        insertion_paths_.AddReads(boundary, reads, InsertionReferenceNoiseLimit(target_length));
        const std::uint32_t tolerance = short_insertion ? 0 : kInsertionSiteTolerance;
        const std::uint32_t low = boundary > tolerance ? boundary - tolerance : 0;
        auto it = std::lower_bound(track_.normalized_insertions.begin(),
            track_.normalized_insertions.end(), low,
            [](const NormalizedInsertionEvent& e, std::uint32_t b) { return e.boundary < b; });
        while (it != track_.normalized_insertions.end() &&
            static_cast<std::uint64_t>(it->boundary) <=
                static_cast<std::uint64_t>(boundary) + tolerance) {
            if (it->sequence_length > InsertionReferenceNoiseLimit(target_length))
                reads.erase(it->read_id);
            ++it;
        }
    }

private:
    const ContigSupportTrack& track_;
    AlignmentReferenceIndex insertion_paths_;
    const std::vector<ReadMatchInterval>& intervals_;
    std::vector<std::uint32_t> prefix_max_end_;
};

void AddReferenceObservingReads(
    const LocalCoverageIndex& coverage_index,
    const VariantSite& site,
    std::unordered_set<ReadId>& read_ids) {
    switch (site.type) {
        case VariantSiteType::kMismatch:
            if (site.boundary < std::numeric_limits<std::uint32_t>::max()) {
                coverage_index.AddReadsCovering(
                    site.boundary, site.boundary + 1, read_ids);
            }
            break;
        case VariantSiteType::kInsertion:
            coverage_index.AddInsertionReads(site.boundary, read_ids,
                site.variant_sequence.size());
            for (ReadId id : site.insertion_conflict_read_ids) read_ids.erase(id);
            break;
        case VariantSiteType::kDeletion:
            coverage_index.AddDeletionReads(site.start, site.end, read_ids);
            break;
        case VariantSiteType::kClip:
            if (site.boundary >= kClipBoundaryTolerance &&
                static_cast<std::uint64_t>(site.boundary) +
                        kClipBoundaryTolerance <=
                    std::numeric_limits<std::uint32_t>::max()) {
                coverage_index.AddReadsCovering(
                    site.boundary - kClipBoundaryTolerance,
                    site.boundary + kClipBoundaryTolerance,
                    read_ids);
            }
            break;
    }
}

void SetLocalCoverageThreshold(
    VariantSite& site,
    const LocalCoverageIndex& coverage_index,
    const std::unordered_set<ReadId>& conflicting_read_ids,
    int ploidy,
    double support_fraction,
    std::uint64_t global_min_support,
    std::uint64_t absolute_floor) {
    SignalScopedTimer timer(signal_timing.coverage);
    ++signal_timing.coverage_calls;
    std::unordered_set<ReadId> informative_read_ids;
    AddReferenceObservingReads(coverage_index, site, informative_read_ids);
    for (std::unordered_set<ReadId>::const_iterator it =
             conflicting_read_ids.begin();
         it != conflicting_read_ids.end();
         ++it) {
        informative_read_ids.erase(*it);
    }
    informative_read_ids.insert(
        site.variant_read_ids.begin(), site.variant_read_ids.end());

    site.local_coverage = informative_read_ids.size();
    site.local_expected_depth =
        static_cast<double>(site.local_coverage) /
        static_cast<double>(ploidy);
    site.local_min_support = static_cast<std::uint64_t>(
        std::ceil(site.local_expected_depth * support_fraction));
    site.effective_min_support = std::max(
        absolute_floor,
        std::min(global_min_support, site.local_min_support));
}

bool SitePassesSupportThreshold(const VariantSite& site) {
    return site.support >= site.effective_min_support;
}

void BuildMismatchSites(
    const ContigSupportTrack& track,
    const ContigInfo& contig,
    const LocalCoverageIndex& coverage_index,
    int ploidy,
    double support_fraction,
    std::uint64_t global_min_support,
    std::uint64_t absolute_floor,
    std::vector<VariantSite>& sites,
    std::uint64_t& multiallelic_site_count) {
    SignalScopedTimer timer(signal_timing.mismatch);
    const std::vector<MismatchObservation>& observations =
        track.mismatch_observations;
    std::size_t begin = 0;
    while (begin < observations.size()) {
        const std::uint32_t position = observations[begin].position;
        std::size_t end = begin + 1;
        while (end < observations.size() &&
               observations[end].position == position) {
            ++end;
        }

        if (position >= static_cast<std::uint64_t>(contig.length) ||
            PositionIsInNRegion(contig.n_regions, position)) {
            begin = end;
            continue;
        }
        const char reference_base = DecodeBaseFrom2Bit(
            contig.packed_sequence,
            position);

        std::map<char, std::vector<ReadId> > reads_by_allele;
        std::unordered_map<ReadId, char> first_allele_by_read;
        std::unordered_set<ReadId> ambiguous_reads;
        for (std::size_t i = begin; i < end; ++i) {
            const MismatchObservation& observation = observations[i];
            if (!IsCanonicalBase(observation.observed_base) ||
                observation.observed_base == reference_base) {
                continue;
            }
            std::unordered_map<ReadId, char>::const_iterator found =
                first_allele_by_read.find(observation.read_id);
            if (found == first_allele_by_read.end()) {
                first_allele_by_read[observation.read_id] =
                    observation.observed_base;
            } else if (found->second != observation.observed_base) {
                ambiguous_reads.insert(observation.read_id);
            }
            reads_by_allele[observation.observed_base].push_back(
                observation.read_id);
        }

        std::unordered_set<ReadId> conflicting_read_ids;
        for (std::unordered_map<ReadId, char>::const_iterator it =
                 first_allele_by_read.begin();
             it != first_allele_by_read.end();
             ++it) {
            conflicting_read_ids.insert(it->first);
        }
        std::vector<VariantSite> passing_sites;
        for (std::map<char, std::vector<ReadId> >::iterator it =
                 reads_by_allele.begin();
             it != reads_by_allele.end();
             ++it) {
            std::vector<ReadId>& read_ids = it->second;
            std::sort(read_ids.begin(), read_ids.end());
            read_ids.erase(
                std::unique(read_ids.begin(), read_ids.end()),
                read_ids.end());
            read_ids.erase(
                std::remove_if(
                    read_ids.begin(),
                    read_ids.end(),
                    [&ambiguous_reads](ReadId read_id) {
                        return ambiguous_reads.find(read_id) !=
                               ambiguous_reads.end();
                    }),
                read_ids.end());
            VariantSite site;
            site.type = VariantSiteType::kMismatch;
            site.start = position;
            site.end = position + 1;
            site.boundary = position;
            site.reference_base = reference_base;
            site.variant_base = it->first;
            site.support = read_ids.size();
            site.variant_read_ids = read_ids;
            if (SkipLowSupport(site)) continue;
            SetLocalCoverageThreshold(
                site,
                coverage_index,
                conflicting_read_ids,
                ploidy,
                support_fraction,
                global_min_support,
                absolute_floor);
            if (SitePassesSupportThreshold(site)) {
                passing_sites.push_back(std::move(site));
            }
        }
        if (passing_sites.size() > 1) {

            ++multiallelic_site_count;
            begin = end;
            continue;
        }
        if (passing_sites.size() == 1) {

            sites.push_back(std::move(passing_sites.front()));
        }
        begin = end;
    }
}

struct InsertionObservation {
    std::uint32_t boundary = 0;
    std::string sequence;
    ReadId read_id = 0;
};

struct InsertionBoundaryGroup {
    std::uint32_t boundary = 0;
    std::size_t observation_begin = 0;
    std::size_t observation_end = 0;
    bool assigned = false;
};

struct InsertionSiteCandidate {
    std::size_t group_index = 0;
    std::size_t window_begin = 0;
    std::size_t window_end = 0;
    std::uint64_t support_count = 0;
};

struct InsertionSequenceGroup {
    std::string sequence;
    std::uint32_t boundary = 0;
    std::vector<std::size_t> observation_indices;
    bool assigned = false;
};

struct InsertionAlleleCandidate {
    std::size_t group_index = 0;
    std::vector<std::size_t> compatible_group_indices;
    std::uint64_t support_count = 0;
};

struct InsertionAlleleCluster {
    std::uint32_t boundary = 0;
    std::string sequence;
    std::vector<ReadId> read_ids;
};

std::size_t BoundedEditDistance(
    const std::string& lhs,
    const std::string& rhs,
    std::size_t max_distance) {
    if (lhs == rhs) return 0;
    const std::size_t length_difference = lhs.size() >= rhs.size()
        ? lhs.size() - rhs.size()
        : rhs.size() - lhs.size();
    if (length_difference > max_distance) return max_distance + 1;

    const std::size_t infinity = max_distance + 1;
    std::vector<std::size_t> previous(rhs.size() + 1, infinity);
    std::vector<std::size_t> current(rhs.size() + 1, infinity);
    const std::size_t initial_end = std::min(rhs.size(), max_distance);
    for (std::size_t j = 0; j <= initial_end; ++j) previous[j] = j;

    std::size_t previous_end = initial_end;
    for (std::size_t i = 1; i <= lhs.size(); ++i) {
        const std::size_t begin = i > max_distance
            ? i - max_distance
            : 1;
        const std::size_t end = std::min(rhs.size(), i + max_distance);
        // Every cell in the active band is overwritten below. Only its left
        // predecessor and a newly exposed cell on the previous row need to
        // be marked unreachable; clearing the entire row is unnecessary.
        current[0] = i <= max_distance ? i : infinity;
        if (begin > 1) current[begin - 1] = infinity;
        if (end > previous_end) previous[end] = infinity;
        std::size_t row_minimum = current[0];
        for (std::size_t j = begin; j <= end; ++j) {
            const std::size_t substitution =
                previous[j - 1] + (lhs[i - 1] == rhs[j - 1] ? 0 : 1);
            const std::size_t deletion = previous[j] + 1;
            const std::size_t insertion = current[j - 1] + 1;
            current[j] = std::min(substitution, std::min(deletion, insertion));
            row_minimum = std::min(row_minimum, current[j]);
        }
        // Every path to a later row passes through this row. If no state in
        // the valid band can meet the threshold, later rows cannot recover.
        if (row_minimum > max_distance) return max_distance + 1;
        previous.swap(current);
        previous_end = end;
    }
    return previous[rhs.size()];
}

bool BoundedEditDistanceAtMost(
    const std::string& lhs,
    const std::string& rhs,
    std::size_t max_distance) {
    return BoundedEditDistance(lhs, rhs, max_distance) <= max_distance;
}

bool InsertionSequencesAreCompatible(
    const std::string& lhs,
    const std::string& rhs) {
    if (lhs == rhs) return true;
    const std::size_t max_length = std::max(lhs.size(), rhs.size());
    if (std::min(lhs.size(), rhs.size()) < 50) return false;
    const std::size_t max_distance = static_cast<std::size_t>(
        std::floor(static_cast<double>(max_length) * 0.20));
    if (max_distance == 0) return false;
    return BoundedEditDistanceAtMost(lhs, rhs, max_distance);
}

bool NormalizeInsertionObservation(
    const NormalizedInsertionEvent& event,
    const ContigSupportTrack& track,
    const ContigInfo& contig,
    InsertionObservation& observation) {
    if (event.sequence_length == 0 ||
        event.boundary > static_cast<std::uint64_t>(contig.length) ||
        static_cast<std::uint64_t>(event.sequence_offset) +
                event.sequence_length >
            track.insertion_sequence_pool.size()) {
        return false;
    }

    observation.boundary = event.boundary;
    observation.sequence.assign(
        track.insertion_sequence_pool.begin() + event.sequence_offset,
        track.insertion_sequence_pool.begin() + event.sequence_offset +
            event.sequence_length);
    observation.read_id = event.read_id;

    std::size_t left_shift = 0;
    while (observation.boundary > 0) {
        const std::uint32_t reference_position = observation.boundary - 1;
        if (PositionIsInNRegion(contig.n_regions, reference_position)) break;
        const std::size_t sequence_index =
            (observation.sequence.size() - 1 -
             (left_shift % observation.sequence.size()) +
             observation.sequence.size()) % observation.sequence.size();
        if (DecodeBaseFrom2Bit(
                contig.packed_sequence,
                reference_position) != observation.sequence[sequence_index]) {
            break;
        }
        --observation.boundary;
        ++left_shift;
    }

    const std::size_t rotation = left_shift % observation.sequence.size();
    if (rotation != 0) {
        std::rotate(
            observation.sequence.begin(),
            observation.sequence.end() - rotation,
            observation.sequence.end());
    }
    return true;
}

bool ShortInsertionsAreEquivalent(std::uint32_t a, const std::string& seq_a,
                                 std::uint32_t b, const std::string& seq_b,
                                 const ContigInfo& contig) {
    if (seq_a.empty() || seq_a.size() >= 50 || seq_a.size() != seq_b.size() ||
        !CoordinatesAreWithinTolerance(a, b, kInsertionSiteTolerance)) return false;
    if (a == b) return seq_a == seq_b;
    const auto left = std::min(a, b), right = std::max(a, b);
    if (right > contig.length || (std::uint64_t(right) + 3) / 4 > contig.packed_sequence.size() ||
        IntervalOverlapsNRegion(contig.n_regions, left, right)) return false;
    for (char c : seq_a) if (!IsCanonicalBase(c)) return false;
    for (char c : seq_b) if (!IsCanonicalBase(c)) return false;
    std::string ref;
    for (auto p = left; p < right; ++p) ref.push_back(DecodeBaseFrom2Bit(contig.packed_sequence, p));
    return a < b ? seq_a + ref == ref + seq_b : seq_b + ref == ref + seq_a;
}

std::vector<InsertionAlleleCluster> BuildInsertionAlleleClusters(
    const std::vector<InsertionObservation>& observations,
    const std::vector<std::size_t>& site_observation_indices,
    const ContigInfo& contig) {
    double phase_start = realtime();
    typedef std::pair<std::string, std::uint32_t> GroupKey;
    std::map<GroupKey, std::vector<std::size_t> > observations_by_sequence;
    for (std::size_t i = 0; i < site_observation_indices.size(); ++i) {
        const std::size_t observation_index = site_observation_indices[i];
        const auto& obs = observations[observation_index];
        observations_by_sequence[GroupKey(obs.sequence, obs.sequence.size() < 50 ? obs.boundary : 0)]
            .push_back(observation_index);
    }

    std::vector<InsertionSequenceGroup> groups;
    for (std::map<GroupKey, std::vector<std::size_t> >::const_iterator it =
             observations_by_sequence.begin();
         it != observations_by_sequence.end();
         ++it) {
        InsertionSequenceGroup group;
        group.sequence = it->first.first;
        group.boundary = it->first.second;
        group.observation_indices = it->second;
        groups.push_back(std::move(group));
    }
    signal_timing.cluster_grouping += realtime() - phase_start;
    signal_timing.cluster_groups += groups.size();
    signal_timing.max_cluster_groups = std::max(
        signal_timing.max_cluster_groups,
        static_cast<std::uint64_t>(groups.size()));
    if (groups.size() == 1) ++signal_timing.single_group_windows;
    for (std::size_t i = 0; i < groups.size(); ++i) {
        signal_timing.max_sequence_length = std::max(
            signal_timing.max_sequence_length,
            static_cast<std::uint64_t>(groups[i].sequence.size()));
    }
    // Cache only expensive comparisons, and only for this window. Fast
    // self/short/length checks do not allocate or probe the cache.
    std::unordered_map<std::pair<std::size_t, std::size_t>, bool,
                       InsertionGroupPairHash> edit_cache;
    auto compatible = [&groups, &edit_cache, &contig](std::size_t i, std::size_t j,
                                bool candidate_query) {
        ++signal_timing.compatibility_queries;
        if (candidate_query && i < j) ++signal_timing.distinct_pairs;
        if (i == j) {
            ++signal_timing.self_queries;
            return true;
        } else {
            const std::size_t max_length = std::max(
                groups[i].sequence.size(), groups[j].sequence.size());
            const std::size_t difference = max_length - std::min(
                groups[i].sequence.size(), groups[j].sequence.size());
            if (std::min(groups[i].sequence.size(), groups[j].sequence.size()) < 50) {
                const bool equivalent = ShortInsertionsAreEquivalent(groups[i].boundary, groups[i].sequence,
                    groups[j].boundary, groups[j].sequence, contig);
                if (!equivalent) ++signal_timing.short_rejects;
                return equivalent;
            } else if (difference > static_cast<std::size_t>(
                           std::floor(static_cast<double>(max_length) * 0.20))) {
                ++signal_timing.length_rejects;
                return false;
            } else {
                ++signal_timing.edit_pair_queries;
                if (candidate_query && i < j) ++signal_timing.distinct_edit_pairs;
                const std::pair<std::size_t, std::size_t> key(
                    std::min(i, j), std::max(i, j));
                const auto found = edit_cache.find(key);
                if (found != edit_cache.end()) {
                    ++signal_timing.edit_cache_hits;
                    return found->second;
                }
                ++signal_timing.edit_calls;
                bool result;
                {
                    SignalScopedTimer timer(signal_timing.edit_distance);
                    result = InsertionSequencesAreCompatible(
                        groups[i].sequence, groups[j].sequence);
                }
                edit_cache.emplace(key, result);
                signal_timing.max_cache_entries = std::max(
                    signal_timing.max_cache_entries,
                    static_cast<std::uint64_t>(edit_cache.size()));
                return result;
            }
        }
        return InsertionSequencesAreCompatible(
            groups[i].sequence, groups[j].sequence);
    };

    phase_start = realtime();
    std::unordered_map<ReadId, std::vector<std::size_t> >
        sequence_groups_by_read;
    for (std::size_t group_i = 0; group_i < groups.size(); ++group_i) {
        for (std::size_t observation_i = 0;
             observation_i < groups[group_i].observation_indices.size();
             ++observation_i) {
            const ReadId read_id = observations[
                groups[group_i].observation_indices[observation_i]].read_id;
            sequence_groups_by_read[read_id].push_back(group_i);
        }
    }
    signal_timing.cluster_read_index += realtime() - phase_start;
    phase_start = realtime();
    std::unordered_set<ReadId> ambiguous_reads;
    for (std::unordered_map<ReadId,
                            std::vector<std::size_t> >::const_iterator it =
             sequence_groups_by_read.begin();
         it != sequence_groups_by_read.end();
         ++it) {
        const std::vector<std::size_t>& read_groups = it->second;
        bool incompatible = false;
        for (std::size_t i = 0; i < read_groups.size() && !incompatible; ++i) {
            for (std::size_t j = i + 1; j < read_groups.size(); ++j) {
                const auto& a = groups[read_groups[i]];
                const auto& b = groups[read_groups[j]];
                if (a.sequence.size() < 50 && b.sequence.size() < 50 &&
                    a.boundary != b.boundary) continue;
                if (!compatible(read_groups[i], read_groups[j], false)) {
                    incompatible = true;
                    break;
                }
            }
        }
        if (incompatible) ambiguous_reads.insert(it->first);
    }
    signal_timing.cluster_ambiguity += realtime() - phase_start;

    phase_start = realtime();
    std::vector<InsertionAlleleCandidate> candidates;
    candidates.reserve(groups.size());
    for (std::size_t i = 0; i < groups.size(); ++i) {
        InsertionAlleleCandidate candidate;
        candidate.group_index = i;
        std::unordered_set<ReadId> supporting_reads;
        for (std::size_t j = 0; j < groups.size(); ++j) {
            if (!compatible(i, j, true)) {
                continue;
            }
            candidate.compatible_group_indices.push_back(j);
            for (std::size_t k = 0;
                 k < groups[j].observation_indices.size();
                 ++k) {
                const ReadId read_id =
                    observations[groups[j].observation_indices[k]].read_id;
                if (ambiguous_reads.find(read_id) == ambiguous_reads.end()) {
                    supporting_reads.insert(read_id);
                }
            }
        }
        candidate.support_count = supporting_reads.size();
        candidates.push_back(std::move(candidate));
    }
    signal_timing.cluster_support += realtime() - phase_start;

    phase_start = realtime();
    std::sort(
        candidates.begin(),
        candidates.end(),
        [&groups](const InsertionAlleleCandidate& lhs,
                  const InsertionAlleleCandidate& rhs) {
            if (lhs.support_count != rhs.support_count) {
                return lhs.support_count > rhs.support_count;
            }
            const std::string& lhs_sequence = groups[lhs.group_index].sequence;
            const std::string& rhs_sequence = groups[rhs.group_index].sequence;
            if (lhs_sequence.size() != rhs_sequence.size()) {
                return lhs_sequence.size() < rhs_sequence.size();
            }
            if (lhs_sequence != rhs_sequence) return lhs_sequence < rhs_sequence;
            return groups[lhs.group_index].boundary < groups[rhs.group_index].boundary;
        });
    signal_timing.cluster_sort += realtime() - phase_start;

    phase_start = realtime();
    std::unordered_set<ReadId> assigned_reads;
    std::vector<InsertionAlleleCluster> clusters;
    for (std::size_t candidate_i = 0;
         candidate_i < candidates.size();
         ++candidate_i) {
        const InsertionAlleleCandidate& candidate = candidates[candidate_i];
        if (groups[candidate.group_index].assigned) continue;

        std::vector<ReadId> supporting_reads;
        std::map<std::uint32_t, std::unordered_set<ReadId> > reads_by_boundary;
        for (std::size_t compatible_i = 0;
             compatible_i < candidate.compatible_group_indices.size();
             ++compatible_i) {
            InsertionSequenceGroup& group =
                groups[candidate.compatible_group_indices[compatible_i]];
            if (group.assigned) continue;
            group.assigned = true;
            for (std::size_t observation_i = 0;
                 observation_i < group.observation_indices.size();
                 ++observation_i) {
                const InsertionObservation& observation =
                    observations[group.observation_indices[observation_i]];
                if (ambiguous_reads.find(observation.read_id) !=
                        ambiguous_reads.end() ||
                    assigned_reads.find(observation.read_id) !=
                    assigned_reads.end()) {
                    continue;
                }
                supporting_reads.push_back(observation.read_id);
                reads_by_boundary[observation.boundary].insert(
                    observation.read_id);
            }
        }

        std::sort(supporting_reads.begin(), supporting_reads.end());
        supporting_reads.erase(
            std::unique(supporting_reads.begin(), supporting_reads.end()),
            supporting_reads.end());
        if (supporting_reads.empty()) continue;
        if (groups[candidate.group_index].sequence.size() >= 50)
            assigned_reads.insert(supporting_reads.begin(), supporting_reads.end());

        std::uint32_t representative_boundary = 0;
        std::size_t representative_boundary_support = 0;
        for (std::map<std::uint32_t,
                      std::unordered_set<ReadId> >::const_iterator it =
                 reads_by_boundary.begin();
             it != reads_by_boundary.end();
             ++it) {
            if (it->second.size() > representative_boundary_support) {
                representative_boundary = it->first;
                representative_boundary_support = it->second.size();
            }
        }

        InsertionAlleleCluster cluster;
        cluster.boundary = groups[candidate.group_index].sequence.size() < 50
            ? groups[candidate.group_index].boundary : representative_boundary;
        cluster.sequence = groups[candidate.group_index].sequence;
        cluster.read_ids.swap(supporting_reads);
        clusters.push_back(std::move(cluster));
    }
    signal_timing.cluster_assignment += realtime() - phase_start;
    return clusters;
}

void BuildInsertionSites(
    const ContigSupportTrack& track,
    const ContigInfo& contig,
    const LocalCoverageIndex& coverage_index,
    int ploidy,
    double support_fraction,
    std::uint64_t global_min_support,
    std::uint64_t absolute_floor,
    std::vector<VariantSite>& sites,
    std::uint64_t& multiallelic_site_count) {
    SignalScopedTimer timer(signal_timing.insertion);
    if (track.contig_length <= 0 || track.normalized_insertions.empty()) return;

    std::vector<InsertionObservation> observations;
    observations.reserve(track.normalized_insertions.size());
    const double normalize_start = realtime();
    for (std::size_t i = 0; i < track.normalized_insertions.size(); ++i) {
        InsertionObservation observation;
        if (!NormalizeInsertionObservation(
                track.normalized_insertions[i],
                track,
                contig,
                observation)) {
            continue;
        }
        const std::uint32_t anchor_position = observation.boundary == 0
            ? 0
            : observation.boundary - 1;
        if (anchor_position >= static_cast<std::uint64_t>(contig.length) ||
            PositionIsInNRegion(contig.n_regions, anchor_position)) {
            continue;
        }
        observations.push_back(std::move(observation));
    }

    signal_timing.insertion_normalize += realtime() - normalize_start;
    const double sort_start = realtime();

    std::sort(
        observations.begin(),
        observations.end(),
        [](const InsertionObservation& lhs,
           const InsertionObservation& rhs) {
            if (lhs.boundary != rhs.boundary) {
                return lhs.boundary < rhs.boundary;
            }
            if (lhs.sequence != rhs.sequence) {
                return lhs.sequence < rhs.sequence;
            }
            return lhs.read_id < rhs.read_id;
        });
    observations.erase(
        std::unique(
            observations.begin(),
            observations.end(),
            [](const InsertionObservation& lhs,
               const InsertionObservation& rhs) {
                return lhs.boundary == rhs.boundary &&
                       lhs.sequence == rhs.sequence &&
                       lhs.read_id == rhs.read_id;
            }),
        observations.end());
    if (observations.empty()) return;
    if (joint_context) {
        // Exact insertion anchors; never extend a window transitively.
        std::size_t lo=0, hi=0, clo=0, chi=0;
        std::unordered_map<ReadId,std::size_t> freq;
        const auto remove=[&](ReadId id) { auto it=freq.find(id); if (--it->second==0) freq.erase(it); };
        for (std::size_t anchor=0; anchor<observations.size();) {
            const auto boundary=observations[anchor].boundary;
            const std::uint64_t low=boundary>5 ? boundary-5 : 0, high=std::uint64_t(boundary)+5;
            while(hi<observations.size() && observations[hi].boundary<=high) ++freq[observations[hi++].read_id];
            while(lo<hi && observations[lo].boundary<low) remove(observations[lo++].read_id);
            while(chi<track.normalized_clips.size() && track.normalized_clips[chi].boundary<=high)
                ++freq[track.normalized_clips[chi++].read_id];
            while(clo<chi && track.normalized_clips[clo].boundary<low) remove(track.normalized_clips[clo++].read_id);
            if (clo<chi && freq.size()>=3) {
                const std::uint64_t coverage_end=std::min<std::uint64_t>(high+1, track.dense_per_base.size());
                std::uint64_t depth_sum=0;
                for(std::uint64_t pos=low;pos<coverage_end;++pos)
                    depth_sum+=track.dense_per_base[pos].span_cov;
                const std::uint64_t bases=coverage_end>low ? coverage_end-low : 0;
                const std::uint64_t maximum=2*std::uint64_t(freq.size());
                const bool pass=bases>0 && depth_sum<=maximum*bases;
                if(pass) {
                    ++joint_context->windows;
                    for(std::size_t j=lo;j<hi;++j) joint_context->insertion_boundaries.insert(observations[j].boundary);
                    for(std::size_t j=clo;j<chi;++j) joint_context->clip_boundaries.insert(track.normalized_clips[j].boundary);
                } else ++joint_context->coverage_rejected;
            }
            do {++anchor;} while(anchor<observations.size() && observations[anchor].boundary==boundary);
        }
    }

    std::vector<InsertionBoundaryGroup> groups;
    std::size_t observation_begin = 0;
    while (observation_begin < observations.size()) {
        const std::uint32_t boundary = observations[observation_begin].boundary;
        std::size_t observation_end = observation_begin + 1;
        while (observation_end < observations.size() &&
               observations[observation_end].boundary == boundary) {
            ++observation_end;
        }
        InsertionBoundaryGroup group;
        group.boundary = boundary;
        group.observation_begin = observation_begin;
        group.observation_end = observation_end;
        groups.push_back(group);
        observation_begin = observation_end;
    }

    std::vector<InsertionSiteCandidate> candidates;
    candidates.reserve(groups.size());
    std::size_t window_begin = 0;
    std::size_t window_end = 0;
    signal_timing.insertion_sort += realtime() - sort_start;
    std::unordered_map<ReadId, std::uint32_t> read_frequency;
    std::uint64_t unique_read_count = 0;
    for (std::size_t i = 0; i < groups.size(); ++i) {
        const std::uint32_t boundary = groups[i].boundary;
        while (window_end < groups.size() &&
               static_cast<std::uint64_t>(groups[window_end].boundary) <=
                   static_cast<std::uint64_t>(boundary) +
                       kInsertionSiteTolerance) {
            for (std::size_t observation_i =
                     groups[window_end].observation_begin;
                 observation_i < groups[window_end].observation_end;
                 ++observation_i) {
                std::uint32_t& frequency =
                    read_frequency[observations[observation_i].read_id];
                if (frequency == 0) ++unique_read_count;
                ++frequency;
            }
            ++window_end;
        }
        while (window_begin < window_end &&
               static_cast<std::uint64_t>(groups[window_begin].boundary) +
                       kInsertionSiteTolerance <
                   boundary) {
            for (std::size_t observation_i =
                     groups[window_begin].observation_begin;
                 observation_i < groups[window_begin].observation_end;
                 ++observation_i) {
                const ReadId read_id = observations[observation_i].read_id;
                std::unordered_map<ReadId, std::uint32_t>::iterator found =
                    read_frequency.find(read_id);
                if (found == read_frequency.end()) continue;
                if (--found->second == 0) {
                    read_frequency.erase(found);
                    --unique_read_count;
                }
            }
            ++window_begin;
        }
        InsertionSiteCandidate candidate;
        candidate.group_index = i;
        candidate.window_begin = window_begin;
        candidate.window_end = window_end;
        candidate.support_count = unique_read_count;
        candidates.push_back(candidate);
    }

    std::sort(
        candidates.begin(),
        candidates.end(),
        [&groups](const InsertionSiteCandidate& lhs,
                  const InsertionSiteCandidate& rhs) {
            if (lhs.support_count != rhs.support_count) {
                return lhs.support_count > rhs.support_count;
            }
            return groups[lhs.group_index].boundary <
                   groups[rhs.group_index].boundary;
        });

    for (std::size_t candidate_i = 0;
         candidate_i < candidates.size();
         ++candidate_i) {
        const InsertionSiteCandidate& candidate = candidates[candidate_i];
        if (groups[candidate.group_index].assigned) continue;

        std::vector<std::size_t> site_observation_indices;
        for (std::size_t group_i = candidate.window_begin;
             group_i < candidate.window_end;
             ++group_i) {
            if (groups[group_i].assigned) continue;
            groups[group_i].assigned = true;
            for (std::size_t observation_i = groups[group_i].observation_begin;
                 observation_i < groups[group_i].observation_end;
                 ++observation_i) {
                site_observation_indices.push_back(observation_i);
            }
        }

        // Groups have already been assigned above. Count at most four unique
        // reads: with <=3, no allele cluster can pass the support >3 gate.
        ReadId unique_reads[4];
        std::size_t unique_read_count_in_window = 0;
        for (std::size_t i = 0;
             i < site_observation_indices.size() &&
                 unique_read_count_in_window < 4;
             ++i) {
            const ReadId read_id =
                observations[site_observation_indices[i]].read_id;
            if (std::find(unique_reads,
                          unique_reads + unique_read_count_in_window,
                          read_id) == unique_reads + unique_read_count_in_window) {
                unique_reads[unique_read_count_in_window++] = read_id;
            }
        }
        bool joint_window=false;
        if (joint_context) for (auto index:site_observation_indices)
            joint_window = joint_window || joint_context->insertion_boundaries.count(observations[index].boundary);
        if (unique_read_count_in_window <= 3 && !joint_window) {

            ++signal_timing.insertion_windows_skipped;
            continue;
        }

        ++signal_timing.insertion_cluster_calls;
        const double cluster_start = realtime();
        const std::vector<InsertionAlleleCluster> allele_clusters =
            BuildInsertionAlleleClusters(
                observations,
                site_observation_indices, contig);
        signal_timing.insertion_cluster += realtime() - cluster_start;
        std::vector<VariantSite> passing_sites;
        for (std::size_t cluster_i = 0;
             cluster_i < allele_clusters.size();
             ++cluster_i) {
            const InsertionAlleleCluster& cluster =
                allele_clusters[cluster_i];
            const std::uint64_t region_start = cluster.boundary == 0
                ? 0
                : cluster.boundary - 1;
            VariantSite site;
            site.type = VariantSiteType::kInsertion;
            site.start = static_cast<std::uint32_t>(region_start);
            site.end = static_cast<std::uint32_t>(region_start + 1);
            site.boundary = cluster.boundary;
            site.variant_sequence = cluster.sequence;
            site.support = cluster.read_ids.size();
            site.variant_read_ids = cluster.read_ids;
            std::unordered_set<ReadId> short_conflicts;
            if (site.variant_sequence.size() < 50) {
                for (std::size_t i : site_observation_indices) {
                    if (observations[i].boundary == site.boundary)
                        short_conflicts.insert(observations[i].read_id);
                }
                site.insertion_conflict_read_ids.assign(short_conflicts.begin(), short_conflicts.end());
                std::sort(site.insertion_conflict_read_ids.begin(), site.insertion_conflict_read_ids.end());
            }
            std::unordered_set<ReadId> long_conflicts;
            if (site.variant_sequence.size() >= 50) {
                for (std::size_t i : site_observation_indices)
                    if (observations[i].sequence.size() > InsertionReferenceNoiseLimit(site.variant_sequence.size()))
                        long_conflicts.insert(observations[i].read_id);
            }
            if (!joint_window && SkipLowSupport(site)) continue;
            SetLocalCoverageThreshold(
                site,
                coverage_index,
                site.variant_sequence.size() < 50 ? short_conflicts : long_conflicts,
                ploidy,
                support_fraction,
                global_min_support,
                absolute_floor);
            if (joint_window && (site.support<=3 || site.support<site.effective_min_support)) {
                site.joint_deferred=true;

                joint_context->deferred->push_back(std::move(site));
            } else if (SitePassesSupportThreshold(site)) {
                passing_sites.push_back(std::move(site));
            }
        }
        std::map<std::uint64_t, std::vector<VariantSite> > passing_by_boundary;
        std::map<std::uint32_t, std::size_t> passing_counts;
        for (const auto& site : passing_sites) ++passing_counts[site.boundary];
        for (const auto& count : passing_counts)
            if (count.second > 1) ++multiallelic_site_count;
        for (auto& site : passing_sites) {
            if (passing_counts[site.boundary] > 1) {

                continue;
            }
            // Short events at distinct boundaries are not competing alleles.
            const std::uint64_t key = site.variant_sequence.size() < 50
                ? site.boundary : (std::uint64_t(1) << 32);
            passing_by_boundary[key].push_back(std::move(site));
        }
        for (auto& entry : passing_by_boundary) {
            auto& passing_sites = entry.second;
            if (passing_sites.size() > 1) {

                ++multiallelic_site_count;
                continue;
            }
            if (passing_sites.size() == 1) {

                sites.push_back(std::move(passing_sites.front()));
            }
        }
    }
}

struct DeletionEventGroup {
    std::uint32_t start = 0;
    std::uint32_t end = 0;
    std::size_t event_begin = 0;
    std::size_t event_end = 0;
    bool assigned = false;
};

struct DeletionClusterCandidate {
    std::size_t group_index = 0;
    std::size_t window_begin = 0;
    std::size_t window_end = 0;
    std::uint64_t support_count = 0;
};

bool DeletionGroupsAreCompatible(const DeletionEventGroup& a,
                                 const DeletionEventGroup& b,
                                 const ContigInfo& contig) {
    if (!CoordinatesAreWithinTolerance(a.start, b.start, kDeletionSiteTolerance) ||
        !CoordinatesAreWithinTolerance(a.end, b.end, kDeletionSiteTolerance)) return false;
    const auto len_a = a.end - a.start, len_b = b.end - b.start;
    if (len_a >= 50 && len_b >= 50) return true;
    if (len_a == 0 || len_a != len_b || len_a >= 50) return false;
    if (a.start == b.start) return true;
    const auto left_start = std::min(a.start, b.start);
    const auto right_start = std::max(a.start, b.start);
    const auto left_end = std::min(a.end, b.end);
    const auto right_end = std::max(a.end, b.end);
    if (right_end > contig.length || (right_end + std::uint64_t(3)) / 4 > contig.packed_sequence.size() ||
        IntervalOverlapsNRegion(contig.n_regions, left_start, right_start) ||
        IntervalOverlapsNRegion(contig.n_regions, left_end, right_end)) return false;
    for (std::uint32_t offset = 0; offset < right_start - left_start; ++offset) {
        if (DecodeBaseFrom2Bit(contig.packed_sequence, left_start + offset) !=
            DecodeBaseFrom2Bit(contig.packed_sequence, left_end + offset)) return false;
    }
    return true;
}

void BuildDeletionSites(
    const ContigSupportTrack& track,
    const ContigInfo& contig,
    const LocalCoverageIndex& coverage_index,
    int ploidy,
    double support_fraction,
    std::uint64_t global_min_support,
    std::uint64_t absolute_floor,
    std::vector<VariantSite>& sites) {
    SignalScopedTimer timer(signal_timing.deletion);
    if (track.normalized_deletions.empty()) return;

    std::vector<DeletionEventGroup> groups;
    std::size_t event_begin = 0;
    while (event_begin < track.normalized_deletions.size()) {
        const NormalizedDeletionEvent& first =
            track.normalized_deletions[event_begin];
        std::size_t event_end = event_begin + 1;
        while (event_end < track.normalized_deletions.size() &&
               track.normalized_deletions[event_end].start == first.start &&
               track.normalized_deletions[event_end].end == first.end) {
            ++event_end;
        }
        DeletionEventGroup group;
        group.start = first.start;
        group.end = first.end;
        group.event_begin = event_begin;
        group.event_end = event_end;
        groups.push_back(group);
        event_begin = event_end;
    }

    std::vector<DeletionClusterCandidate> candidates;
    candidates.reserve(groups.size());
    for (std::size_t i = 0; i < groups.size(); ++i) {
        std::size_t window_begin = i;
        while (window_begin > 0 &&
               CoordinatesAreWithinTolerance(
                   groups[window_begin - 1].start,
                   groups[i].start,
                   kDeletionSiteTolerance)) {
            --window_begin;
        }
        std::size_t window_end = i + 1;
        while (window_end < groups.size() &&
               CoordinatesAreWithinTolerance(
                   groups[window_end].start,
                   groups[i].start,
                   kDeletionSiteTolerance)) {
            ++window_end;
        }

        std::unordered_set<ReadId> supporting_reads;
        for (std::size_t group_i = window_begin;
             group_i < window_end;
             ++group_i) {
            if (!DeletionGroupsAreCompatible(groups[group_i], groups[i], contig)) {
                continue;
            }
            for (std::size_t event_i = groups[group_i].event_begin;
                 event_i < groups[group_i].event_end;
                 ++event_i) {
                supporting_reads.insert(
                    track.normalized_deletions[event_i].read_id);
            }
        }

        DeletionClusterCandidate candidate;
        candidate.group_index = i;
        candidate.window_begin = window_begin;
        candidate.window_end = window_end;
        candidate.support_count = supporting_reads.size();
        candidates.push_back(candidate);
    }

    std::sort(
        candidates.begin(),
        candidates.end(),
        [&groups](const DeletionClusterCandidate& lhs,
                  const DeletionClusterCandidate& rhs) {
            if (lhs.support_count != rhs.support_count) {
                return lhs.support_count > rhs.support_count;
            }
            const DeletionEventGroup& lhs_group = groups[lhs.group_index];
            const DeletionEventGroup& rhs_group = groups[rhs.group_index];
            if (lhs_group.start != rhs_group.start) {
                return lhs_group.start < rhs_group.start;
            }
            return lhs_group.end < rhs_group.end;
        });

    for (std::size_t candidate_i = 0;
         candidate_i < candidates.size();
         ++candidate_i) {
        const DeletionClusterCandidate& candidate = candidates[candidate_i];
        DeletionEventGroup& representative = groups[candidate.group_index];
        if (representative.assigned) continue;

        std::vector<ReadId> supporting_reads;
        for (std::size_t group_i = candidate.window_begin;
             group_i < candidate.window_end;
             ++group_i) {
            DeletionEventGroup& group = groups[group_i];
            if (group.assigned ||
                !DeletionGroupsAreCompatible(group, representative, contig)) {
                continue;
            }
            group.assigned = true;
            for (std::size_t event_i = group.event_begin;
                 event_i < group.event_end;
                 ++event_i) {
                supporting_reads.push_back(
                    track.normalized_deletions[event_i].read_id);
            }
        }

        std::sort(supporting_reads.begin(), supporting_reads.end());
        supporting_reads.erase(
            std::unique(supporting_reads.begin(), supporting_reads.end()),
            supporting_reads.end());
        if (IntervalOverlapsNRegion(
                track.n_regions,
                representative.start,
                representative.end)) {
            continue;
        }

        std::unordered_set<ReadId> conflicting_read_ids(
            supporting_reads.begin(), supporting_reads.end());
        VariantSite site;
        site.type = VariantSiteType::kDeletion;
        site.start = representative.start;
        site.end = representative.end;
        site.boundary = representative.start;
        site.support = supporting_reads.size();
        site.variant_read_ids.swap(supporting_reads);
        if (SkipLowSupport(site)) continue;
        SetLocalCoverageThreshold(
            site,
            coverage_index,
            conflicting_read_ids,
            ploidy,
            support_fraction,
            global_min_support,
            absolute_floor);
        if (SitePassesSupportThreshold(site)) {

            sites.push_back(std::move(site));
        }
    }
}

struct ClipBoundaryGroup {
    std::uint32_t boundary = 0;
    std::size_t unique_read_count = 0;
    std::size_t event_begin = 0;
    std::size_t event_end = 0;
    bool assigned = false;
};

struct ClipClusterCandidate {
    std::size_t group_index = 0;
    std::size_t window_begin = 0;
    std::size_t window_end = 0; // exclusive
    std::uint64_t support_count = 0;
};

void BuildClipSites(
    const ContigSupportTrack& track,
    const LocalCoverageIndex& coverage_index,
    int ploidy,
    double support_fraction,
    std::uint64_t global_min_support,
    std::uint64_t absolute_floor,
    std::vector<VariantSite>& sites,
    bool haplotype_resolved = false) {
    SignalScopedTimer timer(signal_timing.clip);
    if (track.contig_length <= 0 || track.normalized_clips.empty()) return;

    std::vector<ClipBoundaryGroup> groups;
    std::size_t event_begin = 0;
    while (event_begin < track.normalized_clips.size()) {
        const std::uint32_t boundary =
            track.normalized_clips[event_begin].boundary;
        std::size_t event_end = event_begin + 1;
        while (event_end < track.normalized_clips.size() &&
               track.normalized_clips[event_end].boundary == boundary) {
            ++event_end;
        }
        ClipBoundaryGroup group;
        group.boundary = boundary;
        std::unordered_set<ReadId> boundary_reads;
        for (std::size_t i = event_begin; i < event_end; ++i)
            boundary_reads.insert(track.normalized_clips[i].read_id);
        group.unique_read_count = boundary_reads.size();
        group.event_begin = event_begin;
        group.event_end = event_end;
        groups.push_back(group);
        event_begin = event_end;
    }

    std::vector<ClipClusterCandidate> candidates;
    candidates.reserve(groups.size());
    std::size_t window_begin = 0;
    std::size_t window_end = 0;
    std::unordered_map<ReadId, std::uint32_t> read_frequency;
    std::uint64_t unique_read_count = 0;
    for (std::size_t i = 0; i < groups.size(); ++i) {
        const std::uint32_t boundary = groups[i].boundary;
        while (window_end < groups.size() &&
               static_cast<std::uint64_t>(groups[window_end].boundary) <=
                   static_cast<std::uint64_t>(boundary) +
                       kClipBoundaryTolerance) {
            for (std::size_t event_i = groups[window_end].event_begin;
                 event_i < groups[window_end].event_end;
                 ++event_i) {
                const ReadId read_id =
                    track.normalized_clips[event_i].read_id;
                std::uint32_t& frequency = read_frequency[read_id];
                if (frequency == 0) ++unique_read_count;
                ++frequency;
            }
            ++window_end;
        }
        while (window_begin < window_end &&
               static_cast<std::uint64_t>(groups[window_begin].boundary) +
                       kClipBoundaryTolerance <
                   boundary) {
            for (std::size_t event_i = groups[window_begin].event_begin;
                 event_i < groups[window_begin].event_end;
                 ++event_i) {
                const ReadId read_id =
                    track.normalized_clips[event_i].read_id;
                std::unordered_map<ReadId, std::uint32_t>::iterator found =
                    read_frequency.find(read_id);
                if (found == read_frequency.end()) continue;
                if (--found->second == 0) {
                    read_frequency.erase(found);
                    --unique_read_count;
                }
            }
            ++window_begin;
        }
        ClipClusterCandidate candidate;
        candidate.group_index = i;
        candidate.window_begin = window_begin;
        candidate.window_end = window_end;
        candidate.support_count = unique_read_count;
        candidates.push_back(candidate);
    }
    std::sort(
        candidates.begin(),
        candidates.end(),
        [&groups](const ClipClusterCandidate& lhs,
                  const ClipClusterCandidate& rhs) {
            if (lhs.support_count != rhs.support_count) {
                return lhs.support_count > rhs.support_count;
            }
            const auto lhs_center = groups[lhs.group_index].unique_read_count;
            const auto rhs_center = groups[rhs.group_index].unique_read_count;
            if (lhs_center != rhs_center) return lhs_center > rhs_center;
            return groups[lhs.group_index].boundary <
                   groups[rhs.group_index].boundary;
        });

    for (std::size_t candidate_i = 0;
         candidate_i < candidates.size();
         ++candidate_i) {
        const ClipClusterCandidate& candidate = candidates[candidate_i];
        if (groups[candidate.group_index].assigned) continue;

        VariantSite site;
        site.type = VariantSiteType::kClip;
        const std::uint32_t boundary =
            groups[candidate.group_index].boundary;
        site.boundary = boundary;
        site.start = boundary >=
                static_cast<std::uint64_t>(track.contig_length)
            ? static_cast<std::uint32_t>(track.contig_length - 1)
            : boundary;
        site.end = site.start + 1;

        for (std::size_t group_i = candidate.window_begin;
             group_i < candidate.window_end;
             ++group_i) {
            if (groups[group_i].assigned) continue;
            groups[group_i].assigned = true;
            for (std::size_t event_i = groups[group_i].event_begin;
                 event_i < groups[group_i].event_end;
                 ++event_i) {
                const NormalizedClipEvent& event =
                    track.normalized_clips[event_i];
                if (track.collect_clip_sequences) site.clip_event_indices.push_back(event_i);
                site.variant_read_ids.push_back(event.read_id);
                if (event.side == ClipSide::kAlignmentStart) {
                    site.clip_start_read_ids.push_back(event.read_id);
                } else {
                    site.clip_end_read_ids.push_back(event.read_id);
                }
                if (event.soft_length > 0) {
                    ++site.softclip_count;
                    site.softclip_bases += event.soft_length;
                }
                if (event.hard_length > 0) {
                    ++site.hardclip_count;
                    site.hardclip_bases += event.hard_length;
                }
            }
        }

        std::sort(
            site.variant_read_ids.begin(),
            site.variant_read_ids.end());
        site.variant_read_ids.erase(
            std::unique(
                site.variant_read_ids.begin(),
                site.variant_read_ids.end()),
            site.variant_read_ids.end());
        std::sort(site.clip_start_read_ids.begin(), site.clip_start_read_ids.end());
        site.clip_start_read_ids.erase(
            std::unique(site.clip_start_read_ids.begin(),
                        site.clip_start_read_ids.end()),
            site.clip_start_read_ids.end());
        std::sort(site.clip_end_read_ids.begin(), site.clip_end_read_ids.end());
        site.clip_end_read_ids.erase(
            std::unique(site.clip_end_read_ids.begin(),
                        site.clip_end_read_ids.end()),
            site.clip_end_read_ids.end());
        site.support = site.variant_read_ids.size();
        const bool low_support_bidirectional = haplotype_resolved &&
            site.support >= 2 && site.support <= 3 &&
            !site.clip_start_read_ids.empty() && !site.clip_end_read_ids.empty();
        bool joint_clip=false;
        if (joint_context) {
            auto it=joint_context->clip_boundaries.lower_bound(site.boundary>5 ? site.boundary-5 : 0);
            joint_clip=it!=joint_context->clip_boundaries.end() && std::uint64_t(*it)<=std::uint64_t(site.boundary)+5;
        }
        if (!low_support_bidirectional && !joint_clip && SkipLowSupport(site)) {
            continue;
        }
        if (!PositionIsInNRegion(track.n_regions, site.start)) {
            const std::unordered_set<ReadId> conflicting_read_ids(
                site.variant_read_ids.begin(),
                site.variant_read_ids.end());
            SetLocalCoverageThreshold(
                site,
                coverage_index,
                conflicting_read_ids,
                ploidy,
                support_fraction,
                global_min_support,
                absolute_floor);
        }
        if (joint_clip && !low_support_bidirectional &&
            !PositionIsInNRegion(track.n_regions, site.start) &&
            (site.support<=3 || site.support<site.effective_min_support)) {
            site.joint_deferred=true;
            for(auto index:site.clip_event_indices) site.joint_clip_observations.push_back(track.normalized_clips[index]);
            site.clip_event_indices.clear();
            for(std::size_t k=0;k<site.joint_clip_observations.size();++k) site.clip_event_indices.push_back(k);

            joint_context->deferred->push_back(std::move(site));
            continue;
        }
        if (!PositionIsInNRegion(track.n_regions, site.start) &&
            (low_support_bidirectional || SitePassesSupportThreshold(site))) {

            sites.push_back(std::move(site));
        }
    }
}

std::string ReferenceInterval(
    const ContigInfo& contig, std::uint32_t start, std::uint32_t end) {
    std::string sequence;
    sequence.reserve(end - start);
    for (std::uint32_t pos = start; pos < end; ++pos) {
        sequence.push_back(DecodeBaseFrom2Bit(contig.packed_sequence, pos));
    }
    for (const NRegion& region : contig.n_regions) {
        if (region.end <= start) continue;
        if (region.start >= end) break;
        const std::uint32_t n_start = std::max<std::int64_t>(start, region.start);
        const std::uint32_t n_end = std::min<std::int64_t>(end, region.end);
        sequence.replace(n_start - start, n_end - n_start, n_end - n_start, 'N');
    }
    return sequence;
}

}  // namespace

std::size_t AuditBoundedEditDistance(const std::string& a, const std::string& b,
    std::size_t limit) {
    return BoundedEditDistance(a, b, limit);
}

bool NormalizeStaggeredDeletions(
    const FastaSummary& fasta_summary,
    PerBaseSupportTable& support_table,
    StaggeredDeletionSummary& summary,
    std::string& error_message) {
    summary = StaggeredDeletionSummary{};
    if (fasta_summary.contigs.size() != support_table.tracks.size()) {
        error_message = "FASTA contigs and support tracks differ in count";
        return false;
    }

    struct NormalizationUpdate {
        std::size_t track_index;
        std::size_t event_index;
        std::uint32_t start;
        std::uint32_t end;
    };
    std::vector<NormalizationUpdate> updates;

    struct Candidate {
        std::vector<const NormalizedDeletionEvent*> events;
        std::uint32_t start = 0;
        std::uint32_t stop = 0;
        std::uint32_t min_length = 0;
        std::uint32_t max_length = 0;
    };
    for (std::size_t track_i = 0; track_i < support_table.tracks.size();
         ++track_i) {
        const ContigSupportTrack& track = support_table.tracks[track_i];
        const ContigInfo& contig = fasta_summary.contigs[track_i];
        if (contig.name != track.contig_name ||
            contig.length != track.contig_length) {
            error_message = "FASTA contig and support track differ on " +
                            track.contig_name;
            return false;
        }
        std::vector<const NormalizedDeletionEvent*> events;
        for (std::size_t i = 0; i < track.normalized_deletions.size(); ++i) {
            const NormalizedDeletionEvent& event = track.normalized_deletions[i];
            if (event.start >= event.end) {
                error_message = "invalid raw deletion interval on " +
                                track.contig_name;
                return false;
            }
            if (event.end - event.start >= 48) events.push_back(&event);
        }
        std::sort(events.begin(), events.end(),
            [](const NormalizedDeletionEvent* lhs,
               const NormalizedDeletionEvent* rhs) {
                if (lhs->start != rhs->start) return lhs->start < rhs->start;
                if (lhs->end != rhs->end) return lhs->end < rhs->end;
                return lhs->read_id < rhs->read_id;
            });

        std::vector<Candidate> candidates;
        std::vector<Candidate> active;
        for (const NormalizedDeletionEvent* event : events) {
            for (std::size_t i = 0; i < active.size();) {
                if (active[i].stop <= event->start) {
                    if (active[i].events.size() >= 10) {
                        candidates.push_back(std::move(active[i]));
                    }
                    active.erase(active.begin() + i);
                } else {
                    ++i;
                }
            }
            const std::uint32_t length = event->end - event->start;
            std::size_t best = active.size();
            std::uint32_t best_spread = 3;
            for (std::size_t i = 0; i < active.size(); ++i) {
                const std::uint32_t min_length =
                    std::min(active[i].min_length, length);
                const std::uint32_t max_length =
                    std::max(active[i].max_length, length);
                const std::uint32_t spread = max_length - min_length;
                if (spread <= 2 && spread < best_spread) {
                    best = i;
                    best_spread = spread;
                }
            }
            if (best == active.size()) {
                Candidate candidate;
                candidate.events.push_back(event);
                candidate.start = event->start;
                candidate.stop = event->end;
                candidate.min_length = length;
                candidate.max_length = length;
                active.push_back(std::move(candidate));
            } else {
                Candidate& candidate = active[best];
                candidate.events.push_back(event);
                candidate.stop = std::max(candidate.stop, event->end);
                candidate.min_length = std::min(candidate.min_length, length);
                candidate.max_length = std::max(candidate.max_length, length);
            }
        }
        for (Candidate& candidate : active) {
            if (candidate.events.size() >= 10) {
                candidates.push_back(std::move(candidate));
            }
        }
        std::sort(candidates.begin(), candidates.end(),
            [](const Candidate& lhs, const Candidate& rhs) {
                if (lhs.start != rhs.start) return lhs.start < rhs.start;
                if (lhs.stop != rhs.stop) return lhs.stop < rhs.stop;
                return lhs.min_length < rhs.min_length;
            });
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            const Candidate& candidate = candidates[i];
            std::map<std::pair<std::uint32_t, std::uint32_t>, std::size_t>
                coordinate_counts;
            std::uint32_t start_min = std::numeric_limits<std::uint32_t>::max();
            std::uint32_t start_max = 0;
            std::uint32_t end_min = std::numeric_limits<std::uint32_t>::max();
            std::uint32_t end_max = 0;
            for (const NormalizedDeletionEvent* event : candidate.events) {
                if (event->read_id >= support_table.read_names_by_id.size()) {
                    error_message = "raw deletion has an invalid read ID on " +
                                    track.contig_name;
                    return false;
                }
                ++coordinate_counts[std::make_pair(event->start, event->end)];
                start_min = std::min(start_min, event->start);
                start_max = std::max(start_max, event->start);
                end_min = std::min(end_min, event->end);
                end_max = std::max(end_max, event->end);
            }
            if (coordinate_counts.size() < 2) continue;
            const std::uint32_t start_spread = start_max - start_min;
            const std::uint32_t end_spread = end_max - end_min;
            if (start_spread <= kDeletionBoundaryTolerance &&
                end_spread <= kDeletionBoundaryTolerance) continue;
            ++summary.groups;
            auto anchor = coordinate_counts.begin();
            for (auto mode = coordinate_counts.begin();
                 mode != coordinate_counts.end(); ++mode) {
                if (mode->second > anchor->second) anchor = mode;
            }
            summary.events += candidate.events.size();
            struct Comparison {
                std::string side = "UNCOMPARABLE";
                std::uint32_t first_start = 0, first_end = 0;
                std::uint32_t second_start = 0, second_end = 0;
                std::size_t max_distance = 0;
                std::string status = "UNCOMPARABLE";
            };
            std::map<std::pair<std::uint32_t, std::uint32_t>, Comparison> comparisons;
            for (const auto& mode : coordinate_counts) {
                if (mode.first == anchor->first) continue;
                Comparison comparison;
                const std::uint32_t a_start = anchor->first.first;
                const std::uint32_t a_end = anchor->first.second;
                const std::uint32_t b_start = mode.first.first;
                const std::uint32_t b_end = mode.first.second;
                if (b_start < a_start && b_end < a_end) {
                    comparison.side = "LEFT";
                    comparison.first_start = b_end;
                    comparison.first_end = a_end;
                    comparison.second_start = b_start;
                    comparison.second_end = a_start;
                } else if (b_start > a_start && b_end > a_end) {
                    comparison.side = "RIGHT";
                    comparison.first_start = a_start;
                    comparison.first_end = b_start;
                    comparison.second_start = a_end;
                    comparison.second_end = b_end;
                }
                if (comparison.side != "UNCOMPARABLE") {
                    if (comparison.first_end > contig.length ||
                        comparison.second_end > contig.length) {
                        comparison.status = "OUT_OF_BOUNDS";
                    } else {
                        const std::string first = ReferenceInterval(
                            contig, comparison.first_start, comparison.first_end);
                        const std::string second = ReferenceInterval(
                            contig, comparison.second_start, comparison.second_end);
                        if (first.find('N') != std::string::npos ||
                            second.find('N') != std::string::npos) {
                            comparison.status = "AMBIGUOUS_N";
                        } else {
                            comparison.max_distance = 5;
                            const std::size_t distance = BoundedEditDistance(
                                first, second, comparison.max_distance);
                            comparison.status = distance <= comparison.max_distance
                                ? "OK" : "OVER_LIMIT";
                        }
                    }
                }
                comparisons.emplace(mode.first, std::move(comparison));
            }
            for (const NormalizedDeletionEvent* event : candidate.events) {
                const auto mode = std::make_pair(event->start, event->end);
                if (mode == anchor->first) continue;
                const Comparison& comparison = comparisons.at(mode);
                const bool normalize = comparison.status == "OK";
                if (normalize) {
                    updates.push_back(NormalizationUpdate{
                        track_i,
                        static_cast<std::size_t>(event - track.normalized_deletions.data()),
                        anchor->first.first,
                        anchor->first.second});
                }
            }
        }
    }
    std::vector<bool> changed_tracks(support_table.tracks.size(), false);
    for (const NormalizationUpdate& update : updates) {
        NormalizedDeletionEvent& event =
            support_table.tracks[update.track_index]
                .normalized_deletions[update.event_index];
        event.start = update.start;
        event.end = update.end;
        changed_tracks[update.track_index] = true;
    }
    summary.normalized_events = updates.size();
    for (std::size_t track_i = 0; track_i < support_table.tracks.size();
         ++track_i) {
        if (!changed_tracks[track_i]) continue;
        ContigSupportTrack& track = support_table.tracks[track_i];
        std::sort(track.normalized_deletions.begin(),
                  track.normalized_deletions.end(),
                  [](const NormalizedDeletionEvent& lhs,
                     const NormalizedDeletionEvent& rhs) {
                      if (lhs.start != rhs.start) return lhs.start < rhs.start;
                      if (lhs.end != rhs.end) return lhs.end < rhs.end;
                      return lhs.read_id < rhs.read_id;
                  });
        const std::size_t before = track.normalized_deletions.size();
        track.normalized_deletions.erase(
            std::unique(track.normalized_deletions.begin(),
                        track.normalized_deletions.end(),
                        [](const NormalizedDeletionEvent& lhs,
                           const NormalizedDeletionEvent& rhs) {
                            return lhs.start == rhs.start &&
                                   lhs.end == rhs.end &&
                                   lhs.read_id == rhs.read_id;
                        }),
            track.normalized_deletions.end());
        summary.deduplicated_events +=
            before - track.normalized_deletions.size();
        BuildDeletionOverlapIndex(track);
    }
    error_message.clear();
    return true;
}

bool DetectSignificantSignals(
    const FastaSummary& fasta_summary,
    const PerBaseSupportTable& support_table,
    double global_depth,
    const SignalDetectionConfig& config,
    VariantSiteTable& site_table,
    SignalDetectionSummary& summary,
    std::string& error_message) {
    site_table = VariantSiteTable{};
    summary = SignalDetectionSummary{};
    signal_timing = SignalTiming{};
    if (config.ploidy < 1) {
        error_message = "signal detection ploidy must be >= 1";
        return false;
    }
    if (!std::isfinite(config.min_support_fraction) ||
        config.min_support_fraction <= 0.0) {
        error_message = "signal detection support fraction must be > 0";
        return false;
    }
    if (!std::isfinite(config.global_min_support_fraction) ||
        config.global_min_support_fraction <= 0.0) {
        error_message = "global signal support fraction must be > 0";
        return false;
    }
    if (!std::isfinite(config.absolute_floor_fraction) ||
        config.absolute_floor_fraction < 0.0) {
        error_message =
            "signal detection absolute floor fraction must be >= 0";
        return false;
    }
    if (config.absolute_min_support < 1) {
        error_message =
            "signal detection absolute minimum support must be >= 1";
        return false;
    }
    if (!std::isfinite(global_depth) || global_depth <= 0.0) {
        error_message =
            "trimmed global depth must be > 0 for signal detection";
        return false;
    }
    if (fasta_summary.contigs.size() != support_table.tracks.size()) {
        error_message =
            "FASTA contigs and support tracks differ in count";
        return false;
    }
    for (std::size_t i = 0; i < support_table.tracks.size(); ++i) {
        if (fasta_summary.contigs[i].name !=
                support_table.tracks[i].contig_name ||
            fasta_summary.contigs[i].length !=
                support_table.tracks[i].contig_length) {
            error_message =
                "FASTA contigs and support tracks differ in order or length";
            return false;
        }
    }
    if (support_table.tracks.size() >
        static_cast<std::size_t>(
            std::numeric_limits<std::uint32_t>::max())) {
        error_message = "too many contigs for 32-bit contig IDs";
        return false;
    }

    summary.global_depth = global_depth;
    summary.expected_copy_depth =
        global_depth / static_cast<double>(config.ploidy);
    summary.min_support_fraction = config.min_support_fraction;
    summary.global_min_support_fraction = config.global_min_support_fraction;
    summary.global_min_support = static_cast<std::uint64_t>(
        std::floor(summary.expected_copy_depth * config.global_min_support_fraction));
    summary.global_min_support =
        std::max<std::uint64_t>(1, summary.global_min_support);
    summary.absolute_floor = std::max(
        config.absolute_min_support,
        static_cast<std::uint64_t>(
            std::ceil(
                summary.expected_copy_depth *
                config.absolute_floor_fraction)));

    site_table.contigs.resize(support_table.tracks.size());
    struct ContigSignalResult {
        SignalTiming timing;
        std::uint64_t joint_windows=0, joint_coverage_rejected=0;
        std::uint64_t multiallelic_mismatch_sites = 0;
        std::uint64_t multiallelic_insertion_sites = 0;
    };
    std::vector<ContigSignalResult> contig_results(support_table.tracks.size());
    struct SignalWork {
        const FastaSummary* fasta_summary;
        const PerBaseSupportTable* support_table;
        const SignalDetectionConfig* config;
        VariantSiteTable* site_table;
        std::vector<ContigSignalResult>* results;
        std::uint64_t global_min_support;
        std::uint64_t absolute_floor;
    };
    SignalWork work = {&fasta_summary, &support_table, &config, &site_table,
                       &contig_results, summary.global_min_support,
                       summary.absolute_floor};
    const auto build_contig = [](void* data, long index, int) {
        SignalWork& work = *static_cast<SignalWork*>(data);
        const std::size_t track_index = static_cast<std::size_t>(index);
        const ContigSupportTrack& track = work.support_table->tracks[track_index];
        const ContigInfo& contig = work.fasta_summary->contigs[track_index];
        ContigVariantSites& contig_sites = work.site_table->contigs[track_index];
        ContigSignalResult& result = (*work.results)[track_index];
        JointCandidateContext joint;
        joint_context=nullptr;
        if (work.config->haplotype_resolved) {
            joint.deferred=&contig_sites.deferred_ins_clip;
            joint_context=&joint;
        }
        signal_timing = SignalTiming{};
        contig_sites.contig_name = track.contig_name;
        const double index_start = realtime();
        const LocalCoverageIndex coverage_index(track);
        signal_timing.coverage_index += realtime() - index_start;

        BuildMismatchSites(
            track, contig, coverage_index, work.config->ploidy,
            work.config->min_support_fraction, work.global_min_support,
            work.absolute_floor, contig_sites.sites,
            result.multiallelic_mismatch_sites);
        BuildInsertionSites(
            track, contig, coverage_index, work.config->ploidy,
            work.config->min_support_fraction, work.global_min_support,
            work.absolute_floor, contig_sites.sites,
            result.multiallelic_insertion_sites);
        BuildDeletionSites(
            track, contig, coverage_index, work.config->ploidy,
            work.config->min_support_fraction, work.global_min_support,
            work.absolute_floor, contig_sites.sites);
        BuildClipSites(
            track, coverage_index, work.config->ploidy,
            work.config->min_support_fraction, work.global_min_support,
            work.absolute_floor, contig_sites.sites, work.config->haplotype_resolved);

        std::sort(
            contig_sites.sites.begin(), contig_sites.sites.end(),
            [](const VariantSite& lhs, const VariantSite& rhs) {
                if (lhs.boundary != rhs.boundary) return lhs.boundary < rhs.boundary;
                if (lhs.start != rhs.start) return lhs.start < rhs.start;
                if (lhs.end != rhs.end) return lhs.end < rhs.end;
                return static_cast<int>(lhs.type) < static_cast<int>(rhs.type);
            });
        result.joint_windows=joint.windows;
        result.joint_coverage_rejected=joint.coverage_rejected;
        joint_context=nullptr;
        result.timing = signal_timing;
    };
    const int signal_threads = std::max(1, std::min(config.threads, 16));
    kt_for(signal_threads, build_contig, &work, static_cast<long>(support_table.tracks.size()));

    signal_timing = SignalTiming{};
    for (std::size_t track_index = 0;
         track_index < support_table.tracks.size(); ++track_index) {
        ContigVariantSites& contig_sites = site_table.contigs[track_index];
        const ContigSignalResult& result = contig_results[track_index];
        signal_timing.Merge(result.timing);
        summary.multiallelic_mismatch_sites += result.multiallelic_mismatch_sites;
        summary.multiallelic_insertion_sites += result.multiallelic_insertion_sites;
        const double aggregation_start = realtime();
        for (std::size_t i = 0; i < contig_sites.sites.size(); ++i) {
            VariantSite& site = contig_sites.sites[i];
            site.site_id = site_table.total_sites++;
            site.contig_id = static_cast<std::uint32_t>(track_index);
            switch (site.type) {
                case VariantSiteType::kMismatch:
                    ++summary.mismatch_sites;
                    break;
                case VariantSiteType::kInsertion:
                    ++summary.insertion_sites;
                    break;
                case VariantSiteType::kDeletion:
                    ++summary.deletion_sites;
                    break;
                case VariantSiteType::kClip:
                    ++summary.clip_sites;
                    break;
            }

        }
        signal_timing.aggregation += realtime() - aggregation_start;
    }

    for (std::size_t ci = 0; ci < site_table.contigs.size(); ++ci)
        for (auto& site : site_table.contigs[ci].deferred_ins_clip) {
            site.site_id = site_table.total_sites++;
            site.contig_id = ci;
        }
    error_message.clear();
    return true;
}
