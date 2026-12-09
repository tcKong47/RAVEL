#ifndef RAVEL_ALIGNMENT_REFERENCE_H
#define RAVEL_ALIGNMENT_REFERENCE_H

#include "process_contigs.h"
#include <algorithm>
#include <limits>
#include <unordered_set>

constexpr std::uint32_t kInsertionReferenceSearchDistance = 50;

// Instantiate once per alignment; flush at every op other than M/=/X/I/D.
class AlignmentReferencePathBuilder {
public:
    AlignmentReferencePathBuilder(ContigSupportTrack& track, ReadId read)
        : track_(track), read_(read) {}
    void AddMatch(std::int64_t start, std::int64_t end) {
        if (start < 0 || start >= end || end > track_.contig_length ||
            end > std::numeric_limits<std::uint32_t>::max()) { Flush(); return; }
        if (!blocks_.empty() && blocks_.back().end == start)
            blocks_.back().end = static_cast<std::uint32_t>(end);
        else {
            ReferenceMatchBlock block;
            block.start = static_cast<std::uint32_t>(start);
            block.end = static_cast<std::uint32_t>(end);
            blocks_.push_back(block);
        }
    }
    void Flush() {
        if (!blocks_.empty()) {
            AlignmentReferencePath path;
            path.start = blocks_.front().start;
            path.end = blocks_.back().end;
            path.read_id = read_;
            path.block_offset = track_.alignment_reference_blocks.size();
            path.block_count = blocks_.size();
            track_.alignment_reference_blocks.insert(
                track_.alignment_reference_blocks.end(), blocks_.begin(), blocks_.end());
            track_.alignment_reference_paths.push_back(path);
        }
        blocks_.clear();
    }
private:
    ContigSupportTrack& track_;
    ReadId read_;
    std::vector<ReferenceMatchBlock> blocks_;
};

class AlignmentReferenceIndex {
public:
    explicit AlignmentReferenceIndex(const ContigSupportTrack& track) : track_(track) {
        for (const auto& path : track.alignment_reference_paths) paths_.push_back(&path);
        std::sort(paths_.begin(), paths_.end(), [](const AlignmentReferencePath* a,
                                                const AlignmentReferencePath* b) {
            return a->start < b->start;
        });
        std::uint32_t maximum = 0;
        for (const auto* path : paths_) {
            maximum = std::max(maximum, path->end);
            prefix_max_end_.push_back(maximum);
        }
    }
    bool Observes(const AlignmentReferencePath& path, std::uint32_t boundary,
                  std::uint32_t max_deletion = 0) const {
        if (boundary < path.start || boundary > path.end) return false;
        const std::uint32_t low = boundary > kInsertionReferenceSearchDistance
            ? boundary - kInsertionReferenceSearchDistance : 0;
        const std::uint64_t high = static_cast<std::uint64_t>(boundary) +
            kInsertionReferenceSearchDistance;
        std::uint64_t left = 0, right = 0;
        for (std::size_t i = 0; i < path.block_count; ++i) {
            const auto& b = track_.alignment_reference_blocks[path.block_offset + i];
            if (i && track_.alignment_reference_blocks[path.block_offset + i - 1].end < boundary &&
                boundary < b.start &&
                b.start - track_.alignment_reference_blocks[path.block_offset + i - 1].end > max_deletion)
                return false; // Only small D may cross the queried boundary.
            const auto left_end = std::min(b.end, boundary);
            const auto left_start = std::max(b.start, low);
            if (left_end > left_start) left += left_end - left_start;
            const std::uint64_t right_start = std::max(b.start, boundary);
            const std::uint64_t right_end = std::min<std::uint64_t>(b.end, high);
            if (right_end > right_start) right += right_end - right_start;
        }
        return left >= kInsertionBoundaryTolerance && right >= kInsertionBoundaryTolerance;
    }
    std::vector<const AlignmentReferencePath*> Find(std::uint32_t boundary, std::uint32_t max_deletion = 0) const {
        std::vector<const AlignmentReferencePath*> result;
        auto upper = std::upper_bound(paths_.begin(), paths_.end(), boundary,
            [](std::uint32_t b, const AlignmentReferencePath* p) { return b < p->start; });
        std::size_t i = upper - paths_.begin();
        while (i) {
            --i;
            if (prefix_max_end_[i] <= boundary) break;
            if (Observes(*paths_[i], boundary, max_deletion)) result.push_back(paths_[i]);
        }
        return result;
    }
    void AddReads(std::uint32_t boundary, std::unordered_set<ReadId>& reads, std::uint32_t max_deletion = 0) const {
        for (const auto* path : Find(boundary, max_deletion)) reads.insert(path->read_id);
    }
    std::vector<const AlignmentReferencePath*> FindOverlapping(
            std::uint32_t start, std::uint32_t end) const {
        std::vector<const AlignmentReferencePath*> result;
        auto upper = std::lower_bound(paths_.begin(), paths_.end(), end,
            [](const AlignmentReferencePath* p, std::uint32_t e) { return p->start < e; });
        std::size_t i = upper - paths_.begin();
        while (i) {
            --i;
            if (prefix_max_end_[i] <= start) break;
            if (paths_[i]->end > start) result.push_back(paths_[i]);
        }
        return result;
    }
    bool ObservesLongDeletion(const AlignmentReferencePath& path,
                              std::uint32_t start, std::uint32_t end,
                              std::uint32_t noise_limit) const {
        if (start >= end || !Observes(path, start, noise_limit) ||
            !Observes(path, end, noise_limit)) return false;
        for (std::size_t i=1; i<path.block_count; ++i) {
            const auto left=track_.alignment_reference_blocks[path.block_offset+i-1].end;
            const auto right=track_.alignment_reference_blocks[path.block_offset+i].start;
            if (left<end && right>start && right-left>noise_limit) return false;
        }
        return true;
    }
    bool Empty() const { return paths_.empty(); }
private:
    const ContigSupportTrack& track_;
    std::vector<const AlignmentReferencePath*> paths_;
    std::vector<std::uint32_t> prefix_max_end_;
};
#endif
