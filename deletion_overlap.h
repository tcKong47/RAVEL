#ifndef RAVEL_DELETION_OVERLAP_H
#define RAVEL_DELETION_OVERLAP_H
#include "process_contigs.h"
#include <algorithm>

inline void BuildDeletionOverlapIndex(ContigSupportTrack& track) {
    track.deletion_prefix_max_end.resize(track.normalized_deletions.size());
    std::uint32_t end = 0;
    for (std::size_t i = 0; i < track.normalized_deletions.size(); ++i) {
        end = std::max(end, track.normalized_deletions[i].end);
        track.deletion_prefix_max_end[i] = end;
    }
}

template<class Visit>
void VisitOverlappingDeletions(const ContigSupportTrack& track,
                              std::uint32_t start, std::uint32_t end, Visit visit) {
    const auto& events = track.normalized_deletions;
    std::size_t i = std::lower_bound(events.begin(), events.end(), end,
        [](const NormalizedDeletionEvent& e, std::uint32_t p) { return e.start < p; }) - events.begin();
    const bool indexed = track.deletion_prefix_max_end.size() == events.size();
    while (i > 0) {
        --i;
        if (indexed && track.deletion_prefix_max_end[i] <= start) break;
        if (events[i].end > start) visit(events[i]);
    }
}
#endif
