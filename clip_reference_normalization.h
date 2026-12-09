#ifndef RAVEL_CLIP_REFERENCE_NORMALIZATION_H
#define RAVEL_CLIP_REFERENCE_NORMALIZATION_H
#include "signal_detection.h"
struct ClipReferenceSummary {
    std::uint64_t compared=0, eliminated=0, transferred=0, dropped_sites=0;
};
bool NormalizeNearbyClips(const FastaSummary&, PerBaseSupportTable&, VariantSiteTable&, ClipReferenceSummary&, std::string& error);
#endif
