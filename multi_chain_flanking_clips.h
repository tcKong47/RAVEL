#ifndef RAVEL_MULTI_CHAIN_FLANKING_CLIPS_H
#define RAVEL_MULTI_CHAIN_FLANKING_CLIPS_H
#include "site_pair_analysis.h"
bool FilterMultiChainsByFlankingClips(const VariantSiteTable&, const PerBaseSupportTable&,
    const SiteDagTable&, SiteChainTable&,
    std::string& error);
#endif
