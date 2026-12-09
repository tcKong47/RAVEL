#include "multi_chain_flanking_clips.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>
#include <unordered_map>

namespace {
std::set<ReadId> Shared(const SiteChain& chain, const ContigSiteDag& dag,
                        const ContigVariantSites& sites) {
    std::set<ReadId> result;
    bool first = true;
    for (auto ni : chain.node_indices) {
        const auto& ids = sites.sites.at(dag.nodes.at(ni).site_index).variant_read_ids;
        std::set<ReadId> current(ids.begin(), ids.end()), next;
        if (first) result = current;
        else {
            std::set_intersection(result.begin(), result.end(), current.begin(), current.end(),
                                  std::inserter(next, next.end()));
            result.swap(next);
        }
        first = false;
    }
    return result;
}
bool Near(std::uint32_t a, std::uint32_t b) {
    return std::llabs(static_cast<long long>(a) - b) <= 5;
}
}

bool FilterMultiChainsByFlankingClips(const VariantSiteTable& sites,
    const PerBaseSupportTable& support, const SiteDagTable& dags,
    SiteChainTable& chains, std::string& error) {
    for (std::size_t ci = 0; ci < chains.contigs.size(); ++ci) {
        auto& cc = chains.contigs[ci];
        std::set<std::uint32_t> dropped;
        const auto* track = FindContigSupportTrack(support, cc.contig_name);
        if (!track) continue;
        const auto& dag = dags.contigs.at(ci);
        const auto& vs = sites.contigs.at(ci);
        std::vector<std::set<ReadId> > shared;
        std::set<ReadId> wanted;
        for (const auto& chain : cc.multi_node_chains) {
            shared.push_back(Shared(chain, dag, vs));
            wanted.insert(shared.back().begin(), shared.back().end());
        }
        // Index only relevant reads; do not scan all alignments for every chain.
        std::unordered_map<ReadId, std::vector<const AlignmentClipPair*> > pairs;
        std::unordered_map<ReadId, std::vector<const AlignmentReferencePath*> > paths;
        for (const auto& p : track->alignment_clip_pairs)
            if (wanted.count(p.read_id)) pairs[p.read_id].push_back(&p);
        for (const auto& p : track->alignment_reference_paths)
            if (wanted.count(p.read_id)) paths[p.read_id].push_back(&p);
        for (std::size_t k = 0; k < cc.multi_node_chains.size(); ++k) {
            const auto& chain = cc.multi_node_chains[k];
            // CLIP is a boundary, although its BED representation occupies 1 bp.
            // Do not require an extra aligned base beyond an alignment-end CLIP.
            std::uint32_t span_start = chain.start, span_end = chain.end;
            bool first_span = true;
            for (auto ni : chain.node_indices) {
                const auto& site = vs.sites.at(dag.nodes.at(ni).site_index);
                const auto start = site.type == VariantSiteType::kClip ? site.boundary : site.start;
                const auto end = site.type == VariantSiteType::kClip ? site.boundary : site.end;
                if (first_span) { span_start = start; span_end = end; first_span = false; }
                else { span_start = std::min(span_start, start); span_end = std::max(span_end, end); }
            }
            std::vector<const AlignmentClipPair*> eligible;
            for (auto id : shared[k]) {
                if (pairs[id].empty()) continue;
                for (const auto* p : pairs[id]) {
                    if (p->start > span_start || p->end < span_end) continue;
                    else if (span_start - p->start > 1000 || p->end - span_end > 1000) continue;
                    else if (static_cast<std::uint64_t>(p->left_soft) + p->left_hard < 50 ||
                             static_cast<std::uint64_t>(p->right_soft) + p->right_hard < 50) continue;
                    else {
                        // Site evidence is read-level. With competing overlapping paths,
                        // attribution to this alignment is ambiguous: never count it as proof.
                        std::size_t overlapping = 0;
                        bool matching = false;
                        for (const auto* path : paths[id]) {
                            if (path->start < chain.end && path->end > chain.start) ++overlapping;
                            if (path->start == p->start && path->end == p->end) matching = true;
                        }
                        if (matching && overlapping == 1) eligible.push_back(p);
                    }
                }
            }
            // Choose one joint pair of anchored +/-5bp clusters. No transitive chaining.
            std::set<ReadId> best;
            std::uint32_t left = 0, right = 0;
            std::set<std::uint32_t> left_centers, right_centers;
            for (const auto* p : eligible) {
                left_centers.insert(p->start); right_centers.insert(p->end);
            }
            for (auto center : left_centers) {
                std::vector<const AlignmentClipPair*> selected;
                for (const auto* p : eligible) if (Near(p->start, center)) selected.push_back(p);
                std::sort(selected.begin(), selected.end(), [](const AlignmentClipPair* a,
                    const AlignmentClipPair* b) { return a->end < b->end; });
                std::size_t lo = 0, hi = 0;
                std::map<ReadId, unsigned> counts;
                for (auto rc : right_centers) {
                    while (hi < selected.size() && static_cast<std::uint64_t>(selected[hi]->end) <=
                           static_cast<std::uint64_t>(rc) + 5) ++counts[selected[hi++]->read_id];
                    while (lo < hi && static_cast<std::uint64_t>(selected[lo]->end) + 5 < rc) {
                        auto it = counts.find(selected[lo++]->read_id);
                        if (--it->second == 0) counts.erase(it);
                    }
                    if (counts.size() > best.size() || (counts.size() == best.size() &&
                        std::make_pair(center, rc) < std::make_pair(left, right))) {
                        best.clear();
                        for (const auto& count : counts) best.insert(count.first);
                        left = center; right = rc;
                    }
                }
            }
            const double fraction = shared[k].empty() ? 0.0 : double(best.size()) / shared[k].size();
            const bool drop = best.size() >= 3 && fraction >= 0.8;
            if (drop) dropped.insert(chain.chain_id);
        }
        cc.multi_node_chains.erase(std::remove_if(cc.multi_node_chains.begin(), cc.multi_node_chains.end(),
            [&](const SiteChain& chain) {
                if (!dropped.count(chain.chain_id)) return false;
                for (auto node : chain.node_indices)
                    cc.filtered_sites.at(dag.nodes.at(node).site_index) = 1;
                return true;
            }), cc.multi_node_chains.end());
        chains.total_multi_node_chains -= dropped.size();
    }
    error.clear();
    return true;
}
