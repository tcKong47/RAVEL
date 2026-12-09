#include "normal_spanning_audit.h"
#include "alignment_reference.h"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

struct BedEvent {
    std::uint32_t start;
    std::uint32_t end;
    std::uint64_t id;
    const char* source;
    bool multi = false;
    std::vector<std::uint32_t> chain_ids;
    BedEvent(std::uint32_t s, std::uint32_t e, std::uint64_t i, const char* origin, bool m = false)
        : start(s), end(e), id(i), source(origin), multi(m) {}
};

struct BilateralSupport {
    const VariantSite* left = nullptr;
    const VariantSite* right = nullptr;
    bool enabled = false, unresolved = false;
    ReferenceWindowEvidence evidence;

};

struct CutRange {
    std::uint32_t start;
    std::uint32_t end;
    ReadId read_id;
};

struct IndexedChain {
    const SiteChain* chain;
    std::uint32_t prefix_max_end;
};

class ContigAuditIndex {
public:
    ContigAuditIndex(const ContigSupportTrack& track,
                     const ContigVariantSites& sites,
                     const ContigSiteDag& dag,
                     const ContigSiteChains& chains, const ContigSupportTrack* zero)
        : track_(track), sites_(sites), dag_(dag), paths_(track), zero_(zero),
          zero_paths_(zero ? new AlignmentReferenceIndex(*zero) : nullptr) {
        std::uint32_t max_end = 0;
        for (const ReadMatchInterval& interval : track.matched_intervals) {
            max_end = std::max(max_end, interval.end);
            interval_prefix_max_end_.push_back(max_end);
        }
        max_end = 0;
        if (zero) for (const auto& m : zero->matched_intervals) {
            max_end = std::max(max_end, m.end);
            zero_prefix_max_end_.push_back(max_end);
        }
        for (const SiteChain& chain : chains.multi_node_chains) {
            chains_.push_back({&chain, 0});
        }
        for (const SiteChain& chain : chains.reference_filtered_multi_chains) {
            chains_.push_back({&chain, 0});
        }
        std::sort(chains_.begin(), chains_.end(),
            [](const IndexedChain& a, const IndexedChain& b) {
                return a.chain->start < b.chain->start;
            });
        max_end = 0;
        for (IndexedChain& entry : chains_) {
            max_end = std::max(max_end, entry.chain->end);
            entry.prefix_max_end = max_end;
        }
        std::size_t read_count = 0;
        for (const auto& m : track.matched_intervals) read_count = std::max(read_count, std::size_t(m.read_id) + 1);
        for (const auto& p : track.alignment_reference_paths) read_count = std::max(read_count, std::size_t(p.read_id) + 1);
        for (const auto& s : sites.sites)
            for (ReadId id : s.variant_read_ids) read_count = std::max(read_count, std::size_t(id) + 1);
        if (zero) {
            for (const auto& m : zero->matched_intervals) read_count = std::max(read_count, std::size_t(m.read_id)+1);
            for (const auto& p : zero->alignment_reference_paths) read_count = std::max(read_count, std::size_t(p.read_id)+1);
        }
        read_bit_index_.assign(read_count, -1);
    }

    void BindEventChains(BedEvent& event) const {
        if (!event.multi) return;
        for (const auto& c : chains_)
            if (c.chain->start == event.start && c.chain->end == event.end)
                event.chain_ids.push_back(c.chain->chain_id);
    }
    BilateralSupport Bilateral(const BedEvent& left, const BedEvent& right) {
        BilateralSupport result;
        if (!left.multi || !right.multi) return result;
        result.enabled = true;
        const auto anchor = [&](const BedEvent& event, bool left_side) -> const VariantSite* {
            const VariantSite* found = nullptr;
            if (event.chain_ids.empty()) return nullptr;
            for (auto id : event.chain_ids) {
                const SiteChain* chain = nullptr;
                for (const auto& c : chains_) if (c.chain->chain_id == id) { chain = c.chain; break; }
                if (!chain || chain->node_indices.size() < 2) return nullptr;
                const auto node = left_side ? chain->node_indices.back() : chain->node_indices.front();
                if (node >= dag_.nodes.size() || dag_.nodes[node].site_index >= sites_.sites.size()) return nullptr;
                const auto* site = &sites_.sites[dag_.nodes[node].site_index];
                if (found && found != site) return nullptr;
                found = site;
            }
            return found;
        };
        result.left = anchor(left, true); result.right = anchor(right, false);
        if (!result.left || !result.right) { result.unresolved = true; return result; }
        result.evidence = CollectReferenceWindowEvidence(track_, paths_, *result.left, *result.right, read_bit_index_, zero_, zero_paths_.get());
        return result;
    }

    void AddEventChainReads(std::uint32_t start, std::uint32_t end,
                            std::unordered_set<ReadId>& out,
                            std::uint32_t& chain_count, bool include_zero = false) {
        ForOverlappingChains(start, end, [&](const SiteChain& chain) {
            AddChainReads(chain, out, include_zero);
            ++chain_count;
        });
    }

    void AddLcrFlankReads(std::uint32_t boundary, bool left,
                           std::unordered_set<ReadId>& out,
                           std::uint32_t& chain_count) {
        const std::uint32_t low = boundary > kLcrMultiBoundaryTolerance
            ? boundary - kLcrMultiBoundaryTolerance : 0;
        const std::uint32_t high = static_cast<std::uint32_t>(
            std::min<std::uint64_t>(track_.contig_length,
                static_cast<std::uint64_t>(boundary) +
                    kLcrMultiBoundaryTolerance + 1));
        ForOverlappingChains(low, high, [&](const SiteChain& chain) {
            if (left ? (chain.start < boundary &&
                        chain.end >= low && chain.end <= high)
                     : (chain.start >= low && chain.start <= high &&
                        chain.end > boundary)) {
                AddChainReads(chain, out);
                ++chain_count;
            }
        });
    }

    void AddChainById(std::uint32_t chain_id,
                      std::unordered_set<ReadId>& out,
                      std::uint32_t& chain_count) {
        for (const IndexedChain& entry : chains_) {
            if (entry.chain->chain_id != chain_id) continue;
            AddChainReads(*entry.chain, out);
            ++chain_count;
            return;
        }
    }

    std::vector<CutRange> CrossingRanges(
        std::uint32_t start, std::uint32_t end, bool include_zero = false) const {
        std::vector<CutRange> ranges;
        const auto collect = [&](const ContigSupportTrack& track_, const std::vector<std::uint32_t>& interval_prefix_max_end_) {
            const auto first = std::upper_bound(interval_prefix_max_end_.begin(),
                interval_prefix_max_end_.end(), start);
            for (std::size_t i = first - interval_prefix_max_end_.begin();
                 i < track_.matched_intervals.size(); ++i) {
                const ReadMatchInterval& interval = track_.matched_intervals[i];
                if (interval.start >= end) break;
                const std::uint64_t cut_start = static_cast<std::uint64_t>(interval.start) + 1;
                const std::uint32_t low = static_cast<std::uint32_t>(
                    std::max<std::uint64_t>(start, cut_start));
                const std::uint32_t high = std::min(end, interval.end);
                if (low < high) ranges.push_back({low, high, interval.read_id});
            }
        };
        collect(track_, interval_prefix_max_end_);
        if (include_zero && zero_) collect(*zero_, zero_prefix_max_end_);
        std::sort(ranges.begin(), ranges.end(),
            [](const CutRange& a, const CutRange& b) {
                if (a.read_id != b.read_id) return a.read_id < b.read_id;
                if (a.start != b.start) return a.start < b.start;
                return a.end < b.end;
            });
        std::vector<CutRange> unique;
        for (const CutRange& range : ranges) {
            if (!unique.empty() && unique.back().read_id == range.read_id &&
                range.start <= unique.back().end) {
                unique.back().end = std::max(unique.back().end, range.end);
            } else {
                unique.push_back(range);
            }
        }
        return unique;
    }

    // Inspect only the two bound event chains. Evidence is tied to each
    // individual alignment path; supplementary paths are never stitched.
    bool LocalReferenceFilter(const BedEvent& left, const BedEvent& right,
        std::uint64_t threshold) {
        const auto start = left.end;
        const auto end = right.start == start ? start + 1 : right.start;
        std::set<std::uint32_t> nodes;
        for (const auto* event : {&left, &right})
            for (auto id : event->chain_ids)
                for (const auto& c : chains_) if (c.chain->chain_id == id)
                    nodes.insert(c.chain->node_indices.begin(), c.chain->node_indices.end());
        struct SiteEvidence { const VariantSite* site; ReferenceWindowEvidence evidence; };
        std::vector<SiteEvidence> evidence;
        for (auto n : nodes) {
            const auto& site = sites_.sites.at(dag_.nodes.at(n).site_index);
            evidence.push_back({&site, CollectReferenceWindowEvidence(track_, paths_, site, site, read_bit_index_, zero_, zero_paths_.get())});
        }
        struct Span { std::uint32_t s, e; int state; };
        std::map<ReadId, std::vector<Span>> by_read;
        std::vector<const AlignmentReferencePath*> local_paths = paths_.FindOverlapping(start, end);
        if (zero_paths_) {
            const auto extra = zero_paths_->FindOverlapping(start, end);
            local_paths.insert(local_paths.end(), extra.begin(), extra.end());
        }
        for (const auto* path : local_paths) {
            const auto a = std::max(start, path->start + 1), b = std::min(end, path->end);
            if (a >= b) continue;
            bool ref = false, var = false, unknown = false;
            for (const auto& ev : evidence) {
                const auto& site = *ev.site;
                const bool boundary_site = site.type == VariantSiteType::kClip ||
                    site.type == VariantSiteType::kInsertion;
                if (boundary_site ? (site.boundary < path->start || site.boundary > path->end)
                                  : (site.end <= path->start || site.start >= path->end)) continue;
                // Preserve the legacy single-track path lookup when disabled;
                // combined evidence uses actual path identities across tracks.
                const auto legacy_matches = [&](const std::vector<ReadMatchInterval>& spans) {
                    for (const auto& span : spans)
                        if (span.read_id == path->read_id && span.start == path->start && span.end == path->end) return true;
                    return false;
                };
                const bool callable = zero_ ? ev.evidence.eligible_paths.count(path)
                    : legacy_matches(ev.evidence.eligible_path_spans);
                const bool reference = zero_ ? ev.evidence.reference_paths.count(path)
                    : legacy_matches(ev.evidence.reference_path_spans);
                if (callable && ev.evidence.left_variant.count(path->read_id)) {
                    var = true;
                } else if (reference) {
                    ref = true;
                } else { unknown = true; }
            }
            const int state = var ? 2 : ref && !unknown ? 1 : 0;
            by_read[path->read_id].push_back({a,b,state});

        }
        // First sweep each read: variant > unknown > reference on concurrent
        // paths. Then sweep the deduplicated read counts, never individual bases.
        struct Counts { int n[3] = {0,0,0}; };
        std::map<std::uint32_t, Counts> totals;
        totals[start]; totals[end];
        for (const auto& item : by_read) {
            std::map<std::uint32_t, Counts> delta;
            for (const auto& span : item.second) { ++delta[span.s].n[span.state]; --delta[span.e].n[span.state]; }
            Counts active;
            for (auto it=delta.begin(); it!=delta.end(); ++it) {
                for(int k=0;k<3;++k) active.n[k]+=it->second.n[k];
                auto next=std::next(it); if(next==delta.end()) break;
                const int state=active.n[2]?2:active.n[0]?0:active.n[1]?1:-1;
                if(state>=0) { ++totals[it->first].n[state]; --totals[next->first].n[state]; }
            }
        }
        Counts active;
        bool filter=false;
        for(auto it=totals.begin();it!=totals.end();++it) {
            for(int k=0;k<3;++k) active.n[k]+=it->second.n[k];
            auto next=std::next(it); if(next==totals.end()) break;
            const bool pass=active.n[1]>=static_cast<std::int64_t>(threshold);
            filter |= pass;
        }
        return filter;
    }

private:
    template <class Callback>
    void ForOverlappingChains(std::uint32_t start, std::uint32_t end,
                              Callback callback) const {
        const auto first = std::upper_bound(chains_.begin(), chains_.end(), start,
            [](std::uint32_t value, const IndexedChain& entry) {
                return value < entry.prefix_max_end;
            });
        for (auto it = first; it != chains_.end() && it->chain->start < end; ++it) {
            if (it->chain->end > start) callback(*it->chain);
        }
    }

    void AddChainReads(const SiteChain& chain,
                       std::unordered_set<ReadId>& out, bool include_zero = false) {
        auto& cache = include_zero && zero_ ? combined_chain_read_ids_ : chain_read_ids_;
        auto cached = cache.find(chain.chain_id);
        if (cached == cache.end()) {
            std::unordered_set<ReadId> reads;
            for (std::size_t i = 1; i < chain.node_indices.size(); ++i) {
                const std::uint32_t lhs = chain.node_indices[i - 1];
                const std::uint32_t rhs = chain.node_indices[i];
                if (lhs >= dag_.nodes.size() || rhs >= dag_.nodes.size()) continue;
                const std::uint32_t lhs_site = dag_.nodes[lhs].site_index;
                const std::uint32_t rhs_site = dag_.nodes[rhs].site_index;
                if (lhs_site >= sites_.sites.size() || rhs_site >= sites_.sites.size())
                    continue;
                const auto& a = TargetVariants(sites_.sites[lhs_site], include_zero);
                const auto& b = TargetVariants(sites_.sites[rhs_site], include_zero);
                std::vector<ReadId> shared;
                std::set_intersection(a.begin(), a.end(), b.begin(), b.end(),
                                      std::back_inserter(shared));
                reads.insert(shared.begin(), shared.end());
            }
            cached = cache.insert(std::make_pair(chain.chain_id,
                                                            std::move(reads))).first;
        }
        out.insert(cached->second.begin(), cached->second.end());
    }

    const std::vector<ReadId>& TargetVariants(const VariantSite& site, bool include_zero) {
        if (!include_zero || !zero_) return site.variant_read_ids;
        auto found = combined_site_variants_.find(&site);
        if (found == combined_site_variants_.end())
            found = combined_site_variants_.emplace(&site, ReferenceTargetVariantReads(site, zero_)).first;
        return found->second;
    }
    std::unordered_map<const VariantSite*, std::vector<ReadId>> combined_site_variants_;
    std::unordered_map<std::uint32_t, std::unordered_set<ReadId>> combined_chain_read_ids_;
    const ContigSupportTrack& track_;
    const ContigVariantSites& sites_;
    const ContigSiteDag& dag_;
    std::vector<std::uint32_t> interval_prefix_max_end_;
    std::vector<IndexedChain> chains_;
    std::unordered_map<std::uint32_t, std::unordered_set<ReadId> > chain_read_ids_;
    AlignmentReferenceIndex paths_;
    const ContigSupportTrack* zero_;
    std::unique_ptr<AlignmentReferenceIndex> zero_paths_;
    std::vector<std::uint32_t> zero_prefix_max_end_;
    std::vector<std::int32_t> read_bit_index_;
};

void AuditRange(const std::string& contig,
                const char* scope,
                std::uint32_t start, std::uint32_t end,
                const std::unordered_set<ReadId>& abnormal_reads,
                const ContigAuditIndex& index,
                NormalSpanningAuditSummary& summary,
                const char* left_source = ".", const char* right_source = ".",
                bool boundary_point = false, const BilateralSupport* bilateral = nullptr) {
    // CrossingRanges operates on half-open ranges of integer cut coordinates.
    // [p,p+1) contains exactly cut p; report that check as p,p, not a BED base.
    if (boundary_point) end = start + 1;
    if (start >= end) return;
    ++summary.checked_regions;
    const bool strict = bilateral != nullptr && bilateral->enabled;
    const bool gate_variant_support = strict && std::string(scope) == "BETWEEN_EVENTS" &&
        std::string(left_source) == "REF_FILTERED_MULTI_NODE" &&
        std::string(right_source) == "REF_FILTERED_MULTI_NODE";
    struct Delta { int all = 0; int normal = 0; int eligible = 0; int left_variant = 0; int right_variant = 0; };
    std::map<std::uint32_t, Delta> deltas;
    const auto crossing_ranges = index.CrossingRanges(start, end, strict);
    for (const CutRange& range : crossing_ranges) {
        const bool normal = abnormal_reads.count(range.read_id) == 0;
        ++deltas[range.start].all;
        --deltas[range.end].all;
        if (normal && !strict) {
            ++deltas[range.start].normal;
            --deltas[range.end].normal;
        }
    }
    if (strict) {
        std::map<ReadId, std::vector<std::pair<std::uint32_t, std::uint32_t>>> eligible_intervals;
        for (const auto& m : bilateral->evidence.eligible_path_spans) {
            if (m.start >= end || m.end <= start) continue;
            const auto s = std::max(start, m.start + 1), e = std::min(end, m.end);
            if (s < e) eligible_intervals[m.read_id].push_back({s, e});
        }
        for (auto& item : eligible_intervals) {
            auto& spans = item.second;
            const bool left_variant = bilateral->evidence.left_variant.count(item.first);
            const bool right_variant = bilateral->evidence.right_variant.count(item.first);
            const auto add_span = [&](const std::pair<std::uint32_t,std::uint32_t>& span) {
                ++deltas[span.first].eligible; --deltas[span.second].eligible;
                deltas[span.first].left_variant += left_variant;
                deltas[span.second].left_variant -= left_variant;
                deltas[span.first].right_variant += right_variant;
                deltas[span.second].right_variant -= right_variant;
            };
            std::sort(spans.begin(), spans.end());
            auto span = spans.front();
            for (std::size_t i = 1; i < spans.size(); ++i) {
                if (spans[i].first <= span.second) span.second = std::max(span.second, spans[i].second);
                else { add_span(span); span = spans[i]; }
            }
            add_span(span);
        }
        std::map<ReadId, std::vector<std::pair<std::uint32_t, std::uint32_t> > > intervals;
        for (const auto& m : bilateral->evidence.reference_path_spans) {
            if (abnormal_reads.count(m.read_id) || m.start >= end || m.end <= start) continue;
            const auto s = std::max(start, m.start + 1), e = std::min(end, m.end);
            if (s < e) intervals[m.read_id].push_back({s, e});
        }
        for (auto& item : intervals) {
            auto& spans = item.second; std::sort(spans.begin(), spans.end());
            auto span = spans.front();
            for (std::size_t i = 1; i < spans.size(); ++i) {
                if (spans[i].first <= span.second) span.second = std::max(span.second, spans[i].second);
                else { ++deltas[span.first].normal; --deltas[span.second].normal; span = spans[i]; }
            }
            ++deltas[span.first].normal; --deltas[span.second].normal;
        }
    }
    int all = 0;
    int normal = 0;
    int eligible = 0, left_variant = 0, right_variant = 0;
    const std::size_t pair_spanning = strict ? bilateral->evidence.spanning_reads.size() : 0;
    std::uint32_t cursor = start;
    std::uint32_t run_start = start;
    int run_kind = -1;
    const auto flush = [&](std::uint32_t run_end) {
        if (run_kind < 0 || run_start >= run_end) return;
        ++summary.zero_support_intervals;
        if (run_kind == 1 && std::string(scope) == "BETWEEN_EVENTS" &&
            std::string(left_source) == "REF_FILTERED_MULTI_NODE" &&
            std::string(right_source) == "REF_FILTERED_MULTI_NODE") {
            summary.chain_support_gaps.push_back({contig, run_start,
                boundary_point ? start + 1 : run_end});
        }
    };
    const auto segment = [&](std::uint32_t segment_end) {
        if (segment_end <= cursor) return;
        int kind = strict && pair_spanning == 0 ? 2 :
            strict && eligible == 0 ? 3 : normal == 0 ? (strict || all > 0 ? 1 : 0) : -1;
        if (gate_variant_support && kind == 1) {
            const int full_threshold = std::max(2, (eligible + 4) / 5);
            // Halve the dynamic bilateral gate, rounding upward (minimum one).
            const int threshold = (full_threshold + 1) / 2;
            const bool passes = left_variant >= threshold && right_variant >= threshold;

            if (!passes) kind = 4;
        }
        if (kind != run_kind) {
            flush(cursor);
            run_start = cursor;
            run_kind = kind;
        }
        cursor = segment_end;
    };
    for (const auto& item : deltas) {
        segment(item.first);
        all += item.second.all;
        normal += item.second.normal;
        eligible += item.second.eligible;
        left_variant += item.second.left_variant;
        right_variant += item.second.right_variant;
    }
    segment(end);
    flush(end);

}

} // namespace

bool AddChainSupportGapsToBed(const std::string& path,
    const NormalSpanningAuditSummary& summary, std::uint64_t& added,
    std::string& error_message, bool internal_rescue) {
    added = 0;
    const std::string evidence_type = internal_rescue ? "TOLERATED_HIGH_VARIANT" : "CHAIN_SUPPORT_GAP";
    if (summary.chain_support_gaps.empty()) {
        error_message.clear();
        return true;
    }
    typedef std::tuple<std::string, std::uint32_t, std::uint32_t,
                       std::string, std::string> Row;
    std::set<Row> rows;
    std::ifstream input(path.c_str());
    if (!input) { error_message = "failed to read misassembly BED: " + path; return false; }
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream stream(line);
        std::string contig, source, type, extra;
        std::uint64_t start, end;
        if (!(stream >> contig >> start >> end >> source >> type) ||
            (stream >> extra) || start >= end || end > std::numeric_limits<std::uint32_t>::max()) {
            error_message = "invalid misassembly BED row: " + line; return false;
        }
        rows.emplace(contig, start, end, source, type);
    }
    if (!input.eof()) { error_message = "failed reading BED: " + path; return false; }
    input.close();
    for (const auto& gap : summary.chain_support_gaps) {
        if (gap.start >= gap.end) { error_message = "invalid chain-support gap"; return false; }
        if (rows.emplace(gap.contig, gap.start, gap.end,
                         evidence_type, evidence_type).second) ++added;
    }
    if (added == 0) { error_message.clear(); return true; }
    const std::string temporary = path + ".chain_support.tmp";
    std::ofstream out(temporary.c_str());
    out << "#contig\tstart\tend\tsource\ttype\n";
    for (const auto& row : rows) {
        out << std::get<0>(row) << '\t' << std::get<1>(row) << '\t' << std::get<2>(row)
            << '\t' << std::get<3>(row) << '\t' << std::get<4>(row) << '\n';
    }
    out.close();
    if (!out || std::rename(temporary.c_str(), path.c_str()) != 0) {
        error_message = "failed replacing BED with chain-support gaps: " + path;
        std::remove(temporary.c_str());
        return false;
    }
    error_message.clear();
    return true;
}

bool RemoveContainedMisassemblyRecords(const std::string& path,
    std::uint64_t& removed, std::uint64_t& retained, std::string& error_message) {
    removed = retained = 0;
    struct Row {
        std::string contig, source, type, original;
        std::uint64_t start, end;
    };
    std::vector<Row> rows;
    std::ifstream input(path.c_str());
    if (!input) { error_message = "failed to read final BED: " + path; return false; }
    std::string line;
    std::string header = "#contig\tstart\tend\tsource\ttype";
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') { header = line; continue; }
        std::istringstream stream(line);
        Row row;
        if (!(stream >> row.contig >> row.start >> row.end >> row.source >> row.type) ||
            row.start >= row.end ||
            row.end > std::numeric_limits<std::uint32_t>::max()) {
            error_message = "invalid final BED row: " + line; return false;
        }
        row.original = line;
        rows.push_back(row);
    }
    if (!input.eof()) { error_message = "failed reading final BED: " + path; return false; }
    input.close();
    // Outermost interval first; stable ties preserve the original annotation.
    std::stable_sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) {
        if (a.contig != b.contig) return a.contig < b.contig;
        if (a.start != b.start) return a.start < b.start;
        return a.end > b.end;
    });
    const std::string temporary = path + ".containment.tmp";
    std::ofstream out(temporary.c_str());
    out << header << '\n';
    std::string contig;
    std::uint64_t max_end = 0;
    for (const auto& row : rows) {
        if (row.contig != contig) { contig = row.contig; max_end = 0; }
        if (row.end <= max_end) { ++removed; continue; }
        max_end = row.end;
        ++retained;
        out << row.original << '\n';
    }
    out.close();
    if (!out || std::rename(temporary.c_str(), path.c_str()) != 0) {
        error_message = "failed replacing final BED after containment filtering: " + path;
        std::remove(temporary.c_str());
        return false;
    }
    error_message.clear();
    return true;
}

bool AnalyzeNormalSpanningSupport(
    const std::string& misassembly_bed_path,
    const PerBaseSupportTable& support_table,
    const VariantSiteTable& site_table,
    const SiteDagTable& dag_table,
    const SiteChainTable& chain_table,
    const DepthRegionTable& depth_regions,
    const LcrMultiBridgeTable& bridges,
    NormalSpanningAuditSummary& summary,
    std::string& error_message, std::uint64_t local_reference_threshold) {
    summary = NormalSpanningAuditSummary{};
    const std::size_t contig_count = support_table.tracks.size();
    if (site_table.contigs.size() != contig_count ||
        dag_table.contigs.size() != contig_count ||
        chain_table.contigs.size() != contig_count ||
        depth_regions.contigs.size() != contig_count ||
        (!support_table.mapq0_evidence_tracks.empty() && support_table.mapq0_evidence_tracks.size() != contig_count)) {
        error_message = "normal-spanning audit contig tables differ in size";
        return false;
    }
    std::ifstream bed(misassembly_bed_path.c_str());
    if (!bed) {
        error_message = "failed to read misassembly BED: " + misassembly_bed_path;
        return false;
    }
    std::vector<std::vector<BedEvent> > events(contig_count);
    std::string line;
    std::uint64_t bed_id = 0;
    while (std::getline(bed, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::string contig, source, type;
        std::uint64_t start = 0, end = 0;
        std::istringstream row(line);
        if (!(row >> contig >> start >> end >> source >> type) ||
            start >= end || end > std::numeric_limits<std::uint32_t>::max()) {
            error_message = "invalid misassembly BED row: " + line;
            return false;
        }
        const auto found = support_table.contig_name_to_index.find(contig);
        if (found == support_table.contig_name_to_index.end() ||
            end > static_cast<std::uint64_t>(
                support_table.tracks[found->second].contig_length)) {
            error_message = "misassembly BED row has unknown contig or invalid coordinates: " + line;
            return false;
        }
        events[found->second].push_back({static_cast<std::uint32_t>(start),
                                          static_cast<std::uint32_t>(end), ++bed_id, "FINAL_BED",
                                          type.find("MULTI_CHAIN") != std::string::npos});
    }
    if (!bed.eof()) {
        error_message = "failed while reading misassembly BED";
        return false;
    }
    for (std::size_t contig_i = 0; contig_i < contig_count; ++contig_i) {
        const ContigSupportTrack& track = support_table.tracks[contig_i];
        const ContigVariantSites& sites = site_table.contigs[contig_i];
        const ContigSiteDag& dag = dag_table.contigs[contig_i];
        const ContigSiteChains& chains = chain_table.contigs[contig_i];
        const ContigDepthRegions& depth = depth_regions.contigs[contig_i];
        if (track.contig_name != sites.contig_name ||
            track.contig_name != dag.contig_name ||
            track.contig_name != chains.contig_name ||
            track.contig_name != depth.contig_name) {
            error_message = "normal-spanning audit contig order differs";
            return false;
        }
        if (!support_table.mapq0_evidence_tracks.empty() &&
            support_table.mapq0_evidence_tracks[contig_i].contig_name != track.contig_name) {
            error_message = "normal-spanning MAPQ=0 contig order differs";
            return false;
        }
        ContigAuditIndex index(track, sites, dag, chains,
            support_table.mapq0_evidence_tracks.empty() ? nullptr : &support_table.mapq0_evidence_tracks[contig_i]);
        std::vector<BedEvent>& current = events[contig_i];
        for (const SiteChain& chain : chains.reference_filtered_multi_chains) {
            if (chain.start >= chain.end || chain.end > track.contig_length) {
                error_message = "invalid reference-filtered chain coordinates";
                return false;
            }
            current.push_back({chain.start, chain.end, ++bed_id,
                               "REF_FILTERED_MULTI_NODE", true});
        }
        for (auto& event : current) index.BindEventChains(event);
        std::sort(current.begin(), current.end(),
            [](const BedEvent& a, const BedEvent& b) {
                if (a.start != b.start) return a.start < b.start;
                if (a.end != b.end) return a.end > b.end;
                return a.id < b.id;
            });
        // Keep only outer events for pairing. The evidence index above still
        // contains all chains, including ones nested inside these events.
        std::vector<BedEvent> outer;
        outer.reserve(current.size());
        for (const BedEvent& event : current) {
            if (!outer.empty() && event.end <= outer.back().end) {
                if (event.start == outer.back().start && event.end == outer.back().end &&
                    std::string(event.source) != outer.back().source) {
                    outer.back().source = "FINAL_BED+REF_FILTERED_MULTI_NODE";
                }
                if (event.start == outer.back().start && event.end == outer.back().end) {
                    outer.back().multi = outer.back().multi || event.multi;
                    for (auto id : event.chain_ids)
                        if (std::find(outer.back().chain_ids.begin(), outer.back().chain_ids.end(), id) == outer.back().chain_ids.end())
                            outer.back().chain_ids.push_back(id);
                }
                continue;
            }
            outer.push_back(event);
        }
        current.swap(outer);
        for (std::size_t i = 1; i < current.size(); ++i) {
            const BedEvent& left = current[i - 1];
            const BedEvent& right = current[i];
            if (left.end > right.start) continue;
            if (right.start - left.end > kMaxNormalSpanningEventGap) {
                ++summary.skipped_distant_pairs;
            } else {
                std::unordered_set<ReadId> abnormal;
                std::uint32_t left_count = 0, right_count = 0;
                index.AddEventChainReads(left.start, left.end, abnormal, left_count, left.multi && right.multi);
                index.AddEventChainReads(right.start, right.end, abnormal, right_count, left.multi && right.multi);
                const auto bilateral = index.Bilateral(left, right);
                if (bilateral.unresolved) {
                    continue;
                }
                const auto gap_begin = summary.chain_support_gaps.size();
                AuditRange(track.contig_name, "BETWEEN_EVENTS",
                    left.end, right.start,
                    abnormal, index, summary, left.source, right.source,
                    left.end == right.start, &bilateral);
                if (summary.chain_support_gaps.size() > gap_begin &&
                    index.LocalReferenceFilter(left, right, local_reference_threshold)) {
                    summary.chain_support_gaps.resize(gap_begin);
                    ++summary.local_reference_filtered_pairs;
                }
            }
        }
        for (const DepthRegion& region : depth.regions) {
            if (region.type != DepthRegionType::kLcr || region.all_sites_balanced ||
                region.start + 1 >= region.end) continue;
            std::unordered_set<ReadId> abnormal;
            std::uint32_t left_count = 0, right_count = 0;
            const LcrMultiBridge* bridge = nullptr;
            for (const LcrMultiBridge& candidate : bridges.bridges) {
                if (candidate.contig_index == contig_i &&
                    candidate.lcr_id == region.region_id) {
                    bridge = &candidate;
                    break;
                }
            }
            if (bridge == nullptr) {
                if (region.filtered_from_final) continue;
                const bool whole_contig = region.start == 0 &&
                    region.end == static_cast<std::uint64_t>(track.contig_length);
                if (!whole_contig &&
                    (region.start <= kTerminalLcrDistance ||
                     static_cast<std::uint64_t>(track.contig_length) - region.end <=
                         kTerminalLcrDistance)) continue;
            }
            if (bridge != nullptr) {
                if (bridge->kind != LcrMultiBridgeKind::kRight)
                    {
                    if(bridge->left_member_chain_ids.empty()) index.AddChainById(bridge->left_chain_id, abnormal, left_count);
                    else for(auto id:bridge->left_member_chain_ids) index.AddChainById(id, abnormal, left_count);
                }
                if (bridge->kind != LcrMultiBridgeKind::kLeft)
                    {
                    if(bridge->right_member_chain_ids.empty()) index.AddChainById(bridge->right_chain_id, abnormal, right_count);
                    else for(auto id:bridge->right_member_chain_ids) index.AddChainById(id, abnormal, right_count);
                }
            } else {
                index.AddLcrFlankReads(region.start, true, abnormal, left_count);
                index.AddLcrFlankReads(region.end, false, abnormal, right_count);
            }
            AuditRange(track.contig_name, "LCR_INTERNAL", region.start + 1, region.end, abnormal, index, summary);
        }
    }
    error_message.clear();
    return true;
}
