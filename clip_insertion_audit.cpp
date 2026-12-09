#include "clip_insertion_audit.h"
#include "site_pair_analysis.h"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <set>
#include <cstdio>

namespace {
bool HasType(const std::string& types, const std::string& type) {
    std::istringstream in(types); std::string token;
    while (std::getline(in, token, ';')) if (token == type) return true;
    return false;
}
struct Event {
    std::string contig, source, type;
    std::string variant_support=".", reference_support=".";
    std::uint64_t start, end;
    bool clip, insertion;
    std::vector<VariantSite*> candidates;
    bool used = false, removed = false, deferred = false, joint = false, verified = false;
};
struct PairResult {
    std::size_t clip, insertion;
    std::uint64_t distance, eligible = 0, supporting = 0, clip_support = 0, insertion_support = 0;
    std::map<ReadId, std::pair<std::size_t,std::size_t>> matches;
    std::vector<ReadId> transferred;
    bool passed = false;
};

std::uint64_t Distance(std::uint64_t a, std::uint64_t b) { return a > b ? a-b : b-a; }
}

bool MergeClipInsertions(const std::string& bed_path,
    const PerBaseSupportTable& support, VariantSiteTable& sites,
    ClipInsertionAuditSummary& summary, std::string& error) {
    summary = ClipInsertionAuditSummary{};
    std::map<std::string, const ContigSupportTrack*> tracks;
    std::map<std::string, std::vector<VariantSite*>> site_index;
    for (const auto& t : support.tracks) tracks[t.contig_name] = &t;
    for (auto& c : sites.contigs) {
        auto& list = site_index[c.contig_name];
        for (auto& s : c.sites)
            if (s.type == VariantSiteType::kClip || s.type == VariantSiteType::kInsertion) list.push_back(&s);
        std::sort(list.begin(), list.end(), [](const VariantSite* a, const VariantSite* b) { return a->start < b->start; });
    }
    std::ifstream bed(bed_path);
    if (!bed) { error = "failed opening clip-insertion input BED: " + bed_path; return false; }
    std::vector<Event> events;
    bool has_support_columns=false;
    std::string line;
    while (std::getline(bed, line)) {
        if (line.empty() || line[0] == '#') continue;
        Event e; std::string source, type, extra; std::istringstream in(line);
        if (!(in >> e.contig >> e.start >> e.end >> source >> type) || e.start >= e.end) {
            error = "invalid clip-insertion input BED row: " + line; return false;
        }
        if (in >> e.variant_support) {
            if (!(in >> e.reference_support) || (in >> extra)) {
                error="invalid clip-insertion support columns: "+line; return false;
            }
            has_support_columns=true;
        }
        e.source=source; e.type=type;
        e.clip = HasType(type, "CLIP"); e.insertion = HasType(type, "INSERTION");
        if (e.clip == e.insertion || HasType(type,"PAIRED_INS_CLIP")) {
            e.clip=e.insertion=false; events.push_back(std::move(e)); continue;
        }
        const auto& list = site_index[e.contig];
        auto it = std::lower_bound(list.begin(), list.end(), e.start,
            [](const VariantSite* s, std::uint64_t p) { return s->start < p; });
        for (; it != list.end() && (*it)->start < e.end; ++it)
            if ((*it)->end <= e.end && ((*it)->type == VariantSiteType::kClip) == e.clip)
                e.candidates.push_back(*it);
        events.push_back(std::move(e));
    }
    if (!bed.eof()) { error = "failed reading clip-insertion BED"; return false; }
    for(auto& contig:sites.contigs) for(auto& site:contig.deferred_ins_clip) {
        Event e; e.contig=contig.contig_name; e.start=site.start; e.end=site.end;
        e.source="CHAIN"; e.clip=site.type==VariantSiteType::kClip;
        e.insertion=site.type==VariantSiteType::kInsertion;
        if(e.clip) {
            const auto track=tracks.find(contig.contig_name);
            if(track==tracks.end()) {error="missing contig for deferred CLIP";return false;}
            const auto length=static_cast<std::uint64_t>(track->second->contig_length);
            if(site.start<=kTerminalClipDistance || site.end>=length ||
               length-site.end<=kTerminalClipDistance) continue;
        }
        e.type=e.clip ? "CLIP" : "INSERTION"; e.candidates.push_back(&site);
        e.deferred=e.joint=true; ++summary.deferred_sites;
        events.push_back(std::move(e));
    }

    std::vector<PairResult> results;
    std::map<std::string,std::vector<std::pair<std::uint64_t,std::size_t>>> insertion_positions;
    for(std::size_t j=0;j<events.size();++j) if(events[j].insertion) {
        const auto& e=events[j]; auto& positions=insertion_positions[e.contig];
        positions.push_back({e.start,j}); positions.push_back({e.end,j});
        if(e.candidates.size()==1) positions.push_back({e.candidates[0]->boundary,j});
    }
    for(auto& entry:insertion_positions) std::sort(entry.second.begin(),entry.second.end());
    for (const auto& c : events) if (c.clip) {
        std::set<std::size_t> nearby_insertions;
        const auto& positions=insertion_positions[c.contig];
        std::vector<std::uint64_t> anchors{c.start,c.end};
        if(c.candidates.size()==1) anchors.push_back(c.candidates[0]->boundary);
        for(auto anchor:anchors) {
            auto it=std::lower_bound(positions.begin(),positions.end(),std::make_pair(anchor>20?anchor-20:0,std::size_t(0)));
            for(;it!=positions.end() && it->first<=anchor+20;++it) nearby_insertions.insert(it->second);
        }
        for(auto insertion_index:nearby_insertions) {
        const auto& i=events[insertion_index];
        // Deferred evidence must not consume an already merged multi-signal interval.
        if((c.deferred || i.deferred) &&
            (c.source!="CHAIN" || i.source!="CHAIN" || c.type!="CLIP" || i.type!="INSERTION")) continue;
        const bool resolved = c.candidates.size() == 1 && i.candidates.size() == 1;
        const auto distance = resolved ? Distance(c.candidates[0]->boundary, i.candidates[0]->boundary) :
            std::min(std::min(Distance(c.start,i.start),Distance(c.start,i.end)),
                     std::min(Distance(c.end,i.start),Distance(c.end,i.end)));
        if (distance > 20) continue;
        ++summary.pairs;
        if(c.deferred || i.deferred) ++summary.joint_pairs;
        PairResult pair;
        pair.clip=&c-events.data(); pair.insertion=&i-events.data(); pair.distance=distance;
        if (!resolved) {
            ++summary.unavailable; results.push_back(pair); continue;
        }
        const auto& clip = *c.candidates[0]; const auto& insertion = *i.candidates[0];
        pair.clip_support=clip.support; pair.insertion_support=insertion.support;
        const auto found = tracks.find(c.contig);
        if (found == tracks.end() || clip.clip_event_indices.empty()) {

            ++summary.unavailable; results.push_back(pair); continue;
        }
        std::set<ReadId> eligible_reads, supporting_reads;
        for (auto event_id : clip.clip_event_indices) {
            const auto& clip_observations=clip.joint_deferred ? clip.joint_clip_observations : found->second->normalized_clips;
            if (event_id >= clip_observations.size()) {
                error="invalid clip observation index"; return false;
            }
            ++summary.observations;
            const auto& event=clip_observations[event_id];
            const bool left=event.side==ClipSide::kAlignmentStart;
            const auto length=std::min(event.sequence.size(),insertion.variant_sequence.size());
            const std::size_t distance_limit = length / 20; // floor(L * 0.05), exact integer arithmetic.
            if (!length) {
                ++summary.unavailable; continue;
            }
            const auto a=event.sequence.substr(left ? event.sequence.size()-length : 0,length);
            const auto b=insertion.variant_sequence.substr(left ? insertion.variant_sequence.size()-length : 0,length);
            std::size_t ambiguous=0;
            for (char base : a+b) if (base!='A' && base!='C' && base!='G' && base!='T') ++ambiguous;
            if (ambiguous) {
                ++summary.unavailable; continue;
            }
            const auto edit=AuditBoundedEditDistance(a,b,distance_limit);
            if (length>=100) {
                eligible_reads.insert(event.read_id);
                if (edit<=distance_limit) {
                    supporting_reads.insert(event.read_id);
                    const auto old=pair.matches.find(event.read_id);
                    if (old==pair.matches.end() || edit*old->second.second < old->second.first*length)
                        pair.matches[event.read_id]={edit,length};
                }
            }
            ++summary.compared;
        }
        pair.eligible=eligible_reads.size(); pair.supporting=supporting_reads.size();
        pair.passed=pair.eligible>0 && pair.supporting*5>=pair.eligible*4;

        summary.passed_pairs+=pair.passed;
        results.push_back(pair);
    }
    } // clip event
    // Resolve competing pairs deterministically; an event is consumed at most once.
    std::vector<std::size_t> order;
    for (std::size_t j=0;j<results.size();++j) if (results[j].passed) order.push_back(j);
    std::stable_sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b) {
        if (results[a].supporting!=results[b].supporting) return results[a].supporting>results[b].supporting;
        return results[a].distance<results[b].distance;
    });
    for (auto j : order) {
        auto& pair=results[j];
        auto& clip=events[pair.clip]; auto& insertion=events[pair.insertion];
        if (clip.used || insertion.used) continue;
        auto& keep=pair.clip_support>pair.insertion_support ? clip : insertion;
        auto& drop=pair.clip_support>pair.insertion_support ? insertion : clip;
        if(clip.deferred || insertion.deferred) {
            keep.joint=drop.joint=true; keep.verified=true;
            auto& target=*keep.candidates[0];
            std::set<ReadId> ids(insertion.candidates[0]->variant_read_ids.begin(), insertion.candidates[0]->variant_read_ids.end());
            for(const auto& match:pair.matches) ids.insert(match.first);
            target.variant_read_ids.assign(ids.begin(),ids.end()); target.support=ids.size();
            target.joint_output=true;
            ++summary.joint_passed_pairs;
        }
        keep.source += "+" + drop.type;
        keep.type += ";PAIRED_INS_CLIP";
        keep.used=drop.used=true; drop.removed=true;

        ++summary.merged_pairs;
    }
    // Partial transfers only concern unconsumed pure single-site events.
    // Competing destinations are selected per read; tied best ratios stay on CLIP.
    struct Choice { std::size_t pair; std::size_t edit,length; bool ambiguous; };
    std::map<ReadId,Choice> choices;
    const auto pure=[](const Event& e,const std::string& type) {
        return !e.used && !e.removed && e.source=="CHAIN" && e.type==type && e.candidates.size()==1;
    };
    for (std::size_t j=0;j<results.size();++j) {
        const auto& p=results[j];
        if (p.passed || !pure(events[p.clip],"CLIP") || !pure(events[p.insertion],"INSERTION")) continue;
        const auto& ids=events[p.clip].candidates[0]->variant_read_ids;
        for (const auto& m:p.matches) {
            if (std::find(ids.begin(),ids.end(),m.first)==ids.end()) continue;
            auto it=choices.find(m.first);
            if (it==choices.end()) { choices.emplace(m.first,Choice{j,m.second.first,m.second.second,false}); continue; }
            auto& c=it->second;
            const auto lhs=m.second.first*c.length, rhs=c.edit*m.second.second;
            if (lhs<rhs) c={j,m.second.first,m.second.second,false};
            else if (lhs==rhs && results[c.pair].insertion!=p.insertion) c.ambiguous=true;
        }
    }
    for (const auto& entry:choices) {
        if (entry.second.ambiguous) continue;
        auto& p=results[entry.second.pair];
        auto& clip=*events[p.clip].candidates[0]; auto& ins=*events[p.insertion].candidates[0];
        const ReadId id=entry.first;
        clip.variant_read_ids.erase(std::remove(clip.variant_read_ids.begin(),clip.variant_read_ids.end(),id),clip.variant_read_ids.end());
        if (std::find(ins.variant_read_ids.begin(),ins.variant_read_ids.end(),id)==ins.variant_read_ids.end())
            ins.variant_read_ids.push_back(id);
        std::sort(ins.variant_read_ids.begin(),ins.variant_read_ids.end());
        const auto* track=tracks.at(events[p.clip].contig);
        const auto& clip_observations=clip.joint_deferred ? clip.joint_clip_observations : track->normalized_clips;
        clip.clip_event_indices.erase(std::remove_if(clip.clip_event_indices.begin(),clip.clip_event_indices.end(),
            [&](std::size_t index) { return clip_observations[index].read_id==id; }),clip.clip_event_indices.end());
        // Keep directional CLIP evidence consistent with the remaining support.
        for (auto* ids : {&clip.clip_start_read_ids,&clip.clip_end_read_ids})
            ids->erase(std::remove(ids->begin(),ids->end(),id),ids->end());
        clip.support=std::set<ReadId>(clip.variant_read_ids.begin(),clip.variant_read_ids.end()).size();
        ins.support=std::set<ReadId>(ins.variant_read_ids.begin(),ins.variant_read_ids.end()).size();
        events[p.clip].variant_support=std::to_string(clip.support);
        events[p.insertion].variant_support=std::to_string(ins.support);
        p.transferred.push_back(id);
        if(events[p.clip].deferred || events[p.insertion].deferred) {
            events[p.clip].joint=events[p.insertion].joint=true;
            events[p.insertion].verified=true;
            ins.joint_output=true;
        }
        ++summary.transferred_reads;
    }
    for (auto& p:results) if (!p.transferred.empty()) {
        auto& c=events[p.clip];
        if (!c.joint && !c.removed && c.candidates[0]->support<c.candidates[0]->effective_min_support) {
            c.removed=true; ++summary.residual_clips_removed;
        }

    }
    for(auto& e:events) if(e.joint && !e.removed && e.candidates.size()==1) {
        auto& site=*e.candidates[0];
        const bool bidirectional=e.clip && site.support>=2 && site.support<=3 &&
            !site.clip_start_read_ids.empty() && !site.clip_end_read_ids.empty();
        const bool pass=(!e.insertion || site.variant_sequence.size()>=50) && (bidirectional || (site.support>=site.effective_min_support &&
            (e.verified || !e.deferred || site.support>3)));
        if(!pass) {e.removed=true;}
        else {site.joint_output=true;}
    }
    // This precedes later reference-support filtering by design; no restoration.
    for (auto& c:events) if (pure(c,"CLIP")) {
        Event* best=nullptr;
        for (auto& i:events) if (pure(i,"INSERTION") && i.contig==c.contig &&
            i.candidates[0]->boundary==c.candidates[0]->boundary &&
            i.candidates[0]->support>c.candidates[0]->support &&
            (!best || i.candidates[0]->support>best->candidates[0]->support)) best=&i;
        if (!best) continue;
        c.removed=true; ++summary.same_boundary_removed;

    }
    for(auto& e:events) if(e.joint && e.removed && e.candidates.size()==1) e.candidates[0]->joint_output=false;
    if(summary.deferred_sites) {
        for(const auto& e:events) if(e.joint && e.candidates.size()==1) {
            if(e.removed) ++summary.joint_dropped; else ++summary.joint_retained;
        }
    }
    for(const auto& e:events) if(!e.removed) ++summary.final_intervals;
    if (summary.deferred_sites || summary.merged_pairs || summary.transferred_reads || summary.residual_clips_removed || summary.same_boundary_removed) {
        const auto temporary=bed_path+".clip_insertion.tmp";
        std::ofstream final(temporary);
        final << "#contig\tstart\tend\tsource\ttype";
        if (has_support_columns) final << "\tvariant_read_support\treference_support";
        final << '\n';
        for (const auto& e : events) if (!e.removed) {
            final << e.contig << '\t' << e.start << '\t' << e.end << '\t' << e.source << '\t' << e.type;
            if (has_support_columns) final << '\t' << e.variant_support << '\t' << e.reference_support;
            final << '\n';
        }
        final.close();
        if (!final || std::rename(temporary.c_str(),bed_path.c_str())!=0) {
            std::remove(temporary.c_str()); error="failed replacing paired CLIP-insertion BED: "+bed_path; return false;
        }
    }
    error.clear(); return true;
}
