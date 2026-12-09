#include "clip_reference_normalization.h"
#include <algorithm>
#include <fstream>
#include <numeric>
#include <set>

namespace {
void Refresh(VariantSite& s, const ContigSupportTrack& t) {
    std::set<ReadId> all,left,right;
    s.softclip_count=s.softclip_bases=s.hardclip_count=s.hardclip_bases=0;
    for (auto k:s.clip_event_indices) {
        const auto& e=t.normalized_clips[k];
        all.insert(e.read_id);
        (e.side==ClipSide::kAlignmentStart ? left:right).insert(e.read_id);
        if(e.soft_length) {++s.softclip_count;s.softclip_bases+=e.soft_length;}
        if(e.hard_length) {++s.hardclip_count;s.hardclip_bases+=e.hard_length;}
    }
    s.variant_read_ids.assign(all.begin(),all.end());
    s.clip_start_read_ids.assign(left.begin(),left.end());
    s.clip_end_read_ids.assign(right.begin(),right.end());
    s.support=all.size();
}
}
bool NormalizeNearbyClips(const FastaSummary& fasta, PerBaseSupportTable& support,
    VariantSiteTable& table, ClipReferenceSummary& summary,
    std::string& error) {
    summary=ClipReferenceSummary{};
    if(fasta.contigs.size()!=table.contigs.size() || support.tracks.size()!=table.contigs.size()) {
        error="CLIP normalization contig count mismatch";return false;
    }
    for(std::size_t ci=0;ci<table.contigs.size();++ci) {
        auto& sites=table.contigs[ci].sites; auto& track=support.tracks[ci]; const auto& ref=fasta.contigs[ci];
        if(ref.name!=track.contig_name || ref.name!=table.contigs[ci].contig_name) {
            error="CLIP normalization contig order mismatch";return false;
        }
        std::vector<std::uint64_t> original(sites.size());
        std::vector<std::size_t> clips;
        for(std::size_t i=0;i<sites.size();++i) {
            original[i]=sites[i].support;
            if(sites[i].type==VariantSiteType::kClip) clips.push_back(i);
        }
        // Freeze support ranking; never reprocess transferred observations.
        std::vector<bool> handled(track.normalized_clips.size(),false), removed(handled.size(),false), touched(sites.size(),false);
        std::vector<unsigned> directions(sites.size(),0);
        for(auto i:clips) for(auto k:sites[i].clip_event_indices) {
            if(k>=handled.size()) {error="invalid CLIP observation index";return false;}
            directions[i]|=track.normalized_clips[k].side==ClipSide::kAlignmentStart ? 1:2;
        }
        auto by_boundary=clips;
        std::sort(by_boundary.begin(),by_boundary.end(),[&](std::size_t a,std::size_t b) {
            return sites[a].boundary<sites[b].boundary;
        });
        for(auto wi:clips) {
            auto& weak=sites[wi];
            std::vector<std::size_t> targets;
            const auto low=weak.boundary>100 ? weak.boundary-100:0;
            auto candidate=std::lower_bound(by_boundary.begin(),by_boundary.end(),low,
                [&](std::size_t i,std::uint32_t p){return sites[i].boundary<p;});
            for(;candidate!=by_boundary.end() &&
                static_cast<std::uint64_t>(sites[*candidate].boundary)<=static_cast<std::uint64_t>(weak.boundary)+100;++candidate) {
                const auto si=*candidate;
                if(original[si]>original[wi] && sites[si].boundary!=weak.boundary) targets.push_back(si);
            }
            std::sort(targets.begin(),targets.end(),[&](std::size_t a,std::size_t b) {
                if(original[a]!=original[b]) return original[a]>original[b];
                const auto da=std::max(weak.boundary,sites[a].boundary)-std::min(weak.boundary,sites[a].boundary);
                const auto db=std::max(weak.boundary,sites[b].boundary)-std::min(weak.boundary,sites[b].boundary);
                return da!=db ? da<db : sites[a].site_id<sites[b].site_id;
            });
            const auto observations=weak.clip_event_indices;
            for(auto k:observations) {
                if(handled[k]) continue;
                auto& e=track.normalized_clips[k];
                const bool left=e.side==ClipSide::kAlignmentStart;
                for(auto si:targets) {
                    auto& strong=sites[si];
                    if(!(directions[si]&(left?1:2))) continue;
                    // Work at each observation's real boundary (cluster members may be staggered).
                    if(left ? strong.boundary>=e.boundary : strong.boundary<=e.boundary) continue;
                    const auto d=left ? e.boundary-strong.boundary : strong.boundary-e.boundary;
                    if(d>100) continue;
                    const std::size_t n=std::min<std::size_t>(e.soft_length,d), limit=n/20;
                    const auto rs=left ? e.boundary-n:e.boundary, re=rs+n;
                    std::string a,b;
                    bool pass=false;
                    if(n && e.sequence.size()==e.soft_length && re<=static_cast<std::uint64_t>(ref.length)) {
                        a=e.sequence.substr(left?e.sequence.size()-n:0,n);
                        bool ambiguous=false;
                        for(auto p=rs;p<re;++p) b+=DecodeBaseFrom2Bit(ref.packed_sequence,p);
                        for(const auto& nr:ref.n_regions) if(nr.start<static_cast<std::int64_t>(re) && nr.end>static_cast<std::int64_t>(rs)) ambiguous=true;
                        for(char base:a+b) if(base!='A' && base!='C' && base!='G' && base!='T') ambiguous=true;
                        if(!ambiguous) {
                            ++summary.compared;
                            const auto distance=AuditBoundedEditDistance(a,b,limit);
                            pass=distance<=limit;
                            // Unavailable hard-clipped sequence must not be silently eliminated.
                            if(pass && e.soft_length<=d && e.hard_length) {pass=false;}
                        }
                    }
                    const auto remaining=pass ? e.soft_length-n:e.soft_length;
                    if(!pass) continue;
                    handled[k]=true; touched[wi]=true;
                    weak.clip_event_indices.erase(std::remove(weak.clip_event_indices.begin(),weak.clip_event_indices.end(),k),weak.clip_event_indices.end());
                    if(!remaining) {removed[k]=true;++summary.eliminated;}
                    else {
                        e.sequence=left?e.sequence.substr(0,remaining):e.sequence.substr(n);
                        e.soft_length=remaining; e.boundary=strong.boundary;
                        // query_start/end describe the original alignment, not the clipping payload.
                        strong.clip_event_indices.push_back(k); touched[si]=true; ++summary.transferred;
                    }
                    break;
                }
            }
        }
        // Keep raw event lookup sorted and remap every site's observation indices.
        std::vector<std::size_t> order;
        for(std::size_t k=0;k<removed.size();++k) if(!removed[k]) order.push_back(k);
        std::stable_sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b){return track.normalized_clips[a].boundary<track.normalized_clips[b].boundary;});
        std::vector<std::size_t> remap(removed.size());
        std::vector<NormalizedClipEvent> updated;updated.reserve(order.size());
        for(auto k:order) {remap[k]=updated.size();updated.push_back(std::move(track.normalized_clips[k]));}
        track.normalized_clips.swap(updated);
        std::set<std::uint64_t> drop;
        for(auto i:clips) {
            auto& s=sites[i];
            for(auto& k:s.clip_event_indices) k=remap[k];
            if(touched[i]) Refresh(s,track);
            const bool discard=touched[i] && s.support<s.effective_min_support;
            if(discard) {drop.insert(s.site_id);++summary.dropped_sites;}
        }
        sites.erase(std::remove_if(sites.begin(),sites.end(),[&](const VariantSite& s){return drop.count(s.site_id);}),sites.end());
    }
    table.total_sites=0;for(const auto& c:table.contigs) table.total_sites+=c.sites.size();
    error.clear();return true;
}
