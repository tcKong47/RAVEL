#include "clip_inversion_audit.h"
#include "site_pair_analysis.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

namespace {
struct Observation {
    std::size_t site, index;
};
struct Pair {
    std::set<ReadId> end_end, start_start;
};
constexpr std::size_t kMinDestinationReads = 3;
constexpr std::int64_t kQueryTolerance = 100;
struct LocatedClip {
    const ContigSupportTrack* track;
    const NormalizedClipEvent* event;
};
struct DestinationHit {
    std::string contig;
    std::uint32_t boundary;
    ReadId read;
};
struct Destination {
    std::string contig;
    std::uint32_t start, end;
    std::set<ReadId> reads;
};
std::string Locus(const std::string& contig, const VariantSite& s) {
    return contig+":"+std::to_string(s.start)+"-"+std::to_string(s.end);
}
// In original forward-read coordinates, does the clipped end face increasing query positions?
bool AtQueryEnd(const NormalizedClipEvent& e) {
    return (e.side==ClipSide::kAlignmentEnd)!=e.reverse;
}
// Find the segment adjoining this clipped end in forward-read coordinates.
// Do not require inversion orientation: a same-strand or cross-contig
// destination is also evidence that the source CLIP has multiple partners.
bool AdjacentQuerySegments(const NormalizedClipEvent& a, const NormalizedClipEvent& b) {
    if (a.query_start<0 || b.query_start<0 || a.query_start>=a.query_end || b.query_start>=b.query_end ||
        AtQueryEnd(a)==AtQueryEnd(b)) return false;
    const auto& earlier=AtQueryEnd(a) ? a : b;
    const auto& later=AtQueryEnd(a) ? b : a;
    if (earlier.query_start>=later.query_start || earlier.query_end>=later.query_end) return false;
    const auto gap=later.query_start-earlier.query_end;
    return gap>=-kQueryTolerance && gap<=kQueryTolerance;
}
std::vector<Destination> ClusterDestinations(std::vector<DestinationHit>& hits) {
    std::sort(hits.begin(),hits.end(),[](const DestinationHit& a,const DestinationHit& b) {
        return a.contig!=b.contig ? a.contig<b.contig : a.boundary<b.boundary;
    });
    std::vector<Destination> result;
    for (const auto& hit : hits) {
        // Bound the entire cluster's spread, rather than chaining distant
        // positions together through intermediate observations.
        if (result.empty() || result.back().contig!=hit.contig ||
            hit.boundary-result.back().start>kClipBoundaryTolerance)
            result.push_back({hit.contig,hit.boundary,hit.boundary,{}});
        auto& dest=result.back();
        dest.end=hit.boundary;
        dest.reads.insert(hit.read);
    }
    return result;
}
}

bool DetectClipInversions(const std::string& bed_path,
    const PerBaseSupportTable& support, const VariantSiteTable& sites,
    double expected_copy_depth, ClipInversionAuditSummary& summary, std::string& error) {
    summary=ClipInversionAuditSummary{};
    if (!std::isfinite(expected_copy_depth) || expected_copy_depth<=0) {
        error="invalid depth for CLIP inversion audit"; return false;
    }
    summary.threshold=std::max<std::uint64_t>(3,static_cast<std::uint64_t>(std::floor(expected_copy_depth*0.5)));
    typedef std::pair<std::uint32_t,std::uint32_t> Interval;
    std::map<std::string,std::set<Interval>> final_clips;
    std::ifstream bed(bed_path);
    if (!bed) { error="failed opening CLIP inversion BED: "+bed_path; return false; }
    std::string line;
    while (std::getline(bed,line)) {
        if (line.empty() || line[0]=='#') continue;
        std::istringstream in(line); std::vector<std::string> row; std::string value;
        while (in>>value) row.push_back(value);
        if (row.size()!=5 && row.size()!=7) { error="invalid CLIP inversion BED row"; return false; }
        if (row[3]!="CHAIN" || row[4]!="CLIP") continue;
        std::uint32_t start,end;
        std::istringstream coordinates(row[1]+" "+row[2]);
        if (!(coordinates>>start>>end) || start>=end) { error="invalid CLIP inversion coordinates"; return false; }
        final_clips[row[0]].insert({start,end});
    }
    if (!bed.eof()) { error="failed reading CLIP inversion BED"; return false; }
    std::map<std::string,const ContigSupportTrack*> tracks;
    for (const auto& t : support.tracks) tracks[t.contig_name]=&t;
    // Index all retained CLIP observations for the reads needed by final BED
    // sites. Destination observations need not themselves be final BED sites.
    std::unordered_set<ReadId> wanted_reads;
    for (const auto& contig : sites.contigs) {
        const auto wanted=final_clips.find(contig.contig_name);
        if (wanted==final_clips.end()) continue;
        const auto track_it=tracks.find(contig.contig_name);
        if (track_it==tracks.end()) { error="missing support track for inversion audit"; return false; }
        const auto& clips=track_it->second->normalized_clips;
        for (const auto& site : contig.sites) {
            if (site.type!=VariantSiteType::kClip || !wanted->second.count({site.start,site.end})) continue;
            for (auto index : site.clip_event_indices) {
                if (index>=clips.size()) { error="invalid inversion clip observation index"; return false; }
                wanted_reads.insert(clips[index].read_id);
            }
        }
    }
    std::unordered_map<ReadId,std::vector<LocatedClip>> read_clips;
    for (const auto& track : support.tracks) for (const auto& event : track.normalized_clips)
        if (wanted_reads.count(event.read_id)) read_clips[event.read_id].push_back({&track,&event});
    for (const auto& contig : sites.contigs) {
        const auto wanted=final_clips.find(contig.contig_name);
        if (wanted==final_clips.end()) continue;
        const auto track_it=tracks.find(contig.contig_name);
        if (track_it==tracks.end()) { error="missing support track for inversion audit"; return false; }
        const auto& track=*track_it->second;
        std::map<Interval,std::vector<const VariantSite*>> matches;
        for (const auto& site : contig.sites) if (site.type==VariantSiteType::kClip) {
            const Interval interval{site.start,site.end};
            if (wanted->second.count(interval)) matches[interval].push_back(&site);
        }
        std::vector<const VariantSite*> selected;
        for (const auto& interval : wanted->second) {
            const auto& found=matches[interval];
            if (found.size()!=1) { ++summary.unresolved_clips; continue; }
            selected.push_back(found.front());
        }
        std::sort(selected.begin(),selected.end(),[](const VariantSite* a,const VariantSite* b) {
            return a->boundary!=b->boundary ? a->boundary<b->boundary : a->site_id<b->site_id;
        });
        summary.clips+=selected.size();
        std::vector<const VariantSite*> retained;
        for (const auto* site : selected) {
            std::vector<DestinationHit> hits;
            std::set<std::size_t> indices(site->clip_event_indices.begin(),site->clip_event_indices.end());
            for (auto index : indices) {
                const auto& source=track.normalized_clips[index];
                const auto found=read_clips.find(source.read_id);
                if (found==read_clips.end()) continue;
                for (const auto& target : found->second) {
                    if (AdjacentQuerySegments(source,*target.event))
                        hits.push_back({target.track->contig_name,target.event->boundary,source.read_id});
                }
            }
            const auto clusters=ClusterDestinations(hits);
            std::size_t valid=0;
            for (const auto& cluster : clusters) valid+=cluster.reads.size()>=kMinDestinationReads;
            const bool skip=valid>=2;
            if (skip) ++summary.multi_destination_clips;
            else retained.push_back(site);
        }
        selected.swap(retained);
        std::map<ReadId,std::vector<Observation>> by_read;
        for (std::size_t i=0;i<selected.size();++i) {
            std::set<std::size_t> unique_indices(selected[i]->clip_event_indices.begin(),selected[i]->clip_event_indices.end());
            for (auto index : unique_indices) {
                if (index>=track.normalized_clips.size()) { error="invalid inversion clip observation index"; return false; }
                by_read[track.normalized_clips[index].read_id].push_back({i,index});
            }
        }
        std::map<std::pair<std::size_t,std::size_t>,Pair> candidates;
        for (const auto& entry : by_read) {
            const auto id=entry.first;
            const auto& observations=entry.second;
            for (std::size_t i=0;i<observations.size();++i) for (std::size_t j=i+1;j<observations.size();++j) {
                auto a=observations[i], b=observations[j];
                if (a.site==b.site) continue;
                if (a.site>b.site) std::swap(a,b);
                const auto& s1=*selected[a.site]; const auto& s2=*selected[b.site];
                auto& pair=candidates[{a.site,b.site}];
                const auto& e1=track.normalized_clips[a.index]; const auto& e2=track.normalized_clips[b.index];
                const bool valid_query = e1.query_start>=0 && e2.query_start>=0 &&
                    e1.query_start<e1.query_end && e2.query_start<e2.query_end;
                if (s1.boundary!=s2.boundary && e1.side==e2.side && e1.reverse!=e2.reverse && valid_query) {
                    const auto& earlier=AtQueryEnd(e1) ? e1 : e2;
                    const auto& later=AtQueryEnd(e1) ? e2 : e1;
                    const auto gap=later.query_start-earlier.query_end;
                    if (earlier.query_start<later.query_start && earlier.query_end<later.query_end &&
                        gap>=-100 && gap<=100) {
                        (e1.side==ClipSide::kAlignmentEnd ? pair.end_end : pair.start_start).insert(id);
                    }
                }
                ++summary.observation_pairs;
            }
        }
        for (const auto& entry : candidates) {
            const auto& a=*selected[entry.first.first]; const auto& b=*selected[entry.first.second];
            const auto& pair=entry.second;
            std::set<ReadId> unique=pair.end_end;
            unique.insert(pair.start_start.begin(),pair.start_start.end());
            const bool pass=unique.size()>summary.threshold;
            ++summary.pairs; summary.passed_pairs+=pass;
            if (pass) {
                AcceptedClipInversion inversion;
                inversion.contig = contig.contig_name;
                inversion.clip1_locus = Locus(contig.contig_name, a);
                inversion.clip2_locus = Locus(contig.contig_name, b);
                inversion.start = a.boundary;
                inversion.end = b.boundary;
                inversion.support = unique.size();
                summary.accepted.push_back(std::move(inversion));
            }
        }
    }
    error.clear(); return true;
}

namespace {
constexpr std::uint64_t kMaxFinalSpan = 10000000;
struct FinalBedRecord {
    std::vector<std::string> fields;
    std::uint64_t start, end;
    bool has_lcr_clip = false;
};
// Classify after final consolidation. Structural LCR evidence takes precedence
// over its member linkages; an ordinary multi-node linkage takes precedence over
// overlapping singleton signals. INVERSION is assigned only to accepted pairs.
std::string ClassifyMisassembly(const FinalBedRecord& row) {
    std::set<std::string> types;
    std::istringstream input(row.fields[4]);
    std::string type;
    while (std::getline(input, type, ';')) types.insert(type);
    if (types.count("TOLERATED_HIGH_VARIANT")) return "ERROR";
    if (types.count("INVERSION")) return "INVERSION";
    if (row.has_lcr_clip || types.count("LCR") || types.count("LCR_MULTI_BRIDGE"))
        return "EXPANSION";
    if (types.count("HCR") || types.count("MULTI_CHAIN")) return "COLLAPSE";
    // Only inter-chain gaps/breakpoints are ICBs; internal rescues are separate.
    if (types.count("CHAIN_SUPPORT_GAP") || types.count("ICB")) return "MISJOIN";
    if (types.count("INSERTION") || types.count("PAIRED_INS_CLIP")) return "EXPANSION";
    if (types.count("DELETION")) return "COLLAPSE";
    if (types.count("CLIP")) return "MISJOIN";
    return "";
}
bool ParseUnsigned(const std::string& text, std::uint64_t& value) {
    if (text.empty() || text.find_first_not_of("0123456789")!=std::string::npos) return false;
    std::istringstream in(text);
    return static_cast<bool>(in>>value);
}
std::vector<std::string> Fields(const std::string& line) {
    std::istringstream in(line);
    std::vector<std::string> fields;
    std::string value;
    while (in>>value) fields.push_back(value);
    return fields;
}
std::string BedLocus(const FinalBedRecord& row) {
    return row.fields[0]+":"+std::to_string(row.start)+"-"+std::to_string(row.end);
}
std::string UnionLabels(const std::string& a, const std::string& b, char separator) {
    if (a == b) return a;
    std::set<std::string> labels;
    for (const auto* field : {&a, &b}) {
        std::istringstream in(*field);
        std::string token;
        while (std::getline(in, token, separator)) labels.insert(token);
    }
    std::string result;
    const auto append = [&](const std::string& token) {
        if (!result.empty()) result += separator;
        result += token;
    };
    for (const auto* token : {"CHAIN","LCR","HCR","MULTI_CHAIN","MISMATCH","INSERTION","DELETION","CLIP"})
        if (labels.erase(token)) append(token);
    for (const auto& token : labels) append(token);
    return result;
}

}

bool WriteFinalMisassemblyBed(const std::string& original_bed_path,
    const std::vector<AcceptedClipInversion>& accepted_inversions, const std::string& output_bed_path,
    FinalMisassemblySummary& summary, std::string& error, const SiteChainTable* chains) {
    summary=FinalMisassemblySummary{};
    std::set<std::string> lcr_clip_loci;
    if (chains) for (const auto& contig : chains->contigs)
        for (const auto& chain : contig.multi_node_chains)
            if (chain.has_lcr_clip_edge)
                lcr_clip_loci.insert(contig.contig_name+":"+std::to_string(chain.start)+"-"+
                                    std::to_string(chain.end));

    std::ifstream bed(original_bed_path);
    if (!bed) { error="failed opening final misassembly inputs"; return false; }
    std::vector<FinalBedRecord> original, inversions, final;
    std::set<std::string> clip_loci, replaced;
    std::string line;
    while (std::getline(bed,line)) {
        if (line.empty() || line[0]=='#') continue;
        FinalBedRecord row; row.fields=Fields(line);
        if ((row.fields.size()!=5 && row.fields.size()!=7) ||
            !ParseUnsigned(row.fields[1],row.start) || !ParseUnsigned(row.fields[2],row.end) ||
            row.end<row.start) {
            error="invalid original misassembly BED row"; return false;
        }
        if (row.fields[3]=="CHAIN" && row.fields[4]=="CLIP") clip_loci.insert(BedLocus(row));
        row.has_lcr_clip = row.fields[4]=="MULTI_CHAIN" && lcr_clip_loci.count(BedLocus(row));
        if (row.fields.size()==5) { row.fields.push_back("."); row.fields.push_back("."); }
        original.push_back(row);
    }
    if (!bed.eof()) { error="failed reading original misassembly BED"; return false; }
    bed.close();
    summary.original_records=original.size();

    for (const auto& inversion : accepted_inversions) {
        const auto start = inversion.start, end = inversion.end, support = inversion.support;
        if (start >= end) { error = "invalid accepted inversion coordinates"; return false; }
        if (end-start>=kMaxFinalSpan) { ++summary.long_inversions_skipped; continue; }
        // A rejected long pair does not consume its original point predictions.
        for (const auto& locus : {inversion.clip1_locus, inversion.clip2_locus}) {
            if (locus.compare(0, inversion.contig.size()+1, inversion.contig+":")!=0 || !clip_loci.count(locus)) {
                error="accepted inversion endpoint missing from original CHAIN/CLIP records: "+locus; return false;
            }
            replaced.insert(locus);
        }
        FinalBedRecord row;
        row.start=start; row.end=end;
        row.fields={inversion.contig,std::to_string(start),std::to_string(end),"CHAIN","INVERSION",std::to_string(support),"."};
        inversions.push_back(row);
    }
    for (const auto& row : original) {
        if (row.end-row.start>=kMaxFinalSpan) { ++summary.long_records_removed; continue; }
        if (row.fields[3]=="CHAIN" && row.fields[4]=="CLIP" && replaced.count(BedLocus(row))) {
            ++summary.clip_records_replaced; continue;
        }
        final.push_back(row);
    }
    final.insert(final.end(),inversions.begin(),inversions.end());
    std::stable_sort(final.begin(),final.end(),[](const FinalBedRecord& a,const FinalBedRecord& b) {
        if (a.fields[0]!=b.fields[0]) return a.fields[0]<b.fields[0];
        if (a.start!=b.start) return a.start<b.start;
        return a.end<b.end;
    });
    // Final-coordinate consolidation only: no changes to DAG/chain evidence.
    std::vector<FinalBedRecord> consolidated;
    std::vector<std::size_t> member_counts;
    for (const auto& row : final) {
        if (!consolidated.empty()) {
            auto& previous=consolidated.back();
            if (previous.fields[0]==row.fields[0] &&
                previous.fields[4]=="MULTI_CHAIN" && row.fields[4]=="MULTI_CHAIN" &&
                row.start>=previous.end && row.start-previous.end<1000 &&
                row.end-previous.start<kMaxFinalSpan) {
                previous.end=row.end;
                previous.fields[2]=std::to_string(row.end);
                previous.has_lcr_clip = previous.has_lcr_clip || row.has_lcr_clip;
                // Scalar counts cannot recover unique read support of the union.
                previous.fields[5]="."; previous.fields[6]=".";
                ++member_counts.back();
                ++summary.multi_chain_records_merged;
                continue;
            }
        }
        consolidated.push_back(row);
        member_counts.push_back(1);
    }
    for (const auto count : member_counts)
        if (count >= 2) ++summary.multi_chain_merge_groups;
    final.clear();
    std::vector<FinalBedRecord> special;
    for (auto& row : consolidated) {
        if (row.fields[4] == "MULTI_CHAIN" && row.end - row.start < 50) {
            ++summary.short_multi_chains_removed;
            continue;
        }
        // Bridges, support gaps and accepted inversions are independent events.
        if (row.fields[4] == "LCR_MULTI_BRIDGE" || row.fields[4] == "CHAIN_SUPPORT_GAP" ||
            row.fields[4] == "TOLERATED_HIGH_VARIANT" ||
            row.fields[4] == "INVERSION") {
            special.push_back(std::move(row));
            continue;
        }
        if (!final.empty() && final.back().fields[0] == row.fields[0] && row.start < final.back().end) {
            ++summary.overlap_records_merged;
            auto& merged = final.back();
            merged.end = std::max(merged.end, row.end);
            merged.fields[2] = std::to_string(merged.end);
            merged.fields[3] = UnionLabels(merged.fields[3], row.fields[3], '+');
            merged.fields[4] = UnionLabels(merged.fields[4], row.fields[4], ';');
            merged.has_lcr_clip = merged.has_lcr_clip || row.has_lcr_clip;
            merged.fields[5] = merged.fields[6] = ".";
        } else {
            final.push_back(std::move(row));
        }
    }
    final.insert(final.end(), special.begin(), special.end());
    // Outermost first for containment. Inversions were historically added after
    // containment and do not suppress or get suppressed by underlying events.
    std::stable_sort(final.begin(), final.end(), [](const FinalBedRecord& a, const FinalBedRecord& b) {
        if (a.fields[0] != b.fields[0]) return a.fields[0] < b.fields[0];
        if (a.start != b.start) return a.start < b.start;
        return a.end > b.end;
    });
    std::string outer_contig;
    std::uint64_t outer_end = 0;
    final.erase(std::remove_if(final.begin(), final.end(), [&](const FinalBedRecord& row) {
        if (row.end - row.start >= kMaxFinalSpan) { ++summary.long_records_removed; return true; }
        if (row.fields[4] == "INVERSION") return false;
        if (row.fields[0] == outer_contig && row.end <= outer_end) {
            ++summary.contained_records_removed;
            return true;
        }
        outer_contig = row.fields[0];
        outer_end = row.end;
        return false;
    }), final.end());
    std::stable_sort(final.begin(), final.end(), [](const FinalBedRecord& a, const FinalBedRecord& b) {
        if (a.fields[0] != b.fields[0]) return a.fields[0] < b.fields[0];
        if (a.start != b.start) return a.start < b.start;
        return a.end < b.end;
    });
    const auto temporary=output_bed_path+".inversion.tmp";
    std::ofstream out(temporary);
    if (!out) { error="failed opening final misassembly BED"; return false; }
    out << "#contig\tstart\tend\tsource_type\tfinal_type\n";
    for (const auto& row : final) {
        const std::string final_type = ClassifyMisassembly(row);
        if (final_type.empty()) {
            error = "unclassified misassembly evidence: " + row.fields[4];
            out.close(); std::remove(temporary.c_str()); return false;
        }
        if (final_type=="EXPANSION") ++summary.expansions;
        else if (final_type=="COLLAPSE") ++summary.collapses;
        else if (final_type=="MISJOIN") ++summary.misjoins;
        else if (final_type=="INVERSION") ++summary.inversions;
        else ++summary.errors;
        ++summary.final_records;
        // Sources and support counts remain internal.
        out << row.fields[0] << '\t' << row.fields[1] << '\t' << row.fields[2]
            << '\t' << row.fields[4] << '\t' << final_type << '\n';
    }
    out.close();
    if (!out || std::rename(temporary.c_str(),output_bed_path.c_str())!=0) {
        error="failed saving final misassembly BED";
        std::remove(temporary.c_str()); return false;
    }
    summary.inversions_added=inversions.size();
    error.clear(); return true;
}
