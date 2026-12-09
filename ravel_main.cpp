#include "ktime.h"
#include "depth_regions.h"
#include "process_bam.h"
#include "process_contigs.h"
#include "signal_detection.h"
#include "site_pair_analysis.h"
#include "normal_spanning_audit.h"
#include "clip_insertion_audit.h"
#include "clip_reference_normalization.h"
#include "clip_inversion_audit.h"
#include "multi_chain_flanking_clips.h"

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <sys/stat.h>
#include <sys/types.h>
#include <vector>

extern double g_program_realtime0;

namespace {

struct RavelOptions
{
    std::string fasta_path;
    std::string bam_path;
    std::string output_prefix = "ravel_output";
    int threads = 8;
    int bam_batch_size = 10000;
    int ploidy = 1;
    bool haplotype_resolved = false;
    bool ont = false;
    bool show_help = false;
};

int EffectivePloidy(const RavelOptions& options)
{
    return options.haplotype_resolved && options.ploidy == 2 ? 1 : options.ploidy;
}

bool ParseInteger(const char* text, int* value)
{
    if (text == NULL || value == NULL || text[0] == '\0') return false;
    char* end = NULL;
    errno = 0;
    const long parsed = std::strtol(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0' || parsed < INT_MIN || parsed > INT_MAX) return false;
    *value = static_cast<int>(parsed);
    return true;
}

bool ParseArguments(int argc, char** argv, RavelOptions* options, std::string* error_message)
{
    for (int i = 1; i < argc; ++i)
    {
        const std::string arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            options->show_help = true;
        } else if (arg == "--haplotype-resolved") {
            options->haplotype_resolved = true;
        } else if (arg == "--hifi") {
            options->ont = false;
        } else if (arg == "--ont") {
            options->ont = true;
        } else if (arg == "-f" || arg == "--fasta") {
            if (++i >= argc) { *error_message = "missing value for " + arg; return false; }
            options->fasta_path = argv[i];
        } else if (arg == "-b" || arg == "--bam") {
            if (++i >= argc) { *error_message = "missing value for " + arg; return false; }
            options->bam_path = argv[i];
        } else if (arg == "-o" || arg == "--output-prefix") {
            if (++i >= argc) { *error_message = "missing value for " + arg; return false; }
            options->output_prefix = argv[i];
        } else if (arg == "-t" || arg == "--threads") {
            if (++i >= argc || !ParseInteger(argv[i], &options->threads)) {
                *error_message = "invalid value for " + arg;
                return false;
            }
        } else if (arg == "--bam-batch-size") {
            if (++i >= argc || !ParseInteger(argv[i], &options->bam_batch_size)) {
                *error_message = "invalid value for " + arg;
                return false;
            }
        } else if (arg == "--ploidy") {
            if (++i >= argc || !ParseInteger(argv[i], &options->ploidy)) {
                *error_message = "invalid value for " + arg;
                return false;
            }
        } else {
            *error_message = "unknown argument: " + arg;
            return false;
        }
    }
    if (options->show_help) return true;
    if (options->fasta_path.empty()) { *error_message = "--fasta is required"; return false; }
    if (options->bam_path.empty()) { *error_message = "--bam is required"; return false; }
    if (options->threads < 1) { *error_message = "--threads must be >= 1"; return false; }
    if (options->bam_batch_size < 1) { *error_message = "--bam-batch-size must be >= 1"; return false; }
    if (options->ploidy < 1) { *error_message = "--ploidy must be >= 1"; return false; }
    return true;
}

void PrintUsage(const char* program_name)
{
    std::cerr
        << "Usage: " << program_name << " --fasta <input.fa> --bam <reads.bam> [options]\n\n"
        << "Required arguments:\n"
        << "  -f, --fasta <file>             Input assembly FASTA\n"
        << "  -b, --bam <file>               Sorted BAM aligned to the assembly\n\n"
        << "Options:\n"
        << "  -o, --output-prefix <prefix>   Output prefix [ravel_output]\n"
        << "  -t, --threads <int>            Worker threads [8]\n"
        << "      --bam-batch-size <int>     BAM pipeline batch size [10000]\n"
        << "      --ploidy <int>             Dataset ploidy [1]\n"
        << "      --haplotype-resolved       Use effective ploidy 1 when --ploidy is 2 [off]\n"
        << "                                 Also use MAPQ=0 reference evidence for MULTI_NODE, GAP and singleton INS/DEL\n"
        << "      --hifi                     Use HiFi mode [default]\n"
        << "      --ont                      Singleton CLIP reference support uses spanning only [off]\n"
        << "                                 Also drop two-site chains with both effective lengths <30 bp\n"
        << "  -h, --help                     Show this help message\n";
}

bool DirectoryExists(const std::string& path)
{
    struct stat st;
    return stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}

bool EnsureDirectoryExists(const std::string& dir, std::string* error_message)
{
    if (dir.empty() || dir == "." || DirectoryExists(dir)) return true;
    std::string current;
    std::size_t pos = 0;
    if (dir[0] == '/' || dir[0] == '\\') { current.assign(1, dir[0]); pos = 1; }
    while (pos <= dir.size())
    {
        const std::size_t next = dir.find_first_of("/\\", pos);
        const std::string part = dir.substr(pos, next == std::string::npos ? std::string::npos : next - pos);
        if (!part.empty())
        {
            if (!current.empty() && current[current.size() - 1] != '/' && current[current.size() - 1] != '\\') current += '/';
            current += part;
            if (!DirectoryExists(current) && mkdir(current.c_str(), 0755) != 0 && errno != EEXIST)
            {
                *error_message = "failed to create output directory: " + current + " error=" + std::strerror(errno);
                return false;
            }
            if (!DirectoryExists(current)) {
                *error_message = "output path exists but is not a directory: " + current;
                return false;
            }
        }
        if (next == std::string::npos) break;
        pos = next + 1;
    }
    return true;
}

bool EnsureParentDirectoryExists(const std::string& path, std::string* error_message)
{
    const std::size_t separator = path.find_last_of("/\\");
    return separator == std::string::npos || EnsureDirectoryExists(path.substr(0, separator), error_message);
}

void NormalizeOutputPrefix(RavelOptions* options)
{
    if (options->output_prefix.empty()) options->output_prefix = "ravel_output";
    const char last = options->output_prefix[options->output_prefix.size() - 1];
    if (last == '/' || last == '\\') options->output_prefix += "ravel_output";
}

void DeriveBamThreadSplit(int total_threads, int* bgzf_threads, int* pipeline_threads)
{
    const int safe_threads = std::max(1, total_threads);
    if (safe_threads > 3) {
        *bgzf_threads = safe_threads / 2;
        *pipeline_threads = safe_threads - *bgzf_threads;
    } else {
        *bgzf_threads = 1;
        *pipeline_threads = safe_threads;
    }
}

void PrintAssemblyStatistics(const FastaSummary& assembly)
{
    std::vector<std::int64_t> lengths;
    for (const auto& contig : assembly.contigs) lengths.push_back(contig.length);
    std::sort(lengths.rbegin(), lengths.rend());
    const std::int64_t half_length = assembly.total_bases / 2 + assembly.total_bases % 2;
    std::int64_t cumulative = 0, n50 = 0;
    std::size_t l50 = 0;
    if (assembly.total_bases > 0) {
        for (const auto length : lengths) {
            cumulative += length;
            ++l50;
            if (cumulative >= half_length) { n50 = length; break; }
        }
    }
    print_run_log("Assembly statistics", "Contigs: %zu; total length: %lld bp; longest contig: %lld bp",
        assembly.contigs.size(), (long long)assembly.total_bases,
        (long long)(lengths.empty() ? 0 : lengths.front()));
    print_run_log("Assembly continuity", "N50: %lld bp; L50: %zu contigs", (long long)n50, l50);
    print_run_log("Ambiguous sequence", "N bases: %lld (%.3f%%); N regions: %lld",
        (long long)assembly.total_n_bases,
        assembly.total_bases > 0 ? 100.0 * assembly.total_n_bases / assembly.total_bases : 0.0,
        (long long)assembly.total_n_regions);
}

} // namespace

int main(int argc, char** argv)
{
    g_program_realtime0 = realtime();
    RavelOptions options;
    std::string error_message;
    if (!ParseArguments(argc, argv, &options, &error_message)) {
        std::cerr << "Error: " << error_message << "\n\n";
        PrintUsage(argv[0]);
        return 1;
    }
    if (options.show_help) { PrintUsage(argv[0]); return 0; }
    const int effective_ploidy = EffectivePloidy(options);
    NormalizeOutputPrefix(&options);
    if (!EnsureParentDirectoryExists(options.output_prefix, &error_message)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }

    int bgzf_threads = 1;
    int pipeline_threads = 1;
    DeriveBamThreadSplit(options.threads, &bgzf_threads, &pipeline_threads);
    print_run_log_compact("Ravel", "Starting...");
    std::fprintf(stderr, "Assembly: %s\nAlignments: %s\nOutput prefix: %s\nThreads: %d\nPloidy: %d\n",
                 options.fasta_path.c_str(), options.bam_path.c_str(),
                 options.output_prefix.c_str(), options.threads, options.ploidy);
    std::fprintf(stderr, "Haplotype-resolved mode: %s; effective ploidy: %d\n",
                 options.haplotype_resolved ? "enabled" : "disabled", effective_ploidy);
    std::fprintf(stderr, "ONT mode: %s\n", options.ont ? "enabled" : "disabled");

    print_run_section("Preprocess");
    FastaSummary fasta_summary;
    if (!ReadFastaSummary(options.fasta_path, fasta_summary, error_message)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    print_run_log("Assembly", "%zu contigs; %lld bases; %lld N bases",
        fasta_summary.contigs.size(), (long long)fasta_summary.total_bases,
        (long long)fasta_summary.total_n_bases);

    PerBaseSupportTable support_table;
    InitializePerBaseSupportTable(fasta_summary, support_table);
    for (auto& track : support_table.tracks)
        track.collect_clip_sequences = true;

    EvidenceExtractionConfig evidence_config;
    evidence_config.bgzf_threads = bgzf_threads;
    evidence_config.pipeline_threads = pipeline_threads;
    evidence_config.bam_batch_size = options.bam_batch_size;
    evidence_config.collect_mapq0_read_evidence = options.haplotype_resolved;

    BamSummary bam_summary;
    DivergenceProfile divergence_profile;
    if (!AccumulateBamEvents(options.bam_path, evidence_config, bam_summary,
                             divergence_profile, support_table, error_message))
    {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    print_run_log("Alignments", "%lld BAM records processed; %zu reads with usable evidence",
        (long long)bam_summary.total_records, support_table.read_names_by_id.size());

    const DatasetDepthEstimate depth = EstimateDatasetDepthFromSupportTable(support_table);
    for (ContigSupportTrack& track : support_table.tracks)
        std::vector<std::uint16_t>().swap(track.mapq0_primary_coverage);
    print_run_log("Coverage", "Estimated depth: %.2fx (trimmed mean); bases covered: %.2f%%",
        depth.trimmed_mean_depth_5_95, depth.covered_fraction * 100.0);
    DepthRegionConfig depth_region_config;
    DepthRegionTable depth_region_table;
    DepthRegionSummary depth_region_summary;
    const std::string depth_region_bed_path = options.output_prefix + ".depth_regions.bed";

    if (!DetectAndWriteDepthRegions(support_table, depth.trimmed_mean_depth_5_95,
            depth_region_config, depth_region_bed_path, depth_region_table,
            depth_region_summary,
            error_message)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    if (!AnnotateLcrMapq0Depth(support_table, depth_region_table,
            depth.trimmed_mean_depth_5_95, depth_region_config, error_message)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    for (ContigSupportTrack& track : support_table.tracks) {
        std::vector<std::uint16_t>().swap(track.secondary_coverage);
        std::vector<std::uint16_t>().swap(track.mapq0_coverage);
    }

    SignalDetectionConfig signal_config;
    signal_config.threads = options.threads;
    signal_config.ploidy = effective_ploidy;
    signal_config.haplotype_resolved = options.haplotype_resolved;
    signal_config.min_support_fraction = 0.8;
    signal_config.global_min_support_fraction = 0.2;
    signal_config.absolute_floor_fraction = 0.0;
    signal_config.absolute_min_support = 3;
    SignalDetectionSummary signal_summary;
    VariantSiteTable variant_site_table;
    StaggeredDeletionSummary staggered_deletions;
    if (!NormalizeStaggeredDeletions(
            fasta_summary, support_table,
            staggered_deletions, error_message)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    if (!DetectSignificantSignals(
            fasta_summary,
            support_table,
            depth.trimmed_mean_depth_5_95,
            signal_config,
            variant_site_table,
            signal_summary,
            error_message)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }

    ClipReferenceSummary clip_reference_summary;
    if (!NormalizeNearbyClips(fasta_summary, support_table, variant_site_table, clip_reference_summary, error_message)) {
        std::cerr << "Error: " << error_message << "\n"; return 1;
    }

    std::uint64_t preprocessed_sites = 0;
    std::uint64_t mismatch_sites = 0, insertion_sites = 0, deletion_sites = 0, clip_sites = 0;
    for (const auto& contig : variant_site_table.contigs) {
        preprocessed_sites += contig.sites.size();
        for (const auto& site : contig.sites) {
            switch (site.type) {
                case VariantSiteType::kMismatch: ++mismatch_sites; break;
                case VariantSiteType::kInsertion: ++insertion_sites; break;
                case VariantSiteType::kDeletion: ++deletion_sites; break;
                case VariantSiteType::kClip: ++clip_sites; break;
            }
        }
    }
    print_run_log("Candidate signals", "Mismatches: %llu; insertions: %llu; deletions: %llu; clipping sites: %llu",
        (unsigned long long)mismatch_sites, (unsigned long long)insertion_sites,
        (unsigned long long)deletion_sites, (unsigned long long)clip_sites);
    print_run_log("Preprocess summary", "Candidate signal sites: %llu; low-coverage regions: %llu; high-coverage regions: %llu",
        (unsigned long long)preprocessed_sites,
        (unsigned long long)depth_region_summary.lcr_count,
        (unsigned long long)depth_region_summary.hcr_count);

    print_run_section("Evidence Linkage Construction");
    SitePairAnalysisSummary site_pair_summary;
    SiteDagTable site_dag_table;
    SiteChainTable site_chain_table;
    const std::string site_chain_output_path =
        options.output_prefix + ".site_chains.txt";
    if (!ComputeAndWriteLocalSitePairStatistics(
            variant_site_table, support_table, depth_region_table,
            signal_summary.expected_copy_depth,
            site_chain_output_path,
            site_dag_table,
            site_chain_table,
            site_pair_summary, error_message,
            effective_ploidy, options.ont)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }

    const auto chains_before_flanking_filter = site_chain_table.total_multi_node_chains;
    if (!FilterMultiChainsByFlankingClips(variant_site_table, support_table,
            site_dag_table, site_chain_table, error_message)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }

    print_run_log("Chain filtering", "Removed with reference support: %llu; contained chains: %llu; flanking-clip evidence: %llu",
        (unsigned long long)site_pair_summary.filtered_reference_multi_chains,
        (unsigned long long)site_pair_summary.filtered_contained_multi_chains,
        (unsigned long long)(chains_before_flanking_filter - site_chain_table.total_multi_node_chains));
    std::uint64_t retained_sites = 0;
    for (const auto& contig : site_chain_table.contigs)
        retained_sites += std::count(contig.filtered_sites.begin(), contig.filtered_sites.end(), 0);
    print_run_log("Linkage summary", "Retained signal sites: %llu; multi-site chains: %llu; standalone sites: %llu",
        (unsigned long long)retained_sites,
        (unsigned long long)site_chain_table.total_multi_node_chains,
        (unsigned long long)site_chain_table.total_singleton_chains);

    print_run_section("Misassembly Classification");
    const std::string misassembly_bed_path =
        options.output_prefix + ".misassembly.bed";
    AnnotateLcrSiteBalance(depth_region_table, variant_site_table);
    LcrMultiBridgeTable lcr_multi_bridges;
    if (!DetectLcrMultiBridges(
            fasta_summary, depth_region_table, site_chain_table, lcr_multi_bridges, error_message, options.haplotype_resolved)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    std::uint64_t filtered_lcr_count = 0;
    if (!FilterLcrForFinalMisassembly(
            fasta_summary, depth_region_table, site_chain_table,
            depth.trimmed_mean_depth_5_95, depth_region_config, filtered_lcr_count, error_message, options.haplotype_resolved)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    std::uint64_t n_gap_merged_pairs = 0;
    if (!MergeLcrAcrossNGaps(fasta_summary, depth_region_table,
            n_gap_merged_pairs, error_message)) {
        std::cerr << "Error: " << error_message << "\n"; return 1;
    }
    // Preserve historical bridge behavior for unmerged regions, including the
    // existing pre-MAPQ0 candidates. Rebuild only when N-gap geometry changed.
    if (n_gap_merged_pairs && !DetectLcrMultiBridges(
            fasta_summary, depth_region_table, site_chain_table, lcr_multi_bridges, error_message, options.haplotype_resolved)) {
        std::cerr << "Error: " << error_message << "\n"; return 1;
    }
    std::uint64_t misassembly_interval_count = 0;
    if (!WriteCandidateMisassemblyBed(
            fasta_summary, depth_region_table, site_chain_table, misassembly_bed_path,
            misassembly_interval_count, error_message, &lcr_multi_bridges)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    print_run_log("Candidate regions", "%llu intervals entering event refinement and classification",
        (unsigned long long)misassembly_interval_count);
    NormalSpanningAuditSummary normal_spanning_summary;
    if (!AnalyzeNormalSpanningSupport(
            misassembly_bed_path, support_table,
            variant_site_table, site_dag_table, site_chain_table,
            depth_region_table, lcr_multi_bridges, normal_spanning_summary,
            error_message,
            site_pair_summary.min_reference_support)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    std::uint64_t added_chain_support_gaps = 0;
    // These sites passed their own evidence gate during chain filtering; they
    // are not intervals between chains and do not enter the bilateral GAP gate.
    NormalSpanningAuditSummary tolerated_site_gaps;
    for (const auto& contig : site_chain_table.contigs)
        for (const auto& interval : contig.tolerated_high_variant_gaps)
            tolerated_site_gaps.chain_support_gaps.push_back(
                {contig.contig_name, interval.first, interval.second});
    std::uint64_t added_tolerated_site_gaps = 0;
    if (!AddChainSupportGapsToBed(misassembly_bed_path, tolerated_site_gaps,
                                 added_tolerated_site_gaps, error_message, true)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    misassembly_interval_count += added_tolerated_site_gaps;
    if (!AddChainSupportGapsToBed(misassembly_bed_path, normal_spanning_summary,
                                 added_chain_support_gaps, error_message)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    misassembly_interval_count += added_chain_support_gaps;
    {
        ClipInsertionAuditSummary audit_summary;
        if (!MergeClipInsertions(misassembly_bed_path, support_table, variant_site_table,
                audit_summary, error_message)) {
            std::cerr << "Error: " << error_message << "\n"; return 1;
        }
        misassembly_interval_count = audit_summary.final_intervals;
        print_run_log("CLIP-insertion pairs", "Evaluated: %llu; merged: %llu",
            (unsigned long long)audit_summary.pairs,
            (unsigned long long)audit_summary.merged_pairs);
    }
    if (!AnnotateMisassemblySupport(misassembly_bed_path, variant_site_table,
            site_dag_table, site_chain_table, error_message, &support_table)) {
        std::cerr << "Error: " << error_message << "\n"; return 1;
    }
    std::uint64_t support_difference_removed = 0;
    if (!FilterMisassemblySupportDifference(misassembly_bed_path,
            depth.trimmed_mean_depth_5_95, support_difference_removed,
            misassembly_interval_count, error_message)) {
        std::cerr << "Error: " << error_message << "\n"; return 1;
    }
    std::uint64_t insertion_reference_removed = 0;
    if (!FilterSingletonInsertionReference(misassembly_bed_path,
            depth.trimmed_mean_depth_5_95, insertion_reference_removed,
            misassembly_interval_count, error_message)) {
        std::cerr << "Error: " << error_message << "\n"; return 1;
    }
    std::uint64_t short_lcr_checked = 0, short_lcr_removed = 0;
    if (!FilterShortStandaloneLcr(misassembly_bed_path,
            fasta_summary, depth_region_table, short_lcr_checked, short_lcr_removed,
            misassembly_interval_count, error_message)) {
        std::cerr << "Error: " << error_message << "\n"; return 1;
    }
    print_run_log("Event filtering", "Removed by read-support checks: %llu; standalone INDELs: %llu; standalone low-coverage regions: %llu",
        (unsigned long long)support_difference_removed,
        (unsigned long long)insertion_reference_removed,
        (unsigned long long)short_lcr_removed);
    ClipInversionAuditSummary inversion_audit;
    if (!DetectClipInversions(misassembly_bed_path,
            support_table, variant_site_table, signal_summary.expected_copy_depth,
            inversion_audit, error_message)) {
        std::cerr << "Error: " << error_message << "\n"; return 1;
    }
    FinalMisassemblySummary final_misassembly;
    if (!WriteFinalMisassemblyBed(misassembly_bed_path,
            inversion_audit.accepted, misassembly_bed_path,
            final_misassembly, error_message, &site_chain_table)) {
        std::cerr << "Error: " << error_message << "\n"; return 1;
    }
    misassembly_interval_count=final_misassembly.final_records;
    print_run_log("Event consolidation", "Adjacent-chain merges: %llu; overlap merges: %llu; contained records removed: %llu; inversions added: %llu",
        (unsigned long long)final_misassembly.multi_chain_records_merged,
        (unsigned long long)final_misassembly.overlap_records_merged,
        (unsigned long long)final_misassembly.contained_records_removed,
        (unsigned long long)final_misassembly.inversions_added);
    print_run_log("Classification summary", "Final events: %llu; EXPANSION=%llu; COLLAPSE=%llu; MISJOIN=%llu; INVERSION=%llu; ERROR=%llu",
        (unsigned long long)final_misassembly.final_records,
        (unsigned long long)final_misassembly.expansions,
        (unsigned long long)final_misassembly.collapses,
        (unsigned long long)final_misassembly.misjoins,
        (unsigned long long)final_misassembly.inversions,
        (unsigned long long)final_misassembly.errors);
    ClearPerBaseSupportTable(support_table);

    const std::string n_regions_bed_path = options.output_prefix + ".n_regions.bed";
    if (!WriteNRegionsBed(fasta_summary, n_regions_bed_path, error_message)) {
        std::cerr << "Error: " << error_message << "\n";
        return 1;
    }
    print_run_log("Output files", "Misassemblies: %s", misassembly_bed_path.c_str());
    print_run_log("Output files", "Depth regions: %s", depth_region_bed_path.c_str());
    print_run_log("Output files", "Evidence chains: %s", site_chain_output_path.c_str());
    print_run_log("Output files", "N regions: %s", n_regions_bed_path.c_str());
    print_run_section("Run completed");
    PrintAssemblyStatistics(fasta_summary);
    print_run_summary(g_program_realtime0);
    return 0;
}
