#include "depth_regions.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

bool UseGlobalLcrConfirmation(DepthRegionType type, double global_depth,
                              double left, double right,
                              const DepthRegionConfig& config) {
    const double limit = global_depth * config.global_lcr_ratio * 1.5;
    return type == DepthRegionType::kLcr && left >= 0.0 && right >= 0.0 &&
           left <= limit && right <= limit;
}

double ConfirmationThreshold(DepthRegionType type, double global_depth,
                             double left, double right, double background,
                             const DepthRegionConfig& config) {
    if (UseGlobalLcrConfirmation(type, global_depth, left, right, config))
        return global_depth * config.global_lcr_ratio;
    return background * (type == DepthRegionType::kLcr
        ? config.local_lcr_ratio : config.local_hcr_ratio);
}

double FlankMedian(
    const ContigSupportTrack& track,
    std::uint32_t start,
    std::uint32_t end,
    std::uint32_t min_bases) {
    if (end <= start || end - start < min_bases) return -1.0;
    std::vector<std::uint16_t> depths;
    depths.reserve(end - start);
    for (std::uint32_t pos = start; pos < end; ++pos) {
        depths.push_back(track.dense_per_base[pos].span_cov);
    }
    const std::size_t middle = depths.size() / 2;
    std::nth_element(depths.begin(), depths.begin() + middle, depths.end());
    const double upper = depths[middle];
    if (depths.size() % 2 != 0) return upper;
    std::nth_element(depths.begin(), depths.begin() + middle - 1, depths.end());
    return (upper + depths[middle - 1]) / 2.0;
}

double TileMean(
    const ContigSupportTrack& track,
    std::uint32_t start,
    std::uint32_t end) {
    std::uint64_t sum = 0;
    for (std::uint32_t pos = start; pos < end; ++pos) {
        sum += track.dense_per_base[pos].span_cov;
    }
    return static_cast<double>(sum) / (end - start);
}

bool IsAbnormal(double depth, double threshold, DepthRegionType type) {
    return type == DepthRegionType::kLcr
        ? depth <= threshold
        : depth >= threshold;
}

void FinalizeCandidate(
    const ContigSupportTrack& track,
    std::uint32_t contig_id,
    std::uint32_t span_start,
    std::uint32_t span_end,
    std::uint32_t candidate_start,
    std::uint32_t candidate_end,
    DepthRegionType type,
    double global_depth,
    const DepthRegionConfig& config,
    std::vector<DepthRegion>& regions) {
    const std::uint32_t left_end = candidate_start - span_start > config.flank_buffer
        ? candidate_start - config.flank_buffer : span_start;
    const std::uint32_t left_start = left_end - span_start > config.flank_size
        ? left_end - config.flank_size : span_start;
    const std::uint32_t right_start =
        span_end - candidate_end > config.flank_buffer
            ? candidate_end + config.flank_buffer : span_end;
    const std::uint32_t right_end =
        span_end - right_start > config.flank_size
            ? right_start + config.flank_size : span_end;
    const double left = FlankMedian(track, left_start, left_end, config.min_flank_bases);
    const double right = FlankMedian(track, right_start, right_end, config.min_flank_bases);
    const bool have_left = left >= 0.0;
    const bool have_right = right >= 0.0;
    const bool reliable = have_left && have_right && left > 0.0 && right > 0.0 &&
        std::max(left, right) <= 1.5 * std::min(left, right);
    double background = global_depth;
    if (have_left && have_right) background = std::min(left, right);
    else if (have_left) background = left;
    else if (have_right) background = right;
    const double threshold = ConfirmationThreshold(type, global_depth, left, right, background, config);
    if (background <= 0.0 && !UseGlobalLcrConfirmation(type, global_depth, left, right, config)) {

        return;
    }

    // The seed windows can extend into normal flanks. Trim only their edges.
    std::uint32_t start = candidate_start;
    std::uint32_t end = candidate_end;
    while (end - start > config.window_step) {
        const std::uint32_t tile_end = std::min(end, start + config.window_step);
        if (IsAbnormal(TileMean(track, start, tile_end), threshold, type)) break;
        start = tile_end;
    }
    while (end - start > config.window_step) {
        const std::uint32_t tile_start = end - config.window_step;
        if (IsAbnormal(TileMean(track, tile_start, end), threshold, type)) break;
        end = tile_start;
    }
    if (end - start < config.min_region_length) {

        return;
    }

    std::uint64_t sum = 0;
    std::uint32_t abnormal_bases = 0;
    for (std::uint32_t pos = start; pos < end; ++pos) {
        const std::uint16_t depth = track.dense_per_base[pos].span_cov;
        sum += depth;
        if (IsAbnormal(depth, threshold, type)) ++abnormal_bases;
    }
    const double length = static_cast<double>(end - start);
    const double fraction = abnormal_bases / length;
    if (fraction < config.min_base_fraction) {

        return;
    }

    DepthRegion region;
    region.contig_id = contig_id;
    region.start = start;
    region.end = end;
    region.type = type;
    region.mean_depth = sum / length;
    region.background_depth = background;
    region.depth_ratio = background > 0.0 ? region.mean_depth / background : -1.0;
    region.low_or_high_base_fraction = fraction;
    region.left_flank_depth = left;
    region.right_flank_depth = right;
    region.reliable_background = reliable;
    regions.push_back(region);
}

void ScanNonNSpan(
    const ContigSupportTrack& track,
    std::uint32_t contig_id,
    std::uint32_t span_start,
    std::uint32_t span_end,
    double global_depth,
    const DepthRegionConfig& config,
    std::vector<DepthRegion>& regions) {
    if (span_end - span_start < config.window_size) {

        return;
    }

    bool active = false;
    std::uint32_t candidate_start = 0;
    std::uint32_t candidate_end = 0;
    DepthRegionType candidate_type = DepthRegionType::kLcr;
    std::uint64_t window_sum = 0;
    for (std::uint32_t pos = span_start; pos < span_start + config.window_size; ++pos) {
        window_sum += track.dense_per_base[pos].span_cov;
    }
    std::uint32_t window_start = span_start;
    while (true) {
        const double mean = static_cast<double>(window_sum) / config.window_size;
        const bool low = mean <= global_depth * config.global_lcr_ratio;
        const bool high = mean >= global_depth * config.global_hcr_ratio;

        if (low || high) {
            const DepthRegionType type = low ? DepthRegionType::kLcr : DepthRegionType::kHcr;
            if (active && (type != candidate_type ||
                static_cast<std::uint64_t>(window_start) > static_cast<std::uint64_t>(candidate_end) + config.max_gap)) {
                FinalizeCandidate(track, contig_id, span_start, span_end,
                    candidate_start, candidate_end, candidate_type, global_depth,
                    config, regions);
                active = false;
            }
            if (!active) {
                candidate_start = window_start;
                candidate_type = type;
                active = true;
            }
            candidate_end = window_start + config.window_size;
        } else if (active && static_cast<std::uint64_t>(window_start) > static_cast<std::uint64_t>(candidate_end) + config.max_gap) {
            FinalizeCandidate(track, contig_id, span_start, span_end,
                candidate_start, candidate_end, candidate_type, global_depth,
                config, regions);
            active = false;
        }

        if (window_start == span_end - config.window_size) break;
        const std::uint32_t last_start = span_end - config.window_size;
        const std::uint32_t next = last_start - window_start > config.window_step
            ? window_start + config.window_step : last_start;
        for (std::uint32_t pos = window_start; pos < next; ++pos) {
            window_sum -= track.dense_per_base[pos].span_cov;
            window_sum += track.dense_per_base[pos + config.window_size].span_cov;
        }
        window_start = next;
    }
    if (active) {
        FinalizeCandidate(track, contig_id, span_start, span_end,
            candidate_start, candidate_end, candidate_type, global_depth,
            config, regions);
    }
}

}  // namespace

bool DetectAndWriteDepthRegions(
    const PerBaseSupportTable& support_table,
    double global_depth,
    const DepthRegionConfig& config,
    const std::string& output_path,
    DepthRegionTable& region_table,
    DepthRegionSummary& summary,
    std::string& error_message) {
    region_table = DepthRegionTable{};
    summary = DepthRegionSummary{};
    if (!std::isfinite(global_depth) || global_depth <= 0.0 ||
        config.window_size == 0 || config.window_step == 0 ||
        config.window_step > config.window_size || config.min_region_length == 0 ||
        config.flank_size == 0 || config.min_flank_bases == 0 ||
        config.min_flank_bases > config.flank_size ||
        !(config.global_lcr_ratio > 0.0 && config.global_lcr_ratio < 1.0) ||
        !(config.global_hcr_ratio > 1.0) ||
        !(config.local_lcr_ratio > 0.0 && config.local_lcr_ratio < 1.0) ||
        !(config.local_hcr_ratio > 1.0) ||
        !(config.min_base_fraction > 0.0 && config.min_base_fraction <= 1.0)) {
        error_message = "invalid depth-region configuration or global depth";
        return false;
    }

    std::ofstream out(output_path.c_str());
    if (!out) {
        error_message = "failed to open depth-region BED: " + output_path;
        return false;
    }
    out << "#contig\tstart\tend\ttype\tregion_id\tmean_depth\n";
    out << std::fixed << std::setprecision(3);

    for (std::size_t contig_id = 0; contig_id < support_table.tracks.size(); ++contig_id) {
        const ContigSupportTrack& track = support_table.tracks[contig_id];
        if (track.dense_per_base.size() > std::numeric_limits<std::uint32_t>::max()) {
            error_message = "contig too long for depth-region coordinates: " + track.contig_name;
            return false;
        }
        ContigDepthRegions contig_regions;
        contig_regions.contig_name = track.contig_name;
        std::vector<DepthRegion>& regions = contig_regions.regions;
        std::uint32_t start = 0;
        const std::uint32_t length = static_cast<std::uint32_t>(track.dense_per_base.size());
        for (const NRegion& n : track.n_regions) {
            const std::uint32_t n_start = static_cast<std::uint32_t>(n.start);
            const std::uint32_t n_end = static_cast<std::uint32_t>(n.end);
            if (n_start > start) {
                ScanNonNSpan(track, static_cast<std::uint32_t>(contig_id),
                    start, n_start, global_depth, config, regions);
            }

            start = n_end;
        }
        if (start < length) {
            ScanNonNSpan(track, static_cast<std::uint32_t>(contig_id),
                start, length, global_depth, config, regions);
        }
        std::sort(regions.begin(), regions.end(), [](const DepthRegion& a, const DepthRegion& b) {
            if (a.start != b.start) return a.start < b.start;
            return a.end < b.end;
        });
        for (DepthRegion& region : regions) {
            region.region_id = ++region_table.total_regions;
            const bool low = region.type == DepthRegionType::kLcr;
            if (low) {
                ++summary.lcr_count;
                summary.lcr_bases += region.end - region.start;
            } else {
                ++summary.hcr_count;
                summary.hcr_bases += region.end - region.start;
            }
            if (!region.reliable_background) ++summary.unreliable_background_count;
            out << track.contig_name << '\t' << region.start << '\t' << region.end
                << '\t' << (low ? "LCR" : "HCR") << '\t' << region.region_id
                << '\t' << region.mean_depth << '\n';
        }
        region_table.contigs.push_back(std::move(contig_regions));
    }
    if (!out) {
        error_message = "failed to write depth-region BED: " + output_path;
        return false;
    }
    return true;
}

bool AnnotateLcrMapq0Depth(
    const PerBaseSupportTable& support_table,
    DepthRegionTable& region_table,
    double global_depth,
    const DepthRegionConfig& config,
    std::string& error_message) {
    if (!std::isfinite(global_depth) || global_depth <= 0 ||
        !(config.global_lcr_ratio > 0 && config.global_lcr_ratio < 1) ||
        config.min_region_length == 0) {
        error_message = "invalid combined-depth LCR configuration";
        return false;
    }
    const double low_limit = global_depth * config.global_lcr_ratio;
    if (support_table.tracks.size() != region_table.contigs.size()) {
        error_message = "support and depth-region tables differ in contig count";
        return false;
    }
    for (std::size_t i = 0; i < region_table.contigs.size(); ++i) {
        const ContigSupportTrack& track = support_table.tracks[i];
        ContigDepthRegions& contig = region_table.contigs[i];
        if (track.contig_name != contig.contig_name ||
            (!track.mapq0_coverage.empty() &&
             track.mapq0_coverage.size() != track.dense_per_base.size())) {
            error_message = "support and depth-region tracks differ: " + contig.contig_name;
            return false;
        }
        for (DepthRegion& region : contig.regions) {
            if (region.type != DepthRegionType::kLcr) continue;
            if (region.start >= region.end || region.end > track.dense_per_base.size()) {
                error_message = "invalid LCR interval: " + contig.contig_name;
                return false;
            }
            std::uint64_t sum = 0;
            region.combined_min_depth = std::numeric_limits<std::uint32_t>::max();
            region.combined_low_bases = 0;
            region.longest_low_run = 0;
            region.combined_zero_bases = 0;
            region.longest_zero_run = 0;
            std::uint32_t zero_run = 0;
            region.residual_low_regions.clear();
            std::uint32_t run_start = region.start;
            const auto finish_run = [&](std::uint32_t end) {
                const auto length = end - run_start;
                region.longest_low_run = std::max(region.longest_low_run, length);
                if (length >= config.min_region_length) {
                    ReferenceMatchBlock interval;
                    interval.start = run_start; interval.end = end;
                    region.residual_low_regions.push_back(interval);
                }
            };
            for (std::uint32_t pos = region.start; pos < region.end; ++pos) {
                const std::uint32_t mapq0 = track.mapq0_coverage.empty() ? 0 : track.mapq0_coverage[pos];
                sum += mapq0;
                const std::uint32_t combined = mapq0 +
                    static_cast<std::uint32_t>(track.dense_per_base[pos].span_cov);
                region.combined_min_depth = std::min(region.combined_min_depth, combined);
                if (combined == 0) {
                    ++region.combined_zero_bases;
                    ++zero_run;
                    region.longest_zero_run = std::max(region.longest_zero_run, zero_run);
                } else {
                    zero_run = 0;
                }
                if (combined <= low_limit) ++region.combined_low_bases;
                else {
                    finish_run(pos);
                    run_start = pos + 1;
                }
            }
            finish_run(region.end);
            region.mapq0_mean_depth = static_cast<double>(sum) / (region.end - region.start);
            const double combined_mean = region.mean_depth + region.mapq0_mean_depth;
            region.combined_depth_fully_recovered =
                combined_mean > low_limit && combined_mean < global_depth * config.global_hcr_ratio &&
                region.combined_low_bases == 0 && region.residual_low_regions.empty();
        }
    }
    return true;
}

bool MergeLcrAcrossNGaps(const FastaSummary& fasta,
    DepthRegionTable& table,
    std::uint64_t& merged_pairs, std::string& error) {
    merged_pairs = 0;
    if (fasta.contigs.size() != table.contigs.size()) {
        error = "contig count mismatch in N-gap LCR merging"; return false;
    }
    for (std::size_t ci = 0; ci < table.contigs.size(); ++ci) {
        auto& depth = table.contigs[ci];
        const auto& contig = fasta.contigs[ci];
        if (contig.name != depth.contig_name) {
            error = "contig order mismatch in N-gap LCR merging"; return false;
        }
        // FASTA N runs are sorted, non-overlapping, half-open intervals.
        std::vector<std::size_t> lcrs;
        for (std::size_t i = 0; i < depth.regions.size(); ++i) {
            const auto& r = depth.regions[i];
            if (r.start >= r.end || r.end > static_cast<std::uint64_t>(contig.length)) {
                error = "invalid depth region in N-gap LCR merging"; return false;
            }
            if (r.type == DepthRegionType::kLcr) lcrs.push_back(i);
        }
        std::sort(lcrs.begin(), lcrs.end(), [&](std::size_t a, std::size_t b) {
            const auto& x = depth.regions[a]; const auto& y = depth.regions[b];
            return x.start != y.start ? x.start < y.start : x.end < y.end;
        });
        std::vector<bool> consumed(depth.regions.size(), false);
        std::size_t anchor = depth.regions.size();
        for (const auto i : lcrs) {
            auto& right = depth.regions[i];
            if (anchor == depth.regions.size()) { anchor = i; continue; }
            auto& left = depth.regions[anchor];
            bool join = !left.filtered_from_final && !right.filtered_from_final &&
                !left.all_sites_balanced && !right.all_sites_balanced &&
                right.start > left.end && right.start - left.end >= 10;
            if (join) {
                const auto n = std::lower_bound(contig.n_regions.begin(), contig.n_regions.end(), left.end,
                    [](const NRegion& run, std::uint32_t p) { return run.end <= p; });
                join = n != contig.n_regions.end() && n->start <= left.end && n->end >= right.start;
            }
            if (!join) { anchor = i; continue; }
            const std::uint64_t left_bases = left.end - left.start - left.n_gap_bases;
            const std::uint64_t right_bases = right.end - right.start - right.n_gap_bases;
            const double total = static_cast<double>(left_bases + right_bases);
            const auto weighted = [&](double a, double b) {
                return (a * left_bases + b * right_bases) / total;
            };
            if (left.n_gap_member_ids.empty()) left.n_gap_member_ids.push_back(left.region_id);
            if (right.n_gap_member_ids.empty()) left.n_gap_member_ids.push_back(right.region_id);
            else left.n_gap_member_ids.insert(left.n_gap_member_ids.end(),
                right.n_gap_member_ids.begin(), right.n_gap_member_ids.end());
            ReferenceMatchBlock gap; gap.start = left.end; gap.end = right.start;
            left.n_gap_intervals.push_back(gap);
            left.n_gap_intervals.insert(left.n_gap_intervals.end(),
                right.n_gap_intervals.begin(), right.n_gap_intervals.end());
            left.n_gap_bases += gap.end - gap.start + right.n_gap_bases;
            // A known N gap is separate evidence, never a fully recovered span.
            left.combined_depth_fully_recovered = false;
            left.mean_depth = weighted(left.mean_depth, right.mean_depth);
            left.mapq0_mean_depth = weighted(left.mapq0_mean_depth, right.mapq0_mean_depth);
            left.background_depth = weighted(left.background_depth, right.background_depth);
            left.depth_ratio = left.background_depth > 0 ? left.mean_depth / left.background_depth : 0;
            left.low_or_high_base_fraction = weighted(left.low_or_high_base_fraction, right.low_or_high_base_fraction);
            left.right_flank_depth = right.right_flank_depth;
            left.reliable_background = left.reliable_background && right.reliable_background;
            left.combined_min_depth = std::min(left.combined_min_depth, right.combined_min_depth);
            left.combined_zero_bases += right.combined_zero_bases;
            left.combined_low_bases += right.combined_low_bases;
            // Do not count N bases or join depth runs through the gap.
            left.longest_zero_run = std::max(left.longest_zero_run, right.longest_zero_run);
            left.longest_low_run = std::max(left.longest_low_run, right.longest_low_run);
            left.residual_low_regions.insert(left.residual_low_regions.end(),
                right.residual_low_regions.begin(), right.residual_low_regions.end());
            left.end = right.end;
            consumed[i] = true;
            ++merged_pairs;
        }
        std::vector<DepthRegion> kept;
        for (std::size_t i = 0; i < depth.regions.size(); ++i) {
            if (consumed[i]) continue;
            kept.push_back(std::move(depth.regions[i]));
        }
        std::sort(kept.begin(), kept.end(), [](const DepthRegion& a, const DepthRegion& b) {
            return a.start != b.start ? a.start < b.start : a.end < b.end;
        });
        depth.regions.swap(kept);
    }
    table.total_regions = 0;
    for (const auto& c : table.contigs) table.total_regions += c.regions.size();
    error.clear(); return true;
}
