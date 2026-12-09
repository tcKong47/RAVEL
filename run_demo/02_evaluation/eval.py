#!/usr/bin/env python3
"""Standalone event-level evaluation for the RAVEL demo (Python standard library).

Run from run_demo: bash 02_evaluation/eval.sh
Coordinates: 0-based, half-open; zero-length truth intervals represent junctions.
Every prediction row is retained as one prediction, without additional merging.
Matching follows the original simulation benchmark: one-to-one event assignment,
with one additional prediction allowed for an inversion's other boundary.
Precision counts matched predictions; recall counts detected truth events.
Type-stratified evaluation groups detected truth events by their original injected
type. Prediction final_type is annotation only, never a matching requirement.

Default matching: breakpoint/inversion tolerance 5,000 bp; region truth coverage
>=40%; regions shorter than 1,000 bp also allow a 1,000-bp proximity match.
Tandem duplications allow either validated copy, combined overlap divided by one
copy length, or a 1-bp prediction within +/-5 bp of the shared junction. Each truth
event is counted once. Each injected misjoin junction is a separate truth event.

Type-stratified reports show Recall only (no per-type Precision or F1). All
predictions, including ERROR, participate in the same overall location matching.
Ratios in TSV reports are 0-1; terminal output uses percentages. A metric with a
zero denominator is reported as 0; heatmap cells without truth events show NA.
FP/FN files describe overall detection. Optional plotting needs matplotlib.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import re
import sys
from pathlib import Path
from collections import Counter, defaultdict, deque
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

# Matching and segment-map validation are copied here so the demo has no imports
# from the full experimental benchmark or third-party packages.
LENGTH_BIN_RE = re.compile(r"(?:^|;)length_bin=([^;]+)")
TANDEM_DUPLICATION_SUBTYPES = {"SMALL_REPEAT_EXPANSION", "LARGE_FRAGMENT_REPEAT_DUPLICATION"}
TRUTH_TYPES = ("FRAGMENT_INDEL", "MISJOIN", "INVERSION", "COLLAPSE", "DUPLICATION", "CENSAT")

@dataclass
class TruthEvent:
    idx: int
    event_id: str
    assembly_locus: str
    reference_locus: str
    event_type: str
    subtype: str
    contig: str
    start: int
    end: int
    event_length: int
    geometry: str
    length_bin: str
    region_context: str = "."
    sequence_context: str = "."
    alternate_regions: Tuple[Tuple[int, int], ...] = ()
    copy_placement: str = "."
    tandem_junction: Optional[int] = None

    @property
    def span(self) -> int:
        return max(0, self.end - self.start)

@dataclass
class Prediction:
    idx: int
    pred_id: str
    contig: str
    start: int
    end: int
    label: str = "."
    source_ids: List[str] = field(default_factory=list)
    final_type: str = "."

    @property
    def span(self) -> int:
        return max(0, self.end - self.start)

@dataclass
class MatchInfo:
    eligible: bool
    rule: str
    quality: Tuple
    distance_bp: Optional[int] = None
    overlap_bp: int = 0
    truth_coverage: float = 0.0
    boundary1_hit: bool = False
    boundary2_hit: bool = False

def norm_interval(start: int, end: int) -> Tuple[int, int]:
    return (start, end) if start <= end else (end, start)

def point_to_interval_distance(pos: int, start: int, end: int) -> int:
    start, end = norm_interval(start, end)
    if start <= pos <= end:
        return 0
    if pos < start:
        return start - pos
    return pos - end

def interval_distance(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    a_start, a_end = norm_interval(a_start, a_end)
    b_start, b_end = norm_interval(b_start, b_end)
    if a_end < b_start:
        return b_start - a_end
    if b_end < a_start:
        return a_start - b_end
    return 0

def overlap_bp(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    a_start, a_end = norm_interval(a_start, a_end)
    b_start, b_end = norm_interval(b_start, b_end)
    return max(0, min(a_end, b_end) - max(a_start, b_start))

def center_distance(a_start: int, a_end: int, b_start: int, b_end: int) -> float:
    return abs((a_start + a_end) - (b_start + b_end)) / 2.0

def parse_int(value: Optional[str], default: Optional[int] = None) -> Optional[int]:
    if value is None:
        return default
    s = str(value).strip()
    if s in {"", ".", "NA", "NaN", "nan"}:
        return default
    return int(s)

def infer_length_bin(event_length: int, sequence_context: str) -> str:
    if sequence_context:
        m = LENGTH_BIN_RE.search(sequence_context)
        if m:
            return m.group(1)

    if event_length == 0:
        return "0bp"
    if event_length < 50:
        return "1-49bp"
    if event_length < 1000:
        return "50bp-1kb"
    if event_length < 10000:
        return "1-10kb"
    if event_length < 50000:
        return "10-50kb"
    if event_length < 100000:
        return "50-100kb"
    if event_length < 1000000:
        return "100kb-1Mb"
    return ">=1Mb"

def classify_truth(event_type: str, start: int, end: int) -> str:
    """Classification used by the benchmark; independent of tool output."""
    if event_type.upper() == "INVERSION":
        return "two_breakpoint"
    if start == end:
        return "single_breakpoint"
    return "region"

@dataclass(frozen=True)
class SegmentMapRow:
    contig: str
    start: int
    end: int
    reference_name: str
    reference_start: Optional[int]
    reference_end: Optional[int]
    strand: str
    event_id: str

    def reference_boundary(self, assembly_pos: int) -> int:
        if self.strand == "+":
            return self.reference_start + assembly_pos - self.start
        return self.reference_end - (assembly_pos - self.start)

def load_segment_map(path: str) -> Tuple[Dict[str, List[SegmentMapRow]], Dict[str, List[SegmentMapRow]]]:
    by_contig: Dict[str, List[SegmentMapRow]] = defaultdict(list)
    by_event: Dict[str, List[SegmentMapRow]] = defaultdict(list)
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {
            "assembly_contig", "assembly_start", "assembly_end",
            "reference_name", "reference_start", "reference_end",
            "strand", "event_id",
        }
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Segment map missing columns: {sorted(missing)}")
        for row in reader:
            segment = SegmentMapRow(
                contig=row["assembly_contig"],
                start=int(row["assembly_start"]),
                end=int(row["assembly_end"]),
                reference_name=row["reference_name"],
                reference_start=parse_int(row["reference_start"]),
                reference_end=parse_int(row["reference_end"]),
                strand=row["strand"],
                event_id=row["event_id"],
            )
            by_contig[segment.contig].append(segment)
            if segment.event_id != ".":
                by_event[segment.event_id].append(segment)
    for segments in by_contig.values():
        segments.sort(key=lambda segment: (segment.start, segment.end))
    return by_contig, by_event

def tandem_source_region(
    truth: TruthEvent,
    by_contig: Dict[str, List[SegmentMapRow]],
    by_event: Dict[str, List[SegmentMapRow]],
) -> Tuple[int, int]:
    copies = [
        segment for segment in by_event.get(truth.event_id, [])
        if (segment.contig, segment.start, segment.end) ==
           (truth.contig, truth.start, truth.end)
    ]
    if len(copies) != 1:
        raise ValueError(f"Expected one segment-map copy for {truth.event_id}")
    copy = copies[0]
    if (copy.strand not in {"+", "-"} or
        copy.reference_start is None or copy.reference_end is None or
        copy.reference_end - copy.reference_start != truth.span):
        raise ValueError(f"Invalid segment-map copy for {truth.event_id}")

    source_start = truth.start - truth.span if copy.strand == "+" else truth.end
    source_end = source_start + truth.span
    if source_start < 0:
        raise ValueError(f"Source interval outside assembly for {truth.event_id}")

    def expected_reference_boundary(position: int) -> int:
        if copy.strand == "+":
            return copy.reference_start + position - source_start
        return copy.reference_end - (position - source_start)

    cursor = source_start
    for segment in by_contig.get(truth.contig, []):
        if segment.end <= cursor:
            continue
        if segment.start >= source_end:
            break
        overlap_end = min(segment.end, source_end)
        if (segment.start > cursor or
            segment.reference_name != copy.reference_name or
            segment.strand != copy.strand or
            segment.reference_start is None or segment.reference_end is None or
            segment.reference_boundary(cursor) != expected_reference_boundary(cursor) or
            segment.reference_boundary(overlap_end) != expected_reference_boundary(overlap_end)):
            raise ValueError(f"Cannot validate tandem source for {truth.event_id}")
        cursor = overlap_end
        if cursor == source_end:
            break
    if cursor != source_end:
        raise ValueError(f"Tandem source not fully mapped for {truth.event_id}")
    return source_start, source_end

def read_truth(path: str, segment_map_path: Optional[str] = None) -> List[TruthEvent]:
    truths: List[TruthEvent] = []

    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {
            "event_id", "type", "subtype",
            "assembly_chr", "assembly_start", "assembly_end",
        }
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Truth TSV missing required columns: {sorted(missing)}")

        for row_no, row in enumerate(reader, start=2):
            contig = (row.get("assembly_chr") or "").strip()
            start = parse_int(row.get("assembly_start"))
            end = parse_int(row.get("assembly_end"))
            if not contig or contig == "." or start is None or end is None:
                raise ValueError(f"Invalid assembly coordinates at truth line {row_no}")

            if start < 0 or end < start:
                raise ValueError(f"Invalid assembly interval at truth line {row_no}")
            event_type = (row.get("type") or ".").strip()
            subtype = (row.get("subtype") or ".").strip()
            event_length = parse_int(row.get("event_length"), default=end - start)
            if event_length is None:
                event_length = end - start

            sequence_context = (row.get("sequence_context") or ".").strip()
            region_context = (row.get("region_context") or ".").strip()
            geometry = classify_truth(event_type, start, end)
            length_bin = infer_length_bin(event_length, sequence_context)
            assembly_locus = (row.get("assembly_locus") or "").strip()
            if not assembly_locus or assembly_locus == ".":
                assembly_locus = f"{contig}:{start}-{end}"

            reference_locus = (row.get("reference_locus") or "").strip()
            if not reference_locus or reference_locus == ".":
                truth_contig = (row.get("truth_chr") or "").strip()
                truth_start = parse_int(row.get("truth_start"))
                truth_end = parse_int(row.get("truth_end"))
                if truth_contig and truth_start is not None and truth_end is not None:
                    truth_start, truth_end = norm_interval(truth_start, truth_end)
                    reference_locus = f"{truth_contig}:{truth_start}-{truth_end}"
                else:
                    reference_locus = "."

            truths.append(
                TruthEvent(
                    idx=len(truths),
                    event_id=(row.get("event_id") or f"truth_{len(truths)+1}").strip(),
                    assembly_locus=assembly_locus,
                    reference_locus=reference_locus,
                    event_type=event_type,
                    subtype=subtype,
                    contig=contig,
                    start=start,
                    end=end,
                    event_length=event_length,
                    geometry=geometry,
                    length_bin=length_bin,
                    region_context=region_context,
                    sequence_context=sequence_context,
                    copy_placement=(row.get("copy_placement") or ".").strip(),
                )
            )

    ids = [truth.event_id for truth in truths]
    if len(ids) != len(set(ids)):
        raise ValueError("Truth event IDs must be unique")
    tandem_truths = [
        truth for truth in truths if truth.subtype in TANDEM_DUPLICATION_SUBTYPES
    ]
    if tandem_truths:
        if segment_map_path is None:
            basename = os.path.basename(path)
            if basename.startswith("misassembly_truth"):
                segment_map_path = os.path.join(
                    os.path.dirname(path),
                    basename.replace("misassembly_truth", "assembly_segment_map", 1),
                )
        if not segment_map_path or not os.path.isfile(segment_map_path):
            raise ValueError(
                "Tandem-duplication truth requires --segment-map "
                "(assembly_segment_map.*.tsv)"
            )
        by_contig, by_event = load_segment_map(segment_map_path)
        for truth in tandem_truths:
            truth.alternate_regions = (
                tandem_source_region(truth, by_contig, by_event),
            )
            if truth.copy_placement == "TANDEM_AFTER_SOURCE":
                source_start, source_end = truth.alternate_regions[0]
                if source_end == truth.start:
                    truth.tandem_junction = truth.start
                elif truth.end == source_start:
                    truth.tandem_junction = truth.end

    return truths

def inversion_boundary_hits(
    truth: TruthEvent,
    pred: Prediction,
    breakpoint_tolerance: int,
) -> Tuple[bool, bool, int, int]:
    """
    Assign an inversion prediction to boundary 1, boundary 2, or both.

    Important for short inversions:
    If B1 and B2 are closer than 2*tolerance, a narrow prediction can be within
    tolerance of both boundaries.  Such a prediction is NOT allowed to claim
    both boundaries merely because the tolerance windows overlap.  It is
    assigned to the nearest eligible boundary.  A single prediction claims both
    boundaries only when its own interval actually contains/spans B1 and B2.
    """
    d1 = point_to_interval_distance(truth.start, pred.start, pred.end)
    d2 = point_to_interval_distance(truth.end, pred.start, pred.end)

    # A genuinely spanning prediction can support both inversion boundaries.
    spans_both = pred.start <= truth.start <= truth.end <= pred.end
    if spans_both:
        return True, True, d1, d2

    e1 = d1 <= breakpoint_tolerance
    e2 = d2 <= breakpoint_tolerance

    if e1 and e2:
        # Overlapping tolerance windows: assign only to the nearest boundary.
        # Exact tie is resolved deterministically to boundary 1.
        if d1 <= d2:
            return True, False, d1, d2
        return False, True, d1, d2

    return e1, e2, d1, d2

def evaluate_candidate(
    truth: TruthEvent,
    pred: Prediction,
    breakpoint_tolerance: int,
    short_region_max: int,
    short_region_tolerance: int,
    region_overlap_threshold: float,
) -> MatchInfo:
    if truth.contig != pred.contig:
        return MatchInfo(False, "different_contig", (math.inf,))

    if truth.geometry == "single_breakpoint":
        d = point_to_interval_distance(truth.start, pred.start, pred.end)
        ok = d <= breakpoint_tolerance
        return MatchInfo(
            eligible=ok,
            rule="single_breakpoint",
            quality=(d, pred.span, pred.start, pred.end),
            distance_bp=d,
        )

    if truth.geometry == "two_breakpoint":
        h1, h2, d1, d2 = inversion_boundary_hits(
            truth, pred, breakpoint_tolerance
        )
        ok = h1 or h2
        min_d = min(d1, d2)
        n_hits = int(h1) + int(h2)
        return MatchInfo(
            eligible=ok,
            rule="inversion_boundary",
            quality=(min_d, -n_hits, pred.span, pred.start, pred.end),
            distance_bp=min_d,
            boundary1_hit=h1,
            boundary2_hit=h2,
        )

    # Tandem copy and original source are alternatives for the same event.
    best: Optional[MatchInfo] = None
    for region_index, (start, end) in enumerate(
        [(truth.start, truth.end), *truth.alternate_regions]
    ):
        truth_len = end - start
        if truth_len <= 0:
            return MatchInfo(False, "invalid_zero_region", (math.inf,))

        ov = overlap_bp(start, end, pred.start, pred.end)
        cov = ov / truth_len
        gap = interval_distance(start, end, pred.start, pred.end)
        cdist = center_distance(start, end, pred.start, pred.end)
        role = (
            "tandem_copy_" if region_index == 0 else "tandem_source_"
        ) if truth.alternate_regions else ""

        if truth_len < short_region_max:
            by_cov = cov >= region_overlap_threshold
            by_dist = gap <= short_region_tolerance
            if by_cov:
                quality = (0, -cov, -ov, gap, cdist, pred.span)
                rule = "short_region_overlap"
            else:
                quality = (1, gap, cdist, pred.span)
                rule = "short_region_proximity"
            info = MatchInfo(
                eligible=by_cov or by_dist,
                rule=role + rule,
                quality=quality,
                distance_bp=gap,
                overlap_bp=ov,
                truth_coverage=cov,
            )
        else:
            info = MatchInfo(
                eligible=cov >= region_overlap_threshold,
                rule=role + "region_overlap",
                quality=(-cov, -ov, cdist, pred.span, pred.start, pred.end),
                distance_bp=gap,
                overlap_bp=ov,
                truth_coverage=cov,
            )
        if (best is None or
            (info.eligible and not best.eligible) or
            (info.eligible == best.eligible and info.quality < best.quality)):
            best = info
    # Sum the SAME prediction's overlaps with the two validated adjacent copies.
    # Denominator is ONE copy length, not the sum of both copy lengths.
    if (best is not None and not best.eligible and
        truth.subtype in TANDEM_DUPLICATION_SUBTYPES and
        truth.copy_placement == "TANDEM_AFTER_SOURCE" and
        truth.tandem_junction is not None and len(truth.alternate_regions) == 1):
        source_start, source_end = truth.alternate_regions[0]
        if (source_end - source_start == truth.span and
            (source_end == truth.start or truth.end == source_start)):
            total_overlap = (overlap_bp(truth.start, truth.end, pred.start, pred.end) +
                             overlap_bp(source_start, source_end, pred.start, pred.end))
            combined_coverage = total_overlap / truth.span
            if combined_coverage >= region_overlap_threshold:
                return MatchInfo(
                    eligible=True, rule="tandem_combined_region_overlap",
                    quality=(1, -combined_coverage, pred.span, pred.start, pred.end),
                    distance_bp=0, overlap_bp=total_overlap,
                    truth_coverage=combined_coverage,
                )
    # Fallback only: preserve established copy/source overlap/proximity matches.
    # Only 1-bp predictions; tolerate +/-5 bp in their zero-based start coordinate.
    if (best is not None and not best.eligible and
        truth.subtype in TANDEM_DUPLICATION_SUBTYPES and
        truth.copy_placement == "TANDEM_AFTER_SOURCE" and
        truth.tandem_junction is not None and
        pred.end - pred.start == 1 and
        abs(pred.start - truth.tandem_junction) <= 5):
        return MatchInfo(
            eligible=True, rule="tandem_junction_single_base",
            quality=(2, abs(pred.start - truth.tandem_junction), pred.start, pred.end),
            distance_bp=abs(pred.start - truth.tandem_junction), overlap_bp=best.overlap_bp,
            truth_coverage=best.truth_coverage,
        )
    return best

def hopcroft_karp(adjacency: Dict[int, List[int]]) -> Tuple[Dict[int, int], Dict[int, int]]:
    """
    Left node IDs are adjacency keys; right node IDs are arbitrary integers.
    Returns (left_to_right, right_to_left).
    Adjacency order is preserved inside DFS for deterministic quality tie handling.
    """
    left_nodes = list(adjacency.keys())
    pair_u: Dict[int, Optional[int]] = {u: None for u in left_nodes}
    pair_v: Dict[int, Optional[int]] = {}
    dist: Dict[int, int] = {}
    INF = 10**18

    def bfs() -> bool:
        q = deque()
        found = False
        for u in left_nodes:
            if pair_u[u] is None:
                dist[u] = 0
                q.append(u)
            else:
                dist[u] = INF

        while q:
            u = q.popleft()
            for v in adjacency.get(u, []):
                pu = pair_v.get(v)
                if pu is None:
                    found = True
                elif dist.get(pu, INF) == INF:
                    dist[pu] = dist[u] + 1
                    q.append(pu)
        return found

    def dfs(u: int) -> bool:
        for v in adjacency.get(u, []):
            pu = pair_v.get(v)
            if pu is None or (dist.get(pu, INF) == dist[u] + 1 and dfs(pu)):
                pair_u[u] = v
                pair_v[v] = u
                return True
        dist[u] = INF
        return False

    while bfs():
        # Scarcer events first within each BFS layer improves deterministic behavior.
        for u in sorted(left_nodes, key=lambda x: (len(adjacency.get(x, [])), x)):
            if pair_u[u] is None:
                dfs(u)

    return (
        {u: v for u, v in pair_u.items() if v is not None},
        {v: u for v, u in pair_v.items() if u is not None},
    )

def match_events(
    truths: Sequence[TruthEvent],
    preds: Sequence[Prediction],
    breakpoint_tolerance: int,
    short_region_max: int,
    short_region_tolerance: int,
    region_overlap_threshold: float,
):
    preds_by_contig: Dict[str, List[int]] = defaultdict(list)
    for pi, p in enumerate(preds):
        preds_by_contig[p.contig].append(pi)

    candidate_info: Dict[Tuple[int, int], MatchInfo] = {}
    adjacency: Dict[int, List[int]] = {}

    for ti, truth in enumerate(truths):
        candidates: List[Tuple[Tuple, int]] = []
        for pi in preds_by_contig.get(truth.contig, []):
            info = evaluate_candidate(
                truth, preds[pi],
                breakpoint_tolerance,
                short_region_max,
                short_region_tolerance,
                region_overlap_threshold,
            )
            if info.eligible:
                candidate_info[(ti, pi)] = info
                candidates.append((info.quality, pi))
        candidates.sort(key=lambda x: (x[0], x[1]))
        adjacency[ti] = [pi for _, pi in candidates]

    # Stage 1: maximize number of detected truth EVENTS with strict one-to-one matching.
    truth_to_pred, pred_to_truth = hopcroft_karp(adjacency)

    truth_matches: Dict[int, List[int]] = defaultdict(list)
    pred_match_role: Dict[int, str] = {}
    pred_match_stage: Dict[int, str] = {}

    for ti, pi in truth_to_pred.items():
        truth_matches[ti].append(pi)
        info = candidate_info[(ti, pi)]
        truth = truths[ti]
        if truth.geometry == "two_breakpoint":
            if info.boundary1_hit and info.boundary2_hit:
                role = "inversion_both_boundaries"
            elif info.boundary1_hit:
                role = "inversion_boundary1"
            else:
                role = "inversion_boundary2"
        else:
            role = info.rule
        pred_match_role[pi] = role
        pred_match_stage[pi] = "primary"

    # Stage 2: inversion-only exception.  A matched inversion may receive ONE
    # additional unmatched prediction for its still-undetected boundary.
    unmatched_preds = set(range(len(preds))) - set(pred_to_truth.keys())
    boundary_slots: List[Tuple[int, int]] = []  # (truth_idx, missing_boundary:1/2)

    for ti, truth in enumerate(truths):
        if truth.geometry != "two_breakpoint" or ti not in truth_matches:
            continue
        first_pi = truth_matches[ti][0]
        first_info = candidate_info[(ti, first_pi)]
        if first_info.boundary1_hit and first_info.boundary2_hit:
            continue
        if first_info.boundary1_hit and not first_info.boundary2_hit:
            boundary_slots.append((ti, 2))
        elif first_info.boundary2_hit and not first_info.boundary1_hit:
            boundary_slots.append((ti, 1))

    slot_adj: Dict[int, List[int]] = {}
    slot_details: Dict[Tuple[int, int], int] = {}  # (slot_idx,pred_idx)->distance

    for si, (ti, boundary_no) in enumerate(boundary_slots):
        truth = truths[ti]
        pos = truth.start if boundary_no == 1 else truth.end
        cand = []
        for pi in preds_by_contig.get(truth.contig, []):
            if pi not in unmatched_preds:
                continue
            d = point_to_interval_distance(pos, preds[pi].start, preds[pi].end)
            if d <= breakpoint_tolerance:
                cand.append((d, preds[pi].span, pi))
                slot_details[(si, pi)] = d
        cand.sort()
        slot_adj[si] = [pi for _, _, pi in cand]

    slot_to_pred, pred_to_slot = hopcroft_karp(slot_adj)

    for si, pi in slot_to_pred.items():
        ti, boundary_no = boundary_slots[si]
        truth_matches[ti].append(pi)
        pred_to_truth[pi] = ti
        pred_match_role[pi] = f"inversion_boundary{boundary_no}"
        pred_match_stage[pi] = "inversion_second_boundary"

    return {
        "candidate_info": candidate_info,
        "adjacency": adjacency,
        "truth_matches": truth_matches,
        "pred_to_truth": pred_to_truth,
        "pred_match_role": pred_match_role,
        "pred_match_stage": pred_match_stage,
    }

def safe_div(a: int, b: int) -> float:
    return a / b if b else 0.0

def harmonic_mean(p: float, r: float) -> float:
    return 2.0 * p * r / (p + r) if p + r else 0.0

def write_tsv(path: str, header: Sequence[str], rows: Iterable[Sequence]):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for row in rows:
            w.writerow(row)

def truth_detection_status(
    ti: int,
    truth: TruthEvent,
    truth_matches: Dict[int, List[int]],
    preds: Sequence[Prediction],
    breakpoint_tolerance: int,
) -> Tuple[bool, bool, bool]:
    matched = truth_matches.get(ti, [])
    detected = bool(matched)
    if truth.geometry != "two_breakpoint":
        return detected, False, False

    b1 = False
    b2 = False
    for pi in matched:
        h1, h2, _, _ = inversion_boundary_hits(truth, preds[pi], breakpoint_tolerance)
        b1 = b1 or h1
        b2 = b2 or h2
    return detected, b1, b2


def read_predictions(path: str) -> List[Prediction]:
    predictions = []
    with open(path, encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) not in (4, 5):
                raise ValueError(f"{path}:{line_no}: expected contig, start, end, source_type, and optional final_type")
            contig, start_text, end_text, source_type = fields[:4]
            final_type = fields[4] if len(fields) == 5 else "."
            start, end = int(start_text), int(end_text)
            if not contig or start < 0 or end <= start:
                raise ValueError(f"{path}:{line_no}: invalid BED interval")
            predictions.append(Prediction(
                idx=len(predictions), pred_id=f"P{len(predictions)+1:06d}",
                contig=contig, start=start, end=end, label=source_type,
                final_type=final_type,
            ))
    return predictions


def match_with_options(truths, predictions, args):
    return match_events(truths, predictions, args.breakpoint_tolerance,
                        args.short_region_max, args.short_region_tolerance,
                        args.region_overlap_threshold)


def calculate_metrics(truths, predictions, result):
    matched = len(result["pred_to_truth"])
    detected = len(result["truth_matches"])
    precision = safe_div(matched, len(predictions))
    recall = safe_div(detected, len(truths))
    return [len(truths), len(predictions), matched, detected,
            len(predictions)-matched, len(truths)-detected,
            precision, recall, harmonic_mean(precision, recall)]


def prediction_locus(pred):
    return f"{pred.contig}:{pred.start}-{pred.end}"


def match_report_rows(truths, predictions, result, args):
    rows = []
    for pi, ti in sorted(result["pred_to_truth"].items()):
        pred, truth = predictions[pi], truths[ti]
        info = evaluate_candidate(truth, pred, args.breakpoint_tolerance,
                                  args.short_region_max, args.short_region_tolerance,
                                  args.region_overlap_threshold)
        rows.append([
            pred.pred_id, prediction_locus(pred), pred.label, pred.final_type,
            truth.event_id, truth.assembly_locus, truth.event_type, truth.subtype,
            result["pred_match_role"][pi],
            result["pred_match_stage"][pi],
            info.distance_bp if info.distance_bp is not None else ".",
            info.overlap_bp, f"{info.truth_coverage:.6f}",
        ])
    return rows


def run_evaluation(args):
    truths = read_truth(args.truth, args.segment_map)
    if not truths:
        raise ValueError("Truth TSV contains no events")
    predictions = read_predictions(args.pred)
    overall = match_with_options(truths, predictions, args)
    metrics = calculate_metrics(truths, predictions, overall)
    metric_names = ["truth_events", "prediction_events", "matched_predictions",
                    "detected_truth_events", "false_positive_predictions",
                    "false_negative_events", "precision", "recall", "f1"]
    summary_rows = list(zip(metric_names[:6], metrics[:6]))
    summary_rows += [(name, f"{value:.6f}") for name, value in zip(metric_names[6:], metrics[6:])]
    summary_rows += [
        ("breakpoint_tolerance_bp", args.breakpoint_tolerance),
        ("short_region_max_bp_exclusive", args.short_region_max),
        ("short_region_tolerance_bp", args.short_region_tolerance),
        ("region_truth_coverage_threshold", args.region_overlap_threshold),
        ("tandem_junction_tolerance_bp", 5),
        ("prediction_merging", "disabled"),
        ("overall_matching", "location_only;one_to_one;inversion_second_boundary_exception"),
        ("type_evaluation", "recall_by_original_truth_type;prediction_final_type_ignored"),
        ("zero_denominator_metrics", 0),
    ]
    inversion_status = [truth_detection_status(i, truth, overall["truth_matches"],
                                               predictions, args.breakpoint_tolerance)
                        for i, truth in enumerate(truths) if truth.geometry == "two_breakpoint"]
    inv_any = sum(status[0] for status in inversion_status)
    inv_both = sum(status[1] and status[2] for status in inversion_status)
    summary_rows += [
        ("inversion_truth_events", len(inversion_status)),
        ("inversion_any_boundary_detected", inv_any),
        ("inversion_both_boundaries_detected", inv_both),
        ("inversion_any_boundary_recall", f"{safe_div(inv_any, len(inversion_status)):.6f}"),
        ("inversion_both_boundaries_recall", f"{safe_div(inv_both, len(inversion_status)):.6f}"),
    ]

    recall_rows = []
    for category in TRUTH_TYPES:
        indices = [i for i, t in enumerate(truths) if t.event_type == category]
        detected = sum(i in overall["truth_matches"] for i in indices)
        recall_rows.append([category, len(indices), detected, len(indices)-detected,
                            f"{safe_div(detected, len(indices)):.6f}"])
    matches = match_report_rows(truths, predictions, overall, args)

    fp_rows = []
    for pi, pred in enumerate(predictions):
        if pi in overall["pred_to_truth"]:
            continue
        eligible = [truths[ti].event_id for ti, pis in overall["adjacency"].items() if pi in pis]
        fp_rows.append([pred.pred_id, prediction_locus(pred), pred.contig, pred.start, pred.end,
                        pred.label, pred.final_type,
                        "MATCHING_COMPETITION" if eligible else "NO_ELIGIBLE_TRUTH",
                        ",".join(eligible) or "."])
    fn_rows = []
    for ti, truth in enumerate(truths):
        if ti in overall["truth_matches"]:
            continue
        eligible = [predictions[pi].pred_id for pi in overall["adjacency"][ti]]
        fn_rows.append([truth.event_id, truth.assembly_locus, truth.reference_locus,
                        truth.event_type, truth.subtype, truth.geometry,
                        truth.contig, truth.start, truth.end, truth.event_length, truth.length_bin,
                        "MATCHING_COMPETITION" if eligible else "NO_ELIGIBLE_PREDICTION",
                        ",".join(eligible) or "."])

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / "summary.tsv", ["metric", "value"], summary_rows)
    write_tsv(out / "recall_by_type.tsv", ["truth_type", "truth_events", "detected_truth_events",
                                          "false_negative_events", "recall"], recall_rows)
    write_tsv(out / "matches.tsv", ["prediction_id", "prediction_locus", "source_type",
              "prediction_final_type", "truth_event_id", "truth_locus", "truth_type", "truth_subtype",
              "match_rule", "assignment_stage", "distance_bp", "overlap_bp",
              "truth_coverage"], matches)
    write_tsv(out / "false_positive_predictions.tsv", ["prediction_id", "assembly_locus", "contig",
              "start", "end", "source_type", "final_type", "reason", "eligible_truth_ids"], fp_rows)
    write_tsv(out / "false_negative_events.tsv", ["event_id", "assembly_locus", "reference_locus",
              "truth_type", "subtype", "geometry", "contig", "start", "end",
              "event_length", "length_bin", "reason", "eligible_prediction_ids"], fn_rows)

    print("Overall detection")
    print(f"Truth events: {metrics[0]}; predictions: {metrics[1]}")
    print(f"Matched predictions: {metrics[2]}; detected truth events: {metrics[3]}; FP: {metrics[4]}; FN: {metrics[5]}")
    print(f"Precision: {metrics[6]:.2%}; Recall: {metrics[7]:.2%}; F1: {metrics[8]:.2%}")
    print("\nRecall by injected truth type")
    print(f"{'Type':<18} {'Detected/Truth':>15} {'Recall':>10}")
    for category, total, detected, missed, recall in recall_rows:
        print(f"{category:<18} {str(detected)+'/'+str(total):>15} {float(recall):>10.2%}")
    # Remove the superseded four-class report so it cannot be mistaken for the
    # current truth-type detection evaluation when reusing an output directory.
    obsolete = out / "classification_metrics.tsv"
    if obsolete.exists():
        obsolete.unlink()
    print(f"\nReports: {out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--no-plot", action="store_true", help="Skip the combined metrics and recall figure")
    parser.add_argument("--truth", default="data/misassembly_truth.tsv")
    parser.add_argument("--pred", default="ravel_output/ravel_output.misassembly.bed")
    parser.add_argument("--segment-map", default="data/assembly_segment_map.tsv",
                        help="Required to validate the original copies of tandem duplications")
    parser.add_argument("--outdir", default="02_evaluation/results")
    parser.add_argument("--breakpoint-tolerance", type=int, default=5000)
    parser.add_argument("--short-region-max", type=int, default=1000)
    parser.add_argument("--short-region-tolerance", type=int, default=1000)
    parser.add_argument("--region-overlap-threshold", type=float, default=0.40)
    args = parser.parse_args()
    if min(args.breakpoint_tolerance, args.short_region_max, args.short_region_tolerance) < 0:
        parser.error("Distance/length thresholds must be non-negative")
    if not 0 < args.region_overlap_threshold <= 1:
        parser.error("--region-overlap-threshold must be in (0, 1]")
    limit = sys.maxsize
    while True:
        try:
            csv.field_size_limit(limit)
            break
        except OverflowError:
            limit //= 10
    try:
        run_evaluation(args)
        if not args.no_plot:
            try:
                from eval_fig import plot_recall
                figure = plot_recall(Path(args.outdir) / "recall_by_type.tsv",
                                     Path(args.outdir) / "evaluation_metrics.png")
                print(f"Evaluation figure: {figure}")
            except ModuleNotFoundError as error:
                if not error.name or not error.name.startswith(("matplotlib", "numpy")):
                    raise
                print("Plot skipped: install matplotlib with 'python3 -m pip install matplotlib'. "
                      "TSV evaluation reports are complete.", file=sys.stderr)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
