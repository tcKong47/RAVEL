#!/usr/bin/env python3
"""Simulate structural misassemblies in unique and homologous-repeat regions.

All coordinates are 0-based and half-open. The script uses only the Python
standard library and writes one corrupted assembly, one truth TSV, and one
assembly-to-reference segment map.
"""

from __future__ import annotations

import argparse
import bisect
import gzip
import os
import random
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator, TextIO


SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_REFERENCE = SCRIPT_DIR / "chr17.30Mb.fa"
DEFAULT_UNIQUE_BED = SCRIPT_DIR / "chr17.30Mb.unique.bed"
DEFAULT_CENSAT_BED = SCRIPT_DIR / "chr17.30Mb.censat.bed"
DEFAULT_HOMOLOGOUS_TSV = SCRIPT_DIR / "chr17.30Mb.homologous.tsv"
DEFAULT_OUTPUT_FASTA = SCRIPT_DIR / "simulated_assembly.fa"
DEFAULT_TRUTH_TSV = SCRIPT_DIR / "misassembly_truth.tsv"
DEFAULT_SEGMENT_MAP_TSV = SCRIPT_DIR / "assembly_segment_map.tsv"

INDEL_BINS = (
    (50, 1_000, "50bp-1kb"),
    (1_001, 10_000, "1-10kb"),
    (10_001, 50_000, "10-50kb"),
    (50_001, 100_000, "50-100kb"),
)
INVERSION_BINS = (
    (1_000, 10_000, "1-10kb"),
    (10_001, 50_000, "10-50kb"),
    (50_001, 200_000, "50-200kb"),
    (200_001, 500_000, "200-500kb"),
)
SMALL_COLLAPSE_BINS = ((1_000, 10_000, "1-10kb"),)
LARGE_COLLAPSE_BINS = (
    (10_001, 50_000, "10-50kb"),
    (50_001, 100_000, "50-100kb"),
)
SMALL_DUPLICATION_BINS = ((1_000, 10_000, "1-10kb"),)
LARGE_DUPLICATION_BINS = (
    (10_001, 50_000, "10-50kb"),
    (50_001, 100_000, "50-100kb"),
)
# The demo uses its 50-100 kb SD pair for the single large duplication.
LARGE_DUPLICATION_BIN_PATTERN = (1,)
FALSE_DUPLICATION_BINS = (
    (1_000, 10_000, "1-10kb"),
    (10_001, 50_000, "10-50kb"),
    (50_001, 100_000, "50-100kb"),
)
CENSAT_EVENT_BINS = (
    (10_000, 50_000, "10-50kb"),
    (50_001, 100_000, "50-100kb"),
)
CENSAT_LARGE_SOURCE_THRESHOLD = 100_000
ORIENTATIONS = (("+", "+"), ("+", "-"), ("-", "+"), ("-", "-"))
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass(frozen=True)
class ContigInfo:
    name: str
    source_seq: str
    source_alias: str
    source_start: int
    source_end: int

    @property
    def length(self) -> int:
        return self.source_end - self.source_start


@dataclass(frozen=True)
class HomologousPair:
    chrom_a: str
    start_a: int
    end_a: int
    chrom_b: str
    start_b: int
    end_b: int
    strand_b: str
    length: int
    identity: float
    pair_id: str

    @property
    def span_a(self) -> int:
        return self.end_a - self.start_a

    @property
    def span_b(self) -> int:
        return self.end_b - self.start_b


@dataclass(frozen=True)
class CensatRegion:
    region_id: str
    chrom: str
    start: int
    end: int
    label: str
    source_label: str

    @property
    def is_large_source(self) -> bool:
        return self.end - self.start > CENSAT_LARGE_SOURCE_THRESHOLD


@dataclass
class Event:
    event_id: str
    type: str
    subtype: str
    truth_chr: str
    truth_start: int
    truth_end: int
    event_length: int
    length_bin: str
    partner_chr: str = "."
    partner_start: int | None = None
    junction_group: str = "."
    junction_index: str = "."
    partner_end: int | None = None
    orientation_a: str = "."
    orientation_b: str = "."
    partner_strand: str = "."
    pair_id: str = "."
    pair_identity: float | None = None
    copy_placement: str = "."
    insertion_chr: str = "."
    insertion_pos: int | None = None
    edit_chr: str = "."
    edit_start: int | None = None
    edit_end: int | None = None
    censat_region1: str = "."
    censat_region2: str = "."
    censat_label: str = "."
    censat_source_label1: str = "."
    censat_source_label2: str = "."
    censat_source_class: str = "."
    inserted_sequence: str = ""
    assembly_chr: str = "."
    assembly_start: int | None = None
    assembly_end: int | None = None
    piece_id: int | None = None
    local_start: int | None = None
    local_end: int | None = None

    @property
    def breakpoint1(self) -> str:
        if self.subtype == "FALSE_DUPLICATION":
            return "."
        return f"{self.truth_chr}:{self.truth_start}"

    @property
    def breakpoint2(self) -> str:
        if self.subtype == "FALSE_DUPLICATION":
            return "."
        if self.is_misjoin:
            return f"{self.partner_chr}:{self.partner_start}"
        return f"{self.truth_chr}:{self.truth_end}"

    @property
    def orientation(self) -> str:
        if self.is_misjoin:
            return f"{self.orientation_a}/{self.orientation_b}"
        if self.type == "INVERSION":
            return "reverse_complement"
        if self.type == "DUPLICATION" or self.subtype == "CENSAT_DUPLICATION":
            return "same_as_source"
        return "."

    @property
    def deletes_reference(self) -> bool:
        return (
            self.subtype in {"FRAGMENT_DELETION", "CENSAT_DELETION"}
            or self.type == "COLLAPSE"
        )

    @property
    def is_misjoin(self) -> bool:
        return self.type == "MISJOIN" or self.subtype in {
            "CENSAT_INTER_MISJOIN",
            "CENSAT_INTRA_MISJOIN",
        }

    @property
    def is_tandem_duplication(self) -> bool:
        return self.type == "DUPLICATION" and self.copy_placement == "TANDEM_AFTER_SOURCE"

    @property
    def inserts_reference_copy(self) -> bool:
        return self.is_tandem_duplication or self.subtype == "CENSAT_DUPLICATION"

    @property
    def operation_chr(self) -> str:
        return self.truth_chr if self.edit_chr == "." else self.edit_chr

    @property
    def operation_start(self) -> int:
        return self.truth_start if self.edit_start is None else self.edit_start

    @property
    def operation_end(self) -> int:
        return self.truth_end if self.edit_end is None else self.edit_end

    @property
    def sequence_context(self) -> str:
        repeat_associated = self.type == "COLLAPSE" or self.is_tandem_duplication
        if self.type == "CENSAT":
            context = ["eligible_censat"]
        else:
            context = ["eligible_homologous" if repeat_associated else "eligible_unique"]
        if self.length_bin != ".":
            context.append(f"length_bin={self.length_bin}")
        if self.subtype == "FRAGMENT_INSERTION":
            context.append("synthetic_random_dna")
        if repeat_associated:
            context.append(f"pair_id={self.pair_id}")
            assert self.pair_identity is not None
            context.append(f"identity={self.pair_identity:.8g}")
        if self.copy_placement != ".":
            context.append(f"copy_placement={self.copy_placement}")
        if self.type == "CENSAT":
            context.append(f"censat_region1={self.censat_region1}")
            if self.censat_region2 != ".":
                context.append(f"censat_region2={self.censat_region2}")
        return ";".join(context)

    @property
    def region_context(self) -> str:
        if self.type == "CENSAT":
            return "CENSAT"
        if self.type == "COLLAPSE" or self.is_tandem_duplication:
            return "HOMOLOGOUS"
        return "UNIQUE"


@dataclass(frozen=True)
class Piece:
    piece_id: int
    chrom: str
    start: int
    end: int


@dataclass(frozen=True)
class Segment:
    kind: str
    start: int = 0
    end: int = 0
    strand: str = "+"
    sequence: str = ""
    chrom: str = ""
    source_type: str = "REFERENCE"
    event_id: str = "."

    @property
    def length(self) -> int:
        return len(self.sequence) if self.kind == "literal" else self.end - self.start


@dataclass
class Component:
    name: str
    traversal: list[tuple[int, str, str | None]] = field(default_factory=list)
    length: int = 0


@dataclass(frozen=True)
class FaiEntry:
    length: int
    offset: int
    line_bases: int
    line_width: int


class IndexedFasta:
    def __init__(self, fasta_path: Path) -> None:
        self.path = fasta_path
        self.index_path = Path(str(fasta_path) + ".fai")
        if not self.index_path.is_file():
            raise FileNotFoundError(
                f"FASTA index not found: {self.index_path}. Run 'samtools faidx {fasta_path}' first."
            )
        self.entries: dict[str, FaiEntry] = {}
        with self.index_path.open("rt", encoding="ascii") as handle:
            for line_number, raw_line in enumerate(handle, start=1):
                fields = raw_line.rstrip("\n\r").split("\t")
                if len(fields) < 5:
                    raise ValueError(f"Invalid FASTA index row at {self.index_path}:{line_number}")
                self.entries[fields[0]] = FaiEntry(*(int(value) for value in fields[1:5]))
        self.handle = fasta_path.open("rb")

    def close(self) -> None:
        self.handle.close()

    def fetch(self, name: str, start: int, end: int) -> str:
        if name not in self.entries:
            raise KeyError(f"Sequence {name!r} is absent from {self.index_path}")
        entry = self.entries[name]
        if start < 0 or end < start or end > entry.length:
            raise ValueError(f"FASTA interval out of bounds: {name}:{start}-{end}")
        if start == end:
            return ""

        def byte_position(position: int) -> int:
            return (
                entry.offset
                + (position // entry.line_bases) * entry.line_width
                + position % entry.line_bases
            )

        byte_start = byte_position(start)
        byte_end = byte_position(end)
        self.handle.seek(byte_start)
        raw = self.handle.read(byte_end - byte_start)
        sequence = raw.replace(b"\n", b"").replace(b"\r", b"").decode("ascii").upper()
        if len(sequence) != end - start:
            raise ValueError(
                f"Failed to fetch {name}:{start}-{end}; expected {end-start} bases, "
                f"obtained {len(sequence)}"
            )
        return sequence

    def __enter__(self) -> "IndexedFasta":
        return self

    def __exit__(self, *_: object) -> None:
        self.close()


class WrappedFastaWriter:
    def __init__(self, path: Path, width: int = 80) -> None:
        self.handle = path.open("wt", encoding="ascii")
        self.width = width
        self.carry = ""
        self.total_bases = 0
        self.records = 0

    def start_record(self, name: str) -> None:
        self.finish_record()
        self.handle.write(f">{name}\n")
        self.records += 1

    def write(self, sequence: str) -> None:
        if not sequence:
            return
        self.total_bases += len(sequence)
        cursor = 0
        while cursor < len(sequence):
            chunk = self.carry + sequence[cursor : cursor + 1024 * 1024]
            cursor += 1024 * 1024
            usable = len(chunk) - len(chunk) % self.width
            if usable:
                self.handle.write(
                    "\n".join(
                        chunk[index : index + self.width]
                        for index in range(0, usable, self.width)
                    )
                )
                self.handle.write("\n")
            self.carry = chunk[usable:]

    def finish_record(self) -> None:
        if self.carry:
            self.handle.write(self.carry + "\n")
            self.carry = ""

    def close(self) -> None:
        self.finish_record()
        self.handle.close()

    def __enter__(self) -> "WrappedFastaWriter":
        return self

    def __exit__(self, *_: object) -> None:
        self.close()


class OccupiedRegions:
    def __init__(self) -> None:
        self.regions: dict[str, list[tuple[int, int]]] = defaultdict(list)

    def overlaps(self, chrom: str, start: int, end: int) -> bool:
        regions = self.regions.get(chrom, [])
        position = bisect.bisect_left(regions, (start, -1))
        if position and regions[position - 1][1] > start:
            return True
        return position < len(regions) and regions[position][0] < end

    def add(self, chrom: str, start: int, end: int) -> None:
        if self.overlaps(chrom, start, end):
            raise ValueError(f"Internal error: overlapping reservation {chrom}:{start}-{end}")
        bisect.insort(self.regions[chrom], (start, end))


class PlacementError(ValueError):
    pass


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Inject FRAGMENT_INDEL, MISJOIN, INVERSION, COLLAPSE, "
            "DUPLICATION, and CENSAT events into one assembly."
        )
    )
    parser.add_argument("--reference", type=Path, default=DEFAULT_REFERENCE)
    parser.add_argument("--eligible-unique", type=Path, default=DEFAULT_UNIQUE_BED)
    parser.add_argument("--eligible-censat", type=Path, default=DEFAULT_CENSAT_BED)
    parser.add_argument(
        "--eligible-homologous", type=Path, default=DEFAULT_HOMOLOGOUS_TSV
    )
    parser.add_argument("--output-fasta", type=Path, default=DEFAULT_OUTPUT_FASTA)
    parser.add_argument("--truth-tsv", type=Path, default=DEFAULT_TRUTH_TSV)
    parser.add_argument(
        "--segment-map-tsv", type=Path, default=DEFAULT_SEGMENT_MAP_TSV
    )
    parser.add_argument(
        "--segment-map-only",
        action="store_true",
        help=(
            "Reconstruct only the segment map for an existing FASTA/truth pair; "
            "the regenerated truth must exactly match --truth-tsv"
        ),
    )
    parser.add_argument("--n-insertion", type=int, default=3)
    parser.add_argument("--n-deletion", type=int, default=3)
    parser.add_argument(
        "--n-inter-misjoin",
        type=int,
        default=0,
        help="Number of inter-chromosomal erroneous junctions (must be divisible by 2)",
    )
    parser.add_argument(
        "--n-intra-misjoin",
        type=int,
        default=6,
        help="Number of intra-chromosomal erroneous junctions (must be divisible by 3)",
    )
    parser.add_argument("--n-inversion", type=int, default=4)
    parser.add_argument("--n-small-collapse", type=int, default=1)
    parser.add_argument("--n-large-collapse", type=int, default=1)
    parser.add_argument("--n-small-repeat-expansion", type=int, default=1)
    parser.add_argument("--n-large-repeat-duplication", type=int, default=1)
    parser.add_argument("--n-false-duplication", type=int, default=2)
    parser.add_argument("--n-censat-duplication", type=int, default=3)
    parser.add_argument("--n-censat-deletion", type=int, default=2)
    parser.add_argument(
        "--n-censat-inter-misjoin",
        type=int,
        default=0,
        help="Number of CenSat inter-chromosomal junctions (must be divisible by 2)",
    )
    parser.add_argument(
        "--n-censat-intra-misjoin",
        type=int,
        default=3,
        help="Number of CenSat intra-chromosomal junctions (must be divisible by 3)",
    )
    parser.add_argument(
        "--censat-large-source-fraction",
        type=float,
        default=0.5,
        help=(
            "Fraction of all CenSat truth events assigned to source-label intervals "
            "longer than 100 kb (default: 0.5)"
        ),
    )
    parser.add_argument(
        "--min-repeat-identity",
        "--min-collapse-identity",
        dest="min_repeat_identity",
        type=float,
        default=0.95,
    )
    parser.add_argument("--flank", type=int, default=50_000)
    parser.add_argument("--intra-min-distance", type=int, default=1_000_000)
    parser.add_argument("--seed", type=int, default=20250925)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="ascii")
    return path.open("rt", encoding="ascii")


def read_reference_contigs(path: Path) -> tuple[list[ContigInfo], dict[str, ContigInfo]]:
    """Use FASTA names/lengths; a header locus supplies the annotation alias.

    Example: >NC_060941.1 chr17:1-30000000 CHM13v2.0
    The full input sequence is used, with coordinates relative to that FASTA.
    Without a locus token, annotation files must use the FASTA sequence name.
    """
    contigs: list[ContigInfo] = []
    seen: set[str] = set()
    with IndexedFasta(path) as fasta, path.open("rt", encoding="ascii") as handle:
        for raw_line in handle:
            if not raw_line.startswith(">"):
                continue
            fields = raw_line[1:].strip().split()
            if not fields:
                raise ValueError(f"Empty FASTA header in {path}")
            source = fields[0]
            if source in seen:
                raise ValueError(f"Duplicate FASTA sequence name: {source}")
            seen.add(source)
            entry = fasta.entries.get(source)
            if entry is None or entry.length <= 0:
                raise ValueError(f"Missing or invalid FASTA index entry: {source}")
            alias = source
            locus = re.fullmatch(r"([^:]+):(\d+)-(\d+)", fields[1]) if len(fields) > 1 else None
            if locus:
                alias, start, end = locus.groups()
                if int(start) < 1 or int(end) - int(start) + 1 != entry.length:
                    raise ValueError(f"Header locus length disagrees with FASTA index: {source}")
            contigs.append(ContigInfo(alias, source, alias, 0, entry.length))
        if seen != set(fasta.entries):
            raise ValueError(f"FASTA names disagree with its index: {path}")
    if not contigs:
        raise ValueError(f"No contigs found in {path}")
    by_name = {contig.name: contig for contig in contigs}
    if len(by_name) != len(contigs):
        raise ValueError(f"Duplicate annotation aliases in FASTA headers: {path}")
    return contigs, by_name


def read_unique_bed(
    path: Path, contigs: dict[str, ContigInfo]
) -> dict[str, list[tuple[int, int]]]:
    regions: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with open_text(path) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            stripped = raw_line.strip()
            if not stripped or stripped.startswith(("#", "track", "browser")):
                continue
            fields = stripped.split()
            try:
                chrom = fields[0]
                start = int(fields[1])
                end = int(fields[2])
            except (IndexError, ValueError) as error:
                raise ValueError(f"Invalid BED row at {path}:{line_number}") from error
            if chrom not in contigs:
                raise ValueError(f"Unknown BED contig at {path}:{line_number}: {chrom}")
            if start < 0 or end <= start or end > contigs[chrom].length:
                raise ValueError(f"Out-of-bounds BED row at {path}:{line_number}")
            previous = regions[chrom][-1] if regions[chrom] else None
            if previous and start < previous[1]:
                raise ValueError(f"BED must be sorted and non-overlapping: {path}:{line_number}")
            regions[chrom].append((start, end))
    if not regions:
        raise ValueError(f"No eligible unique regions found in {path}")
    return dict(regions)


def read_censat_bed(
    path: Path, contigs: dict[str, ContigInfo]
) -> list[CensatRegion]:
    regions: list[CensatRegion] = []
    previous_start_by_chrom: dict[str, int] = {}
    with open_text(path) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            stripped = raw_line.strip()
            if not stripped or stripped.startswith(("#", "track", "browser")):
                continue
            fields = stripped.split()
            try:
                chrom = fields[0]
                start = int(fields[1])
                end = int(fields[2])
                label = fields[3]
                source_label = fields[4]
            except (IndexError, ValueError) as error:
                raise ValueError(
                    f"Invalid labeled CenSat BED row at {path}:{line_number}; "
                    "rerun prepare_eligible_regions.py"
                ) from error
            if chrom not in contigs:
                raise ValueError(
                    f"Unknown CenSat BED contig at {path}:{line_number}: {chrom}"
                )
            if start < 0 or end <= start or end > contigs[chrom].length:
                raise ValueError(
                    f"Out-of-bounds CenSat BED row at {path}:{line_number}"
                )
            previous_start = previous_start_by_chrom.get(chrom)
            if previous_start is not None and start < previous_start:
                raise ValueError(
                    f"CenSat BED must be sorted by start: {path}:{line_number}"
                )
            if not label or not source_label:
                raise ValueError(
                    f"Missing CenSat label at {path}:{line_number}"
                )
            previous_start_by_chrom[chrom] = start
            regions.append(
                CensatRegion(
                    f"CENSAT_{len(regions) + 1:06d}",
                    chrom,
                    start,
                    end,
                    label,
                    source_label,
                )
            )
    if not regions:
        raise ValueError(f"No eligible CenSat regions found in {path}")
    return regions


def read_homologous_pairs(
    path: Path, contigs: dict[str, ContigInfo]
) -> list[HomologousPair]:
    pairs: list[HomologousPair] = []
    seen_pair_ids: set[str] = set()
    with open_text(path) as handle:
        header = handle.readline().rstrip("\n\r").split("\t")
        required = {
            "chrA",
            "startA",
            "endA",
            "chrB",
            "startB",
            "endB",
            "strandB",
            "length",
            "identity",
            "pair_id",
        }
        index = {name: position for position, name in enumerate(header)}
        missing = required - index.keys()
        if missing:
            raise ValueError(
                f"Homologous TSV is missing columns: {', '.join(sorted(missing))}"
            )
        for line_number, raw_line in enumerate(handle, start=2):
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n\r").split("\t")
            try:
                pair = HomologousPair(
                    fields[index["chrA"]],
                    int(fields[index["startA"]]),
                    int(fields[index["endA"]]),
                    fields[index["chrB"]],
                    int(fields[index["startB"]]),
                    int(fields[index["endB"]]),
                    fields[index["strandB"]],
                    int(fields[index["length"]]),
                    float(fields[index["identity"]]),
                    fields[index["pair_id"]],
                )
            except (IndexError, ValueError) as error:
                raise ValueError(
                    f"Invalid homologous row at {path}:{line_number}"
                ) from error
            if pair.chrom_a not in contigs or pair.chrom_b not in contigs:
                raise ValueError(
                    f"Unknown homologous contig at {path}:{line_number}: "
                    f"{pair.chrom_a}, {pair.chrom_b}"
                )
            if (
                pair.start_a < 0
                or pair.end_a <= pair.start_a
                or pair.end_a > contigs[pair.chrom_a].length
                or pair.start_b < 0
                or pair.end_b <= pair.start_b
                or pair.end_b > contigs[pair.chrom_b].length
            ):
                raise ValueError(
                    f"Out-of-bounds homologous row at {path}:{line_number}"
                )
            if pair.strand_b not in {"+", "-"}:
                raise ValueError(f"Invalid strandB at {path}:{line_number}")
            if pair.length <= 0 or not 0 <= pair.identity <= 1:
                raise ValueError(
                    f"Invalid length or identity at {path}:{line_number}"
                )
            if not pair.pair_id or pair.pair_id in seen_pair_ids:
                raise ValueError(f"Missing/duplicate pair_id at {path}:{line_number}")
            seen_pair_ids.add(pair.pair_id)
            pairs.append(pair)
    if not pairs:
        raise ValueError(f"No homologous pairs found in {path}")
    return pairs


def balanced_values(count: int, values: tuple[tuple[str, str], ...]) -> list[tuple[str, str]]:
    return [values[index % len(values)] for index in range(count)]


def allocate_censat_large_counts(
    n_duplication: int,
    n_deletion: int,
    n_inter_junctions: int,
    n_intra_junctions: int,
    fraction: float,
) -> tuple[int, int, int, int]:
    """Allocate an exact global event-row quota without splitting operations."""
    inter_operations = n_inter_junctions // 2
    intra_operations = n_intra_junctions // 3
    total_events = (
        n_duplication + n_deletion + n_inter_junctions + n_intra_junctions
    )
    target_total = int(total_events * fraction + 0.5)
    targets = (
        n_duplication * fraction,
        n_deletion * fraction,
        n_inter_junctions * fraction,
        n_intra_junctions * fraction,
    )
    best: tuple[float, tuple[int, int, int, int]] | None = None
    # An exact source_label belongs to one chromosome, so inter-chromosomal
    # operations cannot satisfy the same-source-label requirement.
    for large_inter_operations in (0,):
        large_inter_junctions = large_inter_operations * 2
        for large_intra_operations in range(intra_operations + 1):
            large_intra_junctions = large_intra_operations * 3
            singles = (
                target_total - large_inter_junctions - large_intra_junctions
            )
            minimum_duplication = max(0, singles - n_deletion)
            maximum_duplication = min(n_duplication, singles)
            if minimum_duplication > maximum_duplication:
                continue
            ideal_duplication = n_duplication * fraction
            optimal_duplication = (
                singles + targets[0] - targets[1]
            ) / 2
            candidate_duplications = {
                minimum_duplication,
                maximum_duplication,
                max(
                    minimum_duplication,
                    min(maximum_duplication, int(ideal_duplication)),
                ),
                max(
                    minimum_duplication,
                    min(maximum_duplication, int(ideal_duplication + 0.5)),
                ),
                max(
                    minimum_duplication,
                    min(maximum_duplication, int(optimal_duplication)),
                ),
                max(
                    minimum_duplication,
                    min(maximum_duplication, int(optimal_duplication + 0.5)),
                ),
            }
            for large_duplication in candidate_duplications:
                large_deletion = singles - large_duplication
                values = (
                    large_duplication,
                    large_deletion,
                    large_inter_junctions,
                    large_intra_junctions,
                )
                score = sum(
                    (value - target) ** 2
                    for value, target in zip(values, targets)
                )
                allocation = (
                    large_duplication,
                    large_deletion,
                    large_inter_operations,
                    large_intra_operations,
                )
                candidate = (score, allocation)
                if best is None or candidate < best:
                    best = candidate
    if best is None:
        raise ValueError("Unable to allocate the CenSat large-source event quota")
    return best[1]


def binned_lengths(
    count: int, bins: tuple[tuple[int, int, str], ...], rng: random.Random
) -> list[tuple[int, str]]:
    result = []
    for index in range(count):
        low, high, label = bins[index % len(bins)]
        result.append((rng.randint(low, high), label))
    return result


def candidate_intervals(
    regions: dict[str, list[tuple[int, int]]],
    span: int,
    flank: int,
    allowed_chroms: set[str] | None = None,
) -> list[tuple[str, int, int, int]]:
    candidates = []
    for chrom, intervals in regions.items():
        if allowed_chroms is not None and chrom not in allowed_chroms:
            continue
        for start, end in intervals:
            first = start + flank
            last = end - flank - span
            if last >= first:
                candidates.append((chrom, first, last, last - first + 1))
    return candidates


def weighted_candidate(
    candidates: list[tuple[str, int, int, int]], rng: random.Random
) -> tuple[str, int]:
    total = sum(candidate[3] for candidate in candidates)
    if total <= 0:
        raise PlacementError("No eligible placement remains for the requested event")
    selected = rng.randrange(total)
    for chrom, first, last, weight in candidates:
        if selected < weight:
            return chrom, first + selected
        selected -= weight
    raise AssertionError("Weighted sampling failed")


def sample_location(
    regions: dict[str, list[tuple[int, int]]],
    occupied: OccupiedRegions,
    span: int,
    flank: int,
    rng: random.Random,
    allowed_chroms: set[str] | None = None,
    temporary: Iterable[tuple[str, int, int]] = (),
    max_attempts: int = 100_000,
) -> tuple[str, int, int, int, int]:
    candidates = candidate_intervals(regions, span, flank, allowed_chroms)
    if not candidates:
        raise PlacementError(
            f"No eligible interval can hold span={span:,} with flank={flank:,}"
        )
    temporary_list = list(temporary)
    for _ in range(max_attempts):
        chrom, start = weighted_candidate(candidates, rng)
        end = start + span
        reserve_start = start - flank
        reserve_end = end + flank
        if occupied.overlaps(chrom, reserve_start, reserve_end):
            continue
        if any(
            chrom == temp_chrom and reserve_start < temp_end and temp_start < reserve_end
            for temp_chrom, temp_start, temp_end in temporary_list
        ):
            continue
        return chrom, start, end, reserve_start, reserve_end
    raise PlacementError(
        f"Unable to place span={span:,} after {max_attempts:,} attempts; "
        "reduce event counts/flank or provide more eligible sequence"
    )


def random_dna(length: int, rng: random.Random) -> str:
    return "".join(rng.choices("ACGT", k=length))


def censat_candidate_ranges(
    regions: list[CensatRegion],
    contigs: dict[str, ContigInfo],
    span: int,
    flank: int,
    allowed_chroms: set[str] | None = None,
    required_label: str | None = None,
    required_large_source: bool | None = None,
    required_region_id: str | None = None,
    minimum_region_length: int = 0,
    excluded_region_id: str | None = None,
) -> dict[str, list[tuple[CensatRegion, int, int, int]]]:
    candidates: dict[str, list[tuple[CensatRegion, int, int, int]]] = defaultdict(list)
    for region in regions:
        if allowed_chroms is not None and region.chrom not in allowed_chroms:
            continue
        if required_label is not None and region.label != required_label:
            continue
        if (
            required_large_source is not None
            and region.is_large_source != required_large_source
        ):
            continue
        if required_region_id is not None and region.region_id != required_region_id:
            continue
        if region.end - region.start < minimum_region_length:
            continue
        if region.region_id == excluded_region_id:
            continue
        first = max(region.start, flank)
        region_last = region.end - span if span else region.end - 1
        last = min(region_last, contigs[region.chrom].length - flank - span)
        if last >= first:
            candidates[region.chrom].append(
                (region, first, last, last - first + 1)
            )
    return dict(candidates)


def sample_censat_location(
    regions: list[CensatRegion],
    contigs: dict[str, ContigInfo],
    occupied: OccupiedRegions,
    span: int,
    flank: int,
    rng: random.Random,
    allowed_chroms: set[str] | None = None,
    required_label: str | None = None,
    required_large_source: bool | None = None,
    required_region_id: str | None = None,
    minimum_region_length: int = 0,
    excluded_region_id: str | None = None,
    temporary: Iterable[tuple[str, int, int]] = (),
    max_attempts: int = 100_000,
) -> tuple[CensatRegion, int, int, int, int]:
    candidates = censat_candidate_ranges(
        regions,
        contigs,
        span,
        flank,
        allowed_chroms,
        required_label,
        required_large_source,
        required_region_id,
        minimum_region_length,
        excluded_region_id,
    )
    if not candidates:
        raise PlacementError(
            f"No eligible CenSat interval can hold span={span:,} with flank={flank:,}"
        )
    temporary_list = list(temporary)
    chroms = sorted(candidates)
    for _ in range(max_attempts):
        chrom = rng.choice(chroms)
        chrom_candidates = candidates[chrom]
        total = sum(candidate[3] for candidate in chrom_candidates)
        selected = rng.randrange(total)
        for region, first, last, weight in chrom_candidates:
            if selected < weight:
                start = first + selected
                break
            selected -= weight
        else:
            raise AssertionError("CenSat weighted sampling failed")
        end = start + span
        reserve_start = start - flank
        reserve_end = end + flank
        if occupied.overlaps(chrom, reserve_start, reserve_end):
            continue
        if any(
            chrom == temp_chrom and reserve_start < temp_end and temp_start < reserve_end
            for temp_chrom, temp_start, temp_end in temporary_list
        ):
            continue
        return region, start, end, reserve_start, reserve_end
    raise PlacementError(
        f"Unable to place CenSat span={span:,} after {max_attempts:,} attempts"
    )


def make_censat_duplication_events(
    occupied: OccupiedRegions,
    regions: list[CensatRegion],
    contigs: dict[str, ContigInfo],
    flank: int,
    rng: random.Random,
    count: int,
    large_count: int,
) -> list[Event]:
    if not 0 <= large_count <= count:
        raise ValueError("Invalid large-source CENSAT_DUPLICATION count")
    specs = []
    for index, (length, label) in enumerate(
        binned_lengths(count, CENSAT_EVENT_BINS, rng), start=1
    ):
        specs.append((index, length, label))

    events: list[Event] = []
    ordered_specs = sorted(specs, key=lambda spec: spec[1], reverse=True)
    for rank, (index, length, label) in enumerate(ordered_specs):
        is_large_source = rank < large_count
        for _ in range(10_000):
            source_region, source_start, source_end, source_reserve_start, source_reserve_end = (
                sample_censat_location(
                    regions,
                    contigs,
                    occupied,
                    length,
                    flank,
                    rng,
                    required_large_source=is_large_source,
                    minimum_region_length=(
                        length + flank + 1 if is_large_source else 0
                    ),
                )
            )
            try:
                target_region, target_start, _, target_reserve_start, target_reserve_end = (
                    sample_censat_location(
                        regions,
                        contigs,
                        occupied,
                        0,
                        flank,
                        rng,
                        required_label=source_region.label,
                        required_large_source=is_large_source,
                        required_region_id=(
                            source_region.region_id if is_large_source else None
                        ),
                        excluded_region_id=(
                            None if is_large_source else source_region.region_id
                        ),
                        temporary=(
                            (
                                source_region.chrom,
                                source_reserve_start,
                                source_reserve_end,
                            ),
                        ),
                        max_attempts=2_000,
                    )
                )
            except PlacementError:
                continue
            break
        else:
            raise PlacementError(
                "Unable to place CENSAT_DUPLICATION donor/target under "
                "the source-label constraints"
            )
        occupied.add(source_region.chrom, source_reserve_start, source_reserve_end)
        occupied.add(target_region.chrom, target_reserve_start, target_reserve_end)
        events.append(
            Event(
                f"CENSAT_DUP_{index:04d}",
                "CENSAT",
                "CENSAT_DUPLICATION",
                source_region.chrom,
                source_start,
                source_end,
                length,
                label,
                copy_placement="CENSAT_TO_CENSAT",
                insertion_chr=target_region.chrom,
                insertion_pos=target_start,
                edit_chr=target_region.chrom,
                edit_start=target_start,
                edit_end=target_start,
                censat_region1=source_region.region_id,
                censat_region2=target_region.region_id,
                censat_label=source_region.label,
                censat_source_label1=source_region.source_label,
                censat_source_label2=target_region.source_label,
                censat_source_class=(
                    "GT_100KB" if is_large_source else "LE_100KB"
                ),
            )
        )
    return sorted(events, key=lambda event: event.event_id)


def make_censat_deletion_events(
    occupied: OccupiedRegions,
    regions: list[CensatRegion],
    contigs: dict[str, ContigInfo],
    flank: int,
    rng: random.Random,
    count: int,
    large_count: int,
) -> list[Event]:
    if not 0 <= large_count <= count:
        raise ValueError("Invalid large-source CENSAT_DELETION count")
    specs = []
    for index, (length, label) in enumerate(
        binned_lengths(count, CENSAT_EVENT_BINS, rng), start=1
    ):
        specs.append((index, length, label))

    events: list[Event] = []
    ordered_specs = sorted(specs, key=lambda spec: spec[1], reverse=True)
    for rank, (index, length, label) in enumerate(ordered_specs):
        is_large_source = rank < large_count
        region, start, end, reserve_start, reserve_end = sample_censat_location(
            regions,
            contigs,
            occupied,
            length,
            flank,
            rng,
            required_large_source=is_large_source,
        )
        occupied.add(region.chrom, reserve_start, reserve_end)
        events.append(
            Event(
                f"CENSAT_DEL_{index:04d}",
                "CENSAT",
                "CENSAT_DELETION",
                region.chrom,
                start,
                end,
                length,
                label,
                censat_region1=region.region_id,
                censat_label=region.label,
                censat_source_label1=region.source_label,
                censat_source_class=(
                    "GT_100KB" if is_large_source else "LE_100KB"
                ),
            )
        )
    return sorted(events, key=lambda event: event.event_id)


def make_censat_misjoin_events(
    occupied: OccupiedRegions,
    regions: list[CensatRegion],
    contigs: dict[str, ContigInfo],
    flank: int,
    intra_min_distance: int,
    rng: random.Random,
    n_inter: int,
    n_intra: int,
    n_large_inter_operations: int,
    n_large_intra_operations: int,
) -> list[Event]:
    if n_inter % 2:
        raise ValueError("CenSat inter-misjoin junction count must be divisible by 2")
    if n_intra % 3:
        raise ValueError("CenSat intra-misjoin junction count must be divisible by 3")
    if not 0 <= n_large_inter_operations <= n_inter // 2:
        raise ValueError("Invalid large-source CENSAT_INTER_MISJOIN operation count")
    if not 0 <= n_large_intra_operations <= n_intra // 3:
        raise ValueError("Invalid large-source CENSAT_INTRA_MISJOIN operation count")

    events: list[Event] = []
    all_chroms = {region.chrom for region in regions}

    def sample_inter_pair(
        is_large_source: bool,
    ) -> tuple[CensatRegion, int, CensatRegion, int]:
        for _ in range(100_000):
            region_a, point_a, _, reserve_a_start, reserve_a_end = (
                sample_censat_location(
                    regions,
                    contigs,
                    occupied,
                    0,
                    flank,
                    rng,
                    required_large_source=is_large_source,
                )
            )
            allowed_b = {
                chrom
                for chrom in all_chroms
                if contigs[chrom].source_alias
                != contigs[region_a.chrom].source_alias
            }
            try:
                region_b, point_b, _, reserve_b_start, reserve_b_end = (
                    sample_censat_location(
                        regions,
                        contigs,
                        occupied,
                        0,
                        flank,
                        rng,
                        allowed_chroms=allowed_b,
                        required_label=region_a.label,
                        required_large_source=is_large_source,
                        temporary=(
                            (region_a.chrom, reserve_a_start, reserve_a_end),
                        ),
                    )
                )
            except PlacementError:
                continue
            occupied.add(region_a.chrom, reserve_a_start, reserve_a_end)
            occupied.add(region_b.chrom, reserve_b_start, reserve_b_end)
            return region_a, point_a, region_b, point_b
        raise PlacementError("Unable to place a balanced CENSAT_INTER_MISJOIN")

    def sample_intra_triplet(
        is_large_source: bool,
    ) -> list[tuple[CensatRegion, int]]:
        for _ in range(100_000):
            sampled: list[tuple[CensatRegion, int, int, int]] = []
            temporary: list[tuple[str, int, int]] = []
            allowed_chroms: set[str] | None = None
            required_label: str | None = None
            required_region_id: str | None = None
            try:
                for _ in range(3):
                    region, point, _, reserve_start, reserve_end = (
                        sample_censat_location(
                            regions,
                            contigs,
                            occupied,
                            0,
                            flank,
                            rng,
                            allowed_chroms=allowed_chroms,
                            required_label=required_label,
                            required_large_source=is_large_source,
                            required_region_id=required_region_id,
                            minimum_region_length=(
                                2 * intra_min_distance + 1
                                if is_large_source
                                else 0
                            ),
                            temporary=temporary,
                        )
                    )
                    if allowed_chroms is None:
                        allowed_chroms = {region.chrom}
                        required_label = region.label
                        if is_large_source:
                            required_region_id = region.region_id
                    sampled.append((region, point, reserve_start, reserve_end))
                    temporary.append((region.chrom, reserve_start, reserve_end))
            except PlacementError:
                continue

            sampled.sort(key=lambda item: item[1])
            if any(
                right[1] - left[1] < intra_min_distance
                for left, right in zip(sampled, sampled[1:])
            ):
                continue
            for region, _, reserve_start, reserve_end in sampled:
                occupied.add(region.chrom, reserve_start, reserve_end)
            return [(region, point) for region, point, _, _ in sampled]
        raise PlacementError("Unable to place a balanced CENSAT_INTRA_MISJOIN")

    inter_orientations = balanced_values(n_inter // 2, ORIENTATIONS)
    rng.shuffle(inter_orientations)
    inter_large_flags = [True] * n_large_inter_operations + [False] * (
        n_inter // 2 - n_large_inter_operations
    )
    rng.shuffle(inter_large_flags)
    for operation_index, ((orientation_a, orientation_b), is_large_source) in enumerate(
        zip(inter_orientations, inter_large_flags), start=1
    ):
        region_a, point_a, region_b, point_b = sample_inter_pair(is_large_source)
        group = f"CENSAT_MJ_INTER_OP_{operation_index:04d}"
        event_index = (operation_index - 1) * 2
        events.extend(
            [
                Event(
                    f"CENSAT_MJ_INTER_{event_index + 1:04d}",
                    "CENSAT",
                    "CENSAT_INTER_MISJOIN",
                    region_a.chrom,
                    point_a,
                    point_a,
                    0,
                    ".",
                    partner_chr=region_b.chrom,
                    partner_start=point_b,
                    partner_end=point_b,
                    junction_group=group,
                    junction_index="1",
                    orientation_a=orientation_a,
                    orientation_b=orientation_b,
                    censat_region1=region_a.region_id,
                    censat_region2=region_b.region_id,
                    censat_label=region_a.label,
                    censat_source_label1=region_a.source_label,
                    censat_source_label2=region_b.source_label,
                    censat_source_class=(
                        "GT_100KB" if is_large_source else "LE_100KB"
                    ),
                ),
                Event(
                    f"CENSAT_MJ_INTER_{event_index + 2:04d}",
                    "CENSAT",
                    "CENSAT_INTER_MISJOIN",
                    region_b.chrom,
                    point_b,
                    point_b,
                    0,
                    ".",
                    partner_chr=region_a.chrom,
                    partner_start=point_a,
                    partner_end=point_a,
                    junction_group=group,
                    junction_index="2",
                    orientation_a=orientation_b,
                    orientation_b=orientation_a,
                    censat_region1=region_b.region_id,
                    censat_region2=region_a.region_id,
                    censat_label=region_b.label,
                    censat_source_label1=region_b.source_label,
                    censat_source_label2=region_a.source_label,
                    censat_source_class=(
                        "GT_100KB" if is_large_source else "LE_100KB"
                    ),
                ),
            ]
        )

    intra_large_flags = [True] * n_large_intra_operations + [False] * (
        n_intra // 3 - n_large_intra_operations
    )
    rng.shuffle(intra_large_flags)
    for operation_index, is_large_source in enumerate(
        intra_large_flags, start=1
    ):
        (region_p, point_p), (region_q, point_q), (region_r, point_r) = (
            sample_intra_triplet(is_large_source)
        )
        group = f"CENSAT_MJ_INTRA_OP_{operation_index:04d}"
        event_index = (operation_index - 1) * 3
        junctions = (
            (point_p, region_p, point_q, region_q),
            (point_r, region_r, point_p, region_p),
            (point_q, region_q, point_r, region_r),
        )
        for junction_offset, (
            point_a,
            region_a,
            point_b,
            region_b,
        ) in enumerate(junctions, start=1):
            events.append(
                Event(
                    f"CENSAT_MJ_INTRA_{event_index + junction_offset:04d}",
                    "CENSAT",
                    "CENSAT_INTRA_MISJOIN",
                    region_a.chrom,
                    point_a,
                    point_a,
                    0,
                    ".",
                    partner_chr=region_b.chrom,
                    partner_start=point_b,
                    partner_end=point_b,
                    junction_group=group,
                    junction_index=str(junction_offset),
                    orientation_a="+",
                    orientation_b="+",
                    censat_region1=region_a.region_id,
                    censat_region2=region_b.region_id,
                    censat_label=region_a.label,
                    censat_source_label1=region_a.source_label,
                    censat_source_label2=region_b.source_label,
                    censat_source_class=(
                        "GT_100KB" if is_large_source else "LE_100KB"
                    ),
                )
            )
    return events


def homologous_pair_candidates(
    occupied: OccupiedRegions,
    pairs: list[HomologousPair],
    contigs: dict[str, ContigInfo],
    flank: int,
    min_identity: float,
    low: int,
    high: int,
) -> list[
    tuple[HomologousPair, tuple[str, int, int], tuple[str, int, int]]
]:
    candidates = []
    for pair in pairs:
        if pair.identity < min_identity:
            continue
        if not (
            low <= pair.length <= high
            and low <= pair.span_a <= high
            and low <= pair.span_b <= high
        ):
            continue
        if (
            pair.start_a < flank
            or pair.end_a + flank > contigs[pair.chrom_a].length
            or pair.start_b < flank
            or pair.end_b + flank > contigs[pair.chrom_b].length
        ):
            continue
        reserve_a = (pair.chrom_a, pair.start_a - flank, pair.end_a + flank)
        reserve_b = (pair.chrom_b, pair.start_b - flank, pair.end_b + flank)
        if (
            reserve_a[0] == reserve_b[0]
            and reserve_a[1] < reserve_b[2]
            and reserve_b[1] < reserve_a[2]
        ):
            continue
        if occupied.overlaps(*reserve_a) or occupied.overlaps(*reserve_b):
            continue
        candidates.append((pair, reserve_a, reserve_b))
    return candidates


def make_collapse_events(
    occupied: OccupiedRegions,
    pairs: list[HomologousPair],
    contigs: dict[str, ContigInfo],
    flank: int,
    min_identity: float,
    rng: random.Random,
    n_small: int,
    n_large: int,
) -> list[Event]:
    specs: list[tuple[int, str, str, int, int, str]] = []
    for index in range(1, n_small + 1):
        low, high, label = SMALL_COLLAPSE_BINS[0]
        specs.append(
            (index, "SMALL_REPEAT_COLLAPSE", "COL_SMALL", low, high, label)
        )
    for index in range(1, n_large + 1):
        low, high, label = LARGE_COLLAPSE_BINS[
            (index - 1) % len(LARGE_COLLAPSE_BINS)
        ]
        specs.append(
            (
                index,
                "LARGE_FRAGMENT_REPEAT_COLLAPSE",
                "COL_LARGE",
                low,
                high,
                label,
            )
        )

    # The largest bins are the most constrained, so place them first.
    specs.sort(key=lambda spec: spec[4], reverse=True)
    events: list[Event] = []
    for index, subtype, prefix, low, high, label in specs:
        candidates = homologous_pair_candidates(
            occupied, pairs, contigs, flank, min_identity, low, high
        )
        if not candidates:
            raise PlacementError(
                f"Unable to place {subtype} event {index}: no unused {label} "
                f"homologous pair satisfies identity/flank constraints"
            )
        pair, reserve_a, reserve_b = rng.choice(candidates)
        delete_a = bool(rng.getrandbits(1))
        if delete_a:
            truth_chr, truth_start, truth_end = (
                pair.chrom_a,
                pair.start_a,
                pair.end_a,
            )
            partner_chr, partner_start, partner_end = (
                pair.chrom_b,
                pair.start_b,
                pair.end_b,
            )
        else:
            truth_chr, truth_start, truth_end = (
                pair.chrom_b,
                pair.start_b,
                pair.end_b,
            )
            partner_chr, partner_start, partner_end = (
                pair.chrom_a,
                pair.start_a,
                pair.end_a,
            )
        occupied.add(*reserve_a)
        occupied.add(*reserve_b)
        events.append(
            Event(
                f"{prefix}_{index:04d}",
                "COLLAPSE",
                subtype,
                truth_chr,
                truth_start,
                truth_end,
                truth_end - truth_start,
                label,
                partner_chr=partner_chr,
                partner_start=partner_start,
                partner_end=partner_end,
                partner_strand=pair.strand_b,
                pair_id=pair.pair_id,
                pair_identity=pair.identity,
            )
        )
    return sorted(events, key=lambda event: event.event_id)


def make_repeat_duplication_events(
    occupied: OccupiedRegions,
    pairs: list[HomologousPair],
    contigs: dict[str, ContigInfo],
    flank: int,
    min_identity: float,
    rng: random.Random,
    n_small: int,
    n_large: int,
) -> list[Event]:
    specs: list[tuple[int, str, str, int, int, str]] = []
    for index in range(1, n_small + 1):
        low, high, label = SMALL_DUPLICATION_BINS[0]
        specs.append(
            (index, "SMALL_REPEAT_EXPANSION", "DUP_SMALL", low, high, label)
        )
    for index in range(1, n_large + 1):
        bin_index = LARGE_DUPLICATION_BIN_PATTERN[
            (index - 1) % len(LARGE_DUPLICATION_BIN_PATTERN)
        ]
        low, high, label = LARGE_DUPLICATION_BINS[bin_index]
        specs.append(
            (
                index,
                "LARGE_FRAGMENT_REPEAT_DUPLICATION",
                "DUP_LARGE",
                low,
                high,
                label,
            )
        )

    specs.sort(key=lambda spec: spec[4], reverse=True)
    events: list[Event] = []
    for index, subtype, prefix, low, high, label in specs:
        candidates = homologous_pair_candidates(
            occupied, pairs, contigs, flank, min_identity, low, high
        )
        if not candidates:
            raise PlacementError(
                f"Unable to place {subtype} event {index}: no unused {label} "
                f"homologous pair satisfies identity/flank constraints"
            )
        pair, reserve_a, reserve_b = rng.choice(candidates)
        source_a = bool(rng.getrandbits(1))
        if source_a:
            truth_chr, truth_start, truth_end = (
                pair.chrom_a,
                pair.start_a,
                pair.end_a,
            )
            partner_chr, partner_start, partner_end = (
                pair.chrom_b,
                pair.start_b,
                pair.end_b,
            )
        else:
            truth_chr, truth_start, truth_end = (
                pair.chrom_b,
                pair.start_b,
                pair.end_b,
            )
            partner_chr, partner_start, partner_end = (
                pair.chrom_a,
                pair.start_a,
                pair.end_a,
            )
        occupied.add(*reserve_a)
        occupied.add(*reserve_b)
        events.append(
            Event(
                f"{prefix}_{index:04d}",
                "DUPLICATION",
                subtype,
                truth_chr,
                truth_start,
                truth_end,
                truth_end - truth_start,
                label,
                partner_chr=partner_chr,
                partner_start=partner_start,
                partner_end=partner_end,
                partner_strand=pair.strand_b,
                pair_id=pair.pair_id,
                pair_identity=pair.identity,
                copy_placement="TANDEM_AFTER_SOURCE",
                insertion_chr=truth_chr,
                insertion_pos=truth_end,
                edit_start=truth_end,
                edit_end=truth_end,
            )
        )
    return sorted(events, key=lambda event: event.event_id)


def make_false_duplication_events(
    occupied: OccupiedRegions,
    regions: dict[str, list[tuple[int, int]]],
    flank: int,
    rng: random.Random,
    count: int,
) -> list[Event]:
    specs = []
    for index, (length, label) in enumerate(
        binned_lengths(count, FALSE_DUPLICATION_BINS, rng), start=1
    ):
        specs.append((index, length, label))

    events: list[Event] = []
    for index, length, label in sorted(specs, key=lambda spec: spec[1], reverse=True):
        chrom, start, end, reserve_start, reserve_end = sample_location(
            regions, occupied, length, flank, rng
        )
        occupied.add(chrom, reserve_start, reserve_end)
        assembly_chr = f"dupcontig_FALSE_DUP_{index:04d}"
        events.append(
            Event(
                f"FALSE_DUP_{index:04d}",
                "DUPLICATION",
                "FALSE_DUPLICATION",
                chrom,
                start,
                end,
                length,
                label,
                copy_placement="SYNTHETIC_CONTIG",
                insertion_chr=assembly_chr,
                insertion_pos=0,
                assembly_chr=assembly_chr,
                assembly_start=0,
                assembly_end=length,
            )
        )
    return sorted(events, key=lambda event: event.event_id)


def make_local_events(
    occupied: OccupiedRegions,
    regions: dict[str, list[tuple[int, int]]],
    flank: int,
    rng: random.Random,
    n_insertion: int,
    n_deletion: int,
    n_inversion: int,
) -> list[Event]:
    event_specs: list[tuple[Event, int]] = []
    for index, (length, label) in enumerate(
        binned_lengths(n_insertion, INDEL_BINS, rng), start=1
    ):
        event_specs.append(
            (
                Event(
                    f"FI_INS_{index:04d}",
                    "FRAGMENT_INDEL",
                    "FRAGMENT_INSERTION",
                    "",
                    0,
                    0,
                    length,
                    label,
                    inserted_sequence=random_dna(length, rng),
                ),
                0,
            )
        )
    for index, (length, label) in enumerate(
        binned_lengths(n_deletion, INDEL_BINS, rng), start=1
    ):
        event_specs.append(
            (
                Event(
                    f"FI_DEL_{index:04d}",
                    "FRAGMENT_INDEL",
                    "FRAGMENT_DELETION",
                    "",
                    0,
                    0,
                    length,
                    label,
                ),
                length,
            )
        )
    for index, (length, label) in enumerate(
        binned_lengths(n_inversion, INVERSION_BINS, rng), start=1
    ):
        event_specs.append(
            (
                Event(
                    f"INV_{index:04d}",
                    "INVERSION",
                    "INVERSION",
                    "",
                    0,
                    0,
                    length,
                    label,
                ),
                length,
            )
        )

    # Place the longest events first because they have the fewest valid positions.
    for event, truth_span in sorted(event_specs, key=lambda item: item[1], reverse=True):
        chrom, start, end, reserve_start, reserve_end = sample_location(
            regions, occupied, truth_span, flank, rng
        )
        event.truth_chr = chrom
        event.truth_start = start
        event.truth_end = end
        occupied.add(chrom, reserve_start, reserve_end)
    return [event for event, _ in event_specs]


def make_misjoin_events(
    occupied: OccupiedRegions,
    regions: dict[str, list[tuple[int, int]]],
    contigs: dict[str, ContigInfo],
    flank: int,
    intra_min_distance: int,
    rng: random.Random,
    n_inter: int,
    n_intra: int,
) -> list[Event]:
    if n_inter % 2:
        raise ValueError("Inter-misjoin junction count must be divisible by 2")
    if n_intra % 3:
        raise ValueError("Intra-misjoin junction count must be divisible by 3")

    events: list[Event] = []
    all_chroms = set(regions)

    def sample_inter_pair() -> tuple[str, int, str, int]:
        for _ in range(100_000):
            chrom_a, point_a, _, reserve_a_start, reserve_a_end = sample_location(
                regions, occupied, 0, flank, rng
            )
            allowed_b = {
                chrom
                for chrom in all_chroms
                if contigs[chrom].source_alias != contigs[chrom_a].source_alias
            }
            try:
                chrom_b, point_b, _, reserve_b_start, reserve_b_end = sample_location(
                    regions,
                    occupied,
                    0,
                    flank,
                    rng,
                    allowed_chroms=allowed_b,
                    temporary=((chrom_a, reserve_a_start, reserve_a_end),),
                )
            except PlacementError:
                continue
            occupied.add(chrom_a, reserve_a_start, reserve_a_end)
            occupied.add(chrom_b, reserve_b_start, reserve_b_end)
            return chrom_a, point_a, chrom_b, point_b
        raise PlacementError("Unable to place a balanced INTER_CHROMOSOMAL event")

    def sample_intra_triplet() -> tuple[str, int, int, int]:
        for _ in range(100_000):
            sampled: list[tuple[str, int, int, int]] = []
            temporary: list[tuple[str, int, int]] = []
            allowed_chroms: set[str] | None = None
            try:
                for _ in range(3):
                    chrom, point, _, reserve_start, reserve_end = sample_location(
                        regions,
                        occupied,
                        0,
                        flank,
                        rng,
                        allowed_chroms=allowed_chroms,
                        temporary=temporary,
                    )
                    if allowed_chroms is None:
                        allowed_chroms = {chrom}
                    sampled.append((chrom, point, reserve_start, reserve_end))
                    temporary.append((chrom, reserve_start, reserve_end))
            except PlacementError:
                continue

            sampled.sort(key=lambda item: item[1])
            if any(
                right[1] - left[1] < intra_min_distance
                for left, right in zip(sampled, sampled[1:])
            ):
                continue
            for chrom, _, reserve_start, reserve_end in sampled:
                occupied.add(chrom, reserve_start, reserve_end)
            return (
                sampled[0][0],
                sampled[0][1],
                sampled[1][1],
                sampled[2][1],
            )
        raise PlacementError("Unable to place a balanced INTRA_CHROMOSOMAL event")

    inter_orientations = balanced_values(n_inter // 2, ORIENTATIONS)
    rng.shuffle(inter_orientations)
    for operation_index, (orientation_a, orientation_b) in enumerate(
        inter_orientations, start=1
    ):
        chrom_a, point_a, chrom_b, point_b = sample_inter_pair()
        group = f"MJ_INTER_OP_{operation_index:04d}"
        event_index = (operation_index - 1) * 2
        events.extend(
            [
                Event(
                    f"MJ_INTER_{event_index + 1:04d}",
                    "MISJOIN",
                    "INTER_CHROMOSOMAL",
                    chrom_a,
                    point_a,
                    point_a,
                    0,
                    ".",
                    partner_chr=chrom_b,
                    partner_start=point_b,
                    partner_end=point_b,
                    junction_group=group,
                    junction_index="1",
                    orientation_a=orientation_a,
                    orientation_b=orientation_b,
                ),
                Event(
                    f"MJ_INTER_{event_index + 2:04d}",
                    "MISJOIN",
                    "INTER_CHROMOSOMAL",
                    chrom_b,
                    point_b,
                    point_b,
                    0,
                    ".",
                    partner_chr=chrom_a,
                    partner_start=point_a,
                    partner_end=point_a,
                    junction_group=group,
                    junction_index="2",
                    orientation_a=orientation_b,
                    orientation_b=orientation_a,
                ),
            ]
        )

    for operation_index in range(1, n_intra // 3 + 1):
        chrom, point_p, point_q, point_r = sample_intra_triplet()
        group = f"MJ_INTRA_OP_{operation_index:04d}"
        event_index = (operation_index - 1) * 3
        junctions = (
            (point_p, point_q),
            (point_r, point_p),
            (point_q, point_r),
        )
        for junction_offset, (point_a, point_b) in enumerate(junctions, start=1):
            events.append(
                Event(
                    f"MJ_INTRA_{event_index + junction_offset:04d}",
                    "MISJOIN",
                    "INTRA_CHROMOSOMAL",
                    chrom,
                    point_a,
                    point_a,
                    0,
                    ".",
                    partner_chr=chrom,
                    partner_start=point_b,
                    partner_end=point_b,
                    junction_group=group,
                    junction_index=str(junction_offset),
                    orientation_a="+",
                    orientation_b="+",
                )
            )
    return events


def make_pieces(
    contigs: list[ContigInfo], misjoins: list[Event]
) -> tuple[
    list[Piece],
    dict[tuple[str, int], int],
    dict[tuple[str, int], int],
]:
    cuts: dict[str, set[int]] = defaultdict(set)
    for event in misjoins:
        cuts[event.truth_chr].add(event.truth_start)
        assert event.partner_start is not None
        cuts[event.partner_chr].add(event.partner_start)

    pieces: list[Piece] = []
    left_of: dict[tuple[str, int], int] = {}
    right_of: dict[tuple[str, int], int] = {}
    for contig in contigs:
        boundaries = [0, *sorted(cuts.get(contig.name, set())), contig.length]
        for start, end in zip(boundaries, boundaries[1:]):
            if end <= start:
                raise ValueError(f"Duplicate or terminal misjoin breakpoint on {contig.name}")
            piece_id = len(pieces)
            pieces.append(Piece(piece_id, contig.name, start, end))
            if start:
                right_of[(contig.name, start)] = piece_id
            if end < contig.length:
                left_of[(contig.name, end)] = piece_id
    return pieces, left_of, right_of


class UnionFind:
    def __init__(self, size: int) -> None:
        self.parent = list(range(size))

    def find(self, item: int) -> int:
        while self.parent[item] != item:
            self.parent[item] = self.parent[self.parent[item]]
            item = self.parent[item]
        return item

    def union(self, left: int, right: int) -> bool:
        root_left = self.find(left)
        root_right = self.find(right)
        if root_left == root_right:
            return False
        self.parent[root_right] = root_left
        return True


Endpoint = tuple[int, str]
EdgeValue = tuple[Endpoint, str]


def build_edges(
    pieces: list[Piece],
    left_of: dict[tuple[str, int], int],
    right_of: dict[tuple[str, int], int],
    misjoins: list[Event],
) -> dict[Endpoint, EdgeValue] | None:
    edges: dict[Endpoint, EdgeValue] = {}
    union_find = UnionFind(len(pieces))
    for event in misjoins:
        key_a = (event.truth_chr, event.truth_start)
        key_b = (event.partner_chr, event.partner_start)
        endpoint_a = (
            (left_of[key_a], "R")
            if event.orientation_a == "+"
            else (right_of[key_a], "L")
        )
        endpoint_b = (
            (right_of[key_b], "L")
            if event.orientation_b == "+"
            else (left_of[key_b], "R")
        )
        if endpoint_a in edges or endpoint_b in edges:
            raise ValueError("Internal error: a piece endpoint was used by two misjoins")
        if not union_find.union(endpoint_a[0], endpoint_b[0]):
            return None
        edges[endpoint_a] = (endpoint_b, event.event_id)
        edges[endpoint_b] = (endpoint_a, event.event_id)
    return edges


def assign_local_event_positions(
    pieces: list[Piece], local_events: list[Event]
) -> tuple[dict[int, list[Event]], dict[int, int]]:
    starts_by_chrom: dict[str, list[int]] = defaultdict(list)
    pieces_by_chrom: dict[str, list[Piece]] = defaultdict(list)
    for piece in pieces:
        starts_by_chrom[piece.chrom].append(piece.start)
        pieces_by_chrom[piece.chrom].append(piece)

    events_by_piece: dict[int, list[Event]] = defaultdict(list)
    for event in local_events:
        starts = starts_by_chrom[event.operation_chr]
        index = bisect.bisect_right(starts, event.operation_start) - 1
        piece = pieces_by_chrom[event.operation_chr][index]
        if event.operation_start < piece.start or event.operation_end > piece.end:
            raise ValueError(f"Event crosses a misjoin breakpoint: {event.event_id}")
        event.piece_id = piece.piece_id
        events_by_piece[piece.piece_id].append(event)

    piece_lengths: dict[int, int] = {}
    for piece in pieces:
        cursor = piece.start
        output_position = 0
        for event in sorted(
            events_by_piece.get(piece.piece_id, []),
            key=lambda item: item.operation_start,
        ):
            output_position += event.operation_start - cursor
            if event.subtype == "FRAGMENT_INSERTION" or event.inserts_reference_copy:
                event.local_start = output_position
                output_position += event.event_length
                event.local_end = output_position
                cursor = event.operation_end
            elif event.deletes_reference:
                event.local_start = output_position
                event.local_end = output_position
                cursor = event.operation_end
            else:
                event.local_start = output_position
                output_position += event.event_length
                event.local_end = output_position
                cursor = event.operation_end
        output_position += piece.end - cursor
        piece_lengths[piece.piece_id] = output_position
    return dict(events_by_piece), piece_lengths


def build_components(
    pieces: list[Piece],
    edges: dict[Endpoint, EdgeValue],
    piece_lengths: dict[int, int],
    local_events: list[Event],
    misjoins: list[Event],
) -> list[Component]:
    event_by_id = {event.event_id: event for event in misjoins}
    local_by_piece: dict[int, list[Event]] = defaultdict(list)
    for event in local_events:
        assert event.piece_id is not None
        local_by_piece[event.piece_id].append(event)

    neighbors: dict[int, set[int]] = defaultdict(set)
    for endpoint, (other, _) in edges.items():
        neighbors[endpoint[0]].add(other[0])

    unassigned = {piece.piece_id for piece in pieces}
    raw_components: list[list[int]] = []
    while unassigned:
        first = min(unassigned)
        stack = [first]
        members = []
        unassigned.remove(first)
        while stack:
            piece_id = stack.pop()
            members.append(piece_id)
            for neighbor in neighbors.get(piece_id, set()):
                if neighbor in unassigned:
                    unassigned.remove(neighbor)
                    stack.append(neighbor)
        raw_components.append(sorted(members))

    raw_components.sort(key=lambda members: members[0])
    components: list[Component] = []
    for component_index, members in enumerate(raw_components, start=1):
        free_endpoints = [
            (piece_id, side)
            for piece_id in members
            for side in ("L", "R")
            if (piece_id, side) not in edges
        ]
        if not free_endpoints:
            raise ValueError("Circular assembly component detected")
        current_piece, entry_side = min(free_endpoints)
        visited: set[int] = set()
        traversal: list[tuple[int, str, str | None]] = []
        component = Component(f"simcontig_{component_index:06d}")
        offset = 0

        while True:
            if current_piece in visited:
                raise ValueError("Circular assembly traversal detected")
            visited.add(current_piece)
            orientation = "+" if entry_side == "L" else "-"
            exit_side = "R" if entry_side == "L" else "L"
            edge = edges.get((current_piece, exit_side))
            edge_event_id = edge[1] if edge else None
            traversal.append((current_piece, orientation, edge_event_id))
            length = piece_lengths[current_piece]

            for event in local_by_piece.get(current_piece, []):
                assert event.local_start is not None and event.local_end is not None
                if orientation == "+":
                    assembly_start = offset + event.local_start
                    assembly_end = offset + event.local_end
                else:
                    assembly_start = offset + length - event.local_end
                    assembly_end = offset + length - event.local_start
                event.assembly_chr = component.name
                event.assembly_start = assembly_start
                event.assembly_end = assembly_end

            offset += length
            if edge is None:
                break
            event = event_by_id[edge_event_id]
            event.assembly_chr = component.name
            event.assembly_start = offset
            event.assembly_end = offset
            (current_piece, entry_side), _ = edge

        if visited != set(members):
            raise ValueError("Assembly component traversal did not cover every piece")
        component.traversal = traversal
        component.length = offset
        components.append(component)
    return components


def piece_segments(piece: Piece, events: list[Event]) -> list[Segment]:
    segments: list[Segment] = []
    cursor = piece.start
    for event in sorted(events, key=lambda item: item.operation_start):
        if event.operation_start > cursor:
            segments.append(
                Segment(
                    "reference",
                    cursor,
                    event.operation_start,
                    "+",
                    chrom=piece.chrom,
                )
            )
        if event.subtype == "FRAGMENT_INSERTION":
            segments.append(
                Segment(
                    "literal",
                    sequence=event.inserted_sequence,
                    source_type=event.subtype,
                    event_id=event.event_id,
                )
            )
            cursor = event.operation_end
        elif event.inserts_reference_copy:
            segments.append(
                Segment(
                    "reference",
                    event.truth_start,
                    event.truth_end,
                    "+",
                    chrom=event.truth_chr,
                    source_type=event.subtype,
                    event_id=event.event_id,
                )
            )
            cursor = event.operation_end
        elif event.deletes_reference:
            cursor = event.operation_end
        else:
            segments.append(
                Segment(
                    "reference",
                    event.truth_start,
                    event.truth_end,
                    "-",
                    chrom=event.truth_chr,
                    source_type=event.subtype,
                    event_id=event.event_id,
                )
            )
            cursor = event.operation_end
    if cursor < piece.end:
        segments.append(
            Segment("reference", cursor, piece.end, "+", chrom=piece.chrom)
        )
    return segments


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def oriented_segments(segments: list[Segment], orientation: str) -> Iterator[Segment]:
    if orientation == "+":
        yield from segments
        return
    for segment in reversed(segments):
        if segment.kind == "literal":
            yield Segment(
                "literal",
                sequence=reverse_complement(segment.sequence),
                source_type=segment.source_type,
                event_id=segment.event_id,
            )
        else:
            strand = "-" if segment.strand == "+" else "+"
            yield Segment(
                "reference",
                segment.start,
                segment.end,
                strand,
                chrom=segment.chrom,
                source_type=segment.source_type,
                event_id=segment.event_id,
            )


def iter_component_segments(
    component: Component,
    pieces: list[Piece],
    events_by_piece: dict[int, list[Event]],
) -> Iterator[tuple[int, int, Segment]]:
    assembly_start = 0
    for piece_id, orientation, _ in component.traversal:
        piece = pieces[piece_id]
        segments = piece_segments(piece, events_by_piece.get(piece_id, []))
        for segment in oriented_segments(segments, orientation):
            assembly_end = assembly_start + segment.length
            yield assembly_start, assembly_end, segment
            assembly_start = assembly_end
    if assembly_start != component.length:
        raise ValueError(
            f"Segment map length mismatch for {component.name}: "
            f"expected {component.length}, got {assembly_start}"
        )


def stream_reference_segment(
    writer: WrappedFastaWriter,
    fasta: IndexedFasta,
    contig: ContigInfo,
    start: int,
    end: int,
    strand: str,
    chunk_size: int = 4 * 1024 * 1024,
) -> None:
    if strand == "+":
        cursor = start
        while cursor < end:
            chunk_end = min(end, cursor + chunk_size)
            writer.write(
                fasta.fetch(
                    contig.source_seq,
                    contig.source_start + cursor,
                    contig.source_start + chunk_end,
                )
            )
            cursor = chunk_end
    else:
        cursor = end
        while cursor > start:
            chunk_start = max(start, cursor - chunk_size)
            sequence = fasta.fetch(
                contig.source_seq,
                contig.source_start + chunk_start,
                contig.source_start + cursor,
            )
            writer.write(reverse_complement(sequence))
            cursor = chunk_start


def write_assembly(
    path: Path,
    components: list[Component],
    pieces: list[Piece],
    events_by_piece: dict[int, list[Event]],
    synthetic_events: list[Event],
    contigs: dict[str, ContigInfo],
    reference: Path,
) -> tuple[int, int]:
    with IndexedFasta(reference) as fasta:
        for contig in contigs.values():
            entry = fasta.entries.get(contig.source_seq)
            if entry is None or contig.source_end > entry.length:
                raise ValueError(
                    f"Contig map source interval is absent/out of bounds: {contig.name}"
                )
        with WrappedFastaWriter(path) as writer:
            for component in components:
                writer.start_record(component.name)
                for _, _, segment in iter_component_segments(
                    component, pieces, events_by_piece
                ):
                    if segment.kind == "literal":
                        writer.write(segment.sequence)
                    else:
                        stream_reference_segment(
                            writer,
                            fasta,
                            contigs[segment.chrom],
                            segment.start,
                            segment.end,
                            segment.strand,
                        )
            for event in synthetic_events:
                if event.subtype != "FALSE_DUPLICATION":
                    raise ValueError(
                        f"Unsupported synthetic event: {event.event_id}"
                    )
                writer.start_record(event.assembly_chr)
                stream_reference_segment(
                    writer,
                    fasta,
                    contigs[event.truth_chr],
                    event.truth_start,
                    event.truth_end,
                    "+",
                )
            records = writer.records
            bases = writer.total_bases
    return records, bases


def write_segment_map(
    path: Path,
    components: list[Component],
    pieces: list[Piece],
    events_by_piece: dict[int, list[Event]],
    synthetic_events: list[Event],
    contigs: dict[str, ContigInfo],
) -> tuple[int, int]:
    columns = [
        "assembly_locus",
        "reference_locus",
        "assembly_contig",
        "assembly_start",
        "assembly_end",
        "reference_name",
        "reference_start",
        "reference_end",
        "strand",
        "source_type",
        "event_id",
        "prepared_contig",
        "reference_alias",
    ]
    segment_count = 0
    assembly_bases = 0

    with path.open("wt", encoding="ascii") as output:
        output.write("\t".join(columns) + "\n")

        def write_row(
            assembly_contig: str,
            assembly_start: int,
            assembly_end: int,
            segment: Segment,
        ) -> None:
            nonlocal segment_count, assembly_bases
            assembly_locus = f"{assembly_contig}:{assembly_start}-{assembly_end}"
            if segment.kind == "literal":
                fields = ["."] * 7
                (
                    reference_locus,
                    reference_name,
                    reference_start,
                    reference_end,
                    strand,
                    prepared_contig,
                    reference_alias,
                ) = fields
            else:
                contig = contigs[segment.chrom]
                source_start = contig.source_start + segment.start
                source_end = contig.source_start + segment.end
                reference_locus = (
                    f"{contig.source_seq}:{source_start}-{source_end}"
                )
                reference_name = contig.source_seq
                reference_start = str(source_start)
                reference_end = str(source_end)
                strand = segment.strand
                prepared_contig = contig.name
                reference_alias = contig.source_alias
            output.write(
                "\t".join(
                    [
                        assembly_locus,
                        reference_locus,
                        assembly_contig,
                        str(assembly_start),
                        str(assembly_end),
                        reference_name,
                        reference_start,
                        reference_end,
                        strand,
                        segment.source_type,
                        segment.event_id,
                        prepared_contig,
                        reference_alias,
                    ]
                )
                + "\n"
            )
            segment_count += 1
            assembly_bases += assembly_end - assembly_start

        for component in components:
            for assembly_start, assembly_end, segment in iter_component_segments(
                component, pieces, events_by_piece
            ):
                write_row(component.name, assembly_start, assembly_end, segment)

        for event in synthetic_events:
            segment = Segment(
                "reference",
                event.truth_start,
                event.truth_end,
                "+",
                chrom=event.truth_chr,
                source_type=event.subtype,
                event_id=event.event_id,
            )
            write_row(event.assembly_chr, 0, event.event_length, segment)

    return segment_count, assembly_bases


def write_truth(
    path: Path,
    events: list[Event],
    seed: int,
    contigs: dict[str, ContigInfo],
) -> None:
    columns = [
        "assembly_locus",
        "reference_locus",
        "event_id",
        "junction_group",
        "junction_index",
        "type",
        "subtype",
        "truth_chr",
        "truth_start",
        "truth_end",
        "assembly_chr",
        "assembly_start",
        "assembly_end",
        "breakpoint1",
        "breakpoint2",
        "partner_chr",
        "partner_start",
        "partner_end",
        "partner_strand",
        "pair_id",
        "pair_identity",
        "copy_placement",
        "insertion_chr",
        "insertion_pos",
        "region_context",
        "censat_region1",
        "censat_region2",
        "censat_label",
        "censat_source_label1",
        "censat_source_label2",
        "censat_source_class",
        "event_length",
        "orientation",
        "sequence_context",
        "seed",
    ]
    with path.open("wt", encoding="ascii") as output:
        output.write("\t".join(columns) + "\n")
        for event in events:
            if event.assembly_start is None or event.assembly_end is None:
                raise ValueError(f"Missing assembly coordinates for {event.event_id}")
            reference_contig = contigs.get(event.truth_chr)
            if reference_contig is None:
                raise ValueError(
                    f"Missing reference contig mapping for {event.event_id}: "
                    f"{event.truth_chr}"
                )
            assembly_locus = (
                f"{event.assembly_chr}:{event.assembly_start}-{event.assembly_end}"
            )
            reference_locus = (
                f"{reference_contig.source_seq}:"
                f"{reference_contig.source_start + event.truth_start}-"
                f"{reference_contig.source_start + event.truth_end}"
            )
            output.write(
                "\t".join(
                    [
                        assembly_locus,
                        reference_locus,
                        event.event_id,
                        event.junction_group,
                        event.junction_index,
                        event.type,
                        event.subtype,
                        event.truth_chr,
                        str(event.truth_start),
                        str(event.truth_end),
                        event.assembly_chr,
                        str(event.assembly_start),
                        str(event.assembly_end),
                        event.breakpoint1,
                        event.breakpoint2,
                        event.partner_chr,
                        "." if event.partner_start is None else str(event.partner_start),
                        "." if event.partner_end is None else str(event.partner_end),
                        event.partner_strand,
                        event.pair_id,
                        (
                            "."
                            if event.pair_identity is None
                            else f"{event.pair_identity:.8g}"
                        ),
                        event.copy_placement,
                        event.insertion_chr,
                        (
                            "."
                            if event.insertion_pos is None
                            else str(event.insertion_pos)
                        ),
                        event.region_context,
                        event.censat_region1,
                        event.censat_region2,
                        event.censat_label,
                        event.censat_source_label1,
                        event.censat_source_label2,
                        event.censat_source_class,
                        str(event.event_length),
                        event.orientation,
                        event.sequence_context,
                        str(seed),
                    ]
                )
                + "\n"
            )


def validate_args(args: argparse.Namespace) -> None:
    for label, path in (
        ("reference FASTA", args.reference),
        ("FASTA index", Path(str(args.reference) + ".fai")),
        ("eligible unique BED", args.eligible_unique),
        ("eligible CenSat BED", args.eligible_censat),
        ("eligible homologous TSV", args.eligible_homologous),
    ):
        if not path.is_file():
            raise FileNotFoundError(f"Missing {label}: {path}")
    counts = (
        args.n_insertion,
        args.n_deletion,
        args.n_inter_misjoin,
        args.n_intra_misjoin,
        args.n_inversion,
        args.n_small_collapse,
        args.n_large_collapse,
        args.n_small_repeat_expansion,
        args.n_large_repeat_duplication,
        args.n_false_duplication,
        args.n_censat_duplication,
        args.n_censat_deletion,
        args.n_censat_inter_misjoin,
        args.n_censat_intra_misjoin,
    )
    if any(count < 0 for count in counts):
        raise ValueError("Event counts must be non-negative")
    for label, count, divisor in (
        ("--n-inter-misjoin", args.n_inter_misjoin, 2),
        ("--n-intra-misjoin", args.n_intra_misjoin, 3),
        ("--n-censat-inter-misjoin", args.n_censat_inter_misjoin, 2),
        ("--n-censat-intra-misjoin", args.n_censat_intra_misjoin, 3),
    ):
        if count % divisor:
            raise ValueError(
                f"{label} counts junctions and must be divisible by {divisor}: {count}"
            )
    if args.flank <= 0:
        raise ValueError("--flank must be positive")
    if args.intra_min_distance <= 0:
        raise ValueError("--intra-min-distance must be positive")
    if not 0 <= args.min_repeat_identity <= 1:
        raise ValueError("--min-repeat-identity must be between 0 and 1")
    if not 0 <= args.censat_large_source_fraction <= 1:
        raise ValueError("--censat-large-source-fraction must be between 0 and 1")
    outputs = (args.output_fasta, args.truth_tsv, args.segment_map_tsv)
    resolved_outputs = [output.resolve() for output in outputs]
    if args.reference.resolve() in resolved_outputs:
        raise ValueError("Output files must not overwrite the input reference")
    if len(set(resolved_outputs)) != len(resolved_outputs):
        raise ValueError("Output FASTA, truth TSV, and segment map must be different files")
    if args.segment_map_only:
        for label, existing in (
            ("existing output FASTA", args.output_fasta),
            ("existing truth TSV", args.truth_tsv),
        ):
            if not existing.is_file():
                raise FileNotFoundError(f"Missing {label}: {existing}")
        outputs_to_write = (args.segment_map_tsv,)
    else:
        outputs_to_write = outputs
    for output in outputs_to_write:
        if output.exists() and not args.force:
            raise FileExistsError(f"Output exists; use --force to replace it: {output}")
        output.parent.mkdir(parents=True, exist_ok=True)


def plan_event_attempt(
    args: argparse.Namespace,
    contigs: list[ContigInfo],
    by_name: dict[str, ContigInfo],
    regions: dict[str, list[tuple[int, int]]],
    censat_regions: list[CensatRegion],
    homologous_pairs: list[HomologousPair],
    seed: int,
) -> tuple[
    list[Event],
    list[Event],
    list[Event],
    list[Piece],
    dict[Endpoint, EdgeValue] | None,
]:
    rng = random.Random(seed)
    occupied = OccupiedRegions()
    collapse_events = make_collapse_events(
        occupied,
        homologous_pairs,
        by_name,
        args.flank,
        args.min_repeat_identity,
        rng,
        args.n_small_collapse,
        args.n_large_collapse,
    )
    repeat_duplication_events = make_repeat_duplication_events(
        occupied,
        homologous_pairs,
        by_name,
        args.flank,
        args.min_repeat_identity,
        rng,
        args.n_small_repeat_expansion,
        args.n_large_repeat_duplication,
    )
    (
        n_large_censat_duplication,
        n_large_censat_deletion,
        n_large_censat_inter_operations,
        n_large_censat_intra_operations,
    ) = allocate_censat_large_counts(
        args.n_censat_duplication,
        args.n_censat_deletion,
        args.n_censat_inter_misjoin,
        args.n_censat_intra_misjoin,
        args.censat_large_source_fraction,
    )
    censat_duplication_events = make_censat_duplication_events(
        occupied,
        censat_regions,
        by_name,
        args.flank,
        rng,
        args.n_censat_duplication,
        n_large_censat_duplication,
    )
    censat_deletion_events = make_censat_deletion_events(
        occupied,
        censat_regions,
        by_name,
        args.flank,
        rng,
        args.n_censat_deletion,
        n_large_censat_deletion,
    )
    censat_misjoins = make_censat_misjoin_events(
        occupied,
        censat_regions,
        by_name,
        args.flank,
        args.intra_min_distance,
        rng,
        args.n_censat_inter_misjoin,
        args.n_censat_intra_misjoin,
        n_large_censat_inter_operations,
        n_large_censat_intra_operations,
    )
    false_duplication_events = make_false_duplication_events(
        occupied,
        regions,
        args.flank,
        rng,
        args.n_false_duplication,
    )
    local_events = make_local_events(
        occupied,
        regions,
        args.flank,
        rng,
        args.n_insertion,
        args.n_deletion,
        args.n_inversion,
    )
    local_events.extend(collapse_events)
    local_events.extend(repeat_duplication_events)
    local_events.extend(censat_duplication_events)
    local_events.extend(censat_deletion_events)
    ordinary_misjoins = make_misjoin_events(
        occupied,
        regions,
        by_name,
        args.flank,
        args.intra_min_distance,
        rng,
        args.n_inter_misjoin,
        args.n_intra_misjoin,
    )
    misjoins = ordinary_misjoins + censat_misjoins
    pieces, left_of, right_of = make_pieces(contigs, misjoins)
    edges = build_edges(pieces, left_of, right_of, misjoins)
    return local_events, false_duplication_events, misjoins, pieces, edges


def plan_events(
    args: argparse.Namespace,
    contigs: list[ContigInfo],
    by_name: dict[str, ContigInfo],
    regions: dict[str, list[tuple[int, int]]],
    censat_regions: list[CensatRegion],
    homologous_pairs: list[HomologousPair],
) -> tuple[
    list[Event],
    list[Event],
    list[Event],
    list[Piece],
    dict[Endpoint, EdgeValue],
    int,
]:
    last_placement_error: PlacementError | None = None
    for planning_attempt in range(100):
        effective_seed = args.seed + planning_attempt
        try:
            local_events, false_events, misjoins, pieces, edges = plan_event_attempt(
                args,
                contigs,
                by_name,
                regions,
                censat_regions,
                homologous_pairs,
                effective_seed,
            )
        except PlacementError as error:
            last_placement_error = error
            continue
        if edges is not None:
            if planning_attempt:
                print(
                    f"Planning required {planning_attempt + 1} attempts; "
                    f"effective seed={effective_seed}"
                )
            return (
                local_events,
                false_events,
                misjoins,
                pieces,
                edges,
                effective_seed,
            )
    detail = f" Last placement error: {last_placement_error}" if last_placement_error else ""
    raise ValueError(f"Unable to obtain a valid event plan after 100 attempts.{detail}")


def print_summary(
    effective_seed: int,
    events: list[Event],
    components: list[Component],
    retained_bases: int,
    output_bases: int,
) -> None:
    counts: dict[str, int] = defaultdict(int)
    for event in events:
        counts[event.subtype] += 1
    fragment_inserted = sum(
        event.event_length for event in events if event.subtype == "FRAGMENT_INSERTION"
    )
    duplicated = sum(
        event.event_length for event in events if event.type == "DUPLICATION"
    )
    censat_duplicated = sum(
        event.event_length
        for event in events
        if event.subtype == "CENSAT_DUPLICATION"
    )
    deleted = sum(
        event.event_length for event in events if event.deletes_reference
    )
    censat_large_source_events = sum(
        event.type == "CENSAT"
        and event.censat_source_class == "GT_100KB"
        for event in events
    )
    censat_other_source_events = sum(
        event.type == "CENSAT"
        and event.censat_source_class == "LE_100KB"
        for event in events
    )
    print("\nSimulation summary")
    print("------------------")
    print(f"Seed: {effective_seed}")
    print(f"FRAGMENT_INSERTION: {counts['FRAGMENT_INSERTION']:,}")
    print(f"FRAGMENT_DELETION: {counts['FRAGMENT_DELETION']:,}")
    print(f"INTER_CHROMOSOMAL misjoin: {counts['INTER_CHROMOSOMAL']:,}")
    print(f"INTRA_CHROMOSOMAL misjoin: {counts['INTRA_CHROMOSOMAL']:,}")
    print(f"INVERSION: {counts['INVERSION']:,}")
    print(f"SMALL_REPEAT_COLLAPSE: {counts['SMALL_REPEAT_COLLAPSE']:,}")
    print(
        "LARGE_FRAGMENT_REPEAT_COLLAPSE: "
        f"{counts['LARGE_FRAGMENT_REPEAT_COLLAPSE']:,}"
    )
    print(f"SMALL_REPEAT_EXPANSION: {counts['SMALL_REPEAT_EXPANSION']:,}")
    print(
        "LARGE_FRAGMENT_REPEAT_DUPLICATION: "
        f"{counts['LARGE_FRAGMENT_REPEAT_DUPLICATION']:,}"
    )
    print(f"FALSE_DUPLICATION: {counts['FALSE_DUPLICATION']:,}")
    print(f"CENSAT_DUPLICATION: {counts['CENSAT_DUPLICATION']:,}")
    print(f"CENSAT_DELETION: {counts['CENSAT_DELETION']:,}")
    print(f"CENSAT_INTER_MISJOIN: {counts['CENSAT_INTER_MISJOIN']:,}")
    print(f"CENSAT_INTRA_MISJOIN: {counts['CENSAT_INTRA_MISJOIN']:,}")
    print(
        "CENSAT events from >100 kb source labels: "
        f"{censat_large_source_events:,}"
    )
    print(f"CENSAT events from <=100 kb source labels: {censat_other_source_events:,}")
    print(f"Total events: {len(events):,}")
    print(
        "Output assembly contigs: "
        f"{len(components) + counts['FALSE_DUPLICATION']:,}"
    )
    print(f"Retained reference bases: {retained_bases:,}")
    print(f"Fragment-insertion bases: {fragment_inserted:,}")
    print(f"Duplicated bases: {duplicated:,}")
    print(f"CenSat-duplicated bases: {censat_duplicated:,}")
    print(f"Deleted bases: {deleted:,}")
    print(f"Output assembly bases: {output_bases:,}")


def main() -> int:
    args = parse_args()
    validate_args(args)
    contigs, by_name = read_reference_contigs(args.reference)
    regions = read_unique_bed(args.eligible_unique, by_name)
    censat_regions = read_censat_bed(args.eligible_censat, by_name)
    homologous_pairs = read_homologous_pairs(args.eligible_homologous, by_name)

    (
        local_events,
        synthetic_events,
        misjoins,
        pieces,
        edges,
        effective_seed,
    ) = plan_events(
        args, contigs, by_name, regions, censat_regions, homologous_pairs
    )
    events_by_piece, piece_lengths = assign_local_event_positions(pieces, local_events)
    components = build_components(
        pieces, edges, piece_lengths, local_events, misjoins
    )
    if len(components) != len(contigs):
        raise ValueError(
            "Balanced misjoin plan changed the number of reference components: "
            f"expected {len(contigs)}, got {len(components)}"
        )
    for piece in pieces:
        for side in ("L", "R"):
            if (piece.piece_id, side) in edges:
                continue
            is_original_end = (
                (side == "L" and piece.start == 0)
                or (side == "R" and piece.end == by_name[piece.chrom].length)
            )
            if not is_original_end:
                position = piece.start if side == "L" else piece.end
                raise ValueError(
                    "Balanced misjoin plan left an internal free endpoint: "
                    f"{piece.chrom}:{position}"
                )

    all_events = local_events + synthetic_events + misjoins
    retained_bases = sum(contig.length for contig in contigs)
    local_added_bases = sum(
        event.event_length
        for event in local_events
        if event.subtype == "FRAGMENT_INSERTION" or event.inserts_reference_copy
    )
    synthetic_added_bases = sum(event.event_length for event in synthetic_events)
    deleted_bases = sum(
        event.event_length
        for event in local_events
        if event.deletes_reference
    )
    expected_component_bases = retained_bases + local_added_bases - deleted_bases
    expected_bases = expected_component_bases + synthetic_added_bases
    component_bases = sum(component.length for component in components)
    if component_bases != expected_component_bases:
        raise ValueError(
            "Assembly component plan length mismatch: "
            f"expected {expected_component_bases}, got {component_bases}"
        )

    if args.segment_map_only:
        segment_map_tmp = args.segment_map_tsv.with_name(
            args.segment_map_tsv.name + ".tmp"
        )
        truth_check_tmp = args.segment_map_tsv.with_name(
            args.segment_map_tsv.name + ".truth-check.tmp"
        )
        temporary_outputs = (segment_map_tmp, truth_check_tmp)
        for temporary in temporary_outputs:
            if temporary.exists():
                temporary.unlink()
        try:
            mapping_segments, mapping_bases = write_segment_map(
                segment_map_tmp,
                components,
                pieces,
                events_by_piece,
                synthetic_events,
                by_name,
            )
            if mapping_bases != expected_bases:
                raise ValueError(
                    "Segment map length mismatch: "
                    f"expected={expected_bases}, mapping={mapping_bases}"
                )
            write_truth(truth_check_tmp, all_events, effective_seed, by_name)
            if truth_check_tmp.read_bytes() != args.truth_tsv.read_bytes():
                raise ValueError(
                    "Existing truth TSV does not match the reconstructed event plan; "
                    "refusing to write a potentially incompatible segment map"
                )
            os.replace(segment_map_tmp, args.segment_map_tsv)
            truth_check_tmp.unlink()
        except Exception:
            for temporary in temporary_outputs:
                if temporary.exists():
                    temporary.unlink()
            raise

        print_summary(
            effective_seed,
            all_events,
            components,
            retained_bases,
            expected_bases,
        )
        print(f"Assembly-to-reference segments: {mapping_segments:,}")
        print("\nOutput")
        print("------")
        print(args.segment_map_tsv)
        return 0

    fasta_tmp = args.output_fasta.with_name(args.output_fasta.name + ".tmp")
    truth_tmp = args.truth_tsv.with_name(args.truth_tsv.name + ".tmp")
    segment_map_tmp = args.segment_map_tsv.with_name(
        args.segment_map_tsv.name + ".tmp"
    )
    temporary_outputs = (fasta_tmp, truth_tmp, segment_map_tmp)
    for temporary in temporary_outputs:
        if temporary.exists():
            temporary.unlink()
    try:
        print(f"Writing corrupted assembly: {args.output_fasta}")
        output_records, output_bases = write_assembly(
            fasta_tmp,
            components,
            pieces,
            events_by_piece,
            synthetic_events,
            by_name,
            args.reference,
        )
        expected_records = len(components) + len(synthetic_events)
        if output_records != expected_records or output_bases != expected_bases:
            raise ValueError(
                f"Written FASTA mismatch: records={output_records}, bases={output_bases}"
            )
        mapping_segments, mapping_bases = write_segment_map(
            segment_map_tmp,
            components,
            pieces,
            events_by_piece,
            synthetic_events,
            by_name,
        )
        if mapping_bases != output_bases:
            raise ValueError(
                "Segment map length mismatch: "
                f"assembly={output_bases}, mapping={mapping_bases}"
            )
        write_truth(truth_tmp, all_events, effective_seed, by_name)
        os.replace(fasta_tmp, args.output_fasta)
        os.replace(truth_tmp, args.truth_tsv)
        os.replace(segment_map_tmp, args.segment_map_tsv)
    except Exception:
        for temporary in temporary_outputs:
            if temporary.exists():
                temporary.unlink()
        raise

    print_summary(effective_seed, all_events, components, retained_bases, output_bases)
    print(f"Assembly-to-reference segments: {mapping_segments:,}")
    print("\nOutputs")
    print("-------")
    print(args.output_fasta)
    print(args.truth_tsv)
    print(args.segment_map_tsv)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, KeyError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(2)
