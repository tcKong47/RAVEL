# RAVEL: Misassembly detection through read-level evidence linkage

RAVEL detects candidate misassemblies in draft genome assemblies using PacBio HiFi or Oxford Nanopore read alignments. It links multiple alignment signals carried by the same reads and evaluates support for the assembly sequence before reporting candidate error regions.

## Table of Contents

1. [Getting started](#getting-started)
2. [Introduction](#introduction)
3. [Installation](#installation)
4. [Input preparation](#input-preparation)
5. [General usage](#general-usage)
6. [Output](#output)
7. [Commands and options](#commands-and-options)
8. [Running the demo](#running-the-demo)
9. [Contact](#contact)
10. [Citation](#citation)

## Getting started

The commands below assume that the source package has been downloaded and that the current directory is `RAVEL_v1.0`. Use a Linux x86_64 environment, including Linux under WSL.

If the build dependencies are already installed and the bundled HTSlib is configured for your machine:

```bash
make -j8
./ravel --help
```

For a fresh environment or a source package containing build files from another machine, follow [Installation](#installation) first.

Run RAVEL on an assembly and its long-read alignments:

```bash
./ravel --fasta assembly.fa --bam reads.sorted.bam --threads 8 --ploidy 1 --output-prefix results/sample
```

The final predictions are written to `results/sample.misassembly.bed`. The parent output directory is created automatically.

A complete example with supplied input data is available in [run_demo](run_demo/). After installation, run it from that directory:

```bash
cd run_demo
bash run_demo.sh
```

## Introduction

RAVEL takes a draft assembly in FASTA format and reads aligned to that assembly in BAM format. Detection does not require a separate reference genome or a known-variant callset.

The workflow has three main stages:

1. **Evidence extraction.** Collect mismatch, insertion, deletion, clipping, and read-depth evidence; normalize nearby signals and identify candidate sites.
2. **Evidence linkage.** Connect candidate sites using shared read support and construct multi-site evidence chains. Evaluate support for the assembly sequence to filter supported regions.
3. **Misassembly classification.** Integrate evidence chains, coverage abnormalities, clipping pairs, and gaps in spanning support; refine and consolidate the candidate intervals into final predictions.

The current output classes are `EXPANSION`, `COLLAPSE`, `MISJOIN`, `INVERSION`, and `ERROR`. Each prediction also retains its underlying evidence labels in a separate column.

RAVEL supports haploid assemblies, primary or single-haplotype assemblies evaluated with reads from a diploid sample, and assemblies containing both haplotypes. The main executable performs detection. The accompanying demo provides a separate example of prediction-guided assembly correction.

## Installation

### Requirements

- Linux x86_64 with an SSE4.2-capable processor; the default compiler flags include `-msse4.2`.
- C and C++ compilers with C++11 support, GNU Make, and standard Unix build tools.
- The bundled [HTSlib](https://github.com/samtools/htslib), provided in `htslib-1.23/`, and its development dependencies.
- `minimap2` and `samtools` for preparing alignments.
- For the complete demo: Python, `pysam`, NumPy, Matplotlib, Hifiasm, and `gzip`.

### Building from source

The top-level Makefile links against `htslib-1.23/libhts.a`. If that library is missing, it invokes the HTSlib build. It does not automatically rerun HTSlib configuration for a new machine.

From `RAVEL_v1.0`, build the bundled HTSlib and RAVEL:

```bash
cd htslib-1.23 && make -j8
cd .. && make -j8
```

Reconfigure HTSlib if you encounter any of the following:

- **Missing header files**, such as `zlib.h: No such file or directory`.
- **Missing libraries**, such as `cannot find -lz` or `cannot find -llzma`.
- **A different machine or Conda environment**, with the existing configuration still pointing to paths from the previous environment.

With the required dependencies installed and the intended Conda environment activated, run the following command inside `htslib-1.23`, then compile HTSlib and RAVEL again:

```bash
CPPFLAGS=-I${CONDA_PREFIX}/include LDFLAGS=-L${CONDA_PREFIX}/lib ./configure
```

## Input preparation

### Assembly FASTA

Supply the assembly being evaluated, not a separate reference genome. Both plain FASTA and gzip-compressed FASTA are accepted. Scaffolds containing `N` gaps are retained as input sequences, and their N intervals are reported separately.

Sequence identifiers and lengths must be consistent with the BAM reference dictionary. RAVEL reads the FASTA directly and does not require a FASTA index for detection.

### Read alignments

Align the reads to the same assembly and coordinate-sort the BAM. Retain supplementary alignments and read sequences. Avoid discarding MAPQ-zero records before running RAVEL, particularly in haplotype-resolved mode.

For PacBio HiFi reads:

```bash
minimap2 -ax map-hifi --MD -t 8 assembly.fa hifi_reads.fastq.gz | samtools sort -@ 4 -o hifi.sorted.bam
samtools index hifi.sorted.bam
```

For Oxford Nanopore reads:

```bash
minimap2 -ax map-ont --MD -t 8 assembly.fa ont_reads.fastq.gz | samtools sort -@ 4 -o ont.sorted.bam
samtools index ont.sorted.bam
```

`--MD` preserves the information needed to recover mismatches from CIGAR `M` operations. RAVEL also handles explicit mismatch operations in an extended CIGAR, but an M-only alignment without an MD tag does not provide mismatch-allele evidence.

The detector streams the BAM without requiring its index. An index is required by the demo's local repair stage, which retrieves alignments by genomic interval.

## General usage

### Haploid assembly with HiFi reads

```bash
./ravel -f assembly.fa -b hifi.sorted.bam -t 8 --ploidy 1 --hifi -o results/haploid
```

### Primary or single-haplotype assembly of a diploid sample

When reads from both haplotypes are aligned to a primary or single-haplotype assembly, specify the diploid sample ploidy:

```bash
./ravel -f primary.fa -b primary.hifi.sorted.bam -t 8 --ploidy 2 -o results/primary
```

### Assembly containing both haplotypes

Use an assembly containing both haplotype sequence sets and reads aligned against that combined assembly:

```bash
./ravel -f hap1plus2.fa -b hap1plus2.hifi.sorted.bam -t 8 --ploidy 2 --haplotype-resolved -o results/diploid
```

With `--ploidy 2 --haplotype-resolved`, the internal effective ploidy is set to 1. Haplotype-resolved mode also includes MAPQ-zero reference evidence in multi-node, gap, and singleton insertion/deletion support checks. It does not require paternal/maternal read labels and does not itself phase the assembly.

### ONT reads

Add `--ont` when evaluating an ONT BAM. For example, for a diploid assembly containing both haplotypes:

```bash
./ravel -f hap1plus2.fa -b hap1plus2.ont.sorted.bam -t 8 --ploidy 2 --haplotype-resolved --ont -o results/diploid_ont
```

The same flag can be combined with `--ploidy 1` for a haploid assembly. In the current implementation, ONT mode uses spanning-only reference support for singleton clipping events and removes two-site chains when both effective node lengths are below 30 bp.

## Output

For `-o results/sample`, RAVEL writes:

| File | Contents |
| --- | --- |
| `results/sample.misassembly.bed` | Final consolidated and classified misassembly predictions. |
| `results/sample.depth_regions.bed` | Candidate low- and high-coverage regions, with region identifiers and mean depth. These are not all retained as final errors. |
| `results/sample.site_chains.txt` | Evidence chains recorded during linkage construction, including node coordinates, effective lengths, scores, and read support. Subsequent filtering and consolidation can change the final event set. |
| `results/sample.n_regions.bed` | BED3 intervals of N runs in the input assembly; empty if none are present. |

An output prefix ending in `/` receives the basename `ravel_output`. For example, `-o results/` writes `results/ravel_output.misassembly.bed` and the corresponding supporting files. Reusing a prefix overwrites its outputs.

Progress messages and run statistics are written to standard error. Create the log directory before redirecting output, because the shell opens the log before RAVEL creates its output directory:

```bash
mkdir -p results
./ravel -f assembly.fa -b hifi.sorted.bam -t 8 --ploidy 1 -o results/sample 2> results/sample.log
```

### Final misassembly format

| Column | Description |
| --- | --- |
| `contig` | Input assembly sequence identifier. |
| `start` | Zero-based start coordinate. |
| `end` | Exclusive end coordinate. |
| `source_type` | Evidence label or semicolon-separated combination of labels, such as `CLIP`, `MULTI_CHAIN`, `LCR`, `INSERTION`, or `INVERSION`. |
| `final_type` | Final classification: `EXPANSION`, `COLLAPSE`, `MISJOIN`, `INVERSION`, or `ERROR`. |

This is a custom five-column BED-style file: columns 4 and 5 are evidence and classification labels, not a standard BED name/score pair. Breakpoint-like predictions may occupy a one-base interval; that span is not an estimate of the full sequence change. Use the final file for predictions and the chain file to inspect supporting signals.

## Commands and options

```text
ravel --fasta <input.fa> --bam <reads.bam> [options]
```

| Short option | Long option | Description | Default |
| --- | --- | --- | --- |
| `-f` | `--fasta` | Assembly FASTA, optionally gzip-compressed. | Required |
| `-b` | `--bam` | Read alignments to the assembly, in sorted BAM format. | Required |
| `-o` | `--output-prefix` | Output file prefix, optionally including a directory. | `ravel_output` |
| `-t` | `--threads` | Thread budget, at least 1; divided between BAM decompression and pipeline processing when greater than 3. | `8` |
| | `--bam-batch-size` | Number of records per BAM pipeline batch, at least 1. | `10000` |
| | `--ploidy` | Dataset ploidy, a positive integer. See the assembly-specific examples above. | `1` |
| | `--haplotype-resolved` | Enable haplotype-resolved support checks; change effective ploidy from 2 to 1 when `--ploidy 2` is supplied. | Off |
| | `--hifi` | Use HiFi mode. | On |
| | `--ont` | Enable the ONT-specific clipping-support and short two-site-chain rules. | Off |
| `-h` | `--help` | Print command-line help. | |

## Running the demo

### Installing dependencies with Conda

The supplied installer creates a named Conda environment, or updates it if that name already exists. Conda must already be installed and available in the terminal.

From `RAVEL_v1.0`:

```bash
bash run_demo/install_dependencies.sh
conda activate ravel
```

The installer uses the `conda-forge` and `bioconda` channels without changing the global channel configuration. It installs Python 3.12, Hifiasm 0.25.0, the alignment and plotting tools, and the compiler/HTSlib dependencies, then checks their availability.

To use a different environment name:

```bash
bash run_demo/install_dependencies.sh ravel_demo
conda activate ravel_demo
```

After activating the environment, follow [Building from source](#building-from-source) to compile RAVEL if needed.

### Included data and workflow

The demo uses a 30-Mb chromosome 17 reference segment, a simulated misassembled assembly, and supplied 15× HiFi reads and alignments. Its truth set contains 30 events: 6 fragment indels, 6 misjoins, 4 inversions, 2 collapses, 4 duplications, and 8 centromeric satellite-associated events.

The supplied input files are:

```text
run_demo/data/
├── simulated_assembly.fa.gz
├── simulated_assembly.fa.fai
├── simulated_assembly.hifi.15x.sort.bam
├── simulated_assembly.hifi.15x.sort.bam.bai
├── chr17.30Mb.hifi.15x.fasta.gz
├── misassembly_truth.tsv
└── assembly_segment_map.tsv
```

`run_demo.sh` runs detection, event-level evaluation, and prediction-guided repair in that order. It uses the supplied data directly: it does not simulate reads, regenerate the assembly, or remap the reads.

### Complete workflow

Activate the installed environment and change into `run_demo`:

```bash
conda activate ravel
cd run_demo
bash run_demo.sh
```

All stage commands below must also be run from `run_demo`, except the optional simulation commands. The default detection and repair wrappers use 8 threads. Use the individual stages to customize their settings.

### Step 1: Detect misassemblies

```bash
bash ravel.sh
```

The wrapper runs `../ravel` with the supplied compressed assembly and BAM, `--ploidy 1`, and output prefix `ravel_output/ravel_output`. To change detection parameters, edit the wrapper or call `../ravel` directly.

The complete workflow saves the detection log to `ravel.log`. Running `ravel.sh` alone prints the log to the terminal.

### Step 2: Evaluate predictions

```bash
bash 02_evaluation/eval.sh
```

Evaluation reports overall event-level precision, recall, and F1, together with recall stratified by the six original simulation categories. It matches predicted and true locations; a prediction's `final_type` is not required to match the injected event category. Consequently, the category-specific recall is a detection measure, not a classification-accuracy measure.

The default breakpoint tolerance is 5,000 bp. Region matching requires at least 40% truth coverage; regions shorter than 1,000 bp also allow a 1,000-bp proximity match. Matching uses one-to-one assignment, with an additional prediction allowed for the other boundary of an inversion. Tandem duplications can match either validated copy or their shared junction under the rules described by `eval.py --help`.

| Output in `02_evaluation/results/` | Contents |
| --- | --- |
| `summary.tsv` | Overall event counts, precision, recall, F1, and matching settings. |
| `recall_by_type.tsv` | Recall by injected truth category. |
| `matches.tsv` | Prediction-to-truth assignments. |
| `false_positive_predictions.tsv` | Predictions unmatched by the evaluation rules. |
| `false_negative_events.tsv` | Undetected truth events. |
| `evaluation_metrics.png` | Overall metric bars and a category-recall heatmap. |

Examples of optional settings:

```bash
bash 02_evaluation/eval.sh --no-plot
bash 02_evaluation/eval.sh --breakpoint-tolerance 1000 --outdir 02_evaluation/results_tol1000
python3 -B 02_evaluation/eval.py --help
```

### Step 3: Repair candidate events

Check the inputs and required executables without writing repair results:

```bash
bash 03_local_reassembly/run.sh --check-inputs
```

Run the repair workflow:

```bash
bash 03_local_reassembly/run.sh
```

This stage uses the assembly, reads, BAM, final predictions, and evidence chains. It does not use the simulation truth or reference segment map to choose corrections. The current script implements three routes:

- **Local reassembly:** extract read segments from eligible predicted regions and their 20-kb flanks, retain segments strictly longer than 5 kb, and keep one segment per read. Assemble them with Hifiasm and align candidate contigs with minimap2. Replacements require exact sequence anchors of at least 500 bp on each side.
- **Inversion correction:** reverse-complement eligible `INVERSION` intervals directly, without Hifiasm.
- **Misjoin correction:** inspect standalone `CLIP` events jointly using split-read connections. Apply complete, unambiguous, sequence-preserving reconnections, with at least 3 unique supporting reads and the default 0.8 support-fraction checks.

### Optional: Regenerate the simulated assembly

This is a separate step, not part of `run_demo.sh`. From `run_demo`:

```bash
cd 01_simulation
bash run_simulation.sh
```

The wrapper decompresses the supplied reference if needed, runs the assembly-error simulator, indexes the new assembly, and compresses the reference and simulated assembly. The resulting files are written in `01_simulation/`:

```text
simulated_assembly.fa.gz
simulated_assembly.fa.fai
misassembly_truth.tsv
assembly_segment_map.tsv
```

Inspect simulation parameters or explicitly replace previous simulation outputs:

```bash
python3 -B simulate_misassemblies.py --help
bash run_simulation.sh --force
```

Clean regenerated simulation outputs:

```bash
bash run_simulation.sh clean
```

Simulation cleanup retains the supplied compressed reference, its index, and the annotation files. Neither simulation nor its cleanup modifies `run_demo/data/`. If you evaluate a newly simulated assembly, generate a matching BAM and pass the corresponding assembly, truth, and segment map to the relevant stages; the supplied BAM must not be reused after changing the assembly.

## Contact

For questions or bug reports, include the command used, the RAVEL log, input assembly/BAM details, and a small reproducible example when possible.

Tangchao Kong: [dracomalfoy233@163.com](mailto:dracomalfoy233@163.com)

## Citation

Publication and citation details will be added when available.
