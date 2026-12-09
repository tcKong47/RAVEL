# RAVEL: Read-based detection of genome misassemblies through multi-scale alignment evidence integration

RAVEL is a reference-free tool for detecting and classifying genome misassemblies by integrating multi-scale read-alignment and coverage evidence through read-level linkage, enabling accurate identification of complex misassemblies in repetitive and homologous regions.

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

Download the RAVEL source code:
```bash
git clone https://github.com/tcKong47/RAVEL.git
cd RAVEL
```

Build RAVEL from source:
```bash
make -j8
./ravel --help
```

Run RAVEL with your own data (the final predictions are written to `results/sample.misassembly.bed`):
```bash
./ravel --fasta assembly.fa --bam reads.sorted.bam --threads 8 --ploidy 1 --output-prefix results/sample
```

A complete example using the provided test data is available in [run_demo](run_demo/). Install the additional dependencies using Conda:
```bash
bash run_demo/install_dependencies.sh
conda activate ravel
```

These dependencies are required for evaluation and local reassembly-based correction in the demo, but not for basic misassembly detection with RAVEL. Run the complete demo, including misassembly detection, evaluation, and local reassembly correction:
```bash
cd run_demo
bash run_demo.sh
```

## Introduction

RAVEL is a read-based tool for detecting and classifying genome misassemblies using a draft assembly (FASTA) and its long-read alignments (sorted BAM), without requiring a reference genome.

RAVEL performs misassembly detection in three main steps:

1. **Alignment filtering and evidence extraction.** Retain informative primary, supplementary, and selected secondary alignments, and extract multi-scale alignment (mismatch, insertion, deletion, clipping) and coverage signals as candidate evidence. 
2. **Evidence linkage construction.** Establish linkages among candidate evidence using read-level support and construct a directed acyclic graph (DAG) to identify multi-evidence chains and standalone evidence.
3. **Misassembly validation and classification.** Validate candidate misassemblies based on read support and classify the retained events into different misassembly categories. RAVEL reports five output classes: EXPANSION, COLLAPSE, MISJOIN, INVERSION, and ERROR, with corresponding evidence labels provided for each prediction.

RAVEL supports haploid assemblies, single-haplotype assemblies, and haplotype-resolved assemblies. Benchmarks showed that RAVEL achieved the highest F1 scores, outperforming the best competing method across different sequencing platforms and coverage levels. Real-genome benchmarks further demonstrated that RAVEL predictions can guide local reassembly to improve assembly quality while maintaining genome completeness. A complete example of RAVEL-guided misassembly correction is provided in [run_demo](run_demo/).

## Installation

### Requirements

- Linux x86_64 with an SSE4.2-capable processor; the default compiler flags include `-msse4.2`.
- C and C++ compilers with C++11 support, GNU Make, and standard Unix build tools.
- The bundled [HTSlib](https://github.com/samtools/htslib), provided in `htslib-1.23/`, and its development dependencies.
- `minimap2` and `samtools` for preparing alignments.
- For the complete demo: Python, `pysam`, NumPy, Matplotlib, Hifiasm, and `gzip`.

### Building from source

From `RAVEL_v1.0`, build the bundled HTSlib and RAVEL:

```bash
cd htslib-1.23 && make -j8
cd .. && make -j8
```

Reconfigure HTSlib if you encounter any of the following:

- Missing header files, such as `zlib.h: No such file or directory`.
- Missing libraries, such as `cannot find -lz` or `cannot find -llzma`.
- A different machine or Conda environment, with the existing configuration still pointing to paths from the previous environment.

With the required dependencies installed and the intended Conda environment activated, run the following command inside `htslib-1.23`, then compile HTSlib and RAVEL again:

```bash
CPPFLAGS=-I${CONDA_PREFIX}/include LDFLAGS=-L${CONDA_PREFIX}/lib ./configure
```

## Input preparation

### Assembly FASTA

RAVEL accepts assembly sequences in FASTA or gzip-compressed FASTA format. Sequence names and lengths must match the reference sequences in the input BAM file. Scaffolds containing N gaps are supported, with N regions excluded from coverage analysis and reported separately.

### Read alignments

Align reads to the input assembly and coordinate-sort the resulting BAM file.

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

## General usage

### Haploid assembly with HiFi reads

`--hifi` is enabled by default but can also be explicitly specified.

```bash
./ravel -f assembly.fa -b hifi.sorted.bam -t 8 --ploidy 1 --hifi -o results/haploid
```

### Primary or single-haplotype assembly of a diploid sample

When reads from both haplotypes are aligned to a primary or single-haplotype assembly, specify the diploid sample ploidy:

```bash
./ravel -f primary.fa -b primary.hifi.sorted.bam -t 8 --ploidy 2 -o results/primary
```

### Assembly containing both haplotypes

Use an assembly containing both haplotype sequence and reads aligned against that combined assembly:

```bash
./ravel -f hap1plus2.fa -b hap1plus2.hifi.sorted.bam -t 8 --ploidy 2 --haplotype-resolved -o results/diploid
```

### ONT reads

Add `--ont` when evaluating an ONT BAM. For example, for a diploid assembly containing both haplotypes:

```bash
./ravel -f hap1plus2.fa -b hap1plus2.ont.sorted.bam -t 8 --ploidy 2 --haplotype-resolved --ont -o results/diploid_ont
```

## Output

For `-o results/sample`, RAVEL writes:

| File | Contents |
| --- | --- |
| `results/sample.misassembly.bed` | Final classified misassembly predictions. |
| `results/sample.depth_regions.bed` | Candidate low- and high-coverage regions (LCRs and HCRs), with region identifiers and mean depth. |
| `results/sample.site_chains.txt` | Evidence chains recorded during linkage construction, including node coordinates, effective lengths, scores, and read support. |
| `results/sample.n_regions.bed` | BED3 intervals of N runs in the input assembly; empty if none are present. |

An output prefix ending in `/` receives the basename `ravel_output`. For example, `-o results/` writes `results/ravel_output.misassembly.bed` and the corresponding supporting files. Reusing a prefix overwrites its outputs.

### Final misassembly format

The final misassembly predictions are reported in a five-column BED-format file (PREFIX.misassembly.bed).

| Column | Description |
| --- | --- |
| `contig` | Assembly sequence name. |
| `start` | Start coordinate (0-based, inclusive). |
| `end` | 	End coordinate (0-based, exclusive). |
| `source_type` | Supporting evidence type(s), such as `CLIP`, `MULTI_CHAIN`, `LCR`, `INSERTION`, or `INVERSION`. |
| `final_type` | Misassembly classification: `EXPANSION`, `COLLAPSE`, `MISJOIN`, `INVERSION`, or `ERROR`. |

## Commands and options

```text
ravel --fasta <input.fa> --bam <reads.bam> [options]
```

| Short option | Long option | Description | Default |
| --- | --- | --- | --- |
| `-f` | `--fasta` | Input assembly in FASTA or gzip-compressed FASTA format. | Required |
| `-b` | `--bam` | Sorted read-to-assembly alignments in BAM format. | Required |
| `-o` | `--output-prefix` | Prefix for output files, including an optional directory path. | `ravel_output` |
| `-t` | `--threads` | Number of threads used for processing. | `8` |
| | `--bam-batch-size` | Number of BAM records processed per batch. | `10000` |
| | `--ploidy` | Ploidy of the sequencing dataset. | `1` |
| | `--haplotype-resolved` | Enable haplotype-resolved assembly processing with haplotype-specific read-support checks. | Off |
| | `--hifi` | Enable HiFi-specific processing. | On |
| | `--ont` | Enable ONT-specific processing. | Off |
| `-h` | `--help` | Print command-line help. | |

## Running the demo

### Installing dependencies with Conda

Install the dependencies using the provided script from the RAVEL project directory (Conda is required):

```bash
bash run_demo/install_dependencies.sh
conda activate ravel
```

The script creates a Conda environment named ravel and installs the tools required for detection, evaluation, and local reassembly correction.

### Included data and workflow

The demo includes a simulated misassembled assembly derived from a 30-Mb segment of human chromosome 17, together with 15× HiFi reads, read alignments, and ground-truth records.

A total of 30 misassembly events were introduced, including 6 fragment indels, 6 misjoins, 4 inversions, 2 collapses, 4 duplications, and 8 centromeric satellite-associated errors.

The input files are provided in run_demo/data/.

### Complete workflow

Run the complete demo from the `run_demo` directory:

```bash
conda activate ravel
cd run_demo
bash run_demo.sh
```

The demo performs misassembly detection, event-level evaluation, and RAVEL-guided local reassembly correction using the supplied data. By default, the workflow uses 8 threads.

### Step 1: Detect misassemblies

Run RAVEL using the provided assembly and read alignments:

```bash
bash ravel.sh
```

Predictions are saved to ravel_output/. Detection parameters can be modified in `ravel.h`·.

### Step 2: Evaluate predictions

Evaluate RAVEL predictions against the simulated misassembly ground truth:

```bash
bash 02_evaluation/eval.sh
```
The evaluation reports overall event-level precision, recall, and F1 score, together with recall across six misassembly categories. Results are saved to 02_evaluation/results/, including summary.tsv, recall_by_type.tsv, matches.tsv, false-positive and false-negative records, and evaluation_metrics.png.

### Step 3: Repair candidate events

Run the RAVEL-guided correction workflow:

Run the repair workflow:

```bash
bash 03_local_reassembly/run.sh
```

- **Local reassembly:** Extract reads around predicted misassemblies and their 20-kb flanking regions, locally reassemble them using Hifiasm, and replace affected sequences using exact-match anchors.
- **Inversion correction:** Reverse-complement predicted inversion intervals.
- **Misjoin correction:** Reconnect contigs based on split-read support from CLIP evidence.

To check the required inputs and tools before running:
```bash
bash 03_local_reassembly/run.sh --check-inputs
```

### Optional: Regenerate the simulated assembly

Regenerate the simulated misassembled assembly independently of `run_demo.sh`:

```bash
cd 01_simulation
bash run_simulation.sh
```
The generated assembly, ground truth, and segment map are saved in `01_simulation/`.

Note: Newly simulated assemblies require corresponding read alignments (BAM) for detection and evaluation. The supplied BAM should not be reused with a different assembly.

## Contact

For questions or bug reports, please provide the command, relevant logs, input file details, and a reproducible example if possible.

Tangchao Kong: [dracomalfoy233@163.com](mailto:dracomalfoy233@163.com)

## Citation

Publication and citation details will be added when available.
