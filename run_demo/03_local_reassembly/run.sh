#!/bin/bash
set -euo pipefail

# Run from run_demo: bash 03_local_reassembly/run.sh
# First install: bash install_dependencies.sh; conda activate ravel
# Dependencies: python3 with pysam, hifiasm, minimap2 in PATH.
# Optional: --threads 8, --limit 3, --check-inputs or --extract-only.
# Paired INVERSION events use direct reverse complementation, without hifiasm.
# Standalone CLIPs use split-read evidence to rejoin complete breakpoint groups.
# Only unambiguous, sequence-preserving groups are applied (>=3 unique reads,
# >=80% partner/boundary support); all input-event results go to replacements.tsv.
# Multiple microhomology cut solutions are accepted only if all valid solutions
# reconstruct identical sequences; support then coordinate order selects one.
# To run only this step without hifiasm: bash 03_local_reassembly/run.sh --misjoin-only --outdir 03_local_reassembly/results_misjoin
# Then remaining CLIPs with >=3 reads on each side are locally assembled,
# retaining soft-clipped sequence (and recovering hard-clipped sequence).
# Partial extensions retain an UNKNOWN-length gap of 100 Ns.
# Use --clip-gap-partial-mode candidate to keep partial extensions unapplied.
# After successful completion, replaced events retain only commands/logs/PAF.
python3 -B 03_local_reassembly/local_reassemble.py \
  --assembly data/simulated_assembly.fa.gz \
  --bam data/simulated_assembly.hifi.14x.sort.bam \
  --reads data/chr17.30Mb.hifi.14x.fasta.gz \
  --bed ravel_output/ravel_output.misassembly.bed \
  --chains ravel_output/ravel_output.site_chains.txt \
  --outdir 03_local_reassembly/results \
  --threads 8 \
  "$@"
