#!/bin/bash
set -euo pipefail

mkdir -p ravel_output
../ravel \
    --fasta data/simulated_assembly.fa.gz \
    --bam data/simulated_assembly.hifi.14x.sort.bam \
    -t 8 --ploidy 1 \
    -o ravel_output/ravel_output
