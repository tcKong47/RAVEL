#!/bin/bash
set -euo pipefail

# Run from run_demo: bash 02_evaluation/eval.sh
# Optional example: bash 02_evaluation/eval.sh --breakpoint-tolerance 1000
# Draws overall P/R/F1 bars and a Recall heatmap; use --no-plot for TSV only.
python3 -B 02_evaluation/eval.py "$@"
