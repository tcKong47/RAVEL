#!/bin/bash
set -euo pipefail

# Run from run_demo: bash run_demo.sh
# Remove generated results: bash run_demo.sh clean (data/ and 01_simulation/ are untouched).
# One-time setup (run these in your terminal first):
# bash install_dependencies.sh
# conda activate ravel
# make -C .. -j8

if (( $# > 1 )) || [[ "${1:-}" != "" && "${1:-}" != "clean" ]]; then
    echo "Usage: bash run_demo.sh [clean]" >&2
    exit 2
fi
if [[ ! -f ravel.sh || ! -f 02_evaluation/eval.sh || ! -f 03_local_reassembly/run.sh ]]; then
    echo "ERROR: Run this script from the run_demo directory." >&2
    exit 2
fi

if [[ "${1:-}" == "clean" ]]; then
    python3 - <<'PY'
from pathlib import Path
import shutil

root = Path.cwd().resolve()
protected = [(root / name).resolve() for name in ('data', '01_simulation')]
removed = 0

def clean(path):
    global removed
    target = path.resolve()
    # Protect both input directories, aliases into them, and their ancestors.
    if any(target == directory or directory in target.parents or target in directory.parents
           for directory in protected):
        print('Protected:', path.relative_to(root))
        return
    if path.is_symlink():
        path.unlink()  # Never traverse a symlink to an external directory.
    elif path.is_dir():
        shutil.rmtree(path)
    elif path.exists():
        path.unlink()
    else:
        return
    removed += 1
    print('Removed:', path.relative_to(root))

# RAVEL output and run log.
for name in ('ravel_output', 'ravel.log', '__pycache__'):
    clean(root / name)

# Includes repeat-run directories such as results_run2; never traverse protected directories.
for name in ('02_evaluation', '03_local_reassembly'):
    stage = root / name
    if stage.is_symlink():
        print('Skipped linked stage directory:', name)
        continue
    for pattern in ('results*', '__pycache__', '*.pyc'):
        for path in stage.glob(pattern):
            clean(path)

print(f'Clean completed: {removed} output paths removed.')
PY
    exit 0
fi

# Use the supplied assembly, reads, BAM and simulation truth in data/.

# ==================== RAVEL detection ====================
# Save the full log and show a compact, live summary on screen.
if bash ravel.sh 2>&1 | tee ravel.log | awk '
    /^\[Ravel\]/ || /^(Assembly|Alignments|Output prefix):/ {
        print
        fflush()
    }
    /^\[Classification summary[[:space:]]*\]/ {
        sub(/^\[Classification summary[[:space:]]*\][[:space:]]*/, "Results: ")
        print
        fflush()
    }
    /^\[Run summary[[:space:]]*\]/ {
        sub(/^\[Run summary[[:space:]]*\][[:space:]]*/, "[Run summary] ")
        print
        print ""
        fflush()
    }
'; then
    :
else
    status=$?
    echo "ERROR: RAVEL failed; see ravel.log. Last log lines:" >&2
    tail -n 20 ravel.log >&2
    exit "$status"
fi

# ==================== 02 Evaluation ====================
# Overall Precision/Recall/F1, original truth-type Recall and combined figure.
bash 02_evaluation/eval.sh

# ==================== 03 Local reassembly ====================
# Requires hifiasm, minimap2 and pysam in the activated environment.
# For a repeat run, choose a new output directory, for example:
# bash 03_local_reassembly/run.sh --outdir 03_local_reassembly/results_run2
bash 03_local_reassembly/run.sh
