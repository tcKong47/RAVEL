#!/bin/bash
set -euo pipefail

# Run from run_demo: bash install_dependencies.sh
# Optional environment name: bash install_dependencies.sh ravel_demo
# Requires an existing Conda installation; no sudo or mamba is used.
# Package sources: https://bioconda.github.io/recipes/hifiasm/README.html
#                  https://conda-forge.org/

if [[ "${1:-}" == "--help" || "${1:-}" == "-h" ]]; then
    echo "Usage: bash install_dependencies.sh [environment_name]"
    echo "Default environment: ravel. Existing named environments are updated."
    exit 0
fi
if (( $# > 1 )); then
    echo "ERROR: Usage: bash install_dependencies.sh [environment_name]" >&2
    exit 2
fi

ENV_NAME="${1:-ravel}"
if [[ ! "$ENV_NAME" =~ ^[A-Za-z0-9_][A-Za-z0-9_.-]*$ || "$ENV_NAME" == "base" ]]; then
    echo "ERROR: Use a named environment such as ravel, not base or a directory path." >&2
    exit 2
fi
if ! command -v conda >/dev/null 2>&1; then
    echo "ERROR: Conda is not available. Install Miniforge/Miniconda and reopen the terminal first." >&2
    exit 1
fi
if [[ "$(uname -s)" != "Linux" || "$(uname -m)" != "x86_64" ]]; then
    echo "ERROR: This RAVEL build targets Linux x86_64 (including WSL)." >&2
    exit 1
fi

# All external Python imports in run_demo and tests are covered here.
# Simulation and numerical evaluation otherwise use the Python standard library.
PACKAGES=(
    "python=3.12"
    pysam
    numpy
    matplotlib-base
    "hifiasm=0.25.0"
    minimap2
    samtools
    gzip
    # RAVEL and its bundled HTSlib build dependencies.
    c-compiler
    cxx-compiler
    make
    autoconf
    automake
    pkg-config
    zlib
    bzip2
    liblzma-devel
    libdeflate
    libcurl
    openssl
)

# Do not modify the user's global channel configuration.
ENVIRONMENTS="$(conda env list)"
if awk -v name="$ENV_NAME" '$1 == name { found = 1 } END { exit !found }' <<< "$ENVIRONMENTS"; then
    ACTION=install
else
    ACTION=create
fi
echo "Installing RAVEL dependencies into Conda environment: $ENV_NAME"
conda "$ACTION" --yes --name "$ENV_NAME" \
    --override-channels --strict-channel-priority \
    -c conda-forge -c bioconda \
    "${PACKAGES[@]}"

echo "Checking Python packages and headless plotting..."
conda run --no-capture-output --name "$ENV_NAME" python -c '
import io
import sys
import numpy
import pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
figure, axes = plt.subplots()
axes.plot([0, 1], [0, 1])
figure.savefig(io.BytesIO(), format="png")
plt.close(figure)
print("Python:", sys.version.split()[0])
print("pysam:", pysam.__version__)
print("numpy:", numpy.__version__)
print("matplotlib:", matplotlib.__version__)
'

echo "Checking bioinformatics tools..."
conda run --no-capture-output --name "$ENV_NAME" hifiasm --version
conda run --no-capture-output --name "$ENV_NAME" minimap2 --version
conda run --no-capture-output --name "$ENV_NAME" samtools --version
conda run --no-capture-output --name "$ENV_NAME" bash -c '
set -euo pipefail
"${CC:-gcc}" --version >/dev/null
"${CXX:-g++}" --version >/dev/null
make --version >/dev/null
gzip --version >/dev/null
echo "Compiler, make and gzip checks passed."
'

echo
echo "Installation completed. Activate the environment in your current terminal:"
echo "  conda activate $ENV_NAME"
echo
echo "Then run the demo scripts from run_demo, for example:"
echo "  bash 02_evaluation/eval.sh"
echo "  bash 03_local_reassembly/run.sh"
