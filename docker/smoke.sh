#!/bin/sh
# Image smoke test (CONVENTIONS.md, Image rule). Runs at build time and again in CI without the
# entrypoint, as a non-root user, the way Singularity runs tasks. Lists every tool the
# pipeline calls and imports every Python package bin/ uses.
set -eu
ps --version >/dev/null   # Nextflow task metrics
bash --version >/dev/null
python --version
command -v GWAMA >/dev/null
GWAMA --version 2>&1 | grep -q "GWAMA" || { echo "GWAMA did not start"; exit 1; }
python -c "import numpy, pandas, scipy, matplotlib; from neat_plots.manhattan_plot import ManhattanPlot"
echo "smoke ok"
