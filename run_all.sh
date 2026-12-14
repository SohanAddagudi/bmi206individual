#!/bin/sh
# Runs the whole analysis (about 10 min) and writes results/ and figures/
# Usage: ./run_all.sh [python]      (default: .venv/bin/python)
set -e
cd "$(dirname "$0")"
PY="${1:-$PWD/.venv/bin/python}"
cd analysis
for s in 01_centralities 02_correlations 03_conservation 04_classify 05_transfer 06_figures; do
    echo "== $s"
    "$PY" "$s.py"
done
