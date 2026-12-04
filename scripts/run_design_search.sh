#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

python3 scripts/extended_spectral_sweep.py
python3 scripts/optimize_face_phase_codes.py

echo "DESIGN SEARCH PASS"
