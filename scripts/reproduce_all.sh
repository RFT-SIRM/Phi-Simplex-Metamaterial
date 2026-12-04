#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Base exact theorem traces, direct/recursive matrix Schur, gauge covariance,
# small coupled spectrum, and graph/figure exports.
# Runs first: it (re)writes results/verification_summary.json, which the
# extended theorem checks below read.
python3 scripts/run_all.py

# Exact high-refinement theorem / Phi bridge certificates.
python3 scripts/extended_theorem_checks.py

# The #37 local-model summary is shipped in results/. The base regression
# partition rechecks all 15 pendant/type-L cases exactly. Regenerate its CSV/JSON
# separately with `python3 scripts/h6_local_models.py` when refreshing those tables.
test -s results/h6_pendant_summary.json

echo "CORE CALCULATION PASS"
echo 'Run separately for the 71 regression cases: bash scripts/validate.sh base ; bash scripts/validate.sh h6'
