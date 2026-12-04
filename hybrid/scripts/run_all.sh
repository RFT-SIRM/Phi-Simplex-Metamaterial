#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

# The 81-code phase enumeration is intentionally opt-in: it is the expensive
# search. Its frozen result files are shipped with this research package.
if [[ "${REGENERATE_PARAMETER_SEARCH:-0}" == "1" ]]; then
  python3 src/phi_increment_screen.py
  python3 src/phase_code_hybrid_search.py
else
  test -s results/phi_increment_sensitivity.json
  test -s results/phase_code_hybrid_search.json
  test -s results/phase_code_hybrid_search.csv
  echo "Using the included, completed Phi scale/81-code search results."
fi

python3 scripts/export_hybrid_cad.py
python3 src/model_comparison.py
python3 src/modal_participation.py
python3 src/damping_sensitivity.py
python3 src/graded_buffer_acoustics.py
python3 scripts/generate_figures.py
python3 scripts/compile_report.py
python3 -m pytest -q tests
python3 scripts/verify_package.py
