#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

case "${1:-}" in
  base)
    python3 -m pytest -q tests/test_research.py -k 'not h6_theorem_block_law_and_phi_projection_exact'
    ;;
  h6)
    python3 -m pytest -q tests/test_research.py -k 'h6_theorem_block_law_and_phi_projection_exact'
    ;;
  *)
    echo "Usage: bash scripts/validate.sh {base|h6}" >&2
    echo "Run each partition as a separate command/process." >&2
    exit 2
    ;;
esac
