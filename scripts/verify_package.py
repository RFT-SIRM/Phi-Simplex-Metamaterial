#!/usr/bin/env python3
"""Fast integrity audit for the generated research package; no heavy recomputation."""
from __future__ import annotations

import ast
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

required = [
    "README.md", "RUN-MANIFEST.md", "PATENT-STATUS-ADDENDUM.md",
    ".github/workflows/research.yml", "src/phi_simplex/model.py",
    "tests/test_research.py", "PR_DESCRIPTION.md", "scripts/publish_pr.sh", "results/verification_summary.json",
    "results/extended_spectral_summary.json", "results/h6_extended_exact_summary.json",
    "results/h6_pendant_summary.json", "results/h6_mirror_chirality_check.json",
    "results/face_phase_code_summary.json", "scripts/reproduce_all.sh",
    "scripts/run_design_search.sh", "scripts/validate.sh",
]
missing = [p for p in required if not (ROOT / p).is_file()]
assert not missing, f"Missing required files: {missing}"

summary = json.loads((ROOT / "results/verification_summary.json").read_text())
checks = summary["checks"]
assert summary["source_commit"] == "d31b4f09e4628631016e1c851a3bd8ace835c747"
assert len(summary["source_commits_reviewed"]) == 4
assert checks["h4_exact_cases"] == 6 and checks["h4_all_exact_zero"]
assert checks["h6_combined_exact_cases"] == 14 and checks["h6_all_exact_zero"]
assert checks["h6_phi_sign_map_exact_cases_total"] == 8
assert checks["h6_extended_all_exact_zero"] and checks["h6_extended_phi_sign_map_all_exact_zero"]
assert checks["h6_local_model_exact_cases"] == 15
assert checks["h6_pendant_corner_exact_cases"] == 12
assert checks["h6_type_L_exact_cases"] == 3
assert checks["h6_mirror_chirality_exact_check"]
assert checks["matrix_schur_cases"] == 12
assert checks["matrix_schur_gauge_covariance_cases"] == 3
assert checks["matrix_schur_max_frobenius_residual"] < 1e-12
assert checks["matrix_schur_max_gauge_covariance_residual"] < 1e-12
assert checks["phi_scalar_reduction_max_residual"] < 1e-12

ext = json.loads((ROOT / "results/extended_spectral_summary.json").read_text())
assert sum(v["rows"] for v in ext["cases"].values()) == 245
assert all(v["all_min_eigenvalues_nonnegative_within_1e-10"] for v in ext["cases"].values())
phase = json.loads((ROOT / "results/face_phase_code_summary.json").read_text())
assert phase["codes_tested"] == 81
assert phase["best"]["face_phase_shifts"] == "0202"
assert abs(phase["best"]["frequency_ratio"] - 1.1366650559797198) < 1e-12

expected_csv_rows = {
    "h4_exact_checks.csv": 6,
    "h6_exact_checks.csv": 10,
    "h6_extended_exact_checks.csv": 4,
    "h6_pendant_corner_checks.csv": 15,
    "matrix_schur_checks.csv": 12,
    "matrix_schur_gauge_checks.csv": 3,
    "phi_scalar_limit_checks.csv": 4,
    "coupled_sweep.csv": 15,
    "extended_spectral_sweep.csv": 245,
    "face_phase_code_search.csv": 81,
}
for name, expected_rows in expected_csv_rows.items():
    with (ROOT / "results" / name).open(newline="") as f:
        actual = sum(1 for _ in csv.DictReader(f))
    assert actual == expected_rows, (name, actual, expected_rows)

figures = sorted((ROOT / "figures").glob("*.png"))
assert len(figures) == 6 and all(p.stat().st_size > 10_000 for p in figures)

# Parse every Python file without generating __pycache__ bytecode.
python_files = sorted(ROOT.rglob("*.py"))
for path in python_files:
    if any(part in {".pytest_cache", "__pycache__", ".venv"} for part in path.parts):
        continue
    ast.parse(path.read_text(encoding="utf-8"), filename=str(path))

# Source/config formatting hygiene. Markdown is excluded because two trailing
# spaces are a valid, intentional hard line break in CommonMark.
trailing = []
for path in ROOT.rglob("*"):
    if not path.is_file() or any(part in {".pytest_cache", "__pycache__", ".venv"} for part in path.parts):
        continue
    if path.suffix not in {".py", ".sh", ".yml", ".json", ".csv"}:
        continue
    lines = path.read_text(encoding="utf-8").splitlines()
    trailing.extend(f"{path.relative_to(ROOT)}:{n}" for n, line in enumerate(lines, 1) if line.endswith((" ", "\t")))
assert not trailing, f"Trailing whitespace: {trailing[:20]}"

# The archive deliberately excludes the pre-existing legal files so extraction over
# the target repository preserves them; checksums must not list either path.
checksum_text = (ROOT / "CHECKSUMS.sha256").read_text() if (ROOT / "CHECKSUMS.sha256").exists() else ""
assert not any(line.endswith("  LICENSE") or line.endswith("  PATENT.md") for line in checksum_text.splitlines())

print("PACKAGE AUDIT PASS")
print(f"Python files parsed: {len(python_files)}")
print(f"CSV tables verified: {len(expected_csv_rows)}")
print(f"Figures verified: {len(figures)}")
print("H4 exact cases: 6")
print("H6 exact cases (base + extended): 14")
print("H6 Phi sign-map cases: 8")
print("H6 #37 local cases: 15 (12 pendant + 3 type-L)")
print("Schur direct/recursive cases: 12")
print("Expanded spectral points: 245")
print("Face phase codes: 81")
print("Existing LICENSE/PATENT excluded from archive/checksum: PASS")
