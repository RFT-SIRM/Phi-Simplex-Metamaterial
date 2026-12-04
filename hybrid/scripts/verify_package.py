#!/usr/bin/env python3
"""Audit the sandbox hybrid deliverable without rerunning the expensive screens."""
from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
SRC = ROOT / "src"
FIG = ROOT / "figures"
CAD = ROOT / "cad"
SHA_FILE = ROOT / "SHA256SUMS"

required = [
    "hybrid_cad_geometry.json",
    "hybrid_cad_export.json",
    "hybrid_model_comparison.json",
    "hybrid_model_comparison.csv",
    "phi_increment_sensitivity.json",
    "phase_code_hybrid_search.json",
    "phase_code_hybrid_search.csv",
    "damping_sensitivity.json",
    "modal_participation.json",
    "graded_buffer_acoustics.json",
    "graded_buffer_acoustics.csv",
    "hybrid_summary.json",
]


def fail(msg: str) -> None:
    print(f"PACKAGE AUDIT: FAIL — {msg}", file=sys.stderr)
    sys.exit(1)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_sha256sums(path: Path) -> dict[str, str]:
    if not path.is_file():
        fail(f"missing SHA256SUMS at {path}")
    entries: dict[str, str] = {}
    for lineno, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            fail(f"SHA256SUMS line {lineno}: expected '<hash> <path>', got {raw!r}")
        digest, rel = parts
        if len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest.lower()):
            fail(f"SHA256SUMS line {lineno}: invalid sha256 digest {digest!r}")
        rel_norm = rel[2:] if rel.startswith("./") else rel
        if rel_norm in ("SHA256SUMS", "./SHA256SUMS"):
            continue
        if rel_norm in entries:
            fail(f"SHA256SUMS: duplicate path {rel_norm!r}")
        entries[rel_norm] = digest.lower()
    if not entries:
        fail("SHA256SUMS contains no usable entries")
    return entries


def verify_sha256sums() -> int:
    expected = load_sha256sums(SHA_FILE)
    checked = 0
    missing = []
    mismatch = []
    for rel, want in sorted(expected.items()):
        path = ROOT / rel
        if not path.is_file():
            missing.append(rel)
            continue
        got = sha256_file(path)
        if got != want:
            mismatch.append((rel, want, got))
        else:
            checked += 1
    if missing:
        fail(f"SHA256SUMS lists missing files: {missing}")
    if mismatch:
        lines = [f"  {r}: expected {w} got {g}" for r, w, g in mismatch]
        fail("SHA256 mismatch:\n" + "\n".join(lines))
    declared_roots = ("results/", "figures/", "cad/", "scripts/", "src/", "tests/")
    unexpected = []
    for p in ROOT.rglob("*"):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT).as_posix()
        if rel == "SHA256SUMS":
            continue
        if any(rel.startswith(prefix) for prefix in declared_roots):
            if rel not in expected:
                if "__pycache__" in rel or rel.endswith((".pyc", ".pyo")):
                    continue
                unexpected.append(rel)
    if unexpected:
        fail(f"files present under audited trees but absent from SHA256SUMS: {unexpected}")
    print(f"SHA256: verified {checked} files against SHA256SUMS")
    return checked


def main() -> None:
    missing = [x for x in required if not (RES / x).is_file()]
    if missing:
        fail(f"Missing result files: {missing}")

    comp = json.loads((RES / "hybrid_model_comparison.json").read_text())
    assert comp["scenario"]["phase_code"] == "1122"
    assert abs(comp["scenario"]["phi_stiffness_scale"] - 0.0003) < 1e-12
    assert len(list(csv.DictReader((RES / "hybrid_model_comparison.csv").open()))) == 260

    nc = comp.get("numerical_checks", {})
    if "M_cholesky_success" not in nc:
        fail("hybrid_model_comparison.json missing numerical_checks.M_cholesky_success")
    if nc["M_cholesky_success"] is not True:
        fail("recorded M_cholesky_success is not True")

    phase = json.loads((RES / "phase_code_hybrid_search.json").read_text())
    assert len(phase["all_81"]) == 81
    assert phase["best_robust"]["phase_code"] == "1122"
    assert len(list(csv.DictReader((RES / "phase_code_hybrid_search.csv").open()))) == 81

    modal = json.loads((RES / "modal_participation.json").read_text())
    assert len(modal["cases"]) >= 12
    assert modal["cases"][3]["mass_row_partition_fraction"]["Phi_relative_resonators"] > 0.95

    D = json.loads((RES / "damping_sensitivity.json").read_text())
    assert [x["target_modal_damping_ratio"] for x in D["cases"]] == [0.01, 0.02, 0.05]
    assert all(any(b["min_dB"] >= 3 for b in x["bands_ge_3dB"]) for x in D["cases"])

    ac = json.loads((RES / "graded_buffer_acoustics.json").read_text())
    assert ac["max_lossless_energy_balance_error"] < 1e-10

    exp = json.loads((RES / "hybrid_cad_export.json").read_text())
    assert exp["hybrid_union_valid"] and exp["hybrid_solid_count"] == 1
    assert exp["cad_export"]["step_reimport_valid"]
    assert not exp["cad_export"]["stl_watertight"]

    figs = [
        "hybrid_topology.png",
        "phi_resonator_transfer.png",
        "damping_band_sensitivity.png",
        "hybrid_mass_budget.png",
        "static_stiffness_tradeoff.png",
        "buffer_reflection_screen.png",
        "modal_participation.png",
    ]
    if not all((FIG / x).is_file() for x in figs):
        fail(f"missing figures among {figs}")

    step = list(CAD.glob("*.step")) + list(CAD.glob("*.STEP"))
    if not step:
        fail("no STEP file under cad/")
    stl = list(CAD.glob("*.stl")) + list(CAD.glob("*.STL"))
    if not stl:
        fail("no STL file under cad/")

    import py_compile
    for p in SRC.glob("*.py"):
        py_compile.compile(str(p), doraise=True)
    for p in RES.glob("*.json"):
        json.loads(p.read_text())

    n_sha = verify_sha256sums()

    print("PACKAGE AUDIT: PASS")
    print(
        "required results:", len(required),
        "phase cases:", len(phase["all_81"]),
        "modal cases:", len(modal["cases"]),
        "figures:", len(figs),
        "sha256 files:", n_sha,
    )


if __name__ == "__main__":
    main()
