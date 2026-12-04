# Run manifest — E-SG3 / Phi-SG2 hybrid

**Snapshot:** 2026-12-04  
**Workspace:** standalone sandbox calculation package  
**Source repositories:** read-only; neither upstream repository was modified.

## Frozen upstream revisions

| Repository | Commit | Used for |
|---|---|---|
| `RFT-SIRM/Evgeny-SG3-Nanomaterial` | `5b68d80e6dd4647d653d1a4e75f8f0dd702620fa` | SG3 graph, finite-radius core geometry, frame formulation, graded-interface reference and material-scenario provenance |
| `RFT-SIRM/Phi-Simplex-Metamaterial` | `e3a9db9e06d8b2886b9f5f27b7f122331f5deaa9` | SG2 graph, SU(2) link convention, `Q+ = D + A_U`, phase parameters and Phi spectral evidence |

The hybrid code is a separate implementation in `src/hybrid_model.py`. No upstream code repository is cloned into or changed by this package; source details were read from the exact files at the commits above.

## Selected calculation scenario

- SG3 core level 1: 10 vertices / 24 members.
- Four level-1 SG2 panels: 6 vertices / 9 members per panel.
- Twelve core-to-panel corner connector paths, eight tapered segments per path.
- Core tetrahedron edge: 3.174603 µm; buffer path length: 1.587302 µm.
- Core member diameter: 300 nm; panel member diameter: 150 nm.
- SU(2) rotation angle: pi; selected four-panel phase code: `1122`.
- Relative Phi resonator mass allocation: 20% of each panel's modelled mass.
- Phi stiffness scale: 0.0003, selected by finite frequency-grid screening; not calibrated to a manufactured flexure.
- Parent material scenario: E = 300 GPa, nu = 0.20, density = 4.95 g/cm³. These are hypothetical inputs copied from the upstream E-SG3 HEC screening context, not measured properties of an E-SG3 specimen.
- Modal damping scenarios: 1%, 2%, 5%; none are measured.

## Reproduction

Install `requirements.txt`. The ordinary run reuses the included completed 81-code phase search and Phi stiffness-scale screen, and regenerates the downstream calculations:

```bash
python3 scripts/run_all.sh
```

To rerun the more expensive Phi stiffness-scale and all-81 phase-code screens:

```bash
REGENERATE_PARAMETER_SEARCH=1 python3 scripts/run_all.sh
```

A fast integrity audit that does not rerun the finite-element or parameter calculations:

```bash
python3 scripts/verify_package.py
```

## Recorded outputs

- `results/hybrid_summary.json`: compiled master report.
- `results/hybrid_model_comparison.csv`: 260-point harmonic response data.
- `results/phase_code_hybrid_search.csv` / `.json`: all 81 phase codes.
- `results/damping_sensitivity.json`: 1%, 2%, 5% assumed damping cases.
- `results/modal_participation.json`: first 16 modes and component mass partitions.
- `results/graded_buffer_acoustics.csv` / `.json`: 1-D lossless stepped-rod screen.
- `results/hybrid_cad_export.json`: STEP/STL validation metadata.
- `cad/*.step`: fused hybrid B-rep exchange geometry.
- `cad/*.stl`: non-watertight visualization tessellation only.

## Verification

- Hybrid test file: 12 tests; a complete run reported `12 passed`.
- `scripts/verify_package.py`: `PACKAGE AUDIT: PASS` after the final result regeneration.
- STEP: single valid solid, STEP re-import valid, relative volume round-trip error approximately 1.03e-4.
- STL: explicitly non-watertight; not for manufacturing or printing.
- Source Phi package's own recorded 71-case suite is separate evidence and is not counted as 71 hybrid tests.

## Evidence boundary

This is a reduced-order finite-cell / harmonic research screen, not a qualified material. It does not contain transient impact/shock, ballistic, nonlinear contact, fracture, fatigue, buckling, delamination, measured damping, measured material properties or physical tests. The current static stiffness efficiency is worse than the same-mass thicker-core diagnostic; the graded connector is too short to act as a meaningful impedance gradient in the main MHz band. All such limitations are itemized in `docs/RESULTS.md` and `results/hybrid_summary.json`.
