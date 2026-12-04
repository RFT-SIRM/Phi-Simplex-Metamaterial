# Package contents

- `README.md` — project overview, headline results, figures and evidence boundary.
- `RUN-MANIFEST.md` — frozen source revisions, model scenario and reproduction commands.
- `docs/UPSTREAM_PROVENANCE.md` — exact source-derived inputs vs new assumptions.
- `docs/HYBRID_MODEL.md` — topology, degrees of freedom, element formulations and load case.
- `docs/RESULTS.md` — numerical results, interpretation and limitations.
- `src/hybrid_model.py` — independent hybrid geometry, structural, mass and dynamic assembly.
- `src/model_comparison.py` — static and harmonic comparison.
- `src/phase_code_hybrid_search.py` — 81-code phase search.
- `src/phi_increment_screen.py` — Phi stiffness-scale screen.
- `src/modal_participation.py` — modal frequency and mass participation.
- `src/damping_sensitivity.py` — assumed damping sensitivity.
- `src/graded_buffer_acoustics.py` — one-dimensional lossless stepped-rod transfer screen.
- `tests/test_hybrid.py` — hybrid geometry, matrix, spectral, damping and energy-balance regression tests.
- `scripts/run_all.sh` — reproducibility entry point; expensive searches can be rerun with `REGENERATE_PARAMETER_SEARCH=1`.
- `scripts/export_hybrid_cad.py` — fused B-rep / STEP / STL export and validation.
- `scripts/generate_figures.py` — seven current report figures.
- `scripts/compile_report.py` — master JSON report generator.
- `scripts/verify_package.py` — package integrity audit.
- `results/` — frozen calculation outputs and machine-readable summaries.
- `figures/` — current topology, transfer, damping, mass, stiffness, modal and buffer screens.
- `cad/e_sg3_phi_hybrid_core_edge_3p1746um.step` — valid single-solid STEP model.
- `cad/e_sg3_phi_hybrid_core_edge_3p1746um.stl` — non-watertight visualization tessellation only.

No `LICENSE`, patent, or source-repository files are included. This archive is intended as a calculation package for review and later placement into the user's target repository; it does not overwrite existing legal or source files.
