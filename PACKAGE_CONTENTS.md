# Package contents

- `src/phi_simplex/model.py` — independent exact/numeric implementation.
- `tests/test_research.py` — 71 regression tests.
- `scripts/run_all.py` — exact theorem checks, Schur tests, coupled sweep, CSV/JSON export and figure reproduction.
- `scripts/extended_theorem_checks.py` — extra exact H⁶ theorem/Phi cases at SG2 levels 4–5 and SG3 levels 3–4.
- `scripts/h6_local_models.py` — the latest #37 pendant-neighbour and type-L external six-cycle exact traces.
- `scripts/extended_spectral_sweep.py` — 245-case expanded angle/interface/core/face sweep.
- `scripts/optimize_face_phase_codes.py` — exact enumeration of 81 face phase codes at the selected spectral point.
- `scripts/reproduce_all.sh` — exact theorem extensions and core Schur/spectral calculation.
- `scripts/run_design_search.sh` — expanded 245-point spectral grid and 81-code phase search.
- `scripts/validate.sh base|h6` — one partition per process, with bounded BLAS threads.
- `scripts/verify_package.py` — fast integrity audit of result counts, figures, scripts and metadata.
- `scripts/publish_pr.sh` — local Terminal workflow: preflight, extract, verify, test, commit, push, PR, checks, and merge after green checks.
- `PR_DESCRIPTION.md` — prepared pull-request body.
- `.github/workflows/research.yml` — Python 3.13 CI validation on push and pull request.
- `RUN-MANIFEST.md` — exact upstream SHAs, run counts, result scope and reproduction map.
- `docs/01-THEOREM-TO-PHI.md` — source theorem to Phi design derivation.
- `docs/02-OPERATOR-CONVENTIONS.md` — model/sign/proof boundary separation.
- `docs/03-MATERIAL-ARCHITECTURE.md` — coupled model and performance limitations.
- `docs/PROVENANCE.md` — exact upstream source paths and proof boundaries.
- `PATENT-STATUS-ADDENDUM.md` — updated GitHub disclosure status.
- `results/` — base and extended exact H⁶ certificates, block counts, direct/recursive and gauge-covariant Schur residuals, baseline and expanded sweeps, and phase-code search.
- `figures/` — topology, theorem coefficients, block counts, Schur residuals and spectral heatmaps.

The archive is designed to be extracted over the existing repository root. It does not
replace the existing `LICENSE` or `PATENT.md`; it adds a dated patent-status addendum.
