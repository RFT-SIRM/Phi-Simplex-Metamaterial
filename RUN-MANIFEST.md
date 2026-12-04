# Reproducibility and run manifest

**Prepared:** 2026-12-04  
**Target repository baseline:** `RFT-SIRM/Phi-Simplex-Metamaterial` commit `64a03720a7eaf4a3a881b86d76507f07a05fa2b2`  
**Research implementation:** independent Python implementation under `src/phi_simplex/`.

## Exact source snapshots reviewed

| Source | Commit / file revision |
|---|---|
| `RFT-SIRM/Evgeny-Theorem` current `main` | `d31b4f09e4628631016e1c851a3bd8ace835c747` |
| Theorem PR #34 | `c68290c1fb5cfd5ca994a9a13cdc8bfa2edb6563` |
| Theorem PR #35 | `58d8b44e74789d334287a848cfb1d972bc412b9a` |
| Theorem PR #36 | `0beff8336e536f2b05a253186c80b62fb3be989a` |
| Theorem PR #37 | `d31b4f09e4628631016e1c851a3bd8ace835c747` |
| `RFT-SIRM/Phi-Genesis` current `main` | `268188811f076e2efdcaeeb946a7a2e5402dcf78` |

Key source material was read from the exact current files and commit diffs, including:
`docs/SG3D_H4_DEFECT.md`, `docs/SG_SIMPLEX_H4_PROOF.md`,
`docs/SG3D_H6_DEFECT.md`, `docs/SG3D_H6_BLOCK_LAW.md`,
`docs/SG3D_H6_TYPE_RULE.md`, `computational/sg_simplex_h6_block_law.py`,
`computational/sg_simplex_h6_corner_model.py`,
`formalization/EvgenyTheorem/SimplexAxisTrace.lean`,
`formalization/EvgenyTheorem/SimplexAxisPairs.lean`,
`PhiGenesis/SpectralGap/SchurBoundary.lean`,
`PhiGenesis/SpectralGap/SchurCornerResponse.lean`,
`PhiGenesis/SpectralGap/SchurBridge.lean`,
`PhiGenesis/SpectralGap/SignedGaugeEnergy.lean`, and
`PhiGenesis/SpectralGap/SignedLaplacianMatrix.lean`.

## Verification records

The exact and numerical checks have different proof status and are deliberately
reported separately.

| Verification | Cases | Method / result |
|---|---:|---|
| SG2/SG3 H⁴ block identity | 6 | Exact rational traces; zero residual at all nodes |
| SG2/SG3 H⁶ base theorem law | 10 | Exact rational traces; 13 rational angle nodes per case |
| Additional H⁶ levels | 4 | SG2 levels 4–5 and SG3 levels 3–4; exact rational traces |
| H⁶ theorem-to-Phi sign map | 8 | Exact rational traces for the SG2 signless lift; finite-level scope only |
| #37 pendant-corner local models | 12 | Exact rational trace comparison for I/E0/E1/G, dimensions 2–4 |
| #37 type-L external six-cycle | 3 | Exact rational trace comparison for dimensions 2–4 |
| Matrix Schur direct vs recursive | 12 | Maximum Frobenius residual `5.4392e-16` |
| Matrix Schur local-gauge covariance | 3 | Maximum boundary covariance residual `6.4569e-16`; spectrum residual `2.1943e-14` |
| Phi scalar recursion reduction | 4 | Maximum residual `6.2063e-17` |
| H⁴/H⁶ mirror/chirality relation | 1 | Exact finite SG2/SG3 coefficient check; `b3` reverses sign |
| Coupled Hermiticity/PSD/Kramers checks | 9 | Floating-point checks within stated tolerances |
| Expanded paired spectral grid | 245 | Numeric finite grid, five `(core_m,surf_m)` combinations |
| Four-face phase-code enumeration | 81 | Exhaustive over offsets in `{0,1,2}^4` for one selected point |

The 71 pytest cases are run in two independent processes to release exact-trace
integer temporaries: 62 tests excluding the expanded H⁶ theorem parameter group,
then 9 tests for that group. The recorded runs were `62 passed` and `9 passed`.
This is a partitioned validation, not a single-process 71-test run.

## Numerical headline and scope

On the tested 245-point dimensionless oscillator grid, the maximum lowest-frequency
ratio was `1.1366388267482352` for XYZ versus common-Z. The separate 81-code phase
search produced a best code `0202` with ratio `1.1366650559797198` at the selected
parameter point. This is a spectral-frequency shift of a finite resonator network,
not a mechanical-strength result and not a global optimum proof.

The model has no atomistic composition, calibrated geometry, SI constitutive law,
continuum finite-element stress solution, yield/fracture/fatigue/buckling criteria,
manufacturing study or experimental specimen. No strength or material-superiority
claim is established.

## Reproduction commands

From the repository root:

```bash
python3 -m pip install -r requirements.txt
bash scripts/reproduce_all.sh
bash scripts/run_design_search.sh
bash scripts/validate.sh base
bash scripts/validate.sh h6
python3 scripts/verify_package.py
# Terminal application of the ZIP and publication from the target repo:
cd "$HOME/Downloads/Phi-Simplex-Metamaterial"
unzip -o "$HOME/Downloads/Phi-Simplex-Metamaterial-research-20261204.zip" -d .
bash scripts/publish_pr.sh
```

For a fresh regeneration of the #37 local-model result tables, run
`python3 scripts/h6_local_models.py` separately. `reproduce_all.sh` is the core
calculation aggregator; `run_design_search.sh` is the longer parameter search. The
pytest partitions are intentionally separate to release exact-trace temporaries.
