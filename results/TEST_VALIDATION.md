# Test validation record

The expanded 71-case suite was validated in two pytest invocations (Python 3.13.5,
2026-12-04):

- 62 remaining regression cases (including separate H⁶ pendant/type-L checks) passed in 23.35 s on the final rerun.
- 9 expanded exact H⁶ theorem/Phi cases passed in 19.87 s on the final rerun (SG2 levels 1–5 and SG3 levels 1–4).
- A sequential invocation of `scripts/validate.sh` hit the execution timeout after the first 62-case partition in one constrained run; the 9-case partition was then run independently and passed. The partitions are the intended validation units.

The split releases large exact-trace temporaries between processes.

| Test group | Cases |
|---|---:|
| SG simplex vertex/edge/cell counts | 7 |
| H⁴ arbitrary-axis exact block sum | 6 |
| H⁶ theorem block law and SG2 Phi sign bridge | 9 |
| H⁶ pendant-neighbour models (I/E0/E1/G), `d=2,3,4` | 12 |
| H⁶ type-L external six-cycle direct trace, `d=2,3,4` | 3 |
| H⁶ type-L weight distinction, `d=2,3,4,5` | 4 |
| Matrix-valued Schur direct-vs-recursive | 12 |
| Zero-flux reduction to the Phi scalar recursion | 4 |
| Boundary Schur SU(2) gauge covariance and spectrum invariance | 3 |
| H⁴/H⁶ mirror invariance and chiral sign reversal | 1 |
| Coupled-system Hermiticity/positivity/Kramers pairing | 9 |
| Explicit face phase-code parameter | 1 |
| **Total** | **71** |

The exact H⁴/H⁶ trace certificates use rational data and exact integer-scaled Gaussian
block products; their final outputs are exact `Fraction` values. The Schur direct-vs-recursive,
gauge-covariance, and coupled eigenvalue checks use NumPy floating-point linear algebra
and are compared against explicit residual tolerances. The expanded 245-point spectral
sweep and 81-code phase search are reproducible scripts, not part of the pytest cases.
The base exact H⁶ theorem/Phi checks include XYZ and rational axes at lower levels;
the extended cases add SG2 levels 4–5 and SG3 levels 3–4 with rational non-orthogonal axes.
The mirror test confirms H⁴ invariance and H⁶ chirality reversal at two finite graph levels.
