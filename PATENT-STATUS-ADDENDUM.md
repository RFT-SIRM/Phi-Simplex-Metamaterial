# Patent disclosure status addendum — 2026-12-04

This addendum updates the preliminary status table in the original `PATENT.md` after
the first theorem-to-Phi research package was assembled. It does not represent a patent
application or a patent grant, and it does not enlarge any claim beyond the evidence
listed here.

## Newly completed finite-model work

| Item | Updated status |
|---|---|
| SG3 H⁴ operator trace | Independently reproduced by exact rational arithmetic for `d=3`, levels 1–3, non-orthogonal rational axes |
| SG2 H⁴ operator trace | Independently reproduced by exact rational arithmetic for `d=2`, levels 1–3, non-orthogonal rational axes |
| SG3 H⁶ theorem block law | Independently checked by exact rational arithmetic for `d=3`, levels 1–2 with XYZ and rational axes, and levels 3–4 with rational non-orthogonal axes |
| SG2 H⁶ / Phi sign-convention bridge | Checked exactly at 13 rational angle nodes for levels 1–3 with XYZ and rational axes, and levels 4–5 with rational non-orthogonal axes; the tested coefficient map is `(a0,a1,b3) -> (a0,-a1,-b3)` |
| H⁶ mirror/chirality invariant | Exact rational trace fits confirm that an improper mirror preserves H⁴ and the H⁶ pair coefficients while reversing the H⁶ triple-product coefficient for SG2 `d=2,m=3` and SG3 `d=3,m=2` |
| H⁶ glued-corner model | The latest theorem's pendant-neighbour interpretation was independently checked exactly for `d=2,3,4`, types I/E0/E1/G; type L's separate external six-cycle was also checked directly for `d=2,3,4` |
| Matrix-valued SG2 three-port response | Implemented as a 6×6 complex Schur matrix and checked against direct finite-graph elimination at levels 0–3; boundary Schur covariance under independent vertex-wise SU(2) gauges checked at levels 1–3 |
| Zero-connection Phi limit | The matrix recursion reduces numerically to the existing scalar Phi-Genesis `a,b` recursion |
| SG3 core + four SG2 face panels | Dimensionless finite stiffness/mass matrix assembled; finite generalized spectrum calculated for face levels 1–3; 245 paired angle/interface/refinement points and 81 face-phase codes explored |
| Numerical verification suite | 71 regression cases validated in two pytest processes (62 + 9); exact H⁶ traces use integer-scaled Gaussian blocks and final exact rational division |

## Still not established

- A continuum or atomistic constitutive model.
- Material composition, lattice constants, or fabrication process.
- CAD geometry suitable for fabrication.
- Young's modulus, yield stress, tensile strength, fracture toughness, fatigue life,
  impact resistance, or buckling resistance.
- Comparative performance against any commercial or scientific material.
- A patentability or freedom-to-operate opinion.

The finite model is a coupled resonator-network architecture. Its spectral response is
not a measurement or prediction of tensile strength. The original 15-point sweep and the
expanded 245-point sweep both include cases where the noncommuting configuration does not
raise the lowest frequency. A higher first resonance does not establish a stronger solid.

The exact tables, scripts, figures, and test reports supporting these updated statements
are in `results/`, `src/`, `scripts/`, `tests/`, and `figures/`. The upstream snapshot SHAs
and reproducibility boundary are recorded in `RUN-MANIFEST.md`.

## Clarification of the eighth-frequency-moment expression

The isolated-SG3 eighth-frequency-moment formula already written in the original
`PATENT.md` is a derived consequence of the SG3 H⁴ trace defect and the realification
identity. It follows from \(\operatorname{Tr}(\mathcal R(H)^4)=2\operatorname{Tr}(H^4)\)
and the mass/stiffness scaling \(K=\kappa\mathcal R(H)\), \(M=M_0I\). It is not
being represented as a separately proved H⁸ theorem. It applies only to the isolated
SG3 core; the coupled SG3/four-panel matrix requires its own fourth stiffness-moment
calculation. The theorem's all-level SG3 H⁴ proof boundary is unchanged: written
structural proof plus exact finite certificates, not a full Lean graph theorem.
