# 3. Proposed coupled SG3 / Phi-face resonator architecture

## 3.1 Architecture

The finite model contains:
1. One three-dimensional SG3 tetrahedral core, using the theorem's
   \(K_c=D-A_U\) operator.
2. Four triangular SG2 face panels, one on each tetrahedral face, each using the
   Phi-derived signless SU(2) lift \(K_f=D+A_U\).
3. Three-port interfaces connecting each face panel's three outer corners to the
   corresponding three core face vertices.

Each graph vertex has a two-component complex state, equivalent to four real
coordinates. The core refinement level is `core_m`; each face panel has refinement
level `surf_m`.

The four face panels use phase-shifted XYZ assignments `axis(k+face)` by default,
configurable through four face phase offsets in `{0,1,2}`; the comparison control uses
one common Z axis in every core and panel cell. Each face module exposes exactly three
mechanical ports at the three outer tetrahedral vertices. Its other graph vertices are
internal resonator coordinates; they are not separately bonded to the SG3 core's six
edge-midpoint vertices in this current three-port embodiment.

## 3.2 Energy and dynamic system

For a core edge, the connection energy is
\[
V_c=\frac12\sum_{(u,v)\in E_c}\|x_u-U_{uv}x_v\|^2.
\]
Its stiffness operator is \(D-A_U\).

For a face-panel edge, the signless energy is
\[
V_f=\frac12\sum_{(u,v)\in E_f}\|y_u+U_{uv}y_v\|^2.
\]
Its stiffness operator is \(D+A_U\).

For each face port `p`, use the identity-coordinate interface spring
\[
V_{\mathrm{int}}=\frac{\eta}{2}
\sum_{f=0}^3\sum_{p\in f}\|x_{c(f,p)}-y_{f,p}\|^2,
\qquad \eta>0.
\]

The assembled conservative system is
\[
M\ddot z+Kz=0,\qquad
K=K_c\oplus K_{f_0}\oplus\cdots\oplus K_{f_3}+K_{\mathrm{int}}.
\]
With positive masses and \(\eta>0\), every term is a sum of squares, so \(K\) is
positive semidefinite by construction. The generalized eigenvalues satisfy
\[
Kv_j=\omega_j^2 Mv_j.
\]

The current sweep uses unit dimensionless masses and dimensionless `eta`; there is no
mapping to SI units or a specific constituent material.

## 3.3 Baseline finite system

For `core_m=1`, `surf_m=1`:
- SG3 core: 10 graph vertices;
- each SG2 panel: 6 graph vertices;
- four panels: 24 vertices;
- total: 34 graph vertices;
- 2 complex coordinates / 4 real coordinates per graph vertex;
- 68 complex or 136 real degrees of freedom.

At `surf_m=2`, the system has 280 real DOF; at `surf_m=3`, 712 real DOF.

## 3.4 Sweep results

At \(\theta=1.1\) rad, unit masses, `core_m=1`, the minimum generalized eigenvalue
was swept over `surf_m = 1,2,3` and `eta = 0.05,0.1,0.2,0.5,1.0`. Every row
compares the noncommuting XYZ case with the commuting common-Z control on the **same**
graph and with the same interface coefficient.

Selected results:

| Face level | eta | lambda_min XYZ | lambda_min control | frequency ratio XYZ/control |
|---:|---:|---:|---:|---:|
| 1 | 0.05 | 0.1275261 | 0.1172228 | 1.04302 |
| 1 | 0.20 | 0.2613269 | 0.2521240 | 1.01809 |
| 1 | 1.00 | 0.5091722 | 0.5127550 | 0.99650 |
| 2 | 0.20 | 0.2663430 | 0.2555370 | 1.02093 |
| 3 | 0.20 | 0.2664068 | 0.2554200 | 1.02128 |
| 3 | 1.00 | 0.5502848 | 0.5374802 | 1.01184 |

The noncommuting configuration does not dominate the commuting control uniformly:
at face level 1 and `eta=1`, its lowest eigenvalue is slightly lower. Thus this sweep
shows a tunable spectral response, not a universal performance advantage.

The full 15-row sweep is in `results/coupled_sweep.csv`.

## 3.5 What can and cannot be inferred

Supported by the current calculations:
- the matrix assembly is Hermitian;
- the component connection operators and interface springs are positive semidefinite;
- the coupled spectrum changes with interface stiffness and face refinement;
- the noncommuting and commuting configurations have measurably different spectra;
- the tested SU(2) spectra show Kramers doublets to numerical precision.

Not established:
- tensile strength, yield stress, fatigue strength, fracture toughness or impact resistance;
- Young's or shear modulus;
- buckling limits or load-bearing performance;
- a stable atomistic chemical composition;
- manufacturability at any specified nanometre scale;
- superiority over graphene, diamond, CNT composites, ceramics, metals or any other
  material.

A graph Laplacian eigenvalue is not a tensile-strength value. A design intended to
demonstrate exceptional strength must next be translated into beam/shell geometry or an
atomistic model with constitutive parameters, then evaluated under matched boundary
conditions and failure criteria.


## 3.6 Expanded spectral search and selected resonator setting

The expanded search in `scripts/extended_spectral_sweep.py` evaluates 245 paired
noncommuting/control cases:

- `theta` = 0.35, 0.70, 1.10, pi/2, 2.10, 2.65, pi radians;
- `eta` = 0.02, 0.05, 0.10, 0.20, 0.50, 1.0, 2.0;
- `(core_m, surf_m)` = (1,1), (1,2), (1,3), (2,1), (2,2).

Every pair uses identical topology, unit masses, and interface coefficient. On this
finite grid, 232/245 cases have a larger lowest frequency in the XYZ model than in the
common-Z control. The 13 cases with a ratio below one all occur for `core_m=1`,
`surf_m=1`; thus the frequency shift is not uniform across every design setting.

The largest ratio on this grid is

| Quantity | XYZ noncommuting | Common-Z control |
|---|---:|---:|
| SG3 core level | 2 | 2 |
| SG2 face level | 1 | 1 |
| Rotation angle | pi | pi |
| Interface eta | 0.02 | 0.02 |
| Lowest eigenvalue | 0.5259515963 | 0.4070997197 |
| Lowest frequency | 0.7252252039 | 0.6380436660 |

The frequency ratio is 1.13664, i.e. about a 13.66% shift in this particular
finite resonator model. Enumerating all 81 combinations of four face phase offsets at
this point gives the best code `0202`, with ratio 1.136665; the improvement over the
default `0120` phase code is very small. These are grid-search findings, not a global
optimum proof. The table and full grid are in `results/extended_spectral_sweep.csv`;
phase-code results are in `results/face_phase_code_search.csv`.

This shift characterizes a low-frequency eigenmode of the dimensionless oscillator
network. It is not a strength, hardness, stiffness-in-SI, fracture, fatigue, or buckling
comparison. The current three-port face modules are resonator panels, not a bonded
load-bearing shell. A material-strength claim still requires an explicit continuum or
atomistic geometry, constitutive parameters, failure criteria, and matched benchmarks.


## 3.7 Handedness as a future face-panel control

The latest H⁶ invariant contains an orientation-sensitive triple product. A global
mirror of all SU(2) axes preserves the pairwise H⁴ invariant and the even H⁶
coefficients, but reverses the H⁶ chiral coefficient `b3`. The exact finite checks
are recorded in `results/h6_mirror_chirality_check.json`. This suggests a further
design degree of freedom: independently mirrored face-panel link patterns. That
face-by-face handedness parameter has **not** yet been added to the coupled-system
optimizer, so no performance gain from it is claimed.

## 3.8 Derived isolated-core eighth-frequency moment

For completeness, the isolated-core real four-coordinate stiffness has an exact
frequency-moment consequence of the theorem's SG3 H⁴ law:

\[
\Delta\sum_j\omega_j^8
=-128\left(\frac{\kappa}{M_0}\right)^4
4^{m-1}\sin^2\left(\frac{\theta}{2}\right).
\]

This follows from \(\operatorname{Tr}(\mathcal R(H)^4)=2\operatorname{Tr}(H^4)\)
and \(\omega_j^2\) being the eigenvalues of \((\kappa/M_0)\mathcal R(H)\). It is
not an independent H⁸ theorem and it does not describe the four-panel coupled
system; adding face panels and interface springs changes the moment.
