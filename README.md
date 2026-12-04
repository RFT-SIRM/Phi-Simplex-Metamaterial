# Phi-Simplex Metamaterial — theorem-driven research package

**Snapshot:** 2026-12-04
**Repository baseline:** `64a03720a7eaf4a3a881b86d76507f07a05fa2b2`
**Research status:** computational model and mathematical bridge; no fabricated specimen or strength claim.

![Phi-Simplex-Metamaterial overview](figures/phi_simplex_overview.jpg)

This package develops the next step from the current `Evgeny-Theorem` results into a
matrix-valued extension of the three-port recursion in `Phi-Genesis`, then assembles a
finite SG3-core / four-SG2-face oscillator model.

## License and patent status

- **License:** [Business Source License 1.1](LICENSE), Licensor RFT-SIRM. Copying, modification, redistribution and non-production use are permitted. Production use requires a commercial license from the Licensor (Additional Use Grant: None). On the Change Date, 2030-12-04, the Licensed Work converts to GPL-2.0-or-later. The full [[`LICENSE`](LICENSE) text contains the binding terms.
- **Patent status:** no patent application has been filed and no patent has been granted. [[`PATENT.md`](PATENT.md) and [[`PATENT-STATUS-ADDENDUM.md`](PATENT-STATUS-ADDENDUM.md) are a preliminary invention disclosure and drafting record. They are not a patent, a patent application, a legal opinion, or a determination that the subject matter is patentable.
- **Authorship and dating:** the mathematical results, models, scripts and figures in this repository are the work of RFT-SIRM. The git history records when each part was published. All rights not granted by the license are reserved.
- **Scope:** computational model and mathematical bridge only. No fabricated specimen, strength claim or fabrication-ready geometry is claimed.

## Read this first

1. [[`docs/01-THEOREM-TO-PHI.md`](docs/01-THEOREM-TO-PHI.md) — exact source-to-source mathematical map.
2. [[`docs/02-OPERATOR-CONVENTIONS.md`](docs/02-OPERATOR-CONVENTIONS.md) — sign conventions, block types, proof boundaries.
3. [[`docs/03-MATERIAL-ARCHITECTURE.md`](docs/03-MATERIAL-ARCHITECTURE.md) — finite coupled model and what its outputs do/do not mean.
4. [[`results/verification_summary.json`](results/verification_summary.json) — exact and numerical run results.
5. [[`RUN-MANIFEST.md`](RUN-MANIFEST.md) — source SHAs, verification counts, limitations and reproduction commands.
6. [[`tests/`](tests/) — reproducibility and regression tests.
7. `python3 scripts/verify_package.py` — quick package-integrity audit.
8. `scripts/publish_pr.sh` — Terminal-only publishing workflow, including PR checks and merge gate.

## Related sandbox: E-SG3 / Phi hybrid

A separate reduced-order research package lives in [[`hybrid/`](hybrid/).

It couples a level-1 E-SG3 tetrahedral core with four SG2 Phi resonator panels through graded buffer connectors. The package is self-contained: it records frozen upstream SHAs, does **not** modify this repository’s core model, and does not claim a fabricated material or impact-protection performance.

Key entry points:

- [[`hybrid/README.md`](hybrid/README.md) — overview, selected scenario (phase code `1122`), and evidence boundary
- [[`hybrid/docs/HYBRID_MODEL.md`](hybrid/docs/HYBRID_MODEL.md) — topology and DOF definition
- [[`hybrid/docs/RESULTS.md`](hybrid/docs/RESULTS.md) — numerical results and limitations
- [[`hybrid/docs/UPSTREAM_PROVENANCE.md`](hybrid/docs/UPSTREAM_PROVENANCE.md) — exact source revisions used

## Main findings

- The current Phi-Genesis scalar Schur recursion is recovered exactly when every SU(2)
  edge connection is the identity.
- With nontrivial SU(2) links, the correct three-port response is a **6×6 complex Hermitian
  matrix**, i.e. a 3×3 matrix of 2×2 blocks. It does not, in general, close on two scalars
  `a,b`.
- Recursively gluing three child faces requires restoring one duplicated `lambda I₂`
  contribution at each of the three shared midpoint nodes before eliminating them.
  The resulting recursion agrees with direct Schur elimination of the full graph matrix
  to floating-point roundoff for the tested levels and configurations. A separate test
  confirms covariance under independent SU(2) basis changes at every vertex.
- The H⁶ triple-product term provides a verified handedness control: an improper mirror preserves H⁴ and the even H⁶ coefficients while reversing the chiral H⁶ coefficient in the checked SG2/SG3 cases.
- The latest H⁶ type rule is retained: I/E0/E1/G are distinguished by corner degrees;
  L also carries one external six-cycle. The I/E0/E1/G pendant models and a separate
  direct type-L six-cycle model are checked independently using exact rational arithmetic.
- For the d=2 Phi signless lift `Q⁺=D+A_U`, the tested H⁶ defect has the exact sign map
  `(a₀,a₁,b₃) ↦ (a₀,−a₁,−b₃)` relative to the theorem's `H⁻=D−A_U`. This has been
  checked exactly at 13 rational angle nodes for levels 1–3 and two axis assignments.
  This is recorded as a finite verified extension, not asserted as an all-level theorem.
- The assembled finite oscillator system is Hermitian positive semidefinite. An expanded
  245-point sweep over angle, interface stiffness, core refinement and face refinement
  finds a maximum lowest-frequency ratio of 1.13664 (XYZ/common-Z) on the tested grid.
  An 81-code face-phase enumeration changes this to 1.13667 at one design point. This is
  dimensionless spectral tuning, **not** evidence of tensile strength or superiority to
  commercial materials.
- The latest theorem's type-L external six-cycle is separately reconstructed and checked
  by exact H⁶ traces for `d=2,3,4`; it is not approximated by the pendant-neighbour model.

## Figures

### Topology of the finite model

![SG3 tetrahedral core + four recursive SG2 face panels](figures/sg3_four_face_panel_topology.png)

*Topology sketch of the SG3-core / four-SG2-face resonator network (not a fabrication-ready geometry).*

### Matrix Schur boundary response

![Matrix-valued boundary response departure from scalar S3 form](figures/matrix_schur_decomposition.png)

*Frobenius residual showing departure of the matrix-valued three-port response from the pure scalar S3 form under different SU(2) link choices.*

### H⁶ theorem coefficients and block types

![H⁶ Fourier coefficients](figures/h6_theorem_coefficients.png)

![H⁶ block type counts](figures/h6_block_type_counts.png)

*Exact H⁶ Fourier coefficients and the distribution of local block types (I / E0 / E1 / G / L) with refinement level.*

### Coupled spectral behaviour

![Coupled spectral sweep](figures/coupled_spectral_sweep.png)

![Extended spectral heatmap](figures/extended_spectral_heatmap.png)

*Lowest generalized eigenvalue and frequency ratio of the coupled SG3-core + four SG2-panel system versus interface spring strength and rotation angle.*

## Reproduce

Python 3.10+ is recommended.

```bash
python3 -m pip install -r requirements.txt
bash scripts/reproduce_all.sh
bash scripts/run_design_search.sh
bash scripts/validate.sh base
bash scripts/validate.sh h6
python3 scripts/verify_package.py
```

`reproduce_all.sh` generates the exact theorem extensions and core Schur/spectral
outputs. `run_design_search.sh` separately performs the longer 245-point spectral grid
and 81-code face-phase enumeration. Run the two pytest partitions as separate commands:
62 base cases and 9 expanded H⁶ theorem/Phi cases. The #37 pendant/type-L CSV and JSON
are included in `results/`; all 15 local cases are independently rechecked by the base
test partition, and `python3 scripts/h6_local_models.py` regenerates those tables.
GitHub Actions runs the `base` and `h6` partitions as independent jobs on pushes and
pull requests. BLAS thread counts are set to one by the scripts.

To apply the package and run the local Terminal publish/PR/merge flow after downloading
the ZIP to `~/Downloads`:

```bash
cd "$HOME/Downloads/Phi-Simplex-Metamaterial"
unzip -o "$HOME/Downloads/Phi-Simplex-Metamaterial-research-20261204.zip" -d .
bash scripts/publish_pr.sh
```

The publish script verifies the expected clean `main` baseline and unchanged `LICENSE`
and `PATENT.md`, runs the calculations and tests, pushes a new research branch, creates
a PR, waits for green checks, and merges only if the reported merge state is `CLEAN`.

Exact certificates use only Python's standard-library `Fraction` arithmetic. The
matrix Schur and coupled oscillator calculations use NumPy; figures use Matplotlib.

## Scope limits

This is an architected, finite-dimensional **resonator-network model**. It does not yet
specify atomistic chemistry, a constitutive law, beam cross-sections, fabrication limits,
Young's modulus, yield stress, fracture toughness, buckling resistance, or experimental
data. Therefore no claim is made that this structure is several times stronger than
existing materials. That requires a separate geometrical/continuum or atomistic model
and controlled comparative testing.

No source code from `Phi-Genesis` is copied into this package. Its stated Schur equations
and operator definitions are independently implemented here. The mathematical
provenance of the SG3 H⁴/H⁶ identities is documented with exact upstream file paths.
