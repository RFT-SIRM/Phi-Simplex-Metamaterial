# E-SG3 / Phi-SG2 Hybrid Resonator-Buffered Nanolattice

**Sandbox research package — 4 December 2026**  
**Purpose:** calculate a coupled concept using E-SG3 as the load-bearing substrate and Phi-Simplex as a separate resonator subsystem.  
**Status:** reduced-order geometry, static and harmonic screens; not a fabricated material or a validated impact-protection system.

This workspace is a new calculation package. It reads and records two upstream projects but does not merge, modify or publish to either source repository.

## Architecture

1. **Load-bearing core:** level-1 E-SG3-T tetrahedral lattice.
2. **Outer resonator panels:** four SG2 triangular panels, one per tetrahedral face. Each panel has six graph nodes and nine struts. Its three outer corners connect to the core through the buffer.
3. **Graded transition:** twelve connector paths, three per face, each made from eight geometrically stepped segments. Timoshenko beam elements are used for these short connectors to include transverse shear.
4. **Phi resonators:** a separate relative-coordinate subsystem on the SG2 panels. The source `Q+ = D + A_U` operator acts on the relative coordinates; it does not replace the structural beam stiffness of the panels.

The current selected reduced-order setting is phase code `1122`, rotation angle pi, Phi stiffness scale `0.0003`, and 20% of each panel's material mass assigned to the relative-resonator subsystem. These last two parameters are modelling assumptions selected by numerical screening, not dimensions or properties of a fabricated resonator.

## Main calculated results

- A fused CAD boundary-representation (B-rep) model was generated: one valid solid containing the core, four panels and twelve graded buffer paths.
- The STEP file re-imports as a valid solid with relative volume difference `1.03e-4`. The exported STL tessellation is **not watertight** and must not be used for printing or manufacturing.
- Under the stated hypothetical parent-material scenario (`E=300 GPa`, `nu=0.20`, density `4.95 g/cm³`), the B-rep mass is about `11.97 pg` at the chosen 3.1746 µm core-edge scale.
- The physical split is approximately 31.1% core, 40.1% four panels and 28.8% graded connectors by mass.
- Static finite-cell apparent `Ex` is approximately 19.17 GPa for the 20%-density core and 19.32 GPa for the core + panels + buffer. The Phi relative resonators add no zero-frequency stiffness in this formulation. A same-core-envelope, equal-mass thicker E-SG3-only control gives approximately 100.09 GPa. The hybrid therefore does **not** preserve the stiffness of that mass-matched core-only control; it trades static stiffness efficiency for added panel/buffer volume and frequency-selective dynamics.
- Relative to the *same mechanical core + panels + buffer without Phi relative resonators*, the selected Phi configuration has a repeatable at-least-3 dB transfer-reduction band whose overlap across assumed modal damping values of 1%, 2% and 5% is approximately `72.2–83.7 MHz`. At 2% damping the band extends approximately `71.6–83.7 MHz`; minimum attenuation within that 3 dB band is about `3.40 dB`.
- The median Phi increment over the full 8–180 MHz screen is essentially zero, and some frequencies show amplification. This is a **frequency-selective notch/filter effect**, not broadband vibration isolation.
- The eight-stage buffer has very little effect on longitudinal reflection in the 15–100 MHz band because its 1.587 µm length is deeply sub-wavelength. Its high-frequency 1-D lossless reflection reduction is transmission, not absorption.

Read [`docs/RESULTS.md`](docs/RESULTS.md) for the full numerical interpretation and comparisons. Read [`docs/HYBRID_MODEL.md`](docs/HYBRID_MODEL.md) for the equations, DOF mapping and assumptions.

## Figures

### Hybrid topology

![E-SG3 core, four SG2 panels and graded connectors](figures/hybrid_topology.png)

### Phi resonator contribution to core transfer

![Frequency-selective incremental transfer reduction from the Phi resonators](figures/phi_resonator_transfer.png)

### Robustness to assumed modal damping

![Attenuation intervals for 1%, 2% and 5% damping assumptions](figures/damping_band_sensitivity.png)

### Mass and static-stiffness tradeoff

![Hybrid mass budget](figures/hybrid_mass_budget.png)

![Finite-cell static stiffness tradeoff](figures/static_stiffness_tradeoff.png)

### Graded-buffer acoustics and modal content

![Lossless one-dimensional reflected-energy screen](figures/buffer_reflection_screen.png)

![Modal mass partition among core, panels, buffers and Phi relative resonators](figures/modal_participation.png)

## CAD artefacts

- `cad/e_sg3_phi_hybrid_core_edge_3p1746um.step` — valid, one-solid STEP B-rep, re-import checked.
- `cad/e_sg3_phi_hybrid_core_edge_3p1746um.stl` — visualization tessellation only; not watertight.

The geometry is a research reference model, not a manufacturing release. The Phi relative resonators are represented in the reduced-order K/M model, not as separately dimensioned flexures in the STEP file.

## Reproducibility

Python 3.11+ is recommended. Install packages from `requirements.txt`. CAD export additionally requires CadQuery and trimesh.

```bash
python3 scripts/run_all.sh
```

The default run reuses the included, completed 81-code phase search and Phi stiffness-scale screen, then regenerates the CAD export, coupled comparison, modal participation, damping sensitivity, 1-D buffer screen, figures, regression tests and package audit. To rerun the expensive parameter searches as well:

```bash
REGENERATE_PARAMETER_SEARCH=1 python3 scripts/run_all.sh
```

Individual calculation modules are available in `src/`; orchestration and audit scripts are in `scripts/`.

Quick audit without rerunning the expensive parameter scans:

```bash
python3 scripts/verify_package.py
```

## Upstream sources (read-only)

- [`Evgeny-SG3-Nanomaterial`](https://github.com/RFT-SIRM/Evgeny-SG3-Nanomaterial), source commit `5b68d80e6dd4647d653d1a4e75f8f0dd702620fa`.
- [`Phi-Simplex-Metamaterial`](https://github.com/RFT-SIRM/Phi-Simplex-Metamaterial), source commit `e3a9db9e06d8b2886b9f5f27b7f122331f5deaa9`.

Neither source repository is changed by this package. The original graph, theorem and Schur implementations are treated as upstream evidence; the hybrid mechanical model is independently assembled here.

## Evidence boundary

No specimen has been fabricated or tested. The assumed parent material is a scenario inherited from the E-SG3 HEC screening example, not a verified E-SG3 composition. The modal damping ratios are assumed. The four-real-coordinate-to-mechanical-DOF mapping, 20% resonator mass split and Phi stiffness scale are reduced-order design assumptions. The short buffer beams still require converged 3-D solid-element analysis. No transient impact, shock, ballistic, fracture, fatigue, delamination, energy-absorption or strength claim is established.
