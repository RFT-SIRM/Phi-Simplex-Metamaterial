# Hybrid model definition

## 1. Structural topology

The first calculation uses an E-SG3 level-1 tetrahedral core. Four level-1 SG2 triangular panels are placed outside the four tetrahedral faces. Each panel contains six graph nodes and nine beam members. The six panel nodes correspond to the six nodes of its SG3 face. The three outer panel corners are connected to the corresponding core face corners by twelve graded connector paths in total.

Each connector path has eight segments. The segment radius changes geometrically from the core member radius to the panel member radius. The total connector length is one half of the core tetrahedron edge length.

The selected scenario uses:

| Parameter | Value |
|---|---:|
| Core level | SG3 level 1 |
| Panel level | SG2 level 1 |
| Core tetrahedron edge | 3.174603 µm |
| Core strut diameter | 300 nm |
| Panel strut diameter | 150 nm |
| Core CAD relative density | 19.9604% |
| Buffer paths | 12 |
| Stages per path | 8 |
| Buffer total length | 1.58730 µm |
| Buffer segment length | 198.413 nm |
| Face phase code | `1122` |
| SU(2) rotation angle | pi |

## 2. Mechanical panel and Phi resonator are separate subsystems

The earlier prototype used the realified Phi operator directly as the panel static stiffness. That is not the final formulation and is retained only as a legacy function in `hybrid_model.py`.

The final model has:

- a six-DOF mechanical frame at every core, panel and buffer node (three translations and three rotations);
- a separate four-real-coordinate relative resonator state at every node of every SG2 panel;
- a mass-coupling map between panel mechanical motion and resonator absolute motion;
- Phi's realified `Q+ = D + A_U` operator acting on the relative resonator coordinates only.

The local map interprets the four real coordinates as three local translations and one normalized rotation about the face normal. This is an explicit reduced-order assumption, not a measurement or a derived physical spin-to-displacement law.

The panel mass is split 80/20 between the mechanical frame and reduced-order relative resonators. The split is a scenario assumption. A dimensioned flexure/resonator subgeometry and measured or independently modelled mass are needed to replace it.

The Phi stiffness is scaled by a tunable coefficient. The finite screen selected `0.0003` for the chosen phase code `1122` using the width/minimum-attenuation score of the Phi-added transfer bands. This coefficient is not yet derived from a realizable mechanical resonator and must not be interpreted as a measured material property. The finite search criterion is a design heuristic on the declared frequency grid, not a global optimization proof.

## 3. Element formulation

### E-SG3 core and SG2 structural panels

Members are circular, prismatic, rigid-jointed Euler–Bernoulli frame elements with axial extension, two-plane bending and Saint-Venant torsion. Node rotations are shared at frame junctions. The model does not explicitly mesh the spherical CAD node caps or resolve node stress concentrations.

### Eight-stage graded connectors

Each short connector segment uses a circular Timoshenko beam element with axial extension, bending, torsion and transverse shear correction. The segment length is about 198 nm and the radius changes from 150 nm to 75 nm, so the segment length/radius ratio is only about 1.32–2.65. Timoshenko theory is more appropriate than Euler–Bernoulli for these squat segments, but a beam idealization is still insufficient for a manufacturing claim; 3-D solid elements are required.

### Mass model

The model uses consistent scenario mass partitioning from the fused B-rep volumes for core, panels and connectors. Beam-frame nodal masses and rotary inertias are lumped. Phi relative-resonator masses are mapped from a same-radius SG2 beam-mass proxy and rescaled to the selected 20% panel mass share. This is a reduced mass model, not an atomistic or measured mass distribution.

### Damping

Harmonic transfer runs use Rayleigh damping calibrated to the requested modal damping ratio at the first and twentieth retained modes. The sensitivity screen uses 1%, 2% and 5%. None of these values is measured for an actual specimen.

## 4. Boundary and load case

The finite-cell static stiffness screen prescribes affine small-strain translations at the four outer core corners; internal mechanical and resonator DOFs are condensed. The reported `Ex` is normalized by the original core tetrahedron volume. It is not periodic homogenization.

The harmonic transfer screen fixes all six DOFs at one selected core corner, applies a 1 N harmonic force normal to one SG2 panel at a panel corner, and records normal displacement at the opposite core apex. The Phi increment is measured against the same core, panels, buffers, total mass, support and load path with Phi relative-resonator DOFs removed and the panel retaining that mass.

The separate equal-mass E-SG3-only diagnostic uses a thicker uniform core with the same core tetrahedron edge and total material mass. Its outer envelope does not match the hybrid because the four panels project beyond the core. It is therefore not a fully matched topology benchmark.

## 5. What the current model can answer

- How the added Phi relative resonators modify harmonic displacement transfer for this declared finite-cell load case.
- How the frequency-selective transfer change depends on a chosen modal damping scenario.
- Whether a phase code changes the selected response metric over the finite frequency grid.
- Whether the assembled reduced-order matrices are symmetric and have positive mass and positive-semidefinite component stiffness.
- Whether the 1-D stepped-rod impedance screen predicts reflection/transmission for the actual connector radii.

## 6. What it cannot answer

- Transient impact or shock response, ballistic defeat, blast resistance or fragment retention.
- Energy absorption, SEA, damping loss or heat generation from the lossless buffer model.
- Strength, yield, fracture, fatigue, buckling, delamination or post-damage load capacity.
- A measured or homogenized anisotropic constitutive tensor for the hybrid.
- Fabrication tolerances, shrinkage, residual stress or manufacturability.

Those questions require actual resonator geometry, material constitutive data, converged 3-D solid analysis, transient/contact/damage modelling and physical tests.
