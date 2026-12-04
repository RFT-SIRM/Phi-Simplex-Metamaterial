# Upstream source provenance

The hybrid workspace is a separate sandbox research package. It does not change either upstream repository.

| Source | Frozen revision used | Role in the hybrid |
|---|---|---|
| `RFT-SIRM/Evgeny-SG3-Nanomaterial` | `5b68d80e6dd4647d653d1a4e75f8f0dd702620fa` | E-SG3 recursive geometry, level-1 core, finite-radius reference CAD, rigid-jointed frame formulation, material scenario and graded-interface screening provenance |
| `RFT-SIRM/Phi-Simplex-Metamaterial` | `e3a9db9e06d8b2886b9f5f27b7f122331f5deaa9` | SG2 graph, SU(2) links, signless `Q+ = D + A_U` operator, phase convention, matrix-valued resonator subsystem |

## Source-derived inputs

### E-SG3

- Level-1 SG3 graph: 10 vertices and 24 members.
- The source CAD screen gives a level-1 relative density near 20% at `alpha = radius/member_length = 0.09450`.
- The source beam-frame screen uses circular Euler–Bernoulli members, axial extension, bending, torsion and rigid joints. It is a finite-cell reduced-order model, not a periodic homogenized solid model.
- The hypothetical parent-material scenario used upstream (`E=300 GPa`, `nu=0.20`, density `4.95 g/cm³`) is used here solely as a calculation input. It is not a measured property of a fabricated E-SG3 sample.
- The upstream eight-layer impedance bridge is explicitly a synthetic lossless 1-D profile, not effective properties homogenized from E-SG3 geometry.

### Phi-Simplex

- Each level-1 SG2 triangular panel has six graph vertices and nine edges.
- Each vertex has two complex / four real coordinates in the Phi operator model.
- The source signless face operator is `Q+ = D + A_U`; the SU(2) link orientation is reversed by Hermitian adjoint.
- The source coupled example attaches each panel at its three outer corners. The present hybrid uses those three corners as mechanical buffer ports while retaining all six SG2 nodes in the panel structure.
- The hybrid does not use the dimensionless Phi `eta` as a physical N/m stiffness. A separate physical scaling parameter is introduced and explicitly marked as tuned/uncalibrated.

## New sandbox-only modelling assumptions

1. Four SG2 panels are positioned outward from the four SG3 core faces by half the core edge length.
2. Each of the three outer corners of each panel is connected to its matching core face corner by an eight-segment tapered connector.
3. Core and panel beams use Euler–Bernoulli frame elements with rigid-joint connectivity. The squat buffer segments use Timoshenko beam elements including transverse shear.
4. Each SG2 panel's six nodes receive four relative Phi coordinates per node. A local map interprets these as three in-plane/normal translations plus a normalized face-normal rotation.
5. 20% of each panel's B-rep mass is assigned to the reduced-order relative resonators; 80% remains with the structural panel frame.
6. Phi's stiffness operator acts on relative resonator coordinates; it does not replace structural panel stiffness.
7. The selected phase code and Phi stiffness scaling are selected by finite parameter screens. They are not derived from a manufactured resonator geometry.

These assumptions define an exploratory coupled model, not a unique physical implementation. They must be replaced or calibrated when a dimensioned resonator mechanism and constituent properties are available.
