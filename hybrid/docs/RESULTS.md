# Results and interpretation

All numbers below refer to the level-1 reduced-order case in `results/hybrid_summary.json`. The material inputs and damping values are scenarios, not measurements of an E-SG3 or Phi hybrid specimen.

## 1. Geometry and mass

A valid single-solid B-rep was assembled from the E-SG3 core, four SG2 face panels and twelve eight-stage graded connector paths. The STEP geometry was exported at a 3.174603 µm core edge and re-imported successfully. The relative B-rep volume mismatch after STEP round-trip is approximately `1.03e-4`.

| Component | Mass | Fraction of hybrid mass |
|---|---:|---:|
| E-SG3 core | 3.726 pg | 31.1% |
| Four SG2 panels | 4.799 pg | 40.1% |
| Graded connectors | 3.447 pg | 28.8% |
| **Total** | **11.973 pg** | **100%** |

These masses assume density `4.95 g/cm³`. The hybrid material volume divided by the *original core tetrahedron reference volume* is `64.15%`, but this is **not** the relative density of the entire hybrid envelope: the panels stand outside the original tetrahedron. The STEP bounding box is approximately 5.917 × 5.144 × 4.900 µm.

The 3-D B-rep contains the structural core, panels and buffer only. The Phi relative-coordinate resonators are reduced-order states in K/M, not explicit separate flexures in the STEP file. The exported STL is non-watertight and visualization-only.

## 2. Static stiffness tradeoff

The finite-cell affine-corner screen gives:

| Model | Apparent `Ex` |
|---|---:|
| E-SG3 level-1 core at about 20% CAD relative density | 19.165 GPa |
| Core + four panels + graded buffer | 19.320 GPa |
| Uniform E-SG3-only core, same material mass and same core tetrahedron envelope | 100.093 GPa |

The hybrid increases this finite-cell `Ex` by only about `0.81%` relative to the 20%-density core while carrying about `3.21×` its mass. Relative to the thicker equal-mass E-SG3-only control, the hybrid's apparent `Ex` is approximately `80.7%` lower. The equal-mass E-SG3-only control has a smaller external envelope than the hybrid, so this is a diagnostic mass-efficiency comparison, not a fully matched-envelope benchmark.

The result does **not** support a claim that the present hybrid preserves or improves static load-bearing performance at equal mass. Its current calculated value is its frequency-selective dynamic response, not static strength.

## 3. Phi resonator effect on harmonic transfer

The principal comparison is deliberately controlled: the same E-SG3 core, SG2 structural panels, eight-stage buffers, geometry, mass, support and excitation are used in both cases. The only difference is whether the Phi relative-resonator subsystem is active. This isolates the incremental effect of the Phi resonators from simply adding structural panel and connector mass.

The output is normal displacement at the opposite core apex divided by a 1 N harmonic normal force applied at a panel corner. Positive dB means lower displacement transfer with Phi active; negative dB means amplification.

At 2% assumed modal damping and the selected phase code `1122` / Phi stiffness scale `0.0003`:

- The 260-point 8–180 MHz response screen contains a main band from approximately `72.19` to `83.40 MHz` with at least 3 dB additional attenuation.
- On that 260-point grid, the main band's minimum additional attenuation is about `5.20 dB`, with mean about `13.08 dB`.
- Over the whole 8–180 MHz range, the median increment is approximately zero (`−0.0049 dB`), the 10th percentile is `−3.51 dB`, and some resonant points amplify by as much as approximately `17.41 dB`.

Thus the model predicts a **selective attenuation/notch band**, not broad-band vibration isolation.

### Damping sensitivity

The principal attenuation band persists under three assumed Rayleigh modal-damping scenarios:

| Assumed damping | Main 3 dB band | Minimum attenuation in that band | Mean attenuation in that band |
|---:|---:|---:|---:|
| 1% | 72.17–83.73 MHz | 4.34 dB | 15.71 dB |
| 2% | 71.63–83.73 MHz | 3.40 dB | 12.64 dB |
| 5% | 71.10–85.62 MHz | 3.06 dB | 7.38 dB |

The common overlap of those 3 dB intervals is approximately `72.17–83.73 MHz`. Damping has not been measured; this is a sensitivity test over declared assumptions.

## 4. SU(2) phase-code search

All 81 combinations of four phase offsets in `{0,1,2}^4` were enumerated over 70–95 MHz for the same reduced-order load case. At the selected stiffness scale `0.0003`, code `1122` maximizes the 10th-percentile Phi increment, with a tie-break on the mean:

- mean increment: `+5.73 dB`;
- median increment: `+4.30 dB`;
- 10th percentile: `−3.69 dB`;
- 48 of 90 frequency points at or above `+3 dB`;
- 19 of 90 points at or below `−3 dB`.

No tested phase code removes all amplification bands. On the selected code, the XYZ noncommuting versus common-Z control changes the response only modestly for this particular excitation/readout: median about `+0.19 dB`, mean absolute difference about `0.52 dB`, maximum absolute difference about `1.08 dB` over 70–95 MHz. The phase scan does not establish a universal chiral performance advantage.

## 5. Eight-stage buffer: acoustic limitation

The buffer has a total length of `1.5873 µm`, eight stages each about `198.4 nm`, and radii tapering from `150 nm` to `75 nm`. In the hypothetical parent scenario, the longitudinal speed is about `8206 m/s` and the q=1 frequency of this thickness is about `5.17 GHz`.

The abrupt endpoint area step has a reflected-energy fraction of `36%` in the 1-D rod screen. At the resonator band the geometrical gradient barely changes it:

| Frequency | Relative reduction in reflected energy from the 8-stage profile |
|---:|---:|
| 15.64 MHz | 0.0056% |
| 50.43 MHz | 0.0584% |
| 70.64 MHz | 0.1146% |
| 100 MHz | 0.2297% |
| 180 MHz | 0.7439% |
| 5.17 GHz | 97.08% |

The 1-D profile is lossless. At 5.17 GHz, most energy not reflected is transmitted; this is not absorption. At 15–100 MHz the transition is deeply sub-wavelength. Consequently the present eight-stage buffer does not meaningfully grade acoustic impedance in the main Phi attenuation band. Its low-frequency impedance-transition geometry must be redesigned if that function is required.

## 6. Numerical and geometric checks

- The assembled stiffness matrix is symmetric to the reported numerical tolerance.
- The assembled mass matrix is symmetric and Cholesky-positive.
- Each realified Phi `Q+` panel matrix is positive definite in the selected case.
- The first Phi-dominated modes place about 99% of the modal mass in the relative resonator coordinates; the lowest structural modes remain mixed core/panel/buffer modes.
- The 1-D acoustic transfer matrix conserves reflected plus transmitted energy to approximately `1e-15` in the lossless calculation.
- The B-rep is one valid solid; STEP re-import is valid. The STL is not watertight.

## 7. What the result means

The calculation has produced a connected geometric/structural concept and identified a reduced-order, frequency-selective Phi attenuation band for a declared finite-cell load case. It also identified two substantial shortcomings: the hybrid's current static stiffness efficiency is poor compared with a thicker same-mass core-only diagnostic, and the eight-stage connector is acoustically too short to function as a low-MHz impedance gradient.

It is not a validated protective nanomaterial. Before impact-protection or mechanical-superiority claims, the model needs a realizable Phi resonator geometry, calibrated physical stiffness/mass, 3-D solid validation of short connectors and junctions, actual effective material properties, transient nonlinear wave/contact/damage analysis, and physical testing.
