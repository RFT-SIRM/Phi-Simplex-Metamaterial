# PATENT DISCLOSURE

## Phi-Simplex Metamaterial

**Document status:** Preliminary invention disclosure and patent-drafting record
**Preparation date:** 2026-12-04
**Project:** RFT-SIRM / Phi-Simplex-Metamaterial
**Repository:** https://github.com/RFT-SIRM/Phi-Simplex-Metamaterial

**Patent application status:** NOT FILED
**Patent number:** None
**Application number:** None
**Grant of patent:** None

This document describes a proposed technical architecture. It is not a
granted patent, a patent application, a legal opinion, or a determination
that the subject matter is patentable.

---

## 1. Title of the invention

**Coupled Non-Abelian Simplex Resonator Metamaterial with Recursive
Three-Port Spectral Boundary Modules**

---

## 2. Technical field

The invention relates to architected mechanical metamaterials, mechanical
resonator networks, structured elastic systems, vibration control,
wave propagation, non-Abelian coupling architectures and recursively
constructed spectral resonator systems.

The proposed architecture combines:

1. A three-dimensional recursive simplex framework.
2. Four-component mechanical states at framework vertices.
3. Direction-dependent non-commuting SU(2) connection operators.
4. Recursive two-dimensional resonator modules associated with the four
   triangular faces of a tetrahedral structure.
5. Three-port boundary coupling described through Schur complements.
6. A combined dynamic operator whose eigenvalues determine the vibration
   spectrum of the complete structure.

The intended application includes microstructured and nanostructured
mechanical metamaterials.

---

## 3. Technical problem

Conventional architected mechanical structures generally describe connections
through scalar elastic stiffnesses and geometrical connectivity.

Such descriptions do not necessarily represent internal multi-component
mechanical states or non-commuting transformations between neighbouring
structural elements.

A second problem concerns the interaction between three-dimensional internal
frameworks and recursively structured surface resonators.

A design methodology is needed that allows:

- independent control of internal mechanical coupling;
- non-commuting transformations between neighbouring structural units;
- independently designed surface-resonator spectra;
- analytically reduced boundary responses;
- systematic calculation of the spectrum of the combined structure.

The proposed architecture addresses these problems through a coupled
volume-and-surface construction.

---

## 4. Underlying mathematical foundations

This development uses two existing mathematical research projects.

### 4.1 Evgeny-Theorem

Repository:

https://github.com/RFT-SIRM/Evgeny-Theorem

Relevant mathematical sources:

- THEOREM.md
- docs/SG3D_H4_DEFECT.md
- docs/SG_SIMPLEX_H4_PROOF.md
- formalization/EvgenyTheorem/SU2.lean
- formalization/EvgenyTheorem/SimplexAxisTrace.lean
- src/graph/sg_simplex_graph.py

The mathematical framework includes graph-based operators with SU(2)
connection matrices and spectral trace identities.

For the three-dimensional simplex model, the documented fourth-moment
defect is

\[
\Delta_4 =
-64\cdot 4^{m-1}
\sin^2\left(\frac{\theta}{2}\right).
\]

This expression concerns the stated non-commuting and commuting
configurations of the SG3 graph operator.

The SG3 proof status must be distinguished from the fully Lean-formalized
two-dimensional theorem. The three-dimensional result has a written
structural derivation and exact finite-level computational certificates.

The present project does not claim that the underlying Sierpiński
tetrahedral graph is itself a newly invented topology.

### 4.2 Phi-Genesis

Repository:

https://github.com/RFT-SIRM/Phi-Genesis

Relevant mathematical sources:

- PhiGenesis/SpectralGap/SchurBoundary.lean
- PhiGenesis/SpectralGap/SchurCornerResponse.lean
- PhiGenesis/SpectralGap/SchurEigenvalue.lean
- PhiGenesis/SpectralGap/SignedLaplacianMatrix.lean
- PhiGenesis/SpectralGap/SignedGaugeEnergy.lean
- docs/spectral-limit.md

The project contains an exact recursive three-corner Schur boundary model.

Its symmetric boundary matrix has the form

\[
S_N(\lambda)=
(a_N-b_N)I_3+b_NJ_3.
\]

Its two boundary channels are

\[
\lambda_{A_1}=a_N+2b_N,
\]

\[
\lambda_E=a_N-b_N.
\]

The limiting spectral result for the stated two-dimensional graph model
is formally established in Lean 4.

These results provide the mathematical foundation for the proposed
surface-resonator subsystem.

The transfer of these mathematical results into a mechanically coupled
three-dimensional physical structure remains a subject of the present
engineering development.

---

## 5. Summary of the proposed invention

The proposed metamaterial comprises a three-dimensional internal
mechanical framework and four recursive surface-resonator subsystems.

### 5.1 Internal three-dimensional framework

Let

\[
G_m=(V_m,E_m)
\]

denote the selected three-dimensional recursive simplex graph.

Each vertex \(a\) carries four real mechanical coordinates:

\[
x_a\in\mathbb R^4.
\]

These coordinates represent the real form of a two-component complex
internal state.

For each oriented edge, define

\[
U_{ab}\in SU(2),
\]

with

\[
U_{ba}=U_{ab}^{\dagger}.
\]

The real representation is

\[
\mathcal R(U)=
\begin{pmatrix}
\operatorname{Re}U&-\operatorname{Im}U\\
\operatorname{Im}U&\operatorname{Re}U
\end{pmatrix}.
\]

For a unitary SU(2) matrix, this representation is orthogonal:

\[
\mathcal R(U)^T\mathcal R(U)=I_4.
\]

A proposed passive coupling energy is

\[
V_{\mathrm{core}}
=
\frac{\kappa}{2}
\sum_{(a,b)\in E_m}
\left\|
x_a-\mathcal R(U_{ab})x_b
\right\|^2.
\]

Here:

- \(\kappa>0\) is the coupling stiffness;
- \(x_a,x_b\) are internal mechanical state vectors;
- \(U_{ab}\) determines the transformation between neighbouring states.

The corresponding stiffness operator is the real representation
of the SU(2)-connection graph Laplacian, multiplied by \(\kappa\).

The non-commutativity of selected edge transformations is an essential
design variable.

### 5.2 Four recursive surface-resonator subsystems

The external tetrahedral architecture has four triangular faces.

A recursive two-dimensional resonator network is proposed for each face.

Each surface subsystem has three external boundary ports. Its recursive
interior degrees of freedom can be eliminated to obtain an effective
three-port boundary operator.

For a symmetric face subsystem, the effective operator is written

\[
S_f(\lambda)=
(a_f(\lambda)-b_f(\lambda))I_3+
b_f(\lambda)J_3.
\]

The constant boundary channel and the zero-sum boundary channel are

\[
A_1:\quad a_f+2b_f,
\]

\[
E:\quad a_f-b_f.
\]

The spectral dependence of the surface subsystem is described by the
Schur recursion of Phi-Genesis.

For the existing mathematical recurrence, define

\[
c_n=2a_n+\lambda-b_n.
\]

The update is

\[
a_{n+1}
=
a_n-
\frac{2b_n^2(c_n+b_n)}
{c_n(c_n+3b_n)},
\]

\[
b_{n+1}
=
-\frac{b_n^2(c_n-b_n)}
{c_n(c_n+3b_n)}.
\]

This recurrence is a design kernel for the surface subsystem.

Its physical realization as an elastic resonator network, including
the corresponding mass and stiffness matrices, must be established
independently.

### 5.3 Interface between volume and surface systems

The proposed system contains four volume-to-surface interfaces.

For a face \(f\), let

\[
q_f\in\mathbb R^{12}
\]

collect the four-component states of its three boundary vertices.

Let

\[
s_f\in\mathbb R^3
\]

represent the three surface boundary coordinates.

A general interface map is

\[
P_f\in\mathbb R^{3\times12}.
\]

A proposed coupling energy is

\[
V_{\mathrm{interface},f}
=
\frac12
(s_f-P_fq_f)^T
C_f
(s_f-P_fq_f),
\]

where \(C_f\) is a positive-semidefinite interface stiffness matrix.

The precise interface maps, coupling coefficients and mechanical
implementations are design variables. Their final values have not yet
been calculated or experimentally established.

This interface is a central subject of the new research project.

---

## 6. Combined dynamic model

Let \(z\) collect all internal and surface mechanical coordinates.

The proposed conservative dynamic system is

\[
M\ddot z+Kz=0,
\]

where

\[
K=
K_{\mathrm{core}}+
K_{\mathrm{surface}}+
K_{\mathrm{interface}}.
\]

The mass matrix must be positive definite:

\[
M=M^T>0.
\]

For a stable passive realization, the complete stiffness matrix must
satisfy

\[
K=K^T\geq0.
\]

The generalized eigenvalue problem is

\[
K v_j=\omega_j^2 Mv_j.
\]

The eigenfrequencies of the combined structure are therefore determined
by the assembled volume-and-surface architecture.

The four-component internal states and the recursively constructed
surface resonators provide independent design parameters.

---

## 7. Initial mathematical prediction for the uncoupled volume subsystem

For the isolated internal SG3 subsystem, assume identical vertex masses
\(M_0\) and coupling stiffness \(\kappa\).

The predicted eighth-frequency-moment difference is

\[
\boxed{
\Delta\sum_j\omega_j^8
=
-128
\left(\frac{\kappa}{M_0}\right)^4
4^{m-1}
\sin^2\left(\frac{\theta}{2}\right)
}
\]

under the stated operator conventions and with the real four-component
representation.

This is a mathematical prediction for the isolated volume subsystem.

It is not yet a verified prediction for the complete coupled metamaterial.

The addition of surface modules and interface couplings changes the
spectrum and requires a separate full-matrix derivation.

---

## 8. Proposed engineering implementation

Possible embodiments include:

1. Three-dimensional frameworks with mechanically coupled internal
   four-coordinate resonator units.
2. Flexural or elastic coupling mechanisms implementing orthogonal
   transformations between internal coordinates.
3. Recursive triangular surface resonator networks.
4. Four face-mounted resonator subsystems connected to the volume framework.
5. Microfabricated or nanofabricated implementations, subject to
   dimensional and manufacturing constraints.

The particular material composition, fabrication method, characteristic
dimensions and physical connector geometries are not yet fixed.

No claim of fabrication feasibility at a particular nanoscale dimension
is made at this stage.

---

## 9. Preliminary proposed patent claims

The following claims are working technical formulations for further
development and prior-art examination. They are not claims of an issued
patent.

### Claim 1 — Combined architecture

A mechanical metamaterial comprising:

- a three-dimensional interconnected framework;
- a plurality of framework vertices each having four mechanical
  internal coordinates;
- mechanical coupling elements associated with framework edges;
- edge-specific orthogonal transformations of the internal coordinates;
- four recursive triangular surface-resonator subsystems associated
  with the faces of a tetrahedral structure;
- three-port boundary interfaces between the surface subsystems and
  the internal framework;
- and a combined stiffness and mass system determining the vibration
  spectrum of the complete structure.

### Claim 2 — Non-commuting internal coupling

The metamaterial of claim 1, wherein the edge-specific transformations
are real representations of SU(2) matrices and selected transformations
are non-commuting.

### Claim 3 — Four-component mechanical state

The metamaterial of claim 1, wherein each internal framework vertex
contains four coupled mechanical coordinates representing a
two-component complex state.

### Claim 4 — Recursive surface networks

The metamaterial of claim 1, wherein each surface-resonator subsystem
contains a recursively structured two-dimensional network and has
three external boundary ports.

### Claim 5 — Spectral boundary channels

The metamaterial of claim 4, wherein the reduced boundary response
contains a one-dimensional constant boundary channel and a
two-dimensional zero-sum boundary channel.

### Claim 6 — Recursive interface reduction

The metamaterial of claim 1, wherein the surface-resonator subsystems
are coupled to the internal framework through configurable interface
matrices and positive-semidefinite coupling operators.

### Claim 7 — Spectral design

The metamaterial of claim 1, wherein the internal transformations,
recursive surface levels and interface coefficients are selected
to produce a predetermined vibration-spectrum characteristic.

### Claim 8 — Physical embodiments

The metamaterial of claim 1, implemented as a microstructured or
nanostructured mechanical resonator network.

The scope, novelty and patentability of these proposed claims require
a separate examination of existing patent documents and publications.

---

## 10. Research and verification status

At the preparation date of this document:

| Item | Status |
|---|---|
| SU(2) mathematical foundation | Existing research result |
| SG3 fourth-moment identity | Existing documented result |
| Four-component real representation | Mathematical construction |
| Phi-Genesis Schur recursion | Existing formalized result |
| Four-face combined architecture | Proposed design |
| Volume-to-surface interface maps | Not yet derived |
| Complete assembled stiffness matrix | Not yet calculated |
| Complete assembled spectrum | Not yet calculated |
| Independent numerical verification | Not yet performed |
| Mesh-convergence analysis | Not yet performed |
| CAD geometry | Not yet created |
| Physical prototype | Not yet fabricated |
| Experimental measurements | Not yet obtained |
| Comparative mechanical testing | Not yet performed |

The project must not present proposed predictions as completed
experimental or engineering results.

---

## 11. Distinction from the previous E-SG3 project

This invention disclosure is not a continuation of the previously
studied E-SG3-T cylindrical strut architecture.

The present project does not claim invention of:

- the Sierpiński tetrahedral graph itself;
- ordinary tetrahedral truss structures;
- SU(2) mathematics;
- Schur complements;
- recursive Sierpiński-gasket graphs considered independently.

The proposed subject matter concerns the specific integration of:

1. Four-component non-Abelian internal mechanical coupling.
2. A three-dimensional recursive simplex framework.
3. Four recursive surface-resonator systems.
4. Three-port spectral boundary reduction.
5. A coupled volume-and-surface dynamic operator.

Whether this combination is legally novel and inventive remains to be
determined through a documented prior-art search.

---

## 12. Inventorship and ownership

Potential project rights holder:

RFT-SIRM.

The exact legal identity of the applicant and the ownership chain must
be confirmed before filing.

The actual human inventor or inventors must be identified from their
contributions to the conception of the patentable subject matter.

The GitHub organization name alone does not establish legal ownership
or inventorship.

The mathematical foundations and their original repositories must
retain their respective authorship and provenance.

---

## 13. Public disclosure and patent-filing warning

This document is a preliminary GitHub invention disclosure.

It is not a patent application and does not establish a priority date.

Publishing this document in a public repository can make its technical
contents publicly available.

Public disclosure before filing can affect patent novelty in other
countries. The United States has specific statutory exceptions for
certain inventor-originated disclosures made within one year before
filing, but those exceptions should not be assumed to apply internationally.

Relevant official references:

- WIPO:
  https://www.wipo.int/en/web/patents/faq_patents

- United States Patent Act, 35 U.S.C. §102:
  https://uscode.house.gov/view.xhtml?req=granuleid:USC-prelim-title35-section102

- USPTO provisional patent applications:
  https://www.uspto.gov/patents/basics/apply/provisional-application

A public GitHub publication must not be represented as a substitute
for filing a patent application.

---

## 14. Relationship between copyright licensing and patent rights

The repository's BUSL-1.1 license governs the copyright permissions
for the Licensed Work within its stated scope.

It does not constitute a granted patent, patent application, patent
assignment or independent patent licence.

No patent application or granted patent is represented by this document.

---

## 15. Future development requirements

The following work is necessary before the proposed architecture can
be considered an experimentally established mechanical metamaterial:

1. Derive the complete volume-and-surface matrix assembly.
2. Specify and justify every interface transformation.
3. Verify symmetry and positive semidefiniteness of the assembled
   stiffness matrix.
4. Calculate the complete generalized eigenvalue spectrum.
5. Verify the isolated volume spectral-moment prediction.
6. Quantify the changes introduced by all four surface modules.
7. Perform convergence and sensitivity analyses.
8. Derive a realizable mechanical connector geometry.
9. Construct and validate CAD models.
10. Conduct comparative simulations and experimental measurements.
11. Complete a documented patent and prior-art examination.

---

**End of preliminary patent disclosure.**
