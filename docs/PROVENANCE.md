# Mathematical provenance and source boundaries

## Upstream theorem sources

Repository: <https://github.com/RFT-SIRM/Evgeny-Theorem>

Source commit baseline:
- `c68290c1fb5cfd5ca994a9a13cdc8bfa2edb6563` — SU(2) operator and H⁴/H⁶ results
- `58d8b44e74789d334287a848cfb1d972bc412b9a` — separate all-edges H⁴ result
- `0beff8336e536f2b05a253186c80b62fb3be989a` — H⁶ type rule
- `d31b4f09e4628631016e1c851a3bd8ace835c747` — pendant-neighbour interpretation of glued corners

Relevant files:
- `src/graph/sg_simplex_graph.py`
- `docs/SG3D_H4_DEFECT.md`
- `docs/SG_SIMPLEX_H4_PROOF.md`
- `docs/SG3D_H6_DEFECT.md`
- `docs/SG3D_H6_BLOCK_LAW.md`
- `docs/SG3D_H6_TYPE_RULE.md`
- `computational/sg_simplex_h4_exact_certificate.py`
- `computational/sg_simplex_h6_block_law.py`
- `computational/sg_simplex_h6_corner_model.py`
- `formalization/EvgenyTheorem/SimplexAxisTrace.lean`
- `formalization/EvgenyTheorem/SimplexAxisPairs.lean`
- `formalization/EvgenyTheorem/SimplexCounts.lean`

## Phi-Genesis sources

Repository: <https://github.com/RFT-SIRM/Phi-Genesis>

Source baseline: `268188811f076e2efdcaeeb946a7a2e5402dcf78` (`main`, 2026-11-18).

Relevant files inspected:
- `docs/spectral-limit.md`
- `PhiGenesis/SpectralGap/SchurBoundary.lean`
- `PhiGenesis/SpectralGap/SchurCornerResponse.lean`
- `PhiGenesis/SpectralGap/SchurBridge.lean`
- `PhiGenesis/SpectralGap/SignedGaugeEnergy.lean`
- `PhiGenesis/SpectralGap/SignedLaplacianMatrix.lean`

The finite SG2 boundary response, A1/E channels, scalar Schur update, and gauge relation
are source-derived. The non-Abelian 2×2 block extension and its recursive assembly in
this package are new independent implementations and have not been formalized in Lean.

## Code independence

`src/phi_simplex/model.py` independently builds the recursive graph, exact SU(2)
block traces, the finite Schur recursion, and the coupled oscillator matrix. It does not
import either upstream repository. It uses their documented equations and conventions.
