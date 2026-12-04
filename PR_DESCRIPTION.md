## Summary

- Adds an independent implementation of the current `Evgeny-Theorem` SG2/SG3 model-one H⁴/H⁶ identities and the latest #36/#37 H⁶ block-type corrections.
- Projects the theorem's SU(2) connection structure onto the three-port recursion in `Phi-Genesis` using a 6×6 complex matrix Schur response (3 ports × 2×2 blocks).
- Verifies direct-vs-recursive elimination, zero-link reduction to the Phi scalar recursion, and local SU(2) gauge covariance.
- Adds a finite SG3 core + four SG2 face resonator-panel model, exact trace tables, numerical spectral sweeps, figures, and a patent-disclosure status addendum.

## Verification

- H⁴ exact certificates: 6 cases.
- H⁶ exact theorem certificates: 14 combined base and extended cases.
- SG2 theorem-to-Phi sign map: 8 finite exact cases.
- Latest #37 local H⁶ models: 12 pendant-corner cases plus 3 direct type-L external six-cycle cases.
- Matrix Schur direct-vs-recursive: 12 cases; maximum Frobenius residual `5.44e-16`.
- Matrix Schur gauge covariance: 3 cases; maximum boundary covariance residual `6.46e-16`.
- Regression suite: 62 + 9 tests in two independent processes.
- Expanded dimensionless spectral search: 245 paired points and 81 face-phase codes.

The exact trace checks are finite rational certificates. The matrix Schur and coupled-spectrum comparisons are floating-point numerical checks. See `RUN-MANIFEST.md` for exact source SHAs and proof boundaries.

## Scope limitation

This PR does not claim experimentally measured or simulated tensile strength, yield stress, fracture toughness, fatigue life, buckling resistance, or superiority over existing materials. The current model is a finite-dimensional resonator network with no atomistic composition, calibrated geometry, or SI constitutive law. The existing `LICENSE` and `PATENT.md` are not modified by this PR.
