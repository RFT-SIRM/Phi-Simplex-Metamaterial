# 2. Operator conventions, exact data, and proof status

## 2.1 Three distinctions that must remain explicit

### One-flux-edge versus all-edges
- **Model one:** one designated oriented edge per elementary simplex carries an SU(2)
  link. This is the model used in the SG3 H⁴/H⁶ block laws and in the current core/face
  design.
- **Model all:** every edge in every elementary simplex carries a rotation. Its H⁴ law
  has a separate Fourier coefficient table and a separate orientation convention. It
  is not mixed into the present model.

### Theorem versus Phi sign convention
- Theorem: \(H^-=D-A_U\).
- Phi: \(Q^+=D+A_U\).
- Face H⁶ sign map: \(a_0\) invariant, \(a_1,b_3\) reverse, but only the checked SG2
  finite cases are claimed.
- SG3 core remains \(D-A_U\).

### Numerical trace certificate versus formal proof
A finite rational certificate at 9 or 13 nodes proves the corresponding trigonometric
identity at a fixed graph level and fixed axis assignment because the degree bound is
4 or 6. It does not by itself prove the recurrence for all refinement levels.

## 2.2 Exact H⁴ verification in this package

The exact direct trace was compared with the theorem's arbitrary-axis block sum at nine
rational values of `tan(phi/2)` for:
- `d=2`, `m=1,2,3`;
- `d=3`, `m=1,2,3`;
- a rational, non-orthogonal axis sequence.

All residuals are exactly zero as Fractions.

For XYZ axes, the resulting closed forms are:
\[
\Delta_4^{(d=2)}=-32\cdot3^{m-1}\sin^2(\theta/2),
\]
\[
\Delta_4^{(d=3)}=-64\cdot4^{m-1}\sin^2(\theta/2).
\]

## 2.3 Exact H⁶ verification in this package

The direct exact \(Tr(H^6)\) was compared with:
1. a Fourier basis \(2a_0s^2+4a_1cs^2-4b_3s^3\);
2. the theorem's type-dependent block weights; and
3. for SG2 only, the Phi signless `D+A_U` sign map.

At 13 rational angle nodes, tested:
- `d=2`, levels `1,2,3`, XYZ and rational non-orthogonal axes;
- `d=3`, levels `1,2`, XYZ and rational non-orthogonal axes.

All exact residuals are zero. The upstream theorem has a broader exact test matrix; see its
own tests and proof-status statements.

## 2.4 Latest H⁶ corner checks (#37)

The local pendant-neighbour model was independently compared with the I/E0/E1/G block
weights for `d=2,3,4`, all four types, at 13 rational angle nodes. All exact residuals are
zero. The pendant-only model is not applied to type L, because L has an external
six-cycle. A separate exact local model includes the additional four-edge return
path and reproduces the full type-L weights for `d=2,3,4` at 13 rational nodes.
The extra `−12` in `W⁽⁰⁾₀₁` is therefore checked against a direct H⁶ trace, not only
against the symbolic weight table.

## 2.5 Matrix Schur results

For each tested level the direct full-graph Schur response and recursive matrix Schur
response were compared. The response has 3 ports and 2 internal coordinates per port.
The residuals are floating-point linear-algebra errors, not rational proofs. Independent
vertex-wise SU(2) gauge changes were also applied to the full matrix; the reduced
three-port response transforms by the corresponding boundary block-unitary conjugation
at levels 1–3, and the full spectrum is unchanged to numerical precision.

The scalar limit:
- matrix recursion at `theta=0` is blockwise `aI₂` on the diagonal and `bI₂` off
  diagonal;
- `a,b` agree with the existing Phi scalar recurrence;
- no claim is made that a nonzero SU(2) connection has an exact two-scalar recursion.

## 2.6 Kramers degeneracy / Hermiticity

The connection matrices are SU(2), and the assembled operators are Hermitian. The
finite spectra in the sweep have adjacent doublets consistent with the pseudoreal
fundamental representation of SU(2). The maximum pair splitting in the reported sweep
is on the order of \(10^{-14}\) to \(10^{-13}\), i.e. numerical eigensolver precision
relative to the unit-scale matrix entries.

This is a numerical symmetry check of the chosen finite matrices, not a separate
materials-strength property.
