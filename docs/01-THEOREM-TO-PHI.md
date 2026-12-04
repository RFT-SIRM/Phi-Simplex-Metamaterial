# 1. From the current theorem results to Phi-Genesis

## 1.1 The actual theorem baseline

The source baseline is the current `main` history of
[`RFT-SIRM/Evgeny-Theorem`](https://github.com/RFT-SIRM/Evgeny-Theorem/commits/main/),
not an earlier README snapshot.

The relevant sequence is:

| Commit | New content | Consequence for this project |
|---|---|---|
| `c68290c` (#34) | SU(2) operator on Sierpiński simplex graphs; H⁴/H⁶ identities; arbitrary axes; exact certificates | Defines the volume/face graph operator and trace invariants |
| `58d8b44` (#35) | Separate all-edges H⁴ law for arbitrary axes | Must not be conflated with the one-flux-edge model |
| `0beff83` (#36) | H⁶ block type rule | A block is classified by endpoint degrees and the number of external six-cycles |
| `d31b4f0` (#37) | Glued corner equals pendant-neighbour correction for H⁶ | Supplies a local boundary correction model for glued corners |

The construction used below is **model one**: only the oriented edge `(cell[0], cell[1])`
of each elementary simplex carries the SU(2) link. The separate `model all` result
rotates every edge of every simplex and has different Fourier coefficients. It is not
used in this package's core or face matrices.

## 1.2 H⁴: block-local pair invariant

For `SG_d(m)`, write `r=d+1`, `phi=theta/2`, and
`s=sin(phi)`. Let the link axis in cell `k` be the real unit vector `n_k`.

For the theorem convention `H⁻=D−A_U`, the arbitrary-axis H⁴ defect is

```math
\Delta_4 = -16s^2 \sum_{b=0}^{r^{m-1}-1}
\left[
\sum_{j=2}^{d} \left(1-n_{rb}\cdot n_{rb+j}\right)
+
\sum_{i=1}^{d-1}\sum_{j=i+1}^{d}
\left(1-n_{rb+i}\cdot n_{rb+j}\right)
\right].
```

Only pairs of cells within the same level-one block contribute; the first pair `(0,1)`
is excluded. The pair-holonomy identity is

$$
\mathrm{Tr}(U_nU_m^\dagger) =2\cos^2\phi+2\sin^2\phi(n\cdot m).
$$

For the XYZ assignment `X,Y,Z` by `k mod 3`, this gives

$$
\Delta_4=-16(N_{\mathrm{diff}}(d)-1)(d+1)^{m-1}s^2.
$$

Here `N_diff(d)` is the number of pairs `0<=i<j<=d` of cells in one level-one block whose axes differ under the `k mod 3` assignment. It includes the pair `(0,1)`, which the `-1` then removes. Thus `N_diff(2)=3` and `N_diff(3)=5`.


In particular:
- `d=2`: $\Delta_4=-32\cdot3^{m-1}s^2$;
- `d=3`: $\Delta_4=-64\cdot4^{m-1}s^2$.

The independent exact implementation in this package matches the block sum at nine rational
angle nodes for `d=2,3`, levels `m=1,2,3`, using non-orthogonal rational axes. This is a
finite exact certificate for those cases. The upstream written argument is broader, but
the full SG3 H⁴ proof is not entirely formalized in Lean; the Lean sublemmas and graph
counting modules have narrower proof scopes.

## 1.3 H⁶: the essential new information in commits #36 and #37

For arbitrary axes, the theorem records

$$
\Delta_6=\sum_b \left(2a_{0,b}s^2+4a_{1,b}cs^2-4b_{3,b}s^3\right), \qquad c=\cos\phi,
$$

where

<p>
<i>a</i><sub>0,b</sub> = ∑<sub>i&lt;j</sub> <i>W</i><sub>ij</sub><sup>(0)</sup> (<i>n</i><sub>i</sub> · <i>n</i><sub>j</sub> − 1)
</p>

<p>
<i>a</i><sub>1,b</sub> = ∑<sub>i&lt;j</sub> <i>W</i><sub>ij</sub><sup>(1)</sup> (<i>n</i><sub>i</sub> · <i>n</i><sub>j</sub> − 1)<br>
<i>b</i><sub>3,b</sub> = ∑<sub>j ≥ 2</sub> <i>W</i><sup>(3)</sup> det(<i>n</i><sub>0</sub>, <i>n</i><sub>1</sub>, <i>n</i><sub>j</sub>)
</p>

There are no cross-block pair terms in this H⁶ law. The determinant term is the
orientation-sensitive, chiral invariant; it is not recoverable from pairwise dot products
alone.

Each level-one block has one of five types, determined by
$(\deg v_0,\deg v_1,c_6)$, where `c6` counts external simple six-cycles through the
designated path $v_0-m_{01}-v_1$:

| Type | Graph-theoretic datum | Meaning |
|---|---|---|
| I | `(d,d,0)` | whole graph at level 1 |
| E0 | `(d,2d,0)` | corner 0 remains an outer graph corner |
| E1 | `(2d,d,0)` | corner 1 remains an outer graph corner |
| G | `(2d,2d,0)` | both designated corners are glued |
| L | `(2d,2d,1)` | both glued and one external six-cycle closes the path |

The difference between G and L is topological, not an arbitrary fitting label. Type L has
one six-cycle that traverses the two designated rotations, with contribution represented
by the additional `−12` in $W^{(0)}_{01}$.

### Mirror reversal isolates the H⁶ chiral invariant

The H⁴ block law depends only on pairwise dot products, so it is invariant under
any orthogonal transformation of all axes, including an improper mirror. The H⁶
law contains the additional scalar triple product
$\det(n_0,n_1,n_j)$. Under the mirror
$(x,y,z)\mapsto(-x,y,z)$, all dot products are unchanged and every triple
product changes sign. Exact 13-node trace fits confirm, for SG2 `d=2,m=3` and
SG3 `d=3,m=2`, that

$$
(a_0,a_1,b_3)\longmapsto(a_0,a_1,-b_3).
$$

Consequently the difference between the two handed configurations is

$$
\Delta_6(n)-\Delta_6(n_{\mathrm{mirror}}) =-8b_3\sin^3(\theta/2).
$$

This gives a precise handedness control variable absent from H⁴. It is a
spectral invariant, not yet a measured mechanical performance advantage.

### The #37 pendant-neighbour interpretation

For I/E0/E1/G, the correction from a glued corner is reproduced by attaching `d`
pendant neighbours to that corner, giving each pendant a diagonal degree entry `2d`
and an identity connection to the corner. The corner's own degree is thereby raised from
`d` to `2d`. The #37 result separates:
1. the change in the diagonal degree term; and
2. the remaining closed two-step excursions $v\to w\to v$ through the neighbouring
   block.

A pendant-only replacement does **not** model type L: its external six-cycle must be
retained separately. The independent exact check here reproduces the #37 pendant model
for `d=2,3,4`, all types I/E0/E1/G, at 13 rational angle nodes. A separate
local graph model adds the external four-edge return path and verifies type L
for `d=2,3,4` at the same 13 rational nodes; this checks the extra `−12`
weight as a genuine six-cycle contribution rather than as a fitted correction.

### Proof boundary

The H⁶ coefficients and block law are supported by exact finite certificates and
regression tests at the levels listed in the upstream `SG3D_H6_DEFECT.md` and
`SG3D_H6_BLOCK_LAW.md`. The all-dimension weight polynomials were fitted at low
dimensions and checked at higher dimensions; the upstream note explicitly says they
were not derived term-by-term from the trace expansion. This package therefore calls
them an **exactly checked block law on the stated finite cases**, not a new Lean theorem
or an all-dimensions formal proof. The extended independent exact checks cover SG2 `m=4,5` and SG3 `m=3,4` for rational non-orthogonal axes; the base checks include XYZ and rational axes at the lower levels. The SG2 signless Phi map is checked through `m=5`. In this package, the extended exact cases cover SG2 `m=1..5` and SG3 `m=1..4` with rational non-orthogonal axes; lower levels also include XYZ. The SG2 signless Phi projection is checked through `m=5`.

## 1.4 What Phi-Genesis contributes

The current `Phi-Genesis` operator is the SG2 signless graph Laplacian

$$
Q_N=D_N+A_N.
$$

Its local-face signed version is vertex-gauge conjugate to $Q_N$, so it has the same
spectrum. Its three-corner Schur response is S3-invariant and has scalar entries

$$
S_N(\lambda)=(a_N-b_N)I_3+b_NJ_3,
$$

with boundary channels $A_1=a_N+2b_N$ and $E=a_N-b_N$.

The current scalar recursion starts from

$$
a_0=2-\lambda,\quad b_0=1,\quad c=2a+\lambda-b
$$

and updates

$$
a'=a-\frac{2b^2(c+b)}{c(c+3b)},\qquad b'=-\frac{b^2(c-b)}{c(c+3b)}.
$$

This is exactly the zero-connection specialization of the matrix-valued recursion below.
It is not valid to assume that the same two scalar coefficients describe a non-Abelian
connection.

## 1.5 Correct projection: matrix-valued three-port Schur response

At each SG2 vertex replace the scalar state by $\mathbb C^2$. For each edge use an SU(2)
link $U_{uv}$, with $U_{vu}=U_{uv}^\dagger$, and form Phi's signless connection lift

$$
Q_N^+(U)=D_N\otimes I_2+A_U.
$$

For boundary vertices $B$ (three corners) and internal vertices $I$, define

$$
S_N^U(\lambda)= Q^+_{BB}-\lambda I_6- Q^+_{BI}(Q^+_{II}-\lambda I)^{-1}Q^+_{IB}.
$$

This is a $6\times6$ matrix, or a $3\times3$ matrix of $2\times2$ blocks. It is
Hermitian wherever the eliminated block is invertible. Under independent SU(2) changes of
basis at the three boundary ports, it transforms by block-diagonal unitary conjugation.
The two scalar parameters `a,b` are recovered only when all links are the identity and
the full S3 boundary symmetry is present.

### Recursive gluing and the lambda correction

SG2 level `m+1` is three copies of level `m`, glued pairwise at their corners. The child
port maps are

$$
(0,1,2)\mapsto(0,3,4),\quad (0,1,2)\mapsto(3,1,5),\quad (0,1,2)\mapsto(4,5,2),
$$

where parent ports `0,1,2` are outer corners and `3,4,5` are the shared midpoints.

Let `P` duplicate parent coordinates into the three child boundary spaces. Assemble

$$
A=P^\dagger\mathrm{diag}(S_0,S_1,S_2)P.
$$

Each midpoint has appeared in two child matrices, each of which already contains the
shift `−lambda I₂`. Restore one copy by adding `+lambda I₂` to the three midpoint
diagonal blocks, then eliminate those six complex midpoint coordinates by a Schur
complement. Omitting this correction double-counts the midpoint mass shift.

The recursion implemented in `src/phi_simplex/model.py` agrees with direct elimination
of the full SG2 connection matrix (including the level-2/3 blocks whose theorem H⁶
classification contains type-L external cycles) for:
- levels `0,1,2,3`;
- `theta=0` and `theta=1.1`;
- XYZ and rational non-orthogonal SU(2) axes;
- `lambda=0.137`.

The maximum Frobenius residual over these checks is $5.44\times10^{-16}$. At zero
connection the matrix recursion reduces to Phi-Genesis's scalar `a,b` recurrence with
maximum residual $6.21\times10^{-17}$. A separate local-gauge test applies a
different SU(2) basis rotation at every graph vertex and verifies
$S(GHG^*)=G_BS(H)G_B^*$ at levels 1–3; the largest Schur covariance residual is
$6.46\times10^{-16}$, and the full spectrum is invariant to $2.20\times10^{-14}$.

## 1.6 Exact sign-convention bridge for the face modules

The theorem's H⁶ operator is $H^-=D-A_U$, while Phi's signless operator lift is
$Q^+=D+A_U$. They must not be silently identified.

For the SG2 (`d=2`) model-one face operator, exact rational trace calculations at 13
angle nodes show that the tested H⁶ defect transforms as

$$
(a_0,a_1,b_3)_{Q^+}=(a_0,-a_1,-b_3)_{H^-}.
$$

This was independently checked for levels `m=1,2,3` with:
- the XYZ axis pattern; and
- a rational non-orthogonal axis assignment.

The result is recorded as a finite verified sign map, not as an all-level theorem.
For SG3 (`d=3`) this simple sign map does not hold: the direct level-one coefficients
already differ in their $a_0$ term. Therefore the volume core retains the theorem's
`D−A_U` convention; the four Phi-derived triangular face modules use `D+A_U`.

## 1.7 Eighth-frequency-moment lift for the isolated SG3 core

The eighth-frequency-moment expression already recorded in the preliminary
`PATENT.md` can be derived directly from the current SG3 H⁴ theorem; it is not a
separate H⁸ trace theorem.

For a complex matrix `A`, define its realification

$$
\mathcal R(A)= \begin{pmatrix} \mathrm{Re} A&-\mathrm{Im} A\\ \mathrm{Im} A&\mathrm{Re} A \end{pmatrix}.
$$

Realification is an algebra homomorphism and
$\mathrm{Tr}(\mathcal R(A)^p)=2\mathrm{Re}\mathrm{Tr}(A^p)$.
For the Hermitian connection Laplacian $H^-=D-A_U$, the trace is real. If the
isolated core stiffness is $K=\kappa\mathcal R(H^-)$ and its mass matrix is
$M=M_0 I$, then the generalized eigenvalues are $\omega_j^2$, and

$$
\sum_j\omega_j^8 =\mathrm{Tr}\left((M^{-1}K)^4\right) =2\left(\frac{\kappa}{M_0}\right)^4\mathrm{Tr}((H^-)^4).
$$

The SG3 model-one H⁴ identity gives

$$
\boxed{ \Delta\sum_j\omega_j^8 =-128\left(\frac{\kappa}{M_0}\right)^4 4^{m-1}\sin^2\left(\frac{\theta}{2}\right) }.
$$

This is an exact algebraic consequence of (i) the realification trace identity,
(ii) the mass/stiffness scaling above, and (iii) the upstream SG3 H⁴ formula. The
all-level SG3 H⁴ proof boundary remains the upstream one: written structural proof
and exact finite certificates, with supporting Lean sublemmas but not a fully
Lean-formalized graph theorem. The expression applies only to the isolated SG3 core.
The four face panels and their interface springs change the complete matrix, so this
formula must not be transferred to the coupled assembly without recomputing its fourth
stiffness moment.
