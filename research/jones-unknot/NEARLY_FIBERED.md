# An unknotting crossing obstructs near fibering

**Theorem.** Let \(P\subset S^3\) have genus two and
\(\Delta_P=1\). Suppose a specified crossing change unknots \(P\)
and the oriented resolution at that crossing has two unknotted
components. Then
\[
  \dim_{\mathbb F_2}\widehat{HFK}(P,2;\mathbb F_2)
       \ \ge\ \dim_{\mathbb Q}\widehat{HFK}(P,2;\mathbb Q)
       \ \ge\ 4 .                                                   \tag{1}
\]
The two unknot hypotheses concern the individual components of
the resolution. In fact the resolution must be nonsplit.

**Watson consequence.** For a preferred quotient of a strong
inversion with positive mod-two Watson rank \(R\) and vanishing
integer Watson Euler polynomial,
\[
                              R\ge24 .
\]
This bound does not require the conjectural divisibility of special
lengths by four. In particular no tangle in this setting can have
the stable dimensions of \(Y_2\). The [formal contractions](ALL_SHORT.md#formal-models-for-every-allowed-gap)
illustrate why the algebraic deformation alone can miss the obstruction.

## Coefficients and the three models

For a knot in \(S^3\) the integral hat complex at each Alexander
degree is finite free on the chain level. The universal coefficient
theorem gives the first inequality in (1). There is a nonzero
**free** part at the top. Indeed a minimal Seifert surface \(S\)
has taut balanced complementary sutured manifold
\(M_S=S^3\setminus\operatorname{int}N(S)\), whose sutured Floer
homology has a \(\mathbb Z\) summand and identifies with the top
knot group by [Juhász, Theorems 1.4 and 1.5](https://arxiv.org/pdf/math/0609779#page=2).
The Euler characteristic at two is the coefficient of \(t^2\)
in the symmetric Alexander polynomial, hence zero by hypothesis,
using the [knot Floer conventions](LOW_RANK_FLOER.md#the-reduced-complex-and-its-two-first-differentials).
Thus the rational dimension is positive and even. In particular
mod-two dimension two would give rational dimension exactly two.
No general torsion-freeness assertion is involved.

Suppose the rational dimension is two. Apply
[Li–Ye, v3, Definition 1.1, Theorem 1.4 and Corollary 1.5](https://arxiv.org/pdf/2208.05382v3#page=2).
Definition 1.1 uses \(\mathbb Q\) in Heegaard Floer theory.
Corollary 1.5 gives near fibering in instanton theory, and
Theorem 1.4 is stated for the instanton group over \(\mathbb C\).
We use the stated corollary as an external result. The paper
gives the instanton proof and indicates the Heegaard Floer
analogue. There is no identification here of the full groups
of the two theories.

By [Li–Ye, Remark 2.1(1)](https://arxiv.org/pdf/2208.05382v3#page=7),
both the two-suture solid torus (M2) and the two-suture trefoil
exterior (M3) have top Alexander coefficient of absolute value two.
This already contradicts the vanishing coefficient. Only (M1)
remains, a solid torus with four longitudinal sutures. The proof
of their Theorem 1.4, first claim, shows that **any** maximal
collection of disjoint nonparallel minimal Seifert surfaces has
one member. Hence one can start with the surface for the specified
crossing and use a maximal family of nontrivial product annuli on
its complement. The remaining nonproduct piece is (M1) up to
ambient orientation reversal.

## What survives a product cut

Use integral homology here. For a product annulus \(B\) cutting
a sutured manifold \(M\), the relative homology \(H_*(M,R_-)\)
is the direct sum of the corresponding groups after cutting.
Indeed the collar of \(B\) and each of the two gluing faces
contribute an acyclic pair, since an annulus retracts to its
negative boundary circle. Relative Mayer–Vietoris gives the
claim also for a nonseparating cut. The copies of \(B\)
are new annular sutures and rounding collars does not change
the pairs. The same proof works with \(R_+\). Product pieces
have zero relative homology.

For (M1) either \(R_\pm\) is the union of two annuli, each with
core mapping to a generator of the solid torus. Thus
\(H_1(M_S,R_\pm)\cong\mathbb Z\) by the exact sequence of
the pair, from the kernel on \(H_0\). Since the original faces
are connected, this gives
\[
  \operatorname{coker}\big(H_1(S)\xrightarrow{i_\pm}H_1(M_S)\big)
                   \cong\mathbb Z ,                                \tag{2}
\]
where the maps push off the surface to its two sides.
As a check, in either (M2) or (M3) a single annulus maps by
multiplication by two up to sign on \(H_1\). The relative group
would be \(\mathbb Z/2\), forcing absolute determinant two for
the Seifert matrix, also excluding those two models.

## A surface for the specified resolution

Write \(L\) for the oriented resolution and \(\chi\) for maximal
Seifert Euler characteristic, with no closed components. Use the
original skein statement of [Scharlemann–Thompson, *Link genus and
the Conway moves*, Theorem 1.4 and Proposition 3.1, Figure 5](https://www.e-periodica.ch/cntmng?pid=com-001%3A1989%3A64%3A%3A37#page=7).
The two knot Euler characteristics are \(-3\) and \(1\), so
Theorem 1.4 gives
\[
                  -3=\chi(L)-1<1 .
\]
In particular a split pair of unknots is impossible. The Conway
skein relation gives zero Conway polynomial for \(L\) and hence
linking number zero. Proposition 3.1 for exactly this strict
inequality, or its sign reverse, gives taut surfaces \(S,F\) for
\(P,L\) respectively with \(S\) obtained from \(F\) by plumbing
a Hopf band. This use of the original proposition keeps the
specified smoothing, whereas the statement of
[Coward–Lackenby, Theorem 2.1](https://arxiv.org/pdf/0809.4142#page=5)
emphasizes the isotopy class of the crossing circle.

Since the summands meet along a square and \(S\) is connected,
\(F\) is connected. It has genus one by \(\chi(F)=-2\), with
two boundary components. The plumbing arc joins these components
because the resulting boundary is connected. The Hopf core has
diagonal entry \(\pm1\), with one mixed block zero. The
[Hopf pivot](T4_PLUMBING.md#proof) therefore gives (2) also
for \(F\). By [the Seifert form calculation](T4_PLUMBING.md),
each component of \(L\) is a primitive nonzero suture class
in \(H_1(M_F)\).

The [four-suture obstruction](HOPF_PLUMBING.md) now applies.
Its inputs are the model (M1) for the complement of the plumbed
surface, the primitive classes just obtained, and the nonsplit
pair of unknots of linking number zero. It gives a contradiction.
This excludes rational dimension two and proves (1).

## Application to the two full twists

Suppose \(N=16\) in the [Floer filling formula](FILLING_TRIANGLES.md)
and both components of the straight link are unknots. Each of the
[opposite full twists](FILLING_TRIANGLES.md#two-orientations-of-the-straight-link)
has a crossing change to the meridional unknot with that link as
its oriented resolution. The [Conway substitution](CONWAY_FILLINGS.md)
gives Alexander polynomial one. In the
[neighbor dimensions](FLOER_NEIGHBORS.md#orientation-and-knot-gradings)
the full twists have genus two, and the coefficient of \(t^2\)
in each unsigned dimension polynomial is exactly \(Z^D+Z^E\)
up to a common Maslov shift. Indeed only \(T_1\) contributes
and the central correction has Alexander degree zero. Thus both
mod-two top ranks are two, contradicting (1) **for either twist
separately**. No common choice of Hopf plumbing or of minimal
surfaces for the two signs is needed.

At \(R\le20\) the filling formula gives \(16\le N\le R\) and
\(8\mid N\), while the [component bound](BRANCH_FLOER.md)
forces both unknots. This is the excluded case. Finally
[\(4\mid R\)](ZERO_WATSON_EULER.md#a-knot-filling-restricts-cancellations)
gives \(R\ge24\). More generally if \(N=16\) at any rank, at
least one component must be nontrivial.

The argument is internal and uses the stated external theorems.
It neither produces a knot with unit Jones polynomial nor rules
out all higher ranks. There is no independent verification claim.
