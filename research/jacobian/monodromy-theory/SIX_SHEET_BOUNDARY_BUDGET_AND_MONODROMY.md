# The boundary budget for five- and six-sheet plane Keller maps

Let \(F:\mathbb A^2_{\mathbb C}\to\mathbb A^2_{\mathbb C}\) be polynomial
with nonzero constant Jacobian, and let \(N=[\mathbb C(x,y):\mathbb C(F)]\)
be its generic sheet degree. Write \(W\) for the entire affine
normalization of the target in \(\mathbb C(x,y)\). Monodromy below
means the action on the \(N\) sheets of this finite map off its reduced
branch locus. The Zariski main theorem identifies the polynomial
source with an open subset of \(W\).

The profile census below uses only the boundary and monodromy inputs.
The [coupled slice argument](PLANE_COUPLED_SLICE_ROTATION.md)
now excludes actual maps at both five and six sheets. It also excludes
ratio \(3/8\) at nine sheets by the reduced ratio bound and proves
separation for three identical groups directly. The conditional
arguments below retain their own hypotheses.

**Theorem (five- and six-sheet branch profiles).** If \(N=5\), every
irreducible branch curve has a transposition meridian and the
monodromy is \(S_5\). There are at most two ramified target curves.
If \(N=6\), the only possible profiles and monodromy groups are

| Distinct ramified target curves | Monodromy | Residual budget |
|---|---|---:|
| One transposition curve | \(S_6\) | 3 |
| Two transposition curves | \(S_6\) | 1 |
| One transposition curve and one 3-cycle curve | \(S_6\) | 0 |
| One 3-cycle curve | \(A_6\) | 2 |

In particular the natural five-sheet action of \(A_5\) is excluded.
Each ramified curve in the table is dominated by one boundary prime
with residue degree one. The table gives necessary conditions for
the original polynomial map.

The six-sheet census agrees with Sections 2–6 of
[the refined six-sheet budget](https://github.com/alok/jacobian-two/blob/ded8e67fb47c155f83ec9bd68af6014499fc2d61/docs/refined-six-sheet-budget.md).
Here the size of the support of each meridian is bounded before
classifying its generating group. This removes the need for a separate
imprimitive group exclusion. The pinned upstream Markdown has
SHA-256 \(9868eb4ce42287f990caf7a9034a55eb4acd1d6a834a3086da7fb4d1a3a1857d\).

## The weighted boundary identity

Use the resolution in Orevkov's Lemma 2.1. A connected component of
the part of the boundary with affine image is a chain with one
dicritical end \(E\). The dicritical curve minus its point over infinity
is an affine line \(E^\circ\). After passing to the Stein factor, a
constant chain meets \(E^\circ\) at just one point. Thus the map from
each \(E^\circ\) to its image in the contracted space is injective.
On the affine target the Stein factor is \(W\). Indeed its finite
normal algebra is the integral closure in the function field of the
resolution, and its fibres under the birational first map are exactly
the connected constant chains and the singleton fibres. This identifies
the affine local multiplicities \(\mu_{\pi(c)}\) of Orevkov with the
degrees of the local finite branches of \(W\) at \(\pi(c)\).

Denote the generic normal index of \(E\) by \(e_E\), and write
\(r_E:E^\circ\to B_E^\nu\) for its map to the normalization of its
affine target image. This is finite because any nonconstant target
coordinate is a polynomial on \(E^\circ=\mathbb A^1\) over which its
coordinate ring is finite. Passing to the integral closure in the
image field preserves this finiteness. After projective completion the
target is rational and its points at infinity have preimages among the
unique point at infinity of \(E^\circ\). Thus \(B_E^\nu\cong\mathbb A^1\).
Write \(d_E=\deg r_E\) and \(a_c\) for its local degree at \(c\).

For \(c\in E^\circ\), choose a nearby regular point in \(B_E^\nu\) mapping
to the smooth locus of the branch, with \(a_c\) preimages converging to
\(c\). Each of these preimages contributes \(e_E\) sheets after a small
normal displacement by Orevkov's generic local form in Lemma 3.1.
The normal displacement can be chosen within the neighbourhood defining
the finite local degree at \(\pi(c)\). It follows that
\(\mu_{\pi(c)}\ge e_Ea_c\), including at the attachment point of a
contracted chain. Distinct local branches are counted by disjoint
neighbourhoods before taking the normal displacement.

**Proposition (refined Orevkov identity).** In this resolution,
\[
 \sum_E(e_Ed_E+\delta_E)=N-1,\qquad
 \delta_E=\sum_{c\in E^\circ}(\mu_{\pi(c)}-e_Ea_c)\ge0.
\]
Indeed Orevkov's Lemma 4.2 sums \(e_E+\sum_{x\in\pi(E^\circ)}
(\mu_x-e_E)\) over \(E\). The injectivity just proved permits summation
over \(c\) instead of \(x\). Finite Riemann–Hurwitz for the polynomial
\(r_E\) gives \(\sum_c(a_c-1)=d_E-1\) because the missing point has
local degree \(d_E\). The formula follows term by term. In particular
an unramified dicritical counts in this identity with \(e_E=1\).

See [Orevkov's author retypesetting](sources/orevkov-three-sheet-author-1987.pdf),
Lemmas 2.1(a)–(c), 3.1, 4.2 and Corollary 4.3, PDF pp. 2, 4, 7.
The argument uses these statements in arbitrary degree, before the
separate specialization to three sheets in Section 6.
[Author copy and bibliographic record](https://www.math.univ-toulouse.fr/~orevkov/jc86.pdf).

## The sole branch curve and its normalization

For a reduced branch component \(B_i\) write \(c_i\) for the number of
sheets moved by a generic positive meridian. Above a generic smooth
point the boundary primes dominating \(B_i\) contribute \(d_E\)
disjoint cycles of length \(e_E\). Lemma 3.1 gives this generic local form on each branch. Thus
\[
 c_i=\sum_{E\to B_i,\ e_E>1} e_Ed_E,\qquad \sum_i c_i\le N-1.
\]
At a point \(y\in B_i\), each point of \(B_i^\nu\) over \(y\) contributes
at least \(c_i\) to the local degree sum. For each \(E\), sum
\(e_Ea_c\) over the finite preimage of that normalization point to get
\(e_Ed_E\), and use the disjointness of the neighbourhood counts.
Distinct preimages on a given \(E^\circ\) remain distinct under the
contractions. Consequently if \(2c_i>N\), the map \(B_i^\nu\to B_i\)
is injective.

**Proposition (sole branch support bound).** If the reduced branch
locus is one irreducible curve \(B\), then \(2c_B\le N\).

Suppose \(B^\nu\to B\) were injective. Since \(B^\nu\cong\mathbb A^1\)
and the map is finite, \(B\) is topologically contractible. By
Lin–Zaidenberg, in the formulation of Gurjar and Miyanishi, Theorem 2,
a polynomial target change gives \(B=\{X^m=Y^n\}\) with coprime positive
\(m,n\). Weighted dilations \((X,Y)\mapsto(r^nX,r^mY)\) give the
complement the product description by a sphere complement and a radial
interval. The norm on each positive dilation orbit is strictly
increasing from zero to infinity, so inclusion of the complement in
a ball about the origin induces an isomorphism on fundamental groups.

Over the origin, choose a point on a ramified dicritical. Orevkov's
unrefined bracket for that component contains that point's local
degree, with all other terms nonnegative. Hence its degree is at
most \(N-1\), and a second point of the finite fibre exists. By properness,
the inverse image of a sufficiently small ball separates into disjoint
neighbourhoods of the fibre points, each contributing sheets off the
branch. Its local monodromy is intransitive. The finite étale cover
over the global complement is connected by integrality of \(W\).
Purity for the finite map from the normal surface to the smooth plane
allows the entire nonétale image to be read from its ramified divisors.
The local-to-global fundamental-group isomorphism gives a contradiction.

See [Gurjar–Miyanishi, Theorem 2](sources/gurjar-miyanishi-contractible-curves-1996.pdf)
and [the normal-to-regular branch-purity criterion](https://stacks.math.columbia.edu/tag/0BMB).
In particular the argument concerns the reduced **ramified** target curve
of the finite normalization. It also applies when unramified omitted
primes have images elsewhere.

## Monodromy and the six-sheet cases with an unramified prime

A nontrivial meridian moves at least two sheets. For \(N=5\), any
meridian moving at least three sheets would be the only branch within
budget four, contradicting the sole branch support bound. For \(N=6\),
the same argument excludes all meridians moving at least four sheets.
The branch locus is nonempty for \(N>1\): otherwise purity would give a
connected étale cover of the simply connected affine plane of degree
\(N\). The possible positive supports in degree six are therefore
\(2\), \(2+2\), \(2+3\), and \(3\). A support of two is a single
transposition and a support of three is a single 3-cycle.

The meridians normally generate monodromy, by spanning a loop with a
disk in the plane and perturbing it to meet smooth branch points
transversely. If all generators are transpositions, the graph of their
supports, including conjugates, is connected by transitivity. Its
edges generate the full symmetric group. If a transposition and a
3-cycle occur in degree six, any nontrivial block size would be two or
three. A nontrivial permutation of blocks moves at least four sheets,
so every generating conjugate fixes every block setwise. This
contradicts transitivity. In the resulting primitive group the graph
of conjugate transpositions has components forming a block system and
has an edge. It is connected, so the group is \(S_6\).

If only 3-cycles occur, their supports form a connected hypergraph.
Beginning with one triple on a set \(S\), the generators already
contain \(A_S\). A triple with two old points and one new point grows
this to the alternating group on the enlarged set: conjugation by
\(A_S\), which is transitive on unoriented pairs, and inversion give
all triples made of the new point and pairs from \(S\). If a triple
has one old point \(v\) and two new ones \(x,y\), conjugate
\((v\,x\,y)\) to \((w\,x\,y)\) with \(w\ne v\) old. The product
\((v\,x\,y)(w\,x\,y)^{-1}\) has two old points and one new point,
and then the original triple adds the other new point. Connectedness
finishes the proof. All generators are even, so in this last case the
group is \(A_6\).

**Corollary (absence of a proper intermediate field).** For \(N=5,6\)
the monodromy action is primitive. The Galois closure correspondence
identifies an intermediate field with a subgroup containing a sheet
stabilizer, and such a subgroup defines a block containing that sheet.
Thus \(\mathbb C(F)\subset\mathbb C(x,y)\) has no proper intermediate
field. Every hypothetical map in these degrees belongs to the
[branch without an intermediate](../affine-complements/NORMAL_FORM_COVERAGE_AND_COMMON_LEADING_DIVISORS.md#1-three-global-coverage-obligations).

**Corollary (six sheets with an unramified boundary).** If an actual
omitted unramified boundary prime is present, a transposition curve
and a distinct 3-cycle curve are impossible. Two transposition curves
then force exactly three boundary primes, with
\((e_E,d_E)=(2,1),(2,1),(1,1)\) and \(\delta_E=0\) for each.
The boundary prime at the exceptional polar fold of type
\((p,r,n)=(2,1,5)\) uses two units of the budget because its own
normal index is two and its residue degree is one. The fold exponent
\(n\) is a local parameter of that model.

For the first statement, the ramified curves and any unramified
prime spend at least \(2+3+1=6\). In the two-transposition case
\(2+2+1=5\) forces equality in each summand. The
[unramified residue-degree theorem](../../hessian/hc4-triangular-graphs/UNRAMIFIED_BOUNDARY_RESIDUE_DEGREE_AND_TARGET_NORMALIZATION.md)
identifies its tangential degree as one even away from saturation.
The [exceptional fold chart](../../hessian/hc4-triangular-graphs/EXCEPTIONAL_POLAR_FOLD_WHOLE_CHARTS_AND_BIRATIONAL_IMAGES.md)
gives the local data used here. The two saturated transposition
curves still need an actual polynomial-admission or marked-trace
argument. Empty unramified boundary leaves the distinct transposition
and 3-cycle profile available to this count.

In the \(A_6\) case the sole branch normalization has a collision by
the local-to-global argument. Any such value has exactly two
normalization points above it, each contributing three sheets.
This exhausts the finite fibre degree. Every unramified omitted
prime has image disjoint from those collision values. The remaining
\(A_6\) admission problem includes the geometry away from them.

For either ramification index, an actual polar source velocity has
a [detectable marked trace at the original prime](../../hessian/hc4-triangular-graphs/EXCEPTIONAL_FOLD_POLYNOMIAL_ADMISSION_AND_MARKED_TRACE.md).
For pole order \(q>0\) along a prime of normal index \(e\), a marker
in the full finite order has trace pole order \(\lfloor q/e\rfloor+1\)
under a transverse target derivation. This locates the potentially
obstructing trace in both the index-two and the index-three cases.
Automatic ordinary codifferent membership for a first velocity
in a source-finite frame remains a separate condition.

The [finite cusp classification](KELLER_BOUNDARY_CUSP_PROFILES_AND_OREVKOV_INVARIANT.md)
determines the analytic singular branches from the six-sheet budget.
It also connects the saturated cases to the Orevkov invariant of
the reduced ramified curve.

## Finite check and source boundary

The [GAP census](verify_six_sheet_boundary_budget.py) enumerates
conjugacy classes of subgroups of \(S_5,S_6\), selects transitive
ones and enumerates all multisets of nontrivial meridian types
permitted by the budget and sole-branch bound. It checks normal
generation inside the candidate subgroup, including identical
cycle types in different conjugacy classes. Run it with
\(\texttt{sage -python}\) using SageMath 10.9 and GAP 4.15.1.
The geometric arguments above give the result directly. The census
controls their finite group consequences.

The [publisher record for Żołądek](https://www.sciencedirect.com/science/article/pii/S0040938308000207)
was checked for the bibliographic identity. The accessible abstract
and author bibliography did not supply the text of Theorem 6.12,
so the reported all-group degree-five exclusion still has a
primary-source verification task. The natural \(A_5\) mathematical
exclusion follows from the proof here using the separate sources
identified above.

## Independent Puiseux inputs and their scope

The geometric degree \(d\) used below is \(N\) above. All statements
concern complex polynomial plane maps with nonzero constant Jacobian.
They concern the degree of the field extension, not the total degrees
of the two polynomials. Two additional routes need to be distinguished.

* [Sigray, *Jacobian trees and their applications*](sources/sigray-jacobian-trees-2008.pdf),
  Definition 5.1 and Theorem 9.1, claims \(d\ge6\) for any
  counterexample. There is a numbering discrepancy. Statement 9.12
  calls its case type (3) with degree four, while the displayed table
  in Proposition 9.1 labels the degree-four \((2,3)\) row 4 and
  gives 6 in row 3. We use only the separately checked numerical
  obstruction at five below, conditional on the pole data. No inference
  here depends on resolving the numbering or verifying Żołądek's proof.
* [Jaswal, version 1, 13 December 2026](sources/jaswal-hexagon-2612.01596v1.pdf),
  Theorem 1.1 excludes \(6,7,8\) and Corollary 1.2 states \(d\ge9\)
  for a counterexample. Proposition 1.3 and §6 treat the earlier
  range in the same approach. The [release record](https://hexagonmath.org/2612.01596v1)
  describes an AI-assisted argument. We treat the preprint as
  **conditional** pending a proof audit. Below we separate uses of
  local claims from uses of the complete theorem. In particular its
  Table 1 and Lemma 6.1 have no nine-sheet case.

### Checking the pole count

Use Jaswal's normalization and notation. The common coprime degree
ratio is \(2\le\alpha<\beta\). Each pole vertex contributes
\(ts\alpha\beta/\nu\) with \(t,s,\nu\) positive integers. If \(\nu>1\)
it divides one of \(\alpha,\beta\) and the other multiplied by \(s\)
is 1 modulo \(\nu\). A lone vertex requires \(s\ge2\).
These are the inputs from Proposition 4.1 and Lemma 5.3. Each contribution
is at least \(\beta\). Indeed for \(\nu\mid\beta,\ \nu>1\) we have
\(s\alpha\ge\nu+1\), and for \(\nu\mid\alpha\) this is immediate.

At five sheets one vertex is necessary. If \(\nu\mid\alpha\), the
contribution is at least \(2\beta\). Otherwise
\(5=t(s\alpha)(\beta/\nu)\) forces \(s\alpha=5\), impossible.
This argument uses no table numbering.

For nine sheets the following list is exhaustive for these arithmetic
tests alone. The entry after the degree ratio lists \((t,s,\nu)\)
for each vertex. The last column gives the pole orders of \(g\) on
the smooth projective model of a general \(f\)-fiber by Proposition 4.1.

| \((\alpha,\beta)\) | Vertex data | Pole orders |
|---|---|---|
| \((2,3)\) | \((1,3,2)\) | \(3,3,3\) |
| \((2,3)\) | \((1,1,1),(1,1,2)\) | \(3,3,3\) |
| \((2,3)\) | \((2,1,2),(1,1,2)\) | \(6,3\) |
| \((2,3)\) | three copies of \((1,1,2)\) | \(3,3,3\) |
| \((3,4)\) | \((1,3,4)\) | \(4,4,1\) |
| \((3,8)\) | \((1,3,8)\) | \(8,1\) |

Indeed for a lone vertex with \(\nu\mid\alpha\), \(\beta\mid9\)
and \(2\beta\le9\), forcing \((\alpha,\beta)=(2,3)\) and
\((t,s,\nu)=(1,3,2)\). Otherwise \(s\alpha\ge4\) divides 9,
so \(s=\alpha=3,\ t=1,\ \nu=\beta\mid8\).
For multiple vertices \(\beta\le4\). With ratio \((3,4)\) the
only possible partition is \(4+5\), and a contribution 5 is impossible
since \(12ts/\nu\) is a multiple of 3 or 4. For \((2,3)\) the terms
are \(6ts\), \(3ts\) for odd \(s\), or \(2ts\) for \(s\equiv2\bmod3\).
Thus the only partitions are \(3+6\) and \(3+3+3\), giving the displayed
list. No entry asserts realization.

### A genus bound from the pole divisor

Here is a separate argument that also works for a map of degree three
without assuming an involution. Let \(C\) be a smooth projective
connected complex curve of genus \(p\). Write \(D=(H)_\infty\)
for a nonconstant rational function of degree \(m=2\) or \(3\).
Suppose \(g\notin\mathbb C(H)\) and
\((g)_\infty\le bD+E\) with \(E\) effective and \(b\) a positive
integer. Since \(m\) is prime, \(1,g,\ldots,g^{m-1}\) are linearly
independent over \(\mathbb C(H)\). The functions
\[
  H^i g^j,\qquad 0\le j<m,\qquad 0\le i\le n-bj
\]
are linearly independent over \(\mathbb C\) and lie in
\(L(nD+(m-1)E)\). For sufficiently large \(n\),
[Riemann–Roch](https://stacks.math.columbia.edu/tag/0B5B)
and the negative degree of the dual term give
\[
 m(n+1)-bm(m-1)/2\le nm+(m-1)\deg E+1-p,
 \qquad p\le(m-1)(bm/2+\deg E-1).
\]
In particular for \(m=3,\ b=3,\ E=0\) the upper bound is **seven**.

### A shorter six-sheet reduction using primitivity

It suffices to check the following portion of the preprint for degree
six. In the two single-vertex cases of Table 1 the lower bound on
\(k-l\) is 14, while \(H\) has degree one. Here \(k,l\) are the
normalized partial degrees of \(f\) and \(H\) is the polynomial part
of \(f^{1/\alpha}\) in the coordinates of §6. The genus inequality
\(2p-2\ge-12+4+7=-1\) contradicts rationality. For the double vertex
the lower bound is 36 and \(g\) has two poles of order three.
Thus \(2p-2\ge-12+4+18=10\). The nonconstant \(H\) has at most a
simple pole at each of those two points and no others. It must have
degree two since \(p\ge6\). These inputs occur in Proposition 5.4,
Lemmas 5.9, 5.13 and 5.16, and §6 through Corollary 6.3.

The genus inequality just proved with \(m=2,b=3,E=0\) forces
\(g\in\mathbb C(H)\) on each general fiber. Since every pole of \(g\)
lies over infinity, \(g\) is a cubic polynomial in \(H\) there. This
gives a proper intermediate field globally. Indeed reduce
\(1,H,H^2,H^3,g\) modulo \(f-T\) with \(f\) monic in one source
variable after a linear change. The coefficient matrix over
\(\mathbb C[T]\) has rank at most four at infinitely many \(T\),
hence over \(\mathbb C(T)\). The first four columns remain independent
since \(H\) is nonconstant on a general irreducible fiber. Hence
\(g=A(f,H)\) with \(A\in\mathbb C(T)[Y]\) of degree exactly three
in \(Y\), by specializing away from finitely many values. As \(f,H\)
are algebraically independent, the intermediate field
\(\mathbb C(f,H)\) has degree three over \(\mathbb C(f,g)\) and
index two in \(\mathbb C(x,y)\). This contradicts the
[no-intermediate-field result](#monodromy-and-the-six-sheet-cases-with-an-unramified-prime).
This route avoids the preprint's all-fibers step and Proposition 7.3
at six sheets. The earlier Puiseux and approximate-root inputs still
need verification.

### A nine-sheet test and the ratio three to eight

Assume the general tree, ramification and approximate-root statements
of Jaswal §§2–6, in their stated ranges. In particular, when using
Proposition 6.2 require the actual separation
\[
 \kappa_G(u_G-u_F)\ge t_G
\]
at every pole vertex \(G\) with closest preceding split \(F\).
Do not extrapolate Lemma 6.1. Under this separation \(H\) is nonconstant
and its pole orders are at most the corresponding orders of \(g\)
divided by \(\beta\), rounded down. Lemma 5.16 gives
\[
 2p-2\ge -18+r_\infty+\max((k-l)/2,k-2l),
\]
where \(r_\infty=9-\#\{\text{distinct poles of }g\}\).

For \(\beta=3\) the pole divisor of \(g\) is \(3D_0\) with
\(\deg D_0=3\). If \(m=\deg H=2\), the odd degree of \(g\) prevents
factorization through \(H\), so use \(b=3,\ E=3(D_0-D)\) to obtain
\(p\le5\). For \(m=3\), \(D=D_0\). A genus above seven would force
a cubic polynomial in \(H\) on every general fiber by the same pole
argument as at six. At a pole above a vertex we then attain the order
\(t_G\), since the indicated \(g\)-pole orders are
\(3t_G\) (the root at zero, if present, has \(\nu_G=1\)). Under Lemma 6.4 and Proposition 7.3 this polynomial
factorization is impossible. Thus \(p\le7\), including the rational
case \(m=1\). In particular \(k-l\le48\), sharpened to 46 for poles
\(6,3\). For \(\beta=4\), \(m\le2\). At \(m=2\) use \(b=4\) and
the single residual simple pole as \(E\), giving \(p\le4\) and
\(k-l\le36\). For \(\beta=8\) only \(m=1\) is possible, giving
\(p=0\) and \(k-l\le18\).

First check separation in the five rows with at most two vertices
using the general split relations. In §5 notation we have
\[
 \kappa_G(u_G-u_F)=\nu_G K_F/\varepsilon-K_G>0,\quad
 K_G=t_G(\alpha+\beta),\quad z_G=t_G(\alpha+\beta-1/s)/\nu_G.
\]
Here \(\varepsilon=1\) except for the root zero, where it is
\(\nu_F\). The first equality follows from Lemma 5.5(a) and the
last two from Proposition 4.1. At the terminal split \(z=1-l/k<1\).

* In all three single-vertex rows, \(s=3,\ t_G=1,\ z_G>1\).
  The vertex has a predecessor with one descending direction,
  whose multiplicity \(q\ge2\) divides \(M_G=3\) by Lemma 5.1 and
  Corollary 5.2(c). Thus \(q=3\). For \(\varepsilon=1\) separation
  is a positive integer. Otherwise the predecessor has a side, since
  a split has a nonzero root. Lemma 5.7(b) gives
  \(K_F>3\varepsilon z_G/2\), so the separation exceeds
  \((\alpha+\beta-1)/2\ge2\).
* In either two-vertex row the pole vertices have \(M_G=s=1\)
  and \(z_G=2,4\), respectively. Follow either arm back up to but
  excluding the merge. At every step the incoming multiplicity
  divides one. By Corollary 5.2(a) the preceding one-direction
  split again has \(M=1\), no side and a nonzero orbit. By
  Lemma 5.7(a), its \(z\) equals that of the next split times
  \(e/(1+(e-1)\nu)\le1\), where \(\nu\ge2\). Thus the first
  splits after the merge still have \(M=1\) and their \(z\)'s
  are at most 2 and 4 respectively.
  If a pole vertex is reached directly from the merge through zero
  with \(\nu_F>1\), both outgoing multiplicities are one, and
  Lemma 5.5(a) gives the other child's \(z\) as \(\nu_F z_G\).
  This is possible only for \(z_G=2,\nu_F=2\). Here \(\nu_G=2\)
  so separation is integral and \(t_G=1\). In all other cases
  \(\varepsilon=1\) and the positive integer separation suffices,
  including \(t_G=2\) since then \(2K_F-10\) is even.

For the last row \(K_G=11,\ j_G=9,\ M_G=3,\ b_G=33,\ \nu_G=8\).
Thus \(z_G=4/3,\ \Delta_G=j_Gz_G=12\) and
\(i_F=j_G/q=3\).

* With a side, \(K_F>2\varepsilon\), so
  \(\Delta_F\ge12+3K_F\ge21\) by Lemma 5.7(b).
* Without a side, in Lemma 5.7(a)
  put \(\nu=\nu_F\ge2\). We have
  \(3K_F(1+(e-1)\nu)=4(1+e\nu)\), \(e\ge1\).
  The coprime factors \(1+(e-1)\nu,1+e\nu\) force the former to
  divide 4. The only possibility besides \(e=1\) is \(e=2,\nu=3\),
  giving the impossible \(K_F=7/3\). Thus
  \(\Delta_F=\nu\Delta_G\ge24\).

Lemma 5.5(d) now gives \(k-l\ge21\), contradicting 18.
This conditionally eliminates the normalized ratio \(3/8\) at nine
sheets.

### Separation for three pole vertices at nine sheets

Assume the pole data and split relations through Lemma 5.7 of Jaswal.
For three copies of \((2,3,1,1,2)\), **every pole vertex satisfies
(6.1)**. This step uses neither the approximate-root estimate nor
the all-fibers obstruction.

Each pole vertex \(G\) has \(j_G=2,\ M_G=1,\ z_G=2,\ t_G=1\).
On an arm leading to a single such vertex, the first split after
the merge (possibly the vertex itself) has \(M=1,\ z\le2,\ j\ge2\).
Indeed the incoming multiplicity divides \(M\) by Lemma 5.1.
At each preceding one-direction split Corollary 5.2(a) then gives
\(M=1,\ a=\nu\ge2\), with just a nonzero orbit of simple roots.
Reading towards the merge multiplies \(j\) by \(\nu\) and \(z\)
by \(e/(1+(e-1)\nu)\le1\) by Lemma 5.7(a).

Write \(F\) for the split immediately before \(G\). If the edge
has \(\varepsilon=1\), its separation \(2K_F-5\) is a positive
integer, as required. Otherwise the root is zero and
\(\varepsilon=\nu_F>1\). Its multiplicity is one, so \(i_F=j_G=2\),
\(\rho_F=a_F/b_F<1\), and Lemma 5.5(a) gives
\[
  K_F(1-\rho_F)=2\nu_F.
\]
There are no sides because their positive multiplicities would be
less than \(\rho_F\). There is at least one other direction since
\(F\) is a split. For every other orbit the root is nonzero, so its
next split \(L\) with incoming multiplicity \(q\ge1\) satisfies
\[
 z_L=K_F(1-\rho_F/q)\ge2\nu_F\ge4.
\]
This excludes any arm leading to a single vertex. By Lemmas 4.2
and 5.3 each direction leads to a pole vertex and distinct directions
give disjoint classes up to conjugacy. Thus there is just one other
direction, leading to both remaining vertices.

Let \(B\) be the merge of those two paths and \(J=j/M\).
Both outgoing multiplicities at \(B\) equal one by the arm argument.
There are no sides. Both next splits have \(j=i_B\ge2\).
A zero root with \(\nu_B>1\) is impossible here as well. In fact,
on every single-vertex arm \(z=2\) exactly. Backwards induction in
Lemma 5.7(a) gives \(K(1+(e-1)\nu)=2(1+e\nu)\), so coprimality
forces \(1+(e-1)\nu\mid2\) and \(e=1\). Thus at \(B\) both
values of \(\varepsilon\) agree by Lemma 5.5(a), and at most one
orbit could be zero. Consequently \(a_B=2\nu_B\), also when
\(\nu_B=1\). As \(b_B\equiv1\bmod\nu_B\),
\(M_B=\gcd(a_B,b_B)\le2\). Now Lemma 5.6 gives
\[
 2=i_F\ge J_L\ge J_B=i_B\,2\nu_B/M_B\ge2.
\]
Each intervening one-direction split would introduce a factor
of at least two in the middle inequality. Hence \(L=B\),
\(\nu_B=1,\ M_B=2,\ a_B=2\). The even integer \(b_B\) exceeds two
because \(1>\rho_B\). Using \(K_B(1-2/b_B)=2\) gives
\[
 z_L=z_B=2(b_B-1)/(b_B-2)\le3,
\]
contradicting \(z_L\ge4\). This finishes the separation proof.

Combining the six rows, the earlier bounds \(p\le7,\ k-l\le48\)
therefore hold for every normalized nine-sheet candidate under the
stated Puiseux, ramification, approximate-root and factorization
inputs. The exclusion of \(3/8\) needs no all-fibers obstruction.
The other five rows still require exclusion or realization. One
test for the three equal vertices is to impose \(\Delta\le48\)
at both merges in the binary tree and at the sole merge in the
three-direction tree, then enforce \(z=1-l/k<1\) at the terminal
split. These restrictions do not establish plane inversion.
