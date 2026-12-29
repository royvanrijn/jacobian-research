# Adjacent slopes and the tame-level-one eigencurve at two

**Theorem S2 (Spectral curve).**
Let \(W\) be the even weight disc at two, \(w=\kappa(5)-1\), and let
\(P(w,X)=\det(1-XU_2\mid S^\dagger_\kappa)\) be the cuspidal
Fredholm series of tame level one. Its zero space \(Z\) in
\(W\times\mathbb A^1\) is reduced and geometrically irreducible.
It lies in \(W\times\mathbb G_m\) and all its slopes are positive.
Already over \(\mathbb C_2\), the restriction to **each closed weight
disc of rational depth contained in \(W\) and containing**
\[
                         D_*=\{v_2(w-w_6)\ge5\},
               \qquad w_k=5^k-1,
\]
is reduced and irreducible. Here and below a restriction concerns the
entire spectral coordinate.

The [separate transfer S2.4](#transfer-to-hecke-eigenvalues) gives one
geometrically irreducible cuspidal component and one Eisenstein component
for the full eigencurve in this setting. These are internal written
results using [G2](GHOST_TWO.md) and [BC1](BUZZARD_CALEGARI.md).
They concern only \(p=2\), tame level one.

The key is a common starting disc where every slope is simple. For
each adjacent pair a path from that disc ends in a segment of width
two. If two factors split the pair, a quotient of their coefficients
would have valuation constant in every inward direction and moving
with speed two outwards. A polynomial reduction rules this out.
We also compute the quadratic on the face directly.

[Liu–Truong–Xiao–Zhao, v4, Theorem 1.16 and §9](https://arxiv.org/pdf/2302.07697)
prove their modular result for \(p\ge11\) with an absolutely irreducible
residual representation and reducible very generic inertia at \(p\).
We adapt the three steps of §9.11, in particular Definition-Lemma 9.10.
Their Theorem 9.6 uses a different ghost series. Here we can work
on individual paths without determining the global vertex loci.

## The family and its Gauss polygons

Use \(v=v_2,\ v(2)=1\). For the analytic family we use
[Buzzard–Calegari, §7, pp. 15–17](https://arxiv.org/pdf/math/0503362)
in their precise setting \(p=2,N=1\), and
[Buzzard, *Eigenvarieties*, Lemma 2.13, §§5–7](https://www.ma.imperial.ac.uk/~buzzard/maths/research/papers/eigenvarieties.pdf).
On a weight affinoid take the overconvergence radius sufficiently
small for the Hecke action. The forms are the Eisenstein twist of
functions on the overconvergent disc, \(U_2\) is compact and its
Fredholm determinant is independent of the sufficiently small radius.
The zero constant term submodule is the cuspidal module here. It is
a Banach direct summand, with quotient of rank one acted on by
\(U_2=1\). Thus the full determinant is \((1-X)P\). Base change of
the determinant and the radius comparison give compatible analytic
coefficients of \(P\) specializing to those of G2. In particular
on the small character chart §7 explicitly compares the spaces of
§§2–3 used in G2.1.

Write \(G=\sum g_i X^i\) for the ghost series of G2. On
\(v(w)\ge\delta>0\), every ghost root in weight has valuation at
least three and \(\deg g_i=i(i+1)/2\). Thus the heights are bounded
below by \(\min(\delta,3)i(i+1)/2\). This convex bound holds on their
lower hull and by G2 for the coefficients of \(P\) as well. This gives
uniform entireness, and positivity follows from the first slope.
The constant term in \(X\) is one.

In fact let \(F\) be **any** entire series on such a closed disc over
\(\mathbb C_2\), normalized by \(F(w,0)=1\), with the pointwise
polygons of \(G\). Equality holds at every Gauss point of a subdisc.
For rational depth and a fixed real supporting slope \(b\), compute
\[
             \min_i\{v(f_i)-ib\},\qquad F=\sum_i f_i X^i.       \tag{1}
\]
Uniform entireness and the term 1 reduce both minima to finite lists.
At rational radius each nonzero coefficient on either list attains
its Gauss norm simultaneously at a single point. Scale to a unit
disc and avoid the zeros of the finitely many nonzero polynomial
reductions in the infinite residue field. Apply pointwise equality
there. For arbitrary real depth use continuity along nested discs,
since each coefficient norm is a uniform limit of polynomial norms
and the lists in (1) are locally finite. The minima for all \(b\)
determine the polygons.

## An isolated pair at every index

Use just the chart \(k=4Z'+2\), writing \(Z'\) for the variable called
\(Z\) in BC1. It maps to \(w=\exp((4Z'+2)\log 5)-1\). On integral
\(Z'\) this is an analytic disc isomorphism onto \(v(w-w_2)\ge4\),
by the inverse logarithm. Differences gain four in valuation.
Thus the disc \(v(Z'-1)\ge1\) is \(D_*\).
Write \(\eta(K,s)\) for the Gauss valuation of depth \(s\) about \(K\)
in this coordinate. In particular \(\eta(t,1)\) is the same point
for all odd \(t\).

**Lemma S2.1 (Adjacent collisions).**
For any \(n\ge1\) put
\[
          t=2n+1,\qquad E=1+v\big(n(n+1)(n+2)\big)\ge2.       \tag{2}
\]
Along \(\eta(t,s)\), \(1\le s<E\), positions \(n,n+1\) in the
ghost list are separate singleton blocks. For \(E-1<s<E\) the gap
between them is \(2(E-s)\). At \(s=E\) they form exactly one block
of length two, and remain such at
\[
              \eta(t+2^E\alpha,E+\epsilon),
              \qquad \alpha\in\mathcal O_{\mathbb C_2},
              \quad 0<\epsilon<1.                             \tag{3}
\]
The cuts at \(n-1\) and \(n+1\) persist throughout, with cut zero
understood as the origin.

**Proof.**
We compare consecutive height differences before taking the hull.
Use [Bergdall–Pollack, Definition 2.1 and Example 2.2(i)–(ii)](https://arxiv.org/pdf/1611.03804),
also derived from the dimensions in [G2 (21)](GHOST_TWO.md#matching-the-ghost-ratios).
The weight roots of \(g_i/g_{i-1}\), indexed by half-weight, are
\([4i+2,6i-1]\cup\{6i+1\}\) and its poles are \([3i+1,4i-1]\),
all simple. The respective counts are \(2i-1,i-1\).
Write \(V(a)\) for the Gauss valuation of \(Z'-a\). Each even
half-weight contributes three to the valuation of its linear factor
by the log isometry. An odd half-weight \(2a+1\) contributes
\(4+V(a)\). On the zero list these \(a\) run from \(2i+1\) to
\(3i\), and on the pole list from \(\lfloor(3i-1)/2\rfloor+1\)
to \(2i-1\). Hence the height differences are
\[
  \lambda_i=4i-\lfloor i/2\rfloor+
       \sum_{a=2i+1}^{3i} V(a)
       -\sum_{a=\lfloor(3i-1)/2\rfloor+1}^{2i-1}V(a).
\]
Put \(b_h=\lfloor(3h-1)/2\rfloor\). Since \(Z'\) is odd
throughout \(D_*\) in the sense \(v(Z'-1)\ge1\), subtracting
gives the specialization of [BC1 (13)](BUZZARD_CALEGARI.md#the-geometry-of-one-step)
\[
 \lambda_{h+1}-\lambda_h=
 2+(b_{h+1}-b_h)+\sum_{a=3h+1}^{3h+3}V(a)
       +\sum_{a=b_h+1}^{b_{h+1}}V(a)-2V(2h+1).                \tag{4}
\]
In particular at the common start all gaps are positive since
\(V(2h+1)=1\) and \(b_{h+1}-b_h\ge1\).

At \(\eta(t,s)\), \(V(a)=\min(s,v(t-a))\). In (4) for \(h=n\)
the first positive list has \(a-t=n,n+1,n+2\), and the second
has \(2(t-a)\) running over exactly the even members of that triple.
Restoring the length of the second list yields
\[
 \lambda_{n+1}-\lambda_n
 =2-2s+\sum_{q=n}^{n+2}\big(\min(s,v(q))+\min(s+1,v(q))\big). \tag{5}
\]
If any \(v(q)>s\) the gap is at least two. Otherwise it is
\(2(E-s)\). All three valuations are at most \(E-1\).
Thus the gap is positive up to \(E\) and vanishes there. At (3)
only the central negative term of (5) can change, so the gap
is \(-2\delta\), where \(\delta=V(t)-E\in[0,\epsilon]\).

For the neighboring cuts we need control arbitrarily far away.
For \(d\ge1\) consider either \(\lambda_n-\lambda_{n-d}\)
when \(d<n\), or \(\lambda_{n+1+d}-\lambda_{n+1}\). In each case
sum (4) with \(h=n-j\) or \(h=n+j\), \(1\le j\le d\).
The constants contribute at least \(3d\), and the first positive
lists give \(3d\) consecutive integers, at least \(\lfloor3d/2\rfloor\)
of them odd. The negative terms cost at most
\(2\sum_{j=1}^d v(2j)=2d+2v(d!)\) along the path to depth \(E\).
Consequently both differences are at least
\[
             d+\lfloor3d/2\rfloor-2v(d!)
                         \ \ge\ \lfloor d/2\rfloor+2,
\]
using \(v(d!)\le d-1\).

At (3) the first positive lists pay an additional
\(\lfloor3d/4\rfloor\) or more from the residue class of \(t\)
modulo four. For the negative terms \(V(t\pm2j)\) can exceed
\(v(2j)\) only when \(v(2j)=E\) and \(\delta=0\). Indeed if
\(v(2j)>E\) it is at least \(E+1\), beyond the new depth.
If \(v(2j)\le E\) and differs from \(V(t)\), use the smaller
valuation. There are at most \(\lceil d/2\rceil\) exceptional
indices, since \(v(j)=E-1\) puts them in a single class modulo
\(2^E\). Their individual excess is at most \(\epsilon\).
When \(\delta=0\) the two differences are therefore at least
\[
 \lfloor d/2\rfloor+2+\lfloor3d/4\rfloor-2\epsilon\lceil d/2\rceil
 \ \ge\ d+1-2\epsilon\lceil d/2\rceil>0.
\]
When \(\delta>0\) there is no excess and the lower bound is
at least two, strictly greater than \(\delta\).

Thus before collision every earlier difference is below
\(\lambda_n\) and every later one above \(\lambda_{n+1}\).
At and after collision they lie strictly on the respective sides
of the pair mean \(\lambda_n-\delta=\lambda_{n+1}+\delta\)
(take \(\delta=0\) at collision). That mean supports the segment
from \(n-1\) to \(n+1\), since the middle height is on or above
it. More explicitly, extending the line to either side gives strict
inequalities by summing the differences just bounded. Before
collision the same test gives two separate supporting lines.
This proves both exterior cuts without assumptions on how the
remaining indices are grouped. \(\square\)

For actual weights one may take \(Z'=t+2^E\omega\) with
\(\omega^2+\omega+1=0\). All integral distances then agree with the
Gauss distances at depth \(E\). Isolation means the two neighboring
cuts survive. Other mergers can occur elsewhere on the polygon.
Indeed replacing \(n\) by \(n+2^E\) preserves the three valuations
in (2) and the collision disc.

## Why a factor cannot split the pair

**Proposition S2.2 (Factor rigidity).**
On any of the closed discs in S2, every normalized entire series
\(F\) with the pointwise ghost polygons admits only the normalized
factorizations \(1\cdot F\) and \(F\cdot1\) into entire series.

**Proof.**
Write \(F=HJ\), \(H=\sum h_iX^i,\ J=\sum j_iX^i\), with both
constant terms one. At any Gauss point and for any \(b\), the
least and greatest minimizing indices in (1) each add under products.
For example at the sum of the least indices there is a unique
minimal product term. The same holds for the greatest, and all
indices outside the resulting interval have larger cost.
The difference of the extreme indices is the multiplicity of slope
\(b\), so the slope lists combine with multiplicity.

Where there is a cut after position \(i\) for \(F\), take \(b\)
strictly inside the gap. All three series have unique minimizers.
The minimizing index for \(H\) counts its share of the first \(i\)
slopes and is locally constant along a path with this cut. Indeed
the same \(b\) works nearby by strictness, continuity and uniform
control of the tails. This also covers a constant or polynomial
factor. Use count zero at the origin.

At \(\eta(1,1)\) each position belongs to just one factor. If
positions \(n,n+1\) belong to different factors, let \(H\) have
the lower slope.
By S2.1 and the count argument the same assignment holds along the
path up to but excluding \(E\). The counts \(r_H,r_J\) before the
pair and \(r_H+1,r_J+1\) after it persist across the collision and
on every inward path (3). Consequently the meromorphic function
\[
                R=\frac{h_{r_H+1} j_{r_J}}
                         {h_{r_H} j_{r_J+1}}                  \tag{6}
\]
has valuation equal to the lower slope minus the upper slope before
the collision, and zero at and just inside it. In fact each ratio of
consecutive coefficients uses endpoints of a length-one segment of
the corresponding factor, even when the two slopes of \(F\) coincide.
In particular these four coefficients are nonzero.

Here is harmonicity directly over \(\mathbb C_2\). Put
\(U=(Z'-t)/2^E\). For any of these coefficients, scale its Gauss norm
at the collision to one and reduce to a nonzero polynomial \(A(u)\),
where \(u=\bar U\). The outward derivative of its valuation with
respect to \(\epsilon\) at depth \(E-\epsilon\) is \(-\deg A\).
The derivative in (3) is the order of \(A\) at \(\bar\alpha\).
Indeed among the terms of maximal norm the largest degree wins
outwards, and after translation the least degree wins inwards.
The series converges on a strictly larger disc, so only finitely many
terms can compete near the point. Since the residue field is
algebraically closed the derivatives sum to zero. Subtracting gives
the same identity for (6). But its outward derivative is \(-2\)
and every inward derivative is zero. This is impossible.

Thus one factor takes every position at the common start.
The other factor has no slopes there. Any nonzero coefficient of
positive index would beat the constant term for \(b\) sufficiently
large, giving a slope. Hence all such coefficients have zero Gauss
norm on \(D_*\). They vanish on the original disc by expanding about
its interior point \(w_6\), which is also a centre of the original
disc. This proves the proposition. \(\square\)

**Proof of S2.**
Apply S2.2 to \(P\) by G2. Any entire factorization can be normalized
since the constant terms multiply to one. The base is a Tate disc,
hence relatively factorial by [Conrad, *Irreducible components of rigid
spaces*, §4.2](https://math.stanford.edu/~conrad/papers/irredpaper.pdf).
Theorem 4.2.2(1)–(2) gives both irreducibility and reducedness, since
\(P\ne1\) is itself an irreducible Fredholm series. No finiteness
of the factorization of a general Fredholm series is needed.

Exhaust \(W_{\mathbb C_2}\) by \(v(w)\ge1/j\), \(j\ge1\).
Reducedness is local. In a covering by two closed analytic subsets,
one subset contains an unbounded subsequence of the nested restrictions
and hence the whole space, giving irreducibility by Conrad, Lemma 2.2.3.
For clarity, the descent used here and below applies to these separated
rigid spaces over \(\mathbb Q_2\). Irreducibility over \(\mathbb C_2\)
implies irreducibility over every finite extension by faithful flatness
on affinoids (Conrad, Lemma 1.1.5(1)), since a proper closed analytic
subset stays proper. Reducedness also descends. Conrad, Theorem 3.4.2(1)
then gives geometric irreducibility, since the finite extension there
still has just one component. \(\square\)

## The quadratic over the residue function field

**Proposition S2.3 (Residual face).**
At \(\eta(t,E)\) of (2) put \(U=(Z'-t)/2^E\) and \(u=\bar U\).
Use the pivot \(D_n\) of BC1 (4) with \(e=1\) and substitute
\(X=T/D_n\) into the actual cuspidal series \(P\).
Divide by the coefficient of \(T^{n-1}\), reduce at this Gauss
valuation and strip \(T^{n-1}\). The result is
\[
                        1+T+u^{-2}T^2                         \tag{7}
\]
and is irreducible in \(\overline{\mathbb F}_2(u)[T]\).

**Proof.**
The residue field of the completion of \(\mathbb C_2(U)\) for
the unit Gauss norm is \(\overline{\mathbb F}_2(u)\). Reducing
a fraction of polynomials gives a rational function and completion
does not change residues. We keep \(u\) transcendental throughout.

Write \(A=[n,n+1]\), \(B_A=L_{AA}D_A R_{AA}\) as in BC1.
We adapt the pole subtraction of
[QF3 (8)](BUZZARD_FIELDS.md#which-entries-survive-the-merger).
By [BC1 (9)–(10)](BUZZARD_CALEGARI.md#what-survives-at-a-pole),
since \(d_t=\lfloor 2n/3\rfloor<n\), the rational matrix has expansion
\[
       B_A/D_n=\frac{\gamma}{Z'-t}
                     \begin{pmatrix}0&1\1&0\end{pmatrix}+R_0,
            \qquad \gamma\in\mathbb Q_2,\quad v(\gamma)=E.     \tag{8}
\]
Indeed \(B_A(t)=2^{2t}J_2\) and \(D_n\) has a simple zero there
with derivative valuation \(2t-E\). The remainder is regular on
\(v(Z'-t)>E-1\). In fact the two triangular entries have only the
possible integral pole \(t\) by (5) of BC1, and the denominator
list in (13) for \(D_{n+1}/D_n\) has integral offsets only
\(t-1,t,t+1\).

At \(E-1<s<E\) the upper left entry of \(B_A/D_n\) is one and
all others have strictly positive Gauss valuation. The off-diagonal
entries are the two exterior entries for singleton \(n\), positive
by BC1 (12). The bottom right is their product plus
\(D_{n+1}/D_n\), whose valuation is \(2(E-s)>0\).
The polar term in (8) also has positive valuation there. The strict
bounds for the remaining three entries of \(R_0\) persist to \(E\)
by regularity and decreasing disc radius. Since the unit
\(\gamma/2^E\) reduces to one, we have
\[
             \overline{B_A/D_n}=
                \begin{pmatrix}1&u^{-1}\u^{-1}&0\end{pmatrix}. \tag{9}
\]

We explain why this computes a face of the **Fredholm series**.
Use the finite leading squares of G2.1, ending at arbitrary block
ends beyond \(A\). At the Gauss valuation, BC1 (12) gives exactly
the block factorization used in [G2, passage to the Fredholm
series](GHOST_TWO.md#from-finite-blocks-to-every-fredholm-slope).
Conjugating off the lower factor leaves
\(\operatorname{diag}(B_I)\mathcal R\mathcal L\) with
\(\mathcal R\mathcal L\) reducing to the identity. Normalize rows
of each block by a scalar of valuation its mean, using \(D_n\)
for \(A\), whose two pivots have equal valuation. The reduction
is block diagonal and invertible on every block.

After substitution, earlier rows have strictly negative valuation
bounds, those in \(A\) have bound zero and later ones strictly
positive bounds. Thus the least possible valuation of a principal
minor, over all sizes, is the sum of the earlier bounds. Only sets
containing all earlier indices, a subset of \(A\) and no later indices
can attain it. The earlier square attains it and its reduced determinant
after normalization is a common nonzero factor. Summing by size and
dividing by the coefficient in degree \(n-1\) therefore gives
\(T^{n-1}\det(1-T\overline{B_A/D_n})\) in reduction. This is
independent of the truncation. Uniform coefficient convergence in
G2.1 holds for the Gauss norm by the same norm attainment as in (1).
The normalizing coefficient has fixed finite valuation, so reduction
passes to the limit in each degree. Entireness controls the tail.
This proves (7).

The reciprocal polynomial is \(x^2+x+u^{-2}\). Translating
\(x=y+u^{-1}\) gives \(y^2+y+u^{-1}\). A pole of \(y^2+y\) for
rational \(y\) has even order, whereas \(1/u\) has a simple pole
at zero. This proves irreducibility. \(\square\)

This provides a second obstruction to splitting the pair for \(P\).
Indeed each normalized factor with one copy of this slope would
reduce after the same substitution and its own scalar normalization
to a monomial times a linear polynomial with both coefficients nonzero.
The extreme minimizing indices add, so their product contradicts (7).
The count argument of S2.2 then applies. This route uses the matrix
and proves more about the face than polygon equality alone. A fixed
nonzero value of \(u\) over the algebraic closure would lose the
obstruction.

## Transfer to Hecke eigenvalues

**Corollary S2.4 (Eigencurve).**
For \(p=2\), tame level one, the finite-slope cuspidal eigencurve
of the Hecke algebra construction is geometrically irreducible.
The full eigencurve over the even weight disc has exactly two
geometric components, the cuspidal curve and the Eisenstein section.

**Proof.**
We verify the transfer separately. Use the same
[Buzzard–Calegari construction, §7 and Lemma 7.4](https://arxiv.org/pdf/math/0503362)
and [Buzzard, Theorems 3.3, 4.6, §5 through Lemma 5.3 and the end
of §7](https://www.ma.imperial.ac.uk/~buzzard/maths/research/papers/eigenvarieties.pdf).
The hypotheses here are a reduced weight affinoid, a Banach module
with property (Pr), commuting Hecke action and compact distinguished
operator \(U_2\). The small-radius disc model above is orthonormalizable
after the usual scaling, and its cusp summand has (Pr). Alternatively,
on a disc of radius \(2^{a/b}\) with rational exponent, the monomials
can be scaled by integral powers of 2 within a bounded factor of norm
one, giving the same Banach topology. Restriction in the radius gives
the links of §7. Since the constant-term quotient contributes only
\(1-X\) and \(P(w,1)\ne0\) by positivity, the open set \(W^\times\)
in the proof of Lemma 7.4 is all of \(W\). Thus the Eisenstein section
splits off and the remaining construction is precisely the one on
the cusp spaces. We only need the first, disjoint-spectra case of
that proof.

The admissible spectral cover and Riesz decomposition give the
following local description of the finite map \(\mathcal E^{\rm cusp}
\to Z\). Over a connected weight affinoid with algebra \(R\) a
spectral piece has algebra \(B=R[X]/(Q)\), where \(Q(0)=1\) has
unit leading coefficient and is coprime to the complementary
Fredholm factor. On the finite projective summand \(N\) of rank
\(\deg Q\) one has \(Q=\det(1-XU_2\mid N)\). The full inverse image
has algebra \(\mathbb T\subset\operatorname{End}_R(N)\), generated
over \(R\) by the commuting Hecke operators including \(U_2\).
The map from \(B\) sends \(X\) to \(U_2^{-1}\). These descriptions
remain valid on passage to \(\mathbb C_2\) for the base-changed
pieces. In particular the inclusion in endomorphisms remains
injective by flatness and finite-module base change
([Conrad, Lemma 1.1.5(1)](https://math.stanford.edu/~conrad/papers/irredpaper.pdf)).
Split the base-changed weight affinoids into connected components.
Each \(R\) is then a domain since the weight disc is smooth and
its affinoid opens are normal.

Work over \(\mathbb C_2\). With \(K=\operatorname{Frac}(R)\),
\(B_K\) is reduced by S2 and localization. Hence \(Q\) is squarefree
over \(K\), and separable in characteristic zero. The endomorphism
\(U_2\) on \(N_K\) therefore has distinct eigenvalues over a splitting
field. Its centralizer is \(K[U_2]\), since after splitting, the
centralizer is diagonal and interpolation gives every diagonal matrix.
It follows that
\[
              B_K \ \xrightarrow{\ \sim\ }\ \mathbb T_K .
\]
Indeed \(U_2\) and its inverse generate the same algebra and the
minimal polynomial has degree \(\deg Q\). Both algebras before
localization are torsion-free over \(R\), the first free and the
second contained in an endomorphism module of a projective module.
Thus \(B\hookrightarrow\mathbb T\) is finite injective and every
nonzero ideal of \(\mathbb T\) meets \(B\) nontrivially, by clearing
a denominator on a nonzero element. This last assertion rules out
extra components over exceptional weights.

In particular the map is surjective by lying over. Images of closed
analytic subsets are closed analytic under this finite map. Locally
for an ideal \(I\) the image is cut out by \(I\cap B\), by lying
over for the quotient, and these kernels glue by finite pushforward.
If two closed analytic subsets cover the eigencurve, one must map
onto \(Z\) by S2. On each piece its ideal then contracts to zero
because \(B\) is a reduced affinoid algebra. Hence the ideal itself
is zero by the preceding paragraph. This proves irreducibility over
\(\mathbb C_2\). Apply the same descent as in S2 and add the disjoint
section isomorphic to \(W\). \(\square\)

For comparison, [Chenevier, introduction, p. 2](https://arxiv.org/pdf/0708.2046)
identifies the tame-level-one eigencurve at \(p=2,3,5,7\) with the
strict transform of the reduced spectral curve under the blow-up at
the special points. The argument here needs no description of those
points and does not identify the original spectral curve with the
eigencurve at singularities.

## Exact controls and review scope

Run [the checks](check_spectral_two.py) from the root with CPython
3.12.3 and python-flint 0.9.0.

~~~sh
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/check_spectral_two.py
~~~

For \(1\le n\le64\) the script computes doubled heights from the
original tents of G2 at depths \(1,E-1/2,E\) about \(t\), and
\(E+1/2\) about both \(t\) and \(t+2^E\). It checks supporting lines
with exact endpoints through the pair and the outward gap at the
half step. In degree \(j\) the doubled height is at least \(3j(j+1)\),
which clears each line beyond the tested prefix since its intercept
is nonpositive. Only half-weights up to \(6j+1\) can contribute.

Independently of triangular factors, interpolate the determinant of
the leading square of size \(H=24\) in G2.1 with \(e=1\) over
\(\mathbb Q[Z']\). Each principal permutation on an index set \(I\)
has degree at most \(\sum_{i\in I} i\) by the entry degrees \(2i-j\).
For size \(j\) use the resulting bound \(j(2H-j+1)/2\), sample at
all integers from zero through the bound, and check at \(-1\).
For \(1\le n\le8\) substitute \(Z'=t+2^E U\). With \(a,b,c\) the
three nonzero initial polynomials after scalar normalization by their
individual powers of 2 in degrees \(n-1,n,n+1\), the test checks
the exact supporting face and \(u^2ac=b^2\) over \(\mathbb F_2[u]\).
This tests (7) up to rescaling the spectral variable, since the ratio
\(ac/b^2\) is invariant. It rejects \(c+1\) in place of \(c\).

At depth at least two the binomial of order \(d\) loses at most
\(d/4\) by counting the first two levels of twos in its numerator
as in G2. In chart \(e=1\) the prefactor is \(4^{i+j}\) after
cancelling the 2. Thus each omitted minor of size \(j\ge1\) has
valuation at least
\[
                    \frac{15}{4}\big(j(j-1)/2+H+1\big).
\]
Subtract the supporting line of slope \(m\) and check through
\(\lfloor4m/15\rfloor+2\), after which the first difference is
positive. All tests passed internally, with face slopes
\(6,10,14,18,22,26,30,34\) and minimum omitted-minor margin \(85/2\).
For the first pair put \(Z'=3+4U\). Directly from G2.1 the first
square of order two divided by 64 has top row \((-U,1)\) and
bottom row
\[
  \left(\binom{-1-4U}{3}+2\binom{-1-4U}{2},       4\left(\binom{-4U}{2}-8U\right)\right)
       \equiv (1,0)\pmod 2 .
\]
Dividing instead by \(D_1=-64U\) gives (9).

The tests cover only these inputs. The general proofs are written
arguments. Review should check the distant cuts in (4)–(5),
the Gauss limits, every direction in (6), the reduction
of the whole series in (7) and the transfer on Riesz pieces. G2 and
BC1 retain their own review obligations. No independent replay,
formal verification, external review or claim of priority is made.
