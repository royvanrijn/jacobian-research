# Independent circles on the normalized eigencurve at two

**Theorem EL2 (Berkovich homology).**
For \(L=\mathbb C_2\) or \(\mathbb Q_2\), let \(C_L\) be the Berkovich
space of the normalization of the finite-slope cuspidal eigencurve
over \(L\) at \(p=2\), tame level one, on even weight space. Then
\[
                    H_1(C_L,\mathbb Z)\simeq
                    \bigoplus_{j=1}^{\infty}\mathbb Z .
\]
In fact there are embedded circles \(A_n\), one for **every** \(n\ge2\),
whose classes freely generate a direct summand. Circles for disjoint
rank pairs are disjoint. They all lie above \(v_2(w)\ge3\).
We use ordinary singular homology. In particular the first Betti
number over \(\mathbb Q\) is countably infinite.

This is an internal written result using the dyadic ghost theorem
[G2](GHOST_TWO.md) and the analytic family and Hecke comparison in
[S2](SPECTRAL_TWO.md). Their review obligations remain.
The ranks \(n,n+1\) are distinct at a common weight and come together
at each end of a weight interval. Equal slopes alone would allow
two distinct points at an end. The missing information comes from
the slopes in **all** inward directions. They force the reduced
quadratic to be irreducible. Finally, a map to the ordinary circle
records passage through the first \(m\) ranks on one arm. It detects
\(A_m\) even among circles sharing a rank with it.

[Chenevier, introduction, p. 2](https://arxiv.org/pdf/0708.2046)
identifies the tame-level-one eigencurve for \(p=2,3,5,7\) with the
strict transform of the reduced spectral curve at special points.
Those points have integral classical weight and
\(U_p^2=p^{k-2}\). Our weights on the interval are all nonrigid.
We use the local algebras of S2.4 to include normalization explicitly.
[Baker–Payne–Rabinoff, §2.3](https://arxiv.org/pdf/1404.0279)
describe the Gauss section of an annulus. Their global semistable
description for algebraic curves does not by itself give a finite
graph for the entire eigencurve. We use a theorem for general analytic
curves only to bound the rank from above.

## Two arms from the same simple fibre

Write \(v=v_2,\ v(2)=1\), and use \(w=\kappa(5)-1\). On \(v(w)\ge3\)
take the coordinates of [G2 (18)](GHOST_TWO.md#the-two-regions-of-weight-space)
\[
     Y=\frac{\log(1+w)}{2\log 5},\qquad Y=2Z+e,\quad k=4Z+2e,
                  \qquad e=0,1 .
\]
The change from \(Y\) to \(w\) adds three to difference valuations.
Let \(\eta_e(t,s)\) be the Gauss point \(v(Z-t)\ge s\) in chart
\(e\), where \(t=2n+1\) and \(-1\le s<\infty\). Thus
\[
         v\big(Y-(2t+e)\big)\ge 1+s .
\]
At \(s=-1\) both give the Gauss point \(o\) of the unit \(Y\)-disc.
For larger \(s\) the arms are disjoint by reduction of \(Y\).
Each arm is a simple continuous path by the Gauss formula on
polynomials, then uniform approximation for analytic functions.
We work first over \(\mathbb C_2\).

**Lemma EL2.1 (Two isolated collisions).**
For \(n\ge2\) set
\[
 I_e=\{n-1+e,n+e,n+1+e\},\qquad E_e=1+\sum_{q\in I_e}v(q).
                                                               \tag{1}
\]
On each arm the ranks \(n,n+1\) are singletons up to but excluding
\(s=E_e\), with gap \(2(E_e-s)\) for \(E_e-1<s<E_e\). They form
exactly one block of length two at \(s=E_e\) and at all
\[
     \eta_e(t+2^{E_e}\alpha,E_e+\epsilon),\qquad
     \alpha\in\mathcal O_{\mathbb C_2},\quad 0<\epsilon<1 .     \tag{2}
\]
The exterior cuts persist. The same holds for \(n=1,e=1\).

**Proof.**
The cuspidal Fredholm series \(P=\sum f_j X^j\) and the ghost series
have the same polygons at these points by G2 and
[S2 (1)](SPECTRAL_TWO.md#the-family-and-its-gauss-polygons).
In detail, for any supporting slope only finitely many coefficients
can minimize valuation minus index times slope, uniformly on this
weight disc. At rational depth choose one \(\mathbb C_2\)-valued
weight attaining all their Gauss norms by avoiding the roots of
their nonzero reductions. It need not be classical.
G2 gives equality of the minima. Continuity gives the same at real
depth. The argument includes translated discs as in (2).

Let \(\lambda_i\) be consecutive ghost height differences before
taking the lower hull. For \(-1\le s\le0\), put \(r=1+s\). By
[G2 (21)](GHOST_TWO.md#matching-the-ghost-ratios),
\[
     \lambda_i=3i+c_{i,e}r,\qquad
     c_{i,e}=i-1+e-\lfloor(i-1+e)/2\rfloor .                   \tag{3}
\]
Indeed the \(i-1+e\) numerator and \(\lfloor(i-1+e)/2\rfloor\)
denominator half-weights of parity \(e\) give the extra distance
\(r\). All others give zero. These differences increase strictly,
starting at \(o\) with \(3,6,9,\ldots\).

For \(s\ge0\), write \(V(a)\) for the value of \(Z-a\), so
\(V(a)=\min(s,v(t-a))\) along the arm. Set \(b_i=\lfloor(3i-e)/2\rfloor\).
The same lists now give
\[
 \lambda_i=3i+c_{i,e}+
       \sum_{a=2i+1}^{3i+e-1} V(a)
       -\sum_{a=b_i+1}^{2i-1} V(a).
\]
Since \(t\) is odd, even offsets \(a\) give zero. Subtracting gives
\[
 \lambda_{h+1}-\lambda_h=
 2+b_{h+1}-b_h+\sum_{a=3h+e}^{3h+2+e}V(a)
       +\sum_{a=b_h+1}^{b_{h+1}}V(a)-2V(2h+1).                \tag{4}
\]
This holds also on (2). In particular all gaps are positive up to
depth one. For \(h=n\), the first list has \(a-t\) running over
\(I_e\), and \(2(t-a)\) on the second list runs through its even
members. Adding back one for each such member gives
\[
 \lambda_{n+1}-\lambda_n
 =2-2s+\sum_{q\in I_e}\big(\min(s,v(q))+\min(s+1,v(q))\big).
                                                               \tag{5}
\]
If some \(v(q)>s\), this is at least two. Otherwise it is
\(2(E_e-s)\). All \(v(q)\le E_e-1\) for the specified pairs.
At (2) only \(V(t)\) in this gap can change. Thus the gap becomes
\(-2\delta\), with \(0\le\delta=V(t)-E_e\le\epsilon\).
For \(n=1,e=0\) the zero in \(I_0\) instead keeps the gap positive
at every finite radial depth.

To check the hull for \(s\ge1\), sum (4) at \(h=n-j\) or \(h=n+j\)
for \(1\le j\le d\), requiring \(d<n\) on the left. The differences
\(\lambda_n-\lambda_{n-d}\) and \(\lambda_{n+1+d}-\lambda_{n+1}\)
are each at least
\[
 3d+\lfloor 3d/2\rfloor-2d-2v(d!)-2\epsilon\lfloor d/2\rfloor
       \ \ge\ 2+(1-2\epsilon)\lfloor d/2\rfloor .
\]
Use \(\epsilon=0\) on the radial path. The first positive lists
supply \(3d\) consecutive integers, each odd one worth at least one.
For the negative terms \(V(t\pm2j)\le v(2j)\) on the radial path.
At (2) excess is possible only for \(v(2j)=E_e\), since smaller
valuations are unchanged and larger ones exceed the new depth.
As \(E_e\ge2\), these exceptional \(j\) are even, with excess at
most \(\epsilon\). Furthermore \(v(d!)\le d-1\). To see strict
separation even for large \(d\), use the additional
\(\lfloor3d/4\rfloor\) from positive arguments congruent to \(t\)
modulo four on (2). Since \(\lfloor3d/4\rfloor\ge\lfloor d/2\rfloor\),
the improved bound is at least two, hence greater than \(\delta\).
Thus all earlier differences lie below and all later differences
above the pertinent singleton slopes or, after contact, the pair
mean \(\lambda_n-\delta=\lambda_{n+1}+\delta\). Summing those strict
inequalities proves the supporting lines, since the middle height
at and after contact is on or above the chord. \(\square\)

For example, ranks \(2,3\) start at \(6,9\). The two final discs
in \(Z\) have centre \(5\) and depths \(E_0=2,\ E_1=4\), giving
common slopes \(9\) and \(10\), respectively. The depth in \(w\)
is four more than the displayed chart depth.

## A single point at each end

**Lemma EL2.2 (The quadratic from the polygons).**
At either end \(\xi=\eta_e(t,E_e)\) in EL2.1, the width-two
face of \(P\) is irreducible after removal of its monomial and
scaling the spectral variable to the face. This conclusion holds
for any normalized entire family on the closed weight disc
\(v(w)\ge3\) having the same pointwise polygons.

**Proof.**
Work over \(\mathbb C_2\). Put \(U=(Z-t)/2^{E_e}\), \(u=\bar U\).
The completed residue field \(H=\mathcal H(\xi)\) has residue field
\(F=\overline{\mathbb F}_2(u)\). Indeed rational functions in \(U\)
are dense for the unit Gauss norm, and reduction of their quotients
gives exactly this field.

On the incoming path the three coefficients \(f_{n-1},f_n,f_{n+1}\)
are vertices. By continuity they all still lie on the supporting
line at \(\xi\), including the middle one. The slope there is
\(a=v(f_n/f_{n-1})\). Evaluate at \(\xi\), put
\(X=(f_{n-1}/f_n)T\), and divide by the coefficient of \(T^{n-1}\).
Reduction leaves exactly
\[
        T^{n-1}(1+T+qT^2),\qquad
        q=\overline{D}\in F^\times,\qquad
        D=\frac{f_{n-1}f_{n+1}}{f_n^2}.                       \tag{6}
\]
The two exterior cuts and entireness exclude all other terms.

On the outward path \(v(D)=2(E_e-s)\) near \(\xi\), by the gap.
On every path (2), \(v(D)\le0\), since the two outer coefficients
remain vertices and the middle coefficient is on or above their
chord. This last assertion needs no equality of coefficient heights
inside a block. Consequently
\[
          \operatorname{ord}_{\infty}q=2,\qquad
          \operatorname{ord}_{b}q\le0
                    \quad(b\in\overline{\mathbb F}_2).         \tag{7}
\]
Indeed scale each coefficient separately to unit Gauss norm and
reduce it to a nonzero polynomial in \(u\). Its valuation derivative
per unit decrease of depth is minus the degree, since the largest
maximal-norm power wins. Per unit increase in direction
\(\bar\alpha=b\) it is the order at \(b\), by translation and the
least maximal-norm power. Each series converges on a larger disc,
so only finitely many terms compete near the boundary. Adding and
subtracting gives the orders for (6) as in
[S2.2](SPECTRAL_TWO.md#why-a-factor-cannot-split-the-pair).

If the reciprocal quadratic split, \(q=z(z+1)\) for \(z\in F\).
By (7) the rational function \(z\) is nonconstant. As a map of
projective lines it takes both \(0\) and \(1\), at different points.
Each would be a zero of \(q\), whereas its only zero is infinity.
This contradiction proves irreducibility. \(\square\)

For \(e=1\), [S2.3](SPECTRAL_TWO.md#the-quadratic-over-the-residue-function-field)
also computes \(q=u^{-2}\) from the matrix. The argument above
does not require the location or multiplicity of the finite poles.

**Lemma EL2.3 (Lifting the interval).**
Let \(J_n\) run from \(\eta_1(t,E_1)\) through \(o\) to
\(\eta_0(t,E_0)\), for \(n\ge2\). For either ground field \(L\),
above its interior each of the two slopes singles out one point
of \(C_L\). At each endpoint there is a single point for their
common slope, of completed residue degree two over the weight.
Each of the two resulting closed arcs maps homeomorphically to \(J_n\).

**Proof.**
We recall the analytic conventions used here. On a strict affinoid
the Berkovich space consists of bounded multiplicative seminorms.
It is compact Hausdorff, since the seminorm conditions define a
closed subset of the product of the closed bounded intervals for
all evaluations. Over a weight \(y\) we can take the fibre over
\(H=\mathcal H(y)\). Indeed a seminorm above \(y\) embeds this
completed field isometrically in its own completed field, giving
the extension to the completed tensor product. Restriction gives
the inverse, by density and the prescribed norm on fractions.
Finite morphisms have affinoid preimages of affinoids, with finite
modules base changed by ordinary tensor product. See
[Temkin, §§2.2.2, 4.1.7 and 4.2.2](https://arxiv.org/pdf/1010.2235).
We will also use density of rigid points on strict affinoids over
these nontrivially valued fields. Inside any nonempty basic open
choose a nonempty closed system of rational bounds on valuations
of the finitely many functions. Clearing denominators by powers
gives a strict affinoid domain, which has a rigid point by the
affinoid Nullstellensatz (ibid., Fact 3.1.2.3 and §5.4).
In particular admissible rigid affinoid covers cover the Berkovich
points too, by finite affinoid refinement on each affinoid and
closedness of the resulting compact domains.

**Spectral fibres.** At \(y\) a slope \(a\) means \(v(X)=-a\),
since \(X=U_2^{-1}\). For the selected slopes \(a\in v(H^\times)\)
by the neighboring coefficient ratio, including (6). Scale
\(X=\beta T\) with \(v(\beta)=-a\), then divide by the coefficient
at the rightmost minimizing index \(N\) to obtain a restricted
series \(g\) of Gauss norm one. The closed \(T\)-disc suffices.

Here are the root count and its field interpretation. Write
\(g=p+h\) where \(p\) is the monic truncation through \(N\) and
\(\|h\|<1\). Division by \(p\) with remainder of degree \(<N\)
has quotient and remainder operators of norm at most one by
polynomial division and completion. To divide by \(g\), divide by
\(p\), then divide the error (minus the quotient times \(h\))
and iterate. The errors tend to zero geometrically. Applied to
\(T^N\) this gives \(T^N-r=g b\), with \(\deg r<N\),
\(\|r\|\le1\) and \(\|b-1\|<1\). Thus the zeros in the disc are
those of a monic polynomial with reduction \(\bar g\). All its
roots are integral, so factoring over a splitting field and
reducing counts the unit roots with multiplicity by the nonzero
roots of \(\bar g\).

For a singleton there is just one unit root, necessarily in
\(H\). At contact one may take exactly the \(\beta\) of (6).
Normalizing at the right endpoint instead multiplies that reduction
by \(q^{-1}\). The two unit roots are conjugate over \(H\).
Indeed the residue of either has degree two by EL2.2, so the
field degree is at least two by lifting linearly independent
residues. All conjugates have the same norm and there are only
two unit roots counting multiplicity. We use characteristic zero
and uniqueness of the valuation on a finite extension of a complete
valued field. For instance, a finite extension carries a Banach
algebra norm from its regular representation. Its spectrum is
nonempty (Temkin, Fact 2.2.2.3), giving an extending norm. Any
two such norms are equivalent by finite dimensionality, hence
equal by taking powers. Thus each
case gives one Berkovich point, since a finite field factor with
its unique norm has a one-point spectrum. Its completed residue
degree is respectively one or two.

For \(L=\mathbb Q_2\) take the same Gauss seminorms on functions
over \(\mathbb Q_2\). The Gauss valuations and polygons are unchanged
on extending constants to \(\mathbb C_2\), as the centres and
coordinates are rational over \(\mathbb Q_2\). At the collision
the reduction (6) over \(\mathbb F_2(u)\) is irreducible since it
is so over \(\overline{\mathbb F}_2(u)\). This proves the same
fibre assertion directly over \(\mathbb Q_2\).

**Hecke algebra and normalization.** On a connected weight
affinoid of the Riesz cover use the notation of
[S2.4](SPECTRAL_TWO.md#transfer-to-hecke-eigenvalues).
For the one-dimensional domain \(R\) with fraction field \(K\)
the finite \(R\)-algebras embed as follows
\[
       B=R[X]/(Q)\ \subseteq\ \mathbb T\ \subseteq\ B_K=\mathbb T_K ,
\]
where the last algebra is a product of fields. This calculation
works over either \(L\). The spectral piece is reduced by S2,
so the characteristic polynomial is squarefree over \(K\) and
the centralizer of \(U_2\) is \(K[U_2]\). Torsion freeness on the
projective Riesz summand gives the inclusions. The normalization
\(\widetilde{\mathbb T}\) is finite and computed on these pieces
by [Conrad, Corollary 1.2.3 and §2.1](https://math.stanford.edu/~conrad/papers/irredpaper.pdf).
It too lies in \(B_K\). In fact every nonzero element of \(R\)
is regular on \(\mathbb T\), and every regular element of
\(\mathbb T\) becomes invertible in this product of fields by
localizing its injective multiplication map.

Clear the denominators of finitely many \(R\)-generators to get
\(0\ne d\in R\) with \(d\widetilde{\mathbb T}\subset B\).
Every weight on \(J_n\) in this affinoid has zero kernel on \(R\).
A nonzero prime would be maximal, hence give a rigid weight,
whereas the positive-radius Gauss norm kills no nonzero polynomial
in the weight coordinate. Thus \(d\) becomes invertible in \(H\),
and tensoring with \(H\) identifies the three fibre algebras
of \(B,\mathbb T,\widetilde{\mathbb T}\). This also explains why
normalization cannot separate the contact into two points.

**Continuity.** The selected slopes \(a_i(y)\), \(i=n,n+1\), are
continuous on \(J_n\) by the finite sums of EL2.1, including their
common endpoint values. Bound them above by an integer \(M\).
The part of the spectral curve over \(v(w)\ge3,\ |X|\le2^M\)
is affinoid, cut out by \(P\) in a closed bidisc. Its preimage in
\(C_L\) is compact Hausdorff by finiteness. Inside it impose
\(y\in J_n\) and \(v(U_2)=a_i(y)\). This is closed and projects
continuously and bijectively to the compact Hausdorff interval
\(J_n\), hence homeomorphically. \(\square\)

## Winding numbers for all adjacent pairs

**Proof of EL2.**
The arcs in EL2.3 intersect precisely at their two endpoints.
Their union is an embedded circle \(A_n\), since the induced map
from the two closed intervals glued at both ends is a continuous
injection from a compact space into a Hausdorff space. Orient it
from the \(e=1\) end to the \(e=0\) end in rank \(n\), returning
in rank \(n+1\). Whenever two weight intervals overlap, the
exterior cuts show that disjoint rank pairs pick disjoint points.

For \(x\in C_L\) put \(d=v(w(x))\), allowing infinity, and
\(a=v(U_2(x))\). In the **whole** annulus \(3<d<4\), the slopes are
\[
           a_i(d)=3i+c_{i,0}(d-3),\qquad i\ge1.                \tag{8}
\]
Indeed \(v(Y)=d-3\) is strictly between zero and one, so even
half-weights give this extra valuation and odd ones give zero.
Apply (3) and G2 first at rigid weights, embedding finite extensions
into \(\mathbb C_2\). The ghost heights are strictly convex, so
each Fredholm coefficient has the prescribed valuation. For each
fixed coefficient the equality of absolute values extends by
continuity and density on closed rational subannuli. In particular
the slopes in (8) are separated at every weight. No other value
of \(a\) can occur, since a unique minimal term cannot sum to zero.

For every \(m\ge2\) define \(F_m:C_L\to S^1\subset\mathbb C\) by
\[
 F_m(x)=
 \begin{cases}
  \exp(2\pi\mathrm i(d-3)) &
  3<d<4,\quad 2a<a_m(d)+a_{m+1}(d),\\
  1 & \text{otherwise}.
 \end{cases}                                                  \tag{9}
\]
Within the annulus the strict test selects the first \(m\) ranks
and its boundary is empty by (8). At either rim the exponential
tends to one. This proves global continuity, including at \(w=0\)
where the function is locally constant.

On \(J_n\) the \(e=1\) arm has \(d=3\). On the \(e=0\) arm,
\(d\) increases from 3 to 4 as \(s\) goes from \(-1\) to 0,
then stays at 4 because \(t\) is odd. Hence the winding number is
\[
        (F_m)_*[A_n]=\mathbf 1_{n\le m}-\mathbf 1_{n+1\le m}
                    =\mathbf 1_{m=n}\quad\text{in }\mathbb Z.  \tag{10}
\]
In particular these circles remain independent in the full space.
The simultaneous homomorphism lands in the direct sum. On the compact
support of any finite singular cycle, \(a\) is bounded above.
For large \(m\), (8) gives \(a_{m+1}\ge3(m+1)\) above this bound,
so on that support \(F_m\) factors through the real interval by
clamping \(d-3\) to \([0,1]\) and taking the exponential. Its winding
therefore vanishes. Equation (10) gives a left inverse to the map
sending basis vectors to the classes of the circles.

For the upper bound use [Ducros, *La structure des courbes
analytiques*, §§3.3.1, 3.5.1, Proposition 1.5.13 and Theorem
4.5.10(2)–(3)](https://webusers.imj-prg.fr/~antoine.ducros/trirss.pdf)
in the February 2014 text. The space \(C_L\) is separated, by the
finite maps to a closed subspace of weight space times the affine
line, and pure of dimension one. Locally its normalization algebras
above are finite over \(R\), with each component dominating \(R\)
by their description in the product of generic fields. Thus it is
an analytic curve in the sense required there. It has a locally
finite admissible subgraph onto which it deformation retracts.
The graph is a countable union of compact sets, since \(C_L\) is
exhausted by the finite preimages of the spectral affinoids
\(v(w)\ge1/j,\ |X|\le 2^j\), \(j\ge1\). These rational bounds give
strict affinoids also over \(\mathbb Q_2\), using \(w^j\).
The graph consequently has a countable subdivision. Indeed each
compact set is covered by finitely many relatively compact open
stars with finite valence, so one can take countably many such
stars, and the graph is second countable. Its vertices of valence
different from two form a closed discrete countable set, with
at most countably many open interval or circle components left
over. Subdivide also the circles and noncompact intervals as
necessary. The integral first homology of this one-dimensional
complex is free of at most countable rank by cellular homology.
Together with (10) this proves the theorem. \(\square\)

## Exact checks and review scope

Run [the shared checker](check_spectral_two.py) from the root with
CPython 3.12.3 and python-flint 0.9.0.

~~~sh
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/check_spectral_two.py
~~~

For \(2-e\le n\le64\) in each chart, the script builds doubled
ghost heights from the original dimension tents. It checks the
two supporting lines at depths \(-1,-1/2,0,1/2,1,E_e-1/2\),
including (3) at the first three depths and the gap at the last.
It checks the pair support at \(E_e\) and a half step farther
in directions zero and one. The quadratic lower bound for the
omitted ghost heights and the interpolation of the order-24
determinant are as in
[S2, Exact controls](SPECTRAL_TWO.md#exact-controls-and-review-scope).
In chart zero the matrix prefactor in G2.1 loses an extra bit per
row. Thus the bound for an omitted size-\(j\) minor at contact is
\[
       \tfrac{15}{4}\big(j(j-1)/2+25\big)-(1-e)j .
\]
Indeed in each principal permutation the sum of the binomial
orders is at most the sum of its indices. Each order \(l\) costs
at most \(l/4\) by counting the first two levels of twos at depth
at least two. The indices sum to at least \(j(j-1)/2+25\).
After subtracting the supporting line of slope \(a\), the first
difference of the bound is \(15j/4-(a+1-e)\), so the minimum is
covered by testing through \(\lfloor4(a+1-e)/15\rfloor+2\).

The internal run passed. For \(2-e\le n\le8\) the computed ratio
in (6) was \(u^{-2}\) in both charts, with minimum omitted-minor
margin \(89/2\) in chart zero and \(85/2\) in chart one.
These are finite controls. In particular the script does not check
normalization or homology. Independent review should test the
directional signs in (7), the passage from a quadratic to a single
point over each ground field, and continuity and finite support in
(9)–(10). No independent replay, formal verification, external review
or priority claim is made.
