# Periods on the fibres of one plane polynomial

For a polynomial \(P:\mathbb C^2\to\mathbb C\) without critical points
use the time differential \(\omega\) on a level, characterized by
\(dP\wedge\omega=dx\wedge dy\). Thus
\(\omega=dy/P_x=-dx/P_y\) wherever the respective denominators are
nonzero. A companion \(J(P,Q)=1\) gives \(\omega=dQ\) on each level.
The question is how to detect a nonzero period from the geometry at
infinity without assuming a companion.

## Reduction to one differential

**Proposition PlaneTimePrimitive.**
Suppose in addition that every fibre
is irreducible. Then a polynomial companion exists exactly when \(\omega\)
is rationally exact on the generic fibre over \(\mathbb C(P)\).
Compare [Bonnet, Proposition 1.2 and the discussion preceding it](https://arxiv.org/pdf/math/0602223)
and [Bustinduy, Giraldo and Muciño-Raymundo, Theorem 1 and Section 3.5](https://www.journalofsing.org/volume9/bustiunduy-giraldo-mucino-raymundo.pdf)
on relative exactness and time forms. The following algebraic proof
only needs the generic rational primitive.

A pole of a rational function on a smooth curve raises its order by one
under differentiation. Thus a primitive is regular on the smooth affine
generic fibre and belongs to
\(\mathbb C[x,y]\otimes_{\mathbb C[P]}\mathbb C(P)\).
An identity over a finite extension of the constants also descends by
normalized trace on this algebra, since relative differentiation acts
on the first factor. Clearing denominators gives \(J(P,H)=a(P)\)
with polynomial \(H\) and nonzero \(a\). At a root \(c\) of \(a\),
\(H\) has zero differential on the smooth irreducible fibre, so is
constant there. Subtract that constant and divide by \(P-c\), which
generates the reduced fibre ideal. This removes a factor of the
denominator. Iterate and rescale. The reverse implication is immediate.

We include a direct version of [Kaliman's reduction, main theorem](https://doi.org/10.1090/S0002-9939-1993-1106179-7).
The choice of a high degree shear below gives one construction of a
whole family of suitable target coordinates.

**Lemma PlaneUniformShear.**
For every complex plane Keller pair, after
an invertible linear choice of target coordinates \(\xi,\eta\), for all
sufficiently large integers \(N\) one can choose \(\rho\) so that for
all sufficiently large real \(T\), **every** level of
\(\xi+T(\eta^N+\rho\eta)\) pulls back to an irreducible curve.

Choose a reduced target curve \(D=0\) off which the map is a finite
covering. Indeed clearing leading denominators in integral equations for
both source coordinates gives finiteness on a principal open, and the
Jacobian gives an unramified covering there. Enlarge the removed set
by a line if necessary. Choose coordinates so \(D\) is monic of positive
degree in \(\xi\), by a generic linear choice and scaling. Its discriminant
in that variable has a finite zero set \(S\). Above \(\eta\notin S\)
the complement is a fibre bundle with fibre a punctured line, by moving
the distinct roots in disjoint small discs. Each such fibre surjects
on the fundamental group of the full complement. In detail, loops can
be perturbed off the finitely many deleted fibres by real codimension
two. Over the punctured base, the homotopy sequence gives generators
from the fibre and lifts of base loops. For a finite generating system
of base loops take a common disk containing them and a constant \(\xi\)
outside the bound of all roots over that disk. These lifts contract
in the full complement, with base point changes along the fibre if
necessary. The covering has transitive monodromy there since its source
is the plane minus an algebraic curve.

Take \(b(\eta)=\eta^N+\rho\eta\), \(N\ge3\), with nonzero \(\rho\)
so large in modulus that \(b\) is injective on \(S\) and its critical
values avoid \(b(S)\). Indeed the critical points are simple with distinct
values of size proportional to \(|\rho|^{N/(N-1)}\), whereas
\(b(S)=O(|\rho|)\). Every \(\lambda\in\mathbb C\) therefore has a
simple inverse \(\eta_0\notin S\). The graph
\[
                    b(\eta)=\lambda-\xi/T
\]
contains small deformations of generating loops from the line
\(\eta=\eta_0\), for large \(T\). On compact \(\lambda\)-sets the bound
is uniform. At a fixed \(\lambda\) take finitely many based loops avoiding
the roots, and one inverse branch of \(b\) near \(\lambda\). Compactness
of the loops permits the same choice throughout a smaller neighbourhood,
including straight homotopies in \(\eta\) avoiding \(D\). Use a finite
subcover.

For uniformity at infinity put \(R=|\eta_0|\). For \(R\) large, all
roots in \(\xi\) have size at most \(R^h/4\) and pairwise distances
at least \(4R^{-h}\) for some integer \(h\) depending only on \(D\).
Use the monic root bound, then the discriminant product, which is bounded
away from zero for \(R\) large, and enlarge \(h\). Take based meridians
in \(|\xi|\le R^h\) staying at least \(R^{-h}\) from the roots, by
joining the small disjoint circles to a common base point outside
their interiors. On these loops \(|D|\ge R^{-h\deg_\xi D}\).
The polynomial derivative in \(\eta\) is bounded by a fixed power of
\(R\) in the unit neighbourhood. Hence \(|\eta-\eta_0|\le R^{-l}\)
preserves avoidance for a fixed positive integer \(l\) depending only
on \(D,h\). Choose \(N>1+h+l\) before choosing \(\rho\).
For \(R\) sufficiently large the linear term in the Taylor expansion of
\(b-b(\eta_0)\) on that circle dominates the remaining terms and has
size asymptotic to \(NR^{N-1-l}\). Rouché's theorem supplies a single
simple inverse on the required disk of radius \(R^h\) about \(\lambda\).
Thus the same loop argument works for every \(T\ge1\) there. All
preimages go to infinity as \(|\lambda|\) grows, completing uniformity.

Each graph minus its intersection with \(D=0\) now has transitive
monodromy. Its pullback is connected and smooth. The full pullback
is smooth as well, since the graph is a coordinate level and the map
is étale. Only finitely many points are added, and each component is
one-dimensional. Hence the full pullback is irreducible.

**Corollary PlanePeriodReduction.**
Complex JC(2) is equivalent to the
following open assertion.

> Every noncoordinate polynomial submersion of the plane with all
> fibres irreducible has a time form with no rational primitive on
> the generic fibre.

Indeed a primitive yields a companion by the proposition, hence a
coordinate under JC(2). Conversely use the shear lemma. A companion
exists for the new first coordinate by rescaling the other target
coordinate. If the assertion holds, the new first component is a
coordinate. In a source frame containing it the companion has constant
nonzero derivative in the second variable, giving inversion. The
equivalence uses no assumption that the coordinate change respects
a particular Newton polygon.

## Escaping cycles and the full sequence of coefficients

**Theorem PlaneVerticalPeriodTest.**
In a chart at infinity with
parameter \(z\) transverse to the boundary and parameter \(w\) along it,
suppose
\[
 P-c=z^e f(z,w),\qquad dx\wedge dy=z^{a-1}h(z,w)\,dz\wedge dw,
 \qquad e>0,\quad a\in\mathbb Z .
\]
Assume the chart maps its punctured part to the affine source,
escaping to infinity as \(z\to0\) locally uniformly along the open
boundary. Assume \(f,h\) are holomorphic along this open set of the
parameter line, with rational Taylor coefficients, and shrink away
from zeros of \(f_0=f(0,w),h_0=h(0,w)\), both nonzero functions.
We allow deletion of finitely many points. Use any connected component
of the cover \(\theta^e=f_0^{-1}\). For \(j\ge0\) put
\[
 \eta_j=\frac1e\,[z^j]\big(h(z,w)f(z,w)^{-(a+j)/e}\big)\,dw ,
\]
using \(\theta^{a+j}\) for the constant power. If any \(\eta_j\)
is not rationally exact there, \(\omega\) has nonzero periods on all
sufficiently small nonzero nearby levels, and there is no polynomial
companion. The criterion works also for \(a+j=0\).

Indeed write \(s^e=P-c\), choosing \(s=z f^{1/e}\) on the cover.
Invert near zero along any compact loop there. The inverse is single
valued along the loop for sufficiently small \(s\) by uniqueness of the
chosen branch. The time form pulls back at fixed \(s\) to
\[
 \frac{z^{a-1}h}{e s^{e-1}}\frac{\partial z}{\partial s}\,dw
       =\sum_{j\ge0}s^{a-e+j}\eta_j .
\]
For the coefficient formula take the residue after multiplication of
\(z^{a-1}h\,dz\) by \(s^{-(a+j)}\) and change uniformizer. No integration
of a logarithmic term is needed. The expansion is uniformly convergent
on the loop after removal of the fixed Laurent power. A rational
differential with zero integral on every loop off a finite set has a
single-valued primitive there by path integration. Zero residues make
it meromorphic at the omitted points by termwise integration, hence
rational on the complete normalization. Thus a nonexact coefficient
gives a loop with nonzero period coefficient and consequently a nonzero
period for all sufficiently small \(s\ne0\). Conversely exactness of
every coefficient kills these transported periods. This converse
concerns only loops carried by this chart. It need not detect cycles
crossing between charts.

This converts an actual degeneration to a sequence of the finite
principal-part tests of the [curve de Rham calculation](KELLER_LEADING_PAIR_DE_RHAM_OBSTRUCTION.md).
A useful first obstruction is a simple zero of \(f_0\) with \(a=e\)
and \(h_0\) regular and nonzero there. The simple pole in
\(h_0\,dw/(e f_0)\) survives pullback with residue multiplied by
the local degree. As a check on higher terms, take \(e=a=1,\ h=1\),
\(f=w^2+z w^3\). Then \(\eta_0=dw/w^2\) is exact but
\(\eta_1=-2\,dw/w\) is not. These local data are realized by
\(x=1/z,\ y=-z^2w\) and \(P=x^3 y^2-x^4 y^3\), which has affine
critical points and only illustrates the coefficient test.

## A criterion on the resolved fibre

**Corollary PlaneVerticalMinimum.**
On a smooth compactification resolving \(P\), take a rational boundary
component \(E\) of the fibre over \(c\), with a chart as in the theorem
over a dense open of \(E\). Assume that the fibre, boundary and divisor
of the area form together have simple normal crossings along \(E\).
Put \(e=\mathrm{ord}_E(P-c)>0,\ a=1+\mathrm{ord}_E(dx\wedge dy)\).
For each component \(D\ne E\) meeting it, put
\(e_D=\mathrm{ord}_D(P-c)\) and \(a_D=1+\mathrm{ord}_D(dx\wedge dy)\).
Then a polynomial companion requires at least one neighbour satisfying
\[
                        e a_D-a e_D<0.
\]
There are no restrictions on the degrees or the number of neighbours.

At a crossing with \(D\), choose local coordinates in which the two
expressions are \(z^e w^{e_D}\) and
\(z^{a-1}w^{a_D-1}dz\wedge dw\), each times a unit. The leading
differential on the cyclic cover has order
\[
            (e a_D-a e_D)/\gcd(e,e_D)-1 .
\]
Indeed the local ramification degree is \(e/\gcd(e,e_D)\), by taking
a root of the unit and reducing the exponent fraction. Under change
of transverse parameter \(z\mapsto z\,U\) the leading coefficients
of the density and of \(P-c\) acquire factors \(U^{-a}\) and \(U^{-e}\)
on \(E\). They cancel in the leading differential with the corresponding
choice of root, and the tangential change gives the usual differential
transformation. Thus the formula extends the same covering differential
to the omitted points. At ordinary points it has order zero. If all
inequalities fail, the differential is nonzero with at most simple poles,
so cannot be exact on a complete component. Apply the period test.

In particular, following strictly decreasing ratios \(a/e\) from a
vertical boundary vertex must eventually reach either the closure of
an affine fibre component with ratio one or a horizontal neighbour with
\(a_D<0\). There are finitely many vertices. If no such horizontal
component meets the vertical boundary over this value, every vertical
boundary ratio must be strictly greater than one. This necessary
condition leaves configurations with descending paths to the affine
fibre.

## A family containing the Briançon polynomial

**Theorem PlaneQuadraticChartPeriod.**
Put
\[
 s=xy+1,\quad w=xs+1,\quad
 P=y A(w)+s C(w),\qquad B=(w-1)C-A
\]
with polynomials \(A,C\). If \(P\) is a submersion with every fibre
irreducible, then either \(P\) is a nonzero constant multiple of
\(y\), or its generic time form has a nonzero period. In particular
this family has no noncoordinate Keller component, without degree bounds.

On \(s(w-1)\ne0\) use
\[
 x=(w-1)/s,\quad y=s(s-1)/(w-1),\quad
 dx\wedge dy=dw\wedge ds/(w-1),\quad
 P=(A s^2+B s)/(w-1).
\]
We have \(A(1)\ne0\), since otherwise \(x=0\) is in a fibre, which by
smoothness and irreducibility forces \(P\) to be affine linear in
\(x\). This is impossible by varying \(s\) at fixed general \(w\)
in the chart. Likewise \(A,B\) have no common root since a common
factor \(w-\alpha\) of \(A,C\) divides \(P\), and the other factor
cannot be constant by the same chart. Thus \(B\ne0\) and
\(\gcd(B,(w-1)A)=1\). On level \(t\),
\[
 \omega=-\frac{dw}{2As+B},\qquad
 (2As+B)^2=B^2+4t(w-1)A .
\]
The right side is squarefree for general \(t\), since a multiple root
would be a critical point of the nonconstant rational function
\(-B^2/(4(w-1)A)\), away from its poles. Its degree is
\(\max(2\deg B,1+\deg A)\) generically. For degree at least three
the displayed differential extends to a nonzero holomorphic form on
the complete double cover. Indeed at a finite branch use the square
root as parameter, and at infinity the order is \(D/2-2\) for even
degree \(D\) and \(D-3\) for odd \(D\). At degree two it has simple
poles with nonzero residues. Each case gives a nonzero period by
the path argument above. Degree one requires \(A,B\) constant,
so \(C=0\), as claimed.

There is an explicit escaping period whenever \(B\) has a simple
root \(\alpha\). At \(s=0\) the leading test gives
\(-dw/B\), so over a small positively oriented circle around
\(\alpha\) the branch with \(s\to0\) has limiting period
\(-2\pi i/B'(\alpha)\). The point \(\alpha\ne1\) and the circle can
avoid all other exceptional parameters. This period need not come
from a residue on the nearby curve.

For [Bodin, Section 1.9, Briançon's example](https://revistas.ucm.es/index.php/REMA/es/article/download/REMA0404120067A/15926)
take \(A=w^3,\ C=w^2-5w/3-1/3\).
Then \(3B=-8w^2+4w+1\) has two simple roots. The generic double cover
is quartic, so the time form has zero residues everywhere, yet the
preceding loop detects a nonzero period. To check the hypotheses
directly, observe that
\[
 2w(w-1)B'-(4w-3)B=1 .
\]
For \(t\ne0\) the polynomial under the square root has no root at
zero or one, and this identity rules out every multiple finite root.
It is nonconstant since its linear coefficient is nonzero.
Thus the affine double cover is smooth and irreducible. On \(w\ne0,1\)
the chart identifies an open piece of it, and at \(w=0\) the
\(s\)-derivative is nonzero. On level zero the chart gives the
single smooth graph \(s=-B/A\) where \(s\ne0\).
No omitted line or curve supplies a component or a critical point.
At \(x=0\) the restriction is \(y+C(1)\), at \(s=0\) it is
\(-1/x\), and at \(w=0\) it is \(-s/3\). These restrictions have
nonvanishing derivative. This verifies the example independently
of its known fibre classification.

## The remaining global question

[Chau, Theorem 3](https://www.impan.pl/shop/publication/transaction/download/product/84755)
shows that a noncoordinate polynomial with irreducible fibres must
have varying genus. Variation alone gives no specified nonzero
period. In particular even the local model \(P=u^a+v^2\) with area
\(a u^{a-1}du\wedge dv\) has time form \(dv\), exactly.
The [finite vertical test](PLANE_VERTICAL_PERIOD_COMPLETENESS.md)
now gives coverage by individual charts when one uses all finite
exceptional values and all transport paths. What remains is to force
one of its selected coefficients to witness nonexactness for each
noncoordinate submersion with every fibre irreducible.
