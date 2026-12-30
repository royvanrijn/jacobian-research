# Large orders by units on the ratio pencil

Take the 431 Kummer surface, the two unit rows and the
[main set](HECKE_KUMMER_DENSITY.md#the-regions-on-a-split-or-nonsplit-reduction)
in the smooth reduction at \(p\). We keep both signs modulo **simultaneous**
negation. Write \(\mathcal D\) for the non-axis directions above the two
origins. On the [ratio pencil](HECKE_KUMMER_19.md#operations-and-separation-of-places)
use
\[
  C_t:\quad G(v)=t^2F(x),\qquad
  F=x^3+ax+b,\qquad G=v^3+cv+e,\qquad t=w/y
\]
with \(v=u+5/12,\ d y^2=F,\ d w^2=G\). In addition to the independent
unit scalars on the factors, matched translation \(T\) and graph
involution \(G_*\), use
\[
      M_j(R)=R+j[3R-L_t],\qquad b_j=1+3j,\qquad
      j\in\widehat{\mathbb Z},\quad b_j\in\widehat{\mathbb Z}^{\,*},
                                                               \tag{1}
\]
where \(L_t\) is the line class on the cubic. We explain the reduction
and local meaning below. In particular every required action on a finite
fibre is induced by integer choices. We allow profinite units also
on the two original factors.

Let \(\Gamma\) be the resulting permutation group of the main set.
For each factor allow arbitrary characteristic units at \(p\), with
scalar 1 at every other prime, and write \(U\) for the group of these
permutations together. Write \(N\) for its normal closure under
\(\Gamma\). A unit group of order \(p\) on a row means that \(U\)
can act on ordinary points too.

**Theorem (Large orders in the supported orbit).**
For every fixed
\(\eta>0\), at all sufficiently large primes the \(N\)-orbit of
\(\mathcal D\) is \(\Gamma\)-stable. It contains every non-axis
direction over a pair of finite roots and every ordinary point with a
coordinate of order \(>p^{1/2+\eta}\). It contains a proportion
\(1-o(1)\) of the main set.

This is a local permutation result for the **enlarged** group.
The proof uses no scalar preimages outside the units. To join
ordinary pairs we use fibres whose Jacobian groups are cyclic and
have no small prime divisor. A product of two sets of generators
distributes well on the base of this pencil even when its intersection
with an individual fibre is difficult to estimate.

## Local permutations and lifts

For \(t\ne0,\infty\), the points of the projective cubic are exactly
the corresponding main reductions. Ordinary points have \(t=w/y\).
At two finite roots use \(t\) and the first abscissa locally, since
both cubic derivatives are units. In the resolution these are local
coordinates by using the first ordinate squared and the ratio of
ordinates. At infinity use the [direction chart](HECKE_KUMMER_19.md#the-non-axis-directions)
with \(s\in\mathbb F_p^*\), where \(t=s^{-3}\) and \(v/x=s^{-2}\)
on \(\mathcal D\). This gives all the points at infinity, since
\(s=(v/x)/t\). The coordinate comparisons apply on whole disks,
including on singular cubics away from the node. At a node both
ordinates are nonzero and the formulas identifying the two surfaces
remain regular.

The only singular members here are irreducible nodal cubics. Indeed
the four ratios of a critical value of \(G\) to one of \(F\) are
distinct and nonzero. The two values of \(F\) are \(b\pm B\), where
\(B^2=-4a^3/27\), and similarly for \(G\). Equality between ratios
with both indices different would imply \(a^3/b^2=c^3/e^2\),
excluded by the different \(j\)-invariants. All coefficients in
these fractions are nonzero. At the resulting eight values of \(t\)
there is one ordinary double point by the two second derivatives,
and the derivative in \(t\) does not vanish. There are no singularities
at infinity. A reducible cubic has a line component, which by the
equation would give an affine identification of the two cubic root
sets, again impossible. These assertions hold geometrically at all
sufficiently large primes.

On each smooth fibre (1) is a permutation, since in coordinates
relative to a point it is affine with linear part \(b_j\). Its inverse
has parameter \(-j/b_j\). On a nodal member act by the same law on
the smooth locus and fix the node. Indeed the smooth locus with
a chosen smooth point as origin is a torus, with group of order
\(p\pm1\), by the two preimages of the node on the normalization.
The group law with the line class specializes there. One can
also see the specialization using residual intersections. For
\(M_1\) take two successive tangents, and for subsequent additions
of \(3R-L_t\) translate by \(R-S\), where \(S\) is the tangent
residual at the original \(R\). Join to \(R\) then join the
residual to \(S\). No secant or tangent used at smooth points
can pass through the node by the intersection degree. The residual
law is regular at coincident inputs by taking the divided difference
in a local parameter. This proves compatibility on the smooth
reduction locus for nonnegative integers, which suffice for limits.

Here is the precise disk assertion. On the open set over the
**smooth characteristic-zero fibres** with \(t\ne 0,\infty\),
(1) is a homeomorphism over the base on local points. It matches
the parts of the main disks in this open set bijectively according
to the permutation above. In fact for each smooth local fibre,
multiplication by a profinite scalar is defined on the compact
local Jacobian by finite quotients. The dependence on point and
parameter is continuous. Near any fixed base value with a local
point choose a local analytic section by smoothness and a
Weierstrass equation of the Jacobian with analytic coefficients.
After constant scaling these coefficients are integral on a small
neighborhood. A sufficiently small formal ball at the origin has
uniformly convergent integral group law there. Its smaller balls
of fixed depths are open subgroups, and multiplication by the
local characteristic raises depth by at least one. For each such
ball, a fixed positive multiple of a given Jacobian point belongs
to the ball by compactness, hence so does that multiple throughout
a neighborhood by continuity. Integer approximations to \(j\)
agree modulo this multiple eventually, giving locally uniform
precision and the asserted continuity. Apply this also to
\(-j/b_j\). The smooth reduction locus is preserved in both
directions by the specialization already proved. Thus a lift of
a node on a smooth local fibre remains above that node, by taking
complements on that fibre. There is no assertion that a fixed
integer power map is étale at the node.

For a finite word, each characteristic-zero open restriction costs
only a nowhere dense closed set at the step in question. By taking
successive inverse images under the homeomorphisms we get a
homeomorphism between dense open parts of corresponding disks.
At any such tuple of inputs, each letter can be approximated by
rational operations at all selected places, using the indicated
integer limits. For a finite composition first choose sufficient
precision from the last letter backwards by continuity. This
interpretation suffices for taking preimages of open conditions
and then taking closure. The original unit scalars and
\(T^{\pm1},G_*\) have the [disk actions](HECKE_KUMMER_DENSITY.md#from-exceptional-place-approximation-to-whole-main-disks)
there, without any requirement that the unit groups have orders
prime to the characteristic.

## The remaining reductions

We record how (1) treats the boundary, on the dense open just
specified. Consider \(t\) of negative valuation. Adjoin
\(\epsilon=t^{-2/3}\) and put \(V=\epsilon v\).
The scaled good cubic is
\[
                   V^3+c\epsilon^2 V+e\epsilon^3=F(x).
\]
At a finite root \(\alpha_i\), the point \(R_0\) with \(V=0\) and
\(x\) near \(\alpha_i\) is a flex modulo \(\epsilon^2\) by its
vertical line. Thus \(3R_0-L_t\) vanishes modulo \(\epsilon^2\).
In the parameter \(V\) at \(R_0\), (1) has expansion
\[
                V'=b_j V+O(V^2,\epsilon^2)
\]
by the integral formal law, first for integers and then by limits.
We work over a finite extension and normalize \(v_p(p)=1\).

* On the finite branch \(x=\alpha_i\) with \(v\) integral,
  including its axes with both labels finite, \(v'\) reduces to
  \(b_j v\) and \(x'\) reduces to \(\alpha_i\). When \(v'\)
  reduces to a root, \(t\) still has negative valuation, so the
  first ordinate is the deeper one, giving the same branch.
* If \(x\) reduces to \(\alpha_i\) and \(v\) has a pole, write
  \(d_1,d_2>0\) for the valuations of the two odd parameters.
  We have \(v_p(x-\alpha_i)=2d_1,\ v_p(v)=-2d_2\) and
  \(v_p(t)=-d_1-3d_2\). Thus \(v_p(V)=2d_1/3<v_p(\epsilon)\).
  The formula preserves this valuation and the centre, hence both
  depths by the equation. This preserves the non-axis part of the
  mixed line \(E_{i0}\) as a union of disks and each of its two
  axes separately.
* On the origin branch \(v=\infty\) away from the finite roots
  of \(F\), the scaled reduction lies away from the three points
  \(V=0\). For finite \(x\) this follows by the equation, and for
  \(x\) with a pole the reduction is at infinity on the scaled
  cubic. This includes the axis over the pair of origins. Each of
  the three excluded points is a flex, fixed by (1), so its
  complement is preserved. At an output finite on the scaled
  cubic, \(V'\) is then a unit and \(v'\) has a pole. At infinity
  \(V'\) and \(x'\) have equal pole order and \(v'\) has a deeper
  pole, giving the origin axis. Thus the punctured origin branch
  is preserved as a set.

For positive valuation interchange the curves. The assertions
hold in both directions. The original unit groups and \(T,G_*\)
need only their previously stated actions on the main set and
mixed lines for the orbit calculation below.

## A supply of cyclic fibres

Set \(L=\log p,\ l=\log L,\ z=L^{10}\). Call a smooth fibre
**good** here when its Jacobian group is cyclic with order \(n_t\)
free of prime divisors \(\le z\). There are \(\gg p/l^C\) such
parameters for an absolute \(C\), even restricting to
\(t=s^{-3}\) with \(s\in\mathbb F_p^*\). Moreover two such
parameters in this restriction can be taken with coprime orders.

We give details of the monodromy and uniformity. Work first over
the geometric \(s\)-line. With \(V=s^2 v\) the equation becomes
\[
           V^3+c s^4 V+e s^6=x^3+ax+b .
\]
At the other end use \(u_0=1/s,\ X=u_0^2 x\) to get
\(G(v)=X^3+a u_0^4X+b u_0^6\). The projective cubic charts
glue with the direction section at infinity. At zero and infinity
the fibres are smooth by separability. The total surface is regular
with just 24 geometrically irreducible nodal singular fibres, by
the critical-value test and étaleness of the base change there.

Every section avoids the nodes, since at a node the base
uniformizer belongs to the square of the maximal ideal of the
regular surface. Every section has self-intersection \(-2\).
Indeed the relative cotangent along it has local generators
\[
     dV/F'(x),\qquad dv/(3X^2+a u_0^4).
\]
These plane cubic differentials are nowhere zero on
the smooth locus, by using the other partial derivative when
necessary and the homogeneous residue formula at infinity.
The first equals \(u_0^2\) times the second, so the conormal
bundle has degree two. Thus there is no nonzero torsion section
relative to the direction section. For two distinct sections whose
difference on the generic fibre is torsion, a nonzero multiple of
the divisor difference is linearly equivalent to a vertical divisor,
by extending a rational function. A vertical divisor pairs to zero
with that difference by irreducibility of every fibre, whereas the
square of the difference is at most \(-4\).

For every prime \(r\ne p\), inertia at a nodal fibre on the
\(r\)-torsion fixes exactly a line. Indeed over the completed
local field with algebraically closed residue field every point
reduces to the smooth locus as above. Reduction there identifies
the local \(r\)-torsion with the \(r\)-torsion of the multiplicative
group. The chord law specializes, smooth points lift by Hensel
and multiplication by \(r\) on the formal kernel is invertible.
The geometric determinant is one by the Weil pairing. Thus
inertia gives a nontrivial transvection. If the geometric image
preserved a line, inertia at every nodal fibre would act trivially
on it, and there is no ramification at the smooth fibres by
étaleness. The projective line has no nontrivial connected
unramified cover by Riemann–Hurwitz. A nonzero vector would give
a torsion point over the geometric function field, hence a
section by properness, a contradiction. Two transvections with
distinct fixed lines now generate \(\mathrm{SL}_2(\mathbb F_r)\),
by their powers in a basis on those lines. For any squarefree
level \(m\) prime to \(p\) the joint geometric image is the full
product. At one nodal fibre the inertia image lies in a product
of cyclic groups of distinct prime orders and surjects to each,
so supplies each individual transvection while fixing all other
levels. Conjugate as before.

For squarefree \(m\) supported on primes \(\le z\) we claim a count
\[
   \#\{s\in\mathbb F_p^*: C_{s^{-3}}\text{ smooth},
                        \ m\mid n_{s^{-3}}\}
        =p\prod_{r\mid m}\nu_r+O(m^3\sqrt p),                   \tag{2}
\]
where \(\nu_r\) is the proportion with eigenvalue 1 among
matrices of determinant \(p\) modulo \(r\). To see this take
ordered torsion bases of specified Weil pairings over the
geometric smooth locus. This is a connected cover of degree
\(D_m=\prod_{r\mid m}|\mathrm{SL}_2(\mathbb F_r)|\le m^3\).
Its compactification has genus \(O(D_m)\) by Riemann–Hurwitz,
since \(r\le z\) gives \(p\nmid D_m\). For each tuple of
matrices \(A\) of these determinants, descend by Frobenius
followed by right multiplication by \(A^{-1}\). This preserves
the chosen pairings and gives descent over a finite extension
by taking a common multiple of the matrix orders and the orders
of \(p\bmod r\). Hasse–Weil gives \(p+O(D_m\sqrt p)\) bases
satisfying \(\operatorname{Fr}(\mathcal B)=\mathcal B A\) after
removing the points above the omitted parameters. Sum over
tuples with the indicated eigenvalues and divide by \(D_m\),
since for each qualifying \(s\) every such basis determines a
unique tuple. This proves (2). For \(p\not\equiv1\bmod r\)
there is one split class with distinct eigenvalues, giving
\(\nu_r=1/(r-1)\). Otherwise trace two gives \(r^2\) matrices
by the determinant equation, so \(\nu_r=r/(r^2-1)\).
In particular \(\nu_2=2/3\).

Take the odd lower Bonferroni truncation through
\(h=2\lceil l\rceil+1\) primes in the sieve excluding all
\(r\le z\). The number of terms and the largest modulus are
\(\exp(O(l^2))=p^{o(1)}\). Thus the total error in (2) is
\(p^{1/2+o(1)}\). The product \(\prod(1-\nu_r)\gg l^{-C}\)
by Mertens' estimate. Its truncation error is at most
\((\sum\nu_r)^{h+1}/(h+1)!\), smaller than any fixed negative
power of \(l\) since the sum is \(O(\log l)\).

To finish, the \(j\)-map has bounded degree since the two
cubic charts are fixed. It is nonconstant since it has poles
at the nodes. Indeed locally the direction section supplies
an elliptic model with nodal reduction, whose Weierstrass
discriminant vanishes and \(c_4\) is a unit. Equivalently use
the embedding by three times this section, which on the special
fibre still embeds the nodal cubic by Riemann–Roch. Thus each
isomorphism class occurs for boundedly many \(s\). By
[Lenstra, Proposition 1.9(a), p. 657](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf#page=10),
a set of \(h_0\) orders in the Hasse interval occurs for
\(O(h_0\sqrt p\, L l^2)\) parameters, since the automorphism
orders in the weighted count are at most six. For a noncyclic
surviving group some prime \(r>z\) divides \(p-1\) by the
Weil pairing and \(r^2\mid n_t\). There are \(O(L)\) choices
of \(r\), each with \(O(1+\sqrt p/z^2)\) possible orders.
These exclusions cost \(o(p/l^C)\). After choosing a first
good parameter, its order has \(O(L)\) prime divisors \(r>z\),
each dividing at most \(O(1+\sqrt p/z)\) possible orders for
the second. The same estimate proves the coprimality assertion.

On any good fibre the map \(R\mapsto[3R-L_t]\) identifies
the rational points with the cyclic Jacobian group since
\(3\nmid n_t\). Under this identification (1) is ordinary
unit multiplication and every unit is allowed by CRT.
There is one orbit of generators of relative size at least
\[
                 1-\sum_{r\mid n_t}1/r \ge 1-O(L^{-9}).         \tag{3}
\]

## Distribution on the base

On either row write \(m_B\mid n_B\) for the invariant factors
of the factor \(B=E,A\), and put \(J=m_E m_A\). A generator
rectangle consists of all generators of two specified cyclic
subgroups of orders \(k_E,k_A\). Count signed lifts to the
product of the two elliptic curves, so two lifts per ordinary
point of the surface. We call such rectangles large here for
\(k_B\ge n_B/C_1\) on both sides, with \(C_1\) a sufficiently
large fixed constant. Write \(J_+,J_-\) for the two values.
By the [Frobenius discriminant bound](HECKE_KUMMER_LARGE_ORDERS.md#the-reduction-for-large-orders),
\[
         m_{B,+} m_{B,-}\ll\sqrt p,\qquad J_+J_-\ll p.
\]
Only the elementary part is needed. The two smaller factors
have gcd at most two and both divide the coefficient of Frobenius
in a basis \(1,\omega\) of its quadratic endomorphism order over
the residue field, since \(\operatorname{Fr}\mp1\) factors
through the corresponding multiplication map. That coefficient
is \(O(\sqrt p)\) by the discriminant. Call a row with minimal
\(J\) light, so \(J\ll\sqrt p\) there.

For a nontrivial multiplicative character \(\chi\) of
\(\mathbb F_p^*\), the sum of \(\chi(y)\) over the generators
of a cyclic subgroup on the first curve, omitting zeros and poles,
is \(O(2^{\omega(k_E)}\sqrt p)\), uniformly on both twists.
The same assertion holds with \(w\) on the other curve.

Here are details of the character bound. For a subgroup \(H\)
of index \(d_1\), the quotient of the Lang isogeny by \(H\)
is an étale map from an elliptic curve to the given one,
of degree \(d_1\), mapping rational points \(d_1\)-to-one
onto \(H\). Indeed the displacement under Frobenius of a lift
by the Lang isogeny is exactly the image point. The pulled back
ordinate \(f_1\) has \(3d_1\) simple zeros and \(d_1\) poles
of order three. The usual character Euler product over the open
curve away from these \(4d_1\) points has polynomial degree at
most \(4d_1\). Explicitly, its coefficient of degree \(h\) sums
\(\chi(f_1(D))\) over effective rational divisors \(D\) of
degree \(h\) on this open, using norms of evaluations. For
\(h>4d_1\) group them by linear equivalence and choose \(D_0\)
in one group. They are \(D_0+\operatorname{div}(g)\) with
\(g\in H^0(D_0)\) nonvanishing at the removed points, modulo
constants. Weil reciprocity gives
\(f_1(D)/f_1(D_0)=g(\operatorname{div}(f_1))\).
Evaluation onto the residue fields of the removed points is
surjective by Riemann–Roch. Summing at a simple zero gives
cancellation since its residue norm is onto. This works also
for every nontrivial power of \(\chi\).

If \(d_2\) is the order of \(\chi\), the product of these
polynomials for powers \(1,\ldots,d_2-1\) is the quotient of
open zeta functions for \(Z^{d_2}=f_1\) and its base, by the
Euler factors. The cover is geometrically connected at a simple
zero. By Hasse–Weil on the compactifications and the unit roots
from removed points, all reciprocal roots of this polynomial
have absolute value at most \(\sqrt p\). The degree-one
coefficient for \(\chi\) is therefore bounded by \(4d_1\sqrt p\).
Divide by \(d_1\) and apply inclusion-exclusion for generators.

Let \(A(t)\) count lifts in a large rectangle on the light row
with ratio \(w/y=t\), and \(a_B=\varphi(k_B)\). Multiplicative
Fourier inversion and Parseval give
\[
  \sum_{t\ne0}\left|A(t)-\frac{a_E a_A}{p-1}\right|^2
       \le p^{1+o(1)}\min(a_E,a_A).                              \tag{4}
\]
Indeed each transform factors into the two ordinate sums.
Apply the character estimate to the larger input, and Parseval
to the other, whose ordinate multiplicities are at most three.
All generators are ordinary since \(n_B\gg\sqrt p\). Now
\(a_E a_A\gg p^2/(J l^2)\gg p^{3/2}/l^2\), by the usual
totient bound. Thus the right side divided by
\((a_Ea_A)^2/(p-1)\) is at most \(p^{-1/4+o(1)}\), using
\(\min(a_E,a_A)\le\sqrt{a_Ea_A}\).

The same relative bound holds for every nonempty disjoint union
of these rectangles, by the triangle inequality for the square
root of (4). In particular if such a union has at least
\(c_0 p^2/l^6\) lifts, with fixed \(c_0>0\), it supplies
\(\gg p/l^6\) surface points on each fibre outside
\(O(p^{3/4+o(1)})\) exceptional parameters, by Chebyshev.
If a set containing it is stable under (1), this forces the
set to contain the generator orbit (3) on every good fibre
outside these exceptions.

## The supported orbit

The characteristic units act on \(\mathcal D\) through any
ratio in \(\mathbb F_p^*\). Write \(\Omega\) for the \(N\)-orbit
containing \(\mathcal D\). Every element of \(\Gamma\) permutes
the \(N\)-orbits by normality. In particular all original unit
scalars preserve \(\Omega\), since they preserve \(\mathcal D\).

Take two good parameters \(t_i=s_i^{-3}\) with coprime orders
\(n_{t_i}\) as above. Each map (1) is a product of two such maps,
one the identity on the first fibre and one the identity on
the second. Indeed the \(b_j\)'s multiply under composition,
and we may separate their components supported on primes
dividing \(n_{t_1}\) from the others. Both maps preserve
\(\Omega\) and \(T\Omega\) since the fibre they fix contains
a direction and its translate. This gives invariance under
all of (1). Choose \(b_j\equiv2\bmod n_{t_1}\), possible since
the order is prime to six. On this fibre \(M_jT=T^2M_j\)
as \(T\) is a translation. Evaluating at its direction gives
an intersection of \(T\Omega\) and \(T^2\Omega\). Thus
\(T\Omega=\Omega\). The use of a second fibre removes the
need for scalar witnesses with prescribed primary parts of
the original elliptic groups.

On the light row \(T(\mathcal D)\) supplies \(\gg p/l^2\)
ordinary parameters with both orders equal to the full exponents.
Use the [connected direction count](HECKE_KUMMER_INFINITE.md#counting-in-cyclic-subgroups)
on the translation row. On each factor exclude the subgroup
killed by \(n_B/r\) for every prime \(r\mid n_B\). Each has
index at least \(r\), and inclusion-exclusion retains a fraction
\(\gg l^{-2}\) with total error \(p^{1/2+o(1)}\). An anomalous
factor of order \(p\) already has every ordinary point of full
order, so omit its test. A fixed rectangle of these orders costs
\(O(p/J+\sqrt p)=O(p/J)\) parameters before generator restrictions
by the same count. Thus \(\Omega\) contains \(\gg J/l^2\)
disjoint large rectangles by independent scalars. Each has
\(\gg p^2/(J l^2)\) lifts, sufficient for (4).

Finally \(G_*\) acts on the ratio base by \(t\mapsto c_*/t\)
for a fixed nonzero constant \(c_*\). Indeed in the
[shifted coordinates](HECKE_KUMMER_LARGE_ORDERS.md#the-graph-on-opposite-rows)
substitution in (I) gives
\[
   P(q')P(q)= f^2 F_0(X') F_0(X),
   \qquad t'^2 t^2=634^6 f^2 ,
\]
so the sign is constant as an identity of rational functions.
The graph is an isomorphism of the smooth surface and identifies
the corresponding smooth projective fibres, which therefore
have equal Jacobian orders. Choose a good parameter for which
both it and its image avoid the exceptions of (4). This is
possible by the count of good parameters. The proportions
in \(\Omega\) on both fibres exceed one half by (3), giving
\(G_*\Omega=\Omega\). This proves the claimed stability.

## Capturing every large order

We use two estimates from the [large-order calculation](HECKE_KUMMER_LARGE_ORDERS.md).
Both are finite-field counts independent of any use of nonunit
preimages there.

1. From a coordinate of order \(k>p^{1/2+\eta}\), fixing its
   ordinary partner, at least \(\gg_\eta\varphi(k)/l^2\)
   generator inputs give a large rectangle on either prescribed
   row under \(T\), or under \(G_*\). This is
   [formula (IV)](HECKE_KUMMER_LARGE_ORDERS.md#the-reduction-for-large-orders)
   and the [graph version](HECKE_KUMMER_LARGE_ORDERS.md#eliminating-a-high-order-missed-pair).
   Specifically, away from a fixed finite set of small primes
   exclude orders missing any prime power of the exponent by
   subgroup inclusion-exclusion. The retained fraction is
   \(\gg l^{-2}\). At the small primes exclude deficiencies by
   sufficiently large fixed powers, using the bounded component
   factors in (IV), giving the constant \(C_1\) above. The
   error \(p^{1/2+o(1)}\) is negligible. For an anomalous input
   omit the generator test and for an anomalous output require
   only ordinariness.
2. On opposite rows without anomalous groups a product of two
   cyclic subgroups on one row has at most
   \[
             O\left(\frac{p^2}{J_+J_-}+p\right)
                    =O\left(\frac{p^2}{J_+J_-}\right)          \tag{5}
   \]
   ordinary lifts carried by \(G_*\) into a specified product
   of two cyclic subgroups on the other. Indeed the indices
   are at least \(J_+,J_-\), the products are invariant under
   both negations and the coupling subgroup of
   [formula (II)](HECKE_KUMMER_LARGE_ORDERS.md#the-graph-on-opposite-rows)
   has bounded index.

Suppose a \(\Gamma\)-orbit outside \(\Omega\) contains an ordinary
point of the stated high order. All its generators in that
coordinate are obtained by units, since any specified unit
modulo the order lifts to a profinite unit. By the first estimate
the orbit contains a large rectangle on each row.

If \(J_{\rm light}\le p^{2/5}\), every such light rectangle
meets \(T(\mathcal D)\). In the connected direction count first
impose the two indicated cyclic subgroups, of index product
\(\le C_1^2 J_{\rm light}\), then impose generation by
inclusion-exclusion within them. The main term
\(\gg p/(J_{\rm light} l^2)\) dominates \(p^{1/2+o(1)}\).
An anomalous factor again needs no test. This contradicts
disjointness.

Otherwise \(J_{\rm heavy}\ll p^{3/5}\), where heavy denotes
the other row. Neither row has an anomalous group. Indeed an
order \(p\) has opposite order \(p+2\) and thus the opposite
smaller invariant divides \(\gcd(p+2,p-1)\le3\). On the
other curve one of the two smaller factors is \(O(p^{1/4})\).
This would put the light row in the preceding case.

In the heavy rectangle one order is \(\gg p^{7/10}\) by
the product of the two orders. Apply the first estimate with
a fixed small positive exponent, say \(1/10\), to \(G_*\)
on that coordinate, holding each generator of the other fixed.
At least \(\gg p^2/(J_{\rm heavy} l^4)\) lifts map into large
light rectangles. Thus by (5) there are \(\gg J_{\rm light}/l^4\)
distinct such rectangles in the orbit, giving
\(\gg p^2/l^6\) lifts by independent units. By (4) and (3)
the orbit contains the generator orbit on almost every good
fibre, contradicting disjointness from \(\Omega\).

This proves the assertion about ordinary orders. To include a
rational line \(E_{ij}\) above two finite roots use its inverse
translate by \(T\). By the [positive cell counts](HECKE_KUMMER_INFINITE.md#three-curves-over-the-exceptional-line)
this inverse translate meets the origin line but differs from it.
It cannot be another exceptional line, nor a branch curve since
its generic point is free. On this rational curve choose a
nonconstant abscissa of bounded degree. On the sign with smaller
factor \(O(p^{1/4})\) for that coordinate there are \(\gg p\)
ordinary parameters. Indeed adjoining the corresponding ordinate
gives a geometrically connected cover since the projective line
cannot map nonconstantly to an elliptic curve, so use Hasse–Weil.
At most \(p^{3/4+1/10+o(1)}\) parameters have order
\(\le p^{1/2+1/10}\) in that coordinate, by counting the kernels
of multiplication by divisors of the exponent up to this bound.
Translate back from a high order and use \(U\) to supply the
line.
For the last proportion statement the light row has a smaller
invariant \(O(p^{1/4})\), hence \(\Omega\) covers all but \(o(p^2)\)
ordinary points there. For each fixed \(r\), all but \(O_r(1)\)
ordinary second abscissae satisfy the independent squareclass
test [(B)](HECKE_KUMMER_ORDERS.md#the-endpoint-near-the-square-root)
for the first \(r\) positive powers of \(T\). The argument there
is geometric and works for each fixed \(r\) independently of
any order restrictions. Thus by Hasse–Weil on the multiquadratic
cover, at most \(2^{-r}p^2+O_r(p^{3/2})\) surface points stay
ordinary on the other row from time zero through \(r\).
Indeed the \(r+1\) specified signs cost \(2^{-(r+1)}\) on
abscissa pairs, and there are two surface points above a pair.
Points meeting exceptional lines or excluded loci in those
steps cost \(O_r(p)\). Since \(T\) permutes \(\Omega\), the
points visiting the light row but outside \(\Omega\) also
cost \(o_r(p^2)\). Let \(r\) tend to infinity after \(p\).
This proves the theorem. \(\square\)

## Moving inside a disk

For initialization it matters that the exceptional direction can
be chosen with ordinary image under \(T\) on a row with **both**
orders prime to \(p\). Such a row exists. A divisible order
equals \(p\) by Hasse and has trace 1. Opposite anomalies are
excluded by congruence of the two traces modulo four from the
[four-torsion isomorphism](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
The connected translation curve gives \(\gg p\) choices on
that row even excluding vanishing abscissa derivatives, by the
[degree and lift tests](HECKE_KUMMER_INFINITE.md#three-curves-over-the-exceptional-line).

Use this direction for the [digit calculation](HECKE_KUMMER_UNIFORM.md#local-lifting).
For an arbitrary lift in its disk, multiplying the second factor
by \(1+pc\) at the \(p\)-component alone fixes the first transverse
parameter and changes \(s\) by \(pcs\bmod p^2\). This follows
by dividing the odd addition series by the second odd parameter,
since the reduced multiplication-by-\(p\) series starts in
degree at least \(p\). After \(T\) both abscissa changes have
nonzero slopes in \(c\) at that digit. The two reduction orders
are units, so at most two values of \(c\bmod p\) fail to give
primitive formal multiples. Independent characteristic units,
identity on the prime-to-\(p\) part, now fill the points in
the resulting ordinary disk with both formal components
primitive. To see the precise range, split each local group
into its prime-to-\(p\) torsion and formal kernel by Hensel.
In logarithms units act transitively on elements of valuation
one. To reach any other lift of the ordinary disk first apply
the same digit adjustment to that target via \(T^{-1}\), then
undo the adjustment after matching the two primitive components.
This uses only \(U\) and its conjugate by \(T\). It does not
require characteristic units to fix ordinary points on the
other row.

Together with the dense-open disk action above, this gives
access to arbitrary open conditions in \(\Omega\) from a
generic lift of any one of its reductions. The qualifier
accounts for smooth characteristic-zero fibre restrictions
in prescribed finite words. At another prime \(q<p\) it can
happen that \(p\) divides a group order at \(q\). In that case
a characteristic unit here need not return at \(q\). The
local orbit assertion alone gives no simultaneous independence.

## Scope of verification

This is an internal written argument. The inherited fixed-line
and opposite-row estimates and the translation curve are used
only in the stated scopes. Independent review of the nodal
specializations, monodromy and sieve, Fourier estimate, orbit
overlaps and disk actions remains necessary. The theorem leaves
ordinary orbits with all coordinate orders \(\le p^{1/2+o(1)}\)
to a separate argument.
