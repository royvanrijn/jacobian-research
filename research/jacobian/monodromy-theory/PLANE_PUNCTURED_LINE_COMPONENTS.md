# Punctured lines in plane Keller fibres

Let \(J(A,B)=c\in\mathbb C^\times\) on the polynomial plane. Suppose an
irreducible component \(C=(G=0)\) of \(B=\beta\) is isomorphic to
\(\mathbb C^\times\) and \(A|_C\) has degree one on the completion.
Write
\[
 t=A|_C-\lambda,\qquad B-\beta=GL,\qquad L|_C=c_0t^\ell .
 \tag{1}
\]
Indeed the completion maps isomorphically to the \(A\)-line completed
at infinity. Call the places \(t=\infty,0\) respectively \(P,F\).
Smoothness of the level makes \(L|_C\) a unit.

We give an obstruction at the two places, a classification under a
local condition at \(F\), and two polynomial equations equivalent to
the remaining **single-group, single-prime** problem of
[PlaneSingleGroupBoundary](PLANE_EXCEPTIONAL_DOUBLE_PENCILS.md#counting-the-boundary-in-the-single-group).
The two systems lead back to total degree gcds 16 and 21.
The first is the Guccione–Guccione–Valqui (GGV) polynomial normal form.
The unrestricted exclusion is open.

## A test on the two ends

In polynomial source coordinates \(X,Y\), at a place with \(X\) of
pole order \(d>0\), write \(X=u^{-d},\ Y=\sum b_i u^i\) on the curve.
Say that the terms through \(k\) separate the conjugates if
\[
             \gcd(d,\{i\le k:b_i\ne0\})=1.                     \tag{2}
\]
The gcd with an empty list is \(d\). Changing the root used for \(u\)
does not affect the test. For a generic linear pair in a given frame
write \(d,f\) for the respective pole orders of \(X\) at \(P,F\).

**Theorem PlanePuncturedEnds.**
At \(P\) one has \(d\ge2\) and (2) holds through \(d-2\).
This assertion holds for **any** polynomial coordinate \(X\) with
a pole at \(P\), with \(d\) its pole order and \(Y\) any complementary
coordinate. At either end
\(b_d=0\) when the local pole order is \(d\). Moreover
\[
  \frac{dX}{G_Y}=\frac{c_0}{J_{X,Y}(A,B)}t^\ell\,dt
                 \quad\text{on } C .                            \tag{3}
\]
The following alternatives concern the embedding in the entire plane.

* In the sporadic case take the coordinates of Koras, Palka and
  Russell, then a generic linear pair. The branches are separate,
  \(P\) has jumping number one, and the terms at \(F\) through
  \(f+3\) **fail** (2).
* If there is a good asymptote, straighten one of them and take a
  generic linear pair in that frame. If (2) holds at \(F\) through
  \(f+2\), there is an affine line disjoint from \(C\).
  In particular a good asymptote meeting \(C\) once cannot be the
  best possible one in that case.

Here a good asymptote is a closed affine line embedded in the plane
with affine intersection number at most one with \(C\). Sporadic means
there is none. For the first alternative we use
[Koras–Palka–Russell, Theorem 1.3](sources/koras-palka-russell-1405.6872v1.pdf#page=2)
in its stated coordinates, including the upper bound \(-2\) on
self-intersection in the minimal log resolution. See also their
§2B, Propositions 3.4, 4.12, 5.2, Corollary 5.3 and §6. For the
second we use the defining intersection condition directly. This avoids
assuming separation in the good-asymptote classification of
[Cassou-Noguès, Koras and Russell](https://doi.org/10.1016/j.jalgebra.2008.11.013).
The warning about coincident centres in the first paper, p. 2,
matters here.

### The pole and the missing value

Differentiate along the level to obtain \(B_Y=J_{X,Y}(A,B)X'(t)\).
Since \(B_Y=L G_Y\) there, this proves (3). The closed polynomial form
\(A\,dB+J_{X,Y}(A,B)Y\,dX\) has a polynomial primitive. Consequently
\(Y\,dX\) has zero residue at both ends, giving the asserted coefficient
test as in [PlaneCriticalResidue](PLANE_CRITICAL_RESIDUE.md#the-weighted-equation).

At the pole we can work in a neighbourhood with coordinates
\(1/(A-\lambda),B-\beta\), the complement of the pole section
being in the source plane. Indeed the cover over a small disk of
\(B\)-values times a large exterior of the \(A\)-line is finite étale
by [PlaneCriticalScale](PLANE_RATIONAL_TARGET_CURVES.md#the-scale-of-the-nonproper-values).
The chosen disk cover has degree one since the pole is simple.
One can fill it in the finite normalization over the completed
\(A\)-line as in [PlaneSlicePoles](PLANE_RATIONAL_TARGET_CURVES.md).
For a coordinate \(X\) with a pole on the chosen branch,
pick \(c_1\) such that \(B\) is nonconstant on \(X=c_1\).
Otherwise \(B\) depends only on \(X\), hence is linear by the
Jacobian and has no such component. On that line bounded \(B\)
forces bounded \(A\). Thus \(X-c_1\) has neither zeros nor poles
near the section off the section itself. By meromorphic factorization
it is a power of the section equation times a unit. The order is
constant along the section and negative, so the same holds for
\(X\) itself. Taking a local root gives \(X=u^{-d}\) throughout.
Use \(b=B-\beta\) transversally. The area equation gives
\[
             Y=Y_C(u)+u^{d-1}v,\qquad v_b(0,0)\ne0,\quad
             v(u,0)=0 .                                         \tag{4}
\]
In fact \(A_u\) has order \(-2\) and \(X_u\) order \(-d-1\).
If \(d=1\), subtract the polynomial part of \(Y_C\) in \(X\).
Boundedness of \(B\) for a free bounded second coordinate then makes
\(B\) independent of \(X\), so it is linear by the Jacobian and its
level is a line.

If a nonidentity \(d\)-th root of unity fixes the terms below \(d-1\),
the two series with parameters \(u,\zeta u\) at \(v=0\) may differ
at order \(d-1\). That coefficient must be handled. In (4) the
coefficient of \(u^{d-1}\) is affine in \(b\) with nonzero **constant**
slope on the whole finite \(b\)-line. To see this, the same pole
continues over every finite \(b\). The leading coefficient of \(X\)
in \(A-\lambda\) is a nowhere zero regular function of \(b\), hence
constant. Indeed the pole section is algebraic and maps isomorphically
to the base, and the line argument works at every finite value.
Use the same root of this constant throughout. The leading coefficient
of \(A_u\) is then constant, proving the slope assertion. At the value
of \(b\) where the coefficient vanishes, \(u,\zeta u\) give the same
\(X\) and their \(Y\)'s differ by \(O(u^d)\). Adjusting the second
\(v\) by \(O(u)\) gives the same affine point, contradicting
injectivity of the chart. This proves (2) through \(d-2\).

In the sporadic frame the jumping numbers are \(1,\tilde j\) with
\(2\le\tilde j\le6\). At a non-simple branch the first exponent
in \(Y/X\) not divisible by \(d\) is the contact with a maximally
tangent smooth germ in the chart \(1/X,Y/X\), by subtracting
successive integral powers of \(1/X\). At \(P\) that exponent
is at most \(2d-2\), so the jumping number there is one.

### Completing the two branches

We spell out the surface construction. Suppose the terms through
\(k_P=d-2,\ k_F=f+s\) separate in their respective expansions,
with \(s=2\) or \(3\). Assume also that the two sets of conjugates
have already separated from **each other** by these truncations.
This holds for distinct points at infinity. In the good case write
the straightened line as \(x=0\). On \(C\), \(x\) is a nonconstant
monomial or \(a t^j(t-b)\) with \(ab\ne0\), because at most one
simple zero is allowed. Hence it has a pole at exactly one end.
Express \(x\) as an affine linear combination of \(X,Y\). The polar
parts of \(x\) distinguish the two sets, even if they have the same
point at infinity. Straightening here and below follows from
[García Barroso–Płoski, Theorem 6.9](sources/garcia-barroso-ploski-1208.0913v1.pdf#page=24)
by cancelling the larger degree of the two polynomial coordinates
of an embedded line until one is constant. The remaining coordinate
generates its polynomial ring.

There is a smooth projective completion dominating the projective
plane in which the proper transform \(E\) of \(C\) meets the boundary
transversally at two smooth boundary points. At an end of order \(D\)
with cutoff \(k\) its local chart there is
\[
      X=u^{-D},\qquad Y=\sum_{i<k} b_i u^i+u^k w,\qquad w(0)=b_k .
                                                                    \tag{5}
\]
For details, first resolve the projection to \(X\) by blowing up
its centre off the two branches. Near infinity the ruled surface
has coordinates \(1/X,Y/X\). Make the cyclic base change
\(1/X=z^M\) with \(M=\operatorname{lcm}(d,f)\), globally the power
map of projective lines. The conjugate branches are sections there.
Blow up their successive points over zero equivariantly, following
each orbit until the coordinate \(Y/X\) has had its lower terms
subtracted and has been divided by \(z^{(D+k)M/D}\). These are
ordinary point blowups in the section chart. The stated separation
ensures distinct terminal points before any further blowup could
affect one of them. At a terminal point the stabilizer consists
exactly of the substitutions fixing \(u=z^{M/D}\) by (2). It fixes
\(w\), so the quotient has the smooth chart (5). The quotient maps
birationally to the original ruled surface and is unchanged over
finite \(X\). Resolve away from the marked points to make the
boundary simple normal crossings. This gives the claimed completion.
In particular its self-intersection is at most that on the minimal
log resolution, by factorization into point blowups.

The coefficient of \(dX\wedge dY\) has order \(k-D-1\) along the
marked boundary. It has no divisor in the plane. Thus
\[
              K E=-3+(s-1),\qquad E^2=2-s                       \tag{6}
\]
by adjunction. For \(s=3\) this contradicts the sporadic bound.
For \(s=2\) the rational curve \(E\) has square zero. Its normal
bundle is trivial and \(H^1(\mathcal O)=0\) on the rational surface.
The divisor sequence lifts a nowhere zero section on \(E\), giving
a base-point-free pencil with \(E\) as a reduced fibre. The general
fibre is connected by Stein factorization (a disconnected general
fibre would require more than one component or multiplicity on \(E\)),
smooth by generic smoothness and rational by adjunction. It meets
the boundary in two points, since the total intersection is two
and the intersections are generically transverse.

The general affine fibre therefore has Euler characteristic zero.
By additivity of compactly supported Euler characteristic and
local triviality over a cofinite open set of the base (remove also
the exceptional values of the marked boundary), some special affine
fibre has positive Euler characteristic, since the plane has one.
Every reduced component there is a smooth affine open of a projective
line. Here is a proof. In a reducible projective fibre each
component has negative square by connectedness and orthogonality
to the whole fibre. Some component has negative canonical degree
since the whole has degree \(-2\). Adjunction makes that component
a smooth rational \((-1)\)-curve. Contract it to a smooth point.
The fibration descends since it is constant on the contracted curve.
Repeat on this fibre. For a fibre \(mD\) with irreducible support,
\(D^2=0,\ mKD=-2\), and adjunction forces \(KD\) even, hence
\(m=1\) and \(D\) smooth rational. Reversing the point blowups
proves the assertion. No complete curve lies in the affine plane. Intersections can only
decrease the sum of the Euler characteristics, so some component
is an affine line. This fibre differs from \(E\), hence the line
misses \(C\). This proves the theorem.

## A local condition that forces a graph

Use the following condition at \(F\). On a smooth model there are
local coordinates \(u,v\) in which the boundary is \(u=0\), the
curve is \(v=0\), both outputs are regular and
\[
             dx\wedge dy=u\,(\text{unit})\,du\wedge dv .          \tag{7}
\]
Here \(x,y\) are the original affine coordinates, meromorphic on
the model, and the part off the boundary maps isomorphically to
an open part of the plane. An analytic chart suffices. For example,
(7) holds at a transverse intersection with a
smooth boundary of normal index two on a smooth finite model if
there is no other ramification there. The condition concerns the
selected point.

**Theorem PlanePuncturedGraph.**
Under (7) there is a disjoint affine line. In polynomial coordinates
straightening any such line to \(x=0\), after scaling \(x\) and
subtracting a polynomial in \(x\) from \(y\), one has
\[
   x=1/t,\qquad y=b_2t^2+\cdots+b_Rt^R,\qquad b_2 b_R\ne0,
       \qquad R=\ell+2\ge3 .                                     \tag{8}
\]
Conversely all these graphs meet (3) for the corresponding exponent
and have zero residues. Those two tests by themselves cannot exclude
them.

For any coordinate \(X\) with a pole of order \(f\) at \(F\),
write \(X=u^{-f}\) after changing the local parameter. In fact no
line \(X=\text{constant}\) approaches this point from the plane,
since on it some output is a nonconstant polynomial and the two
are bounded at the point. Thus \(X\) is a power of the boundary
equation times a unit. By (7), in a complementary coordinate,
\[
                  Y=Y_C(u)+u^{f+2}w,\qquad w_v(0,0)\ne0,
                  \quad w(u,0)=0 .                              \tag{9}
\]
Conjugates agreeing through \(f+2\) would give coincident affine
points after changing \(w\) by \(O(u)\), as in (4). Thus the first
theorem rules out the sporadic class and gives a disjoint line
in the good class. The same local argument works for a coordinate
with a **zero** there, with \(f\) now negative. In that case
\(Y\) can be meromorphic with poles only along the boundary, and
its transverse derivative still has order \(f+2\) by (7).

Straighten the disjoint line. Its first coordinate is a nonconstant
unit, so after scaling \(x=t^\nu\), with \(D=|\nu|\ge1\).
If \(D>1\), subtracting a polynomial in \(x\) gives
\[
          y=H(1/x)+a t^K,\qquad
          a\ne0,\quad \gcd(D,K)=1 ,
\]
where \(H\) has neither constant nor linear term. Indeed for a
primitive \(D\)-th root \(\zeta\), \(y(\zeta t)-y(t)\) is a unit.
It detects every term of exponent not divisible by \(D\), so there
is just one. Injectivity gives coprimality, and the linear term in
\(H\) is forbidden by the residue. For \(D=1\) only \(H\) remains.

Suppose \(D>1\). Take \(x=u^\nu\) at \(F\), with \(u=t\) on
\(C\). In (9) the first free power of \(u\) is \(2-\nu\).
Thus
\[
                           K<2-\nu .                             \tag{10}
\]
Indeed \(K>2-\nu\) would allow collision of distinct conjugates.
To exclude equality use the substitution
\[
                x=u^\nu,\qquad y=H(u^{-\nu})+u^K V .
\]
At equality both outputs are regular for \(u=0\) and \(V\)
near \(a\) by (9). Their Laurent polynomials have no negative
powers of \(u\), since each negative coefficient vanishes on an
open set of \(V\). They are invariant under
\((u,V)\mapsto(\zeta u,\zeta^{-K}V)\). Neither invariant has a
linear term at the origin since both characters are nontrivial.
Their determinant must vanish to order at least two there. But
the chain rule gives a nonzero constant times \(u^{\nu+K-1}=u\).
This proves (10).

If \(\nu=D\), the pole test at \(P\) with \(X=x\) requires
\(-K\le D-2\), contradicting (10). If \(\nu=-D\), we have
\(K\le D+1\). When \(H=0\), the pole at \(P\) is in \(y\)
so \(K\ge2\). Taking \(X=y\) contradicts the pole test since
\(x\) first appears at order \(D>K-2\). Otherwise \(y\) has
pole order \(R=D\deg H\ge2D>K\). Take \(y=u^{-R}\) at \(P\).
The terms of \(x\) through \(R-2\) are all in powers of \(u^D\).
In fact writing \(1/t=u z\) gives the implicit equation
\[
           1=u^R H(u^{-D}z^{-D})+a u^{R-K}z^{-K}.
\]
It has a simple nonzero root in \(z\) at zero. Dropping the last
term gives a solution in powers of \(u^D\), and changes \(x=u^D z^D\)
only from order \(D+R-K\ge R-1\) onwards. This again contradicts
the pole test. Thus \(D=1\).

The pole test excludes \(x=t\). With \(x=1/t\) we have
\(y=H(t)\) of degree \(R\ge2\). Degree two would fail the
pole test with \(X=y\), so \(R\ge3\). A missing quadratic term
would give \(y=u^3 V\) with free \(V\) in (9). Polynomiality
in \(V\) again gives bounded outputs even at \(V=0\), impossible
at infinity on the line \(y=0\). Finally take
\(G=x^R(y-H(1/x))\). Then \(dx/G_y=-t^{R-2}dt\), giving
\(\ell=R-2\) by (3), and \(y\,dx\) has no residue.
The equation \(G=0\) makes \(x\) invertible in the coordinate
ring, since its constant term in \(x\) is nonzero. Thus \(t=1/x\)
has a polynomial lift \(T\). The pair \(T,-G T^{R-2}\) even
has Jacobian one along \(C\) by (3). This check only concerns
the restriction to \(C\).

## The single omitted prime

**Corollary PlaneSinglePrimeGraphs.**
In the single group (27) of
[PlaneFirstExcessPencils](PLANE_EXCEPTIONAL_DOUBLE_PENCILS.md#the-first-excess-sheet)
with just one omitted prime, let \(q=2j+1\) and let \(m\) be the
multiplicity of the root of \(W_0\). The following are the only
possibilities. The partial degrees are in the coordinates (8).

| \(m\) | \(k\) in (26) | \(p\) | \(\ell\) | \((\deg_y A,\deg_y B)\) |
|---|---|---|---|---|
| 1 | 3 | \(3j+1\) | 2 | \((4p,4q)\) |
| 2 | 5 | \(5j+2\) | 1 | \((6p,6q)\) |

In particular the single-prime case is excluded for **all** \(k\ge7\).
For \(k=3\) the [degree-gcd 16 restrictions](GGV_DIFFERENTIAL.md)
require \(j\ge8,\ 3\nmid j\) by
[PlanarFourNormalForm](../planar-degree-frontier/PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#gcd-four-and-recovery-of-the-original-source).
This excludes the single group at nine sheets.

Indeed (39) requires two further simple roots, impossible with
one prime by the count there. Thus exactly one root occurs,
\(m=(k-1)/2\), and (38) applies. Equations (32)–(34) give
\(L^m|_C=\text{const}\cdot t^2\), hence \(m\ell=2\).
At the missing point, on the cover of (38) write \(C=(u=0)\)
and the lifted omitted prime as \(v=0\) after straightening.
They are transverse by the order \(m\) of the determinant
restricted to \(C\), and their characters are opposite. Straightening
can be done by subtracting the equivariant graph. The area form
is \(v^m\) times a unit times \(du\wedge dv\).
Use the smooth chart \(z=v^m,\ w=u/v^{m-1}\), which for \(z\ne0\)
parametrizes the quotient there without identifications. It has
\(C=(w=0)\), and \(du\wedge dv=dw\wedge dz/m\). The invariant
outputs extend since their series have nonnegative powers of \(z\).
This gives (7), also for \(m=1\). We obtain (8).

For the degree assertion, the sole prime has normal index \(m+1\).
In the previous cover \(x\) is a unit times \(v^{-m}\) by the
line argument and \(x|_C=1/t\), so its generic pole order along
that prime is \(m\). On a general \(B\)-level the prime contributes
\(R_B/m\) points, since the finite ramification is exactly \(m\)
at each transverse intersection. By (26) and Riemann–Hurwitz
\[
              R_B=2p+1+q=(k+1)q,\qquad R_A=(k+1)p
\]
using [PlaneCoupledSliceRotation](PLANE_COUPLED_SLICE_ROTATION.md#the-two-caps-and-a-common-correction).
The total degree ratio persists under the source change by
[PlaneCriticalScale](PLANE_RATIONAL_TARGET_CURVES.md#the-scale-of-the-nonproper-values)
on the nonempty nonproper set. Reapply (26) in this frame. Since
\(q\) is odd there is still just one group. In a generic linear
projection \(X\) of pole order \(D=\ell+2\) at \(P\), the short
lift is the branch of \(C\). Indeed the polar lifts specialize to
each finite level, still accounting for all sheets. In the common
disk, the variation in the complementary coordinate has \(X\)-degree
\[
                    \delta=-1+(1+q/p)/D<-1/D .
\]
This is (4) of [PlanePairedPoleGroups](PLANE_COUPLED_SLICE_ROTATION.md#paired-pole-groups)
with \(A\)-degree one on the short branch. Thus \(x\), of degree
\(-1/D\) there, tends to zero on **all** polar lifts on both
slices. The only other ends on general levels are those on the
omitted prime. Counting the poles of \(x\) now gives the table.

## Exact remaining polynomial problems

**Theorem PlanePuncturedReciprocalForms.**
Fix \(j\ge1,\ q=2j+1\), and use \(p,k\) from either row of the table.
Existence in that row is equivalent to existence of the corresponding
polynomial pair below over \(\mathbb C\). Give \(h,s\) weights \(1,j\).
Require \(P,Q\) to have weights at most \(p,q\), with nonzero pure
\(h^p,h^q\) terms, respectively.

1. For \(k=3\) take the [GGV polynomial form (1)](GGV_DIFFERENTIAL.md),
   with variables renamed \(h,s\).
   \[
   \begin{split}
   P&=h s^3+p_2(h)s^2+p_1(h)s+p_0(h),\\
   Q&=h s^2+2u(h)s+c(h),\qquad p_2(0)=2u(0)=2a,\\
   J_{h,s}(P,Q)&=-h s^4-2a s^3-ns^2-ls-K,\qquad K\ne0 .
   \end{split}                                                    \tag{11}
   \]
   In particular an exclusion even for the quartic graphs of (8)
   would settle the remaining polynomial problem (5) there.
2. For \(k=5\) require
   \[
     P=h^2 s^5+\sum_{i=0}^4 p_i(h)s^i,\qquad
     Q=h s^2+D(h)s+E(h),\qquad
     J_{h,s}(P,Q)=-(h s^3+s^2+s-1)^2 .                            \tag{12}
   \]
   Impose just one boundary equality, \(D(0)=1\). This forces
   polynomiality of both outputs in the substitution
   \[
          h=v r^5+r^6-r^4-r^2,\qquad s=r^{-2}.                    \tag{13}
   \]

The reconstructed pairs have total degrees \((16p,16q)\) and
\((21p,21q)\), respectively. In particular \(k=5\) requires \(j\ge2\)
by [PlanarTotalDegree149](../planar-degree-frontier/PLANAR_TOTAL_DEGREE_149.md).
Thus excluding punctured lines even just for these two graphs would
exclude both systems at every index.

### Recovering the quartic graph

Necessity of (11) follows from the partial degrees above and
PlanarFourNormalForm. Here are the details of the reverse implication.
Use the coefficient identities
\[
             u'(0)=0,\qquad n\ne0,\qquad nl+2aK=0                               \tag{14}
\]
from [the invariant and anti-invariant equations (2)–(4)](GGV_DIFFERENTIAL.md#splitting-the-fibre-differential).
Only the polynomial identities with the boundary equalities are used.
Set
\[
   h=v r^3-2ar-nr^2-lr^3-Kr^4,\qquad s=1/r.
\]
Then \(P,Q\) are polynomial in \(v,r\). For \(Q\) the only possible
pole cancels by \(u(0)=a\) and the restriction at zero is constant.
For \(P\) the double pole cancels by \(p_2(0)=2a\) and the simple
coefficient is \(-n-2a p_2'(0)+p_1(0)=0\), by the \(s^2\)
coefficient of the determinant at \(h=0\). Its restriction is \(v\)
plus a constant. The determinant in \(v,r\) is \(v\), since the two
factors in the chain rule are \(-v/r,-r\).

Now take
\[
               x=1/v,\qquad r=x^3y-nx+(v-l)/K .
\]
The Jacobian of \(x,y\) in \(v,r\) is \(-v\). The only possible
denominator on the original plane is a power of \(x\).
As \(x\to0\) with \(y\) free, \(r=v/K-l/K-n/v+O(v^{-3})\)
and
\[
             h=r^3\big(v-l-Kr-n/r-2a/r^2\big).
\]
The bracket has no \(v^{-1}\) term and its \(v^{-2}\) coefficient
is \(-nKl-2aK^2=0\). Thus \(h,s\) stay bounded. The outputs extend
as polynomials on the whole plane with determinant \(-1\).
The curve \(xr=0\), meaning the zero set of the polynomial
\(x^4y-nx^2-lx/K+1/K\), is the graph
\(x=1/v,\ y=nv^2+lv^3/K-v^4/K\). The restrictions just proved
give a component of the required degree.

This also gives the reverse construction starting with (5) of
[GGV differential exactness](GGV_DIFFERENTIAL.md#exactness-and-variation-of-the-parameter),
using the stated degrees and initial terms there. Its reconstruction
of \(K\) (the auxiliary polynomial there), \(h,c,D,E\) uses the
vanishing resonant coefficients in (2)–(4) there and yields (11).
In particular no inference from a generic rational chart to
polynomial coordinates is needed without the two cancellations above.

### The cubic graph and the square determinant

For necessity in the second row, rescale source coordinates to
normalize \(x=1/t,\ y=t^2+t^3\), changing the scale of \(t\)
and translating and rescaling outputs as needed. Normalize
\(A|_C=t,\ B|_C=0,\ J(A,B)=-1\). Use
\[
       x=v^{-2},\qquad y=v^4+v^6+v^5 r.                           \tag{15}
\]
The involution is \((v,r)\mapsto(-v,-r)\) and \(t=v^2\) on
\(r=0\). The outputs are polynomials in \(v,r\). Indeed in the
smooth double cover at the missing point, \(x=v^{-2}\) after
absorbing a unit, since its pole on the lifted boundary is two.
The determinant there has order two along \(v=0\). Holding \(v\)
fixed gives order five for the transverse derivative of \(y\),
so \(r\) is a free local coordinate. The Laurent expressions have
no negative powers by regularity on this open disk. The determinant
in (15) is \(2v^2\) for the outputs and \(-2v^2\) for the source.

Apply (13). Conversely \(v=-r+1/r+1/r^3+h/r^5\).
For \(r\to\infty\) with \(h\) indeterminate, \(x\to0\) and
\[
                    y=v^4(1+v^2+v r)\longrightarrow 2-h .
\]
Thus the expressions after eliminating \(v\) are Laurent polynomials
in \(r\) with no positive powers. Invariance makes them polynomials
in \(h,s\). The determinant of (13) is \(-2r^2\), giving (12)
because \(v/r=h s^3+s^2+s-1\). In (13) the coefficient of
\(r^{-2}\) in \(Q\) is \(D(0)-1\), which must vanish.

For clarity we verify the support conditions. In the polar disk of
the preceding proof, put \(X\) equal to \(y+\alpha x\) for general
\(\alpha\), and write \(x=x_C(X)+X^\delta w\). The bounds for
\(A,B\) there are \(O(X^{1/3}),O(X^{q/(3p)})\), respectively.
In (15), for \(r=v^{-j/p}\xi\) with free bounded \(\xi\), we have
\(X\asymp v^6\) in modulus and \(X-X_C(v^2)=v^{5-j/p}\xi\),
where \(X_C(t)=t^3+t^2+\alpha/t\).
On the local inverse branch \(x_C(X)=1/t\) the derivative has
order \(O(v^{-8})\). Thus
\[
         x-x_C(X)=O(v^{-3-j/p})=O(v^{6\delta}),
\]
so the polar estimates apply. Each monomial \(v^i r^l\) satisfies
\(pi-jl\le2p\) or \(2q\), respectively, since equal weights
separate by their \(\xi\)-powers. On replacing \(v\) by its
expression in \(h,r\), half this weight bounds the \((1,j)\)-weight
and the \(s\)-degree is at most \((5i-l)/2\).
For \(P\), \(i\ge3\) gives \(5i-l\le10+(4-2i)/j<10\).
Only \(v^2\) can supply \(s^5\). For \(Q\), \(i\ge2\) gives
\(5i-l\le4+(2-2i)/j<4\). By parity only \(v r\) can supply
\(s^2\). Its coefficient is one by the determinant on \(r=0\).
These give the asserted leading terms.

Finally on a general \(B\)-level, \(x\) vanishes with total order
\(N=5q\) at the polar ends. Indeed \(x\sim1/t\), \(A\sim t\)
on the short branch and the common leading \(x\)-term persists
on the ordinary lifts, where \(X\) has pole order \(3p\).
On a general \(A\)-level it vanishes with total order \(kp=5p\)
there, since the opposite lifts all have \(X\)-order \(3p\)
and there are \(k\) by the pole table. The other ends are poles
of \(x\). Subtracting these zero counts from \(6q,6p\) gives
the affine intersections with \(x=0\), precisely \(q,p\).
The limit \(y=2-h\) therefore gives the two pure endpoints.

For sufficiency, start with (12) and \(D(0)=1\). In (13) the
only possible pole of \(Q\) cancels, leaving
\[
           Q=Q_*+v r+O(r^2),\qquad Q_*=E(0)-1-D'(0).
\]
The determinant in \(v,r\) is \(2v^2\). If the Laurent polynomial
\(P\) began with \(r^i F(v)\), \(i<0\), the determinant at order
\(i\) would give \(vF'-iF=0\), impossible for a nonzero polynomial.
Thus \(P\) is polynomial too. The constant order gives
\(v P_v(v,0)=2v^2\), so \(P(v,0)=v^2+\text{const}\).
Subtract the two output constants. Both polynomials are invariant
under the involution by construction. In (15), \(r=v(x^3y-x-1)\), so
they are polynomials in \(x,x^{-1},y\). At \(x=0\), \(v\to\infty\)
and \(r=-v-1/v+y/v^5\). Substitution into (13) gives
\(h=2-y+O(v^{-2})\) and \(s\to0\). Thus the expressions are
polynomial on the plane, with determinant \(-1\). At \(r=0\)
they give precisely the normalized restrictions on
\(x^3y-x-1=0\).

### Total degrees

To compute ordinary leading forms let \(x,y\) grow with a common
scale along a generic ray. In (11) the leading term of \(r\)
is \(x^3 y\). Thus \(h\) starts with \(-Kx^{12}y^4\) and \(s\)
tends to zero. In (12) one has \(v=x^{-1/2}\), so \(r\) starts
with \(x^{5/2}y\), \(h\) with \(x^{15}y^6\) and again \(s\)
tends to zero. In both systems the pure endpoints strictly dominate
by the weight bounds. This gives the claimed degrees. For \(k=5\)
and \(j=1\) the degrees are \(147,63\), hence the reconstructed
pair would be invertible. An automorphism has only affine lines
as coordinate fibres, excluding this index.

### Checking the number of sheets and the entire boundary

In both reconstructions the source field is \(\mathbb C(h,s)\).
This is immediate in (11). For (12) adjoining \(r\) recovers
\(v\), and the fixed field of the involution is the original
source field, by (15). The generic \(Q\)-curve over \(\mathbb C(Q)\)
is quadratic over the \(h\)-line, as \(Q\) has degree two in
the transcendental \(s\) over \(\mathbb C(h)\).
Over \(h=\infty\), \(s/h^j\) is bounded and tends to a root of the
top polynomial \(Q_{\rm top}(1,S)\). No such root kills
\(P_{\rm top}(1,S)\), since the top Jacobian at \(h=1\) is
\(-S^4\) or \(-S^6\) and the pure endpoints exclude zero.
Thus the total pole contribution there is \(2p\), counting
ramification in the quadratic projection.

Elsewhere only \(s=\infty\) can contribute, and then \(h=0\).
In (11) with \(r=1/s\) we have
\(h=-2ar+(Q-c(0))r^2+O(r^3)\) by the implicit equation for \(Q\).
Here \(u'(0)=0\) by (2) of GGV differential exactness.
So \(v=(Q-\beta)/r+O(1)\), where \(\beta=c(0)-n\).
Substitution in \(P\) gives a simple pole, with the same leading
coefficient, by the simple-coefficient cancellation above.
In (12) at \(s=\infty\), using \(D(0)=1\), the equation of \(Q\) again gives a unique point, with parameter
\(1/s=r^2\) and \(h=-r^2+O(r^4)\). Hence \(v=O(1/r)\).
For a monomial \(v^i r^l\) in the two outputs the same weight bounds
\(pi-jl\le2p,2q\) follow directly from (13) and the prescribed
weights. They imply \(i-l\le2,0\), respectively, using \(q<p\)
and parity. Equality for \(P\) occurs only for \(v^2\), and for
\(Q\) only a constant and \(v r\) are possible. The latter has
coefficient one as before. Thus \(v r\) has a nonzero generic limit,
and \(P\) has a simple pole in \(r^2\). This proves \(N=2p+1\).

To count omitted primes take their valuations, extending to
\(\mathbb C(v,r)\) in the second case. Both outputs are finite,
so \(h\) is finite by the same top polynomial test. If \(r\)
has a pole then \(x,y\) are finite by the expansions with \(h\)
bounded (in (11) solve \(v=Kr+l+n/r+2a/r^2+h/r^3\)).
If \(r\) tends to zero, \(v\) cannot have a pole. In (12) this
follows from \(v=O(1/r)\) and the strict bound on the other
monomials just proved. In (11), \(Q\) finite first gives
\(h=-2ar+O(r^2)\), and \(P=v+O(1)\) by the same cancellation.
For \(r\) a unit, \(v\) is finite directly. A finite nonzero \(v\)
and finite \(r\) give an affine centre, impossible at an omitted
prime. Thus all omitted primes lift to \(v=0\) with \(r\) finite.
Since the polynomial outputs there must have curve image, the
centre must be the generic point of that line. This gives at most
one prime, and the missing value on the displayed graph supplies
one since its source escapes. The nonproper set therefore has
a curve, and comparison of the two pole orders at \(h=\infty\)
on the chart \(v=0\) also gives the ratio \(p/q\). Indeed
there \(h\) has pole order four or six as \(r\to\infty\),
\(s\to0\), and the pure endpoints dominate. Apply PlaneCriticalScale.
Now (26) with \(q\) odd forces the single group, with the claimed
\(k\). This completes both implications.

## Scope of the obstruction

**Open question PlanePuncturedExclusion.**
Can (1) occur for any complex polynomial plane Keller map?

A general exclusion must in particular rule out (11) and (12)
with their boundary conditions. Outside the single-group,
single-prime setting the argument gives neither \(m\ell=2\)
nor (7) in general. In the sporadic case the
finite branch must keep a nontrivial common divisor through \(f+3\)
in the separated frame. In the good case without a disjoint line
it must do so through \(f+2\) in the straightened frame. A higher
normal index or tangency at the missing point can put the first
free transverse coefficient beyond these cutoffs. The two
polynomial systems classify the indicated pencil case only.
For the [first excess question](PLANE_EXCEPTIONAL_DOUBLE_PENCILS.md#what-is-left)
one would still have to treat several omitted primes in (27) and
the two-group case of (26).
