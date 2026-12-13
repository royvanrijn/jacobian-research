# Escape of the three sectors at a small-noise Gaussian maximizer

Let \(A\) be an actual balanced planar Gaussian three-cell maximizer
at \(r=\cos\theta>0\), \(0<\theta<\pi/2\), and set
\(h=\sin\theta,\ e=2\sin(\theta/2)\). Write \(T\) for the regular
simplex, \(N_A(t)=1-S_{\cos t}(A)\) and
\(W_A=2N_A(\theta)-N_A(2\theta)\). For a regular simplex frame
let \(c_i\) be its sector bisectors divided by \(\sqrt3\), and put
\[
 d_i(x)=\max_j(c_j-c_i)\cdot x,\qquad
 L_1=\int d_{A(x)}(x)\,d\gamma_2(x).
\]
The following statements concern adjusted winners, including ties.

* **SE1.** At \(h\le .008\), every winning label occupies area at
  least \(.002 b^2\) in each ball of radius \(4e\le b\le .055\)
  centered at its winning point in \(B_{3.61}\). At \(e\le10^{-8}\)
  and \(b\ge10^5e\) the coefficient improves to .08, and to .22
  for centers in \(B_{.6}\) and \(b\le .01\).
* **SE2.** Suppose \(W_A\le W_T,\ h\le .008\). If \(L_1\le
  1.5\cdot10^{-9}\) in some frame, there is exactly one adjusted
  triple tie in the plane. It lies in \(B_{.14}\), is regular,
  and has three proper arms of distinct fixed tags. Additional
  binary components are allowed. The same holds for
  \(e\le10^{-8}\) and \(L_1\le4.21\cdot10^{-8}\).
  In particular it holds automatically for \(\theta\le10^{-13}\)
  under the two-step assumption.
* **SE3.** If \(\theta\le10^{-16}\), \(W_A\le W_T\) and
  \(S'_r(A)\le S'_r(T)\) with the partition held fixed, \(A\)
  is the simplex up to symmetries and null sets. Hence a nonsimplex
  [minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
  must satisfy \(10^{-16}<\theta<\arccos(.90264)\).

In particular SE2 excludes a [trapped incident sector TVP1](THREE_CELL_TRIVALENT_PASSAGES.md)
without assuming a central tie or any passage geometry. At
\(h\le .008\) a trapped sector under the two-step assumption
requires \(L_1>1.5\cdot10^{-9}\) in **every** frame, hence first
Hermite weight below \(9/(8\pi)-10^{-10}\) by the polar estimate
in [RR7](THREE_CELL_RANK_ROUNDING.md#linear-regret-at-the-original-maximizer).
This last test is necessary for trapping, not for all failures.

[Translation degree TD6–TD7](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md)
gives occurrences of every label arbitrarily far out. A priori
these occurrences could be distributed among different components.
Instead we produce three whole directions of pure balls, then
use the internal cut on all material of the wrong label beyond
each pair of directions. The missing ingredient for the larger
range is a lower area bound at a physical scale, where a stray
winner would consume too much linear regret.

## A density estimate from radial cuts

Center at a winning point \(x_0\) of label \(i\). Use coordinates
\(x_0+ex\), the label set \(U\) in these coordinates,
\(E_s=U\cap B_s,\ V(s)=|E_s|\) in ordinary area. Fix \(R=b/e\).
In the normalization of [FA2](THREE_CELL_WORST_RATIO_ARMS.md#a-density-estimate-with-physical-radius)
the joint density, divided after change of variables by
\(e^2\phi_{2,a}(x_0)\), is
\[
 K(x,x+z)=\phi_2(z)
 \frac{\phi_{2,a}(x_0+e(x+z/2))}{\phi_{2,a}(x_0)},\qquad
 a^2=1-e^2/4 ,
\]
where \(\phi_{2,a}\) has coordinate standard deviation \(a\)
and \(\phi_2=\phi_{2,1}\). For \(|x|\le R\) bound the ratio
below by \(l\) when \(|z|\le5\), and above by
\(u\exp(q|z|)\) everywhere. The marginal density ratio
\(\phi_2(x_0+ex)/\phi_{2,a}(x_0)\) is at most \(u\).

| \(|x_0|\) at most | \(b\) at most | \(e\) at most | \(l\) | \(u\) | \(q\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3.61 | .055 | .00801 | .75 | 1.23 | .015 |
| 3.61 | .055 | \(10^{-8}\) | .81 | 1.23 | .0001 |
| .6 | .01 | \(10^{-8}\) | .99 | 1.01 | .0001 |

Indeed the log ratio is
\(-[x_0\cdot w+|w|^2/2]/a^2\) for \(w=e(x+z/2)\).
For the marginal the additional positive exponent is at most
\(e^2|x_0|^2/(8a^2)\). By [JA3](THREE_CELL_JUNCTION_ARCLENGTH.md#the-initial-cost-at-a-junction)
the conditional mass at \(x_0\) exceeds .331. In noise coordinates
its Gaussian center has norm \(e|x_0|/2<1\) and deviation \(a\),
so \(V(4)>1\) by the planar tail and density maximum.

Let \(C(s)=\int_{E_s\times(U\setminus B_s)}K\). The exact
[internal cut ILC2](THREE_CELL_INTERNAL_CUT.md#use-the-two-binary-endpoints-to-price-finite-changes)
and [disk rearrangement DP1](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md#dp1-a-weighted-cut-lower-bound-at-every-volume)
give for \(4\le s\le R\)
\[
 3C(s)\ge l\,D\sqrt{V(s)}-.6eu V(s),\qquad
 D=\begin{cases}.84& V(s)<100,\\1.36& V(s)\ge100.\end{cases} \tag{1}
\]
Indeed \(3(N_A(\theta)-F_r(1/3))\le .6e\) by the ray and
halfspace bounds of ILC3. Here \(F_r\) counts both orders
of binary disagreement. For the disk of unit area the
truncated crossing integral is at least \(1-e^{-25/2}-1/(2\pi)\).
Its ratio to the square root of area increases with area by
the overlap formula of DP1. For a disk of radius \(d\) and
area at least 100, a displacement \(t\le5\) loses at least
\(2dt-t^3/(6d)\) in overlap, using \(\sqrt{1-v}\ge1-v\).
Integrate with the Rayleigh density, bounding the omitted first
moment by \(5.2e^{-25/2}\) and using the full third moment
\(3\sqrt{\pi/2}\). This gives the second coefficient.

For any \(R'\le R\), integrate \(C(s)\) from 4 to \(R'\).
A pair contributes over length at most \((|x+z|-|x|)_+\).
Thus the integral is at most \(1.35u V(R')\), using \(|z|\).
For the last two rows integrate instead from 200 to \(R'\).
The upper bound is then **\(.411u V(R')\)**. Indeed for
\(|x|\ge100\) use concavity of the square root to bound the
positive displacement by
\[
                (z\cdot x/|x|)_+ + |z|^2/200 .
\]
Its unweighted expectation is at most \(\phi(0)+.01\), with
\(\phi\) the scalar standard normal density. For the exponential
correction use the original displacement bound \(|z|\).
For \(Z\) standard planar Gaussian,
\(\mathbb E e^{2q|Z|}\le2e^{4q^2}<3\) by completing the square
against \(|Z|^2/4\). The correction costs at most \(q\sqrt{24}\)
by Cauchy–Schwarz. For \(|x|<100\) a crossing requires
\(|z|\ge100\), giving cost below .0001 by the same moment
bound and the Rayleigh tail. The bound 1.35 uses
\(\sqrt{\pi/2}+.015\sqrt{24}\).

Since \(e\sqrt{V(s)}\le b\sqrt\pi\), on an interval starting
at \(s_0\) where the same lower coefficient \(D\) applies,
\[
 V(t)\ge k\int_{s_0}^t\sqrt{V(s)}\,ds,\qquad
 k=\frac{lD-.6ub\sqrt\pi}{3uM},\quad M=1.35\ \text{or}\ .411 . \tag{2}
\]
Consequently \(V(t)\ge[k(t-s_0)/2]^2\) by differentiating
the square root of the integral. Also \(V(t)\ge k(t-s_0)\).
For row one use \(s_0=4,\ D=.84,\ k>.10\). Through 20
use \(V\ge1\), from 20 to 40 use the linear bound, then
the quadratic bound. For rows two and three start at 200
with .84. The linear bound gives \(V(5000)>100\) when
\(R\ge10^5\). Restart at 5000 with \(D=1.36\). Since
\(R-5000\ge .95R\), (2) proves both improved coefficients.
This proves SE1.

## Forcing the three directions

Under either regret bound in SE2, every winner \(i\) at \(x\)
satisfies
\[
 d_i(x)<.08\ (|x|\le2),\qquad d_i(x)<.39\ (|x|\le3),\qquad
 d_i(x)<1.44\ (|x|\le3.61).                                  \tag{3}
\]
Indeed at depth at least \(d\) and radius at most \(R_0\),
SE1 with \(b=.055\) and coefficient \(c\) gives
\[
 L_1\ge c b^2(d-b)e^{-(R_0+b)^2/2}/(2\pi)
\]
by the unit Lipschitz bound. These three tests exceed the
corresponding budgets with \(c=.002,.08\). For the automatic
case [RR7](THREE_CELL_RANK_ROUNDING.md#linear-regret-at-the-original-maximizer)
gives \(L_1\le421000\theta\).

For every unit vector within .01 radians of a sector bisector,
the balls of radius 1.6 centered at distances \(2\le s\le2/r\)
on this ray are pure in that sector's label. Through radius
2 the distance from both sector walls exceeds
\(2(\sqrt3/2-.01)-1.6>.08\). At physical radius \(t\ge2\)
the point lies within distance 1.601 of the center at 2.
Its angular displacement from the bisector is at most
\[
       .01+\arccos\big((t^2+4-1.601^2)/(4t)\big).
\]
The bound decreases, so the distance to the walls exceeds .39
from radius 2 and 1.44 from radius 3. All points lie in
\(B_{3.61}\). Apply (3).

Use the [AS1 ball propagation](THREE_CELL_AXIS_SEPARATION.md#pure-balls-on-three-directions).
The price span is below \(.30h\) by [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region).
The lower bound in AS (2) exceeds \(1/2+.18h\) through
\(h=.008\). Thus each pure ball propagates to a pure ball
with center divided by \(r\), covering all distances \(s\ge2\).

In the wedge between any two successive bisectors, the opposite
label has depth at least \(\sqrt3|x|/2\), so is absent from
radius .13 through 3.61 by (3). Take **all** material \(C\)
of that label in the wedge past radius 2. Its mass \(m\le
e^{-2}<1/6\). For almost every \(x\in C\), the distance
from \(rx\) to the rest of that label is at least one.
Indeed \(|x|>3.61\), and each boundary ray is at distance
at least 1.6 from \(x\) by the pure balls when the projection
is past 2, or by the radial bound otherwise. Hence for positive
\(m\), [ILC1](THREE_CELL_INTERNAL_CUT.md) and the mean-zero
Hermite bound would give
\[
 me^{-1/(2h^2)}>\frac{(1-r)m(1-m)}{54},
\]
impossible by \(e^{-1/(2h^2)}\le8h^4\). Thus the wedge
omission continues indefinitely. This step needs no separation
between components of \(C\).

For [RT2](THREE_CELL_RECEIVER_TRANSFER.md#results) at \(|x|\ge.14\)
the ball of radius \(3h\) about \(rx\) lacks the opposite label
of the wedge of \(x\). Through physical radius 3.61 use the
depth lower bound \(\sqrt3 r|x|/2-3h\) on this ball, comparing
to the appropriate row of (3) using \(r|x|\ge |y|-3h\) for
a ball point \(y\). Beyond that radius the angle change is
below .01, so the wedge omission and pure directions apply.
The missing probability is below .283 at both prescribed widths.
For the common-label shell use \(L=1.6h/(1-r)\) and \(B=1000L\)
as in AS1. The angular change through \(L\) then \(3h\) is
below .01. RT2 gives SE2.

## Absorbing the larger displacement

We detail the changes to [AS2](THREE_CELL_AXIS_SEPARATION.md#estimates-on-the-three-arms)
for \(\theta\le10^{-16}\). In the RR7 frame \(L_1\le4.21\cdot
10^{-11}\). For every winning point in \(B_{.51}\),
\(d_i(x)<.0017\). Otherwise integrate the .22 area bound
of SE1 over radii \(10^{-9}\le b\le .0017\), using
\(d_i(y)\ge(.0017-|x-y|)_+\) on the ball. This gives
\[
 L_1\ge .22\,e^{-.512^2/2}(.0017^3-10^{-27})/(6\pi),
\]
a contradiction. The SE2 junction \(p\) thus satisfies
\(P=|p|<.002\). Assume \(P>2\cdot10^{-13}\), since
[UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md) covers the rest.

Use the proper arms \(p+u_i(s)\) from SE2, physical arclength
\(s\), and the UA1 notation
\[
 t_i=|u_i|,\quad D_i=s^2-t_i^2,\quad G_i=\int_0^\infty\phi D_i,
 \quad G=\sum_iG_i,\quad S=\sum_i u_i,\quad I=\int_0^\infty\phi S .
\]
Let \(H\) be the exponential remainder on the three arms,
\(E\) the extra surface interactions and \(\Delta\) the scaled
surface difference of UA1. By [OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#an-unoriented-surface-bound-from-stability)
and AS (3),
\[
 0\ge\Delta\ge .119G+H+E-.252P^2-.34P\int\phi|S| .
\]
Using \(|S|\le3s\) gives \(G<.007\). The directions
\(v_i=u_i(.5)/t_i(.5)\) are within .008 radians of their
reference rays \(\omega_i\), since \(t_i(.5)\ge.5-3G\)
and the physical point lies within .0017 of its pair line
on the positive ray side by the two winning depths. The
bounds of AS (4) still give \(\int\phi|u_i-sv_i|\le
1.4\sqrt{G_i}\) at this initial \(G\). Reinserting
\(2.5\sqrt G+.0096\) for the integral of \(|S|\) yields
\[
                  G<.0004,\qquad H+E<.000042 .                \tag{4}
\]

### Returns and signed widths

For \(t_i(s)\le10,\ |s'-s|\le h\) the lower bound AS (6)
still holds with .59. If \(s\ge .5\) visits \(t_i(s)\le .2\),
use advances \(z\in[.25,.5]\) and both neighbors within \(h\)
of \(s+z\). The diagonal log ratio is at least
\[
 \big((.5+z-h)^2-(.2+z+P+h)^2\big)/2>.17
\]
by the same-arm chord estimate. The remainder fraction exceeds
.012. The coefficient two, both neighbors and the quarter unit
of advances give \(H_i\ge .59e^{-.7^2/2}(.012)/(2\pi)^2\),
contradicting (4). At \(D_i\ge4,\ t_i\le10\) the log ratio
exceeds 1.97 and the fraction exceeds .58. Thus AS (7)
still holds with \(12H_i\).

For the assignment by the three arms alone, AS (8) holds with
\(265E+e^{-50}\). Use the same binary short fills and long
crossings, with translated density ratio at most 1.025 on the
needed disk. For translated radii from .2 to 10 the angular
strips about \(\omega_i\) of half-width \(\pi/3-.004\)
still contain their respective crossings. Indeed at physical
radius through 2 the angular margin of pure labels about
the axes is at least .04 from radius .19 by (3), and centering
at \(p\) loses less than .011 radians. Above physical radius
2 the .01 pure margins suffice since the loss is below .002.
There the wedge omission fixes the pair tag. Below translated
radius .2 down to \(100G\), use the no-return estimate and
AS (4) as in AS2.

Rotate the frame to \(\tau_1=v_1\), let \(b_i\) be the signed
angles from \(\tau_i\) to \(v_i\), and set
\(K_i=\phi(0)b_i+\int\phi Jv_i\cdot u_i\) with \(J\) a
quarter turn. Then \(|b_i|\le .016\). The signed-width proof
of [AS (9)](THREE_CELL_AXIS_SEPARATION.md#extra-interfaces-and-signed-widths)
gives
\[
 |K_{i+1}-K_i-\tfrac{\sqrt3}2(\tau_i+\tau_{i+1})\cdot p|
 \le D=45G+132H+670E+.013P .                                  \tag{5}
\]
Here the density change, sine and radial speed errors still
sum to \(37.6G+132H\). The omitted inner terms cost at most
\((.4\cdot103^2+5000/\phi(0))G^2\). The extra mass term
uses \(265/\phi(0)<670\). For translation the mismatch is
at most \(4\sqrt{L_1}\) by the three-line bound. Hence each
centroid error in the original frame is at most
\(24\sqrt{L_1}+(6+1/6)e^{-18}<.00016\) by splitting at 6.
After normalizing, the centroid, Taylor, rotation and tail
errors divided by \(P\) total at most
\[
 (.00016+P)/\phi(0)+.008\sqrt3/2+8e^{-50}/(2\cdot10^{-13})<.013.
\]

### Use cancellation before estimating the diagonal

As in [AS (10)–(12)](THREE_CELL_AXIS_SEPARATION.md#cancellation-and-the-strict-remainder),
the range of \(K_i+J\tau_i\cdot p/2\) is at most \(D\).
The longitudinal error costs \(10G\), rotation of the transverse
terms costs \(.016(2.5\sqrt G)\) and the second-order rotation
error costs at most \(.016(2.8\sqrt G+.87P+D)\). Thus
\[
 |I+3p/4|\le56G+135H+685E+.028P+.085\sqrt G .
\]
Insert this into the marginal estimate AS (11), whose width
correction is at most \(.32Ph^2\). Bound
\(.32(.085)P\sqrt G\le.04G+.005P^2\). We obtain
\[
                 0\ge\Delta\ge .043G+.91H+.56E-.014P^2.         \tag{6}
\]
In particular \(G<P^2\). Use this stronger estimate in the
diagonal argument following AS (12). For every arm,
\[
 \int\phi(s)(1+s)|u_i(s)-s\tau_i|\,ds
 \le (.4+\sqrt{10})P+(6P^2+.016)(\phi(0)+.5)<.022.
\]
With \(a_i=(-p\cdot\tau_i)_+\), the positive diagonal term
is at least \(a_i^2/(4\pi)\), and its debit is at most
\(P^2(2P+4\cdot .022)/(\pi(1+r)^2)<.0074P^2\).
Consequently \(.91H\ge .91(1/(8\pi)-3\cdot .0074)P^2
>.014P^2\), contradicting (6). This proves SE3.

The [directed scalar checker](check_three_cell_sector_escape.py)
uses Python with python-flint and assertions enabled. It verifies
the constants in the density comparison, the three escape
directions, the return charges and the signed estimates.
The argument uses RR7 for actual maximizers with the two-step
bound and RR8 only for the final witness consequence. Neither
the two-step nor derivative comparison is automatic at a
prescribed correlation. The unrestricted interval is unchanged.
