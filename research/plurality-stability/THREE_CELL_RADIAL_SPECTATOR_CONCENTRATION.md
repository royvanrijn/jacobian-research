# Radial concentration excludes a nearly radial cell through .975

Let \(p_i(t)\) be the circular widths of a balanced three-cell planar
Gaussian partition, with \(t=|x|^2/2\) distributed as
\(d\nu(t)=e^{-t}dt\). For any label \(i\), put
\[
  M_i=\int p_i(t)(1-p_i(t))\,d\nu(t).
\]
Throughout the first band below, \(M_i\le7/2000\) for any one label
implies a simplex stability deficit greater than \(1/2500\).
The second band has the same deficit when \(M_i\le1/500\).
\[
  [223/250,19/20]\quad\text{and}\quad[19/20,39/40].
\tag{SC1}
\]
The bounds apply even to independently aligned arcs of the prescribed
widths. In particular every balanced planar partition with a radial
label is strictly suboptimal throughout \([.892,.975]\). Profiles in
this region can have arbitrary angular and radial geometry.

## The scalar reduction

For a measurable planar label indicator \(f\) write \(f=p+f_\perp\),
where \(p(t)=\mathbb E[f\mid |x|^2/2=t]\). The radial projection
commutes with \(T_\rho\). The squared norm of the orthogonal part is
\(\int p(1-p)\,d\nu\), so its energy is at most \(\rho M_i\).
Applying the Gaussian halfspace comparison separately to the two
other labels shows
\[
  S_\rho(A)\le 2S_\rho(H)+\langle p,T_\rho p\rangle+\rho M_i ,
\tag{SC2}
\]
where \(H\) is a halfspace of mass \(1/3\).
Every step also applies to the three individual indicators in the
aligned-arc bound. Each indicator is ordinary and has mass \(1/3\),
and this calculation does not use disjointness of those three arcs.
[Borell's Gaussian comparison](https://doi.org/10.1007/BF00532234).

## Concentration of the radial resolvent

Write \(L=t\partial_t^2+(1-t)\partial_t\) for the radial generator in
\(L^2(\nu)\), with Markov semigroup induced by the two-dimensional
Ornstein–Uhlenbeck semigroup. Its quadratic form has density \(t\)
relative to \(\nu\). The restriction of \(T_\rho\) to radial functions
is \(e^{\sigma L}\) for \(\sigma=-2\log\rho\). For \(\tau=\sigma/k\)
and \(R_\tau=(1-\tau L)^{-1}\), spectral calculus gives
\[
 \langle p,T_\rho p\rangle
 \le \langle p,R_\tau^k p\rangle
 \le F_{R_\tau^k p}(m),\qquad
 F_g(s)=\int_0^s g^\downarrow(u)\,du,\quad m=1/3 .
\tag{SC3}
\]
The second inequality uses \(0\le p\le1\) and its mass \(m\).

The perimeter relevant for this radial form is the sum of
\(\sqrt{t}e^{-t}\) over the interior endpoints of a level set. In
survival coordinates its boundary density is \(g(u)=u\sqrt{-\log u}\).
Its isoperimetric lower profile is
\[
 I(s)=g(\min(s,1-s)).
\tag{SC4}
\]
For \(0<s<1/2\) one has \(g(s)\le g(1-s)\). Indeed the logarithmic
derivative of \(g(s)^2/g(1-s)^2\), multiplied by \(s(1-s)\), equals
\(2-(1-s)/(-\log s)-s/(-\log(1-s))>0\). The ratio equals one at the
midpoint. The function \(g\) is concave, and
\(\min(g(s),g(1-s))\) is concave, symmetric, and zero at \(0\).
Concavity gives \(I(a)+I(b)\ge I(a+b)\) when \(a+b\le1\).
An interval \((a,b)\) in survival coordinates therefore has boundary
density at least \(I(a)+I(1-b)\ge I(b-a)\). Summing over the
intervals gives the bound for a level set of arbitrary topology.

Let \(v=R_\tau w\) with \(0\le w\le1\). Concentration satisfies
\[
 F_v-\tau I^2 F_v''\le F_w,\qquad
 F_v(0)=0,\quad F_v(1)=\int w\,d\nu .
\tag{SC5}
\]
To see this, first take analytic \(w\) and thus locally analytic \(v\)
on \(0<t<\infty\). At a regular level \(z\), let
\(s(z)=\nu\{v>z\}\) and \(B_z=\{t:v(t)>z\}\). Integrating the
resolvent equation gives
\[
 F_v(s)+\tau\sum_{\partial B_z}t e^{-t}|v'(t)|
 \le F_w(s).
\]
The flux \(te^{-t}v'(t)\) tends to zero at both endpoints. Its
derivative is \((v-w)e^{-t}/\tau\), which is integrable. A nonzero
limit contradicts \(0\le v\le1\) by integration of \(v'\) at the
corresponding endpoint. One may sum the interval identities over
levels with infinitely many crossings using nonnegativity of the
boundary contributions and integrability of \(v-w\).
The coarea derivative is
\(-s'(z)=\sum_{\partial B_z} e^{-t}/|v'(t)|\) almost everywhere.
Cauchy–Schwarz bounds the sum in the last display below by
\(I(s)^2/(-s'(z))=-I(s)^2 F_v''(s)\), giving (SC5).

For nonconstant analytic \(v\) the distribution has no atoms and is
absolutely continuous on its interior range, by the local change of
variables on monotone branches. Its inverse is locally Lipschitz.
For each interior level, some finite interval crosses the level.
Over a small neighborhood of that level, a bound on \(|v'|\) and a
positive lower bound on \(e^{-t}\) on this interval give a uniform
lower bound on the distribution's decrease per unit level. This
also handles critical levels. Hence \(F_v\) has locally Lipschitz
derivative and the regular-level calculation gives an almost
everywhere inequality in \(s\). A constant \(v\) satisfies (SC5)
directly. General bounded \(p\) can be smoothed first by
\(e^{\epsilon L}\). The Gaussian kernel makes the smoothed radial
function analytic on the interior, and each resolvent preserves
interior analyticity by its ordinary differential equation.
Strong convergence of the smoothing and the \(L^1\)-Lipschitz
property of \(g\mapsto F_g\) let the iterated comparison below pass
to the original \(p\).
The coarea and concentration argument uses the same level-set
method as Alvino, Trombetti and Lions. The calculation here uses
the perimeter for the radial Gaussian form and its zero-flux
endpoints.
[Elliptic symmetrization, Section 3](https://www.numdam.org/item/AIHPC_1990__7_2_37_0/).

## Directed polynomial supersolutions

Center the concentrations at the line \(ms\). Start from
\(b_0(s)=\min(s,m)-ms\), a pointwise upper bound for
\(F_p(s)-ms\). Suppose continuous \(C^1\), piecewise cubic functions
\(b_j\) vanish at the endpoints and satisfy on every open mesh cell
\[
 b_j-\tau I^2 b_j''\ge b_{j-1}-\epsilon_j,\qquad
 \epsilon_j\ge0 .
\tag{SC6}
\]
Then the resolvent iterates obey
\[
 F_{R_\tau^j p}(s)-ms\le b_j(s)+\sum_{a=1}^j\epsilon_a .
\]
This follows from (SC5) by induction and a one-dimensional maximum
principle. On any component where the difference from the proposed
upper bound is positive, its second derivative is positive almost
everywhere. The difference is locally \(C^{1,1}\) and hence convex
there, which contradicts its nonpositive boundary values. The proof
uses only strict ellipticity on the open interval.

The checker proposes cubic Hermite splines on a rational, uniform
mesh using a tridiagonal solve. It rounds the nodal values and
shared slopes to exact dyadics, then measures each residual in
(SC6) over the whole mesh. In the cell coordinate \(u\in[0,1]\),
freeze \(\tau I^2\) at the midpoint and absorb the mesh scaling of
the second derivative exactly. The frozen residual is cubic and
its four Bernstein coefficients bound it below. Bound the
additional term in absolute value by the variation of the
diffusion coefficient from that midpoint, times the maximum
absolute second derivative of the cubic on the cell. The
coefficient is monotone on each half of \([0,1]\); its endpoint
values therefore enclose the entire variation on each cell.
These directed residual tests validate the upper comparison
independently of the accuracy of the tridiagonal proposal.

The six resolvent steps have total residual debit below \(1/8000\)
at each endpoint checked. At \(\rho=.920\) and \(.950\), respectively,
the directed radial bounds are below \(.256883\) and \(.272666\).
The available margins \(S_\rho(T)-2S_\rho(H)-S_\rho^{\rm rad}(p)\)
are greater than \(.005757\) and \(.004141\) at those rates.
The halfspace term uses the Gaussian bivariate derivative
\[
 S_\rho(H)=\frac19+\frac1{2\pi}
 \int_0^{\arcsin\rho}\exp\left(-\frac{a^2}{1+\sin u}\right)\,du,
 \qquad a=-\Phi^{-1}(1/3).
\]
The checker bounds \(a\) below by an exact rational and uses an
upper Riemann sum of the increasing integrand.

For any fixed profile the right side of (SC2) is convex in
\(\rho\) by its nonnegative Hermite series and linear last term.
The endpoint upper bounds join by chords, with a directed
curvature correction for the simplex value between mesh points.
The smallest resulting lower deficit among the eight slabs exceeds
\(.0005333\), which proves (SC1) with the stated reserve.
[Directed checker](check_three_cell_radial_spectator_concentration.py)
· [Simplex curvature and chord](THREE_CELL_D900_BINARY_ANNULUS.md).

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_radial_spectator_concentration.py
~~~
