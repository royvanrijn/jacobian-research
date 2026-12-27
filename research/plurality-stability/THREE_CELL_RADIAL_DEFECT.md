# Radial concentration of a three-cell defect across the middle interval

Let \(T\) be any centered regular tripod in the plane and \(A\)
an ordinary balanced measurable three-cell partition. Use physical
radius \(R=|X|\), \(d\nu=R e^{-R^2/2}dR\) and Gaussian agreement
\(S_r\). Throughout
\[
             .9335\le r<1,\qquad h=\sqrt{1-r^2}.
\]
Write \(w(R)=\Pr(A(X)\ne T(X)\mid R)\). These are actual label
disagreements, including angular misalignment. Define
\[
 L=\max\{.75h,\ .07\sqrt h,\ .00004\},\quad
 m=\int_0^L w\,d\nu,\qquad H=\int_L^\infty e^{R^2/4}w\,d\nu.
\]
Then \(S_r(A)<S_r(T)\) for every nonnull change satisfying
\[
 H\le
 \begin{cases}
 .005m,& L=.75h,\\
 .00002\big(h/(L+.326h)\big)^3m,& L>.75h .
 \end{cases}                                                \tag{1}
\]
In particular arbitrary balanced changes confined to the disk of
radius \(L\) strictly lose. No localization of an interface or of
a triple tie is assumed. The hypothesis on the **location of the
disagreement** is substantial. RDC2 gives an alternative test
that permits changes on sparse rings anywhere.

## RDC1. Linear price for arbitrary angular changes

Identify labels with basis vectors, write \(f=1_A-1_T\) in
vector notation, and let \(P_r\) be Gaussian conditional expectation
at correlation \(r\). The deficit is
\[
 -2\langle f,P_r1_T\rangle-\langle f,P_rf\rangle
\]
with Gaussian inner products. We claim the first term is at least
\[
 .30\,N,\qquad N=\int \min(R/h,1) w(R)^2\,d\nu.              \tag{2}
\]
At a transfer from \(i\) to \(j\), take coordinates normal to the
separating line into \(i\) and tangential along their common ray.
Let \(u,v\) be the coordinates of \(rx/h\). Then \(u\ge0\),
\(v\ge-u/\sqrt3\). Reflecting the two sectors gives their score
difference
\[
 \int_0^\infty [\phi(z-u)-\phi(z+u)]\Phi(v+z/\sqrt3)\,dz ,
\]
where \(\phi,\Phi\) are the standard normal density and distribution.
It is at least \(\Phi(u)-1/2\). Indeed replace \(v\) by its lower
bound, subtract \(1/2\) inside the last factor and pair \(u-t,u+t\)
for \(0<t<u\). The bracket at \(u+t\) is larger and the two
centered factors are opposite. The remainder is nonnegative.

If \(\theta\) is angular distance to the nearest ray, the normal
distance to the line of the transfer is at least \(R\sin\theta\).
By concavity on the positive half-line the score is at least
\(.34\min(u,1)\ge .34r\min(R/h,1)\sin\theta\).
At fixed radius \(\theta\) is uniform on \([0,\pi/3]\).
The smallest integral of its sine on a fraction \(w\) occurs on
the initial segment, giving
\[
 (3/\pi)(1-\cos(\pi w/3))\ge (3/(2\pi))w^2
\]
by concavity of sine on the half-angle interval. This proves (2).
It uses no balance.

## RDC2. Subtract the origin using balance

Write
\[
 k(R)^2=e^{rR^2/(1+r)}+1-2e^{-r^2R^2/(2h^2)} .
\]
Then for every balanced partition
\[
 S_r(T)-S_r(A)\ \ge\ .30N-\frac2{h^2}
                   \left(\int k(R)w(R)\,d\nu\right)^2 .       \tag{3}
\]
Indeed the kernel of \(h^2P_r\) relative to Gaussian measure is
\[
 K(x,y)=\exp\left(
 \frac{2r x\cdot y-r^2(|x|^2+|y|^2)}{2h^2}\right).
\]
It is positive semidefinite by the exponential series after
factoring the endpoint weights. Replace it by
\(K(x,y)-K(x,0)-K(0,y)+K(0,0)\), which leaves the quadratic
form unchanged by balance. This is the Gram kernel of differences
from the origin, with diagonal \(k^2\). Apply Cauchy–Schwarz to
the kernel entries and use \(|f|=\sqrt2\) on the defect.
Absolute integrability follows from \(k(R)\le2e^{R^2/4}\).

For example, if the disagreement is supported on radii \(E\),
a sufficient condition for strict loss of any nonnull change is
\[
       \int_E\frac{k(R)^2}{\min(R/h,1)}\,d\nu < .15h^2         \tag{4}
\]
by Cauchy–Schwarz. This is a shared budget for any number of rings.

For \(L=.75h\) we have
\(k(R)^2e^{-R^2/2}\le r R^2/h^2\). Indeed use
\(1-e^{-x}\le x\) for the term \(2(1-e^{-r^2R^2/(2h^2)})\)
and \(e^x-1\le xe^x\) on the other increment, with
\(r^2+h^2 r/(1+r)=r\).
Thus the integral in (4) up to \(L\) is at most \(L^3/(3h)=9h^2/64\).
Also \(m\le\sqrt{hL N}\) by Cauchy–Schwarz. Hence under (1)
\[
 \int k w\,d\nu\le \tfrac38 h\sqrt N+2H
       \le (.375+.01\sqrt{.75})h\sqrt N .
\]
Substitution in (3) proves the first case.

## RDC3. A signed estimate for nested truncations

Here take \(L=.07\sqrt h\ge .75h\). Put \(U=A\) on the disk
of radius \(L\), \(U=T\) elsewhere, and let \(M\) be the ordinary
area of this change. We prove without balance of \(U\) that
\[
 S_r(T)-S_r(U)\ge
 \frac{.00002}{2\pi}\frac{h M^2}{(L+.326h)^3}.                \tag{5}
\]
Use the [nested disk comparison QJA3](THREE_CELL_JUNCTION_AREA.md#qja3-pricing-every-concentric-truncation)
with \(\sigma=h/\sqrt r,\ C=1/(2\pi r),\ \lambda=1/(1+r)\),
\(W(x)=e^{-\lambda|x|^2}\). In joint Lebesgue density the kernel
is \(C g_\sigma(y-x)\sqrt{W(x)W(y)}\).
Integrate the ordered Euclidean deficit for the truncation at
radius \(a\) against \(2\lambda a e^{-\lambda a^2}\,da\).
Write this integral as \(B-Q\), with \(B\) the positive linear
score cost and \(Q\) the quadratic pairing. Relative to the
Euclidean expansion, the linear weight is \(W(x)\) and the
quadratic weight is \(\min(W(x),W(y))\). By
[QJA2 (1)](THREE_CELL_JUNCTION_AREA.md) on truncations \(a\ge L\)
and nonnegativity on the rest,
\[
 B-Q\ge e^{-\lambda L^2}\frac{.00008\,\sigma M^2}
                                   {(L+.325\sigma)^3}.
\]
For context, at unit scale and radius \(D\ge1\), QJA2 improves the
earlier [QJ6 area coefficient](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#polynomial-coercivity-by-neighboring-fibers)
by a factor of at least \(640/1.325^3>275\).

The actual Gaussian linear cost divided by \(C\) is at least
\(r^3B\). To see this, the score difference for a pair of cones
at unit noise and mean \(z\) scales under \(z\mapsto az\),
\(0<a\le1\), by a factor at least \(a^4\) when the starting
point is in the winning cone. Reflect the losing cone onto the
winner. After scaling the integration variable by \(a\), each
density difference has the form
\(e^{-a^2 b}-e^{-a^2 c}\) for \(0\le b\le c\), up to a common
normalization. This is at least \(a^2(e^{-b}-e^{-c})\) by
integration, with another \(a^2\) from the Jacobian. Here the
Euclidean mean is \(x/\sigma\) and the actual mean \(rx/h\),
so \(a=\sqrt r\). The first marginal density divided by \(C\)
is \(r e^{-|x|^2/2}\ge r W(x)\).

Only the quadratic term needs an absolute error. On two changed
endpoints, with \(t=|y-x|\),
\[
 0\le\sqrt{W(x)W(y)}-r^3\min(W(x),W(y))
       \le 1-r^3+\lambda L t .
\]
This follows from the unit Lipschitz bound for the negative
exponential on nonnegative arguments. The error divided by \(C\)
is at most
\[
 \frac{1-r^3+\lambda L\sigma e^{-1/2}}{\pi\sigma^2} M^2
\]
by the maxima of \(g_\sigma\) and \(t g_\sigma\), and the bound
two on the inner product of changes. In units
\(\sigma M^2/(L+.325\sigma)^3\), writing \(x=\sqrt h\le .07/.75\),
the coefficient left after this subtraction is at least
\[
 .999\cdot .00008-
      (1.51x+.31\cdot .07)(.07+.326x)^3/\pi>.00002 .
\]
Use \(1-r^3\le1.51h^2,\ r>.9999\). This proves (5).
Keeping the linear score sign has removed the term proportional
to \(M\) from the error in QJA3.

## RDC4. Fixed radius and exterior changes

When the maximum is \(.00004\), (5) follows from the
[matched tangential comparison (1)](THREE_CELL_MATCHED_TANGENTIAL_WEIGHTS.md#unit-kernel-comparison).
Indeed \(h<10^{-6}\). Put \(e=\sqrt{2(1-r)}\) and use
unit noise coordinates \(x=X/e\). The joint density in the
original coordinates is
\[
 [\pi(1+r)]^{-1}g_e(Y-X)e^{-|(X+Y)/2|^2/(1+r)} .
\]
The midpoint weight in unit coordinates has exponent
\(\eta=e^2/(1+r)\) and
\(\eta\max(1,L/e)^2\le10^{-9}\).
The weighted cut is at least .35 times the unweighted one.
Apply QJA2 to the latter and return to physical coordinates.
Now \(h\le e,\ .325e\le.326h\) and \(.35\cdot.00008>.00002\),
as needed.

In both small-noise cases \(M\ge2\pi m\).
Adding the exterior changes to \(U\) has nonnegative linear
cost relative to \(T\) by RDC1. In the quadratic expansion use
\(K(x,y)\le e^{(|x|^2+|y|^2)/4}\) from RDC2. The two ordered
cross terms and the exterior self-pairing together cost at most
\[
            h^{-2}(4.1mH+2H^2)
\]
since \(L\le.007\). This is strictly less than the lower bound
in (5) by (1) when \(m>0\). If \(m=0\), (1) forces a null change.

## Scope and replay

Run [the directed checks](check_three_cell_radial_defect.py)
with python-flint and assertions enabled for the numerical
inequalities. The concentration in (1) gives a sufficient exclusion
test for a hypothetical competitor relative to every tripod
orientation and labeling. It does not show that some orientation
satisfies the test. Changes distributed along the arms over
macroscopic radii remain outside the proof.
