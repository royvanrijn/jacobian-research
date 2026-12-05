# An even-OU width basin with localized pressure

Fix \(9/10\le r<1\), put \(d=1-r^2\), and use
\(t=|X|^2/2\), \(d\nu(t)=e^{-t}dt\). For any balanced
planar three-cell partition \(A\), let
\(z(t)=p(t)-(1,1,1)/3\) denote the circular width defect.
Assume every width is at least \(3/10\) almost everywhere.
Write \(D=|z(t)-z(s)|\),
\(W=d^{-1}e^{-r^2(t+s)/d}\), \(a=2r\sqrt{ts}/d\), and set
\[
 \begin{split}
 J&=\int \sqrt t\,|z(t)|^2\,d\nu(t),\\
 J_{\rm loc}&=\int \sqrt t\,e^{-t/d}|z(t)|^2\,dt,\\
 N(u)&=\int_0^1 2(1-v)\exp(-\pi^2u v^2/2)\,dv,\\
 H(u)&=\frac{1-N(u)}4+\frac{1-e^{-2\pi^2\,10^{12}u}}{12},\\
 E_{\rm nl}&=\iint W e^a D^2 H(aD^2)\,d\nu(t)d\nu(s).
 \end{split}
\]
If
\[
                J_{\rm loc}\le dJ/4,\qquad
                E_{\rm nl}\le \sqrt d\,J/8,                  \tag{LW1}
\]
then
\[
                    S_r(T)-S_r(A)\ge \sqrt d\,J/5.          \tag{LW2}
\]
Equality of the stabilities requires a regular simplex.
The widths may have fixed nonvanishing amplitudes as \(r\)
tends to one. The second condition retains the exact saturating
scale of the Taylor debit, and its penalty on the high-increment
pair region is at most \(e^aD^2/3\) before radial weighting.

## Relative comparison

In the width-sum Taylor factor the arguments lie between
\(3/5\) and \(4/5\), including the reference value \(2/3\).
Thus the positive factor is at most \(e^{-3a/10}\),
using \(\cos(3\pi/5)<-3/10\).
For a width difference \(v_i=|z_i(t)-z_i(s)|\), the exact
negative factor \(M_{v_i}(a)\) is at least \(e^aN(aD^2)\).
This follows from \(\cos u\ge1-u^2/2\) and \(v_i\le D\).
In particular \(N(aD^2)\) keeps the inverse-square-root decay
for arbitrarily large scaled increments.

For the angular compatibility debit, take
\(c_*=7/25\), \(\beta=\cos(2\pi c_*)<-1/8\).
The [scale-uniform sharp cap comparison](THREE_CELL_SCALE_UNIFORM_CAP_COMPATIBILITY.md)
and its layer-cake representation give the lower bound
\[
     \frac{D^2}{12}
           \left[e^{a-2\pi^2\,10^{12}aD^2}-e^{\beta a}\right]_+ .
\]
Indeed if \(10^6\max_i v_i\le c_*\), use caps from that
radius to \(c_*\) and lower-bound the cosine at the lower
radius by its quadratic Taylor polynomial. Otherwise
\(10^6 D>c_*\), and the displayed positive part is zero
because \(1-2\pi^2c_*^2\le\beta\).
All unused cap deficits are nonnegative.
The bound \(\beta<-1/8\) follows from
\(-\beta=\sin(3\pi/50)\) and
\(\sin u\ge u-u^3/6\) in this range.

Drop the positive-part operation for the comparison to
the baseline quadratic form. The exact Taylor and angular
debits together are then at least
\[
       D^2\left(\frac{e^a}{3}-\frac{e^{\beta a}}{12}\right)
                 - e^a D^2 H(aD^2).
\]
The baseline to be compared has positive Taylor factor
\(e^{-a/2}\) and difference debit
\(D^2(e^a/3-e^{-a/2}/12)\). It is exactly the compatible
quadratic form \(Q\) of [(LO3)–(LO4)](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md#an-analytic-comparison-for-all-consecutive-arc-directions).
Ordinary balance gives the zero mean required for its
even Ornstein–Uhlenbeck gap. By (LO4)
\[
 Q(z)\le-\frac{4\sqrt\pi}{3}
     \left(\frac34-\frac1{1+r}\right)\sqrt d\,J
       \le-\frac12\sqrt d\,J.
\]
The lower bound on the positive gap coefficient follows
from \(r\ge9/10\) and \(17\sqrt\pi/57>1/2\).

The two differences of positive exponentials cost at most
\((a/5)|z(t)+z(s)|^2/4\) and
\((3a/8)D^2/12\), respectively, times \(W\). This follows
by integrating the derivative with respect to the exponent
coefficient, since the coefficients all lie between \(-1/2\)
and zero. The radial row is exactly
\[
             \int W a\,d\nu(s)=
   \frac{r\sqrt\pi}{\sqrt d}\sqrt t\,e^{-r^2t/d}.
\]
It follows from \(|z(t)\pm z(s)|^2\le2(|z(t)|^2+|z(s)|^2)\)
that the sum of those two errors is at most
\((13/20)J_{\rm loc}/\sqrt d\). Here the Gaussian weight in
\(d\nu(t)\) combines with \(e^{-r^2t/d}\) to give \(e^{-t/d}\).
Thus
\[
 S_r(A)-S_r(T)
 \le -\frac12\sqrt d\,J+\frac{13J_{\rm loc}}{20\sqrt d}
                                      +E_{\rm nl}.
\]
Substitute (LW1); the surviving coefficient is at least
\(17/80>1/5\). If \(J=0\), use the [equal-width
equality argument](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#the-comparison-under-equal-circular-masses).

## Sufficient entries

An easier, stronger second condition uses the quartic integral
\(E_4=\iint W a e^a D^4\,d\nu(t)d\nu(s)\).
The inequality \(1-e^{-v}\le v\) and the elementary weighted
moment \(\int_0^1 2(1-v)v^2\,dv=1/6\) give
\(H(u)\le 2\cdot10^{12}u\). Therefore
\(E_4\le 10^{-12}\sqrt d\,J/16\) suffices in (LW1).
The actual condition with \(H\le1/3\) can be substantially
less restrictive on rare large increments.

Here is an explicit uniform-amplitude class. Set
\(M=\operatorname*{ess\,sup}|z|\), and let \(L\) be a
Lipschitz constant of \(x\mapsto z(x^2)\) on the physical
half-line \(x\ge0\). Then
\[
       J_{\rm loc}\le(\sqrt\pi/2)d^{3/2}M^2,\qquad
       E_4\le2000 L^4\sqrt d.                               \tag{LW3}
\]
The first bound is immediate by integrating the row.
For the second, in \(x=\sqrt t,y=\sqrt s\) use the
radial density
\[
  W a e^a\,d\nu(t)d\nu(s)
   =\frac{8r}{d^2}x^2y^2e^{-x^2-(y-rx)^2/d}\,dx\,dy.
\]
Substitute \(y=rx+\sqrt d\,u\) and extend the nonnegative
integral to all real \(u\). Since \(d\le1\) and \(1-r\le d\),
\[
 y^2|x-y|^4\le16d^2(x^2+u^2)(x^4+u^4).
\]
Together with \(D\le L|x-y|\), this bounds \(E_4\) by
\(128L^4\sqrt d\) times the integral of
\(x^2 e^{-x^2-u^2}(x^2+u^2)(x^4+u^4)\) over the half-plane
\(x\ge0\). Its value is \(9\pi/2\) by the Gaussian moments,
giving (LW3). In particular
\[
           \sqrt d\le \frac{J}{2\sqrt\pi M^2},
           \qquad L^4\le 10^{-17}J                           \tag{LW4}
\]
suffice for (LW1) when \(J>0\). For any fixed nonzero balanced
bounded Lipschitz width shape, the second inequality and the
width floor hold at every sufficiently small fixed amplitude.
The first inequality then holds on a full high-rate interval
whose endpoint is independent of that amplitude.

The basin also admits profiles whose physical Lipschitz constant
diverges with the rate. For example take the balanced
[logarithmic widths](THREE_CELL_FIXED_WIDTH_CURVATURE_NEAR_ONE_OBSTRUCTION.md)
with fixed amplitude \(0<\epsilon\le1/100\):
\(z(t)=\epsilon\,\xi(f_d(t)-\int f_d\,d\nu)\), where \(\xi\)
is a centered unit vector and \(f_d\) is the function
\(\log(1/t)/\log(1/d)\) clipped to \([0,1]\).
Write \(B=\log(1/d)\). For \(d<1/4\), the width energy obeys
\(J\ge\epsilon^2/(100B^2)\), using the two radial intervals
\([1/4,1/2]\), \([1,2]\). Their \(\sqrt t\,d\nu\) masses are
at least \(1/16,1/8\), and their values of \(f_d\) differ
by at least \(\log(2)/B\). The minimum over any common
constant follows by completing the two weighted squares.
The first estimate in (LW3) still holds with \(M=\epsilon\).
In physical radii \(x,y>0\), clipping and
\(\sqrt{xy}|\log(x/y)|\le |x-y|\) give
\(xyD^2\le4\epsilon^2 |x-y|^2/B^2\) and
\(aD^2\le8\epsilon^2 |x-y|^2/(dB^2)\).
Since
\[
 (x-y)^2/d+2xy/(1+r)\ge(x-y)^2/(2d)+(x^2+y^2)/2,
\]
it follows that \(E_4\le384\pi\epsilon^4\sqrt d/B^4\):
multiply the two pair bounds by \(4/d\), integrate
\(|x-y|^4e^{-(x-y)^2/(2d)}\) over the line in \(y\),
and retain \(e^{-x^2/2}\) on \(x\ge0\).
Thus both \(J_{\rm loc}/(dJ)\) and \(E_4/(\sqrt d\,J)\)
tend to zero on this family. The adaptive comparison
covers the widths which obstruct fixed-cap freezing.

The conditions (LW1) and (LW4) are sufficient tests for
actual partitions, with no angular-shape hypothesis.
Global maximizer entry and an improved unconditional endpoint
remain open.
