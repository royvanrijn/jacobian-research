# Reflected curvature control through degree six

For every balanced width profile \(p\) and every anchor rate
\(s\in[489/625,4/5]\), the aligned-arc gain satisfies
\[
 \partial_u^2 X_{\rho(u)}(p)
 \ge -\left(9.963+19.16\,d_6(\rho(u))\right) B_s(p)
 \ge -10.70\,B_s(p)
 \tag{SX1}
\]
throughout \(\rho\in[489/625,4/5]\). Here
\[
 u=\frac{\rho}{\sqrt{1-\rho^2}},\qquad
 d_6(\rho)=6\rho^4(1-\rho^2)^2(8\rho^2-5)_+,
\]
and \(B_s\) is the same initial physical radial row used in the
[directed lower-interval join](THREE_CELL_PROFILE_REFLECTED_JOIN_7824.md).
The estimate permits joining verified singleton reserves across
\(\sqrt{5/8}\), where degree six first contributes adverse curvature.
The comparison below requires those singleton reserves as inputs.

## Degree six and the remaining tail

For the squared Hermite transfer coefficients \(W_m(e)\),
the adverse contribution to \(\partial_u^2Q_\rho(e)\) is
\(\sum_m d_m(\rho)W_m(e)\), with
\[
 d_m(\rho)=m\rho^{m-2}(1-\rho^2)^2
                  ((m+2)\rho^2-(m-1))_+ .
\]
This is the negative part of the second \(u\)-derivative of \(\rho^m\).
The sign test \(3u^2<6\) holds throughout this band, so degrees
\(m\ge7\) have nonnegative curvature. The degree-six coefficient has
maximum \(6(16/25)^2(9/25)^2(3/25)=.0382205952\) at \(4/5\).
For \(x=\rho^2\in[5/8,16/25]\), differentiating
\(6x^2(1-x)^2(8x-5)\) and dividing by \(6x(1-x)\) yields
\(8x(1-x)+2(1-2x)(8x-5)>0\).

Use [the reflected Gaussian probes (SC3)–(SC4)](THREE_CELL_SHARP_REFLECTED_CURVATURE.md#reflected-hermite-head).
For degree six the even harmonics are \(0,2,4,6\).
The constant subtracted from the radial \(L_3\) probe is \(3/10\),
which preserves each transfer coefficient by ordinary balance.
At \(k=2,4\) use the previously checked angular ratios \(13/25\).
At \(k=6\) the sine difference quotient gives the ratio one.
The sum-of-squares polynomial
\[
 P_6(t)=(L_3(t)-3/10)^2+
         2\sum_{k\in\{2,4,6\}}
            \beta_k\frac{j!}{(j+k)!}\,t^k L_j^k(t)^2,
 \qquad j=(6-k)/2 ,
\]
therefore gives \(W_6(e)\le B_s(p)\int P_6/\omega_s\,d\nu\)
with \(\omega_s(t)=W_{0,s}(\sqrt{t/(1-s^2)})\).
The checker bounds this integral by \(19.16\).

## Uniformity in the anchor and correlation

Subdivide the anchor interval into 36 rational intervals of
length at most \(1/2000\). On each use the lower anchor
endpoint for the polynomial coefficients of the row and
retain the entire anchor interval for \(d=1-s^2\) and
\(\kappa=s^2\) after the change of variables \(t=d y^2\).
Every initial polynomial coefficient is nonnegative and increases
with \(s\), since it is proportional to a positive power of \(s\)
plus the nonnegative first-gain correction. Thus the
modified weight is pointwise bounded above by \(\omega_s\)
for every anchor in the interval. Use the same exact flat
exterior in the modified weight. Its verification follows
from the flat-row floor at scaled product seven.

Mark this modified weight as \(\omega_-\) on each slab,
at the chosen physical \(s\). The radial integrals and
balanced Gram matrices in the checker use the enclosed
\(\omega_-\), so their comparison uses
\(\int |p-p_*|^2\omega_-\,d\nu\le B_s(p)\).
This direction applies also to the projected zero harmonic.
For the Gram projection use the full signed polynomial entries with
the specified smaller row. For the degree-six integral the
polynomial is nonnegative and can use one-sided positive
quadrature bounds. In the exterior its polynomial integrals
are bounded by incomplete Gaussian gamma integrals.

Use eight subintervals of \(u\) for the observation rate,
independently of the anchor slab. Directed Schur pivots for degrees
one through five give radial squared operator norm bounds
\((1.90,1.45,1.60,1.20,.95,.49)\).
The joint angular check gives \(7.10\) for the first five
terms. The signed score-loss bound (SC2), with the coefficient
\(9/32\) for the inward term, gives \(2.863\).
Together with the degree-six bound these prove (SX1).

## A conditional correlation join

For two anchor rates \(a,b\) in the band, put
\(u_a=u(a)\) and \(u_b=u(b)\). If their relative endpoint
reserves are \(\epsilon_a,\epsilon_b>0\), the strict
comparison holds on \([a,b]\) whenever
\[
 \frac{9.963+19.16\,d_6(b)}2 (u_b-u_a)^2
   <(\sqrt{\epsilon_a}+\sqrt{\epsilon_b})^2 .
\]
This follows from (SX1) and the existing signed chord comparison
using the minimum of the two anchor rows. The endpoint \(489/625\)
has its separately verified reserve \(1/8000\). The estimate
supplies no reserve at a new rate by itself.

[Directed checker](check_three_cell_reflected_sixth_curvature.py)
