# An explicit angular phase variance gap on the full rate band

Let \(r\in[9/10,91/100]\). On each circle, let \(B\) be a
regular equal-width labeled angular tripod. Allow an arbitrary
measurable choice of orientation on each radius, including either
cyclic order of the three labels. Such a partition is ordinary
and balanced. Let \(U(R)=e^{i\theta(R)}e_{\epsilon(R)}\in\mathbb C^2\)
encode its angle and cyclic order and put
\[
  V=1-\|\mathbb E_\mu U\|^2,\qquad
  \mu(dR)=R e^{-R^2/2}\,dR.
\]
For every fixed centered regular simplex \(T\),
\[
 S_r(T)-S_r(B)\ge \frac{2}{263} V^2,                      \tag{PV1}
\]
strict if \(V>0\). Any ordinary balanced \(A\) whose Gaussian
label mismatch to this \(B\) is at most \(V^2/263\) therefore
loses to \(T\) whenever \(V>0\).

There is also a weighted bound. Put \(b=1/5\) and
\(\bar u_+=\mathbb E[U(R)\mid R\ge b]\). Then
\[
 S_r(T)-S_r(B)
 \ge \frac9{4\pi^2}\frac9{200}
       \int \min(R,1/5)\,|U(R)-\bar u_+|^2\,d\mu(R).
                                                               \tag{PV2}
\]
In particular, for \(0<V\le2/25\), the same strict exclusion
holds for mismatch at most \(V^{3/2}/420\). The weighted bound
quantifies a stronger dependence for small mass near the
origin, where the angular density itself is small.

## Exact angular comparison

Let \(R,S\) be the joint radii of the correlated Gaussian pair.
Given the radii, the first angle is uniform and the difference
has density \(e^{x\cos\theta}/(2\pi I_0(x))\), \(x=\kappa RS\),
\(\kappa=r/(1-r^2)\).
The normalized Fourier coefficient of a length-\(2\pi/3\) arc
has modulus \(|\sin(m\pi/3)/(\pi m)|\) at \(m\ne0\).
For equal cyclic orders, the resulting coefficient of the
angular agreement at \(m\) before averaging the angle difference
is \(3\sin^2(m\pi/3)/(\pi^2m^2)\) times the phase
\(e^{im(\theta(R)-\theta(S))}\). For opposite orders the sum of
the three labeled phases vanishes unless \(3\mid m\), in which
case the individual arc coefficient already vanishes for
\(m\ne0\). Thus the angular agreement for opposite orders is
exactly \(1/3\). Relative to a common orientation, every
nonzero angular degree contributes a nonnegative difference.
Its first degree gives
\[
 S_r(T)-S_r(B)\ge \frac9{4\pi^2}\,
       \mathbb E\left[\frac{I_1(\kappa RS)}{I_0(\kappa RS)}
                              |U(R)-U(S)|^2\right].           \tag{PV3}
\]
Here the expectation is over the actual joint radii. For
opposite orders the difference of the two first-mode vectors
has squared norm two, as required by the zero sum of coefficients.
The cosine kernel has nonnegative Fourier coefficients by
expanding the exponential, so dropping all later harmonics is valid.

The ratio \(h(x)=I_1(x)/I_0(x)\) is increasing, since its derivative
is the variance of \(\cos\theta\) under the angular density.
Its elementary lower bound is \(h(x)\ge(x/2)e^{-x^2/4}\).
Indeed \(I_1(x)\ge x/2\) by symmetrization against angle \(\pi\)
and \(v\sinh(xv)\ge xv^2\). The power series gives
\(I_0(x)\le e^{x^2/4}\). In particular
\[
 h(x)\ge \omega x \quad
 \left(0\le x\le \frac{\kappa_0 d_-}{2}\right),
 \quad \omega=\frac{479}{1000},\quad
 \kappa_0=\frac{90}{19},\quad d_-=1-(91/100)^2.
\]
This follows already from \(\tfrac12(1-(\kappa_0 d_-/2)^2/4)>
479/1000\).

## The global phase variance

The radial Ornstein–Uhlenbeck operator contracts centered
even functions by \(r^2\), so
\(\mathbb E|U(R)-U(S)|^2\ge 2d_- V\).
If \(Z=\min(R,S)^2\), the discarded pair energy on \(Z<t\)
is at most \(8\mu([0,\sqrt t))\le4t\), using
\(|U(R)-U(S)|^2\le4\) and the union bound. Let
\(z_*=d_-V/2\). Monotonicity and the linear lower bound give
\[
 h(\kappa RS)\ge\omega\kappa_0\min(Z,z_*).
\]
Integrating the truncated energy in \(t\), the expectation in
(PV3) is at least
\[
 \omega\kappa_0\int_0^{z_*}(2d_- V-4t)\,dt
   = \omega\kappa_0 d_-^2 V^2/2.
\]
The product with \(9/(4\pi^2)\) strictly exceeds \(2/263\)
using \(\pi<22/7\). The stability change under label mismatch
\(\delta\) is at most \(2\delta\), proving (PV1).

This is a distant condition when \(V\) is bounded below.
For any labeled regular simplex written as constant vector \(v\)
in these coordinates,
\[
 \gamma_2(B\ne T_v)
 \ge\frac{3}{4\pi}\mathbb E|U-v|^2
 \ge\frac{3}{2\pi}(1-\sqrt{1-V}).
\]
On a circle with the same cyclic order the disagreement is
\(\min(1,3|\Delta\theta|_{\mathrm{circ}}/(2\pi))\), which is at
least \((3/(4\pi))|e^{i\Delta\theta}-1|^2\) by the unit-circle
chord bound and \(|e^{i\Delta\theta}-1|\le2\). With the other order
its disagreement is \(2/3\) and its squared distance to \(v\)
is two. The same lower bound for \(A\) holds after subtracting
its mismatch to \(B\).

## An outer energy and a weighted central energy

Let \(c=\bar u_+\), \(f(R)=1_{R\ge b}(U(R)-c)\), and let
\(A_+=\int_{R\ge b}|U(R)-c|^2\,d\mu(R)\).
The centered radial gap for \(f\) bounds its unweighted energy
below by \(2d_-A_+\).
The terms with one radius below \(b\) are at most
\(2[b^2/(2d_-)]A_+\), since the conditional Gaussian density
of the other point is at most \(1/(2\pi d_-)\).
On the retained pairs the angular factor is at least
\(h(\kappa_0 b^2)\ge\omega\kappa_0 b^2\). Thus the
outer-outer part of the expectation in (PV3) is at least
\[
 2\big(d_- -b^2/(2d_-)\big)\omega\kappa_0 b^2 A_+
 > A_+/100.                                                    \tag{PV4}
\]

On \(R<b\) and \(b\le S\le1\), the joint radial density relative
to \(\mu(dR)\mu(dS)\) is
\[
  \frac1{1-r^2}
  e^{-r^2(R^2+S^2)/(2(1-r^2))} I_0(\kappa RS)
 \ \ge\ \frac{e^{-(91/100)^2(1+b^2)/(2d_-)}}{1-(9/10)^2}
 \ >\ \frac25 .
\]
The angular factor there is at least
\(h(\kappa_0 b R)\ge\omega\kappa_0 b R > (9/20)R\).
In both ordered pieces, the resulting integrand after this
lower bound can use
\(|U(R)-U(S)|^2\ge\tfrac12|U(R)-c|^2-|U(S)-c|^2\).
The selected outer band has measure \(e^{-b^2/2}-e^{-1/2}>37/100\),
and \(\int_{R<b}R\,d\mu\le b^3/3\).
Thus the combined core-outer parts are at least
\[
 \frac9{50}\frac{37}{100}
     \int_{R<b}R|U(R)-c|^2\,d\mu(R)
   -\frac9{25}\frac{b^3}{3} A_+ .
\]
Adding (PV4), and discarding the nonnegative core-core part,
gives the integral in (PV2) with coefficient \(9/200\).
All scalar inequalities above are checked by the accompanying
short Arb replay.

Finally, \(|U-c|\le2\) and
\(\int |U-c|^2\,d\mu\ge V\). For each \(0\le q\le b\),
\[
 \int \min(R,b)|U-c|^2\,d\mu(R)
  \ge qV-4\int_0^q(q-R)R\,dR
  =qV-\frac23 q^3.
\]
For \(V\le 2/25\), choose \(q=\sqrt{V/2}\).
The gap in (PV2) then strictly exceeds \(V^{3/2}/210\)
when \(V>0\). The factor two from mismatch gives the
stated radius. These estimates do not require a smooth or
connected field of angular poses.

## Sharp central power

At any fixed interior \(r\), take \(B=-T\) on the radius-\(a\) disk
and \(B=T\) elsewhere, with \(0<a\le1\). If its disk mass is \(p\),
then \(V=4p(1-p)\ge a^2/2\). On a cross-oriented pair
the conditional angular loss \(G(x)\) satisfies \(G(x)\le e x\)
for all \(x\ge0\). For \(x\le1\), subtract the uniform angular
density inside the integral, since the phase difference has mean
zero, and use \(|e^{x\cos\theta}-1|\le e x\) and \(I_0(x)\ge1\).
For \(x>1\), use \(G(x)\le1\). Conditional on \(R\),
\(\mathbb E[S\mid R]\le rR+\sqrt{2(1-r^2)}\).
Consequently
\[
 S_r(T)-S_r(B)
 \le 2e\kappa\int_0^a R\left(rR+\sqrt{2(1-r^2)}\right)d\mu(R)
 \le \frac{2e\kappa}{3}\left(r+\sqrt{2(1-r^2)}\right)a^3.
\]
Combined with the \(V^{3/2}\) lower bound, this gives its small
variance power for this family throughout the stated band.
A strictly positive coefficient times \(V\) would fail even
for regular equal-width circles.

## Replay

From the canonical checkout

    .venv/bin/python -Bu research/plurality-stability/check_pis_angular_phase_variance.py
