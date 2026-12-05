# Radial trace of the angular loss and the noncyclic spectral head

Let \(f=1_A\) be an ordinary balanced planar three-partition. Let \(P\) average the simultaneous \(120^\circ\) rotations and matching cyclic label shifts, and write \(F=Pf,\ H=f-F\). Let \(t=|X|^2/2\), \(d\nu(t)=e^{-t}dt\), and use normalized circular measure \(d\sigma\). In the notation of (UA2), the positive angular loss \(\mu_r\) transports to
\[
  \mu_q= K_{r,q}\exp(A_{r,q}x-D_{r,q}y)\mu_r,\qquad
  \mu_q(1)=S_q(T)-S_q(F).
\]
Here \(x=|X+Y|^2/[4(1+r)]\) and \(y=|X-Y|^2/[4(1-r)]\) use the base rate \(r\). Set
\[
 M(t)=\int |H(t,\theta)|^2\,d\sigma(\theta)
      =1-\int |F(t,\theta)|^2\,d\sigma(\theta),\qquad
 M=\int M(t)\,d\nu(t).
\]
The equality follows from the orbit covariance (UA6), taking traces and averaging over \(\theta\). In particular \(0\le M(t)\le2/3\). [Upper-anchor angular measure and orbit covariance](THREE_CELL_UPPER_ANCHOR_DILATION.md)

## Localized endpoint mass and the angular loss it forces

Under \(\mu_q\) the pushforward by \((|X|^2+|Y|^2)/4\) has the following weak limit as \(q\uparrow1\):
\[
           \lim_{q\uparrow1} \left(\frac{|X|^2+|Y|^2}{4}\right)_\#\mu_q
                           = M(t)\,d\nu(t).                     \tag{RT1}
\]
For a bounded continuous test function \(\psi\), inserting \(\psi((|X|^2+|Y|^2)/4)\) preserves the angular integration by parts because it depends only on the two physical radii. The resulting signed expectation under the \(q\)-pair law is
\[
  \mathbb E_q\!\left[\psi((|X|^2+|Y|^2)/4)
                   \big(T(X)\cdot T(Y)-F(X)\cdot F(Y)\big)\right].
\]
Strong continuity of the Ornstein–Uhlenbeck semigroup gives
\(\mathbb E_q|F(X)-F(Y)|^2\to0\) and the analogous assertion for \(T\). Also \(Y-X\to0\) in probability and boundedness gives convergence of the test factors in \(L^1\). These facts give (RT1). Equivalently, one can take the pushforward by \((1+r)x/2\). The difference of the two arguments is \(|X-Y|^2/8\), which tends to zero under the \(\mu_q\) weights. Indeed (PD4) bounds those weights relative to the \(q\)-pair law by \(q|X-Y|^2/(1-q^2)\). The weighted expectation of \(|X-Y|^2\) is then \(O(1-q)\) by the fourth Gaussian moment of the displacement. Tightness follows from (RT1).

Conversely, this same \(M(t)\) imposes a lower bound on \(\mu_r\) at every angular separation. Let \(a(t)=\sqrt{2/3-M(t)}\). At all radii where the circular means exist, they are \(p_*\) for \(F\), so circular Cauchy–Schwarz gives
\[
 \int F(t,\theta)\cdot F(s,\theta+u)\,d\sigma(\theta)
                     \le \frac13+a(t)a(s).
\]
For the aligned simplex that overlap is \(1-3|u|/(2\pi)\) when \(|u|\le2\pi/3\). Integrate the difference on \([-\vartheta,\vartheta]\) and use nonnegativity of the cumulative deficit. This gives
\[
 \Delta_{t,s}(\cos\vartheta)\ge
  \left[\frac{\vartheta}{\pi}\big(2/3-a(t)a(s)\big)
             -\frac{3\vartheta^2}{4\pi^2}\right]_+,\qquad
       0\le\vartheta\le 2\pi/3.                                  \tag{RT2}
\]
Thus the endpoint trace controls the lower envelope of the same loss used in the intermediate-rate spectrum comparisons. In particular, substituting (RT2) in the angular integration formula gives a two-radius lower bound on \(S_r(T)-S_r(F)\) from \(M(t)\) alone.

The product example following (UA6) has \(\mu_r/B\) given by \(x=E+J\) and an independent \(y\) of Gamma law with shape two. Write \(p=m_0/d\) for the probability of \(J=d\). Integrating the transport formula in \(y\), taking \(q\uparrow1\), and changing \(x\) to \(t=(1+r)x/2\) gives the proposed trace
\[
  M(t)=\frac{B(1+r)}{2r}
       \left[1-p+pe^d\,1_{\{t\ge d(1+r)/2\}}\right].
\]
In fact the \(x\) density before the change of variables is
\(B(q/r)(1-A_{r,q})^2 e^{-(1-A_{r,q})x}
 [1-p+pe^d1_{\{x\ge d\}}]\); this yields the stated formula directly. For \(B=.06\) its value on the outer tail exceeds the allowed \(2/3\) throughout \([.90,.91]\), even with the term \(1-p\) discarded. The checker uses \(p\ge(2+1/.91)/(7/2)\) and \(d\ge(6\cdot.91+4)/(2\cdot.91+1)\), both from the defining interval in (UA6). Thus the trace constraint excludes that angular-loss profile independently of the chosen artificial spectrum.

## A joint first- and second-degree restriction

Put \(E=\{H\ne0\}\) and write \(\sigma(t)=\sigma(E\cap\{t\})\), the circular fraction on each radius. The transported orbit of labels has either one label, two labels, or three labels. In the first case \(H=0\) on the orbit. In the other two cases \(H\ne0\) throughout the orbit, with the orbit-averaged squared norms \(4/9\) and \(2/3\), respectively. Therefore \(E\) is rotation-invariant and
\[
                          \sigma(t)\le \frac94 M(t).
\]
If \(Q=\Pi_1H+\Pi_2H\), Cauchy–Schwarz on \(E\) gives
\[
       W_1(H)+W_2(H)=\langle Q,H\rangle
                       \le\sqrt{M\int_E|Q|^2\,d\gamma}.
\]
It suffices to bound the support concentration of a normalized head. Its radial quadratic part is a label vector times \(t-1\). Rotation averages remove the cross terms of that part with the nonradial part. The other modes consist of angular degrees one and two, with radial sizes \(\sqrt t\) and \(t/\sqrt2\) after normalization in the Gaussian \(L^2\) norm. Write \(a\in[0,1]\) for the degree-one proportion of their combined squared norm. Averaging over the orbit removes all angular cross terms except the frequency-three cross term. Its amplitude is at most \(2\sqrt{a(1-a)}\,t^{3/2}/\sqrt2\), by Cauchy–Schwarz on the coefficient vectors. Finally, the magnitude of the integral of \(e^{3i\theta}\) on any circular section of mass \(\sigma\) is at most \(\sin(\pi\sigma)/\pi\). This follows by aligning its phase and filling the largest values of \(\cos(3\theta)\). The normalized nonradial concentration is consequently bounded by
\[
 \int\left[
     \left(a t+(1-a)t^2/2\right)\sigma(t)+
      2\sqrt{a(1-a)}\,\frac{t^{3/2}}{\sqrt2}\,
                         \frac{\sin(\pi\sigma(t))}{\pi}\right]d\nu(t).       \tag{RT3}
\]
The normalized radial concentration is bounded by
\(\int (t-1)^2\sigma(t)\,d\nu(t)\). These inequalities can retain the actual trace \(M(t)\) via \(\sigma(t)\le(9/4)M(t)\).

For example, if \(M\le.075\), then \(\int\sigma\,d\nu\le27/160\). A directed check gives a radial concentration bound below \(.735584\) and a nonradial bound below \(.738375\), uniform in \(a\). Hence if \(M>0\),
\[
                           W_1(H)+W_2(H)<.74 M.                    \tag{RT4}
\]
To reproduce the first bound, use the mass price \(16/25\). The positive part of \((t-1)^2-16/25\) is supported on \([0,1/5]\cup[9/5,\infty)\), so its integral uses elementary exponential moments. For the other bound, use the mass price \(8/5\). The five tangents to \(\sin(\pi\sigma)/\pi\) at \(\sigma=0,1/4,1/2,3/4,1\) give a concave piecewise-linear majorant. Thus for each \(t\), the priced integrand is bounded by its maximum over the endpoints and four breakpoints of this majorant. This upper support function is convex in \(t\), since each breakpoint gives a constant plus nonnegative multiples of \(t,t^{3/2},t^2\). On each parameter interval in \(a\), replace the coefficient \(a t+(1-a)t^2/2\) by the maximum over those parameter endpoints, and the factor \(2\sqrt{a(1-a)}\) by the maximum on the same interval. Convexity is preserved with these stronger replacements. Linear interpolation at tenth-spaced radial endpoints therefore bounds the integral on \([0,16]\) from above, with positive exact exponential weights. On the remaining tail it suffices to integrate \((1+1/\pi)t^2/2\). The checker uses 512 parameter intervals.

For instance, on \([.90,.91]\) there is no ordinary residual with \(0<M\le.075\), \(W_1\le .05 M\), and \(B=S_r(H)\ge.99r^2M\). Indeed
\[
 \frac{B}{r^2M}\le r+(1-r)\frac{W_1+W_2}{M}
               +(1/r-1)\frac{W_1}{M}
             \le .05/r+.74+.21r <.987.
\]
This excludes a cone of moderate endpoint profiles in addition to the particular (UA6) example. It does not impose an upper bound on the symmetry defect for every right contact.

## Remaining relaxation freedom

For \(0<\delta<\pi/3\), let
\(F_\delta=(T+T_\delta+T_{-\delta})/3\), where \(T_\delta\) is the same labelled simplex rotated by \(\delta\). It is a legal cyclic palette. To realize \(F_\delta\) as \(Pf\), choose the three transported labels on each physical orbit to be the three assignments in this average. Cycle which template occupies which orbit slot across three radial bands of equal Gaussian mass. The resulting \(f\) is ordinary and balanced, since the aggregate label fractions at each angle across the three equally weighted bands are those of \(F_\delta\), whose circular means are \(p_*\). This construction guarantees the projection and orbit covariance, without asserting a particular spectrum for its actual \(H\).

The angular Fourier coefficient of \(F_\delta\) is that of \(T\) multiplied by \((1+2\cos(m\delta))/3\) at frequency \(m\). Hermite projection commutes with angular rotation and preserves the orthogonal angular modes. The artificial spectral data
\[
                          W_n^*=W_n(T)-W_n(F_\delta),\quad n\ge1
\]
are therefore nonnegative. They give \(S_q(H)^*=S_q(T)-S_q(F_\delta)\) at every rate, the correct trace mass at one and slope at the contact, and they satisfy (RT1)–(RT2) with the actual loss of \(F_\delta\). By continuity one can choose \(B=.06\) with \(\delta<\pi/6\),
uniformly for \(r\in[.90,.91]\). At \(\delta=0\) the loss is
zero. At \(\delta=\pi/6\) the first two Hermite degrees alone
contribute
\[
  r\,\frac9{8\pi}\left[1-\left(\frac{1+\sqrt3}{3}\right)^2\right]
              +r^2\frac9{16\pi^2}\frac59>.08 .
\]
This numerical inequality is checked in the weighted hemispheric
replay. At such a chosen \(\delta\), all three templates lie in the
original labeled hemispheres. Since \(f_i\le3F_{\delta,i}\), every
ordinary assignment realizing that projection also has hemispheric
support. The hemispheric comparison excludes such an assignment
as a maximizer: equality there forces a rotated simplex in the
matching orientation, whose cyclic projection is ordinary.
[Hemispheric comparison](THREE_CELL_HEMISPHERIC_COMPARISON.md)
· [Directed two-mode lower bound](check_three_cell_weighted_hemispheric_sort.py)

The same construction can make all such rate inequalities strict away from the contact and the two endpoints. The artificial weights of degrees one through four are positive: for degrees one and three keep angular frequency one, and for degrees two and four keep frequency two. In the higher degree of each pair the first radial Laguerre factor integrates against \(t^{m/2}e^{-t}\) to \((m/2)\Gamma(1+m/2)>0\). Subtracting \(\varepsilon q(q-r)^2(1-q)\) from the artificial energy, for sufficiently small \(\varepsilon>0\), changes only those four coefficients, which remain nonnegative. It leaves the base energy, its derivative and both endpoint values unchanged. The strict improvement of the inequalities stems entirely from the artificial spectrum, and it preserves all trace constraints.

The artificial spectrum, before the small perturbation, differs from the spectrum of any ordinary \(f\) with this same \(F_\delta\). In complex root-of-unity label notation, the noncyclic residual has rotation characters zero and minus one. The first cannot contribute at Hermite degree one; the second has coefficient along \(\bar z/\sqrt2\). Its modulus is \(1/\sqrt3\) on the mixed transported orbits, and vanishes elsewhere. The mixed angular fraction is \(3\delta/\pi\), since exactly two of the transported labels agree on the \(\delta\)-neighborhood of each of the three tripod rays. The Gaussian radial mean \(\mathbb E|z|/\sqrt2=\sqrt\pi/2\) thus gives the true head bound \(W_1(H)\le\delta^2/(2\pi)\) after converting the complex encoding with factor \(2/3\). The simplex coefficient of the first circular harmonic has modulus \(3\sqrt3/(2\pi)\), giving \(W_1(T)=9/(8\pi)\) after the same radial and label conversion. Hence the artificial first-degree mass is
\[
 W_1^*=\frac{(1-\cos\delta)(2+\cos\delta)}{2\pi}
                    >\frac{\delta^2}{2\pi}.
\]
For the strict inequality use \(1-\cos\delta\ge\delta^2(1/2-\pi^2/216)\) and \(2+\cos\delta\ge5/2\). A sufficiently small strict-anchor perturbation retains this strict violation. Thus the trace and angular constraints leave spectral realizability open. A sampled linear program on the spectrum still admitted the base contact value at \(B=.06\) after adding this first-degree bound. It moved the mass to degrees three, four and a high tail. The sampled result supplies no proof of feasibility over the full continuum of rates.

## Replay

    .venv/bin/python -B research/plurality-stability/check_three_cell_trace_low_head.py

The checker encloses the radial and nonradial concentration bounds, the resulting contact ratio and the lower bound on the outer trace of the (UA6) product example.
