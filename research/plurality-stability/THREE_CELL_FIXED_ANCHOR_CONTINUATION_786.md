# One-sided continuation from the relative reserve at \(393/500\)

Let \(r_0=393/500\). The \(1/4000\) relative endpoint
reserve at \(r_0\) implies strict comparison for every
nonconstant balanced width profile throughout
\[
             r_0\le r\le r_0+2^{-22}.
\]
It leaves a relative reserve \(3/512000\) against the original
flat row throughout that interval. The equal-width angular
equality case and planar dimension reduction give Gaussian
optimality and uniqueness throughout the interval, and
Gaussian-to-discrete transfer gives the corresponding
asymptotic balanced low-influence voting bound.
[Endpoint reserve and dimension reduction](THREE_CELL_PROFILE_REFLECTED_JOIN_786.md)

Write \(t=|x|^2/2\), \(d_0=1-r_0^2\), and
\(\omega(t)=W_{0,r_0}(\sqrt{t/d_0})\) for the initial
singleton row. Let \(d\nu(t)=e^{-t}dt\) and
\[
     B(p)=\int\omega(t)|p(t)-(1/3,1/3,1/3)|^2\,d\nu(t).
\]
The following bound holds for every balanced width profile:
\[
       X'_r(p)\le1024\, B(p)
       \qquad(r_0\le r\le787/1000).                           \tag{ASL1}
\]
The derivative keeps the physical profile \(p\) fixed.

## The quadratic transfer

Use \(X_r=-2L_r+Q_r\), where \(Q_r=\langle e,T_r e\rangle\)
and \(e_i\) is the aligned-arc indicator minus the
reference simplex sector. For \(q=7/8\) and \(1\le m\),
\[
 \frac{m r^{m-1}}{q^m}
  \le \frac{1}{\exp(1) r\log(q/r)}
  \le \frac{1}{\exp(1)r_0(1-(787/1000)/q)}.
\]
The first inequality maximizes \(x e^{-x}\) over positive
\(x\); the second uses \(-\log a\ge1-a\) for \(a<1\).
Thus the Hermite expansion bounds \(Q'_r\) by this
constant times \(Q_q\).

On each circle the angular \(L^1\) mass of \(|e_i|\) is
\(|p_i-1/3|\). The absolute Mehler kernel between radii
\(\sqrt{2t},\sqrt{2s}\) is at most
\[
    M(t,s)=\frac{\exp[(2q\sqrt{ts}-q^2(t+s))/(1-q^2)]}
                  {1-q^2}.
\]
After conjugating the radial bound to \(L^2(d\nu)\), the
normalized operator has kernel
\(M(t,s)/\sqrt{\omega(t)\omega(s)}\). Its Hilbert–Schmidt
norm is at most
\[
 \frac{1}{1-q^2}\int_0^\infty
        \frac{\exp[-(1-q)t/(1+q)]}{\omega(t)}\,dt.            \tag{ASL2}
\]
Indeed \(2\sqrt{ts}\le t+s\) in the squared kernel integral.
Use this norm for each label and sum the squares to obtain
the bound on \(Q_q/B(p)\).

## The one-sided score term

Use the angular flux notation of (SC1) and write
\(a=(r/\sqrt{1-r^2})|x|\).
For a shift by \(v\) the \(a\)-derivative of its score gap
equals \(F_a(v)-\int_I\partial_\theta F_a(\theta)d\theta\).
Here \(F_a(v)\ge0\), since \(v\le2\pi/3\).
For \(c=\cos\theta\), \(b=\sin\theta\), and
\(H(x)=\exp(x^2/2)\Phi(x)\), the other term has derivative
\[
    \partial_\theta F_a(\theta)
     =\phi(0)e^{-a^2/2}\big[cH(ac)-a b^2 H'(ac)\big].
\]
Since \(H'\ge0\) and \(c\le1/2\) on \(I\), the derivative
is at most \(\phi(0)e^{-3a^2/8}/2\). Indeed for \(c\le0\)
both terms are nonpositive and otherwise \(H(ac)\le e^{a^2/8}\).
Integrate over the endpoint shift as in (SC2). Convert the
\(a\)-derivative to the physical correlation derivative using
\(\partial_r a=|x|(1-r^2)^{-3/2}\). This yields
\[
  -2L'_r(p)\le\frac{\pi\phi(0)}{2(1-r^2)^{3/2}}
   \int |x|e^{-3a^2/8}|p(t)-(1/3,1/3,1/3)|^2\,d\nu(t).
\]
The enclosure bounds the displayed radial factor relative
to \(\omega\), using \(r\ge r_0\) in the exponential and
\(r\le787/1000\) in the denominator.
[Angular flux and reflected score regret (SC1–SC2)](THREE_CELL_SHARP_REFLECTED_CURVATURE.md#signed-score-curvature)

In both bounds the substitution \(t=d_0 y^2\) cancels the
lowest power of \(y\) in \(\omega=yQ(y)e^{-\kappa y^2}/4\)
on \(0\le y\le10\). The directed checker uses positive
coefficients of \(Q\), left endpoint polynomial bounds
and interval exponentials on the radial mesh. In the
exterior it uses the proved floor \(11/25\). The two
constants sum to less than \(1013\). Integrating (ASL1)
from the endpoint reserve gives
\(X_r(p)\le-(1/4000-1024\,2^{-22})B(p)=-(3/512000)B(p)\)
on the stipulated interval, with strictness from the
endpoint reserve.

## Conditional chord to \(197/250\)

The same checker gives a reflected curvature constant below
\(8.880238\) on \([393/500,197/250]\) relative to both
anchor rows. Its chord charge is below \(0.000322071671\).
With the established left reserve \(1/4000\), a right
reserve \(1/200000\) supplies a positive surplus exceeding
\(0.0000036\). Thus a future directed singleton proof with
that reserve at \(197/250\) would close this entire band.
The right reserve is the remaining hypothesis.

[Reflected chord comparison](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)

[Directed slope and conditional chord checker](check_three_cell_anchor_slope_786.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_anchor_slope_786.py
