# An explicit width neighborhood at every high correlation

Fix \(97/100\le r<1\), put \(d=1-r^2\), and set
\[
 m=\tfrac13-d/2000,\qquad c_*=\tfrac13-d/1000,\qquad
 \kappa=10^{-6}(d/2000)^{3/2}.
\]
Use \(t=|x|^2/2\) and \(d\nu(t)=e^{-t}dt\). For an ordinary balanced
planar three-cell partition \(A\), let \(p(t)\) be its circular
widths, \(z(t)=p(t)-(1,1,1)/3\) and \(J=\int\sqrt t\,|z(t)|^2\,d\nu(t)\).
Write \(W=d^{-1}e^{-r^2(t+s)/d}\) and \(a=2r\sqrt{ts}/d\).

Suppose that \(|z(t)|\le d/2000\) almost everywhere and
\[
 \iint W a e^a |z(t)-z(s)|^4\,d\nu(t)d\nu(s)
       \le \frac{\kappa^2}{32}\sqrt d\,J .                    \tag{HW1}
\]
Then
\[
                      S_r(T)-S_r(A)\ge \frac25\sqrt d\,J.    \tag{HW2}
\]
If \(S_r(T)=S_r(A)\), the partition is a regular simplex up to
orthogonal transformations, label permutation and null sets.
In particular the single explicit condition
\[
    \operatorname*{ess\,sup}_t \sqrt{1+t}\,|z(t)|
                      \le \frac{\kappa d}{64}                \tag{HW3}
\]
suffices at every rate in this range. These conditions concern
widths alone and allow arbitrary angular fragmentation.

## Compare to the compatible quadratic form

Use [scale-uniform cap compatibility](THREE_CELL_SCALE_UNIFORM_CAP_COMPATIBILITY.md#a-cap-reaching-within-a-variable-distance-of-one-third)
at \(m,c_*,\kappa\). The widths are at least \(m\).
Let \(D=|z(t)-z(s)|\) and \(\beta=\cos(2\pi c_*)\).
In the exact Taylor formula, the positive curvature along each
width-sum segment is at most \(e^{-a/2+7(d/2000)a}\). The sum argument differs from \(2/3\) by at most \(2d/2000\) and
the cosine is \(\pi\)-Lipschitz in that argument. Similarly
\(\beta\le-1/2+d/150\). Both exponent rates are at most \(-1/4\)
after increasing the baseline rate \(-1/2\) by the displayed
allowances. Therefore
\[
 \begin{split}
 e^{-a/2+7(d/2000)a}-e^{-a/2}&\le (7d/2000)\,a e^{-a/4},\\
 e^{\beta a}-e^{-a/2}&\le (d/150)\,a e^{-a/4}.
 \end{split}
\]
These inequalities follow by integrating the derivative of the
angular exponential in its exponent rate. Subtract the baseline
in (UC5) with \(P(a)=e^{-a/2}\) and far rate \(-1/2\).
The resulting baseline is
\[
 Q(z)=\iint W\left[\frac14e^{-a/2}|z(t)+z(s)|^2
             -\left(\frac13e^a-\frac1{12}e^{-a/2}\right)D^2
        \right]d\nu(t)d\nu(s).
\]
It is the exact compatible width quadratic form in
[(LO3)–(LO4)](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md#an-analytic-comparison-for-all-consecutive-arc-directions).
Ordinary balance imposes mean zero in the even-OU ground-state
comparison from that proof. With \(f(x)=xz(x^2)\), its weighted
norm is \(J/2\). Consequently
\[
 Q(z)\le -\frac{4\sqrt\pi(1-r)}{3\sqrt d}
               \left(\tfrac34(1+r)-1\right)J
       \le -\frac12\sqrt d\,J .
\]
The last bound uses \(1-r\ge d/2\), \(r\ge .97\), and \(\pi>3\).

For the pressure errors one has the elementary row identity
\[
 \int W a\,d\nu(s)
       =r\sqrt\pi\,\sqrt t\,d^{-1/2}e^{-r^2t/d}
       \le 2\sqrt t\,d^{-1/2}.
\]
Thus \(\iint W a e^{-a/4}|z(t)\pm z(s)|^2d\nu(t)d\nu(s)
\le 8J/\sqrt d\). The two pressure errors cost at most
\[
                  (14/2000+1/225)\sqrt d\,J.
\]
The remaining quartic coefficient in (UC5) is at most
\(2\kappa^{-2}\), since \(\kappa\le1\) and
\(\pi^2(1/48+1/6)<2\).
By (HW1) this costs at most \(\sqrt d\,J/16\).
The sum of these errors is less than \(\sqrt d\,J/10\),
which proves (HW2). If \(J=0\), the widths are constant.
The [equal-width equality argument](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#the-comparison-under-equal-circular-masses)
then requires ordinary simplex sectors with a common pose.

## A pointwise condition for the integrated debit

Writing \(x=\sqrt t,y=\sqrt s\), the row relevant to (HW1) is
\[
 \begin{split}
 \int W a e^a\,d\nu(s)
 &=\frac{4rx}{d^2}\int_0^\infty y^2e^{-(y-rx)^2/d}\,dy\\
 &\le \frac{4r\sqrt\pi}{d^{3/2}}x(r^2x^2+d/2)
  \le \frac{8\sqrt t(1+t)}{d^{3/2}} .
 \end{split}
\]
The first bound extends the positive Gaussian integral to the line.
If \(\sqrt{1+t}|z(t)|\le \epsilon\), then
\[
 D^4\le 8(|z(t)|^4+|z(s)|^4),\qquad
 \iint W a e^a D^4 d\nu(t)d\nu(s)
        \le \frac{128\epsilon^2}{d^{3/2}}J.
\]
Substitute \(\epsilon=\kappa d/64\) to obtain (HW1).
This choice also implies the stated uniform bound on \(|z(t)|\).
The comparison recovers the leading positive angular
exponential in the debit at every rate above \(.97\).
Global entry into either width class remains open.


## A larger weighted-width basin from relative radial energy

For every \(19/20\le r<1\), the single condition
\[
  \operatorname*{ess\,sup}_{t\ge0}\sqrt{1+t}\,|z(t)|
                      \le 2\cdot10^{-12}d^{3/2}                 \tag{HW4}
\]
gives
\[
                       S_r(T)-S_r(A)\ge \tfrac14\sqrt d\,J .    \tag{HW5}
\]
The width functions may be arbitrary measurable functions in
this bound. There are no angular-shape or continuity conditions.
Equality of the stabilities again requires a regular simplex.
At \(r=.995\) the admissible weighted amplitude in (HW4) is
over a thousand times the bound in (HW3).
The improvement retains the radial difference energy while
estimating the nonlinear loss, rather than bounding it by a
multiple of the entire width norm.

Write \(u=\sqrt d\), \(x=\sqrt{t/d}\), \(g_x=z(dx^2)\),
\(F(x)=xg_x\), and \(w(x)=e^{-dx^2}\). Put
\(D=|g_x-g_y|\), \(a=2rxy\) and
\[
 M_+=e^{-x^2-y^2+2rxy},\qquad
 \mathcal D=\iint(2M_++e^{-x^2-y^2-rxy})|F(x)-F(y)|^2\,dx\,dy .
\]
The deficit formula and the weighted trace estimate
[(AT5), (AT8)](THREE_CELL_ANGULAR_TRANSLATION_OBSTRUCTION.md#sharp-order-for-a-uniform-relative-shortfall)
give
\[
 \frac{Q}{d}\le-\frac{\mathcal D}{5},\qquad
 \int\frac{w(x)|F(x)|^2}{1+x^2}\,dx\le\frac{9\mathcal D}{u},
 \qquad
 \mathcal D\ge3d\sqrt\pi\int w|F|^2 .
\]
All integrals in \(x,y\) are on the positive half-line.
Balance is precisely the vanishing \(w\)-mean of \(F\).
The formulas act coordinatewise for the three labels.

Put \(b=2\cdot10^{-12}d^{3/2}\), \(m=1/3-b\),
\(\tau=u/12000\) and \(c_*=m-\tau>1/4\).
Take \(\kappa=\tau^{3/2}/500\) from
[(UC6)](THREE_CELL_SCALE_UNIFORM_CAP_COMPATIBILITY.md#a-cap-reaching-within-a-variable-distance-of-one-third).
Use (UC5) with this \(\kappa\), and compare with \(Q\).
In the width-sum Taylor factor the coefficient in the
exponent increases over \(-1/2\) by at most \(2\pi b\).
In the cap-endpoint term its increase is at most
\(2\pi(b+\tau)\), by the Lipschitz bound on cosine.
Both resulting upper coefficients are nonpositive.
The two errors combined are at most
\(16(b+\tau)J_{\rm loc}/u\), using
\[
    \int W a\,d\nu(s)=\frac{r\sqrt\pi}{u}
             \sqrt t\,e^{-r^2t/d},\qquad
    J_{\rm loc}=\int\sqrt t\,e^{-t/d}|z(t)|^2\,dt .
\]
Indeed the respective prefactors of the two squared
width terms are \(2\pi b/4\) and \(2\pi(b+\tau)/12\),
and the integral of each squared term times \(Wa\)
is at most \(4r\sqrt\pi\,J_{\rm loc}/u\).
Since \(J_{\rm loc}/u=2d\int e^{-x^2}|F(x)|^2dx\) and
\(e^{-x^2}\le 2w(x)/(1+x^2)\) for \(d\le1/10\),
the error divided by \(d\) is at most
\(576(b+\tau)\mathcal D/u<.049\mathcal D\).

The remaining error has prefactor at most \(2\kappa^{-2}\)
times the quartic integral of \(Wa e^a D^4\).
After division by \(d\), that integral is \(4\mathcal U\), where
\[
                  \mathcal U=\iint xy M_+\,a D^4\,dx\,dy .
\]
On comparable radii \(y\le x\le2y\), (HW4) gives
\(aD^2\le12 b^2/d\) by
\(xy/(1+dx^2)\le1/d\) and \(xy/(1+dy^2)\le2/d\).
Use
\[
 xy D^2\le2|F(x)-F(y)|^2+2\frac{(x-y)^2}{xy}|F(y)|^2 .
\]
For \(0<y\le1\) the ratio in the second term is at most one
on this set, and the one-sided \(x\)-row of \(M_+\) is
at most \((\sqrt\pi/2)w(y)\).
For \(y\ge1\), use \(1/(xy)\le2/(1+y^2)\) and the
one-sided Gaussian quadratic moment \(\sqrt\pi/4\).
The combined row for the second term's ratio is at most
\(2w(y)/(1+y^2)\).
Counting both orders, the comparable contribution to
\(\mathcal U\) is at most
\[
   \frac{12b^2}{d}\left(\mathcal D+
            8\int\frac{w|F|^2}{1+x^2}\right)
   \le \frac{876 b^2}{d^{3/2}}\mathcal D .
\]

On separated radii \(x\ge2y\) use the quartic bound
\[
                 xy\,a D^4\le16b^2(x^2|F(y)|^2+y^2|F(x)|^2).
\]
Here the extra \(a\) prevents a singular factor at the origin.
For the first term, \(x-ry\ge x/2\) and \(x-ry\ge y\),
so
\[
 \int_{2y}^{\infty} x^2 M_+(x,y)dx
                    \le 20e^{-y^2/2}w(y)
                    \le40w(y)/(1+y^2).
\]
Use \((x-ry)^2\ge x^2/8+y^2/2\) for the first bound.
For the second, \((rx-y)^2\ge x^2/10+y^2/4\) since
\(r\ge .95,\ y\le x/2\).
This gives
\[
 \int_0^{x/2} y^2 M_+(x,y)dy
       \le 2\sqrt\pi\,e^{-x^2/10}w(x)\le 20 w(x)/(1+x^2).
\]
The separated contribution counting both orders is at most
\(17280 b^2\mathcal D/u\).
Since \(d\le1/10\), the two contributions together satisfy
\(\mathcal U\le3000 b^2\mathcal D/d^{3/2}\).
Thus the entire quartic error divided by \(d\) is at most
\(24000(b/\kappa)^2\mathcal D/d^{3/2}=.041472\mathcal D\).
Combining with the pressure error gives
\(S_r(T)-S_r(A)\ge d\mathcal D/10\).
Since \(J=2d^{3/2}\int w|F|^2\), the lower bound on
\(\mathcal D\) gives (HW5). Constant widths have the common-pose
equality condition already used in (HW2).

## Combining small caps and the near-third cap

For every \(19/20\le r<1\), the single bound
\[
  \operatorname*{ess\,sup}_{t\ge0}\sqrt{1+t}\,|z(t)|
                      \le \frac{d^{3/4}}{4\cdot10^{10}}         \tag{HW6}
\]
implies \(S_r(T)-S_r(A)\ge\sqrt d\,J/3\).
Every width law satisfying (HW6) is allowed, including measurable
profiles with arbitrarily many radial jumps and arbitrary angular
assignments. Equality of the stabilities forces the regular simplex.
The admissible weighted amplitude at \(r=.995\) is over 390 times
that in (HW4). The improvement comes from using the circular score
path for the caps that carry the leading angular concentration
term, while requiring the close-width argument only for larger caps.

Use \(b=d^{3/4}/(4\cdot10^{10})\), \(m=1/3-b\),
\(\tau=\sqrt d/12000\), \(c_*=m-\tau\) and
\(\kappa=\tau^{3/2}/500\). For two radii write
\(D=|z(t)-z(s)|\) and let \(c_0=\operatorname{osc}(z(t)-z(s))\),
the largest coordinate minus the smallest. Take \(c_h=1/30\).
For \(c\in[c_0,c_h]\), use
[(CA1)](THREE_CELL_CAP_ACTION.md#an-explicit-two-circle-comparison)
with its parameters \(b=\theta=1/3\).
The available width floor is \(m>3/10>(17/2)c_h\).
The score-path result gives sharp cap loss at least \(D^2/12\).
For \(c\in[c_h,c_*]\) use [(UC6)](THREE_CELL_SCALE_UNIFORM_CAP_COMPATIBILITY.md#a-cap-reaching-within-a-variable-distance-of-one-third).
Indeed the coordinate difference is bounded by the norm \(D\le2b\),
and \(2b\le\kappa c_h\). The latter inequality follows from
\((15000)^2(12000)^3 < (2\cdot10^{10})^2\).
Also \(c_0\le \sqrt2 D\le c_h\), and \(c_h<c_*\).

Integrate the two adjacent cap ranges against the layer cake
of the angular kernel \(e^{a\cos(2\pi x)}\). Both ranges charge
the same two actual angular slices. The combined loss is at least
\[
 \frac{D^2}{12}
   \bigl[e^{a\cos(2\pi c_0)}-e^{a\cos(2\pi c_*)}\bigr]
 \ \ge\ \frac{D^2}{12}
   \bigl[e^a(1-4\pi^2 aD^2)-e^{a\cos(2\pi c_*)}\bigr].
                                                               \tag{HW7}
\]
The right inequality follows from \(c_0^2\le2D^2\),
\(\cos u\ge1-u^2/2\) and \(e^{-s}\ge1-s\).
In the comparison with the compatible quadratic form \(Q\),
the pressure cost in the proof of (HW5) remains at most
\(576(b+\tau)d\,\mathcal D/\sqrt d<.049d\mathcal D\).
For the nonlinear cost, combine (HW7) with the aligned Taylor
factor \(e^a(1-\pi^2 a D^2/12)\). The coefficient of the
quartic integral is at most \(\pi^2/48+\pi^2/3<4\).
The radius split in (HW5) pays this integral, divided by \(d\),
by \(12000b^2\mathcal D/d^{3/2}\).
Thus the nonlinear cost divided by \(d\) is at most
\(48000b^2\mathcal D/d^{3/2}<.001\mathcal D\).
Since \(Q\le-d\mathcal D/5\), the gain is at most
\(-.15d\mathcal D\). The even-OU gap gives
\(.15d\mathcal D\ge(9\sqrt\pi/40)\sqrt d\,J>\sqrt d\,J/3\)
for nonzero widths. Use the same common-pose equality argument
for constant widths.
