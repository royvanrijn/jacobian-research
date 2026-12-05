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
