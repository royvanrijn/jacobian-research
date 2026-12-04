# An explicit global bound for same-angle radial mismatch

Fix \(1/2\le\rho<1\), set \(e=\sqrt{2(1-\rho)}\), and let \(A\)
be a balanced planar three-cell partition. Choose an aligned
simplex \(T\). Write \(N_\rho(A)=1-S_\rho(A)\) and set
\[
 \Delta_2=\int(1+|x|^2)\sum_i|1_{A_i}(x)-1_{T_i}(x)|\,d\gamma_2(x),
 \qquad
 \tau={2\over e}\bigl(N_\rho(A)-N_\rho(T)\bigr)_+.
\]
For \(P_\rho\) the joint law of the two radii, define
\[
 {\cal R}_\rho(A)=\int\|F_R-F_S\|_{L^1(\sigma;\ell^1)}\,dP_\rho(R,S).
\]
If
\[
 \delta=\max\{e^{2/5},\Delta_2^{1/4},\sqrt{\tau}\}\le1/4,
\]
then
\[
                       {\cal R}_\rho(A)<3100\,e\,\delta .
                                                               \tag{QNC1}
\]
There are no annular or exterior hypotheses. With the ordinary
Gaussian label distance \(\Delta=\int\sum_i|1_{A_i}-1_{T_i}|\,d\gamma_2\),
one may substitute
\(\Delta_2\le\Delta(3+2\log(2/\Delta))\), with value zero at \(\Delta=0\).
Indeed the pointwise distance is bounded by two and \(|X|^2/2\)
has exponential law. Integrate \(H|x|^2\), for the pointwise
distance \(H\), by bounding its contribution above the threshold
\(c=2\log(2/\Delta)\) with \(2\int (|x|^2-c)_+d\gamma_2(x)\).
The threshold and the excess contribute \(c\Delta\) and \(2\Delta\),
respectively.

## A global angular window

Use the normalized circle angle \(t\). In the
[angular triangle inequality (NC3)](THREE_CELL_NOISE_SCALE_ANGULAR_COHERENCE.md)
choose
\[
 \ell=\delta\min\{1/4,(2\pi\sqrt\kappa)^{-1}\},
 \qquad \kappa={\rho RS\over 1-\rho^2}.
\]
The conditional angular density satisfies
\[
 \ell\inf_{|t|\le\ell}k_\kappa(t)\ge 3\delta/20.
\]
For \(\kappa\le4/\pi^2\), use \(I_0(\kappa)\le e^\kappa\)
and \(\cos(2\pi t)\ge0\). For larger \(\kappa\), use
\(I_0(\kappa)\le e^\kappa\sqrt{\pi/(8\kappa)}\) and
\(\kappa(1-\cos(2\pi\ell))\le\delta^2/2\).

Let \(W=(X+Y)/2\) and \(Z=(Y-X)/e\). They are independent,
with \(W\sim N(0,a^2 I_2)\), \(a^2=1-e^2/4\), and
\(Z\sim N(0,I_2)\).
On the small-angle event the radian angle \(h=2\pi t\)
satisfies \(|h|\le \delta/\sqrt\kappa\) and \(|h|\le\pi/8\).
Also \(|W|\ge\sqrt{RS}\cos(h/2)\). The determinant identity
\(\det(X,Y)=e\det(W,Z)\) therefore gives
\[
 |Z\cdot e_\theta(W)|
 \le {\delta\over\cos(h/2)}
                    \sqrt{{1+\rho\over2\rho}}<2\delta.
\]
Write \(E_{2\delta}\) for this last event and
\(d\Lambda_{A,e}(w,z)=e^{-1}\sum_i|1_{A_i}(w+ez/2)-
1_{A_i}(w-ez/2)|\,d\gamma_a(w)d\gamma_2(z)\).
Multiplying (NC3) by the conditional lower density on its
angular window and integrating proves
\[
 {\cal R}_\rho(A)/e\le {50\over3\delta}\Lambda_{A,e}(E_{2\delta}).
                                                               \tag{QNC2}
\]
The same argument covers all radii in one estimate.

## A calibration with the exact finite-segment signs

Set \(m=4\delta^2\) and \(q_\delta(r)=\max\{\delta,\delta^2/r\}\).
Let \(g_\delta(w,z)\) be the clipping to \([0,1]\) of
\(|z\cdot e_\theta(w)|/(2q_\delta(|w|))-1\).
Then \(g_\delta=0\) on \(E_{2\delta}\), and it equals one
when \(|z\cdot e_\theta(w)|\ge4q_\delta(|w|)\).
Multiply it by a radial cutoff that is zero on \(|w|\le m\),
linear up to \(2m\), and one thereafter.
For each reference ray \(\ell\), use a unit angular bump equal
to one within angle \(1/5\) of the ray and decreasing linearly
to zero at angle \(2/5\). These bumps have disjoint supports.
For each label \(i\), sum its two incident bumps with the signs
\(\operatorname{sgn}(z\cdot n_{i,\ell})\), where \(n_{i,\ell}\)
is the inward normal to label \(i\).
Multiply by the preceding radial cutoff and \(g_\delta\) to
obtain a signed test \(B_i(w,z)\) with \(|B_i|\le g_\delta\).
The values at the origin are zero.

For a partition \(D\), put
\[
 J(D)={1\over e}\sum_i\mathbb E_Z
   \int \phi_a(w)B_i(w,Z)
   [1_{D_i}(w+eZ/2)-1_{D_i}(w-eZ/2)]\,dw.
\]
Then \(\Lambda_{A,e}(g_\delta)\ge J(A)\).

Consider the reference partition. If \(|z|\le m/(4e)\)
and \(|w|\ge m\), a crossing segment can meet only one
simplex ray. The angle of \(w\) from that ray is at most
\(\arcsin(1/8)<1/5\), and the corresponding test signs agree
exactly with the indicator differences. This avoids
differentiating a limit interface or estimating a Taylor
remainder in the reference energy.

For any segment crossing ray \(\ell\), put \(n=n_\ell\)
for its angular normal and \(t=w\cdot\tau_\ell\) for the
coordinate along the ray. Then \(|w\cdot n|\le e|z\cdot n|/2\).
In the short-segment region just described, \(t\ge m/2\).
If \(g_\delta<1\), the difference between the two angular
normals is at most \(2|w\cdot n|/|w|\). Hence
\[
 |z\cdot n|\le4q_\delta(|w|)+(e|z|/m)|z\cdot n|
             <6\max\{\delta,\delta^2/t\}.
\]
Here the normal can be chosen with either sign, since all
the inequalities use its absolute value.

The cut indicator is bounded by the sum of the three
crossing indicators for the entire lines of the rays.
Conditionally on \(z\), the \(w\)-strip of ray \(\ell\)
has normal width at most \(e|z\cdot n_\ell|\).
The one-dimensional density of \(W\) is at most \(1/2\),
so its contribution to \(\Lambda_{T,e}\),
including the label-distance factor two, is at most
\(|z\cdot n_\ell|\) times the tangential Gaussian probability.
It follows that the reference energy for \(|w|\le2m\)
is at most \(6m\). The omitted short-segment energy from
\(g_\delta<1\) and \(|w|\ge m\) is at most
\[
 3\cdot36\sup\phi_1^{(1)}
       \int_{m/2}^\infty \phi_a^{(1)}(t)
                        (\delta^2+\delta^4/t^2)\,dt
 \le 34\delta^2.
\]
Here \(\mathbb E|Z_1|1_{\{|Z_1|\le b\}}\le b^2\sup\phi_1^{(1)}\)
and the remaining tangential integral is at most
\(\delta^2/2+\delta^4/m=3\delta^2/4\).
The long-segment contribution, including the possible
wrong test sign, costs at most
\(6\mathbb E[|Z|1_{\{|Z|>m/(4e)\}}]\le114(4e/m)^4\),
using \(\mathbb E|Z|^5<19\).
In summary,
\[
 J(T)\ge \Lambda_{T,e}(1)-6m-34\delta^2-114(4e/m)^4 .
                                                               \tag{QNC3}
\]

## Move the difference quotient onto the test

At radii at least \(m\),
\(|\nabla_w g_\delta|\le |z|/(r q_\delta(r))\le|z|/\delta^2\).
The angular and radial bumps together have gradient at
most \(6/m\), so
\[
 |\nabla_w(\phi_a B_i)|
 \le \phi_a(w)\left({4|w|\over3}+{3/2+|z|\over\delta^2}\right).
\]
These Lipschitz bounds hold almost everywhere and suffice
for integration of a difference along a segment.
Move the finite differences in \(J(A)-J(T)\) onto
\(\phi_a B_i\), and integrate this derivative along each
segment. At parameter \(|s|\le1/2\) on that segment,
condition on \(X=W-seZ=x\).
Its marginal has variance \(b^2=a^2+s^2e^2\in[3/4,1]\)
and density at most \(4\phi_1(x)/3\).
Conditionally on \(x\), \(Z\) has covariance at most \(I_2\)
and mean of norm at most \(2|x|/3\).
Thus
\(\mathbb E|Z|\), \(\mathbb E|Z|^2\) are at most
\(2(1+|x|^2)\).
Also \(|W|\le|x|+e|Z|/2\) yields
\(\mathbb E|Z||W|\le(5/2)(1+|x|^2)\).
The above derivative bound now gives
\[
                     |J(A)-J(T)|\le12\Delta_2/\delta^2 .
                                                               \tag{QNC4}
\]
This change of measure is what avoids any exterior Gaussian
cutoff in the quantitative estimate.

Finally,
\(\Lambda_{A,e}(E_{2\delta})\le\Lambda_{A,e}(1)-J(A)\)
and \(\Lambda_{A,e}(1)-\Lambda_{T,e}(1)\le\tau\).
Using (QNC3)–(QNC4) and \(m=4\delta^2\) gives
\[
 \Lambda_{A,e}(E_{2\delta})
 \le\tau+58\delta^2+114(e/\delta^2)^4+12\Delta_2/\delta^2
 \le185\delta^2 .
\]
Together with (QNC2) this proves (QNC1).
The result supplies a polynomial rate from any quantitative
macroscopic localization estimate. It controls the average
noise-scale radial mismatch and does not by itself give uniform
pointwise interface charts or simplex optimality.
