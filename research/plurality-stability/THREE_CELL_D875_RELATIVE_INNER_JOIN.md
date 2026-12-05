# A relative chord for small D875 moments through \(881/1000\)

For every \(r\in[.8803,.881]\), a nonconstant balanced width profile
with \(|\beta|\le.020\) has strictly smaller aligned-arc stability
than the simplex. Here \(\beta\) is the same fixed D875 moment at all
rates. The result uses the new endpoint inner comparison and a
relative correlation curvature bound. It leaves the exterior moment
region \(|\beta|>.020\) on this slab open.
[Endpoint inner comparison](THREE_CELL_D875_MULTIPHASE_INNER.md)

## Angular derivative of the simplex score

Write \(R=\sqrt{2t}\), \(\eta(r)=r/\sqrt{1-r^2}\), \(U=\eta(r)R\).
A simplex sector centered at angle zero has half-angle \(\pi/3\).
Its smoothed score at \((R,\theta)\) is the probability that a
standard planar Gaussian with mean \(U(\cos\theta,\sin\theta)\)
lies in the sector. Denote the probability by \(K_r(R,\theta)\).
Differentiating a rotation of the sector expresses
\(\partial_\theta K_r\) as the difference of the Gaussian integrals
\(\int_0^\infty s\phi_2(s\omega-U(\cos\theta,\sin\theta))\,ds\)
on its two boundary rays. If \(c=\omega\cdot(\cos\theta,\sin\theta)\),
this integral is
\[
  \frac{e^{-U^2/2}}{2\pi}+F_c(U),\qquad
  F_c(U)=cU\phi(U\sqrt{1-c^2})\Phi(Uc).
\]
The common first term cancels. Put \(x=U\sqrt{1-c^2}\), \(y=Uc\).
Direct differentiation gives
\[
 \begin{aligned}
 F_c'(U)&=c\phi(x)\left[(1-x^2)\Phi(y)+y\phi(y)\right],\\
 UF_c''(U)&=c\phi(x)\left[(x^4-3x^2)\Phi(y)
                       +(2-2x^2-y^2)y\phi(y)\right].
 \end{aligned}
\]
Thus \(|F_c'|\le b_1 |c|\), \(|UF_c''|\le b_2|c|\), where
\[
 \begin{aligned}
 b_1&=\phi(0)(1+\phi(1)),\\
 b_2&=2\phi(1)+\phi(0)\max_y|(2-y^2)y\phi(y)|
                  +4\phi(1)\phi(\sqrt2).
 \end{aligned}
\]
For the quadratic Gaussian factor use
\(\sup_x|(1-x^2)\phi(x)|=\phi(0)\). For the quartic Gaussian
factor use \(\sup_x|(x^4-3x^2)\phi(x)|=2\phi(1)\).
The remaining one-variable maximum is at one of
\(y^2=(5\pm\sqrt{17})/2\), as follows by differentiating
\((2-y^2)y\phi(y)\) and using symmetry.

The sum of the absolute cosines for the two rays is at most
\(\sqrt3\), since the rays have angle \(2\pi/3\).
Using \(\eta''=3r/(1-r^2)^{5/2}\) and
\((\eta')^2/\eta=1/(r(1-r^2)^{5/2})\), the chain rule gives the
uniform envelope
\[
 |\partial_r^2\partial_\theta K_r(R,\theta)|
 \le R\,\sqrt3\,
 \frac{3b_1\cdot .881+b_2/.8803}{(1-.881^2)^{5/2}}
 = R\,b_{\rm ang}.
\]
It extends to \(R=0\) by continuity.

## Bound the relative curvature on any profile adverse in the slab

Let \(f_i\) be independently centered arc indicators with widths
\(p_i(t)\), let \(g_i\) be the simplex sector indicators, and set
\(z_i(t)=p_i(t)-1/3\). Write \(e_i=f_i-g_i\) and
\(X(r)=B_r(p)-S_r(T)\). The exact quadratic identity gives
\[
 X(r)= 2\sum_i\langle e_i,T_r g_i\rangle
                +\sum_i\langle e_i,T_r e_i\rangle .
\]
The last sum is convex in \(r>0\) by its nonnegative Hermite
weights. In the first sum each angular integral is
\(\pi^{-1}\int_{\pi/3}^{\pi p_i(t)}K_r(R,\theta)\,d\theta\).
Subtracting \(K_r(R,\pi/3)\) in every integral leaves their sum
unchanged since \(\sum_i z_i(t)=0\). The derivative envelope
then gives
\[
   X''(r)\ge-\pi b_{\rm ang}\int R|z(t)|^2\,d\nu(t).
\]
Gaussian derivative domination at each compact rate interval
justifies the differentiation under the integrals.

Use the sharp radial row \(d_*\) at \(.88\) and put
\(J=\int d_*|z|^2\,d\nu\). The Gram checker proves
\((c,\tau)=(.8724585,.68)\) for this row and the fixed D875
probe throughout \([.88,.881]\), with finite coefficient
\(.8723988\). The exact diagonal loss is at least \(J\), the
angular variance is nonnegative, and the radial energy is
at most \(cJ+\tau|\beta|^2\). If \(X\ge0\) anywhere in the
slab, therefore \(J\le\tau|\beta|^2/(1-c)\). This same \(J\)
depends on the profile and the fixed row, so the bound holds
when estimating \(X''\) throughout the slab.

For \(R\le5\) the checker bounds \(R/d_*\le5.468\) on each
radial panel. On \(R>5\), use \(|z|^2\le2/3\) and
\[
   \frac23\int_{25/2}^{\infty}\sqrt{2t}\,e^{-t}\,dt
       <.000012902 .
\]
As \(|\beta|\ge .008\), these estimates together give the
directed relative curvature bound \(X''(r)\ge-14628|\beta|^2\).
[Exact radial comparison and adverse-profile bound](THREE_CELL_RADIAL_ANGULAR_PRICES.md)

## Apply the relative chord

On the annulus \(.008\le|\beta|\le .020\), the refined \(.8803\)
replay uses the same thirteen endpoint witnesses and verifies
a relative deficit of at least \(.00087\). At \(.881\) the
endpoint witnesses give a relative deficit of at least \(.0013\).
For a hypothetical adverse profile divide \(X\) by the fixed
\(|\beta|^2\). The relative endpoint margins exceed the chord
requirement since
\[
  (\sqrt{.00087}+\sqrt{.0013})^2
       >\tfrac12\cdot14628\cdot(.881-.8803)^2 .
\]
Thus \(X<0\) throughout the slab for such a profile, a
contradiction. The companion small-ball certificate already
covers \(|\beta|\le.008\) directly on the same slab.
[Left endpoint witnesses](THREE_CELL_D875_ENDPOINT_JOIN.md)
· [Right replays and small ball](THREE_CELL_D875_MULTIPHASE_INNER.md)
· [Relative chord checker](check_three_cell_d875_relative_inner_join.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_relative_inner_join.py --replay-left
