# A larger directed ball for the diagonal–variance comparison

For \(197/250\le r\le4/5\), use \(J=12,N=8\) in (DV6). Write the
bound as \(-\int A+|\int F|^2\), with \(A=-H_r\) and \(F=F_r\) as in
(DV8), and use \(d\nu=e^{-t}dt\) for the radial integrals. For every
nonzero proposed feature moment \(v\) with \(|v|\le3/500\), there is a
constant balance price such that
\[
  \int\max_{p\in\Delta_3}[-A(t,p)+2v\cdot F(t,p)-\xi\cdot(p-b)]\,d\nu
  < \tfrac{497}{500}|v|^2,\qquad b=(1,1,1)/3.
\]
Thus (DV8) needs no subdivision in this ball. A certificate for the
rest of the feasible moment region remains open.
[Diagonal–variance comparison](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [Weighted local comparison and its pointwise estimates](THREE_CELL_WEIGHTED_DV6_LOCAL_BASIN.md)

## Restricting widths within the positive support region

Put \(s_0=3/500\), \(z=p-b\), and \(w(t)=\min(\sqrt t,1)\). For
a proposed moment \(v=s\hat v\), \(0<s\le s_0\), center the linearized
feature \(U_r\) of (LB4) by a constant shift \(\beta\) with
\(\|\beta\|<1\). Each angular component of that shift is lifted in
its unit derivative direction. This keeps the shift norm and sets
the price \(\xi\) by requiring
\(\xi\cdot z=2v\cdot(\beta\otimes z)\). Decompose \(F\) as its
linearized feature and a Taylor error \(e\), where
\(\|e\|^2\le P(t)|z|^4\) by the estimate preceding (LB5).
At \(z\ne0\) the priced local expression is at most
\[
 -\left[\frac{A}{|z|^2}-2s_0\sqrt{P(t)}\right]|z|^2
       +2s\,\hat v\cdot((U_r-\beta)\otimes z).                     \tag{AB1}
\]
The equal widths give zero. On each radial cell, suppose \(q>0\)
bounds the bracket in (AB1) divided by \(w\) from below at every
positive-support point. Such a point then satisfies
\[
 |z| < \frac{2s_0(\|U_r\|+1)}{wq}.                               \tag{AB2}
\]
Start from (LB2)–(LB3) and \(A/|z|^2\ge0.15w\) to get the first bound
for \(q\), subtracting an upper bound for \(2s_0\sqrt P/w\). On the
cells beginning at \(x\ge1\) the right side of (LB3) is decreasing,
and the argument for the shift bound holds for every \(x>0\).
The checker verifies the initial lower denominator is positive
on every cell.

Improve \(q\) using (AB2) before taking an upper bound for the
support. Write \(m\) for the upper bound in (AB2) on a radial cell.
If \(m<1/6\), the width paths \(b+\theta z_i\) have cosines at most
\(c=\cos(2\pi(b-m))\). When \(m<1/12\) use the bound for
\(\partial_c K_x(c)\) at nonpositive \(c\) in (LB4). If \(1/12\le
m<1/6\), use instead
\[
 \sup_{c_1\le c}\partial_{c_1} K_x(c_1)
       \le 4\sqrt{\pi x}\,(c^2x+1/2)e^{-x+c^2x}.
\]
This follows from (DV1) by differentiating, putting \(\sqrt u=y\),
completing the square at \(y=c\sqrt x\) and integrating the
nonnegative quadratic times a Gaussian over the real line.
The arc diagonal loss from (LB1) is bounded by \(2\pi m/3\) times
this derivative. The variance-diagonal losses use the
\(|m_{\mathrm{ang}}|\pi |z_i|^3/2\) and
\((m_{\mathrm{ang}}\pi)^2|z_i|^4/3\) estimates from (LB4), where
\(m_{\mathrm{ang}}\) denotes the angular frequency. Here divide
these losses by \(|z|^2\), then bound the remaining amplitudes by
\(m\). Subtract these losses and \(2s_0\sqrt P\) from the lower
Hessian diagonal \(D_0\), and divide by \(w\).
The maximum of this new lower denominator and the previous one
can replace \(q\). Perform up to three such updates per cell.
The first cell and the last half-line use only the global estimates.

For every cell, the bound holds whenever the local expression is
positive, which is sufficient because the equal width has value
zero. Thus completing the square in (AB1) gives a support upper bound
\[
  s^2\,\hat v^{\mathsf T}\!
  \left[\int\frac{(U_r-\beta)(U_r-\beta)^{\mathsf T}\otimes I_3}
                   {wq}\,d\nu\right]\hat v.                     \tag{AB3}
\]
The matrix is understood in the linearized feature coordinates.
Orthogonal angular directions have no linear part in this bound.

## Directed inverse-denominator comparison

Use lower constants \(q\) in cells of width \(1/100\) in \(u=\sqrt t\),
including a last half-line \(u\ge8\). The verifier uses
\(1-e^{-x}\ge(1-e^{-x_{\min}})\) in interior cells, alongside
the lower bound from (LB1) near the origin. It bounds every
Laguerre polynomial by its shifted Taylor coefficients in the
cell midpoint. Bounds on the other Gaussian functions use
separate endpoints of the monomial factors and decaying exponentials.
On the last half-line the angular terms in the Taylor remainder
decrease, so its initial endpoint gives the upper bound.

For each of 48 rate slabs of width \(1/4000\), freeze the linear
probes with radial weights at the right endpoint and angular weights
at the midpoint. Compute the centered covariance of these frozen
probes with inverse weight \(1/(wq)\) as in (LB4), using the explicit
Gaussian moment recurrence. The shift chosen this way is scaled by
\((r/r_{\mathrm{hi}})^j\) in radial component \(j\), with its angular
coordinates fixed. Its norm is less than one for every slab,
justifying the price cap used in (AB2). The same endpoint
Hilbert–Schmidt derivative correction as in (LB4) handles angular
variation in the slab. The largest upper bound for the covariance
in (AB3) is below \(0.993117\). Thus the support inequality holds
throughout the ball.

## Consequence for weighted profile distance

The full moments satisfy
\[
 \left|\int F\right|^2 \le 17\int w|p-b|^2 .
\]
For the radial coordinates use
\(\int L_j^2/w\,d\nu\le2\) from (DV5), giving trace at most
\(2r_{\mathrm{hi}}^2/(1-r_{\mathrm{hi}}^2)\).
For the angular coordinates use \(|a_m(p_i)-a_m(b)|\le|z_i|\)
and \(1/w\le1+t^{-1/2}\). The angular trace bound is
\[
  \sum_{n=1}^8 \frac{(2r_{\mathrm{hi}}/d_{\mathrm{hi}})^n}{d_{\mathrm{hi}} n!}
       \left[\frac{\Gamma(n+1)}{B^{n+1}}
                 +\frac{\Gamma(n+1/2)}{B^{n+1/2}}\right],\qquad
  B=1+2r_{\mathrm{lo}}^2/(1-r_{\mathrm{lo}}^2),\quad
  d_{\mathrm{hi}}=1-r_{\mathrm{hi}}^2 .
\]
These two trace bounds sum to less than \(16.236\). Therefore a
balanced profile with \(E=\int w|p-b|^2\le2\cdot10^{-6}\) has
\(|\int F|\le3/500\). Insert \(v=\int F\) in the support inequality.
It yields \(\int A\ge(503/500)|\int F|^2\), and hence (DV6) is
at most \(-(3/503)\int A\le-E/1200\). The case \(v=0\) follows
directly from the positive pointwise cost lower bound.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_adaptive_dv6_moment_ball.py

[Directed checker](check_three_cell_adaptive_dv6_moment_ball.py)
