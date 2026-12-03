# Price-adjusted repair for the tangential near-one comparison

The tangential pinning comparison (TD1), the tapered shell, and
the repair bound below compose to give unrestricted balanced
three-cell Gaussian optimality and uniqueness for
\[
                 1-\tfrac12\,10^{-1530}\ \le\ \rho<1 .
\]
This retains the existing microscopic launch radius and the
final chart tolerances.

## Quadratic volume repair in a bounded physical ball

Let \(A\) be an actual balanced planar Gaussian maximizer,
\(0<e\le10^{-8}\), \(\rho=1-e^2/2\), and \(a^2=1-e^2/4\).
Let \(\beta\) be its centered stationary price with
\(\|\beta\|_2\le e\), using \(D S=2\beta\cdot D\boldsymbol{\gamma}\).
For an ordinary replacement \(V\) inside a physical
\(B_b(x_0)\), assume \(b\le10^{-17}\) and \(|x_0|<1/2\).
Write \(\Delta=\boldsymbol{\gamma}(V)-\boldsymbol{\gamma}(A)\),
\(m_\gamma=\gamma(V\ne A)\), and let \(m\) be the changed
Lebesgue area in noise coordinates centered at \(x_0\).
The exact weighted gain \(G_W(u,V)\) uses normalization
by \(e^2\phi_a^{(2)}(x_0)\) as in (WP3) and (TG3). Then
\[
 G_W(u,V)\le
      \frac{2\beta\cdot\Delta}{e^2\phi_a^{(2)}(x_0)}
      +2\cdot10^{30}e^3m^2
 \le 6\|\beta\|_2m +2\cdot10^{30}e^3m^2 . \tag{PR1}
\]
The bound holds even when the noise-coordinate radius \(b/e\)
is large.

Use the volume fields \(V_j\) of (UR1), the affine maps
\(\Phi_{t\theta}(x)=x+tV_\theta(x)\), and its exact correcting
parameter \(\theta\) for \(V\). Write \(h=|\theta|\) and
\(B_0=10^{10}\) for the field norm constant of (UR1).
Then \(h\le 8\sqrt2\,m_\gamma\) and \(B_0h\le10^{-20}\).
Because both fields and their derivatives vanish on \(B_b(x_0)\),
the volume increments for \(A\) and \(V\) under the correcting
map are identical. In particular these increments at \(t=1\)
are exactly \(-\Delta\).

For a pair of physical endpoints, put \(q=(x+y)/2\) and
\(z=(y-x)/e\). Under the affine parameter path, their midpoint
and their displacement are affine in \(t\), and
\(|q'|\le B_0h\), \(|z'|\le B_0h|z|\).
Let \(P_t\) be the pulled-back Gaussian pair density including
both determinants, and \(L_t=\log P_t\). The log Gaussian factors
have second derivative
\(-|q'|^2/a^2-|z'|^2\). The log determinant term at \(x\) has
second derivative
\(-\operatorname{tr}([(I+tDV_\theta(x))^{-1}DV_\theta(x)]^2)\).
Its absolute value is at most \(8B_0^2h^2\), since the inverse
matrix has norm at most two and the dimension is two.
The same bound holds at the other endpoint. Thus
\[
 |L_t''|\le (18+|z|^2)B_0^2h^2 .
\]
Use the (UR2) proof bounds
\[
 |L_t'|\le(40+4|z|^2)B_0h,\qquad
 P_t\le32e^{-|z|^2/4}p_{2e}(x,y)
\]
where one endpoint is in the field support.
Since \(\sup_{v\ge0}(1+v)^2e^{-v/4}\le64\), differentiation of
\(P_t''=[L_t''+(L_t')^2]P_t\) gives
\[
 |P_t''|\le 10^7 B_0^2h^2\,p_{2e}.
\]
It vanishes off the pairs with an endpoint in the support.
This justifies integration against fixed unweighted
disagreement indicators without a smoothness hypothesis on
the interfaces. The widened disagreement of \(A\) is at most
\(3e\) by the rotation chain in (UR2), so the second derivative
of \(N_\rho(\Phi_{t\theta}A)\) is at most \(3\cdot10^7 B_0^2h^2e\)
in magnitude. The bound \(10^4B_0^2\) on the volume Hessian in
(UR1) applies to \(A\) along the same path.

The first derivative of \(N_\rho+2\beta\cdot\boldsymbol{\gamma}\)
along this path at \(A\) vanishes by stationarity. Its second
derivative has magnitude below \(4\cdot10^7 B_0^2h^2e\),
using \(\|\beta\|_2\le e\). Integration therefore bounds its
repair error at \(A\) by \(2\cdot10^7 B_0^2h^2e\).
To transfer the repair estimate to \(V\), the difference
between the \(A\) and \(V\) disagreement integrands is supported
on pairs with an endpoint in the change. The derivative in
(UR2) has an endpoint in the remote repair supports.
The two sets are disjoint, so only pairs joining them occur.
The conditional widened probability bound of (UR2) is at
most \(e\). Applying (UR2) in both pair orders bounds the
cut error in transferring the repair by
\(2\cdot10^6 B_0h e m_\gamma\). The mass increment is exact
and the same at \(A\) and \(V\), so there is no corresponding
price error.

The corrected competitor is balanced and has ordered Gaussian
disagreement at least \(N_\rho(A)\). Reinstating the price term
for the exact mass increment \(-\Delta\) gives the upper bound
\[
 N_\rho(A)-N_\rho(V)
 \le 2\beta\cdot\Delta
      +2\cdot10^7B_0^2h^2e+2\cdot10^6B_0h e m_\gamma .
\]
The marginal-to-midpoint density bound
\(m_\gamma\le 2e^2\phi_a^{(2)}(x_0)m\) is the same as in (TG3).
It follows by bounding the marginal density on the physical
ball against the midpoint density at its center, with
\(b\le10^{-17}\) and \(e(1+|x_0|)\le10^{-6}\).
The normalizing factors in the two-dimensional density ratio
are at most one. For the exponent the variance discrepancy
is at most \(e^2|x_0|^2/(8a^2)\) and the spatial discrepancy at
most \(b|x_0|\). The bound \(|x_0|<1/2\) gives the desired
factor two and the (UR2) condition \(e(1+|x_0|)\le10^{-6}\).
Now \(h\le8\sqrt2 m_\gamma\), \(|\Delta|\le\sqrt2m_\gamma\),
and \(\phi_a^{(2)}(x_0)<1\).
Divide by \(e^2\phi_a^{(2)}(x_0)\).
The quadratic constant is bounded by
\[
 4\left[2\cdot10^7 B_0^2\cdot128
                 +2\cdot10^6B_0\cdot12\right]
 <2\cdot10^{30},
\]
which proves (PR1), with the exact sign of the linear price.
The tapered competitor itself needs no local volume-fitting
hypothesis. This comparison uses the same ordinary V of (TG3)
and the two independent exact volume corrections outside its
change ball.

## The composed noise threshold

The existing tangential composition gives the result for
\(e\le10^{-779}\). On the intervening decades through
\(e=10^{-765}\), the same coarse rounding gives
\(d\le3\cdot10^{133}\sqrt e<10^{-249}\) and
\(\sqrt d<4\cdot10^{-125}\). Keep the physical patches
\(\ell_c=10^{-100}\) and \(\ell_f=3\cdot10^{-58}\).
For the outer chart it suffices to use the normal alignment
on \(B_{22.511}\), with the depth test on \(B_{22.512}\).
The density on \(B_{22.513}\) is at least \(10^{-111}\):
\[
 (22.513)^2/2+37/20<111(23/10),\qquad
 2\pi<44/7<e^{37/20},\qquad e^{23/10}<10 .
\]
The exact routine tests these bounds and the same two
normal-alignment area tests of (AA1).
The \(16\ell_f+d_f\) margins for the physical fitting windows
remain in the depth-test radius, and the density and
orientation-test balls remain in the density radius.

The graph continuation has its far normal segment at
\(s=22.51\). In the frame of the actual junction, its
norm is bounded by \(22.51+4d_f+5|p|\) on that segment, and
\(|p|\le2d_c\) remains valid by the near phase test.
Thus the segment and the whole continued binary graph
lie in \(B_{22.511}\). The required annular rectangles after
shift and gauge rotation are contained in \(B_{22.509}\):
the last tangent coordinate is \(22.5\), the normal
half-width is \(9/16\), and the shifts are bounded by \(2d_f\).
At every point of \(B_{22.509}\) the outgoing tangent
coordinate in the junction frame is less than \(22.51\).
The same unique far zero therefore identifies all the
active ties required in the annular comparison. The short
graphs near the junction, the label tests at radius \(18\),
and the separate exterior confinement remain in their
previous scopes.

Keep the launch \(R=(401/100)10^{469}\) and use shell
selection scale \(10^{265}\), half-width \(10^{264}\),
taper length \(10^{263}\) and displacement cutoff
\(D=1000\). The larger shell and its taper remain within
the same binary launch window and meet the geometric
separation bounds of (TG3). The retained pinned cluster
\(U\ne Y\) and the tapered competitor \(V\ne u\) have
common mismatch area \(m\) and are supported in
\(B_Q(v)\), \(Q=21R/80\). Use (PR1) for the comparison
from \(u\) to \(V\) at the fitted apex \(v\).
The physical repair ball of radius \(3eR\) satisfies
\(3eR\le10^{-17}\) and the physical apex lies in \(B_{1/2}\).
The centered price from (CF4) meets the bound \(\|\beta\|_2\le e\).

Let \(\varepsilon_w\) be the error coefficient in (TD1).
Combining (TD1), (TG3), and (PR1) gives
\[
 \tfrac34 J(U)\le A_{\rm gl}
      +[6\|\beta\|_2+\varepsilon_w+8e^{-D^2/2}]m
      +2\cdot10^{30}e^3m^2 .
\]
The actual support radius gives
\(m\le0.97\cdot10^{707}\sqrt J\) by (QJ6).
The quadratic term absorbs less than \(J/4\).
The checker bounds the remaining linear coefficient
after absorption by \(10^{-65}(51\cdot10^{-54})\), and
\(2A_{\rm gl}\) by \(10^{-6}(51\cdot10^{-54})^2\).
Consequently \(\sqrt J<51\cdot10^{-54}\), which gives the
same common model fit on the radius-\(10^8\) observation
disks by the estimate after (BW3). This again supplies the
original chart tolerance, the exterior confinement and the
relative comparison (R23). All changed noise inequalities
hold at the largest noise length and improve when it
decreases. The Gaussian-to-low-influence voting transfer
has the same scope as in (TD1).

~~~sh
python3 research/plurality-stability/check_three_cell_near_one_price_adjusted_repair.py
~~~

[Exact scalar checker](check_three_cell_near_one_price_adjusted_repair.py)
· [Uniform repair and pulled-back density, UR1–UR2](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md)
· [Tangential midpoint comparison, TD1](THREE_CELL_NEAR_ONE_TANGENTIAL_WEIGHT.md)
· [Tapered shell, TG3](THREE_CELL_NEAR_ONE_TAPERED_SHELL.md)
· [Quadratic core and exterior comparison, R23](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
