# Two regions of the far corner through .920

Let \(T\) be the canonical worst first-moment triangle with vertices
\((.27280625,.205665625),(.28241875,.2123),(.2761234375,.2123)\).
Use the canonical fixed D900 and second .920 Laguerre probes,
with each centered label moment written as \((x_a,y_a-x_a,-y_a)\).
Define the affine function
\[
  \ell(-.002136)=.276,\qquad \ell(.156596)=.300.
\]
Every balanced measurable width profile with \((x_1,y_1)\in T\)
is strictly suboptimal throughout \([.892,.920]\) in either region:
\[
  y_2\le .196,\qquad y_2\ge\ell(x_2).
\]
The uniform aligned-arc deficits are greater than .00088 and
.00015 respectively. The [binary cap](THREE_CELL_D900_BINARY_CAP.md) handles the part
\(y_1\ge.21175\) of each region and currently reaches to \(.21035\). The new price comparisons apply
on \(T_0=T\cap\{y_1\le.21175\}\). The [complete two-probe comparison](THREE_CELL_D900_CORNER_COMPLETE_0920.md) now also covers the middle between the two wings.

## Directed conditional head support

The centered probes have zero ordinary mean. Consequently any
linear functional \(q\cdot m\), \(m=(x_1,y_1,x_2,y_2)\),
is the sum of three fixed radial label prices evaluated at
\(p(t)\). For arbitrary \(\zeta=(\zeta_1,\zeta_2)\) in the two
physical probe-coordinate pairs and \(\xi\in\mathbb R^3\), use
\[
 \sup_{\substack{m_1\in T_0\\ m_2\in W}}q\cdot m
 \le \max_{m_1\in T_0}\zeta_1\cdot m_1
    +\max_{m_2\in W}\zeta_2\cdot m_2
    +\frac{\sum_i\xi_i}{3}
    +\int \max_{1\le i\le3} P_i(t)\,d\nu(t).
\]
The three polynomials \(P_i\) are the label prices for
\(q-\zeta\) minus the balance prices \(\xi_i\). For example the
coefficient of \(\phi_a\) is \(q_{a,x}-\zeta_{a,x}\) in label 1,
zero in label 2, and \(-(q_{a,y}-\zeta_{a,y})\) in label 3.
Drop the second max term when \(\zeta_2=0\). The bound follows
pointwise from the width simplex and the ordinary quotas.

The rational dual prices came from numerical width LPs. The
verification computes the upper envelope of the exact rational
Laguerre polynomials on \([0,40]\). On each radial interval it
checks dominance by directed interval evaluation of pairwise
differences in midpoint coordinates. It integrates the winning
polynomial by its exponential primitive whenever dominance is
verified. It splits the other intervals and uses a pointwise
interval upper bound at the limiting depth. On \([40,\infty)\)
Cauchy–Schwarz bounds the integral of each absolute polynomial
price by \(e^{-20}\) times its Laguerre coefficient norm. The sum
of the coefficient \(\ell^1\) norms bounds the sum of those norms.
The constant balance contribution is at most
\(e^{-40}\max_i|\xi_i|\). Thus the bound allows the winning label
to change anywhere on the tail. The same calculation applies to
arbitrary measurable widths.

In particular, on all of \(T_0\) the checked bounds imply
\[
  -.002136 \le x_2\le .156596,\qquad
  .164082\le y_2\le .311215.
\]

## Upper wing

Use the canonical .920 full joint price. Its intercept and
coefficients are independent of the moment region, since the
support integral used the entire width triangle. Put the
second moment in the trapezoid with vertical edges at
\(-.002136,.156596\), top .311215, and bottom \(\ell(x_2)\).
The exact price is convex in both probe moments jointly.
The twelve vertices of the product with \(T_0\) therefore
give a sufficient upper bound. The checked worst value
is smaller than \(-.00016\).

## Lower wing

Use the same directed joint inverse-Gram shapes as the
canonical two-probe price. A fresh balanced dyadic residual
template and angular-variance prices were fitted for the
lower wing. The new directed angular intercept is
\(3.984681556403164\) to displayed precision, with the
complete width triangle in the local support.

Divide the second rectangle
\([-.002136,.156596]\times[.16,.196]\) into five equal parts
in \(x_2\) and three in \(y_2\). For each subcell \(W\), write
the price as \(C+F(m)+a\cdot m\) with \(F\) positive
semidefinite quadratic. Use the center \(m_0\) of the
coordinate bounding rectangle of \(T_0\times W\).
The exact Taylor identity has residual \(F(m-m_0)\), bounded
above by its maximum on the vertices of \(T_0\times W\).
The remaining affine price is bounded by the conditional
head support above. This retains the relation between the
four coordinates in each subcell. The directed worst upper
on the complete fifteen-cell cover is less than \(-.001\).

## Continuous join and replay

At .892 the same canonical far-corner raw price gives
deficit greater than .00278 on all of \(T\).
The canonical joint-moment band proof bounds the simplex
curvature by \(7.5\), and the fixed-profile aligned value is
convex in the rate. The quadratic chord charge is .00294;
using the opposite reserves .00016 and .001 in the two
wings gives the stated continuous strict deficits.

Replay the four exact head caps, the high wing, and every lower
subcell from the canonical checkout with the inputs adjacent.
The default replay regenerates the new lower-wing angular
intercept from its rational price and residual template.
The cached option uses its already verified enclosure. The [canonical .920 right price](check_three_cell_d900_joint_moment_0920.py) and [left and right join](check_three_cell_d900_joint_moment_band.py) replay the older endpoints.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_corner_wings_0920.py

Input files are three_cell_d900_corner_head_support.json,
three_cell_d900_corner_wing_low_price.json, and
three_cell_d900_corner_wing_low_cover.json. The executable loads
check_three_cell_d900_corner_head_support.py for the polynomial integration.
Its numerical proposer is never called during the proof replay.

The middle experiments fitted fresh exact-probe templates to
six thin joint LP slabs. The one uniformly negative sampled
slab supplies the lower wing above. For the surviving slabs
even the single fixed-moment tests around \(y_2=.2095,.237,
.260,.278\) give sampled positive pressures of .06772, .03180,
.04741, and .02278, with negative attained actual aligned gains.
These four pressures are diagnostic. They suggest that narrower
joint cells alone will not settle the middle with this price family.
