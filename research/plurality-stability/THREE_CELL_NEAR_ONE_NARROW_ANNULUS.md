# Shorter annular chart and quadratic tangential pinning

The bounds below compose with the existing near-one comparison
to show unrestricted balanced three-cell Gaussian optimality
and uniqueness in every dimension at least two for
\[
                      1-\tfrac12\,10^{-1374}\le\rho<1 .
\]
They retain the launch radius and the actual chart accuracy.
The changes are a shorter graph buffer in the final comparison,
a quadratic tangential approximation to the exact Gaussian
midpoint weight, a localized slope-error bound on the shell,
and cancellation of the linear normal midpoint error in its taper.

## The graph buffer only enters the Gaussian tails

In the radius-nine comparison (R23), use
\(I=[R/2,2R+1/100]\), \(R=9\), instead of the window in (SP1).
Keep the same normal thickness \(R/16\), cutoffs on \([R,2R]\),
signed-strip chart through radius one, and exterior confinement.
Every annular estimate on \(I^2\) uses only the old upper bound on
the endpoints and the old lower bound \(R/2\). The interpolation
paths in the tangential difference estimate remain inside \(I\)
since it is an interval. The constants for these estimates are
therefore unchanged.

Outside that window, an auxiliary binary commutator can be
nonzero only if one endpoint is in \([R,2R]\). The tangential
separation is then at least \(1/100\). On the transition and
for \(e\le10^{-6}\), the conditional mean moves from the
endpoint by at most \(14e^2<1/200\), and its standard deviation
is at most \(e\). Hence the conditional probability in
the off-window estimate of (R16) is at most
\(2\exp[-1/(80000e^2)]\).
An unaccounted full-pair commutator either has a transition
endpoint or has different pure cutoff values. In the first
case the distance to the complement of the rectangle is
at least \(\min(1/100,R/20)=1/100\), and in the second the
old separation between the pure parts still holds.
The proof of (R16) extracts \(\exp[-\Delta^2/(5e^2)]\)
from a pair at separation \(\Delta\).
It now retains \(\exp[-1/(50000e^2)]\). This last exponent
also bounds the unchanged linear halfspace discrepancy.
The normal \(L^2\) and score-regret factors in both tail
estimates retain precisely their old bounds.

In the directed (R23) calculation these are the two
substitutions \(12/R^2\mapsto80000\) and
\(2000/R^2\mapsto50000\) in the two sixth-power tail rows.
For \(e\le10^{-6}\), the exact tail inequality
\(\exp(-x)\le 720/x^6\) gives uniform bounds using the endpoint
value \(e=10^{-6}\). The other hypotheses of (R23) are the same.
At this endpoint the checked core and exterior coefficients
are greater than \(0.00201255\) and \(0.00217421\),
respectively. Both exceed \(1/512\).

## Quadratic tangential approximation to the midpoint weight

Use the notation of (TD1), with \(Q\) the defect radius,
\(T\) the pair-distance cutoff, \(L_w=Q+T/2\),
\(a=|\nu|L_w\), \(b=\eta L_w^2\), and \(a+b\le1/10\).
Let \(\tau_j\) be the three unit outgoing directions of the
reference tripod. Put \(v_j=\nu\cdot\tau_j\) and
\(c(s)=\min(L_w,\max(-L_w,s))\).
Use the tangent weights
\[
 w_j(s)=\tfrac13-\tfrac23v_jc
      +\bigl(-\tfrac23\eta+\tfrac23v_j^2-\tfrac16|\nu|^2\bigr)c^2
      +\tfrac89\eta v_jc^3+\tfrac49\eta^2c^4 .
\]
Their sum on \(B_{L_w}\) is
\[
 \sum_j w_j(\tau_j\cdot z)=1+X(z)+X(z)^2/2,
 \qquad X(z)=-\nu\cdot z-\eta|z|^2 . \tag{QW1}
\]
Indeed the second moment frame identity is
\(\sum_j\tau_j\tau_j^{\mathsf T}=3I/2\).
The fourth moment tensor equals
\(\frac38(\delta_{ab}\delta_{cd}+\delta_{ac}\delta_{bd}+
\delta_{ad}\delta_{bc})\), as follows by polarization of
\(\sum_j(\tau_j\cdot z)^4=9|z|^4/8\).
The latter identity follows by summing the constant, second,
and fourth angle harmonics at the three directions.
In particular
\(\sum_j v_j(\tau_j\cdot z)^3=(9/8)(\nu\cdot z)|z|^2\).
This gives the mixed cubic term in \(X^2/2\).
The quadratic contraction gives
\(\sum_j v_j^2(\tau_j\cdot z)^2
=3(|\nu|^2|z|^2+2(\nu\cdot z)^2)/8\).
These verify (QW1) term by term.

The absolute nonconstant part of each weight is bounded by
\[
 \tfrac23(a+b)+\tfrac12a^2+\tfrac89ab+\tfrac49b^2
 \le \tfrac23(a+b)+\tfrac12(a+b)^2<1/12 .
\]
Thus every weight remains between \(1/4\) and \(5/12\), and
the sum of Lipschitz constants is bounded by
\[
 B_{\rm lip}=2|\nu|+4\eta L_w+3|\nu|^2L_w
                +8\eta|\nu|L_w^2+\tfrac{16}3\eta^2L_w^3.
\]
Use the exact tangent rearrangement and calibration (TD2).
Taylor's formula bounds the midpoint approximation error on
\(B_{L_w}\) by \((a+b)^3\), since \(e^{1/10}/6<1\).
Off the pair-distance cutoff the global sup bound on the
difference of the weights remains four. If \(m\) denotes the
changed area, the same endpoint-support argument as in
(TD1) gives
\[
 J_W \ge \tfrac34 J-
       [B_{\rm lip}+2(a+b)^3+8e^{-T^2/2}]m . \tag{QW2}
\]
There are no restrictions on the geometry of the competing
ordinary partition in (QW2).

## Exact cancellation of the linear normal drift in the taper

Keep the geometry and competitors of (TG3). In this subsection,
\(L\) is the taper length and \(D\) the pair-distance cutoff.
In the fitted ray coordinates the original actual graph has
slope less than one: its original launch slope is at most
\(10^{-12}\) and the fitted axis differs by less than \(1/10\)
radians. The two clipped heights have slopes at most two,
since the additional slope is at most \(\pi H/(2L)<1\).
All three absolute heights are at most \(H\).
For a fixed tangential pair \(s,t\) and normal displacement \(z\),
each of its four binary disagreement intervals, expressed in
the normal midpoint coordinate, has midpoint and length
\[
 c_G=\tfrac12(G(s)+G(t)),\qquad
                   |\delta_G+z|,\quad \delta_G=G(s)-G(t) .
\]
Here \(G\) ranges over the original height, the two clips, and
the zero reference height. This follows by writing the interval
endpoints as \(G(s)+z/2\) and \(G(t)-z/2\).
For every pair the restriction in this calculation is the same
symmetric normal displacement range
\(|z|\le\sqrt{D^2-(s-t)^2}\).

The normal weight is \(v(u)=\exp(-\nu_n u-\eta u^2)\).
Expand it as \(1-\nu_n u+r(u)\) on \(|u|\le H+D\).
For the quadratic remainder use \(|r(u)|\le Ku^2/2\), where
\[
                   K=2[(|\nu|+2\eta(H+D))^2+2\eta] .
\]
Indeed \(|v''(u)|=|(\nu_n+2\eta u)^2-2\eta|v(u)\)
and \(v(u)\le2\) by the same weight bound as in (TG3).
The constant weight is (TG2), retaining its cost \(24H^2/L\).

For the linear term the integral of \(u\) over an interval is
its midpoint times its length. Put
\(F_1(\delta)=\int\phi(z)|\delta+z|\,dz\) over the given
symmetric truncated range. The midpoints of the two clips add
to the original midpoint. The part proportional to \(F_1(0)\)
therefore cancels from the four-term commutator. For each of
the three remaining contributions,
\(0\le F_1(\delta)-F_1(0)\le\phi(0)\delta^2\),
by its evenness and its distributional second derivative
bounded by \(2\phi(0)\). Since \(|c_G|\le H\) and
\(|\delta_G|\le2|s-t|\), the linear error is bounded on
the tangential pair by \(12\phi(0)|\nu|H |s-t|^2\)
before including the tangential weight, which is at most two.
The tangential integration uses the same range of length at
most \(L+2D\) as in (TG3), and unit Gaussian second moment.
Summing the three arms bounds this part by
\(30|\nu|H(L+2D)\).

For the remainder the four interval lengths are each at most
\(2|s-t|+|z|\), and their normal midpoint magnitudes at most
\(H+D\). Thus the signed sum of the four remainder contributions
has magnitude at most
\(2K(H+D)^2(2|s-t|+|z|)\) before the tangential weight.
The Gaussian first absolute moments are at most one.
Including the factor two for the tangent weight and summing
the three arms bounds this part by \(36K(H+D)^2(L+2D)\).
Consequently (TG3) holds with
\[
 A_{\rm gl}=24H^2/L+30|\nu|H(L+2D)+36K(H+D)^2(L+2D). \tag{QT1}
\]
The distant-pair term \(8m e^{-D^2/2}\) and the original separation
argument preceding the binary calculation are unchanged.

## Shell forcing and the composed scalar threshold

The existing price-adjusted comparison covers \(e\le10^{-765}\).
For the added decades \(687\le n<765\), the common weighted
rounding in (AA1) applies with the same bound
\(d\le3\cdot10^{133}\sqrt e<10^{-210}\).
Its only altered scalar estimate is
\(4\sqrt{n+1}+1/16\le5\sqrt{n+1}\) in (PSR4) instead of
the looser \(5(n+1)\). The checked inequalities
\(625(n+1)\le n^2\), \((25(n+1))^{100}<10^n\) and their
ratio test give the same bound on \(W(4\sqrt{n+1})\).
Use the same coarse entrance \(d<10^{-8}\) from (UR4) and (PSR3).

Use central physical patch \(\ell_c=10^{-92}\) and far patch
\(\ell_f=3\cdot10^{-58}\) in (AA1). The larger central patch
satisfies the existing (MF8) size restrictions for its ternary
fit and the ray and orientation area tests. All physical force
chains still lie within the outer patch length budget in (AA1),
as \(\ell_c<\ell_f\). The corresponding near depth is
\(d_c=4\cdot10^{-6}\ell_c\) and the far depth is
\(d_f=4\cdot10^{-6}\ell_f\). For the smaller outer chart, use
normal alignment on \(B_{18.026}\), the depth test in
\(B_{18.027}\), and density \(10^{-72}\) on \(B_{18.028}\).
The same elementary density proof as for (PR1) gives this
bound since \((18.028)^2/2+37/20<72(23/10)\).
The fit support and density-test balls are inside those enlarged
radii. The graph continuation has its far segment at \(s=18.025\).
Its full normal test interval stays in \(B_{18.026}\) by
\(|p|\le2d_c\). The required annular rectangles through
tangent coordinate \(18.01\), of normal half-width \(9/16\),
fit in \(B_{18.02}\) after translation and rotation. Indeed
the endpoint shifts are bounded by \(2d_f\), and the checker
verifies the resulting rectangle radius bound. Every active tie
there has initial outgoing coordinate less than \(18.025\).
This gives the same uniqueness and continuation proof as in (SP1)
and the existing price-adjusted comparison, with the shorter
right buffer just verified. The phase tests at radius \(18\) and
the exterior confinement (CF2), (CF5) retain their scopes.

On the good-shell selection interval, apply (AF5) after
recentering at the graph point of tangential coordinate
\(13R/50\) from the launch junction in noise units.
Its actual physical center is bounded by \(|p_0|+eR\)
because its launch height is at most \(\alpha R\).
The AF2 half-radius is \(R/50\), the bound in (AF5) on its
recentered height is at most \(R/25\), and the
binary collar from (CB4) extends at least \(R/10^6\)
from each evaluated graph point. Thus the derivative forcing
in (AF5) is bounded by
\[
 3e(|p_0|+2eR)+4Rq_R,\qquad
                  q_R=\exp[-R^2/(2\cdot10^{12})] .
\]
For the last term take \(d=R/10^6\), so
\(d+1\le2R\), and use \(\sqrt{1+\Lambda^2}<2\).
The algebra in the Gaussian mean, variance and height terms
uses \(R/50+(R/25)/2+3/4\le R\) and the stated center bound.
As in the original selection, integrate AF2 on the local
collar and then count disjoint intervals. One can use the
common energy bound
\[
 E=200\Lambda^2/R+
       \Lambda[3e(|p_0|+2eR)R+4R^2q]
\]
with \(q=e^{-500000}\ge q_R\).
All later flux and torque bounds use the same local energy
inequality with this smaller \(E\).

Take \(R=(401/100)10^{469}\), selection length \(10^{460}\),
shell half-width \(10^{459}\), taper length \(10^{458}\),
and displacement cutoff \(D=1000\). The scalar checks give
the shell geometry, common height \(H\) and the required
microscopic fit. They use the actual pinned defect radius
\(Q=21R/80\) and the same exact support relation for the
tapered competitor as in (TD1). Apply (QW2) with \(T=D\)
and use the price-adjusted exact Gaussian repair (PR1).
As in that composition the quadratic repair is absorbed
by \(J/4\). The linear coefficient in the resulting inequality
for \(\sqrt J\) is less than half of \(51\cdot10^{-54}\), and
the square root of \(2A_{\rm gl}\) is less than the other half.
Thus the fit \(\sqrt J<51\cdot10^{-54}\) is unchanged.
The effective off-center fit following (BW3), complete chart
transfer, exterior confinement, and the shortened-window
version of R23 now give the stated interval. The comparison
applies to actual unrestricted balanced maximizers after
dimension reduction and inherits the same uniqueness and voting
conclusions.


~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_near_one_narrow_annulus.py
~~~

[Scalar and directed arithmetic checker](check_three_cell_near_one_narrow_annulus.py)
· [Short physical chart (SP1)](THREE_CELL_NEAR_ONE_SHORT_PHYSICAL_CHART.md)
· [Separated-pair and off-window bounds (R16)](THREE_CELL_NEAR_ONE_RELATIVE_ERROR_BUDGET.md)
· [Final relative comparison (R23)](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
· [Tangential rearrangement (TD2)](THREE_CELL_NEAR_ONE_TANGENTIAL_WEIGHT.md)
· [Tapered shell construction (TG2–TG3)](THREE_CELL_NEAR_ONE_TAPERED_SHELL.md)
· [Area alignment and rounding (AA1–AA2)](THREE_CELL_NEAR_ONE_AREA_ALIGNMENT.md)
· [Stationary slope and local fitting (AF2, AF5, BW3)](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
· [Binary launch collars (CB4)](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md)
· [Price-adjusted exact Gaussian repair (PR1)](THREE_CELL_NEAR_ONE_PRICE_ADJUSTED_REPAIR.md)
· [Exterior confinement (CF2, CF5)](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
