# Rotation bounds at a possible change of winner

The [global price comparison GP1–GP5](THREE_CELL_D900_GLOBAL_PRICES.md)
uses the .899 reserve proved here. It settles the value at .9001
and applies the two slope tests again with later endpoints.

Write \(S_r(A)\) for Gaussian noise stability at correlation \(r\),
\(T\) for the regular tripod and \(G_A(r)=S_r(A)-S_r(T)\).
All partitions are measurable with three cells of Gaussian mass \(1/3\).
Put
\[
 a=.899,\qquad b=.899025,\qquad c=.9001,\qquad m=.00000154 .
\]

* **RS1.** In every dimension \(d\ge2\) the tripod uniquely maximizes
  stability for \(0<r\le b\), up to rotations and reflections,
  label permutations and null sets. The fixed-rate low-influence
  voting consequence holds on this interval.
* **RS2.** For every planar nontripod and \(a<r\le c\),
  \[
               G_A(r)\ge0\quad\Longrightarrow\quad G_A'(r)>10^{-5}.
  \]
  Thus a tie below \(c\) forces strict improvement at \(c\) by the
  **same partition**, exceeding \(10^{-5}(c-r)\). A weak value
  comparison at \(c\) would prove uniqueness all the way up to
  but excluding \(c\).
* **RS3.** A nonsimplex minimum-disagreement-ratio witness for a
  failure anywhere must have \(10^{-90}<\theta<\arccos(c)\).
  This leaves a global comparison open. RS2 does not certify the
  value at \(c\).

The two slope estimates use the triangle inequality at auxiliary
rotation angles. Their Hermite coefficients have opposite purposes.
One limits the speed of approach to a tie. The other shows that a
competitor catching up so soon cannot have a small slope there.

## An absolute reserve for the exterior

Use the ordered physical D900 head \(\beta=(x,y-x,-y)\) of the
[.899 comparison](THREE_CELL_D900_BAND_08990.md), fixed independently
of \(r\). Suppose a planar nontripod has \(G_A(r)\ge0\) somewhere
on \([a,c]\). The [inner comparison](THREE_CELL_D900_BAND_09005.md)
and the equal-width equality argument exclude \(|\beta|\le.0259\).
The standing exclusions \(x\ge.138\) or \(y\ge.125\) apply on
\([.892,.920]\), as in the [.898 proof](THREE_CELL_D900_BAND_08980.md).
For every remaining head we obtain
\[
                              G_A(a)\le -m.                     \tag{1}
\]

Here are the details of the new covering test. Start with the two
triangles with common edge from zero to \((U,V)=(.3076,.2123)\)
and third vertices \((U,U/2)\) and \((V/2,V)\). The quantile caps
and ordering put every head here. Discard triangles inside the ball
or entirely in one of the standing exclusions. On a triangle in one
of the six first-head boxes use the previously proved
[two-probe reserves](THREE_CELL_D900_BAND_08990.md#two-probe-right-reserves),
all above \(10^{-5}\), checking \(2y\ge x\). Otherwise use one of the
87 prices from the .899 bank, re-evaluated from 57 raw records.
Each bounds the independently centered arc gain from above by
\(C+\tau|\beta|^2+\eta\cdot\beta\) with \(\tau>0\). Circular
rearrangement bounds the actual gain by this same quantity.

On the closed part outside the ball it suffices to check surviving
vertices and edge intersections with the circle. An interior point
of the triangle lies on a line through it avoiding the open disk
(take the direction tangent to its centered circle), hence is a
convex combination of admissible edge points. Each surviving edge
interval reduces to its ends. At a circle intersection use the exact
squared norm and interval corners for the linear term. Accept a price
only if the resulting rational upper is at most \(-m\). Subdivide
an unaccepted triangle into four by its midpoints. The checker
finishes both trees with 1,814 price leaves, 601 box leaves,
200 standing exclusions and 51 inner leaves. Floating point selects a price to try and
cannot accept a triangle. This proves (1) without requiring a
uniform absolute reserve near a rotated tripod.

## Two inequalities for one fixed partition

Let \(F(r)=S_r(A)-1/3=\sum_{n\ge1}p_n r^n\), with \(p_n\ge0\)
and \(\sum p_n=2/3\) by Hermite expansion. Write \(t\) for the
corresponding centered tripod function. For \(v=\cos u\) put
\(w=2v^2-1\). On the Gaussian circle \(X_z=X\cos z+Y\sin z\)
with independent standard Gaussians, unequal labels at \(0,2u\)
require a change on at least one of the two steps. Consequently
\[
                2F(v)-F(w)\le 2/3.                              \tag{2}
\]
This is the two-step inequality used in
[rank rounding](THREE_CELL_RANK_ROUNDING.md). It applies at angles
where optimality is unknown. We also use \(F(s)\le t(s)\) for
\(s=.454,.001\) by the earlier unrestricted interval.

### Upper slope

Take \(v=.9451,\ s=.454\). At every integer \(n\ge1\),
\[
 (n/b+6.11995)b^n
 \le .494452s^n+5.68733(2v^n-w^n).                              \tag{3}
\]
The checker uses rationals through 49. From 50 on,
\((n/b+6.11995)(b/v)^n\) decreases from a value below \(5.68733\)
and \(0<w<v\). Sum against \(p_n\). If \(F(b)\ge t(a)\),
(2) gives \(F'(b)<1.08711\). The exact centered value
\[
 t(r)=\frac{3}{4\pi^2}\big[\arccos(-r)^2-\arccos(r/2)^2\big]
\]
from the [Hermite chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
gives \(t'(a)>1.02688\).

If \(G_A(r)\ge0\) at some \(a<r\le b\), monotonicity gives
\(F(b)\ge t(a)\). By convexity of both stability functions,
\[
 G_A(r)\le -m+(b-a)(1.08711-1.02688)<0.
\]
This contradiction proves the planar comparison. Apply the same
[dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
as at \(a\) to prove RS1.

### Reverse tangent estimate

Now take \(v=.9119,\ s=.001\) and put
\[
 h=87.081,\quad d=16.47089,\quad k=1686.002,\quad f=80.26915 .
\]
For \(a<r\le c\), set \(\delta=r-a\). We claim
\[
 \frac{2}{\delta^2}\big[a^n-r^n+\delta n r^{n-1}\big]
 \ge (h+dn/c)r^n-ks^n-f(2v^n-w^n).                             \tag{4}
\]
Divide by \(r^n\). The right side increases in \(r\).
The left side is zero for \(n=1\) and otherwise equals
\[
 \frac{2n(n-1)}{r^2}\int_0^1(1-z)(1-z\delta/r)^{n-2}\,dz,
\]
which decreases in \(r\). At \(r=c\) the checker verifies (4)
through 49. The normalized left side is convex in \(n\), being
a positive multiple of \((a/c)^n-1+n(c-a)/c\). At 50 it exceeds
\(h+50d/c\) and its next increment exceeds \(d/c\). This handles
the entire tail.

Sum (4) and apply (2) to get
\[
 F(a)\ge F(r)-\delta F'(r)+\frac{\delta^2}{2}
       [hF(r)+(dr/c)F'(r)-kt(s)-2f/3].
\]
The net coefficient of \(F'\) is negative. If \(G_A(r)\ge0\)
and \(G_A'(r)\le e=10^{-5}\), substitute \(t(r)\) and
\(t'(r)+e\), weakening the positive bracket term to use
\(t'(r)-e\). Taylor's formula then gives
\[
 -G_A(a)\le \delta e +\frac{\delta^2}{2}
 \left[\sup_{a\le u\le r}t''(u)-ht(r)-(dr/c)(t'(r)-e)+kt(s)+2f/3\right]_+ .
\]
Directed interval evaluation on 128 panels of \([a,c]\) bounds
this strictly below \(m\) with surplus above \(1.99\cdot10^{-8}\).
This contradicts (1). The gain cannot return to zero from above
because its derivative there would be nonpositive. Integration
now gives RS2.

At a [minimum ratio](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
the planar maximizer satisfies \(F'(r)=\alpha t'(r)\) with
\(\alpha=(1-S_r(A))/(1-S_r(T))\le1\). RS1 and RS2 exclude every
\(r\le c\). Combine with the
[small-angle exclusion](THREE_CELL_WORST_RATIO_EXCLUSION.md) for RS3.

## What varying the exponent adds

For \(M_{q,r}\) as in [the real-power comparison](REAL_POWER_TRIPOD_PHASES.md),
put \(H_A(q,r)=M_{q,r}(A)-M_{q,r}(T)\).
**RS4.** For all \(q\) sufficiently close to two, the tripod is unique
through \(b\). On \([b,c]\) there can be at most one correlation of
coexistence. If it occurs, every larger correlation through \(c\)
has strictly positive maximal gain. At every such tie and every
nonsimplex maximizer in this band,
\[
                         \partial_r H_A(q,r)>5\cdot10^{-6}.
\]

Indeed Sections 2, 4 and 5 of the real-power comparison give the
first assertion by RS1, and reduce maximizers to the plane.
If the derivative assertion fails along \(q_j\to2\), compactness
of maximizing sequences and the uniform measurable local gap
give a strongly convergent subsequence with a nontripod maximizer
at the limiting parameters. The derivatives pass to the limit.
For \(P_i=T_{\sqrt r}1_{A_i}\), the two derivatives of \(M\) are
\[
 \sum_i\int P_i^q\log P_i\,d\gamma,\qquad
 q\sum_i\int P_i^{q-1}\partial_rP_i\,d\gamma
\]
in exponent and correlation respectively. The scalar functions
extend continuously to zero near \(q=2\), and the differentiated
OU operator is continuous in operator norm on this compact band
by its Hermite multipliers. This contradicts RS2. At a tie, freezing
the competitor gives strict improvement immediately to the right.
A component of positive maximal gain cannot end at a tie in this
band. At such an endpoint, maximizers from the left converge along
a subsequence to a nontripod by the same separation. Their positive
derivatives near the limit force positive gain at the endpoint.

More precisely, suppose there is coexistence at \((2,r_*)\) with
\(b<r_*<c\). Locally the coexistence set is a Lipschitz graph \(r=R(q)\).
Let \(\mathcal K\) be the compact set of planar nontripod maximizers
at \((2,r_*)\). Then
\[
 R'_+(2)=\min_{A\in\mathcal K}\frac{-\partial_q H_A}{\partial_r H_A},
 \qquad
 R'_-(2)=\max_{A\in\mathcal K}\frac{-\partial_q H_A}{\partial_r H_A},       \tag{5}
\]
evaluated at that point. Existence nearby follows by persistence of
uniqueness just below and strict loss just above, and compactness
and separation at the first loss. These boundaries converge to
\(r_*\) by shrinking the two bracketing correlations. For any two
nearby exponents freeze a competitor tied at the smaller boundary
radius. At the larger radius and its exponent its gain is at most
zero. Its correlation derivative stays uniformly positive in a
common neighborhood by compactness, while its exponent derivative
is uniformly bounded. This proves the Lipschitz estimate. Expanding
a fixed tied gain at the moving boundary gives the upper bound for
the right quotient in (5). For the reverse bound expand a moving
tied gain, which is nonpositive at the original boundary, and take
a convergent subsequence of its maximizers. Continuity of both
derivatives gives the corresponding limiting quotient. Negative
increments reverse the two inequalities.

Neither the existence of this boundary nor a sign for its exponent
derivative is asserted. In particular a tie at two alone gives no
equation setting the logarithmic moments equal.

## Replay

The [checker](check_three_cell_rotation_slope.py) uses the existing
[.899 exterior data](three_cell_d900_band_08990_exterior.json.xz).
The [replay output](three_cell_rotation_slope_checks.txt) records
the analytic margins and leaf counts. The six box estimates and the inner comparison are prior inputs,
with their own replays linked above. Use \(\texttt{--cuts-only}\)
to check just the two Hermite inequalities and analytic constants.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_rotation_slope.py --workers 12
~~~
