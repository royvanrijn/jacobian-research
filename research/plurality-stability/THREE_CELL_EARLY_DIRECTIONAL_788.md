# Five complete early radial gains at \(197/250\)

At \(r=197/250=0.788\), retain the relative reserve \(1/200000\)
in all radial rows and in the centered modal completion.
The exact live recurrence activates these gains on the entire
adverse width domain.

| Stage | Gain | Ordinary priced | Analytic | Signed |
|---:|---:|---:|---:|---:|
| 6 | \(59/40\) | 301 | 39 | 0 |
| 11 | \(87/50\) | 783 | 46 | 0 |
| 15 | \(2\) | 783 | 46 | 0 |
| 20 | \(11/5\) | 783 | 46 | 0 |
| 26 | \(12/5\) | 184 | 12 | 69 |

At the first four stages every ordinary price is replayed
on the entire fixed original normalized high-amplitude root.
The low branch is checked by its tilted resolvent. For the
analytic cells, retain the first-tilt sine averages \(s_i\) and
raw moment \(R\) together. The exact support bounds are
\[
 4R+\sum_i s_i\le8/3,\qquad
 2R+s_i\le4/3,\qquad
 (9\sqrt3-12)R+\sum_i s_i\le3\sqrt3/2 .
\]
The third bound is the sharp summed sine loss inequality
on the three-label triangle. It follows by reducing a
stationary maximizer to one exceptional width and using
the single concavity interval of the corresponding objective.
Round the two irrational constants outward. The proof checks
the remaining convex quadratic support at every rational vertex
of the box and raw-moment polytope.

The matched stage-26 low branch uses twelve full
projected tilted ellipses simultaneously. For \(A\le2199/10000\),
each ellipse bounds both \(R\) and the displaced tilted mean
from the same modal vector. Divide the resulting raw interval
into 192 closed bins and take the minimum of the certified
mean bounds over the same list of ellipses on each bin. The
raw upper bound is below \(0.145631446\) and the low comparison
gives \(12/5\) throughout its amplitude range.

For the high branch, clip the retained normalized root to the
new physical amplitude cutoff, normalize its remaining amplitude
coordinate, and recheck exact coverage. There are 184 ordinary
prices, 12 analytic boxes, 29 inherited signed prices and 40
new signed prices. The new signed prices retain the local
raw upper bound from the actual sine cell, including the
sharp summed sine loss. Recompute the angular and radial
integral enclosures at the five enclosing modal vertices
for every signed cell. All accepted signed comparisons are
strict and every root is covered.

The exact live recurrence applies the five rational gains.
After activation at stage 26 the run reaches stage 32 and
the first-tilt raw cap is below \(0.246237904\). The complete
terminal comparison at \(197/250\) remains open.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_early_directional_788.py --workers 4

The optional flag --fixed-late-only replays both complete
stage-26 branches against the frozen input. The default
command verifies the previous stages and authenticates
that input in the live recurrence.

## The complete sixth gain on the live stage-30 state

The stage-30 gain \(13/5\) uses the same relative reserve
\(1/200000\). The complete low branch uses twelve projected
ellipses through \(A=2207/10000\), with raw upper bound below
\(0.136825793\). The high branch consists of 181 ordinary cells,
48 inherited signed cells, 17 analytic cells and 68 repaired
signed cells, with an exact cover of the clipped root. The
verifier authenticates the stage-30 state by replaying the
five preceding gains. The terminal comparison at \(197/250\)
still requires later stages.

Two of the repaired cells use a sharper nodal interpolation
on the angular triangle. Suppose the objective at a fixed
radial quadrature node has Hessian at least \(-L I\) and
each edge of a triangular grid cell has squared length at
most \(2/n^2\). Put \(Q=2L/n^2\). When \(L\le0\), the maximum
is bounded by the maximum nodal value. When \(L>0\), if
\(M_0\ge M_1\ge M_2\) are the three nodal upper bounds and
\(\xi\) denotes the total barycentric weight off the top
node, convexity after adding \(L|z|^2/2\) bounds the objective by
\[
  M_0-(M_0-M_1)\xi+\frac{Q}{2}
                    \left(\xi-\frac34 \xi^2\right).
\]
Here the product of the two weights off the top node is at
most \(\xi^2/4\). Maximization over \(\xi\ge0\) gives the upper bound
\[
  M_0+\frac{[Q/2-(M_0-M_1)]_+^2}{3Q/2}.
\]
The usual charge \(Q/6\) also follows by bounding the sum of
all three weight products by \(1/3\). A grid triangle can
therefore be skipped whenever its top nodal upper bound
plus \(Q/6\) lies below the best overall nodal upper bound.

For the priced objective at a radial node, the
positive raw quadratic contributes its curvature with the
favorable sign. Specifically
\(L=w(\pi^2\max(0,\mathrm{sine})-2\,\mathrm{rawFactor})
       +2W\,\mathrm{residualPrice}\) is a valid
lower-Hessian modulus, using the first-tilt and residual
weights \(w,W\). All linear prices have zero Hessian.
Use the directed upper value of \(L\) at each radial node
before applying the triangle test. For a fixed angular
point, the existing radial quadrature error still applies
to its linearly interpolated radial sample values, each
bounded by the new angular upper bound.

Replay all six gains from the repository root.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage30_directional_788.py --workers 4

## Sharp summed sine loss for every number of labels

For \(k\ge2\) and \(p\in\Delta_k\), put \(p_*=(1/k,\ldots,1/k)\) and
\[
 c_k=k(k-1)\left[k\sin(\pi/k)-(k-1)\sin(\pi/(k-1))\right].
\]
Then
\[
 \sum_{i=1}^k\sin(\pi p_i)
 \le k\sin(\pi/k)-c_k|p-p_*|^2 .
\]
The coefficient is sharp. A vector uniform on \(k-1\) labels has equality.
Equality holds exactly for the uniform profiles on \(k\) or \(k-1\)
labels. In particular \(c_3=9\sqrt3-12\).

Let \(F(u)=\sin(\pi u)/u\) and \(u_j=1/j\).
The proposed coefficient is
\((F(u_k)-F(u_{k-1}))/(u_{k-1}-u_k)\).
Since
\[
 -F'(u)=\pi^2\int_0^1 t\sin(\pi ut)\,dt ,
\]
the function \(-F'\) is increasing on \([0,1/2]\), and
\[
 c_k\le \frac{\pi^3}{6}(u_k+u_{k-1}) \qquad(k\ge3).
\]
Consequently the secant loss from \(u_k\) to \(u_m\) is
at least \(c_k\) for every \(2\le m<k\).
For \(k\ge4\), the displayed bound is less than \(\pi\),
whereas the loss to \(u_1=1\) is \(F(u_k)/(1-u_k)>\pi\),
using \(\sin(\pi u)\ge\pi u-\pi^3u^3/6>\pi u(1-u)\)
at \(u=u_k\le1/4\). For \(k=3\) the loss to \(u_1=1\)
is \(9\sqrt3/4>c_3\). For \(k=2\) the comparison to
\(u_1\) is equality by definition.

We also have \(2c_k<\pi^2\sin(\pi/k)\).
For \(k\ge4\), the displayed upper bound suffices since
\[
 \frac{\sin(\pi/k)}{\pi/k}
 \ge 1-\frac{\pi^2}{6k^2}
 >\frac{2k-1}{3(k-1)} .
\]
For \(k=3\) use \(c_3=9\sqrt3-12\) and \(\pi>3\).
For \(k=2\) use \(c_2=4\) and \(\pi>3\).

To prove the inequality, maximize \(\sum_i f(p_i)\) on
the simplex with \(f(t)=\sin(\pi t)+c_k(t-1/k)^2\).
A maximizer has \(m\) positive coordinates. If \(m=1\),
the secant comparison already applies. Otherwise it is
stationary within its face. Since \(f''>0\) at most once
among its coordinates by the transfer second variation,
at least \(m-1\) of the positive coordinates belong to
the interval where \(f''\le0\). The derivative \(f'\)
is strictly decreasing on this interval, so stationarity
makes those coordinates equal. The maximizer therefore
has positive coordinates \(x,(1-x)/(m-1),\ldots,(1-x)/(m-1)\),
with the other labels zero.

On that one-dimensional family, write the objective as \(g_m(x)\).
The quadratic part has second derivative \(2c_km/(m-1)\), and
\[
 g_m''(x)=\frac{2c_km}{m-1}
  -\pi^2\left\{\sin(\pi x)+\frac{1}{m-1}
                \sin\!\left(\frac{\pi(1-x)}{m-1}\right)\right\}.
\]
The bracket is strictly concave on \((0,1)\). Hence
\(g_m''\le0\) on one interval and \(g_m\) is convex on
the remaining intervals. The concave interval contains
\(x=1/m\) in its interior, by
\(2c_k<\pi^2\sin(\pi/k)\le\pi^2\sin(\pi/m)\).
At \(x=1/m\), the family is stationary by coordinate symmetry.
Concavity on the central interval and convexity on its
complements show that a global maximum occurs among
\(x=0,1/m,1\). These are the uniform profiles on
\(m-1,m,1\) labels, respectively. Their values are bounded
by the uniform \(k\)-label value by the secant comparisons.
The sinc secant inequalities are strict for a support size less
than \(k-1\). Strict concavity around \(1/m\) and strict convexity
on the complementary open intervals exclude all other equality
cases.

For the first tilted law, integrate the result to obtain
\(\sum_i s_i+c_kR\le k\sin(\pi/k)\). In the three-label
support check, retain this constraint jointly with
\(4R+\sum_i s_i\le8/3\), \(2R+s_i\le4/3\), the raw cap and
the sine box. A convex quadratic upper support is attained
at a vertex of the resulting bounded four-dimensional
polytope. The finite checker uses rational directed
approximations of the trigonometric constants.
