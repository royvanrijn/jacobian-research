# Local mismatch and a common microscopic chart

The chart uses local score tests and local force measurements.
These can tolerate a defect whose total area on the whole
microscopic observation window is much larger than the error
per local disk. A single tripod pose works for these local
tests, by choosing one seed for the centering and width slacks.

## Uniform control in translated test disks

Let \(U\) be an ordinary compact modification of a Euclidean
unit-kernel regular tripod \(Y\), with relative cut \(\mathcal J(U)\).
Fix any center \(p\) and \(1\le a\le b\). There is one translate
\(Y_*\) of \(Y\) such that, for every disk
\(B_a(x)\subset B_b(p)\),
\[
  |\{U\ne Y_*\}\cap B_a(x)|
       \le 2000\,a^{3/2}\sqrt{b\,\mathcal J(U)} .
                                                               \tag{LC1}
\]
To prove this, use the same fiber coordinates as in the
[pose-relative comparison](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md).
Cover the tangential projection of \(B_b(p)\) with consecutive
cells of length \(\ell=1/4\). There are \(N=\lceil 8b\rceil\le9b\)
cells and one preceding cell \(I_0\). Retain the same edge set
and notation \(J_S,J_{CW}\) for the integrated sorting and
centering-plus-width slacks. By (QJ10),
\(J_S+J_{CW}\le\mathcal J(U)\). These statements also hold
on the shifted tangential interval, with the original width
coordinate \(D_s\). In particular the width reference pinned
at a seed \(t_0\in I_0\) is \(\min(D_{t_0},-s)\) in the
original coordinates.

The seed \(t_0\) is chosen once by the Fubini estimate for
\(\int_{I_1}(C+W)(s,t_0)\,ds\) from the pose-relative proof.
Suppose a nonnegative function vanishes there and its positive
edge increases have squared upper bound \(K(C+W)\).
For a target cell \(I_j\), averaging the chain of length \(j\)
and using Cauchy–Schwarz gives
\[
  \int_{I_j} g^2\le(j/\ell)KJ_{CW}\le36b KJ_{CW}.
\]
Indeed, independent uniform points in consecutive cells
give factors \(1/\ell^2\) for the edge integrals. The first
edge from the selected \(t_0\) has the same bound by the
Fubini choice. Integration on the last cell removes one
factor \(1/\ell\). Since the tangential projection of any
\(B_a(x)\) meets at most \(10a\) cells, the corresponding
integral of \(g^2\) is at most \(360ab KJ_{CW}\).

Use the cap \(2a\) for the center difference and the cap
\(\max(1,a/\sqrt3)\) for the width difference from its
reference. Formula (QJ11) gives \(K=180a\) for the center
metric. The width contraction (QJ8)–(QJ9) gives
\(K=32a/3\) for the width. The misclassified normal lengths
on each fiber in \(B_a(x)\) are bounded by twice the capped
center error and \(2\sqrt3\) times the capped width error.
Therefore the two area losses are at most
\(720a^{3/2}\sqrt{b J_{CW}}\) and
\(304a^{3/2}\sqrt{b J_{CW}}\), respectively.
The absolute sorting estimate in the pose-relative proof gives
\(\int\sum_{i=A,B}\min(\delta_i^2,1)\le4(20000J_S+600J_{CW})\)
on the entire covered interval. The test disk clips each
normal fiber to length at most \(2a\), so its sorting area
loss is at most \(1132a^{3/2}\sqrt{J_S}+196a^{3/2}\sqrt{J_{CW}}\).
Adding the three bounds and using Cauchy–Schwarz proves (LC1).
The pose is given by the same seed's two coordinates
\(c_{t_0},D_{t_0}\), independent of the test disk and of \(a\).
[Neighboring-fiber slacks](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#the-sorting-and-centering-slacks)

## Use of the local test in the bounded chart

Use all the constants of (BC1) at \(\theta=6\cdot10^{-12}\),
but replace its total area assumption by the requirement that
\[
 |\{u\ne Y_*\}\cap B_{10^8}(x)|\le10^{-33}
 \quad\text{for every }B_{10^8}(x)\subset B_{b_{\rm ch}}(p)
                                                               \tag{LC2}
\]
with a single regular tripod \(Y_*\). The coarse input and
the existence of the actual triple \(p\) are the same.
The score and gradient comparisons in (JD3a) on \(B_{2D}(p)\)
use only the radius-1000 fit at their evaluation point and
the same Gaussian tail. Thus the bound \(2\cdot10^{-33}\)
and the two-score rank and uniqueness arguments of (BC1)
are unchanged. In particular the fitted apex lies within
one noise unit of \(p\).

On \(B_{8D}(p)\), the two-sided winner-set error is at most
4 noise units relative to \(Y_*\). The proof of (JD1) at
physical radius \(4e\) still applies: an actual winner
farther from its sector supplies at least
\(16c_{\rm den}>10^{-33}\) in area of the wrong label
inside its radius-four disk. Conversely, a model-sector
point at distance greater than four from its corresponding
winner set has at least \(16\pi/3\) of mismatched labels
in that disk, by the tangent-sector bound. These local
disks fit in the much larger radius-\(10^8\) windows in
(LC2), since \(b_{\rm ch}=10D\).

At the fitted positive-ray point \(x_i\) at distance \(D\)
from the apex, calibrate the normal cut of half-length
\(H=10^7\). The ball \(B_{3H}(x_i)\) fits in a window
from (LC2), and the fitted tripod agrees with the exact
halfplane there. Formula (RF2) applies with the same bound
on mismatch and this shorter \(H\).
Extend to the original half-length \(D/10\) by integrating
the stress on the extra normal segments. At signed normal
coordinate \(t\), \(H\le |t|\le D/10\), the actual phase
depth is at least \(|t|-4\ge |t|/2\), by the winner inclusion.
The normalized stress bound in the proof of (RF1) therefore
charges \(128\exp(-t^2/64)+4|\beta|\) per unit length.
The two-segment cost is bounded by
\[
  (8192/H)\exp(-H^2/64)+(4D/5)|\beta|.
\]
Its Gaussian term is below \(10^{-190}\). With the
short-cut calibration, the total is still below
\(2\cdot 10^{-31}\), in units of the midpoint weight of
\(x_i\). All pure joins from the resulting longer cut,
and the rest of (BC1), then use the same depths and force
bounds as before. The noise guards of (BC1) in this
argument hold for \(e\le10^{-5552}\), by the directly
evaluated smallness inequalities.
[Chart and thresholds (BC1)](THREE_CELL_NEAR_ONE_NUMERIC_BOUNDED_CHART.md#chart-transfer-with-a-prescribed-normal-tolerance)
· [Winner density and local stress (JD1), (JD3a), (RF1), (RF2)](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md)

## Composed numerical interval

Suppose \(A\) is an actual balanced planar maximizer and
\(0<e\le10^{-5552}\). The packed-score comparison (PSR1)
gives coarse mismatch at most \(10^{-1383}\). This
supplies the designated triple \(p\) of (BC1), and (GS5)
gives the physical pivot bound \(10^{-684}\).
For the launch and shell estimates (CB3), (GS1)–(GS4), use
\[
 R=10^{1820},\qquad \Lambda=10^{-12},\qquad h=10^{-900}.
\]
With this slope, the launch parameters are
\(\alpha=10^{-20},\ \xi=10^{-54},\ S=10^{360}\) and
\(\ell_*=10^{-163}\). Here the intermediate binary scale
\(S_b=10^{220}\) exceeds the first cut scale in (CB3),
so the binary support bound is \(U<10^{1806}\).
The shell ledger gives \(10^{10}Z_{\rm loc}<h\).
In (GS4) use the midpoint coefficient (GS6) with
physical pivot bound \(10^{-684}\).
The resulting pinned comparison has
\(\sqrt{\mathcal J(U)}<10^{-899}\).
Since the gluing ball contains \(B_{b_{\rm ch}}(p)\),
the local estimate (LC1), with \(a=10^8\) and \(b=b_{\rm ch}\),
gives (LC2). It uses the original pinned profile on
all those disks.

The bounded chart resulting from (LC2) has post-gauge
tolerance at most \(6\cdot10^{-9}\). The exterior confinement
is supplied by (CF2) and (CF5). Apply (R23) and its equality
case. The three-cell regular simplex is therefore the only
balanced Gaussian optimum at
\[
                 1-\tfrac12\,10^{-11104}\le\rho<1 .
                                                               \tag{LC3}
\]
All statements about ambient dimension and the low-influence
voting consequence follow as in the composed numerical
threshold theorem. The coarse label-mismatch requirement
sets this cutoff, rather than the microscopic mismatch
budget.
[Packed-score localization](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md)
· [Annular shell fitting and centered weight](THREE_CELL_NEAR_ONE_GOOD_SHELL.md)
· [Final relative comparison (R23)](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
· [Directed scalar ledger](check_three_cell_near_one_local_chart_fit.py)
