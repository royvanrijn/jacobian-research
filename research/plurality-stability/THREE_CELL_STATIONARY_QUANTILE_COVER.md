# Finite Gaussian quantile covers of actual winners

Take \(9/10\le r\le19/20\). Let \(A\) be an ordinary balanced planar
stationary score winner with \(S_r(A)\ge S_r(T)\). In particular this
includes every planar global maximizer. The argument needs stationarity
and the stability floor below. Fix a positive core radius \(R\).
The symbol \(\Phi\) is the standard normal distribution function, and
\(\phi\) is its density.

## Uniform zero-set length

Write \(f_i=1_{A_i}\), \(U_i=T_rf_i\), and let \(\beta_i\) be ordinary
stationary balance prices. Each label wins on positive mass, so
\(|\beta_i-\beta_j|\le1\) since \(0\le U_i\le1\).
Set \(F_{ij}=U_i-U_j-\beta_i+\beta_j\), \(h_{ij}=f_i-f_j\).
Let \(D_i=1/3-\langle f_i,T_rf_i\rangle\ge0\). As
\(\langle f_i,T_rf_j\rangle\le\min(D_i,D_j)\), the pair contrast satisfies
\[
  \langle h_{ij},T_rh_{ij}\rangle
  \ge 2/3-2(D_i+D_j)\ge 2S_r(A)-4/3.
\]
The positive polar head (GAC14) for the simplex through \(n=49\) at
\(r=9/10\) is greater than \(39/50\) by the companion Arb check.
Hermite monotonicity therefore gives \(S_r(A)\ge39/50\).
The mean of \(T_rh_{ij}\) vanishes by balance, so the constant price
shift is orthogonal to this function. Cauchy–Schwarz and
\(\|h_{ij}\|_2^2=2/3\) give
\[
  \|F_{ij}\|_2^2\ge\|T_rh_{ij}\|_2^2\ge289/3750 .
\]
Since \(|F_{ij}|\le2\) and the mass outside \(B_4\) is \(e^{-8}\),
there is an anchor \(a_{ij}\in B_4\) at which \(|F_{ij}|\ge1/4\).
The conditional Gaussian density gives the uniform Lipschitz bound
\(\|\nabla F_{ij}\|_\infty\le r\sqrt{2/\pi}/\sqrt{1-r^2}<5/2\).
Consequently \(|F_{ij}|\ge1/20\) throughout the radius \(h=2/25\)
ball about the anchor.

For any shifted anchor \(a\in B_h(a_{ij})\) and unit direction \(v\),
the contrast \(z\mapsto F_{ij}(a+zv)\) is entire in the scalar
complex variable \(z\), with
\[
  |F_{ij}(a+zv)|\le 2\exp(K |\operatorname{Im}z|^2),\qquad K=361/78 .
\]
Indeed, the real-part conditional density integrates to one and
its complex displacement supplies precisely the factor
\(\exp(r^2|\operatorname{Im}z|^2/(2(1-r^2)))\). The price contrast
adds at most one. Holomorphy follows from dominated convergence
of its Gaussian integral on compact complex disks.
Put \(L=\sqrt2 R+4+h\). Every point of \([-R,R]^2\) lies within
radius \(L\) of each shifted anchor. Jensen's formula on the scalar
complex disk of radius \(e^{1/2}L\), or its limit from smaller radii,
bounds the number of zeros on every ray through an anchor inside the
square. A valid integer cap is
\[
       N=\left\lceil2\log 40+2e K L^2\right\rceil .
\]

Let \(Z_{ij}=\{F_{ij}=0\}\cap[-R,R]^2\). This set is countably
one-rectifiable. At a zero, choose a nonzero derivative of least
positive order and remove one differentiation. The resulting
derivative vanishes at the point, and its gradient there is nonzero.
The corresponding smooth contour contains that point. The countable
derivatives and countably many implicit-function charts cover all
zeros. Real analyticity and the nonzero anchor ensure the order is
finite. Apply one-dimensional coarea to the angle map on this
countably rectifiable set, with unit approximate normal \(n(x)\).
There is no singular anchor on the set. For every shifted anchor,
\[
   \int_{Z_{ij}}\frac{|n(x)\cdot(x-a)|}{|x-a|^2}\,d\mathcal H^1(x)
       \le 2\pi N.
\]
The angular fibers are rays, and the zero count bounds each fiber
in the square. For \(a\) uniform on the anchor circle of radius \(h\),
the mean of \(|n(x)\cdot(x-a)|\) is at least \(2h/\pi\), the mean
absolute one-dimensional projection of the centered circle.
The centered shift minimizes this convex even mean. The denominator
is at most \(L^2\). Tonelli and coarea now give
\[
             \mathcal H^1(Z_{ij})\le U(R)
                   :=\pi^2L^2N/h.
\]
Thus three pair curves contribute at most \(3U(R)\), including any
analytic zero arcs where a spectator wins. Only an upper estimate is
needed. The argument does not assume connectedness, perimeter
regularity in advance, or a nonvanishing interface gradient.

## A balanced grid approximation with a quadratic value error

Take \(M\) divisible by three. Partition each coordinate axis into its
\(M\) equal Gaussian mass quantile intervals. Each rectangle has
mass \(p=1/M^2\). The core consists of grid rectangles with both
intervals fully contained in \([-R,R]\). All other rectangles
together have mass at most
\[
        \tau=\min(1,\,4\overline\Phi(R)+4/M).
\]
Indeed the union of intervals not fully in \([-R,R]\) has mass at
most the two Gaussian tails plus the two intervals cut at its
endpoints, each of mass \(1/M\). Use the union bound across coordinates.
Every core rectangle has diameter at most
\(H=\sqrt2/(M\phi(R))\), since each marginal interval has mass \(1/M\)
with density at least \(\phi(R)\) on that interval.

In each panel let \(p_{Ci}=\gamma(C\cap A_i)/p\). This matrix
has row sums one, column sums \(M^2/3\), and nonnegative entries.
It is a convex combination of balanced integral transportation
vertices, retaining the zero restrictions of its matrix entries.
For an elementary proof, any positive fractional support cycle
allows a two-sided alternating mass variation, and a fractional
vertex therefore has acyclic fractional support. Each vertex of
the corresponding support graph has integral incident fractional
mass because the total and the integer entries are integers. A
nonempty forest has a leaf, which would carry just one fractional
edge and contradict that incident integrality. Thus all vertices
are integral. Every grid coloring with positive weight assigns each
panel a label that actually occurs on positive mass in that panel.

The average core mismatch of the resulting grid partitions equals
the sum over core rectangles \(C\) of \(p\) times the conditional
probability that two independent points in \(C\) have different
labels. Join the points by one horizontal and one vertical segment,
using the intermediate point whose coordinates come from the two
points. Almost surely all three labels are actual score winners
at the corresponding points, by product conditional Gaussian
measure. Any changed label along a segment gives a zero of a
contrast in the corresponding interval, since the adjusted
contrast between the two endpoint labels switches sign.
For horizontal segments, condition on the second coordinate \(y\),
whose density in its quantile interval is \(M\phi(y)\). A fixed root at \(s\) in the horizontal interval lies between the
two conditional draws with probability \(2P(X\le s)P(X\ge s)\le1/2\).
A union bound over the pair zeros therefore charges at most half
their number. After summing the core intervals, the
horizontal charge is at most \(1/(2M\sqrt{2\pi})\) times the sum over
the three sets of \(\int |n_x|\,d\mathcal H^1\), by coarea of the
second-coordinate projection. The same argument for the vertical
segments gives \(\int |n_y|\). As \(|n_x|+|n_y|\le\sqrt2\), the
combined charge is at most \(E=3U(R)/(2M\sqrt\pi)\). Boundary or
tangent intervals cause no difficulty since coordinate marginals
have densities and coarea covers almost every coordinate value.

At least one balanced grid labeling \(G\) in the decomposition
has core mismatch at most \(E\). In particular
\(d(A,G):=\gamma(A\ne G)\le E+\tau\).
For this same \(G\), at any changed point in a bounded panel the
assigned label is an actual winner somewhere else in that panel.
The exact adjusted regret of assigning this label at the original
point is bounded by the Lipschitz contrast times \(H\), at most
\((5/2)H\). On exterior panels the adjusted regret is at most two.
Summing and using the fact that both partitions have exactly the
same masses, so all prices cancel, gives
\[
  L_r(A;G):=\langle 1_A-1_G,T_r1_A\rangle
       \le (5/2)HE+2\tau .
\]
The exact quadratic identity and positivity of \(T_r\) yield
\[
 S_r(A)-S_r(G)
   =2L_r(A;G)-\langle1_G-1_A,T_r(1_G-1_A)\rangle
   \le 5HE+4\tau .
\]
All loss and stability expressions sum over the three labels.
The compact-core term is quadratic in the quantile mass at fixed
\(R\). Its proof uses the winner condition, including support of the
transportation rounding and cancellation of balance prices.

For actual global maximizers one can also charge only
reduced interface crossings in the two coordinate slices.
Slicing a locally finite perimeter partition counts all
label transitions outside the exceptional sliced sets.
The horizontal charge uses \(\phi(y)|n_x|\), which on
the core is bounded by the Gaussian surface density times
\(|n_x|/\phi(R)\). The vertical charge has \(|n_y|\).
Thus one may replace \(E\) by the minimum of the preceding
bound and \(\sqrt2 P_\gamma(A)/(2M\phi(R))\), where each
interface is counted once. By (IB2) and the Ornstein–Uhlenbeck
spectrum,
\[
 P_\gamma(A)^2<S'_r(A)\le
 \tfrac23\sup_{m\ge1} m(19/20)^{m-1}<16/3 .
\]
The ratio of consecutive terms is \((19/20)(1+1/m)\),
so the maximum is \(20(19/20)^{19}<8\).
One can therefore use \(P_\gamma(A)<7/3\).
A right contact also admits \(P_\gamma(A)^2<S'_r(T)\).

[Gaussian cluster perimeter and second variation, IB2](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#a-global-matrix-bound-on-volume-flux)
· [Cubic qualitative perimeter growth](GAUSSIAN_OUTWARD_PERIMETER_GROWTH.md#cubic-length-bound-in-the-active-plane)

## Distant test with a fully finite grid

For any \(\delta>0\), if
\(d(A,\operatorname{Orb}T)\ge\delta\), this grid representative satisfies
\(d(G,\operatorname{Orb}T)\ge\delta-E-\tau\). If its rate also satisfies
\(S_r(A)\ge S_r(T)\), then \(S_r(G)\ge S_r(T)-5HE-4\tau\).
One can therefore exclude every such continuous distant winner
by excluding all balanced grid vertices with these two necessary
conditions. Equally, rate-uniform two-point winner probes that
survive mismatch \(E+\tau\) can remove grid classes before the
stability check. This is a finite, explicit mass-and-value
reduction preserving the same joint label assignment. Neither
stationary grid references nor grid values alone are sufficient.
The estimate does not identify a mesh spacing at which all distant
vertices are excluded. In particular it establishes no new
correlation band and does not make the existing local-radius
constants practical. Choosing a fixed large \(R\) controls the
tail term, then refining the mesh reduces the core term.

The bound uses stationarity only and applies at every rate in the
indicated interval. In higher dimensions it applies after the
existing dimension reduction for actual global maximizers.

## Exact core rounding with an unaltered exterior

The additive \(4\tau\) value charge can be removed when the
unresolved exterior is passed to the relative comparison (B17).
Use only the core panels in the transportation polytope. Their
column sums \(\gamma(A_i\cap K)/p\) need not be integers, where
\(K\) is the union of the core panels and \(p=1/M^2\).
Every vertex has acyclic positive support by the same alternating
cycle argument. If there are \(n\) core panels, at most \(n+2\)
edges can occur between their rows and the three label columns.
Every row has at least one edge. Thus at most two rows can
have any fractional assignments.

Choose a vertex \(Q\) with core mismatch at most \(E\) under
the decomposition of the actual panel masses. Complete \(Q\)
by \(1_A\) on \(K^c\). This is a balanced fractional assignment,
with exactly the same core and exterior label masses as \(A\).
The rounded core has the same support condition as before,
because every label receiving a positive fraction on a panel
actually occurs there in \(A\). Let \(d(A,Q)\) denote
\(\int (1-Q_{A(x)}(x))\,d\gamma_2(x)\).
The proof of the regret bound now gives
\[
          d(A,Q)\le E,\qquad S_r(A)-S_r(Q)\le 5HE .       \tag{SQ1}
\]
The lower bound on \(S_r(Q)\) uses the unchanged exterior and
cancelled prices. Rounding no exterior panel is necessary.

The core of \(Q\) belongs to a finite union of polytopes. Its
ordinary panel labels and the locations of the at most two
fractional panels range over finite sets. Each fractional
panel has only a probability vector. These small continuous
parts retain their exact columns, which must be compatible
with the exterior label masses. The transfer loss and all
finite Hermite moments for the core comparison are linear
in those fractions.

For any \(\delta>0\), if \(A\) is at distance at least \(\delta\)
from every simplex, then the core mismatch of \(Q\) with
every simplex is at least \(\delta-E-\tau\). If the centroid
alignment of \(A\) is used, replacing its core as above changes
its first moment matrix by at most
\(\sqrt2\sqrt{2}R E=2RE\) in Frobenius norm. This uses
\(|x|\le\sqrt2 R\) and
\(\|Q(x)-1_A(x)\|_2\le\sqrt2(1-Q_{A(x)}(x))\) on the core.
The resulting moment tolerance can be retained together with
the exterior moment allowance.

The relative comparison (B17) applies to \(Q\). At each point
its label transfers are nonnegative, their sum is at most one,
and the exact quadratic deficit identity remains valid. The
positive tail and mixed-term estimates (B3)–(B5) use only those
bounds on the transfers. Take \(K\) as the core and use the
inscribed ball of radius \(R-1/(M\phi(R))\) for the exterior
coefficient when this radius is positive. Each quantile cell
crossing \(\pm R\) has at most \(1/(M\phi(R))\) of length
inside \([-R,R]\), which proves the inclusion. When the exterior
coefficient is nonnegative, a lower bound greater than \(5HE\)
for the core deficit term of (B17) over the distant grid
family would therefore exclude every distant \(A\) in its
stated scope. This combines the quadratic rounding error with
relative exterior control. The finite core optimization and
its match to the local basin remain open.

At \(R=6\) and \(M=3\cdot10^{15}\), the directed calculation
verifies \(E+\tau<2.72\cdot10^{-8}\) and
\(5HE+4\tau<1.58\cdot10^{-8}\). The relative core variant
has error \(5HE<9.1\cdot10^{-15}\) at those parameters.
This is a numerical bound for the reduction, without a
completed grid exclusion.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_stationary_quantile_cover.py
~~~

[Scalar anchor and rounding constants](check_three_cell_stationary_quantile_cover.py)
· [The compact-core comparison, B17](POSITIVE_CORRELATION_CONTINUATION.md#a-finite-test-for-distant-competitors-on-a-correlation-band)
· [Robust panel winner probes](THREE_CELL_ROBUST_WINNER_NEIGHBORHOODS.md)
