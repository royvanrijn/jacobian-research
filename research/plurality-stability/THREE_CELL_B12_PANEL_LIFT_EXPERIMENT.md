# Matched polar panel lifts for the \(B_{12}\) candidate problem

The finite spatial experiment distinguishes three constraints.
On the refined 24-panel grid, the two scalar gauge cuts
and the integrated Gaussian winner rows leave an adverse numerical
point. Conditioning the matrix gauge on each panel label
changes the sign. This is a grid experiment at .90 and
.91. Both the Gaussian quadratures and the SDP results are
floating-point computations. The projection bounds below
are separate directed scalar checks.

## Finite assignment model

Use the canonical polar grids of two equal Gaussian mass
annuli and either six or twelve equal angular sectors.
The reference simplex is an exact coloring on both grids.
An ordinary sample assigns one label to each panel.
Let \(q_{Ci}\) be the first assignment moments and
\(U_{Ci,Dj}\) the joint assignment moments, with the two
observations using the same sample. Retain the joint PSD
moment matrix with an intercept, nonnegative joint label
masses, the one-hot identities, and ordinary balance in
every sample. The latter is imposed linearly in the moment
matrix, as is symmetry of the centroid gauge when that
constraint is on. The mismatch lower bound is imposed
against all panel-edge orientations and label permutations.
In this grid class a closest simplex orientation can be
chosen on the sector mesh by the piecewise-linear overlap
in the intervening orientation intervals.

Integrate the conditional Gaussian kernel between the
actual polar panels. For the weighted objective, also
integrate the \(\chi(R)\chi(S)\) factor in the quadratic
term, and the IC4 linear score weights at the observation
end. The physical radial splitting at \(R=7,9,12\) retains
the score weights \(1.9988\), \(1.6858\), and \(.36\) in
their correct terms. The reported objective is the lifted
interaction minus the entire weighted score loss. Its
adverse sign is nonnegative. Before discretization error
analysis, this comparison applies only to the finite
panel-constant model. The numerical kernel sums and the
simplex values cross-check the implementations to
approximately \(10^{-14}\). The Gaussian radial integrals
are numerically truncated at \(14\), with the panels and
their marginal Gaussian masses defined on the full plane.

For each panel \(C\), label \(i\), and competing label \(j\),
retain the common stationary price differences as two
additional coordinates in the joint moment matrix. A true
sample winner satisfies the ordinary exact score inequality
at every point of the closure of a pure panel. Use that
inequality at the polar probes, multiplied by the panel's
indicator of label \(i\), and take its same-sample
expectation. In a separate family use the exact averaged
score over the entire panel instead of the point probe.
These are genuine necessary winner inequalities for the
panel-constant ordinary class, unlike fixing a separate
price at each probe or using the low-degree Hermite scores.
There are 126 distinct probe rows by assigned panel before
the six label comparisons in the 12-panel run and 252
in the 24-panel run. This model does not assert these
probe inequalities for an arbitrary subpanel assignment.

The first gauge condition imposes the exact skew-square
zero row. The second keeps the weighted mismatch Gram
localizer \((\lambda+CJ)\operatorname{tr}G-\|G\|_F^2\ge0\)
in expectation. The stronger conditional version adds
a two-by-two PSD row
\[
           \mathbb E[1_{\{C\ {\rm assigned}\ i\}}G]\succeq0
\]
for each panel-label, computed from the same joint moments.
It is valid for each actual aligned candidate and all
randomizations supported on such candidates. The rows have
no reliance on the score-winner assumption. A finite
competitor diagnostic checks two-panel transpositions and
the cyclic permutations within a single annulus. Each
preserves the equal panel masses exactly, so the resulting
ordinary stability inequalities hold for global maximizers.

The two-annulus geometry and all the modeled constraints
are invariant under the dihedral symmetries preserving the
labeled reference (common spatial actions with the matching
label permutations). Averaging the moment matrix over this
group preserves the objective and all constraints. After
this reduction the three independent PSD blocks of the
24-panel problem have dimensions \(9,7,16\), with the
last block acting identically on the two equivalent polar
components. This reduction was needed to finish the
conditional-gauge comparison.

## Matched outcomes

All entries are returned numerical objectives for
\(\max(Q-\text{weighted score loss})\). The reported
negative values certify no continuous correlation interval.

| Grid, rate and mismatch floor | Matrix gauge and winner rows | Returned value |
|---|---|---:|
| \(2\times6,\ .90,\ 1/2500\) | Mean gauge, integrated and probe winners | \(+5.95977\,10^{-4}\) |
| same | Skew lifted, same winner rows | \(+5.43610\,10^{-4}\) |
| same | Both scalar gauge rows, without winner rows | \(-2.08630\,10^{-5}\) |
| same | Both scalar gauge rows, integrated and probe winners | \(-2.08712\,10^{-5}\) |
| same | Also conditional matrix gauge | \(-5.41554\,10^{-5}\) |
| \(2\times6,\ .91,\ 1/2500\) | Mean gauge, integrated and probe winners | \(+6.10840\,10^{-4}\) |
| same | Skew lifted, same winner rows | \(+5.57955\,10^{-4}\) |
| same | Both scalar gauge rows, without winner rows | \(-1.96314\,10^{-5}\) |
| \(2\times12,\ .90,\ 1/2500\) | Both scalar gauge rows, integrated and probe winners | \(+5.11375\,10^{-3}\) |
| same | Also conditional matrix gauge, omit winner rows | \(-3.41007\,10^{-5}\) |
| same | Conditional matrix gauge and both winner families | \(-3.41875\,10^{-5}\) |

The \(2\times6\) run at the genuine nontrivial integer grid
cutoff \(D\ge1/6\) gives \(-.00865786\) with both scalar
gauge cuts and integrated winners, compared with about
\(+.00059606\) with mean gauge and the same winners.
At the smaller distance cutoff the near-active negative
comparison has a deficit per unit mismatch of approximately
\(.05207\), close to \(.05195\) at distance \(1/6\).
The \(D\approx .00040081\) incumbent is close to the
reference in its marginal assignments. Its weighted loss
is about \(5.37\cdot10^{-4}\), its unlifted interaction
only \(1.58\cdot10^{-7}\), and its lifted interaction about
\(5.16\cdot10^{-4}\). Thus the small absolute margin is
dominated by the joint second moment, with almost linear
scaling in the distance cutoff. A lower nontrivial grid
cutoff does not resolve actual small-depth deviations.

The attached 24-panel positive point has closest-reference
mismatch \(.37803\), positive numerical joint-PSD margin,
all equality residuals below \(3\cdot10^{-15}\), and
minimum Gaussian winner rows \(.07359\) for the integrated
rows and \(.00621\) for the probes. Its unlifted IC4
deficit is \(.35257\). It passes all 276 transposition
and 22 annulus-rotation competitor checks, with minimum differences
\(.00377\) and \(.02098\), respectively.
It violates a conditional matrix gauge row by a minimum
eigenvalue of \(-.02191\) at panel 11 and label 1
(zero-based). It also violates one same-label triangle
inequality by \(.18772\). The triangle constraints were
not imposed in these matched runs. Thus the positive
incumbent is an explicit numerical obstruction to the
weaker pair lift, even with the two orientation repairs
and the tested genuine winner and permutation conditions.
The conditional matrix gauge removes this point and
changes the solved sign on the refined finite grid.

[Panel model](three_cell_b12_panel_symmetric_lift.py) ·
[Matched numerical receipt](three_cell_b12_panel_experiment.json) ·
[24-panel witness](three_cell_b12_panel_positive_witness.npz.xz) ·
[Witness replay](replay_three_cell_b12_panel_witness.py)

The model uses NumPy, SciPy, CVXPY 1.6.5 and Clarabel
0.11.1. Run the following commands from this directory
in that Python environment.

~~~sh
env OPENBLAS_NUM_THREADS=1 python -B three_cell_b12_panel_symmetric_lift.py --mismatch .0004 --models 0:both:0 1:both:0 2:none:0 2:both:0 2:both:1
env OPENBLAS_NUM_THREADS=1 python -B three_cell_b12_panel_symmetric_lift.py --rate .91 --mismatch .0004 --models 0:both:0 1:both:0 2:none:0 2:both:0 2:both:1
env OPENBLAS_NUM_THREADS=1 python -B three_cell_b12_panel_symmetric_lift.py --d3 --sectors 12 --mismatch .0004 --seconds 65 --models 2:both:0 2:none:1 2:both:1 --witness /tmp/three-cell-b12-panel-run --output /tmp/three-cell-b12-panel-lift.json
python -B replay_three_cell_b12_panel_witness.py
~~~

## An exact panel projection obstruction

Take one reference pair with tangent coordinate \(s\)
and inward depth \(t\), and symmetrically exchange the
two rectangular strips \(1/2\le s\le1\) and \(0<|t|\le\epsilon\).
Use the labels of the respective incident reference sectors.
This is an ordinary balanced partition. Write \(D=1/2500\)
for its total changed mass, fixing \(\epsilon\) by this
equation. Both strips lie entirely inside their adjacent
inner-annulus panels of the \(2\times6\) grid. Directed
Gaussian integrals give \(\epsilon<.0034\).

It meets the exact centroid alignment gauge for this
reference. If \(n\) denotes the normal into the first
reference cell and \(\zeta\) is the integral of depth on
one exchanged strip, the centroid gauge matrix changes
by \(-2 C\zeta\,nn^{\mathsf T}\), where \(C\) is the
length of the difference of the two reference centroid
vectors. This symmetric change is much smaller in
operator norm than \(\lambda=9/(16\pi)\).
The reference pair score vanishes on the reference line
and has normal Lipschitz bound
\(k_r=r\sqrt{2/\pi}/\sqrt{1-r^2}\le1.752\).
Since the conditional mean of \(t\in[0,\epsilon]\)
under its Gaussian density is at most \(\epsilon/2\),
the unprojected score loss per unit mismatch is less
than \(.002978\).

Project by averaging the indicator of each label over
its panel. In this example that places \(D/2\) of each
changed label uniformly in a panel. The projected score
loss per unit \(D\) equals the mean reference gap on
one of those two reflected panels. In the sub-sector
\(1/2\le R\le1,\ \pi/6\le\theta\le\pi/3\), viewed
from the outgoing ray into the cell, both \(z,t\ge1/4\).
The reflected score formula bounds the gap below by
\[
 \Phi\!\left(\frac{.90}{4\sqrt{.19}}\right)
   \left[2\Phi\!\left(\frac{.90}{4\sqrt{.19}}\right)-1\right].
\]
The sub-sector occupies a fraction \(e^{-1/8}-e^{-1/2}\)
of the inner adjacent panel. The resulting directed
lower bound on projected loss per unit \(D\) is
\(.07585317\). Thus the score-loss inflation exceeds
\(.07287607 D\) in the witness and exceeds \(.14D\)
after the IC4 score weight \(1.9988\). Both the true
and projected transfers lie where \(\chi=1\).
The inflation is first-order in \(D\) as \(\epsilon\to0\)
while the unprojected loss is \(O(D^2)\).
This rules out a generic relative score-loss replacement
bound for panel projection under exact balance and gauge.

The exchange does not satisfy actual stationarity.
Across its reflected chambers the reference pair
score derivative lower bound is \(.82t\) for the
reference score gap at depth \(t\le\epsilon\).
The antisymmetric correction from the two exchanged
strips has magnitude at most
\[
       \frac{2r\phi(0)\epsilon^2}{(1-r^2)^{3/2}}\,t
\]
by subtracting the two translated normal Gaussians and
using \(1-e^{-x}\le x\). This is smaller than
\(.001t\). Hence the true pair scores remain strictly
ordered at the two reflected swapped points, opposite
to their assignments. No common price difference can
make those two inequalities hold simultaneously.

There is also a generic operator projection lower
bound on the same grid. For the normalized linear
Hermite \(H(x)=x_1\) and panel averaging \(P\), put
\(u=H-PH\). The exact first moment on each radial
annulus gives
\[
 \|u\|_2^2=1-\frac{m_-^2+m_+^2}{4}
        \left(\frac{\sin(\pi/6)}{\pi/6}\right)^2 ,
\]
where \(m_\pm\) are the conditional means of radius.
By Hermite positivity,
\(\|T_r-PT_rP\|_{\rm op}\ge r\|u\|_2^2\).
At \(r=.90\) the directed lower bound exceeds
\(.14306801\). The standard balanced charge obtained
by multiplying by \(2/3\) exceeds \(.09537867\).
This explains a separate failure of a generic operator
projection error at this mesh size.

## Relative replacement bounds with actual assignment information

Let \(A\) be an ordinary balanced stationary winner,
with one price per label and its actual Gaussian
scores. Take panels \(C\) on which the reference is
constant, with diameters \(h_C\), and keep the
partition unchanged outside their union.
Let \(B\) be an ordinary or fractional balanced
replacement using only labels of positive \(A\)-support
in each panel. If the assigned label of \(A\) at \(x\)
is \(i\) and a possible new label is \(j\), choose a
point \(y\) of label \(j\) in the same panel.
The stationary inequalities at \(x,y\) bound the
adjusted pair score gap at \(x\) by \(k_r h_C\).
The global masses of \(A,B\) agree so all price
terms cancel. Expanding the quadratic energy and
discarding the favorable term \(-Q_r(A-B)\) gives
\[
 S_r(A)-S_r(B)\le
   2 k_r \sum_C h_C d_C(A,B),
 \qquad
 d_C(A,B)=\int_C
                \left[1-\sum_i1_{A_i}B_i\right]\,d\gamma_2 .
\]
For \(B=PA\), the mismatch inside a panel of mass \(p_C\)
is \(p_C(1-\sum_i q_{Ci}^2)\), at most twice the
true mismatch \(D_C\) with the reference there.
The same is true on average for support-preserving
transportation rounding with mean \(PA\) and
exact balance in every integral output. Its
expected energy loss is therefore at most
\(4 k_r\sum_C h_C D_C\).
An integral version uses equal Gaussian panel masses
and compatible integer quotas. The fractional averaged
version requires neither integrality nor equal masses.
This is a competition-based stability replacement
bound. It is not a bound for simple reference regret
under panel averaging.

If a fractional or ordinary replacement matches both
the Gaussian masses and first moments of each label
inside every panel, Taylor expansion cancels the affine
part of each score exactly. The Hessian operator norm
of \(T_r1_{A_i}\) is at most
\[
        \Lambda_r=4\phi(1)r^2/(1-r^2) < 4.67
\]
on the band. This follows by evaluating each unit
directional second derivative against the conditional
score and bounding \(\mathbb E|Z^2-1|=4\phi(1)\).
The same energy expansion yields
\[
                   S_r(A)-S_r(B)
                     \le4\Lambda_r\sum_C h_C^2 D_C .
\]
Indeed the Taylor remainder is at most
\(\Lambda_r h_C^2/2\) per coordinate, and the summed
label \(L^1\) change is at most \(4D_C\), because the
two assignments have the same mismatch mass in a
reference-pure panel. This estimate needs neither price
information nor stationarity. It quantifies why local
first-moment reconstruction is relevant to a continuous
comparison. It does not construct an integral rounding
with those joint moment constraints, which in general
do not define a transportation polytope.

For an actual remaining \(B_{12}\) candidate use
\(D/L_7\le 7325\) from (IC5). The two bounds above are then
relative to the exact score regret, with respective factors
\(4 k_r\cdot7325\,\max_C h_C\) and
\(4\Lambda_r\cdot7325\,\max_C h_C^2\).
Neither estimate lets the tested coarse panel mesh
certify the continuum. In particular, the integer
transport rounding does not automatically preserve
the exact centroid gauge in each rounded sample.

[Directed projection checks](check_three_cell_b12_panel_projection.py)
