# Shared categorical and balanced competitor pilot at \(r=.905\)

These floating-point experiments use ordinary balanced planar
assignments. The same assigned label at a point determines each
kernel moment, the slope, the angular regret, and the gain under a
fixed balanced rearrangement. For these test shapes we use the
fixed-assignment dilation derivative \(B(r)\) from (CPQ4) in place
of the stationary \(\Lambda\). The tables are diagnostics for the
comparison in (CPQ11). The shapes have a value deficit, and none is
asserted to be a right contact or a stationary partition.
[Retained calibration](THREE_CELL_POSITIVE_DILATION_PAIR_CALIBRATION.md#retaining-the-calibration-regret)

## Complete finite panel pool

Divide the plane into six equal angular sectors and two radial bins,
and assign one label per panel. For inner mass \(1/2\) take all 34,650
balanced assignments, with four panels per label. For inner mass
\(1/1000\) take all 8,100 assignments with two panels of each label
per radial bin. The angular phase is selected among reference poses
whose rays lie on grid boundaries. The test removes the reference
poses, retains the right-contact sign of the fixed-assignment slope,
and records the candidates with \(H_{\rm cal}-r(4r^2-3)\tau-
(r^2/100)\mathscr C>2.5\cdot 10^{-8}\), under the listed value tolerances.
The displayed regret floor is the contact benchmark for comparison
with the exact weighted regret separately computed on each shape.

| Inner mass | Allowed value deficit | Candidates above the benchmark | No detected single-orbit improvement | No detected equal-mass transposition |
|---|---:|---:|---:|---:|
| \(1/2\) | \(.1\) | 36 | 36 | 0 |
| \(1/1000\) | \(10^{-4}\) | 1,068 | 72 | 0 |

Every physical orbit move permutes the three labels in its orbit.
The competing transposition can exchange two angular sectors in
one radial bin, or any two panels when the two bins have equal mass.
These moves preserve the exact ordinary balance. We integrate all
pair moments against the same polar Mehler kernel and compare the
full stability of the permuted assignment. Both runs use 35 radial
and 22 angular Gauss nodes per panel with radius cutoff 9.

For example, the small-bin labeling \((0,0,1,2,1,2)\) inside and
\((0,0,2,2,1,1)\) outside has value deficit about \(2.414\cdot10^{-5}\).
There is zero gain from every single physical orbit permutation.
A transposition exchanges the two misassigned angular panels and
recovers a simplex, with gain about \(2.414\cdot10^{-5}\). The
dilation-side excess after the contact penalty proxy is about
\(.001412\); the exact weighted regret term is about \(.001165\).
The joint row-moment bound (CPQ15) retains about \(.000585\) on
the same assignment. Thus changing the per-orbit label multiset can matter even for
small defects. The closest nonreference value deficits in the two
pools are approximately \(.04688\) and \(1.233\cdot10^{-5}\).

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_cpq_polar_panels.py --radial 35 --angular 22 --mass .5
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_cpq_polar_panels.py --radial 35 --angular 22 --mass .001

## Ring templates with varying angular widths

In each of three equal-mass Gaussian annuli, take consecutive
arcs with widths \(1/3+v,1/3-v/2,1/3-v/2\). The three choices of
which annulus has \(v=a\), with \(v=-a/2\) on the other two,
give exactly balanced ordinary assignments for each tested
\(a\in\{.01,.04,.15\}\). An angle-conditioned competitor permutes
equal-mass radial panels at each angle, keeping the conditional
label quota. A second competitor selects an exchange of two
pure polar rectangles of equal Gaussian mass, allowing different
angles. Both are exactly balanced; their gain is evaluated by
retaining the common radial and angular assignment in both
arguments of the Mehler kernel.

At nine radial panels the fixed-angle competitor has a positive
numerical gain for all three middle-wide cases and two outer-wide
cases. It stays put for the three inner-wide cases. For the
inner-wide \(a=.15\) shape, \(H_{\rm cal}\simeq.47072\),
\(r^2\mathcal R/(2h^4)\simeq.22144\), the incoming regret term in
(CPQ11) is about \(.000266\), and the value deficit is \(.01789\).
The two-rectangle competitor finds gain about \(.000872\) on
this shape and \(.000136\) on the \(a=.04\) inner-wide shape.
It finds positive gain on all six \(a=.04,.15\) shapes at 144
angular panels. A reflected middle-ring control, which has both
two-equal and opposite cyclic physical orbits, also improves.
The 144-panel single exchange test has zero reported gain on the
three \(a=.01\) shapes. At 576 angular panels, the reported gain is
positive for all ten shapes, including all three \(a=.01\) cases.

There is an exact stationary obstruction on the base ring templates.
On every radius the cosine coefficient of \(f_1-f_j\), \(j=2,3\),
is strictly positive in the direction of the fixed label-1 center.
This follows by integrating the cosine over the arcs: the other
centers have cosine \(-\cos(\pi p_j)<0\) for \(0<p_j<1/2\).
The first angular Mehler kernel is strictly positive on pairs of
positive radii, so \(T_r(f_1-f_j)\) has a strictly positive cosine
coefficient on every such circle. A jump of widths between adjacent
rings gives a circular \(1/j\) interface arc of positive length.
The actual winner equation would make \(T_r(f_1-f_j)\) constant
on the arc, and analyticity would make it constant on the circle.
This contradicts the positive coefficient. The argument applies
more generally to a pair with a sign-definite fixed first harmonic
and a positive-length circular contact arc.

The results motivate changing the per-orbit quotas in the shared
assignment model. They do not give an upper bound on \(H_{\rm cal}\)
for tied maximizers. That bound still requires joint enforcement
of exact value contact, the one-sided slope and maximality on the
same underlying assignment, including candidates outside the
two finite pools.

    OPENBLAS_NUM_THREADS=1 PISCAL_RADIAL_PANELS=9 PISCAL_RADIAL=28 PISCAL_FOURIER=88 PISCAL_ANGULAR_PANELS=576 .venv/bin/python -B research/plurality-stability/experiment_three_cell_cpq_balanced_swaps.py
