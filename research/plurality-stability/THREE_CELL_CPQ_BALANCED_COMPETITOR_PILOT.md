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

## Condition the alignment in the categorical pair relaxation

Use the four quotient cells obtained from two annuli and a
\(120^\circ\) fundamental wedge with two angular panels. Each
orbit cell \(a\) describes three physical panels with common
Gaussian mass \(w_a\). The 27 possible tuples are denoted by \(o\),
with \(n_i(o)\) occurrences of label \(i\). Let \(m_{a,o}\) be the
tuple distribution in the quotient cell and \(J_{ab}(o,u)\) the
joint state of two independent points from cells \(a,b\), including
two independent points when \(a=b\). For a single actual assignment
the joint law is the product \(m_{a,o}m_{b,u}\). The relaxation keeps
the nonnegative arrays with the required common marginals and with
\(J_{ab}(o,u)=J_{ba}(u,o)\). In particular it uses a joint table for
two points of the same orbit cell, without presuming that the points
always carry the same tuple.

In this notation ordinary balance implies the valid conditional
row
\[
 \sum_{b,u} w_b n_i(u)J_{ab}(o,u)=\frac13 m_{a,o}.
 \tag{CB1}
\]
For a trial simplex pose \(U\), let \(d_b(u)\) be the weighted
overlap with \(T\) minus the weighted overlap with \(U\) of
the tuple \(u\) in orbit cell \(b\). The poses used here have
their rays on grid boundaries. If \(T\) is a best alignment
in the tested family, then
\[
 \sum_{b,u} d_b(u)J_{ab}(o,u)\ge0
 \qquad\text{for every }(a,o).
 \tag{CB2}
\]
For an actual assignment this is its global alignment inequality
multiplied by \(m_{a,o}\). Both (CB1) and (CB2) are affine in the
joint tables. To test transitivity of agreement, use three physical
panels with independently drawn points. Each pairwise agreement
probability is a sum in its shared \(J\). The three ordinary
triangle inequalities therefore give valid linear cuts. Value,
slope, the completed square and the angular regret all use these
same joint tables.

Conditioning the alignment has a mathematical role even if
the categorical tables come from a mixture of genuine
assignments. Consider the uniform mixture of all label
permutations of \(T\), scored against the fixed reference \(T\).
The unconditioned alignment test is an equality against every
centered simplex pose. The mixture satisfies exact balance and
has the simplex's value and slope. Whenever the simplex is
globally optimal at the tested rate, no balanced rearrangement
of any mixture component increases stability. Thus any
linear averaged competitor inequality of this kind also holds.
The mixture's average mismatch from the fixed reference is
\(2/3\), and its retained-regret calibration has a positive
excess from the wrong poses. In fact the simplex winning
posterior is at least \(1/3\), and (CPQ10) gives
\(\Psi(1/3)\ge5/162>1/50\). The incoming regret floor therefore
leaves a strictly positive excess on the nonidentity components,
even before the outgoing regret. This relaxed obstruction
persists for exact pair kernels and arbitrary competitor banks.
Condition (CB2) detects it, since a tuple at any fixed reference
orbit identifies the label permutation of the mixture component.

### Test at \(r=181/200\)

Use the integrated Gaussian pair coefficients on the 12 panels.
The linear program imposes step-kernel value contact and the
one-sided slope, and maximizes each of three objectives
independently. At a contact the first two objectives agree
with the CPQ bound and the exact dilation probe, respectively,
after the slope and the selected regret term are subtracted.
Use the fixed-assignment dilation as in the other pilot and
subtract its numerically integrated reference value to center
the objective exactly in the finite program.

| Quotient model | Upper calibration after CPQ11 and slope | Upper calibration after full regret and slope | Maximum reference mismatch |
|---|---:|---:|---:|
| Unconditioned alignment with swaps | \(12.35882\) | \(0\) | \(2/3\) |
| Conditioned alignment | \(0\) | \(0\) | \(0\) |
| Conditioned alignment with swaps | \(0\) | \(0\) | \(0\) |

The table reports inner Gaussian mass \(1/2\). The grid with inner
mass \(1/1000\) gives the same rounded calibrated excess before
conditioning, and all three conditioned objectives are zero to
solver precision. The swaps are all equal-mass transpositions and
the two cyclic permutations on each physical orbit cell. On the
finite model a swap is evaluated by permuting the kernel coefficient
matrix against the same \(J\), so it is an exact balanced competitor
for the step kernel. The conditioned alignment is decisive on this
grid. The additional swaps give no measurable improvement after
it. These runs use ordinary Gaussian quadrature and floating-point
linear optimization.

The result is sensitive to relaxing contact independently. With
inner mass \(1/2\), allowing a slack of \(2\cdot10^{-5}\) in the
step value equality while keeping the slope, conditional alignment
and all competitor rows leaves calibration excess about
\(2.013\cdot10^{-3}\) after the CPQ11 floor. Even subtracting the
full step regret gives excess \(3.559\cdot10^{-4}\). The latter
incumbent has mismatch \(8.10\cdot10^{-5}\) and within-panel
spread \(2.13\cdot10^{-5}\). This isolates the need for a common
correction of the score and pair probes. A small independent
additive error budget in the value test can lose the entire
proposed dilation cap.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_cpq_shared_orbits.py --mass .5
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_cpq_shared_orbits.py --mass .001 --branch conditioned
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_cpq_shared_orbits.py --mass .5 --branch conditioned --value-slack 2e-5

### The remaining projection error and a shared correction

For the unprojected problem let \(P\) be averaging over the
physical panels and let \(u=Pf,\ w=(I-P)f\).
Because \(f\) is ordinary, the total unresolved squared mass is
\[
 V=\|w\|_2^2=1-\|u\|_2^2
       =1-\sum_C\gamma_2(C)\sum_i u_{Ci}^2 .
\]
This variable is already affine in the two-draw tables, by
using same-label agreement for two independent draws in each
physical panel. Set \(V=0\) only when \(f\) is constant on
every physical panel.

For a finite family of self-adjoint pair probes \(K_j\) and
linear probes \(\ell_j\), write the error of replacing \(f\) by
\(u\) in \(F_j(f)=\langle f,K_j f\rangle+\langle\ell_j,f\rangle\)
as
\[
  F_j(f)-F_j(u)=a_j+b_j,\qquad
  a_j=\langle w,z_j\rangle,\quad z_j=(I-P)(2K_j u+\ell_j),\quad
  b_j=\langle w,K_jw\rangle .
\]
All fields are in the common Gaussian Hilbert space of label
vectors. Symmetrize any nonsymmetric kernel before using this
formula. The exact joint correction satisfies
\[
 \begin{pmatrix}(\langle z_i,z_j\rangle)_{ij}&a\\
                 a^{\mathsf T}&V\end{pmatrix}\succeq0,\qquad
 c\cdot b\le V\,\sup\sigma\left(
       (I-P)\Big(\sum_jc_j K_j\Big)(I-P)\big|_{\operatorname{ran}(I-P)}
                         \right)
 \quad\text{for each real }c .
 \tag{CB3}
\]
The lower bound follows by using \(-c\). The Gram entries
are quadratic in the panel probabilities, with coefficients
given by pairings of projected kernel rows. In the retained joint
tables every quadratic product is an affine function, so (CB3)
uses the same assignment as alignment and contact. The signed
quadratic correction can preserve the curvature of a combination
of probes. For fixed measure-preserving panel permutations
the competitor kernels are conjugates acting on the same \(f\),
so their errors also fit (CB3).

For the stability probe the exact off-diagonal operator norm
\(\|(I-P)T_rP\|\) is the square root of the largest eigenvalue of
\[
                 P T_{r^2}P-(P T_r P)^2
 \quad\text{on }\operatorname{ran}P .
\]
It is approximately \(.30536\) and \(.32447\) on the two coarse
grids. Thus setting the corrections to zero can be significant
even when all tuple and balance constraints pass. The successful
conditioned step test has no directed margin for those errors
on the full candidate domain. To bound \(H_{\rm cal}\) on actual
contacts one must enclose the shared projected kernel and score
corrections and exclude the surviving nonconstant assignments,
or show geometric entry for those assignments. The pilot alone
proves no new correlation coverage.
