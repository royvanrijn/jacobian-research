# Complete comparison on the upper positive D900 ray through .920

For every balanced measurable width profile with physical
probe coordinates at \(.920\) satisfying
\[
 (x_1,y_1)\in[.208,.229]\times[.106,.125],\qquad
 x_2\ge0,\quad y_2\ge.14,
\]
the independently aligned-arc value is strictly below the
three-sector simplex value throughout \([.892,.920]\).
The same profile is tested at both endpoints. Arbitrary
phase coordinates and ordinary angular assignments are
included in this comparison.

## Common quadratic and verified support planes

The six fixed prices used in the replay share the \(16\)-coordinate
physical and angular head and the same positive quadratic
\(q(z)=\sum_j d_jz_j^2\) in rational diagonal coordinates \(z\).
The [inverse-Gram improvement](THREE_CELL_ANGULAR_RADIAL_RANK_CAP.md)
reduces the two squared angular rank factors and updates each
price using its own exact step template. Directed enclosures
charge the template-center rounding in each affine intercept.
Thus the aligned gain is bounded above by
\[
 q(z)+\min_i(C_i+\ell_i\cdot z).
\]

The [negative-ray support bank](THREE_CELL_D900_NEGATIVE_RAY_COMPLETE_0920.md#unconditional-support-inequalities-from-the-price-duals)
works on this region without a sign restriction. The additional
positive-ray planes use the same head normalization, Gaussian
kernel and ordinary balance. Every plane used by a witness is
checked directly over the width triangle. A width lattice can
propose a separating normal when a head in the outer polytope
has no compatible balanced width law. Its sample values play
no role in the directed upper bounds.

The positive-ray tree verifies the shared physical moment
planes and the normalized root bounds. The plane
\(y_2-(5/9)x_2\ge-.230\) is automatic on the proposed region
because the physical support also bounds \(x_2<.666\).

## Price blends and conditional contraction

The first price replays cover 35 leaves, including 16 with
strict infeasibility certificates. A convex blend of the two
original affine prices bounds the minimum from above. Its
quadric is \(q\) itself, so one square secant is enough for each
leaf. Exact blends and common Gaussian support cover 28 more
leaves.

For the other leaves introduce \(s\) with
\(s\le C_i+\ell_i\cdot z\) for every \(i\). To test the gain
bound we may take \(s\) to be the minimum of those prices. Its
range lies in \([-1,1]\) on the verified root. Replace \(q\)
by the sum of its coordinate secants. If the affine
upper for \(q(z)+s\) is at least \(-.000900\), retain the
corresponding affine constraint on the potentially adverse
set. Contract coordinates by exact linear inequalities
from the verified support planes and the retained constraints.
Recompute the secants and repeat. If the final affine upper
is strictly below the target, or the retained constraints
are infeasible, the entire initial leaf is certified.

All upper bounds are proved by nonnegative dyadic
multipliers for the corresponding inequalities. The verifier
evaluates the affine residual from rounding the multipliers
on the current rational coordinate intervals. The numerical
linear programs only supply choices of contractions, cuts
and multipliers.

## Whole upper positive ray and interval join

The original rational bisection has 424 terminal boxes.
After the 63 initial price comparisons, 27 further splits
refine the remaining portion. The 388 conditional proofs
certify every new terminal box of that portion. The verifier
reconstructs the bisection and checks that the two sets of
accepted boxes are disjoint and cover all 451 terminal boxes.

The [clipped .892 comparison](THREE_CELL_D900_RECENTER_0920.md#clipped-left-reserves-for-the-full-first-rectangles)
supplies a uniform left deficit of \(.000126126\). The
right deficit exceeds \(.000900\) for every profile in the
region, so the [piecewise squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md#piecewise-curvature-on-892920)
proves strictness on the entire band. Together with the
[negative ray](THREE_CELL_D900_NEGATIVE_RAY_COMPLETE_0920.md),
this leaves the low positive-ray slice and other first-head
regions in the global proof.

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_positive_ray_high_0920.py --full-price

The [exact replay packet](three_cell_d900_positive_ray_high_0920.json.xz)
stores the head cover, prices, added Gaussian supports, and
dyadic witnesses for every contraction. The full option
also verifies the Gaussian intercepts of all six prices.
