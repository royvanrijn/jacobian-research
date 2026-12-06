# A complete affine-price branch of the Low region

## Affine branch

Consider the first-head rectangle \([.172,.201]\times[.166,.196]\)
and \(x_2\ge0,\ y_2\le.08\) for the two physical Laguerre probes of
the [.920 comparison](THREE_CELL_D900_JOINT_MOMENT_0920.md).
Let \(b\in\mathbb R^{16}\) comprise these four physical moment coordinates,
followed by the six normalized weighted sine means and six centered
rank-one phase coordinates of the
[rank-one angular comparison](THREE_CELL_ANGULAR_RADIAL_RANK_ONE.md).
Use polar order 186 for both truncated row normalizations.

The signed wide-Low price gives an upper \(I+\ell\cdot b+q(b)\)
for every balanced profile, with the same quadratic head expression
throughout this region. A second price supplied an affine classifier
\[
  (\ell-\ell_{\rm trial})\cdot b
       \le .095155644885387-.132972199886006 .
\]
The rational normal vector is the ninth inequality in the
[joint head input](three_cell_d900_rank_low_classifier_head_0920.json).
On this complete affine branch the normalized phase means can vary
over their full jointly feasible set. The classifier is a condition
on the head at .920 for a fixed choice of widths.

## Directed comparison

The first eight linear constraints are consequences of the existing
sixteen radial support planes intersected with the specified Low
conditions. The head checker bounds the remaining quadratic price
using an exact rational change of coordinates for its radial part.
The phase diagonals use upper enclosures for the finite normalized
variance coefficients. On each leaf of the 101-leaf cover the
secant inequality for the square reduces the head price to an
affine Gaussian support integral. Its width triangle is complete,
with exact ordinary balance and directed radial and width secants.

The directed outside term satisfies
\[
  \ell\cdot b+q(b)<-.1334267.
\]
The already verified wide-Low price gives intercept
\(I\le.132972199887\). The right-endpoint deficit therefore exceeds
.0004544. On the first-head rectangle the clipped eleven-leaf
[.892 exterior comparison](THREE_CELL_D900_EXTERIOR_0892.md)
gives uniform left reserve .0006994055. The
[scaled squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
with verified curvature upper \(9/5\) pays the same-profile join
with surplus greater than .00020589. Consequently the simplex
strictly beats the aligned-arc value on this affine branch
throughout \([.892,.920]\).

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_rank_low_classifier_0920.py

The replay reads the adjacent rational head input and the canonical
wide-Low price. The option for the full price additionally recomputes
the matching directed intercept.

## The displaced phase box

A second price gives strict comparison over the same entire Low
radial rectangle when all twelve phase coordinates are within
\(.055\) of the [stored center](three_cell_d900_rank_low_displaced_box_0920.json).
The first sine mean for the second label is centered near \(-.09878\).
This box does not require the affine classifier. Its full endpoint
upper is below \(-.0036\). The .892 exterior proof gives strictness
at the left endpoint and the ordinary same-profile chord with
curvature upper \(7.5\) charges at most \(.00294\). The surplus
exceeds \(.00066\) beyond that chord cost when using the computed
right reserve. This proves strict comparison throughout \([.892,.920]\).

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_rank_low_classifier_0920.py --displaced-box --full-price
