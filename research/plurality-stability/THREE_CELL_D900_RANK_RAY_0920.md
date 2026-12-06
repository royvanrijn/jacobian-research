# Directed angular-head comparison on the negative D900 ray

Use the first physical moment rectangle
\([.208,.229]\times[.106,.125]\) and the negative second-head
condition \(x_2\le0\), retaining the sixteen normalized physical
and angular coordinates at \(\rho=.920\). The complete rational
head tree has 442 leaves. The sharper common price proves a
strict same-profile comparison on 209 of those leaves throughout
\([.892,.920]\).

## Transfer of a fixed price

The [original price decomposition](THREE_CELL_ANGULAR_RADIAL_RANK_ONE.md#finite-centering-and-directed-signed-prices)
bounds the aligned gain by a verified pointwise intercept plus
a quadratic head price. Keep that intercept, the two radial
Laguerre probes, the step tests and the original normalization
of the angular coordinates. In the first and second angular
harmonics, replace the squared rank coefficients by \(.804\)
and \(.799\) using the [inverse-Gram comparison](THREE_CELL_ANGULAR_RADIAL_RANK_CAP.md).
The improved expression subtracts
\((1-\lambda_m)|X_m(h)-X_m(\psi)|^2\) for each harmonic from
the original bound. The verifier evaluates \(X_m(\psi)\) by
incomplete Gamma moments in the same finite-row normalization.
It encloses the scalar error from rounding these template
coordinates before redirecting the affine support.

The directed geometry uses the two physical probes with a
common order of labels. It checks every radial support plane.
One of those planes implies \(y_2>-.230\), so
\(y_2-(5/9)x_2\ge-.230\) is automatic on \(x_2\le0\). The
root angular bounds follow from the directed joint support
of the width triangle with ordinary balance. The rational
binary splits preserve the whole root.

## Directed tree and interval join

On each leaf, the square secant in an interval \([l,u]\) is
\((l+u)x-lu\). The updated coefficient and affine correction
give a smaller outside expression using the same leaf
coordinates. The original Lagrange multipliers still give
valid joint support bounds for the new directions. They use
the same ordinary balance and the entire width triangle.

The 209 accepted leaves have .920 deficit strictly above
\(.000900\). The [clipped .892 estimate](THREE_CELL_D900_RECENTER_0920.md#clipped-left-reserves-for-the-full-first-rectangles)
supplies deficit \(.000126126\) at the left endpoint for every
profile in the first physical rectangle. The
[piecewise squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md#piecewise-curvature-on-892920)
then proves strictness across the whole band on each accepted
leaf. The other 233 leaves are in the same exact tree and
require additional inequalities. The tree counts refer to
these fixed leaves and do not measure Gaussian mass or the
distance to a global comparison.

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_rank_ray_0920.py --full-price

The [rational head tree](three_cell_d900_rank_ray_head_0920.json.xz)
contains the initial support multipliers, split history and
accepted leaves. The [fixed price](three_cell_d900_rank_ray_price_0920.json)
contains the exact pointwise tests and stated intercept.
The full replay recomputes that intercept before the joint
head support.

The [complete negative-ray comparison](THREE_CELL_D900_NEGATIVE_RAY_COMPLETE_0920.md)
adds the common Gaussian planes and conditional contraction to
cover all 442 leaves.
