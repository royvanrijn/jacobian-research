# Exterior D875 comparison at \(353/400\)

At \(r=353/400=.8825\), every balanced width profile with fixed D875
moment \(|\beta|>7/250=.028\) has aligned-arc stability below the
simplex by more than \(1.7\cdot10^{-6}\).
The comparison exhausts the feasible first-moment polygon outside
that moment ball and applies without a stationary or maximizing
profile hypothesis.
[Fixed D875 moment and the previous exterior cover](THREE_CELL_D875_EXTERIOR_0881.md)

The proof transports radial and angular prices where they remain
strict and uses the radial Gram residual in the difficult regions.
The stored prices come with their individual radial schedules,
modal coefficients and angular step fields. The residual prices
also retain a balanced radial step test. The directed evaluator
checks the radial head Gram, the common tail, and each local
three-label width support. It uses exact rational schedules and
test weights. Floating fits only propose witnesses.
[Radial residual prices and directed arithmetic](THREE_CELL_D875_RADIAL_RESIDUAL_PRICES.md)

The proof tree begins at the two ordered triangles of the fixed
D875 moment polygon. Its seven inner leaves have squared moment
norm at most \((7/250)^2\) by convexity. On each of the 199 exterior
leaves, the assigned rank-one price is strictly below the required
upper bound at all three vertices. The same convex quadratic bound
holds throughout that triangle. Oppositely sorting the price and
ordered labels corresponds to a simultaneous relabelling of its
balance, angular and radial tests. Its intercept is invariant under
that relabelling. The checker verifies that the recursion visits
exactly the stored leaves and that all 32 selected prices are used.

The squared-rate chord from \(.881\) joins the left exterior
reserve \(5\cdot10^{-6}\) to this reserve on the common class
\(|\beta|>.028\). The remainder of the continuous comparison
uses the separate inner-ball bound. The scaled curvature bound is
\(1.04\), and the combined endpoints pay its chord charge with a
surplus exceeding \(1.0576\cdot10^{-5}\).
[Continuous inner comparison](THREE_CELL_D875_INNER_08825.md) ·
[Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)

## Global theorem

The outer chord and the inner comparison cover the same fixed
moment polygon and the same closed correlation slab \([.881,.8825]\).
The outer bound is strict, and the inner equality case is the simplex.
Combining with the established interval to \(.881\) gives the unique
balanced Gaussian optimum for all \(0<r\le353/400\), modulo rotations,
label permutations and null sets. The planar conclusion extends to
every dimension \(d\ge2\) by dimension reduction, and the balanced
low-influence voting consequence follows by the existing transfer.
[Dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

[Directed checker](check_three_cell_d875_exterior_08825.py)
· [Selected price and tree inputs](three_cell_d875_exterior_08825.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_exterior_08825.py --workers 6 --full
