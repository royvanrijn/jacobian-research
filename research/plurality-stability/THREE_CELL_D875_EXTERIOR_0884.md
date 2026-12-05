# Exterior D875 comparison at \(221/250\)

At \(r=221/250=.884\), every balanced circular width profile with fixed
D875 moment \(|\beta|>11/500=.022\) has aligned-arc stability below the
simplex by more than \(1.8\cdot10^{-6}\). This statement covers the
entire feasible moment polygon outside that ball.
[Fixed D875 moment](THREE_CELL_D875_EXTERIOR_0881.md)

The proof transports existing radial and angular prices, raises the
angular cutoffs, and refits the radial and angular prices on unresolved
regions. Every selected price is replayed at \(r=.884\). The replay
verifies the radial head Gram, tail, balanced step test and pointwise
three-label support using exact rational inputs and directed
arithmetic. The fit only proposes those inputs.
[Radial residual prices](THREE_CELL_D875_RADIAL_RESIDUAL_PRICES.md)

Subdivision of the two ordered moment triangles yields 54 inner leaves
and 398 exterior leaves. For an inner leaf the bound
\(|\beta|\le.022\) follows from the vertex bounds and convexity. Every
exterior leaf uses one of 50 selected witnesses. Its upper bound on
aligned-arc stability minus the simplex value is a convex quadratic in
the moment. The checker verifies the exact tree and the strict upper
bound at all three vertices of every exterior leaf. The smallest
certified reserve exceeds \(1.9063\cdot10^{-6}\).

The \(.8835\) unrestricted theorem gives a nonnegative reserve on the same
moment region. The right endpoint reserve already exceeds the required
chord charge. The directed squared-rate chord with cap
\(1.05\) joins the two exterior comparisons throughout
\([.8835,.884]\).
[Left endpoint comparison](THREE_CELL_D875_EXTERIOR_08835.md)
· [Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)

## Global conclusion

The inner proof supplies strict comparison for nonconstant widths on the
same slab for \(|\beta|\le.022\). The two proofs extend unrestricted
balanced three-cell optimality to \(221/250\). For constant widths,
the circular comparison gives equality only for the regular centered
simplex. Dimension reduction transfers uniqueness to every \(d\ge2\),
up to the orthogonal pose, labels and null sets. The balanced
low-influence voting consequence holds at each fixed rate in the
resulting interval.
[Inner comparison](THREE_CELL_D875_INNER_0884.md) ·
[Equal widths](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#circular-balance-and-compatibility-of-first-angular-moments) ·
[Dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

[Directed checker](check_three_cell_d875_exterior_0884.py)
· [Selected inputs](three_cell_d875_exterior_0884.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_exterior_0884.py --workers 6
