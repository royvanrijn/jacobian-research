# Exterior D875 comparison at \(1767/2000\)

At \(r=1767/2000=.8835\), every balanced circular width profile with fixed
D875 moment \(|\beta|>47/2000=.0235\) has aligned-arc stability below the
simplex by more than \(2.4\cdot10^{-6}\). This statement covers the
entire feasible moment polygon outside that ball.
[Fixed D875 moment](THREE_CELL_D875_EXTERIOR_0881.md)

The proof transports accepted radial and angular prices and refits the
regions where transport gives a weak bound. Every retained price is
replayed at the stated rate. Its radial head Gram, tail, balanced radial
test and local three-label support are checked independently of the
floating search. Two prices near the moment-ball boundary use the finer
radial and width quadratures and the larger angular cutoff verified in
the input.
[Radial residual prices](THREE_CELL_D875_RADIAL_RESIDUAL_PRICES.md)

Subdivision of the two ordered moment triangles gives 37 inner leaves
and 313 exterior leaves. The norm condition on an inner leaf is checked
at its three vertices. Each exterior leaf uses one of 47 retained
prices. Its upper bound on aligned-arc stability minus the simplex value
is a convex quadratic in the moment, so the three vertex checks certify
its whole leaf. The largest upper bound gives a reserve exceeding
\(2.4501\cdot10^{-6}\).

The \(.883\) exterior comparison gives reserve \(4.2\cdot10^{-7}\)
when \(|\beta|>.0235\), which includes the whole \(.0235\) exterior class.
The squared-rate chord with cap \(1.04\) therefore joins the two
exterior comparisons throughout \([.883,.8835]\).
[Left endpoint comparison](THREE_CELL_D875_EXTERIOR_0883.md)
· [Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)

## Global conclusion

The inner proof supplies strict comparison for nonconstant widths
on the same closed slab through \(|\beta|=.0235\). The two proofs
extend unrestricted balanced three-cell optimality to \(1767/2000\).
Equality for constant widths gives the regular centered simplex by
circular rearrangement and common angular alignment. Dimension
reduction transfers uniqueness to every \(d\ge2\), modulo the
orthogonal pose, label permutation and null sets. The balanced
low-influence voting consequence holds at each fixed rate in the
resulting interval.
[Inner comparison](THREE_CELL_D875_INNER_08835.md) ·
[Equal widths](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#circular-balance-and-compatibility-of-first-angular-moments) ·
[Dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

[Directed checker](check_three_cell_d875_exterior_08835.py)
· [Selected inputs](three_cell_d875_exterior_08835.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_exterior_08835.py --workers 6 --full
