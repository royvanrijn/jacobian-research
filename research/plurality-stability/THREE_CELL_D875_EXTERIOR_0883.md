# Exterior D875 comparison at \(883/1000\)

At \(r=883/1000\), every balanced circular width profile with fixed D875
moment \(|\beta|>47/2000=.0235\) has aligned-arc stability below the
simplex by more than \(4.2\cdot10^{-7}\). The bound covers the entire
feasible moment polygon outside that ball, without a stationarity
hypothesis.
[Fixed D875 moment](THREE_CELL_D875_EXTERIOR_0881.md)

The proof reuses the angular and radial step test representations from
the comparison at \(.8825\). Each selected radial head Gram, tail and
priced three-label support is recomputed at \(r=.883\). Some radial rows
were adjusted and difficult regions use new simultaneous angular and
radial residual prices. The exact replay uses rational shell boundaries,
coefficients and step tests throughout. Floating fitting supplies only
the proposed input.
[Radial residual prices](THREE_CELL_D875_RADIAL_RESIDUAL_PRICES.md)

The two ordered triangles of the fixed D875 polygon are recursively
subdivided. There are 36 leaves whose vertices lie in
\(|\beta|\le.0235\), and 239 priced leaves covered by 38 selected
witnesses. On each priced leaf the selected witness bounds the
aligned-arc stability minus the simplex value by a convex quadratic in the moment
coordinates. The three vertex evaluations are below
\(-4.2\cdot10^{-7}\). The checker verifies the exact cover, the
relabeling-invariant price evaluations and the reserve. The largest
signed bound corresponds to a reserve of more than \(4.2492\cdot10^{-7}\).

## Exterior comparison on the closed slab

For every profile with \(|\beta|>.0235\), the left endpoint at \(.8825\)
has reserve \(1.1\cdot10^{-6}\). When the moment norm is at most \(.028\),
the stored relative reserve \(.002\) gives the bound
\(.002(.0235)^2=1.1045\cdot10^{-6}\). Beyond \(.028\) the established
exterior reserve \(1.7\cdot10^{-6}\) applies. Thus both endpoints cover
the same class. The directed squared-rate chord with curvature cap
\(1.04\) gives strict comparison throughout \([.8825,.883]\) on this
exterior class.
[Left inner comparison](THREE_CELL_D875_INNER_08825.md#exact-comparison-and-joining-margins)
· [Left exterior comparison](THREE_CELL_D875_EXTERIOR_08825.md)
· [Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)

## Global conclusion

The inner proof supplies strict comparison for nonconstant widths
on the same slab through \(|\beta|=.0235\). The two proofs therefore
extend unrestricted three-cell optimality through \(883/1000\).
Equality for constant widths gives the regular centered simplex by
circular rearrangement and common angular alignment. Dimension
reduction transfers uniqueness to every \(d\ge2\), modulo the
orthogonal pose, label permutation and null sets. The balanced
low-influence voting consequence holds at every fixed rate in
the resulting lower interval.
[Inner comparison](THREE_CELL_D875_INNER_0883.md) ·
[Equal widths](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#circular-balance-and-compatibility-of-first-angular-moments) ·
[Dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

[Directed checker](check_three_cell_d875_exterior_0883.py)
· [Selected inputs](three_cell_d875_exterior_0883.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_exterior_0883.py --workers 6 --full
