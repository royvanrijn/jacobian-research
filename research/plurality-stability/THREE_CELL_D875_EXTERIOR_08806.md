# A complete D875 interval join through \(4403/5000\)

At \(r=4403/5000=.8806\), every balanced width profile with
fixed D875 moment \(|\beta|>.020\) has aligned-arc stability
below the simplex by more than \(8.4\cdot10^{-7}\).
The comparison is over the full feasible first-moment polygon
outside the stated moment ball. It uses no stationarity or
maximizing-profile assumptions.
[Fixed probe and endpoint setup](THREE_CELL_D875_ENDPOINT_JOIN.md)

The exterior comparison joins to the available inner comparison.
Thus the regular simplex is the unique balanced three-cell Gaussian
maximizer in every \(d\ge2\), up to rotations, relabeling and null
sets, for every \(0<r\le4403/5000\). The three-candidate balanced
low-influence voting transfer holds at each fixed rate in that range.

## Local radial coefficients and angular prices

Keep the physical D875 label moments. Transport the original
rank-one row coefficients \(c\) to \(c+(1-c)\eta\), using the
row-specific \(\eta\) in the exact input. If the old projected
coefficient including the tail is \(c+t_0\), use
\(c+(1-c-t_0)\eta+t_1\) with \(t_1=.000056551\).
The degree-48 radial checks retain the fixed ordinary balance
projection and verify every transported Gram inequality at the
new rate. The exterior includes the five refits from the
\(.8803\) endpoint, using their corresponding transported rows.

The nine new prices are assigned to finite regions of the two
ordered first-moment triangles. The three broad near-boundary
regions close by choosing their radial coefficients and angular
prices jointly. Each such price has its own piecewise-constant
radial schedule and rank-one modal coefficient \(\tau\).
For a schedule \(c(t)\) the radial comparison is
\[
  Q_r(p)\le \int c(t)d_*(t)|p(t)-(1,1,1)/3|^2\,d\nu(t)
                        +\tau|\beta|^2.
\]
To verify it, subtract the common tail from each stored
\(c(t)\), use the resulting reciprocal row in the degree-48
Gram integral, and compare with the inverse of the rank-one
precision matrix. The same schedule enters the directed price
support. This retains the conditional radial dependence of
the angular price and avoids inflating one common row across
the entire polygon. The stored schedules and all prices are
exact rationals. The numerical fit only proposed inputs.

## Complete cover

The cover starts from the original D875 exterior subdivision
and uses up to four further triangle subdivisions at an
inconclusive leaf. The rank-one upper is convex in the two
moment coordinates. It is tested at the three vertices. Sorting
its label-price coordinates in the opposite order to the label
moments selects a valid simultaneous relabelling of its price,
balance and phase vectors. The price intercept is invariant under
that relabelling. The two-probe test uses the same interpolated
rectangle hull for the moment strips as in the earlier endpoint
comparison. There are ten leaves inside \(|\beta|\le.020\),
555 strict rank-one leaves, 61 strict two-probe leaves and no
unresolved leaves.

[Directed checker](check_three_cell_d875_exterior_08806.py)
· [Exact inputs](three_cell_d875_exterior_08806.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_exterior_08806.py --workers 6

## Continuous interval and equality

On the entire exterior class \(|\beta|>.020\) the older endpoint
\(.88\) pays a margin of \(6\cdot10^{-7}\), and the new point
\(.8806\) pays \(8.4\cdot10^{-7}\) on the same fixed moment class.
The squared-rate chord with second-degree cap \(137/500\) and
curvature bound \(1009/1000\) joins these endpoint margins
strictly throughout \([.88,.8806]\).
On \(|\beta|\le.020\), the strict inner comparison through
\(.8803\) and the joined relative comparison on \([.8803,.881]\)
give strictness on the entire added interval for every nonconstant
width profile. The two regions exhaust all widths. The equal-width
case and the reduction to every admissible dimension follow
as in the earlier endpoint join. The [complete comparison through \(.881\)](THREE_CELL_D875_EXTERIOR_0881.md) continues this interval.
[Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
· [Inner relative comparison](THREE_CELL_D875_RELATIVE_INNER_JOIN.md)
· [Equality and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_exterior_08806.py --workers 6 --full

The full command also replays the inner comparison and its
left endpoint reserves. The earlier theorem through \(.8803\)
and its supporting inputs remain dependencies of this extension.
