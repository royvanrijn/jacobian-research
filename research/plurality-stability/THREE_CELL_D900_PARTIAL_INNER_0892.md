# Partial inner D900 comparison through .892

The independently centered-arc envelope is strictly smaller than the
simplex value for every nonconstant balanced width profile of fixed
D900 moment norm at most \(.020\) throughout \([.890,.892]\).
The left reserves come from the full inner comparison at \(.890\).
The right endpoint reserves are:

| Norm interval | Relative reserve |
| --- | ---: |
| \([0,.006]\) | .0094 |
| \([.006,.012]\) | .027 |
| \([.012,.01675]\) | .00507 |
| \([.0167,.019]\) | .000185 |
| \([.01895,.020]\) | .0012 |

The tail-free noise-coordinate chord keeps the \(D_{.888}\) radial row
and verifies the width budget with \(c=.90367763\) and \(\tau=.64\).
Its directed relative curvature debit is below .003083735, giving a
minimum joining surplus above .00599363. There is no positive lower
cutoff on the moment radius in this comparison. For \(\beta=0\),
strictness follows from the same strict radial coefficient when the
widths are nonconstant.

The checker reconstructs the left reserves directly from the
\(.890\) inner receipt and verifies the five right endpoint
bounds before composing the chord.
The last cell uses 12 angular sectors of the common moment direction.
The largest directed upper value across them is below \(-.0012201\).
A test of \([.019,.0215]\) with one common price had positive upper bound
\(.0161069\) at \(.892\). The tested outer annulus \([.0225,.024]\)
has positive upper bound \(.0242472\).
Comparison at larger moments on this slab remains open. The same
chord gives exact targets for extending the inner radius from
\(.020\) to \(.0259\). The left reserves already pay the curvature
charge wherever the moment norm is outside \([.02425,.02505]\),
so a strict point comparison at \(.892\) suffices on those cells.
Inside \([.02425,.02505]\), a right relative reserve of \(10^{-4}\)
is sufficient.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_partial_inner_0892.py

[Relative noise-coordinate chord](THREE_CELL_D900_RELATIVE_NOISE_CHORD.md)
· [Left endpoint inner proof](THREE_CELL_D900_INNER_0890.md)
· [Exact checker](check_three_cell_d900_partial_inner_0892.py)
· [Rational inputs](three_cell_d900_inner_0892_partial.json)
