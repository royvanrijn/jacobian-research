# A complete D875 interval join through \(881/1000\)

At \(r=881/1000\), every balanced width profile with fixed D875
moment \(|\beta|>53/2500=.0212\) has aligned-arc stability
below the simplex by more than \(5\cdot10^{-6}\).
The comparison exhausts the feasible first-moment polygon
outside the stated moment ball. It applies without stationarity
or maximizing-profile assumptions.
[Fixed moment and earlier endpoint comparison](THREE_CELL_D875_ENDPOINT_JOIN.md)

Together with the available inner comparison, this proves that
the regular simplex is the unique balanced three-cell Gaussian
noise-stability maximizer, up to rotations, relabeling and null
sets, for every \(0<r\le881/1000\) in every dimension \(d\ge2\).
The balanced low-influence three-candidate voting consequence
follows for each fixed rate in that interval.

## Transport and local radial schedules

Use the physical D875 probe and the exact moment caps from the
earlier comparison. The input specifies row-dependent mixtures
toward one for the original radial coefficients, plus the same
positive tail for every transported row at \(.881\).
The projected two-probe schedules are transported using the
reciprocal-row rule of the earlier endpoint comparisons. Keep
the original angular price bank and the five angular refits
from \(.8803\).
[Transport and adaptive schedules at \(.8806\)](THREE_CELL_D875_EXTERIOR_08806.md)

When a transported price is too weak, fit a common balanced
angular price and a radial schedule for that part of the
polygon. For each new or transported schedule the verifier
independently checks the radial comparison
\[
  Q_r(p)\le\int c(t)d_*(t)|p(t)-(1,1,1)/3|^2\,d\nu(t)
                         +\tau|\beta|^2.
\]
It then recomputes the signed angular intercept using the
same verified schedule. The annular coefficients and
precision coefficients are exact rationals. The angular
and balance fields are integer tables with fixed dyadic
normalization. A floating fit only proposes those fields.

## Joint choice of shell and angular prices

There is a convex formulation for choosing the radial shell
coefficients together with the angular and balance prices.
Fix the rank-one exponent penalty \(\tau\), the physical probe,
a positive tail allowance \(t_0\), and a vector \(m_0\) in the
finite Laguerre coefficient space. For shell \(J_j\) put
\(v_j=1/(c_j-t_0)>0\) and define
\[
 A_j(m_0)=\int_{J_j}\frac{(L(t)-m_0)(L(t)-m_0)^{\mathsf T}}{d_*(t)}
                                                          \,d\nu(t).
\]
Here \(L(t)\) is the same finite vector of weighted Laguerre
functions as in the actual replay. The exactly centered Gram
\(G(v)\) is bounded above by \(\sum_jv_j A_j(m_0)\), since the
exact weighted mean minimizes the matrix variance. In fact
the difference is the outer product of the mean error times
the reciprocal-row mass. It therefore suffices to impose the
affine positive-semidefinite constraint
\[
       P_\tau^{-1}-\sum_jv_j A_j(m_0)\succeq0,
\]
where \(P_\tau\) is the rank-one precision matrix.

For fixed widths the contribution of the radial schedule to
the priced bound is linear in \(t_0\) and a sum of nonnegative
multiples of \(v_j^{-1}\). The angular-price term is a positive
semidefinite quadratic, and the balance and moment contributions
are affine. The pointwise maximum over widths and the maximum
over a fixed moment polygon preserve convexity. Thus at fixed
\(\tau\) and \(m_0\) the exact support upper and this sufficient
Gram constraint can be optimized jointly over \(v_j\) and the
prices. The directed proof can still use the sharper exactly
centered Gram. This gives another way to generate witnesses;
the endpoint replay uses the stored exact prices.
[Signed angular-price upper](THREE_CELL_RADIAL_ANGULAR_PRICES.md#angular-variance-prices-with-shared-widths)

## Complete cover

Start from the earlier moment triangles and preserve their
previous subdivisions. At every leaf outside the inner
moment ball, try all rank-one prices and the projected
two-probe comparison. A rank-one bound is convex in the two
first-moment coordinates, and its price is sorted opposite
to the ordered labels by simultaneous relabelling of its
balance and phase fields. The two-probe bound uses the
standard interpolated rectangle hull for the moment strips.
An unresolved leaf can be subdivided up to four additional
times. The replay has 11 inner leaves, 535 strict rank-one
leaves and 35 strict two-probe leaves. No leaf remains
unresolved.

[Directed replay](check_three_cell_d875_exterior_0881.py)
· [Exact inputs](three_cell_d875_exterior_0881.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_exterior_0881.py --workers 6

## Continuous join and equality

The left endpoint \(.8806\) supplies reserve \(8.4\cdot10^{-7}\)
on \(|\beta|>.020\), hence on the common exterior
\(|\beta|>.0212\). The right endpoint supplies \(5\cdot10^{-6}\)
on that same class. The directed squared-rate chord joins
these reserves with surplus greater than \(10^{-5}\).
The matching seam comparison treats every \(|\beta|\le.0212\)
throughout \([.8806,.881]\). Thus every nonconstant balanced
width profile has a strict aligned-arc deficit on the whole
new slab. The constant-width equality case, dimension
reduction and voting transfer apply as before.
[Left endpoint reserve](THREE_CELL_D875_EXTERIOR_08806.md)
· [Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
· [Inner seam](THREE_CELL_D875_SEAM_JOIN.md)
· [Equality and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_exterior_0881.py --workers 6 --full

The full command also replays the left anchor and inner components.

For the same exterior class, the new left reserve also pays
the interior squared-rate chord from \(.881\) to \(.8825\)
if the right endpoint has nonpositive aligned-arc gain.
The curvature bound on that wider band is \(1.04\).
The right endpoint comparison and the inner comparison for
the added slab are separate obligations.
