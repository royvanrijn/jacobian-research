# The D875 moment annulus through \(.0212\) at \(.881\)

The existing D875 inner comparison on \([.8803,.881]\) covers
\(|\beta|\le.020\). On the added part of the slab
\([.8806,.881]\), it now covers \(|\beta|\le.0212\).
Every nonconstant balanced width profile in the enlarged region
has aligned-arc stability strictly below the simplex.
[Previous inner comparison](THREE_CELL_D875_RELATIVE_INNER_JOIN.md)

At the right endpoint \(.881\), the two additional closed annuli
\([.0198,.0206]\) and \([.0206,.0212]\) use independent signed
angular prices by frequency. The exact radial compression on
both is the degree-48 fine row with total coefficient
\(.8764590\) and modal coefficient \(.657\). The directed radial
Gram check and the positive phase covariance replay use the
same fixed physical D875 probe as the earlier endpoint argument.
The first coefficient of the profile gain is bounded by the
exact priced triangle comparison with the width grid of 600
and the radial panel densities 1550 and 2100, respectively.
The two verified normalized upper bounds are less than
\(-.0048\). The negative bounds are relative to \(|\beta|^2\)
and use the retained angular loss and the signed remainder.

For the newly added region \(.020<|\beta|\le.0212\), the
\(.8806\) exterior cover gives absolute deficit \(10^{-8}\)
on the left. The right comparison gives absolute deficit at
least \(.0048(.020)^2\). The squared-rate chord joins both
margins strictly throughout \([.8806,.881]\).
Together with the previous inner comparison this proves the
claimed enlargement. The [exterior comparison](THREE_CELL_D875_EXTERIOR_0881.md) completes the full interval.
[Left exterior reserve](THREE_CELL_D875_EXTERIOR_08806.md)
· [Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
· [Directed replay](check_three_cell_d875_seam_join.py)
· [Exact price witnesses](three_cell_d875_seam_0881.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_seam_join.py --workers 2
