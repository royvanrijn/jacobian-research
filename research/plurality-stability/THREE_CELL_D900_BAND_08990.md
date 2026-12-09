# Complete D900 comparison through .899

The independently aligned-arc gain relative to the simplex is
strictly negative for every nonconstant balanced width profile
throughout
\[
 [r_0,r_1]=[449/500,899/1000]=[.898,.899].
 \tag{B4}
\]
This closes the second slab \(I_1=[.8955,.899]\) of the
[two-probe relative chord](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md).
It follows the [band through .898](THREE_CELL_D900_BAND_08980.md), with
the .898 prices as left endpoint data. Two-probe right reserves now
cover six first-head boxes. Together with the earlier bands this
gives unrestricted optimality for every \(0<r\le899/1000\).

As before, \(\beta=(x,y-x,-y)\) is the centered label moment of the
fixed physical D900 probe defined at .90, in descending label order,
and \(b=|\beta|\).

## Inner prices at .899

The single-probe chord SB1 of the
[.8965 band](THREE_CELL_D900_BAND_08965.md) applies on
\(J=[.898,.899]\subset I_1\) with debit below \(.00099112\,b^2\).

The scalar ball of the earlier bands no longer keeps a reserve on
\([0,.006]\) at .899. The least uniform lift that passes its scalar
Gram leaves an upper of \(+.0179\) there. The ball now covers only
\([0,.003]\). It is the .898 ball row with the uniform lift
\(d=69/1024\). The annulus \([.003,.006]\) uses the annular price of
the cell \([.006,.012]\), with the lower norm cap \(.003\). The other
eleven cells are those of the earlier bands, with reserves measured
at .899.

| Norm interval | Ordered moment angle | Reserve at .899 |
| --- | --- | ---: |
| \([0,.003]\) | All | .0656 |
| \([.003,.006]\) | All | .0793 |
| \([.006,.012]\) | All | .068 |
| \([.012,.01675]\) | All | .0443 |
| \([.0167,.019]\) | All | .0357 |
| \([.01895,.020]\) | All | .0461 |
| \([.01995,.0215]\) | All | .0471 |
| \([.02145,.0235]\) | \(0^\circ\)–\(20^\circ\) | .058 |
| \([.02145,.0235]\) | \(20^\circ\)–\(40^\circ\) | .0577 |
| \([.02145,.0235]\) | \(40^\circ\)–\(60^\circ\) | .0471 |
| \([.02345,.02595]\) | \(0^\circ\)–\(20^\circ\) | .0319 |
| \([.02345,.02595]\) | \(20^\circ\)–\(40^\circ\) | .0131 |
| \([.02345,.02595]\) | \(40^\circ\)–\(60^\circ\) | .0093 |

The left and right norm partitions differ only at .003. The checker
joins them on their common refinement. It verifies the SB1
inequality on all 22 norm-angle pieces with minimum surplus above
\(.0189\).

## One-probe exterior prices at .899

The .899 raw prices start from the .898 bank at the new rate, with
the same schedule redistribution and penalty raise. The stored bank
has 57 raw prices and 87 recipes. Eighteen raw prices only lift the
radial schedule uniformly. The other 39 are retuned. The left bank is
the stored .898 bank with 53 raw prices, recomputed in the same run.

Without two-probe boxes the one-probe tree at .899 has 198 failing
leaves after five subdivision levels. They form six clusters. The
largest lies in the residual root 249 as at .898. The others lie at
\(x\approx.08\) to \(.12\), \(y\approx.08\) to \(.12\), at the corner
\(x\approx.136\), \(y\approx.122\) next to the cited regions, and next
to the inner disk at \(x\approx.017\), \(y\approx.023\). In the last
cluster the left reserves already pay the chord debit. Only the
strict right endpoint needs a new price there.

## Two-probe right reserves

The boxes use TB1 of the [.898 band](THREE_CELL_D900_BAND_08980.md)
at .899. The radial tail cap of each packet is \(3/200000\), above
the checked .899 tail.

| First-head box | Accepted pieces | Excluded pieces | Least reserve at .899 |
| --- | ---: | ---: | ---: |
| \([.121,.1395]\times[.0605,.0905]\) | 39 | 6 | .000222 |
| \([.0950,.1165]\times[.0790,.1172]\) | 35 | 10 | .000185 |
| \([.0140,.0200]\times[.0197,.0258]\) | 56 | 11 | .0000167 |
| \([.0697,.0825]\times[.0771,.0894]\) | 38 | 11 | .000109 |
| \([.0833,.0914]\times[.0948,.1022]\) | 32 | 10 | .000933 |
| \([.1336,.1388]\times[.1192,.1255]\) | 30 | 6 | .00127 |

The first box contains the cluster of the residual root 249. It is
larger than the .898 box, since the one-probe failures at .899
reach \(x=.1214\) and \(y=.0894\). The third box lies next to the inner
disk. There the reserves are of order \(b^2\) and the second-head
windows near the origin go down to side \(.005\).

## Same-profile endpoint chords

The tree, the cited pieces and the chord are as in the .898 band.
A piece whose vertices all lie in one box, with \(y\ge x/2\), takes
the box reserve as \(B\). Every other piece takes
\(B=-U_{.899}>0\) from its one-probe right price, and
\(A=\max(0,-U_{.898})\) comes from the stored .898 bank. The right
side of the absolute chord is below \(2.05\cdot10^{-6}\).

The remaining 1,199 leaves give 2,600 chord pieces, four pieces
inside the inner disk and 176 further cited pieces. Of the chord
pieces, 673 use a box reserve: 272, 156, 54, 81, 64 and 46 in the
six boxes. Every chord piece passes with least slack above
\(5.86\cdot10^{-6}\).

## Unrestricted optimality through \(899/1000\)

The inner chord, the exterior tree and the two-probe boxes give
strict loss for every nonconstant width profile throughout (B4). The
cited first heads are strictly suboptimal for every angular
arrangement. As in the earlier bands, the equal-arc equality case and
the planar dimension reduction give unrestricted balanced simplex
optimality and uniqueness up to orthogonal transformations, label
permutations and null sets in every \(d\ge2\), now for every
\(0<r\le899/1000\). The fixed-rate balanced low-influence voting
consequence follows on the same interval.
[Dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_band_slabs.py .898 .899 --workers 12

The run evaluates the thirteen inner cells at .899, the inner join,
the six two-probe boxes with 230 packets, the 53 left and 57 right
raw exterior prices, the mixed banks and the complete tree. It took
about 44 minutes with 14 workers on a loaded machine.

[Band checker](check_three_cell_d900_band_slabs.py)
· [Two-probe box checker](check_three_cell_d900_band_joint.py)
· [Inner rational inputs](three_cell_d900_band_08990_inner.json)
· [Exterior receipt](three_cell_d900_band_08990_exterior.json.xz)
· [Two-probe box receipt](three_cell_d900_band_08990_joint.json.xz)
· [Band through .898](THREE_CELL_D900_BAND_08980.md)
