# Direct D900 comparison on the remaining eastern first heads through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write the centered label moment vectors as \(\beta_a=(x_a,y_a-x_a,-y_a)\).
Both probes use the label ordering of the first head. The comparison
covers every balanced ordinary planar partition with ordered first
head in \([.273,.3076]\times[.1365,.196]\), every compatible second
head and all angular arrangements. The stability is strictly below
the simplex stability throughout \([.892,.920]\).

## Directed comparison

The first rectangle is split into six and five equal intervals along
its two axes and each product is intersected with the ordered cone.
Sixteen priced affine inequalities for each first piece enclose the
second polygon, using the same balanced Gaussian width law for both
probes. Subdivide each second polygon by interior grid lines of
spacing \(.012\). The replay covers all 7,697 nonempty products
using inherited endpoint prices.
[Ordered common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

Each product vertex uses the shared radial and angular Gram correction,
the squared-rate chord and both \(10^{-6}\) polar value allowances.
The worst charged upper bound is below \(-.0000282\).

## The whole first-head range from .157 upward

For every feasible \(x_1\ge.273\), ordering gives
\(y_1\ge x_1/2\ge.1365\). The physical first-head support gives
\(x_1\le.3076\). The rectangle above reaches \(y_1=.196\),
where the upper strip and binary cap cover the rest.
[Directed D900 first-head cap](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md)
· [Upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md#the-full-upper-strip)
· [Binary cap](THREE_CELL_D900_BINARY_CAP.md).

Together with the [connected first-head column](THREE_CELL_D900_EAST_UNDER_LINK_0920.md#composition-with-the-other-columns),
this excludes every ordered first head satisfying \(x_1\ge.157\)
throughout \([.892,.920]\), with every compatible second head and
every ordinary angular realization.

[Exact witnesses](three_cell_d900_east_outer_0920.json.xz)
· [Directed checker](check_three_cell_d900_east_outer_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_east_outer_0920.py --jobs 6
~~~
