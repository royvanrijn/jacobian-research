# Direct D900 comparison below the eastern link through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write their centered label moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\).
Both probes use the label ordering of the first head. The comparison
covers every balanced ordinary planar partition with ordered first
head in \([.260,.273]\times[.130,.153]\), every compatible second
head and all angular arrangements. The stability is strictly below
the simplex stability throughout \([.892,.920]\).

## Directed comparison

The first rectangle is split into three horizontal and four vertical
coordinate intervals, then intersected with the ordered cone. Sixteen
conditional affine support cuts on the same pair of probes and the
ordinary balance define the outer second polygon on each first piece.
Its subdivisions by interior grid lines of spacing \(.012\) give
5,842 nonempty products. The comparison uses 38 inherited right prices
with 66 orientations and the already verified left raw prices 12,
13 and 48. The endpoint-to-band comparison charges the shared
radial and angular Gram correction, the squared-rate chord and
both \(10^{-6}\) polar value allowances.
[Ordered common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The worst charged upper bound is below \(-.0000273\).

## Composition with the other columns

If \(.260\le x_1\le.273\), ordering gives \(y_1\ge.130\).
The comparison above covers \(y_1\le.153\). The upper eastern
link covers \([.153,.196]\), and the upper strip and binary cap
cover \(y_1\ge.196\).
[Eastern link](THREE_CELL_D900_EAST_LINK_0920.md)
· [Upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md#the-full-upper-strip)
· [Binary cap](THREE_CELL_D900_BINARY_CAP.md).

Together with the [western lower shoulder](THREE_CELL_D900_WEST_SHOULDER_BOTTOM_0920.md)
and the [connected first-head column](THREE_CELL_D900_LOW_SEAMS_0920.md#a-connected-first-moment-column),
this gives strict direct comparison throughout \([.892,.920]\)
for every \(x_1\in[.157,.273]\), every feasible \(y_1\), every
compatible second head and every ordinary angular arrangement.

[Exact witnesses](three_cell_d900_east_under_link_0920.json.xz)
· [Directed checker](check_three_cell_d900_east_under_link_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_east_under_link_0920.py --jobs 6
~~~
