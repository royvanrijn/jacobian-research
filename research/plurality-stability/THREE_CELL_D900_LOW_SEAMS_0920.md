# Direct D900 comparison on the two lower joins through .920

For the two physical D900 probes, write their centered label moment
vectors as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels by the first
moment vector and keep that order at the second probe. For every
ordered first head in either rectangle below, the aligned-arc gain is
strictly negative throughout \([.892,.920]\). This covers every
balanced width law, all compatible second heads and all ordinary
angular arrangements.
[Physical probe definitions](THREE_CELL_D900_JOINT_MOMENT_0920.md).

| First-head rectangle | Complete product cells | Upper bound after interval and error charges |
| --- | ---: | ---: |
| \([.208,.212]\times[.104,.106]\) | 4,820 | \(-0.00012926738\) |
| \([.229,.232]\times[.1145,.116]\) | 4,049 | \(-0.00012325016\) |

The label order imposes \(x_1/2\le y_1\le2x_1\). The checker divides
each first rectangle into two intervals on each axis and applies these
two bounds exactly. Each of the resulting first polygons uses sixteen
conditional affine support cuts for the second probe. The checker
subdivides each second polygon by interior grid lines of spacing
\(.010\).
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The same joint-head comparison handles both probes. Mixtures use the
shared radial and angular Gram correction. The squared-rate chord
uses a separate .892 bound at each first vertex and allows \(10^{-6}\)
for the polar value error at both endpoints.

## A connected first-moment column

Every ordered first head with \(x_1\in[.165,.260]\) is now excluded
throughout \([.892,.920]\), for all compatible second heads. The
existing proofs cover the complete columns \([.165,.208]\),
\([.212,.229]\), and \([.232,.260]\).
[Western and central columns](THREE_CELL_D900_WEST_FLANK_0920.md#a-complete-first-moment-column)
· [Central to eastern comparison](THREE_CELL_D900_CENTRAL_EAST_FULL_0920.md).

For \(x_1\in[.208,.212]\), the label order gives \(y_1\ge.104\).
The first rectangle above covers up to .106. The first ray and its
upper bridge cover \([.106,.140]\), and the central to eastern
comparison covers \([.140,.196]\).
[Complete first ray](THREE_CELL_D900_ADAPTIVE_PRICE_COVER_0920.md)
· [Upper first-ray bridge](THREE_CELL_D900_NORTH_POSITIVE_0920.md)
· [Central to eastern comparison](THREE_CELL_D900_CENTRAL_EAST_FULL_0920.md).

For \(x_1\in[.229,.232]\), the label order gives \(y_1\ge.1145\).
The second rectangle above covers up to .116. The lower eastern link
covers \([.116,.153]\). The central to eastern comparison covers
\([.153,.196]\) through \(x_1=.230\), where the upper eastern link
continues to \(x_1=.232\).
[Eastern link](THREE_CELL_D900_EAST_LINK_0920.md)
· [Central to eastern comparison](THREE_CELL_D900_CENTRAL_EAST_FULL_0920.md).

For all these \(x_1\), the upper strip and binary cap cover
\(y_1\ge.196\).
[Upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md)
· [Binary cap](THREE_CELL_D900_BINARY_CAP.md).

[Exact witnesses](three_cell_d900_low_seams_0920.json.xz)
· [Directed checker](check_three_cell_d900_low_seams_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_low_seams_0920.py --jobs 6
~~~
