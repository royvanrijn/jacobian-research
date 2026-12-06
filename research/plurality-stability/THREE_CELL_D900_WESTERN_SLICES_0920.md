# Direct D900 comparisons on the western rectangles through .920

For the two physical D900 probes, write their centered label moment
vectors as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels by the first
moment vector and keep that order at the second probe. For every
ordered first head in the rectangles below, the aligned-arc gain is
strictly negative throughout \([.892,.920]\). This covers every
balanced width law, all compatible second heads and all ordinary
angular arrangements.
[Physical probe definitions](THREE_CELL_D900_JOINT_MOMENT_0920.md).

| First-head rectangle | Complete product cells | Upper bound after interval and error charges |
| --- | ---: | ---: |
| \([.138,.157]\times[.126,.145]\) | 10,135 | \(-2.00182\cdot10^{-5}\) |
| \([.1456,.157]\times[.1165,.126]\) | 3,129 | \(-2.04141\cdot10^{-5}\) |
| \([.1494,.157]\times[.107,.1165]\) | 2,148 | \(-2.34471\cdot10^{-5}\) |
| \([.1532,.157]\times[.088,.107]\) | 2,159 | \(-2.29230\cdot10^{-5}\) |
| \([.1494,.1532]\times[.088,.0975]\) | 1,082 | \(-1.71197\cdot10^{-5}\) |
| \([.1494,.1532]\times[.0975,.107]\) | 2,430 | \(-2.16311\cdot10^{-5}\) |
| \([.1532,.157]\times[.069,.088]\) | 8,435 | \(-2.21718\cdot10^{-5}\) |

The first subdivisions retain the ordered cone \(x_1/2\le y_1\le2x_1\).
Each resulting first polygon uses sixteen conditional affine cuts for
the second probe. These cuts impose Gaussian balance through a linear
price integrated over the whole radial measure. The checker subdivides
each second polygon by interior grid lines. The grid spacing is .012
in the first five rows, .008 in the sixth row, and .006 in the final row.
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The same joint-head comparison handles both probes. Mixtures use the
shared radial and angular Gram correction. The squared-rate chord
uses a separate .892 bound at each first vertex and allows \(10^{-6}\)
for the polar value error at both endpoints. All right prices are
inherited.

## First-head consequences

The new comparisons cover every feasible first head with
\(x_1\in[.1532,.157]\) and \(y_1\le.145\). Indeed
\(y_1\ge x_1/2\ge.0766\), and the listed intervals for such
\(x_1\) meet at .088, .107, .1165 and .126. The west-flank comparison
covers \([.145,.196]\). The upper strip and binary cap cover
\(y_1\ge.196\). This extends the connected first-head column to
\(x_1\in[.1532,.260]\).
[West-flank comparison](THREE_CELL_D900_WEST_FLANK_0920.md)
· [Upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md)
· [Binary cap](THREE_CELL_D900_BINARY_CAP.md)
· [Previous connected column](THREE_CELL_D900_WEST_SHOULDER_BOTTOM_0920.md).

Within the original western region \([.138,.157]\times[.069,.145]\),
the complement of these comparisons lies in the following necessary
windows, intersected with the ordered cone.

| First coordinate | Remaining second coordinate |
| --- | --- |
| \(.138\le x_1<.1456\) | \(y_1<.126\) |
| \(.1456\le x_1<.1494\) | \(y_1<.1165\) |
| \(.1494\le x_1<.1532\) | \(y_1<.088\) |

[Exact witnesses](three_cell_d900_western_slices_0920.json.xz)
· [Directed checker](check_three_cell_d900_western_slices_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_western_slices_0920.py --jobs 6
~~~
