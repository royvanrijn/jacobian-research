# Direct D900 comparisons on four additional western rectangles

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
| \([.138,.1456]\times[.1165,.126]\) | 8,329 | \(-2.11247\cdot10^{-5}\) |
| \([.1456,.1494]\times[.107,.1165]\) | 2,339 | \(-2.22071\cdot10^{-5}\) |
| \([.1456,.1494]\times[.0975,.107]\) | 2,430 | \(-2.05416\cdot10^{-5}\) |
| \([.1494,.1532]\times[.069,.088]\) | 8,550 | \(-2.71099\cdot10^{-5}\) |

The first subdivisions retain the ordered cone \(x_1/2\le y_1\le2x_1\).
Each first polygon uses sixteen conditional affine cuts for the second
probe. The cuts impose ordinary balance through a linear price
integrated over the whole Gaussian radial measure. The checker
subdivides each second polygon by interior grid lines. The grid
spacing is .006 in the first and fourth rows and .008 in the other two.
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The same joint-head comparison handles both probes. Mixtures use the
shared radial and angular Gram correction. The squared-rate chord
uses a separate .892 bound at each first vertex and allows \(10^{-6}\)
for the polar value error at both endpoints.

Together with the western comparisons, this covers every feasible
first head with \(x_1\in[.138,.157]\) and \(y_1\ge.1165\).
It also reaches \(y_1=.0975\) for \(x_1\in[.1456,.1494]\). The fourth
rectangle fills the entire ordered lower interval for
\(x_1\in[.1494,.1532]\), since \(y_1\ge x_1/2\ge.0747\).
The connected first-head column now covers \(x_1\in[.1494,.260]\).
Within \([.138,.157]\times[.069,.145]\), the remaining intervals are
\(y_1<.1165\) for \(x_1\in[.138,.1456)\) and \(y_1<.0975\) for
\(x_1\in[.1456,.1494)\), subject to the label order.
[Western rectangles](THREE_CELL_D900_WESTERN_SLICES_0920.md)
· [West-flank comparison](THREE_CELL_D900_WEST_FLANK_0920.md)
· [Upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md)
· [Binary cap](THREE_CELL_D900_BINARY_CAP.md).

[Exact witnesses](three_cell_d900_western_extension_0920.json.xz)
· [Directed checker](check_three_cell_d900_western_extension_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_western_extension_0920.py --jobs 6
~~~
