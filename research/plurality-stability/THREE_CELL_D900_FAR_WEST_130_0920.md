# The complete \(.130\) upper strip of the residual D900 roots

For the common physical D900 probes, write their centered label
moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels at the
first probe and keep the same order at the second. Every balanced
measurable width law with ordered first head in either rectangle
below has strictly negative independently aligned-arc gain
throughout \([.892,.920]\). Each rectangle includes every compatible
second head and every ordinary angular arrangement.
[Physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).

| First-head rectangle | Root indices with positive-area intersection | Complete joint-head products | Upper after band and error charges |
| --- | --- | ---: | ---: |
| \([.065,.106]\times[.130,.1355]\) | 247, 248 | 4,386 | \(-2.27877\cdot10^{-5}\) |
| \([.106,.124]\times[.130,.1355]\) | 247 | 2,140 | \(-2.00504\cdot10^{-5}\) |

These are full slices of the stated exact roots, using their original
zero-based numbering. The order inequality \(y_1\le 2x_1\) forces
\(x_1\ge.065\) throughout the new strip. The previous upper strip
treats \(y_1\ge.1355\), and the previous upper comparisons and root 250
treat the higher first moments \(x_1\ge.124\) here. Thus every ordered
first head with \(y_1\ge.130\) is now excluded throughout the band.
[Exact residual roots](THREE_CELL_D900_RESIDUAL_FRONTIER_0920.md)
· [Previous upper strip](THREE_CELL_D900_FAR_WEST_TIP_0920.md)
· [Adjoining upper comparisons](THREE_CELL_D900_HIGH_X_ROOT_SLICES_0920.md)
· [Completed root 250](THREE_CELL_D900_RESIDUAL_ROOT250_FLOOR_0920.md).

## Directed comparison

Split each first \(x_1\) interval into the stated four or two
rectangular pieces and clip to the ordered cone. The checker verifies
that their exact root intersections account for the entire ordered
scope. Sixteen priced affine support inequalities per first polygon
enclose the second head. All retained RF1 inequalities hold throughout
each root-clipped first polygon and its complete conditional second
polygon. The proof in fact uses the larger physical product without
any restriction beyond balance for the priced supports.
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

Split every second polygon on the .012 grid. Three new continuum
prices cover the four products left open by the inherited bank.
The common radial and angular Gram correction, separate left
endpoint prices, and the squared-rate chord apply throughout the
covered rectangles. The chord uses the same width law at the two
rates and allows \(10^{-6}\) polar value error at both endpoints.
[Rate comparison](THREE_CELL_SCALED_HERMITE_CHORD.md).

[Exact witnesses](three_cell_d900_far_west_130_0920.json.xz)
· [Directed checker](check_three_cell_d900_far_west_130_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_far_west_130_0920.py --jobs 4
~~~
