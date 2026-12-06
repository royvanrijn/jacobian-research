# The complete \(.125\) upper strip of the residual D900 roots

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
| \([.060,.124]	imes[.125,.130]\) | 247, 248 | 7,863 | \(-2.10561\cdot10^{-5}\) |

This is a full slice of residual roots 247 and 248 in their original
zero-based numbering. In the new strip \(x_1\ge y_1/2\ge.0625\)
by the order inequalities. The previous far-west comparisons and
completed root 250 cover the adjoining \(y_1\ge.130\) and
\(x_1\ge.124\) cases. Thus every ordered first head with
\(y_1\ge.125\) is excluded throughout the band.
[Exact residual roots](THREE_CELL_D900_RESIDUAL_FRONTIER_0920.md)
· [Previous upper strip](THREE_CELL_D900_FAR_WEST_130_0920.md)
· [Completed root 250](THREE_CELL_D900_RESIDUAL_ROOT250_FLOOR_0920.md).

## Directed comparison

Split the first \(x_1\) range into seven equal intervals and clip
each first rectangle to the ordered cone. The checker verifies
that the exact root intersections account for the entire ordered
scope. Sixteen priced affine support inequalities per first
polygon enclose the second head. Every RF1 row holds throughout
the exact product of each root-clipped first polygon and its
conditional second polygon, with slack exceeding \(.55258\).
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

Subdivide the second polygons on the .012 grid. All 7,863 joint-head
products use inherited continuum prices. The exact squared-rate
join pays the \(10^{-6}\) polar value allowance at both endpoints
and uses the same width law at the two rates. The worst upper
after the band and error charges is below \(-2.10561\cdot10^{-5}\).
[Rate comparison](THREE_CELL_SCALED_HERMITE_CHORD.md).

[Exact witnesses](three_cell_d900_far_west_125_0920.json.xz)
· [Directed checker](check_three_cell_d900_far_west_125_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_far_west_125_0920.py --jobs 4
~~~
