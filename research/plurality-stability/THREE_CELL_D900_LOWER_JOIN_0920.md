# Direct D900 lower join through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write the centered label moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\).
Order the labels by the first moment vector and keep that order at the
second probe. Every balanced width law whose first head belongs to either
rectangle below has strictly negative aligned-arc gain throughout
\([.892,.920]\). The comparison covers every compatible second head and
every ordinary angular realization.

| First-head rectangle | Complete product cells | .920 upper after the interval charge |
| --- | ---: | ---: |
| \([.181,.208]\times[.080,.125]\) | 23,963 | \(-.00002202743\) |
| \([.181,.185]\times[.125,.140]\) | 2,016 | \(-.00002927323\) |

Together with the [intermediate bridge](THREE_CELL_D900_INTERMEDIATE_BRIDGE_0920.md),
these rectangles cover the entire first-head rectangle
\([.181,.208]\times[.080,.140]\).

## Ordered support and common quadratic prices

The label order imposes \(y_1\le2x_1\) and \(x_1\le2y_1\).
First subdivide the stated rectangles into closed subrectangles.
The lower rectangle divides its axes into six and eight parts and
halves one of the resulting subrectangles along its second axis.
The upper rectangle divides only its second axis into three parts.
Intersect each first subrectangle with both order inequalities.
The replay keeps every boundary vertex of these intersections and
sets aside exactly the empty polygons.

For each nonempty first polygon use sixteen conditional support
directions for the second probe. As in the
[eastern comparison](THREE_CELL_D900_EAST_LINK_0920.md), balance
reduces the support upper to the integral of the largest of three
priced polynomial scores. Its dependence on the first head is affine,
so checking the vertices of the first polygon bounds this support
throughout it. Clip the resulting second polygon on the grid of
spacing \(.014\). The replay verifies one witness throughout each
nonempty product of a first polygon and a clipped second cell.

A witness is a continuum price or a dyadic mixture of continuum
prices with the [common positive completion, APC2](THREE_CELL_D900_ADAPTIVE_PRICE_COVER_0920.md). Different
constituent prices can use different label permutations. A permutation
is applied to a price's balance row, two probe rows, radial template,
and every angular template. Its own continuum bound is unchanged
by label symmetry. The checker recomputes the pair distances between
the already permuted templates in the same radial and angular forms.
The nonnegative remainder around their weighted average proves the
mixed upper for the same candidate width vector.

## Continuous comparison

At .892 use one valid left price on each first polygon. At .920
use its stored product-cell witness. The
[squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md) uses the left
reserve at each first vertex and the right reserve at each product
vertex. Each interval check pays the \(10^{-6}\)
[polar value truncation](THREE_CELL_JOINT_POLAR_INTERPOLATION.md)
on both endpoints. Since \(s\mapsto1/\sqrt{s}\) is convex, the
interpolated charges cover the same uniform value error at every
intermediate rate. The checker reconstructs each product, the
common-form mixture, and the same-profile interval comparison.

[Exact witnesses](three_cell_d900_lower_join_0920.json.xz)
· [Directed checker](check_three_cell_d900_lower_join_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_lower_join_0920.py --jobs 6
~~~
