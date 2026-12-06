# Direct D900 eastern comparisons through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write the two centered label moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\).
Both probes use the same label frame. If the first head lies in either
rectangle below, every balanced measurable width law has strictly negative
aligned-arc gain throughout \([.892,.920]\). This covers every ordinary
angular realization of the widths and every compatible second head.

| First-head rectangle | Complete product cells | .920 upper after the vertex-wise interval and value-error charges |
| --- | ---: | ---: |
| \([.230,.273]\times[.153,.196]\) | 4,637 | \(-.00001917729\) |
| \([.229,.260]\times[.116,.153]\) | 5,895 | \(-.00002280281\) |

The two rectangles meet on a closed segment of \(y_1=.153\). The first also
meets the [upper strip comparison](THREE_CELL_D900_NORTH_ATLAS_0920.md)
at \(y_1=.196\).

## Conditional support on first-head subrectangles

Divide each axis of each first rectangle into four equal intervals.
On each of its sixteen
closed subrectangles \(F\), a priced assignment integral bounds a linear
functional of the second head by \(a+\eta\cdot(x_1,y_1)\). For fixed \(\eta\)
its largest first-head contribution is attained at a corner of \(F\).
The receipt stores sixteen such directions for each \(F\). The replay
checks each constant \(a\) by integrating the largest of the three
polynomial scores with the [Gaussian support comparison](check_three_cell_d900_north_atlas_0920.py).
For the tail \(t\ge40\), Cauchy–Schwarz bounds the integral of each
absolute polynomial by \(e^{-20}\) times its Laguerre coefficient norm.
The balanced constants cost at most \(e^{-40}\) times their largest
absolute value. Thus the support integrates on all radii.

Intersect the support halfplanes with the starting square \([-1,1]^2\).
The latter contains the second head by
\(\|\phi_2\|_2^2<9/2\) and
\(\|p_i-1/3\|_2^2\le2/9\).
Cut the resulting polygon at all interior grid coordinates of spacing
\(.016\). The product of \(F\) and these closed clipped cells contains
every compatible head with first head in \(F\). The replay reconstructs
the partition into cells and checks one witness on each nonempty cell.
The table gives the product count for each rectangle.

## Extend the comparison across the whole rate band

Use the [adaptive radial comparison](THREE_CELL_D900_ADAPTIVE_PRICE_COVER_0920.md)
with the common radial step schedule, balanced Gram, positive quadratic
penalty \(\Theta\), and first eighteen angular Dirichlet forms. Each
product uses one continuum price or a dyadic mixture as in (APC2). The
checker recomputes the radial and angular template distances used for
the mixture discounts. Both terms use the same common permutation of
the labels.

Write \(a=.892\) and \(b=.920\). Each first subrectangle uses one
[certified .892 price](THREE_CELL_D900_EXTERIOR_0892.md).
The first rectangle uses recipes \(42,43,101\) and the second uses
\(37,42,109,121,122\). These recipes require six raw continuum prices. Let \(U_a\) be that convex upper for the
aligned gain at the left endpoint and let \(U_b\) be the corresponding
convex upper at the right endpoint for a product cell. For
\(s=r^2\), \(v=(s-a^2)/(b^2-a^2)\), and \(q(s)\) from the
[squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md), a fixed width
law satisfies
\[
  \frac{B(r)-S_r(T)}r
  \le (1-v)U_a/a+vU_b/b+(1-v)q(a^2)+vq(b^2)-q(s).
\]
For each fixed \(r\), the right side is convex in the joint head.
The replay bounds it at every product vertex, carrying its own left
endpoint reserve. In the rate variable it bounds \(q\) below by its
tangent at the squared midpoint on each of 64 equal rate subdivisions.
The resulting comparison is affine in \(s\) on each subdivision, so
checking both ends suffices. The directed upper bounds in the table include these vertex charges.
Each endpoint upper already includes \(10^{-6}\)
[polar value truncation error](THREE_CELL_JOINT_POLAR_INTERPOLATION.md).
This proves the strict comparison at every intermediate correlation as
well as both endpoints, with the same width law.

[Exact witness receipt](three_cell_d900_east_link_0920.json.xz)
· [Directed checker](check_three_cell_d900_east_link_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_east_link_0920.py --jobs 6
~~~
