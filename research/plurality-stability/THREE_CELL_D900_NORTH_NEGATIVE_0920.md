# Negative D900 ray between the first rectangles through .920

Let \(p(t)\) be a balanced three-cell width law and use the exact
[physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).
In their common label frame write
\(\beta_a=(x_a,y_a-x_a,-y_a)\).
Suppose
\[
  (x_1,y_1)\in[.201,.233]\times[.125,.166],
  \qquad x_2\le0 .
\]
Then the aligned-arc gain relative to the simplex is strictly negative
throughout \([.892,.920]\). This covers every ordinary angular arrangement
of these widths. At \(.920\), the strict deficit is greater than \(.0071297\).
The [positive-ray comparison](THREE_CELL_D900_NORTH_POSITIVE_0920.md)
covers the inner first-head rectangle. The remaining positive second ray
in this larger rectangle is open in this comparison.

## Joint support and directed prices

Use the [adaptive radial comparison](THREE_CELL_D900_ADAPTIVE_PRICE_COVER_0920.md)
with the same radial step schedule, balanced Gram, common probe penalty
\(\Theta\), and first eighteen angular Dirichlet forms. Seven of the
inherited continuum prices and the five new signed prices in the receipt
use this common residual. For nonnegative weights summing to one, (APC2)
bounds the gain above at the same candidate head:
\[
  U_\lambda(\beta)=\sum_j\lambda_j{\cal U}_j(\beta)
          -\sum_{i<j}\lambda_i\lambda_j\|G_i-G_j\|^2 .
\]
Each pair distance is bounded below using the common radial residual and
the sum of nonnegative angular variances through polar degree 186.
The receipt allows the same label permutation in each term of a mixture.
This preserves the common positive quadratic and all the pair distances.

For every stored priced support row, use the canonical
[Gaussian head support integral](check_three_cell_d900_corner_head_support.py)
at the four first corners. It gives an upper on a linear functional of the
second head on the entire first rectangle. All inequalities refer to the
same profiles. For example, the starting square \([-1,1]^2\) contains the
second head by Cauchy–Schwarz. Indeed
\(\|p_i-1/3\|_2^2\le2/9\) and
\(\|\phi_2\|_2^2<9/2\), with the latter checked from its exact coefficients.

Clip the joint support inequalities and \(x_2\le0\) in the second plane.
Intersect the resulting closed polygon with every grid square of side
\(.012\) in its bounding rectangle. The receipt contains one dyadic price
witness on each of the 312 nonempty intersections. The checker verifies
complete membership of the cell list, recomputes the needed pair distances,
and evaluates the convex quadratic \(U_\lambda\) on the product of the
first corners and every vertex of that cell. Its worst upper is below
\(-.0071297\). The endpoint bound retains the margin when the \(10^{-6}\) compressed polar error is charged, giving deficit greater than \(.0071287\) on this same head domain.
The entire argument uses upper continuum support integrals. Finite
optimization serves only to choose the stored witnesses.

## Same-profile interval join

The complete [left endpoint comparison](THREE_CELL_D900_EXTERIOR_0892.md)
gives strict aligned loss at \(.892\) for the same nonconstant width law.
The first head forces nonconstancy. Use the no-left-margin form of the
[squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md). The directed
right debit in that comparison is less than \(.001568\), which is paid
by the endpoint deficit \(.0071297\). The width law and both physical probes
are fixed as the rate varies.

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_north_negative_0920.py --jobs 4
~~~

This replays the five new continuum intercepts and the full directed
support, pair distances, geometry, and chord. The full-prices option
also replays the seven inherited intercepts. The checker reads the
[exact receipt](three_cell_d900_north_negative_0920.json.xz).
