# Complete D900 first-head bridge through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write the two centered label moments in the same frame as
\(\beta_a=(x_a,y_a-x_a,-y_a)\). Suppose that the first head lies in
\[
  (x_1,y_1)\in[.208,.229]\times[.125,.140].
\]
Then every balanced measurable width law has strictly negative aligned-arc
gain throughout \([.892,.920]\). This covers every ordinary angular
realization of the widths. The simultaneous label frame is the same at
both probes and remains fixed through the rate interval.

The [complete negative-ray comparison](THREE_CELL_D900_NORTH_NEGATIVE_0920.md)
covers the entire branch \(x_2\le0\) on this first rectangle. The replay here
covers the entire branch \(x_2\ge0\). Its endpoint deficit is greater than
\(.00030649\), with the corresponding deficit of the compressed polar
objective greater than \(.00030549\) after the [polar tail bound](THREE_CELL_JOINT_POLAR_INTERPOLATION.md).

## Joint support and continuum prices

The starting square \([-1,1]^2\) contains \((x_2,y_2)\) because
\(\|\phi_2\|_2^2<9/2\) and \(\|p_i-1/3\|_2^2\le2/9\).
The checker clips its nonnegative first-coordinate half by priced linear
support inequalities on the second head. Each upper is evaluated at all
four first corners using the [joint Gaussian support integral](check_three_cell_d900_corner_head_support.py).
The resulting polygon contains every feasible second head on the first
rectangle. The checker intersects that polygon with every grid square
of side \(.008\) in its bounding rectangle and verifies that the receipt
contains exactly one witness for each of the 1,214 nonempty cells.

Use the [adaptive radial comparison](THREE_CELL_D900_ADAPTIVE_PRICE_COVER_0920.md)
with the common radial step schedule, balanced Gram, positive quadratic
penalty \(\Theta\), and first eighteen angular Dirichlet forms. Each cell
uses one price or a dyadic mixture as in (APC2). The labels have one common
permutation across the entire mixture. The receipt uses twenty-one
inherited continuum prices and seven new ones. The replay also recomputes
the radial and angular template distances used for the mixture discounts.
The choice of prices came from finite fits. Each upper intercept used in
the proof comes from the directed continuum comparison.

## Vertex-wise interval join

At \(a=.892\) use the
[exterior price bank](THREE_CELL_D900_EXTERIOR_0892.md), recipe 108, on the
first rectangle. This yields a convex quadratic upper \(U_a\) as a
function of the first head. The four directed vertex upper bounds are
approximately \(-.000480214,-.000271564,-.000874455,-.000667305\), in the
order lower left, lower right, upper right, upper left. Both raw prices
used in this recipe are replayed with the canonical exterior checker.
At \(b=.920\) each cell uses its chosen convex quadratic upper \(U_b\).

Put \(s=r^2\), \(v=(s-a^2)/(b^2-a^2)\), and let \(q(s)\) be the simplex
series defined by \(q(s)=(S_{\sqrt{s}}(T)-1/3)/\sqrt{s}-C_2\sqrt{s}\) in
the [squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md). For each fixed
\(s\), the candidate gain divided by \(r\) is bounded above by
\[
  (1-v)U_a/a+vU_b/b+(1-v)q(a^2)+vq(b^2)-q(s).
\]
This follows from the convexity of the candidate's transformed series for
each fixed width law. For fixed \(s\) the displayed bound is a convex
function of the joint head, so it suffices to check it at each product of
a first corner and a second-cell vertex. The checker uses the tangent to
\(q\) at the squared midpoint rate on each of 64 equal rate subdivisions
as a lower bound. On each subdivision the resulting upper is affine in
\(s\), and both ends are checked. The sufficient right endpoint reserves
for the four first corners are \(.00035580741,.00057586405,.00013530090,
.00022987947\), respectively. Every product vertex retains more than
\(.00030649\) after charging its own required reserve. This proves the
strict comparison on the entire rate band for the same width law.

Together with the [existing ray rectangle](THREE_CELL_D900_ADAPTIVE_PRICE_COVER_0920.md),
the two first rectangles yield the continuous first-head domain
\([.208,.229]\times[.106,.140]\), with every second head allowed.

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_north_positive_0920.py --jobs 7
~~~

The checker reads the [exact receipt](three_cell_d900_north_positive_0920.json.xz).
The default run verifies the seven new intercepts, the two left prices,
the joint support polygon, the cell witnesses and the interval join.
The full-prices option also verifies the inherited right prices.
