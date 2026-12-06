# Direct D900 intermediate bridge through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write the two centered label moments in the same frame as
\(\beta_a=(x_a,y_a-x_a,-y_a)\). If the first head lies in
\[
                (x_1,y_1)\in[.185,.208]\times[.125,.169],
\]
then every balanced measurable width law has strictly negative aligned-arc
gain throughout \([.892,.920]\). The comparison covers every compatible
second head and every ordinary angular realization. The rectangle meets
the [first-ray bridge](THREE_CELL_D900_NORTH_POSITIVE_0920.md) on its east
side and the [central rectangle](THREE_CELL_D900_CENTRAL_PHASE_PRICE_0920.md)
along the top of the middle part of the rectangle.

## Directed support and value comparison

Use the [eastern interval proof](THREE_CELL_D900_EAST_LINK_0920.md).
Each first axis has four subdivisions. On each first subrectangle
the replay checks sixteen linear second-head supports using joint
Gaussian width assignment and balance. It intersects that polygon
with a second-plane grid of spacing \(.012\). The receipt covers all
13,383 nonempty products of such second cells with their first
subrectangles.

On each product use the common positive completion from (APC2).
The witness is one continuum price or a dyadic mixture of two prices
with one common permutation of their labels. The verifier recomputes
the radial and angular template distances. As in the eastern proof,
it pays the same-profile interval charge at each first corner using the
appropriate .892 price. The required raw .892 prices have indices
\(11,14,15,37\), and the checker verifies their upper intercepts.
Convexity in the joint head and the tangent bounds for the transformed
simplex series then join the endpoints on each product.

The directed upper at .920 is below \(-.00002013621\) after the
interval charges. The verifier adds \(10^{-6}\) at both endpoints for
the [polar value truncation](THREE_CELL_JOINT_POLAR_INTERPOLATION.md).
The squared-rate chord of \(1/\sqrt{s}\) lies above
\(1/\sqrt{s}\), so the endpoint charges supply the same error
allowance at each intermediate rate. The proof uses continuum price
bounds on the full width simplex at every radius.

[Exact witnesses](three_cell_d900_intermediate_bridge_0920.json.xz)
· [Directed checker](check_three_cell_d900_intermediate_bridge_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_intermediate_bridge_0920.py --jobs 6
~~~
