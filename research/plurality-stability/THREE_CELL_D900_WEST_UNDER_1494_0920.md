# Direct D900 comparison below the western .1494 join

For the common physical D900 probes, write their centered label
moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels by the first
moment vector and use this ordering at the second probe. For every
ordered first head in
\[
             [.1456,.1494]\times[.0728,.0975],
             \qquad \tfrac12x_1\le y_1\le2x_1,
\]
the aligned-arc gain is strictly negative throughout \([.892,.920]\).
This covers every balanced width law, every compatible second head,
and every ordinary angular arrangement.
[Physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).

This adds every feasible first head with \(x_1\in[.1456,.1494]\)
to the connected column. The label order gives \(y_1\ge.0728\).
The comparison here covers through .0975, and the previous western
extension and upper comparisons cover all \(y_1\ge.0975\). In
combination the complete column is \(x_1\in[.1456,.260]\).
[Western extension](THREE_CELL_D900_WESTERN_EXTENSION_0920.md).

## Directed comparison

The checker divides the two first axes into two and three intervals.
It clips each product exactly to the two inequalities of the ordered
cone. Sixteen conditional affine cuts on each resulting first polygon
bound the compatible second head. The cuts impose balance through a
linear price integrated against the whole Gaussian radial measure.
Subdivide the second polygon by interior grid lines of spacing \(.006\).
The exact receipt covers all 25,674 nonempty products.
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The mixture correction uses the common radial and angular Gram form.
The squared-rate chord uses a separate .892 bound at each first vertex
and allows \(10^{-6}\) for the polar value error at both endpoints.
The worst upper after all these charges is below \(-2.11497\cdot10^{-5}\).

[Exact witnesses](three_cell_d900_west_under_1494_0920.json.xz)
· [Directed checker](check_three_cell_d900_west_under_1494_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_west_under_1494_0920.py --jobs 6
~~~
