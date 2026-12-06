# Direct D900 comparison below the western shoulder through .920

For the two physical D900 probes, write their centered label moment
vectors as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels by the first
moment vector and keep that order at the second probe. For every
ordered first head in
\[
             [.157,.165]\times[.0785,.093],
             \qquad \tfrac12x_1\le y_1\le2x_1,
\]
the aligned-arc gain is strictly negative throughout \([.892,.920]\).
This comparison covers every balanced width law, all compatible second
heads and all ordinary angular arrangements.
[Physical probe definitions](THREE_CELL_D900_JOINT_MOMENT_0920.md).

This adds every feasible first head with \(x_1\in[.157,.165]\) to the
connected column. The label order gives \(y_1\ge x_1/2\ge.0785\).
The comparison here covers through .093. The west-side comparison
covers \([.093,.138]\), and the western link covers \([.138,.196]\).
The upper strip and binary cap cover \(y_1\ge.196\).
Consequently the complete column extends to \(x_1\in[.157,.260]\).
[West-side comparison](THREE_CELL_D900_WEST_SIDE_0920.md)
· [Western link](THREE_CELL_D900_WEST_LINK_0920.md)
· [Upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md)
· [Binary cap](THREE_CELL_D900_BINARY_CAP.md)
· [Connected column](THREE_CELL_D900_LOW_SEAMS_0920.md).

## Directed comparison

The checker divides each first axis into four intervals and clips
each product exactly to the two inequalities of the ordered cone.
Each resulting first polygon uses sixteen conditional affine cuts for
the second probe, with Gaussian balance imposed by linear prices
integrated over the whole radial measure. Subdivide each second polygon
by interior grid lines of spacing \(.012\). The receipt covers all
16,958 nonempty products.
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

At each product vertex the checker applies the convex joint-head
comparison, including the shared radial and angular Gram correction
for mixtures of continuum prices. The squared-rate chord uses a
separate .892 bound at each first vertex and allows \(10^{-6}\) for
the polar value error at both endpoints. The worst upper after all
these charges is below \(-2.08180\cdot10^{-5}\).

[Exact witnesses](three_cell_d900_west_shoulder_bottom_0920.json.xz)
· [Directed checker](check_three_cell_d900_west_shoulder_bottom_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_west_shoulder_bottom_0920.py --jobs 6
~~~
