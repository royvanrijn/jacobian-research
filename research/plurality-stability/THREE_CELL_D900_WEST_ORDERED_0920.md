# Direct D900 comparison below the western region through .920

For the two physical D900 probes, write the centered label moment vectors as \(\beta_a=(x_a,y_a-x_a,-y_a)\).
Order the labels by the first moment vector and keep that order at the
second probe. If the first head lies in
\[
          [.165,.172]\times[.080,.093],
          \qquad \tfrac12x_1\le y_1\le 2x_1,
\]
then its aligned-arc gain is strictly negative throughout
\([.892,.920]\). The comparison covers every balanced width law, all
compatible second heads and all ordinary angular arrangements. [Physical probe definitions](THREE_CELL_D900_JOINT_MOMENT_0920.md)

The west-side comparison covers the region above this piece at
\(y_1=.093\). The west-low comparison covers the region to its right at
\(x_1=.172\). This fills the entire feasible interval \([x_1/2,.093]\)
below the western region for each \(x_1\in[.165,.172]\).
[West-side comparison](THREE_CELL_D900_WEST_SIDE_0920.md)
· [West-low comparison](THREE_CELL_D900_WEST_LOW_0920.md).

## Directed comparison

The checker uses ordered first-head support and common prices. Divide each first axis into four intervals and clip each product exactly
to the ordered cone. Three of the sixteen first rectangles are empty
after clipping. Each of the thirteen remaining first polygons uses
sixteen directed conditional affine cuts for the second probe. Their
priced Gaussian radial integrals include the full radial tail. Subdivide
each second polygon by interior grid lines of spacing \(.012\). The
receipt covers all 13,490 nonempty products.
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The checker evaluates the convex joint-head comparison at each product
vertex, including the shared radial and angular Gram correction for
mixtures of continuum prices. A separate .892 bound at each first
vertex pays the squared-rate chord debit. Each endpoint allows
\(10^{-6}\) for the polar value error. The worst upper after all these
charges is below \(-2.02825\cdot10^{-5}\).

[Exact witnesses](three_cell_d900_west_ordered_0920.json.xz)
· [Directed checker](check_three_cell_d900_west_ordered_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_west_ordered_0920.py --jobs 6
~~~
