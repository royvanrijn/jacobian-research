# Direct D900 comparison on the lower part of residual root 250

For the common physical D900 probes, write their centered label
moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels at the
first probe and retain their order at the second. Every balanced
width law with ordered first head
\[
         .124\le x_1\le.138,\qquad \frac45x_1\le y_1\le.121
\]
has strictly negative aligned-arc gain throughout \([.892,.920]\).
This comparison includes every compatible second head and ordinary
angular arrangement.
[Physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).

This is exactly the part of root 250 below \(y_1=.121\), with the
zero-based index in the list of 251 roots including the three
overlap roots. The upper-slice comparison covers
\(.121\le y_1\le.140\) for this \(x_1\) range. Together the two
comparisons cover the full root, including its boundary.
[Exact residual roots](THREE_CELL_D900_RESIDUAL_FRONTIER_0920.md)
· [Upper root slices](THREE_CELL_D900_HIGH_X_ROOT_SLICES_0920.md).

## Directed comparison

The checker compares the exact first polygon with the first
projection of root 250 clipped by \(y_1\le.121\). It then divides
the bounding rectangle into three subdivisions in \(x_1\) and
four in \(y_1\). Each first polygon is clipped to
\(y_1\ge4x_1/5\). Sixteen conditional affine cuts per first polygon
bound the compatible second head. These cuts impose ordinary
balance through a linear price integrated over the whole Gaussian
radial measure. The checker verifies every conditional support
integral with directed arithmetic.

The checker evaluates every retained RF1 row on the exact product
of the root-clipped first polygon and its conditional second polygon.
All these rows hold throughout those products with slack greater
than \(.59277\). It then divides every conditional second polygon
on the .008 grid. The receipt covers all 26,907 nonempty products.
[Common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The mixture correction uses the common radial and angular Gram
form. The squared-rate chord uses a separate .892 bound at each
first vertex. Both endpoints include the \(10^{-6}\) polar value
allowance. The worst upper after all charges is below \(-2.26135\cdot10^{-5}\).

[Exact witnesses](three_cell_d900_residual_root250_floor_0920.json.xz)
· [Directed checker](check_three_cell_d900_residual_root250_floor_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_residual_root250_floor_0920.py --jobs 6
~~~
