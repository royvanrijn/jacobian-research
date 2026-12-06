# Direct D900 comparison on the upper part of residual root 249

For the common physical D900 probes, write their centered label
moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels at the
first probe and retain their order at the second. Every balanced
width law with ordered first head
\[
         .124\le x_1\le.138,\qquad .0862\le y_1\le\frac45x_1
\]
has strictly negative aligned-arc gain throughout \([.892,.920]\).
This comparison includes every compatible second head and ordinary
angular arrangement.
[Physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).

This is exactly original root 249 intersected with \(y_1\ge.0862\),
using zero-based indices for the original 251 roots. The original
first polygon has \(x_1/2\le y_1\le4x_1/5\). In the unclassified
part of this root the first head satisfies
\(x_1/2\le y_1<.0862\).
[Exact residual roots](THREE_CELL_D900_RESIDUAL_FRONTIER_0920.md).

## Directed comparison

The checker compares the exact first polygon with the first
projection of root 249 clipped by \(y_1\ge.0862\). It then divides
the bounding rectangle into three subdivisions on each axis.
Each first polygon is clipped to \(y_1\le4x_1/5\).
Sixteen conditional affine cuts per first polygon bound the
compatible second head. These cuts impose ordinary balance
through a linear price integrated over the whole Gaussian
radial measure. Each support integral is verified by directed
arithmetic.

The checker evaluates every retained RF1 row on the exact product
of the root-clipped first polygon and its conditional second polygon.
All these rows hold throughout those products with slack greater
than .57458. It then divides every conditional second polygon
on the .010 grid. The receipt covers all 14,489 nonempty products
using inherited prices.
[Common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The mixture correction uses the common radial and angular Gram
form. The squared-rate chord uses a separate .892 bound at each
first vertex. Both endpoints include the \(10^{-6}\) polar value
allowance. The worst upper after all charges is below \(-2.00918\cdot10^{-5}\).

[Exact witnesses](three_cell_d900_residual_root249_upper_0920.json.xz)
· [Directed checker](check_three_cell_d900_residual_root249_upper_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_residual_root249_upper_0920.py --jobs 6
~~~
