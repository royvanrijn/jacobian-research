# Direct D900 comparison on the ordered western wedge from .138 to .1456

For the common physical D900 probes, write their centered label
moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels by the first
moment vector and use this ordering at the second probe. For every
ordered first head in
\[
                  [.138,.1456]\times[.069,.088],
                  \qquad \tfrac12x_1\le y_1\le2x_1,
\]
the aligned-arc gain is strictly negative throughout \([.892,.920]\).
This covers every balanced width law, every compatible second head,
and every ordinary angular arrangement.
[Physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).

This comparison covers every ordered \(y_1\le.088\) for
\(x_1\in[.138,.1456]\), since \(y_1\ge x_1/2\ge.069\). The previous
western comparisons cover the complementary ordered values
\(y_1\ge.088\), and the previous central and eastern comparisons
cover every ordered first head with \(x_1\ge.1456\). The combined
comparison therefore covers every feasible first head with
\(x_1\ge.138\).
[Middle western strip](THREE_CELL_D900_WEST_UNDER_1456_MIDLOW_0920.md)
· [Coverage ledger](THREE_CELL_COVERAGE.md).

## Directed comparison

Both first axes have three subintervals. The checker clips each first
rectangle to the ordered cone and uses sixteen conditional affine cuts
on each resulting first polygon to bound the compatible second head.
The cuts impose balance through a linear price integrated against the
whole Gaussian radial measure. The checker subdivides each second
polygon by interior grid lines of spacing \(.006\). The exact receipt
covers all 39,439 nonempty products.
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The mixture correction uses the common radial and angular Gram form.
The squared-rate chord uses a separate .892 bound at each first vertex
and allows \(10^{-6}\) for the polar value error at both endpoints.
The worst upper after all these charges is below \(-2.05020\cdot10^{-5}\).

[Exact witnesses](three_cell_d900_final_western_wedge_0920.json.xz)
· [Directed checker](check_three_cell_d900_final_western_wedge_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_final_western_wedge_0920.py --jobs 6
~~~
