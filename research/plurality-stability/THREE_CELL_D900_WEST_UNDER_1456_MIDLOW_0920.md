# Direct D900 comparison between .088 and .101 in the western region

For the common physical D900 probes, write their centered label
moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels by the first
moment vector and use this ordering at the second probe. For every
ordered first head in
\[
                      [.138,.1456]\times[.088,.101],
\]
the aligned-arc gain is strictly negative throughout \([.892,.920]\).
This covers every balanced width law, every compatible second head,
and every ordinary angular arrangement.
[Physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).

This rectangle lowers the western boundary from \(y_1=.101\) to
\(y_1=.088\) for \(x_1\in[.138,.1456]\). For larger \(x_1\) the
connected first-head column covers all feasible \(y_1\) through
\(x_1=.260\). Within the western region \(x_1\in[.138,.1456)\) the
remaining ordered heads satisfy \(x_1/2\le y_1<.088\).
[Upper comparison in this western interval](THREE_CELL_D900_WEST_UNDER_1456_TOP_0920.md)
· [Complete lower western strip](THREE_CELL_D900_WEST_UNDER_1494_0920.md).

## Directed comparison

The checker divides the two first axes into three and two intervals.
It uses sixteen conditional affine cuts on each first rectangle to
bound the compatible second head. The cuts impose balance through a
linear price integrated against the whole Gaussian radial measure.
The checker subdivides each second polygon by interior grid lines of
spacing \(.006\). The exact receipt covers all 25,990 nonempty products.
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The mixture correction uses the common radial and angular Gram form.
The squared-rate chord uses a separate .892 bound at each first vertex
and allows \(10^{-6}\) for the polar value error at both endpoints.
The worst upper after all these charges is below \(-2.06620\cdot10^{-5}\).

[Exact witnesses](three_cell_d900_west_under_1456_midlow_0920.json.xz)
· [Directed checker](check_three_cell_d900_west_under_1456_midlow_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_west_under_1456_midlow_0920.py --jobs 6
~~~
