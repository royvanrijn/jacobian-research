# Direct D900 west-low connector through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write the centered label moment vectors as \(\beta_a=(x_a,y_a-x_a,-y_a)\).
Order the labels by the first moment vector and keep that order at the
second probe. If the first head lies in
\[
           [.172,.181]\times[.080,.138],
\]
then every balanced width law has strictly negative aligned-arc gain for
all \(r\in[.892,.920]\). The comparison covers every compatible second
head and every ordinary angular realization.

| First-head rectangle | Complete product cells | .920 upper after the interval charge |
| --- | ---: | ---: |
| \([.172,.181]\times[.093,.138]\) | 9,800 | \(-.00002033793\) |
| \([.172,.181]\times[.080,.093]\) | 2,937 | \(-.00003531518\) |

The rectangle meets the
[lower join](THREE_CELL_D900_LOWER_JOIN_0920.md) on its east side and
the [western link](THREE_CELL_D900_WEST_LINK_0920.md) on its north side.

## Directed comparison

Use the [ordered first-head support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).
The first rectangle in the table divides each axis into four intervals.
One first subrectangle has a further horizontal cut at \(y_1=.1183125\),
where the inherited .892 price changes. The second rectangle divides
each axis into three intervals. Its pieces below the physical order
line \(x_1=2y_1\) are empty. Each remaining piece has sixteen conditional
support directions for the second probe.

The checker evaluates the balanced support integral for each stored row,
including the Gaussian tail. It reconstructs the closed first and second
polygons and intersects the second polygon with the grid of spacing
\(.016\). Each product uses an exact continuum price or a dyadic mixture
of prices on the same width law. For mixtures it recomputes the radial
and angular distances between the oriented templates as in (APC2).
The interval join retains each first vertex's .892 price reserve and
the right bound on its own product. The \(10^{-6}\) polar value allowance
is included at both endpoints.

[Exact witnesses](three_cell_d900_west_low_0920.json.xz)
· [Directed checker](check_three_cell_d900_west_low_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_west_low_0920.py --jobs 6
~~~
