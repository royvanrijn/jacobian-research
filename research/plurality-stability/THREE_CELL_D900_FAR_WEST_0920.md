# The complete upper-west D900 first-head strip through .920

For the common physical D900 probes, let
\(\beta_a=(x_a,y_a-x_a,-y_a)\) for \(a=1,2\). Order the labels
by their first moment vector and keep that order at the second
probe. Every ordered first head in the rectangles below has
strictly negative independently aligned-arc gain throughout
\([.892,.920]\). The comparison covers every balanced measurable
width law and every compatible second head. Circular rearrangement
gives strict suboptimality for every ordinary angular arrangement.
[Physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).

| First-head rectangle | Complete joint-head products | Upper after interval and error charges |
| --- | ---: | ---: |
| \([.0775,.098]\times[.155,.196]\) | 7,398 | \(-2.02437\cdot10^{-5}\) |
| \([.098,.106]\times[.154,.182]\) | 6,903 | \(-2.51752\cdot10^{-5}\) |
| \([.098,.106]\times[.182,.196]\) | 4,956 | \(-2.51231\cdot10^{-5}\) |
| \([.106,.124]\times[.155,.196]\) | 6,272 | \(-2.16993\cdot10^{-5}\) |
| \([.124,.138]\times[.140,.170]\) | 5,706 | \(-3.69969\cdot10^{-5}\) |

Together with the existing western and upper comparisons, these
rectangles cover **every ordered first head with \(y_1\ge .155\)**.
Indeed \(y_1\le 2x_1\) forces \(x_1\ge .0775\), and the rectangles,
the west-flank comparison and the western extension meet at all
remaining boundaries below \(y_1=.196\). The upper strip and binary
cap treat \(y_1\ge .196\).
[West-flank comparison](THREE_CELL_D900_WEST_FLANK_0920.md)
· [Western extension](THREE_CELL_D900_WESTERN_EXTENSION_0920.md)
· [Upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md)
· [Binary cap](THREE_CELL_D900_BINARY_CAP.md).

## Directed comparison

The first subdivisions retain the ordered cone
\(x_1/2\le y_1\le 2x_1\). On each nonempty first polygon sixteen
priced support inequalities bound the second head. These support
integrals impose ordinary balance over the full Gaussian radial
measure. Each conditional second polygon is then partitioned by
a rational rectangular grid. Its spacing is .010 on
\([.098,.106]\times[.182,.196]\) and .012 on every other rectangle.
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

One continuum price or a dyadic mixture bounds each full product.
Mixtures retain the common radial and angular Gram correction.
The squared-rate chord uses a .892 bound for the same width law at
each ordered first vertex, with a \(10^{-6}\) polar value allowance
at both endpoints. The replay verifies every support integral,
new continuum price, and charged product vertex.

[Exact witnesses](three_cell_d900_far_west_0920.json.xz)
· [Directed checker](check_three_cell_d900_far_west_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_far_west_0920.py --jobs 6
~~~
