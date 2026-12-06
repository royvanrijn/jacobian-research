# Direct D900 comparisons on three high-first-moment residual root slices

For the common physical D900 probes, write their centered label
moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels at the first
probe and retain the same order at the second. Every balanced width
law with first head in the rectangles below has strictly negative
aligned-arc gain throughout \([.892,.920]\). The comparison includes
all compatible second heads and ordinary angular arrangements.
[Physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).

| First-head rectangle | Root indices with positive-area intersection | Complete joint-head products | Upper after band and error charges |
| --- | --- | ---: | ---: |
| \([.106,.124]\times[.1355,.142]\) | 247, 248 | 24,109 | \(-2.13707\cdot10^{-5}\) |
| \([.124,.138]\times[.1355,.140]\) | 250 | 6,180 | \(-2.46404\cdot10^{-5}\) |
| \([.124,.138]\times[.121,.1355]\) | 250 | 20,770 | \(-2.00600\cdot10^{-5}\) |

The root indices are zero-based in the ordered list of 251 roots,
including its first three overlap roots. The upper two rectangles
cover the residual portion with \(x_1\ge.106\) and
\(y_1\ge.1355\). An upper comparison at lower \(x_1\) can join these
rectangles at \(x_1=.106\). The lower rectangle extends coverage
of root 250 to \(y_1=.121\); its remaining portion has
\(4x_1/5\le y_1<.121\).
[Exact residual roots](THREE_CELL_D900_RESIDUAL_FRONTIER_0920.md).

## Directed comparison

The checker intersects each rectangle with the exact first-head
projection of each residual root. It verifies the root assignments
and the sum of the rational intersection areas. Distinct root
interiors are disjoint by their ordered \(x_1\) bands and angular
slope ranges. The intersections are closed, so equality of areas
also covers all boundary points of each tested rectangle.

The second-head polygons use sixteen conditional affine cuts.
These impose ordinary balance through a linear price integrated
against the whole Gaussian radial measure. The checker verifies
every conditional support integral with directed arithmetic. It
also evaluates each retained RF1 row on the exact product of each
root-clipped first polygon and its conditional second polygon.
All RF1 rows hold throughout these products. The least rational
slack is greater than .676 in the first rectangle, .746 in the
second, and .685 in the third. The product proofs thus cover the
entire tested portions of the roots.

The second polygons are subdivided on grids of spacings .006,
.012 and .008 respectively. The mixture correction uses the
common radial and angular Gram form. The squared-rate chord
uses a separate .892 bound at each first vertex of the same
balanced profile. Both endpoints include the \(10^{-6}\) polar
value allowance.
[Common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

[Exact witnesses](three_cell_d900_high_x_root_slices_0920.json.xz)
· [Directed checker](check_three_cell_d900_high_x_root_slices_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_high_x_root_slices_0920.py --jobs 6
~~~
