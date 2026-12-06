# Exact joint D900 support benchmark

The historical low-west cell 1507 has first head
\[
(x_1,y_1)\in[.138,.1418]\times[.0785,.088]
\]
and second head
\[
(x_2,y_2)\in[-.048,-.036]\times[-.036,-.024].
\]
Its earlier price comparison gave a provisional charged upper bound
of about \(.003485334\). The region was later closed by a different
price. This benchmark keeps that six-price dyadic
mixture, the sixteen original conditional support rows, and the same
.892 left anchor for both enclosures. The support replay checks
each row with directed Gaussian integrals.

## The two polytopes

Write \(p=(x_1,y_1)\), \(q=(x_2,y_2)\), and let \(P\) be the first
rectangle clipped to \(x_1/2\le y_1\le2x_1\). Each certified row is
\[
                         v_j\cdot q-\eta_j\cdot p\le c_j.
\]
The product enclosure replaces it by
\(v_j\cdot q\le c_j+\max_{p\in P}\eta_j\cdot p\). Let \(Q\) be the
second rectangle clipped to these inequalities. The exact joint
enclosure retains all the original rows in the product of the
two original rectangles, with the first-head ordering also imposed.
It is contained in \(P\times Q\).

The benchmark computes the vertices of each polygon by exact rational
clipping. The vertices of a product are the products of the vertices
of the two factors. To enumerate the joint vertices, it solves
the equations for every four-row subset of the full inequality
system. It discards singular systems and checks all original
inequalities at each remaining solution.

This enumeration is complete. At a vertex the active row normals
span \(\mathbb R^4\). If their span had smaller dimension, a nonzero
vector orthogonal to them would give a short feasible segment in both
directions, since every inactive inequality has positive slack.
Conversely a feasible point with four independent active rows is
a vertex. Any feasible convex combination giving that point would
make all four rows active on both components. The four equalities
have a unique solution.

The price upper is convex in the four head coordinates because
its common quadratic matrix is positive definite. The checker
recomputes the .892 charge at each distinct first-head vertex.
For each fixed correlation in \([.892,.920]\), the squared-rate
join is a nonnegative linear combination of convex endpoint bounds
and a common curvature term. A vertex-wise check therefore covers
the whole joint polytope. The two polar allowances are included.

## Results

Both enclosures have the same sixteen exact rational vertices.
The largest value of any original joint row minus its right side
over the product is \(-92389524651/655360000000\approx-.14097523\). The bounds below are upper endpoints
from directed interval arithmetic. The timings are representative
wall-clock measurements on the same machine.

| Measurement | Product | Exact joint |
| --- | ---: | ---: |
| Distinct vertices | 16 | 16 |
| Candidate four-row subsets | — | 14,950 |
| Nonsingular candidates | — | 12,249 |
| Geometry time in seconds | 0.000882 | 0.515 |
| Right endpoint upper | .00281753036634204927 | .00281753036634204927 |
| Upper after both polar allowances and the band charge | .00348533402634204927 | .00348533402634204927 |

Both charged maxima occur at
\((.138,.088,-.036,-.036)\). The common support replay took 1.076
seconds and the common price preparation took 2.594 seconds.

An exact screen can decide whether joint enumeration is needed.
Evaluate each joint row at each product vertex. Any row that holds
there holds throughout the product by linearity. Remove those rows
from the conjunction with \(P\times Q\). If all rows pass, the joint
polytope equals the product. Otherwise the surviving rows describe
the exact additional cuts. The screen took 0.00456 seconds on this
example and all sixteen rows passed.

This example isolates the limitation of the current projected
supports. They leave the unresolved price maximum in the interior
of their own joint inequalities. Retaining those same inequalities
in four dimensions cannot change the certificate there. A stronger
support row, additional common moments, or a stronger price
would be needed to lower that upper bound.

[Benchmark input](three_cell_d900_joint_polytope_benchmark.json)
· [Directed checker](check_three_cell_d900_joint_polytope_benchmark.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_joint_polytope_benchmark.py --replay-left
~~~
