# Direct D900 west-flank and central-gap comparisons through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write the two centered label moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\).
Both probes use the label ordering of the first head. Every ordinary
balanced planar labeling with first head in any rectangle below is
strictly suboptimal throughout \([.892,.920]\), for all compatible
second heads and all angular arrangements.

| First-head rectangle | Complete product cells | .920 upper after the interval and error charges |
| --- | ---: | ---: |
| \([.138,.157]\times[.145,.196]\) | 7,220 | \(-.0000227966\) |
| \([.201,.208]\times[.169,.196]\) | 5,330 | \(-.0000290660\) |
| \([.124,.138]\times[.170,.196]\) | 6,031 | \(-.0000219980\) |

Use the [eastern interval proof](THREE_CELL_D900_EAST_LINK_0920.md)
with the same radial and angular forms. Divide both axes of each
first rectangle into four equal intervals. Sixteen directed
priced supports on each first subrectangle bound the second head.
Each support uses the same ordinary balance and two physical
probe vectors on the whole width simplex. The checker intersects
the second polygon with the grid of spacing .016.

The replay covers every product using 64 right endpoint prices,
of which 57 are inherited. The raw left prices are 14, 37, 39
and 40 of the [complete .892 exterior comparison](THREE_CELL_D900_EXTERIOR_0892.md).
The vertex-wise interval join covers the same width law at the
two endpoints and throughout the band. Both endpoints include
the \(10^{-6}\) polar value charge.

## A complete first-moment column

For every \(x_1\in[.165,.208]\), the comparison covers **every**
ordered \(y_1\) and every compatible second head throughout
\([.892,.920]\). Indeed \(y_1\ge x_1/2>.080\).
For \(y_1\ge.196\), use the [upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md#the-full-upper-strip)
through .21035 and the [binary cap](THREE_CELL_D900_BINARY_CAP.md)
above it. For the remaining \(y_1\), use the following unions.
The closed intervals meet or overlap at every join.

| \(x_1\) interval | Successive \(y_1\) regions |
| --- | --- |
| \([.165,.172]\) | [Ordered western foot](THREE_CELL_D900_WEST_ORDERED_0920.md) through .093, [west-side comparison](THREE_CELL_D900_WEST_SIDE_0920.md) through .138, and [western link](THREE_CELL_D900_WEST_LINK_0920.md) through .196 |
| \([.172,.181]\) | [West-low connector](THREE_CELL_D900_WEST_LOW_0920.md) through .138, [western link](THREE_CELL_D900_WEST_LINK_0920.md) through .166, and [central rectangle](THREE_CELL_D900_CENTRAL_PHASE_PRICE_0920.md) through .196 |
| \([.181,.185]\) | [Lower join](THREE_CELL_D900_LOWER_JOIN_0920.md) through .140, [western link](THREE_CELL_D900_WEST_LINK_0920.md) through .166, and [central rectangle](THREE_CELL_D900_CENTRAL_PHASE_PRICE_0920.md) through .196 |
| \([.185,.201]\) | [Lower join](THREE_CELL_D900_LOWER_JOIN_0920.md) through .140, [intermediate bridge](THREE_CELL_D900_INTERMEDIATE_BRIDGE_0920.md) through .169, and [central rectangle](THREE_CELL_D900_CENTRAL_PHASE_PRICE_0920.md) through .196 |
| \([.201,.208]\) | [Lower join](THREE_CELL_D900_LOWER_JOIN_0920.md) through .140, [intermediate bridge](THREE_CELL_D900_INTERMEDIATE_BRIDGE_0920.md) through .169, and the central gap comparison above through .196 |

The eastern link already covers a second complete column
\(x_1\in[.232,.260]\), since its two rectangles meet at \(y_1=.153\)
and \(y_1\ge x_1/2\ge.116\). [Eastern link](THREE_CELL_D900_EAST_LINK_0920.md).

[Exact witnesses](three_cell_d900_west_flank_0920.json.xz)
· [Directed checker](check_three_cell_d900_west_flank_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_west_flank_0920.py --jobs 6
~~~
