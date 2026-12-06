# Direct D900 west flank through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write the two centered label moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\).
Both probes use the label ordering of the first head. Every ordinary
balanced planar labeling with
\[
                       (x_1,y_1)\in[.138,.157]\times[.145,.196]
\]
is strictly suboptimal throughout \([.892,.920]\), for all compatible
second heads and all angular arrangements. The region meets the
[western link](THREE_CELL_D900_WEST_LINK_0920.md) on its east side and
the [upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md#the-full-upper-strip)
on its north side.

Use the [eastern interval proof](THREE_CELL_D900_EAST_LINK_0920.md)
with the same radial and angular forms. Divide both axes of the
first rectangle into four equal intervals. Sixteen directed
priced supports on each first subrectangle bound the second head.
Each support uses the same ordinary balance and two physical
probe vectors on the whole width simplex. The checker intersects
the second polygon with the grid of spacing .016.

The replay covers all 7,220 resulting products with single or
dyadically blended continuum prices. It uses 55 right endpoint
prices, of which 51 are inherited. The raw left prices are 14
and 39 of the [complete .892 exterior comparison](THREE_CELL_D900_EXTERIOR_0892.md).
The vertex-wise interval join covers the same width law at the
two endpoints and throughout the band. Both endpoints include
the \(10^{-6}\) polar value charge. The worst upper at .920
after the interval and error charges is below \(-.0000227966\).

[Exact witnesses](three_cell_d900_west_flank_0920.json.xz)
· [Directed checker](check_three_cell_d900_west_flank_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_west_flank_0920.py --jobs 6
~~~
