# Direct D900 west comparisons through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write the two centered label moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\).
Both probes use the label ordering of the first head. Every ordinary
balanced planar labeling whose first head lies in any rectangle
below is strictly suboptimal throughout \([.892,.920]\).
Every rectangle includes all compatible second heads and all angular
arrangements.

| First-head rectangle | Complete product cells | .920 upper after the interval and error charges |
| --- | ---: | ---: |
| \([.172,.185]\times[.138,.166]\) | 8,080 | \(-.0000355882\) |
| \([.157,.172]\times[.164,.196]\) | 6,308 | \(-.0000220845\) |
| \([.157,.172]\times[.138,.164]\) | 8,288 | \(-.0000209455\) |

The last two rectangles form the full product
\([.157,.172]\times[.138,.196]\). This touches the first rectangle
on \(x_1=.172\) between .138 and .166. The covered regions also connect to the [central rectangle](THREE_CELL_D900_CENTRAL_PHASE_PRICE_0920.md),
the [intermediate bridge](THREE_CELL_D900_INTERMEDIATE_BRIDGE_0920.md)
and the [upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md#the-full-upper-strip).

## Directed support and value comparison

Use the [eastern interval proof](THREE_CELL_D900_EAST_LINK_0920.md)
with the same radial and angular forms. Divide both axes of each
first rectangle into four equal intervals. On each first
subrectangle, sixteen joint priced supports bound the second head
over all balanced measurable width laws. Each support takes an
ordinary-balance price and one pointwise assignment on the entire
width simplex. The checker recomputes these supports and clips the
second polygon on the grid of spacing .016.

The receipt gives one common-label dyadic blend or a single price
on each resulting product. It uses 71 right endpoint prices, of
which 65 can be reused from the first-ray, north and existing bridge
receipts. The six remaining prices use the same common completion and
retain the entire radial remainder and the stated eighteen angular
Dirichlet forms. The left prices use the raw inputs 14, 39 and 49 in
the [complete .892 exterior comparison](THREE_CELL_D900_EXTERIOR_0892.md).

The verifier uses the squared-rate tangent join at each
first-head corner and the positive quadratic on the full product.
Both endpoint calculations pay \(10^{-6}\) in value error.
The strict charged upper on every product implies the claimed
comparison for each balanced ordinary partition at each rate.
There is no requirement on its slope or stationarity.

[Exact witnesses](three_cell_d900_west_link_0920.json.xz)
· [Directed checker](check_three_cell_d900_west_link_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_west_link_0920.py --jobs 5
~~~
