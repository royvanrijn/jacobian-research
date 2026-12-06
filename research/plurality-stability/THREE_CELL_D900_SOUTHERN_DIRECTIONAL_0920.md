# Low-to-upper directional comparisons at .920

Use the fourteen-coordinate tail quadratic \(Q_\perp\) of the
[positive-ray comparisons](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md).
The directed input gives one rational lower-center head \(h_0\)
and a rational normal \(n\) for each of the two regions.
The tail centers of the [upper-right price comparisons](THREE_CELL_D900_POSITIVE_UPPER_RIGHT_0920.md)
supply \(h_1\). All heads are evaluated at \(.920\).

A half-ellipsoid of radius \(r\) at center \(h\) means
\[
  w^{\mathsf T}Q_\perp w\le r^2,\qquad
  n\cdot w\le 10^{-7},\qquad w=h_{\rm tail}-h .
\]
The following regions have strict aligned-arc comparison
throughout \([.892,.920]\).

| Region | First physical rectangle | Radius or squared radius |
| --- | --- | --- |
| Southern half-ellipsoid | \([.208,.229]\times[.106,.114]\) | \(r^2=.00100\) |
| Southeastern half-ellipsoid | \([.227,.229]\times[.106,.114]\) | \(r^2=.00230\) |
| Southern corridor | Interpolate the southern rectangle to \([.208,.229]\times[.106,.125]\) | \(r=.030(1-\lambda)+.067\lambda\) |
| Southeastern corridor | Interpolate the southeastern rectangle to \([.227,.229]\times[.124,.125]\) | Linear between \(r=.046,.038,.072\) at \(\lambda=0,1/2,1\) |

The static regions use center \(h_0\). The moving regions use
center \((1-\lambda)h_0+\lambda h_1\) for every
\(\lambda\in[0,1]\).

## Directional support

Let \(g\) be the tail gradient of the sharpened price bound
at one of the first physical corners and the specified tail
center. For any \(\mu\ge0\), the head guard gives
\[
  g\cdot w
  \le \mu\,10^{-7}
       +r\sqrt{(g-\mu n)^{\mathsf T}Q_\perp^{-1}(g-\mu n)}.
\]
The checker uses fixed rational multipliers. This keeps the
contribution from the long direction of the price explicit.
In particular a price whose full-ball gradient norm is large
can control a complete half-ellipsoid.

All prices come from the frozen ten-price bank.
The southern region uses its fifth price. The southeastern
region uses the seventh price after swapping labels two and
three. The full and upper-right destination prices are the
ninth and tenth prices. Label permutation leaves the exact
intercept valid by symmetry of the width triangle and of the
balanced label constraints.

## The moving comparisons

The two endpoints in each corridor have common residual
operators and outside quadratic. Interpolating the templates
and prices gives the same Jensen decrement
\(\lambda(1-\lambda)\langle G_1-G_0,R(G_1-G_0)\rangle\)
as in the [common-price corridor proof](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md).
The directed Gram lower bounds are \(.0007500008\) for the
southern corridor and \(.0026483899\) for the southeastern
corridor.

Interpolate the nonnegative directional multipliers between
the two endpoints. The residual gradient \(g-\mu n\) is then
affine in \(\lambda\) at each matched first corner. Its dual norm
is bounded by the interpolation of the endpoint norms.
On each affine piece of the radius schedule, the resulting
gain majorant is quadratic in \(\lambda\). Check its endpoints
and its possible interior maximum. Convexity at fixed tail
head gives the same upper throughout the interpolated first
rectangle.

The static regions use \(.892\) reserve \(.0010090\) and
\(.920\) reserve \(.000200\). The moving regions use the
full-first-rectangle reserves \(.000607,.000300\).
The directed same-profile chord pays the whole interval in
all four cases.

## Attained added region

Mix the rational balanced lower law in the exact input with
the upper-right law at fraction \(1/32\). Its first physical
pair lies strictly in the southern moving rectangle. The
tail squared distance from the moving center is below
\(2\cdot10^{-15}\), and its directional head guard is
strict.

This law is outside the earlier complete upper-right ellipse.
Its squared distance there exceeds \(.00547\), while that
radius squared is \(.00459\). Its two projected-residual
ratios are negative, and its margin in the observer head
inequality is below \(-.23\). The old upper-left to upper-right
strip is excluded by the first pair. The old broad corridor
cannot contain it either, since the first-pair restrictions
give a tail-distance lower bound above \(.00515\), against
its transverse radius squared \(.0029\).

Deterministic subdivision in the survival coordinate
approximates this finite width law while preserving ordinary
balance exactly, as in the
[previous attained-scope check](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md#a-balanced-reference-in-the-added-region).
All membership and exclusion inequalities are strict, so
the added region contains balanced ordinary width profiles.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_southern_directional_0920.py --full-prices

[Exact direction and width-law input](three_cell_d900_southern_directional_0920.json)
· [Clipped .892 comparison](check_three_cell_d900_clipped_left_0892.py)
· [Piecewise scaled chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
