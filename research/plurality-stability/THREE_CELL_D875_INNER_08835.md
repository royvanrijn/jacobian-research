# Inner D875 comparison and rate join through \(1767/2000\)

Every nonconstant balanced width profile with fixed D875 moment
\(|\beta|\le47/2000=.0235\) has strict aligned-arc deficit on
\([.883,.8835]\). The same physical moment is used at both endpoints.
[Previous inner comparison](THREE_CELL_D875_INNER_0883.md)

The scalar small-ball comparison covers \(|\beta|\le.008\) on
the closed rate panels \([.883,.88325]\) and \([.88325,.8835]\),
with common relative reserve \(.006\). The radial row is taken
at \(.883\) and its compressed spectral bound is verified at
\(.8835\). A zero moment with nonconstant widths gives strict
comparison from the radial coefficient less than one.

At the right endpoint, the reserves below are relative to
\(|\beta|^2\). The first annulus uses scalar radial compression.
The others retain shell-specific radial costs and
frequency-specific angular prices.

| Moment annulus | Relative reserve |
|---|---:|
| \([.008,.011]\) | \(.024\) |
| \([.0107,.013]\) | \(.064\) |
| \([.0128,.0162]\) | \(.049\) |
| \([.0158,.0184]\) | \(.034\) |
| \([.0182,.0202]\) | \(.017\) |
| \([.020,.0218]\) | \(.010\) |
| \([.0216,.0235]\) | \(.011\) |

The old relative pointwise reserves at \(.883\), multiplied by
the squared lower radii, give an absolute deficit greater than
\(4.19\cdot10^{-7}\) throughout \(.008\le|\beta|\le.0235\).
The old exterior reserve is also larger. The directed squared-rate
curvature cap \(1.04\) joins this left reserve to a nonpositive upper
bound at the new endpoint on every fixed profile with
\(|\beta|\ge.008\) for which the endpoint bound is available.
The table gives strict endpoint bounds throughout the inner
annuli. The separate exterior proof handles the rest of the
moment polygon and composes the global interval.
[Old exterior reserve](THREE_CELL_D875_EXTERIOR_0883.md) ·
[Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md) ·
[New exterior and composition](THREE_CELL_D875_EXTERIOR_08835.md)

[Directed inner replay](check_three_cell_d875_inner_08835.py) ·
[Exact prices and scope](three_cell_d875_inner_08835.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_inner_08835.py --workers 6
