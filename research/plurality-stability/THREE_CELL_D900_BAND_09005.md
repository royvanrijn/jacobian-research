# The inner D900 comparison through .9005

Every nonconstant balanced width law with first physical D900 head
norm at most \(259/10000\) has strictly negative aligned-arc gain
throughout \([.899,.9005]\). This covers all ordered moment angles and
all compatible second heads. The [rotation slope bounds](THREE_CELL_ROTATION_SLOPE.md)
give unrestricted coverage through \(.899025\) and exclude right
contacts through \(.9001\). The rest of the interval still needs
a comparison outside this head ball.
[Complete band through .899](THREE_CELL_D900_BAND_08990.md).

Let \(\beta=(x,y-x,-y)\) be the centered label moment of the
fixed physical D900 probe defined at .90, in descending label order,
and \(b=|\beta|\). The single-probe chord (SB1) of the
[.8965 band](THREE_CELL_D900_BAND_08965.md) applies on
\(J=[.899,.9005]\subset I_2\) of the
[two-probe relative chord](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md).
Its debit is less than \(.0030176\,b^2\).

### A ball with a radial schedule

The scalar ball of the earlier bands has no reserve beyond .900. The scalar ball is replaced by a radial schedule at .9005. The ball now uses the
annular form of the other cells: a radial schedule, sharp rows at the
rate and the schedule-weighted Gram test of the annular cells. There
is no lower norm cap. The comparison then bounds the ratio of the
radial and moment scales over all \(y\ge y_0\) instead of
\(y_0\le y\le y_1\), and it falls back to the positive-cost bound
wherever the curvature is not positive. Both are the cap-free cases
of the same directed panel bound. The checker evaluates the cap-free comparison on each panel.

| Norm interval | Ordered moment angle | Right reserve coefficient |
| --- | --- | ---: |
| \([0,.006]\) | All | .0277 |
| \([.006,.012]\) | All | .0527 |
| \([.012,.01675]\) | All | .0395 |
| \([.0167,.019]\) | All | .0253 |
| \([.01895,.02]\) | All | .036 |
| \([.01995,.0215]\) | All | .0279 |
| \([.02145,.0235]\) | \(0^\circ\)–\(20^\circ\) | .0519 |
| \([.02145,.0235]\) | \(20^\circ\)–\(40^\circ\) | .0454 |
| \([.02145,.0235]\) | \(40^\circ\)–\(60^\circ\) | .0277 |
| \([.02345,.02595]\) | \(0^\circ\)–\(20^\circ\) | .0296 |
| \([.02345,.02595]\) | \(20^\circ\)–\(40^\circ\) | .0095 |
| \([.02345,.02595]\) | \(40^\circ\)–\(60^\circ\) | .0034 |

The table gives the certified coefficients of \(b^2\) in the .9005
endpoint deficit. The directed join uses the .899 endpoint
certificates and verifies all 22 norm-angle pieces of their common
refinement. The minimum normalized chord surplus exceeds \(.0086095\).
For \(b=0\) the TP4 adverse energy budget forces the width
displacement to vanish, so the strict comparison also covers
nonconstant widths with zero probe.

## Remaining exterior comparison

The [upper part of residual root 249](THREE_CELL_D900_RESIDUAL_ROOT249_UPPER_0920.md),
the [lower part of root 250](THREE_CELL_D900_RESIDUAL_ROOT250_FLOOR_0920.md)
and the [high-x slices](THREE_CELL_D900_HIGH_X_ROOT_SLICES_0920.md)
cover the first-head strip \(x\ge.124,\ y\ge.0862\) on this band
when combined with the standing regions \(x\ge.138\) or
\(y\ge.125\). The band checker can cite these strip pieces when
declared in a future exterior receipt. The exterior prices and
conditional two-probe boxes for .9005 are still required.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_band_slabs.py .899 .9005 --skip-exterior --workers 8
~~~

[Band checker](check_three_cell_d900_band_slabs.py)
· [Inner rational inputs](three_cell_d900_band_09005_inner.json).
