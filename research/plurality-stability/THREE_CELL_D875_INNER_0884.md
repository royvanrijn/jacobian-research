# Inner D875 comparison and continuous rate join through \(221/250\)

Every nonconstant balanced width profile with fixed D875 moment
\(|\beta|\le11/500=.022\) has strict aligned-arc deficit on
\([.8835,.884]\). The same physical moment is used at both endpoints.
[Previous inner comparison](THREE_CELL_D875_INNER_08835.md)

The scalar small-ball comparison covers \(|\beta|\le.008\) on the
three closed rate panels with endpoints \(.8835,.883625,.88375,.884\).
It uses the radial row at \(.8835\) and checks the compressed spectral
bound at \(.884\). A zero moment with nonconstant widths gives strict
comparison from the radial coefficient less than one.

The right endpoint comparison checks a scalar annulus and six
annuli using adaptive shell radial costs and angular prices. The
listed reserves are relative to \(|\beta|^2\).

| Moment annulus | Relative reserve |
|---|---:|
| \([.008,.011]\) | \(.009\) |
| \([.0107,.013]\) | \(.057\) |
| \([.0128,.0162]\) | \(.032\) |
| \([.0158,.0184]\) | \(.024\) |
| \([.0182,.0202]\) | \(.0067\) |
| \([.020,.0218]\) | \(.00007\) |
| \([.0216,.022]\) | \(.0039\) |

Multiplying the old relative reserves by the squared lower radii
verifies the uniform left reserve \(1.45\cdot10^{-6}\) throughout the
annular comparison. The directed squared-rate chord with cap \(1.05\)
then gives strictly positive deficit on the full rate slab. The
separate exterior proof reaches this inner radius.
[Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md) ·
[Exterior comparison](THREE_CELL_D875_EXTERIOR_0884.md)

[Directed checker](check_three_cell_d875_inner_0884.py) ·
[Exact prices and scope](three_cell_d875_inner_0884.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_inner_0884.py --workers 6
