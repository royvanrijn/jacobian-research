# Inner D875 comparison and rate join through \(883/1000\)

Every nonconstant balanced width profile with fixed D875 moment
\(|\beta|\le47/2000=.0235\) has strict aligned-arc deficit on
\([.8825,.883]\). The same fixed physical moment is used at both
endpoints, with no change of the candidate width profile.
[Previous adaptive comparison](THREE_CELL_D875_INNER_08825.md)

On the whole rate slab the scalar small-ball comparison covers
\(|\beta|\le.008\) with relative reserve \(.006\). Its fine
radial row is taken at \(.8825\) and its compressed spectral
bound is checked at \(.883\). A zero moment with nonconstant
widths gives strict comparison directly by the radial compression,
since the radial coefficient is less than one.

At the right endpoint, the directed reserves below are relative
to \(|\beta|^2\). The first annulus uses scalar radial compression.
The remaining annuli use the adaptive shell Gram and the signed
small-width comparisons of the previous inner proof.

| Moment annulus | Relative reserve |
|---|---:|
| \([.008,.011]\) | \(.030\) |
| \([.0107,.013]\) | \(.067\) |
| \([.0128,.0162]\) | \(.052\) |
| \([.0158,.0184]\) | \(.037\) |
| \([.0182,.0202]\) | \(.024\) |
| \([.020,.0218]\) | \(.017\) |
| \([.0216,.0235]\) | \(.015\) |

The old relative pointwise reserves at \(.8825\), multiplied by
the squared lower radii of their annuli, give an absolute deficit
greater than \(8\cdot10^{-7}\) throughout \(.008\le|\beta|\le.028\).
The old exterior reserve also exceeds that bound for
\(|\beta|>.028\). The common squared-rate curvature cap \(1.04\)
joins this left reserve to a nonpositive upper bound at the
right endpoint for every \(|\beta|\ge.008\). In the inner
annuli the actual endpoint upper bounds are strict by the table.
The same chord would apply wherever a separate right endpoint
exterior bound is present. Both comparisons use fixed
moment classes and pay the joining charge in the interior.
[Old exterior reserve](THREE_CELL_D875_EXTERIOR_08825.md) ·
[Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)

[Directed inner replay](check_three_cell_d875_inner_0883.py) ·
[Exact prices and scope](three_cell_d875_inner_0883.json) ·
[Full exterior and composition](THREE_CELL_D875_EXTERIOR_0883.md)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_inner_0883.py --workers 6
