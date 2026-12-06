# Repeated adverse-face constraints for the high positive ray at \(.920\)

The comparison applies to the positive-second-probe ray with \(x_2\ge0\)
and \(y_2\ge.14\), within the first-probe rectangle
\([.208,.229]\times[.106,.125]\). The same sharp rank quadratic and price functional
are used at every stage of a certificate. An ancestor is the entire closed
axis box defined by its path in the supplied exact root tree.

Fix a whole-box upper target \(g\) for the gain over the simplex and write
\(F(h)\) for the sharp quadratic upper, including the price intercept. Its
coordinate secant \(S_0\) majorizes \(F\) throughout the box. Define
\[
 K_j=K\cap\{S_0\ge g,\ldots,S_{j-1}\ge g\}.
\]
Suppose the first \(j-1\) successive restrictions have been justified. On
\(K_j\), compute outer polygons for disjoint pairs, with slacks from the same
balanced width support. For each pair, the maximum of the convex residual
quadratic after subtracting its proposed affine part lies at a polygon
vertex. Combining these polynomials and the unmatched coordinate secants
therefore gives an exact affine map \(S_j\) with \(F\le S_j\) on \(K_j\).
This repeats the joint angular projection comparison while retaining every
previous affine constraint in the support calculations.

If \(F(h)\ge g\), induction gives \(h\in K_j\) for every verified stage.
Thus a certified upper below \(g\) for \(S_j\) on \(K_j\) provides \(F<g\)
on the entire closed ancestor. No inference about this absolute bound on
the excluded part of the box is made from the final restricted support
alone. In particular a much more negative final restricted upper need
not give a correspondingly larger whole-box reserve.

The replay checks that each extra support constraint agrees exactly with
the rational halfspace \(-\operatorname{lin}S_j\cdot h\le
\operatorname{const}S_j-g\) reconstructed from the preceding proof stage.
Quadratic envelopes and all ellipse-center rounding corrections use exact
rational arithmetic. The continuum width/radial support uses directed Arb.
Numerical LP fits choose the affine coefficients and dual multipliers.

## Initial closed boxes

The following data use \(g=-.0009\), width order 72 and radial order 128
with polar order 186. The [shared left reserve](THREE_CELL_D900_RECENTER_0920.md#clipped-left-reserves-for-the-full-first-rectangles)
and [piecewise chord](THREE_CELL_SCALED_HERMITE_CHORD.md#piecewise-curvature-on-892920)
give strictness on the entire band \([.892,.920]\) in both boxes.

| Whole closed box | Old terminal descendants | Directed stage-one upper on the first face | Directed final upper on the retained faces |
| --- | ---: | ---: | ---: |
| 63 | 7 | \(+.00217078821\) | \(-.00196086464\) |
| 233 | 2 | \(+.00238618563\) | \(-.00411468366\) |

Ancestor 63 contains 365, 577, 578, 583, 584, 659 and 660. Its sampled box
secant comparison was \(+.01088909\). The second nested stage closes the
entire ancestor. Ancestor 233 contains 461 and 462. Its second-stage
directed restricted upper is \(-.00037009273\). The third nested stage
closes its entire ancestor. The two closed ancestors are disjoint.

For positive gains that remain numerically after one pass, the first
exact stage still supplies a valid affine guard. This explains the
two-pass success in ancestor 63 despite its first-stage surplus. On the
entire upper positive-ray root the sampled one-pass upper remains
\(+.02802266\). The complete root comparison below uses an epigraph shared by six prices.

The directed support routine includes an int64 overflow guard for its
quadrature table. The replay uses positive homogeneity to rescale a query
when that guard fires, dividing the query direction and every multiplier
by the same integer. The unscaled comparison follows by multiplying the
certified enclosure by that integer.

The supplied checker replays the nested guard sequence and all final boxes.
Its optional full replay checks the inherited root enclosure, price, and
rank coefficient dependencies.

The [projection packet](three_cell_d900_positive_ray_pair_chain_0920.json.xz)
shares the verified root and price of the
[complete high positive-ray comparison](THREE_CELL_D900_POSITIVE_RAY_HIGH_0920.md).
That comparison also proves the same interval on both ancestors.

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_positive_ray_pair_chain_0920.py --full
