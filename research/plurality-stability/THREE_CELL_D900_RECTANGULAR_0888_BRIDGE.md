# A D900 moment rectangle through \(111/125\)

For every balanced measurable width profile whose ordered D900
moment is \((x,y-x,-y)\) with
\[
 x\in[1/40,7/200],
 \qquad y\in[1/25,27/500],
\]
the aligned-arc stability is strictly below the simplex throughout
\([221/250,111/125]=[.884,.888]\). The D900 moment is the same
physical projection throughout this band and does not depend on
the rate. This rectangle lies outside the small-moment regime.

The directed residual price uses the D900 probe with a balanced
step template and the angular phase prices from the sharp diagonal
comparison. At \(.888\), its upper bound on the aligned-arc excess
is a convex quadratic in the ordered label moment. Intersecting the
rectangle with the ordering inequalities \(x\le2y\) and \(y\le2x\)
gives the five vertices
\[
 (.025,.04),\quad(.035,.04),\quad(.035,.054),\quad
 (.027,.054),\quad(.025,.05).
\]
The exact replay gives an absolute deficit of at least
\(46\cdot10^{-6}\) on this whole pentagon. The checker computes the
radial residual, verifies its Gram and tail enclosures, encloses the
pointwise three-label support and checks the five vertices.
[Radial residual prices](THREE_CELL_D875_RADIAL_RESIDUAL_PRICES.md)

The \(.884\) unrestricted width comparison supplies a nonnegative
left reserve on the same D900 class. The directed squared-rate chord
with cap \(1.11\) joins that endpoint to the \(.888\) rectangle reserve
with surplus exceeding \(2.39\cdot10^{-5}\).
[Left endpoint proof](THREE_CELL_D875_EXTERIOR_0884.md)
· [Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)

The result applies to this region, leaving other moment values on
the same correlation slab open.
[Directed checker](check_three_cell_d900_rectangular_0888_bridge.py)
· [Exact price](three_cell_d900_rectangular_0888_bridge.json.xz)
