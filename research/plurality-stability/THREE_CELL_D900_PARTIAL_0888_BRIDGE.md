# D900 exterior comparison on a finite union through \(111/125\)

For a balanced width profile, use the fixed physical D900 moment and
order its coordinates as \((x,y-x,-y)\). Subdivide the ordered D900
moment polygon using the tree in the input. If \((x,y)\) belongs to one
of its 659 priced leaves, the aligned-arc stability is strictly below
the simplex throughout \([221/250,111/125]=[.884,.888]\).

There are 29 selected radial and angular prices. Each priced leaf
uses one price, and its upper bound on aligned-arc excess at \(.888\)
is a convex quadratic in the moment. The directed evaluator checks
the centered radial head Gram, tail, balanced step test and local
three-label support. The exact vertex comparisons give reserve
greater than \(25\cdot10^{-6}\) on every priced leaf.
[Radial residual prices](THREE_CELL_D875_RADIAL_RESIDUAL_PRICES.md)

The \(.884\) unrestricted width comparison applies at the left
endpoint for the same fixed profile. The left margin can be taken
to be zero. The squared-rate curvature cap \(1.11\) and the uniform
right reserve give strict interior comparison with surplus exceeding
\(2.7\cdot10^{-7}\).
[Left endpoint proof](THREE_CELL_D875_EXTERIOR_0884.md)
· [Squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md)

The priced leaves occupy \(64490718413/66368782336\) of the geometric
ordered polygon. The tree also has 40 leaves within moment radius
\(.023\) and 704 unresolved leaves. The result states comparison
only on the priced leaves, and the geometric proportion carries
no estimate on the possible gains in the remaining region.
Separate small-moment and seam comparisons are needed for a
complete slab.
[Directed checker](check_three_cell_d900_partial_0888_bridge.py)
· [Selected inputs](three_cell_d900_partial_0888_bridge.json.xz)

The continuous inner comparison now covers all of its designated
inner leaves, and the same additional inner certificate is
available on the outer frontier where the moment norm qualifies.
[Continuous D900 inner comparison](THREE_CELL_D900_INNER_0888.md)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_partial_0888_bridge.py --workers 6
