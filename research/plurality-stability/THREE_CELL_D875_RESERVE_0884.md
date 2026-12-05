# D875 endpoint reserve on the detached annulus

At \(r=221/250\), let \(\beta\) be the fixed physical D875 moment of a
balanced circular width profile. If \(0.035\le|\beta|\le0.08\), its
aligned-arc value is below the simplex value by more than
\(8.4\cdot10^{-6}\).

The ordered D875 polygon uses the same caps and label convention as the
existing exterior comparison. An exact quaternary subdivision has 338
triangles disjoint from the indicated annulus and 102 priced triangles.
The minimum squared radius on each triangle is computed from its edge
stationary points and vertices, since the only unconstrained minimum is
the origin and that is an extreme point of the encompassing polygon.
Convexity bounds the maximum at vertices. For each priced triangle the
replay checks the necessary radial Gram and local three-label support
with directed arithmetic. It bounds the affine plus positive quadratic
upper function at the three vertices. The resulting reserve exceeds
\(8.4855\cdot10^{-6}\).
[Existing D875 exterior comparison](THREE_CELL_D875_EXTERIOR_0884.md)
· [Checker](check_three_cell_d875_reserve_0884.py)
· [Selected inputs](three_cell_d875_reserve_0884.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_reserve_0884.py --workers 6
