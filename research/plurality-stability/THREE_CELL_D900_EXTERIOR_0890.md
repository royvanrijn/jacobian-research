# Adjacent D900 exterior comparison using a later price anchor

Fix a balanced width profile and its physical D900 moment. Let \(B_r\) denote the independent centered-arc envelope and \(D_r=S_r(T)-B_r\) its stability deficit. With \(a=.888\) and a later pricing anchor \(b=.892\), put \(s=r^2\), \(t=(s-a^2)/(b^2-a^2)\). The uniform quadratic weight cap makes \((B_r-1/3)/r-.274r\) convex in \(s\). If \(K\) bounds the curvature of its simplex counterpart from above, then
\[
  D_r/r\ge (1-t)A/a-t\,U/b
              -\tfrac12 K(b^2-a^2)^2t(1-t)
\]
whenever the same profile has \(D_a\ge A\) and \(B_b-S_b(T)\le U\). Both bounds are taken on the same closed, possibly clipped, moment triangle. \(A\) is the absolute directed deficit for one price from the already established .888 checker, or zero. \(U\) is a new directed price from the higher rate. It can be positive.

For a proposed earlier endpoint \(c<b\), a strictly positive value of the lower quadratic at the cut \(t_c\) suffices when \(U\ge0\). Its value at \(t=1\) is nonpositive, and convexity then shows it is decreasing on \([0,t_c]\). When \(U<0\), test the minimum on \([0,t_c]\), including its interior vertex when present. The exterior tree uses these truncated chords alongside full chords carrying the left comparison to a directed price at .890 or .892. Each terminal piece certifies its entire stated correlation interval.

Each moment triangle carries one certified price at each endpoint used in its chord. Comparison on the part outside a centered norm disk needs only the vertices outside that disk and the edge intersections with the circle. An interior exterior point lies on a line perpendicular to its moment vector in the label-plane Euclidean norm. Its intersection with the triangle stays outside the disk. Convexity reduces the test to the edge, and convexity on each exterior edge segment reduces to its endpoints. Intersections with the circle have exact quadratic norm, while their affine price term is enclosed on rational outward rectangles. The two initial triangles cover the ordered D900 projection domain by the common physical quantile caps. The tree retains the exact four-way subdivisions of both root triangles.

The final exterior proof uses the uniform squared-rate chord throughout. The complete root cover has 1,370 priced leaves and 78 leaves inside the D900 radius \(.0259\). The priced leaves use 1,267 full chords through the \(.892\) anchor, 78 truncated chords through \(.890\), and 25 direct chords with point prices at \(.890\). The partition of the two moment roots is exact. The endpoint profile comparison at \(.892\) remains incomplete. The result here covers the exterior for every rate in \([.888,.890]\).

The compact receipt contains 42 raw \(.892\) packets and five raw
\(.890\) packets, with respectively 107 and seven selected price
recipes. The replay recomputes radial completion, directed angular
support, and the discounts for the exact swaps and mixtures.
The left prices come from the canonical \(.888\) proof. Both
moment roots are reconstructed from the quantile caps. Each
selected price is checked at the required support vertices and
clipped intersections. A separate arithmetic audit of the exact
tree using the directed endpoint intercepts gives minimum reduced
chord slack greater than \(3.51\cdot10^{-7}\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_exterior_0890.py --workers 7

[Directed exterior checker](check_three_cell_d900_exterior_0890.py)
· [Compact exact receipt](three_cell_d900_exterior_0890.json.xz)


## Recentered radial transport

A fixed exact radial completion of a price has the form
\[
 \tau|\beta|^2+2\langle K g,z\rangle-\langle Kg,g\rangle
      +\langle W(z-g),z-g\rangle,\qquad K=Q_{0,\mathrm{head}}-\tau\phi\otimes\phi,
\]
up to the original energy terms. Here \(g\) is the same exactly balanced piecewise-constant radial test, \(\phi\) is the frozen physical probe, \(W\) is the row controlling the residual, and \(\beta_g=\int\phi g\). Increasing \(\tau\) by \(\Delta\) changes the first three terms by exactly \(\Delta|\beta-\beta_g|^2\). This allows rechecking a smaller \(W\) at the new rate without paying an uncontrolled absolute price for the change in \(\tau\). In the directed re-fit, subtract \(2\Delta\beta_g\) from the linear price before rationalizing it, then replay the new gram inequality and the full support integral. The numerical choice of shift does not enter the proof. The converted packet is replayed with directed arithmetic at the new rate.

## Unrestricted coverage through \(89/100\)

The continuous inner comparison covers all D900 moment norms at most
\(.0259\) throughout \([.888,.890]\). The exterior cover above gives
strict comparison on its full complement. Thus every nonconstant
balanced width profile strictly loses to the simplex on this slab,
even in the independently centered-arc envelope. With constant
circular widths, equality in circular rearrangement forces the
three sectors with a common orientation. Combining with the previous
unrestricted interval and dimension reduction proves optimality and
uniqueness for all \(d\ge2\) and \(0<r\le89/100\), up to orthogonal
changes of coordinates, relabeling and null sets. The fixed-rate
balanced low-influence voting result follows on the same interval.
[Inner comparison](THREE_CELL_D900_INNER_0890.md)
· [Previous full interval](THREE_CELL_D900_FULL_0888.md)
· [Dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
