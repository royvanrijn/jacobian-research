# Direct D900 comparison between the central and eastern regions through .920

For the two physical D900 probes, write the centered label moment vectors
as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels by the first moment
vector and keep that order at the second probe. If the first head lies in
\[
                  [.208,.230]\times[.140,.196],
\]
then its aligned-arc gain is strictly negative throughout
\([.892,.920]\). This covers every balanced width law, all compatible
second heads and all ordinary angular arrangements.
[Physical probe definitions](THREE_CELL_D900_JOINT_MOMENT_0920.md).

This rectangle meets the central comparison at \(x_1=.208\), the eastern
comparison at \(x_1=.230\), and the complete upper strip at \(y_1=.196\).
[Central column](THREE_CELL_D900_WEST_FLANK_0920.md#a-complete-first-moment-column)
· [Eastern comparison](THREE_CELL_D900_EAST_LINK_0920.md)
· [Upper strip](THREE_CELL_D900_NORTH_ATLAS_0920.md).

Together with the first-ray comparison, this covers every feasible first
head with \(x_1\in[.212,.229]\). The label order gives
\(y_1\ge x_1/2\ge.106\). The first ray and its upper bridge cover
\(y_1\in[.106,.140]\), the comparison here covers \([.140,.196]\),
and the upper strip and binary cap cover \(y_1\ge.196\).
[Complete first ray](THREE_CELL_D900_ADAPTIVE_PRICE_COVER_0920.md)
· [Upper first-ray bridge](THREE_CELL_D900_NORTH_POSITIVE_0920.md)
· [Binary cap](THREE_CELL_D900_BINARY_CAP.md).

## Directed comparison

The checker uses ordered first-head support and common prices. Divide
the two first axes into four and five intervals. Each of the twenty first
rectangles uses sixteen conditional affine cuts for the second probe,
with balance imposed by linear prices integrated against the whole
Gaussian radial measure. Subdivide each second polygon by interior
grid lines of spacing \(.012\). The receipt covers all 13,021 nonempty
products.
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The checker evaluates the convex joint-head comparison at each product
vertex and includes the shared radial and angular Gram correction for
mixtures of continuum prices. A separate .892 bound at each first
vertex pays the squared-rate chord debit. Each endpoint allows
\(10^{-6}\) for the polar value error. The worst upper after all these
charges is below \(-2.11385\cdot10^{-5}\).

[Exact witnesses](three_cell_d900_central_east_full_0920.json.xz)
· [Directed checker](check_three_cell_d900_central_east_full_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_east_full_0920.py --jobs 6
~~~
