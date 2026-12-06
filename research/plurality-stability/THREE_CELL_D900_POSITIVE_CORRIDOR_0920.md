# Positive-ray corridors from interpolated prices

Use the order-186 D900 head \(b=(x_1,y_1,h)\), with fourteen
tail coordinates \(h\) evaluated at \(.920\). The source is
the first [corner price](THREE_CELL_D900_POSITIVE_CORNER_0920.md),
with first rectangle \([.208,.209]\times[.124,.125]\)
and tail center \(h_0\). The two destinations use the
[upper-right and full-ray prices](THREE_CELL_D900_POSITIVE_UPPER_RIGHT_0920.md)
with their common tail center \(h_1\).

At each \(\lambda\in[0,1]\), interpolate the two first
rectangles and the center \(h_\lambda=(1-\lambda)h_0+\lambda h_1\).
Every balanced profile whose first head belongs to the interpolated
rectangle and whose tail displacement \(w=h-h_\lambda\) obeys the
bound below has strict aligned-arc comparison throughout
\([.892,.920]\).

| Destination first rectangle | Transverse \(w^{\mathsf T}Q_\perp w\) upper | Directed \(.920\) gain upper |
| --- | ---: | ---: |
| \([.227,.229]\times[.124,.125]\) | .0034 | \(-.0003722416\) |
| \([.208,.229]\times[.106,.125]\) | .0029 | \(-.0003987170\) |

## Interpolation of prices and templates

The endpoint prices use the same radial and angular residual
operators and the same outside quadratic \(q\). In the
sharpened rank normalization, write their bounds as
\[
  I_i + \ell_i\cdot b+q(b),\qquad i=0,1.
\]
Let \(G_i\) be the radial and angular step tests of the price.
Their tangent constants are the corresponding squared norms for
the common positive form \(R\).
The exact pointwise price integral is convex in the remaining
linear data. Interpolating the linear prices and tests therefore
gives the valid bound
\[
 (1-\lambda)I_0+\lambda I_1
 -\lambda(1-\lambda)C+
 \big((1-\lambda)\ell_0+\lambda\ell_1\big)\cdot b+q(b),
 \qquad C=\langle G_1-G_0,R(G_1-G_0)\rangle.
\]
Here the \(I_i\) are the checked upper intercepts after the
inverse-Gram constant shift. The decrement comes from the
quadratic identity for the norm of the interpolated test.

The replay checks that the two prices have the same radial
row, physical quadratic and angular normalization. For the
radial part of \(C\) it uses the positive row form from the
[shared residual comparison](THREE_CELL_D900_POSITIVE_RADIAL_RESIDUAL_0920.md).
For the angular part it retains all eighteen step tests and
polar degrees through 186. The omitted terms are positive
variances. The finite-row variance and the rank corrections
are evaluated with their original normalization. The resulting
Gram lower bounds are \(.00184439904\) for the upper-right
destination and \(.00193284862\) for the full destination.

## Uniform comparison along the corridor

At each of the four matched first corners, let \(b_0,b_1\)
be the endpoint heads and \(d=b_1-b_0\). At the interpolated
head, the quadratic interpolation coefficient is
\[
  K=-q(d)-(\ell_1-\ell_0)\cdot d-C .
\]
The dual \(Q_\perp^{-1}\)-norm of the tail gradient at the
interpolated center is at most the interpolation of the two
endpoint norms. For a transverse radius \(r\), add \(r^2\)
and \(r\) times this norm bound. The resulting upper bound
is a quadratic in \(\lambda\), so its exact maximum is
computed from the endpoints and its possible interior vertex.
Convexity in the first physical head then supplies the
whole interpolated rectangle. The \(.892\) reserve \(.000607\)
on the first rectangle and \(.920\) reserve \(.000300\)
give strict scaled-chord surplus above \(1.0777\cdot10^{-5}\).

The first corridor also contains head points outside the
previous upper-right residual-radius condition. At
\(\lambda=1/4\), take first pair \((.213,.1245)\) and
transverse displacement \(-.7(h_1-h_0)\). Its transverse
squared norm is below \(.003339\), and its squared distance
from \(h_1\) exceeds \(.0143\). This verifies a geometric
extension of the head region. No attainment claim is needed
for the comparison on any balanced profile in that region.

## A balanced reference in the added region

For the common interpolation fraction \(1/8\), take the mixture
of the exact balanced upper-left law supplied here and the
upper-right law in the existing packet. Its first head is
strictly within the interpolated rectangle and between the two
old corner rectangles. Its transverse squared distance is less
than \(4.193\cdot10^{-15}\), and its squared distance from the
constant upper-right tail center exceeds \(.00521602\).
Thus the earlier full-first-box ellipsoid of squared radius
\(.00459\) does not contain this head.

Both shared-residual conditions fail strictly for this same
law. With the full-first-box upper-right price, its radial
projection ratio in (RR1) is below zero and its joint projection
ratio in (RR4) is below zero. The checker verifies the ratios
using the polarization identity and the nonnegative Gaussian
variance tail of each angular residual.

The finitely supported law on each panel can be approximated
by deterministic widths. Subdivide each panel in survival
coordinates into equal blocks and split each block in the same
proportions as the law. This preserves the ordinary Gaussian
balance exactly. For a finite family of integrable test functions,
subtract their block averages and use convergence in
\(L^1\) of the corresponding block averages. The moments,
the two linear residual projections, and the head norm all
converge. Since the inequalities above are strict, sufficiently
fine subdivision gives balanced ordinary width profiles in
the added region.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_positive_corridor_0920.py --full-prices

The endpoint prices are read from their existing exact packets.
The additional width-law input supplies the attained-scope check.
