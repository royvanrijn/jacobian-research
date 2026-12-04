# Certified high-correlation regions of radial and angular moments

The regular simplex has strictly greater stability than the
aligned-arc bound for every balanced width profile in the
following certified regions. All quantities defining a region
are frozen at \(r_0=19/20\), even when evaluating a different
correlation \(r\).

| Retained angular means | Halfwidth of each radial coordinate | Halfwidth of each angular coordinate | Deficit at \(r_0\) greater than | Whole correlation band |
| --- | ---: | ---: | ---: | ---: |
| Four minimum-density groups | \(1/100\) | \(1/16\) | \(.00117\) | \([.9488,.9508]\) |
| Two spectral groups | \(1/100\) | \(1/16\) | \(.00117\) | \([.9488,.9508]\) |
| Four minimum-density groups with joint offset prices | \(1/50\) | \(1/5\) | \(.014\) | \([.88,.959]\) |

The two rows with halfwidth \(1/16\) describe regions in different
angular coordinates. Each uses the same center for the four
radial coordinates \((\beta_{j1},-\beta_{j3})_{j=1,2}\).
The offset centers, shared degree-80 radial probes and all prices
are in the [exact input](three_cell_phase_block_cells.json).
The region for the last row has positive distance from the local
radial origin. The comparisons use every width in the label
simplex, including the faces, in their pointwise support.

[Angular variance forms and exact reference mixtures](THREE_CELL_HIGH_ANGULAR_VARIANCE.md)
· [Sharp radial row and moment compression](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md)
· [Full aligned comparison through \(22/25\)](THREE_CELL_COMPLETE_POLAR_BAND_080.md)

## A price comparison with shared means

Use \(h_m(t)=\sin(m\pi p(t))\) componentwise and \(E_m=2V_m(h_m/(m\pi))\)
as in (HV1). Here we retain the phase forms with polar degree at
most 190. For the first mode let \(\kappa_g\) be the reserve
measures from (HV4) or (HV5), with all their weights included.
Put \(M_g=\int d\kappa_g\) and \(b_g=M_g^{-1}\int h_1\,d\kappa_g\).
All reserve terms lie in the retained phase head.

Subtract \(\sum_g\operatorname{Var}_{\kappa_g}\) from the first
phase form, where the variance is unnormalized. The residual
form \(E_1^+\) is positive semidefinite by the variance
comparison. For any phase test \(\psi\), its lower bound is
\(E_1^+(h_1)\ge 2B_1^+(h_1,\psi)-E_1^+(\psi)\).
For the other retained modes apply the same polarization
inequality to the original forms. Retain the reserved part through
\[
 -\operatorname{Var}_{\kappa_g}(h_1)
 =-\int |h_1-c_g|^2\,d\kappa_g+M_g|b_g-c_g|^2 .
\]
This sign allows the joint width support to retain a negative
square, with a separate correction depending only on the common
mean. A linear price \(\lambda_g\) on the mean adds
\(-\int\lambda_g\cdot(h_1-h_{1,*})\,d\kappa_g\) inside the width
optimization and \(M_g\lambda_g\cdot(c_g-h_{1,*})\) to its
constant. Restoring equality at the actual mean adds
\(M_g\lambda_g\cdot(b_g-c_g)\) to the moment correction.
Here \(h_{1,*}\) is the constant at equal widths.

Verify the annular radial energy bound (SD5) using its reciprocal
Gram matrix. Add the balance and radial probe price identities.
What remains is a common pointwise maximum over the three
widths, integrated over radius. For \(t\le11/2\) it keeps the
exact angular diagonal through polar degree 176, retaining all
angular modes of each such degree. The later diagonal degrees
are nonnegative losses by (DV7). Beyond the switch at \(11/2\)
use (SD2). The pointwise maximum uses dependent rounding to a
width grid with the sum of widths preserved, with a directed
curvature charge. Integrate the upper secants in \(\sqrt t\)
against the radial Gaussian measure, again with a directed
curvature bound. For \(t>16\) the nonpositive diagonal minus
row term can be discarded. The checker bounds the remaining
polynomial and phase-response integrals there by Gaussian and
gamma tails.

The resulting comparison at \(r_0\) is a quadratic function of the
actual radial and angular means. With \(A\) the integrated upper
bound including constants and \(\eta_j\) the radial prices, it is
\[
 X_{r_0}(p)
 \le A+\sum_j \big(\tau_j|\beta_j|^2+\eta_j\cdot\beta_j\big)
       +\sum_g M_g\big(|b_g-c_g|^2+\lambda_g\cdot(b_g-c_g)\big).
 \tag{HM1}
\]
Complete the squares, first centering each \(\eta_j\) in the label
plane. For the angular correction use an upper endpoint of \(M_g\)
on its nonnegative square and a lower endpoint on the subtracted
constant. This gives a rational upper ellipsoid in moment space.
It bounds the full product region by the maxima of these squares
on the displayed intervals, intersecting each angular coordinate
with \([0,1]\). The same ellipsoid can be used to exclude any
other region on which its upper quadratic is negative. Its
scope is for the same probes and reserve measures.

## Transport with fixed moments

Let \(E_A(r)=S_r(A)-1/3\), where \(A\) denotes the three individually
aligned centered-arc indicators. These functions need not be
disjoint. Their integrals are \(1/3\) each and their squared
norms sum to one. Hence the Hermite expansion of \(E_A\) has
nonnegative weights with sum \(2/3\), exactly as for an ordinary
balanced partition. Write \(E_T(r)\) for the corresponding
quantity for the regular simplex. Both \(\log E_A(r)\) and
\(\log E_T(r)\) are convex as functions of \(\log r\), by Hölder's
inequality for the positive power series.

Suppose (HM1) bounds \(E_A(r_0)\) by \(C=E_T(r_0)-\delta\).
On \(r<r_0\), the nonconstant degrees start at one, so
\(E_A(r)\le Cr/r_0\). On \(r>r_0\) use the Parseval endpoint:
\[
 E_A(r)\le \frac23\left(\frac{3C}{2}\right)^{\log r/\log r_0}.
 \tag{HM2}
\]
The replay compares these upper functions with \(E_T\).
On the small left band \(E_T'(r)\) is at least the derivative
at its low endpoint. On the right band the derivative of
(HM2) is bounded below using \(C\), the right endpoint and
\(\log(3C/2)/\log r_0>0\). Comparing with the simplex derivative
encloses the worst difference at the appropriate endpoint.

For the larger deficit, use the proved aligned comparison
\(E_A(a)\le E_T(a)\) at \(a=22/25\).
The tangent at \(\log a\) lies below \(\log E_T(e^x)\).
If
\[
 C<E_T(a)(r_0/a)^{aE_T'(a)/E_T(a)},
\]
the chord upper bound for \(\log E_A(e^x)\) is strictly below
that tangent for \(\log a<x\le\log r_0\). The replay verifies
this endpoint inequality with slack greater than \(.00192\) in
energy. At \(r=a\), strictness follows from the proved aligned
comparison and the nonzero radial moments in the covered region.
From \(r_0\) to \(.959\), (HM2) gives a uniform deficit greater
than \(.001\) there. This yields a continuous exclusion band
for the whole displayed joint moment region.

[Directed moment-region checker](check_three_cell_phase_block_cells.py)
· [Exact price bank](three_cell_phase_block_cells.json)
· [Directed spectral transport](check_three_cell_phase_rate_transport.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_phase_block_cells.py

The checker can export the rational upper quadratics using
the optional --output argument. Unrestricted optimality above
\(.88\) requires a cover of the rest of the feasible moment
domain, or a further structural comparison.
