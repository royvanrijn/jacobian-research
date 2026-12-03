# Balanced tilted moments for the first sine gain

The ordinary balance constraint strengthens the relative raw-moment
bound used at each stage of the priced sine comparison. It also
couples the raw moment to the vector mean in the same bound. The
calculation uses the live radial mode and retains the actual label
moments. [Priced sine support and weighted space](THREE_CELL_PROFILE_SINE_COMPARISON.md#priced-sine-support)

## The raw moment and mean ellipse

Use the stage's Hilbert space \(H=L^2(W\,dn)\), projected unit mode
\(\varphi=(P e^{-\rho^2y^2}-c)/(W\sqrt{\mathcal N})\), and
\[
 a=\langle z,\varphi\rangle_H,\quad A=|a|,\quad
 \|z\|_H^2\le(1+h^2)A^2,\quad \langle z,B\rangle_H=0,\quad B=1/W .
\]
Here \(z=p-p_*\) is the three-component vector of width deviations,
\(dn=2y e^{-(1-\rho^2)y^2}dy\), and the last equality is ordinary
balance in each label. The first tilted law has density
\(w_1=2y e^{-\rho^2y^2}/\sqrt\pi\) against \(dn\).
Write \(w=w_1/W\), \(R=\langle z,wz\rangle_H\), and
\(\mu=\langle z,w\rangle_H\). Take a price
\(\lambda>\operatorname{ess\,sup}w\). Use the inner product
\[
 [f,g]_\lambda=\big\langle f,(\lambda-w)^{-1}g\big\rangle_H
\]
on the three probes \(B,\varphi,w\).
First remove the \(B\) component in this inner product.
Write \(G\) for the resulting two-by-two Gram matrix on the
other two probes. Put
\[
 \Lambda=\lambda(1+h^2)-G_{11}^{-1},\qquad
 \chi=G_{12}/G_{11},\qquad
 v=G_{22}-G_{12}^2/G_{11}.
\]
If \(G_{11},v>0\), then the same radial profile satisfies
\[
 R+\frac{|\mu-\chi a|^2}{v}\le \Lambda A^2.                      \tag{TR1}
\]
The bound \(R\le\Lambda A^2\) uses only the first entry \(G_{11}\).
Both inequalities hold for real or vector widths with the indicated
modal and balance moments.

Indeed in the inner product with density \((\lambda-w)W\),
the minimum squared norm with the given balance, modal
moment and tilted mean is
\(\sum_i(a_i,\mu_i)G^{-1}(a_i,\mu_i)^{\mathsf T}\).
The representing function for \(\langle z_i,f\rangle_H\)
in that inner product is \((\lambda-w)^{-1}f\).
Projecting onto these representing functions gives the
minimum and the Schur completion of its square is
\(A^2/G_{11}+|\mu-\chi a|^2/v\).
The original vector has squared norm
\(\lambda\|z\|_H^2-R\), which is at most
\(\lambda(1+h^2)A^2-R\). This proves (TR1), preserving
the ordinary balance projection before the mean estimate.

## Directed quadrature and cover reduction

On \(y<10\), \(W=yQ(y)e^{-\rho^2y^2}/4\), so the common
denominator in the Gram integrals is
\[
 \lambda W-w_1=y e^{-\rho^2y^2}
                      \left(\frac{\lambda}{4}Q(y)-\frac2{\sqrt\pi}\right).
\]
Its reduced polynomial is positive once its constant term
and the other row coefficients pass the directed sign checks.
The factor \(y\) cancels against \(dn\). Each integral is a linear
combination of six integrals of polynomial-exponential numerators
against this common reduced denominator. The checker uses midpoint
quadrature with an enclosure of each second derivative on its whole
panel. On the flat exterior, \(w_1\) decreases after \(y=10\) and
\(\lambda W-w_1\) has a positive uniform lower bound.
Absolute monomial tail moments use incomplete gamma integrals.

For a proposed lower amplitude cut \(A_0\), the entire region
\(0\le A\le A_0\) satisfies \(R\le\Lambda A_0^2\).
A global raw cap and the stage's mean bound are also retained.
When using the mean-capped sine comparison, divide the remaining
range of \(R\) into closed intervals. On each, with left endpoint
\(R_-\), the triangle inequality and (TR1) give
\[
 |\mu|\le|\chi|A_0+\sqrt{v(\Lambda A_0^2-R_-)} .
\]
Here the square root uses an upper enclosure and an interval is
irrelevant if its left endpoint exceeds \(\Lambda A_0^2\).
Combine this estimate with the other mean caps and apply
the coupled sine gain to the same interval.
[Global coupled sine gains](THREE_CELL_COUPLED_SINE_FLOOR.md)
· [Mean-capped comparison](THREE_CELL_MEAN_CAPPED_SINE_FLOOR.md)

If the resulting lower cut is higher than the start of a
priced support, intersect every old box with the higher physical
amplitudes and rescale into the unit domain by exact rational
arithmetic. The complementary part is handled by the new low
branch. The old boxes retain their price witnesses. The checker
replays each surviving witness and verifies disjoint interiors
and total volume of the rescaled boxes.

## Replay at the stronger \(31/40\) anchor

The two examples use the actual stage inputs in the existing
[stronger-reserve comparison](THREE_CELL_PROFILE_SINE_LARGER_RESERVE.md).
The first two columns are directed upper bounds on \(R/A^2\).
The old column is \((1+h^2)\operatorname{ess\,sup} w\)
with the original coefficient bound. Only the small-amplitude
branch and the price cover are changed in this calculation.

| Stage | Old upper bound | Resolvent upper bound | New low cut | Priced boxes before and after |
|---:|---:|---:|---:|---:|
| 25 | \(4.238\) | \(2.534\) | \(0.18\) | 501, 468 |
| 36 | \(3.835\) | \(2.155\) | \(0.19\) | 346, 198 |

All retained priced boxes and the analytic boxes replayed. The
example verifies a cheaper support for the same two directed gains
at the established anchor. It supplies no wider interval by itself.

[Directed resolvent](three_cell_sine_tilted_resolvent.py)
· [Reduced cover checker](check_three_cell_tilted_resolvent_sine.py)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_tilted_resolvent_sine.py --covers
~~~
