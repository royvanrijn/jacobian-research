# A fixed-probe local comparison on \([0.88,0.90]\)

For the fixed degree-80 radial probe pair of the wide comparison,
let \(B_{ji}=\int z_i\varphi_j\,d\nu\), \(z=p-p_*\), and
\(s=|B|_F\). On the entire closed band \([.88,.90]\), one
directed phase price proves \(X_r(p)\le-s^2/1000\) for every
balanced width profile with \(0<s\le1/4000\).
At \(s=0\) the sharp diagonal and strict radial coefficient
exclude every nonconstant profile. The widths can reach any
point of the label simplex.

Use the same lower diagonal row \(d_{.88}\) on all rates and a
fixed \(2\times2\) penalty matrix \(\Theta\).
Monotonicity of the radial Hermite squares and a reciprocal-weight
Gram test at \(r=.90\) give
\[
 Q_r(z)\le \operatorname{tr}(B^{\mathsf T}\Theta B)
               +c\int d_{.88}(t)|z|^2\,d\nu(t),\qquad c<.95012 .
\]
The two probes are physical polynomials in \(t\), independent
of the comparison rate.

## Transporting the phase test

Put \(d=1-r^2\), \(t=du^2\), and \(w=ru\).
In the coordinate \(u\), every tilted radial law of polar
degree \(n\) becomes the square root of the unit-scale
Gamma law of shape \(1+n/2\). Thus the step test \(Z(u)\),
its covariance and the signed variance correction can be
kept fixed over the full band. In the notation of (DV1) the
pointwise coefficient is
\[
 b_n(r)\frac{d\mu_n}{d\nu}(du^2)
      =\frac{2^n\Gamma(1+n/2)}{n!}\, w^n e^{-w^2}.
\]
After dividing the loss by \(v=\min(u,1)\), the monomial
\(w^n\) becomes \(r w^{n-1}\) on \(u\le1\).
This gives a nonsingular coefficient at the origin.

For the signed variance factor \(W_n\) use the exact normalization
\(\int(1-W_n)^{-1}\,d\mu_n=1\). The matrix
\[
 M_n=\int(1-W_n)ZZ^{\mathsf T}\,d\mu_n
             -\left(\int Z\,d\mu_n\right)
              \left(\int Z\,d\mu_n\right)^{\mathsf T}
\]
is positive semidefinite by weighted Cauchy–Schwarz on each
linear combination of the two test functions. In the constant
quadratic part of the price, bound \(b_n(r)\) above on each
correlation interval before multiplying by \(M_n\).
The only possible interior maximum is at \(r=\sqrt{n/(n+2)}\).

Use the exact probe and balance identities in the fixed-rate
matrix comparison. The checker retains phase degrees \(n\le56\)
and modes \(m\le20\). It keeps every harmonic of the first 56
degrees of the diagonal, so (DV7) allows the omitted degrees to
be dropped. The lower sharp row is increasing, which encloses
its physical argument \(t=du^2\) at the panel corners.
In the integral of each positive semidefinite pointwise support
matrix, bound the radial density \(2du e^{-du^2}\) above by
\(2d_{\max}u e^{-d_{\min}u^2}\), where the subscripts denote the
extremal \(d\) values on the rate interval. Small-width Taylor
bounds and the rounding of large widths use the fixed-rate
matrix comparison. Beyond \(u=8\) the test shape vanishes,
the retained gamma coefficients decrease, and the remaining
polynomial pressure tail is integrated in physical \(t\).

The cover has 17 adjoining closed intervals. After reserving
\(s^2/1000\), the smallest positive pivot exceeds \(.01167\).

[Checker](check_three_cell_d950_wide_small_pressure.py)
· [Fixed scaled phase input](three_cell_d950_wide_small_pressure.json)
· [Fixed radial directions](three_cell_radial_angular_d950_wide.json)
· [Fixed-rate matrix pressure](THREE_CELL_D950_MATRIX_PRESSURE.md)
· [Degreewise diagonal sign](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d950_wide_small_pressure.py
