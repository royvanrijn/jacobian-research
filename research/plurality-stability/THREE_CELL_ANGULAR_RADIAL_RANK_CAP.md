# An inverse-Gram bound for angular probe prices

The angular Dirichlet bounds at \(.920\) and \(.950\) admit
smaller positive coefficients on the same rank-one head
coordinates. This follows by using the inverse of the finite
Gram majorant before transferring it to the angular row space.

## Inverse-Gram comparison

Let \(U\) map a finite-dimensional Euclidean space into a
Hilbert space, and write \(S=UU^*\), \(G=U^*U\). If
\(G\preceq LI+B\) with \(L>0\) and \(B\succeq0\), then
\[
 U(LI+B)^{-1}U^*\preceq I,\qquad
 S\preceq LI+U B(LI+B)^{-1}U^*.                              \tag{RC1}
\]
Indeed \(U(LI+B)^{-1/2}\) has operator norm at most one.
The second inequality follows by expanding the first
after multiplication by \(L\). This argument allows singular
\(G\). For \(B=\delta vv^{\mathsf T}\), the coefficient of
\((Uv)\otimes(Uv)\) is
\[
 \beta=\frac{\delta}{L+\delta\|v\|^2}.
\]
It replaces the coefficient \(\delta/L\) in
[RP4](THREE_CELL_ANGULAR_RADIAL_RANK_ONE.md#one-probe-from-a-weighted-gram-matrix).
The same tail estimate applies. The error for replacing the full
weighted mean by its finite counterpart is linear in \(\beta\).
Thus decreasing \(\beta\) permits the original finite variance
coefficient to be retained, and lowering \(L\) by \(.003\)
increases that coefficient by at least \(.003\) when the scaled
rank coefficient is at most its original value.

## Directed coefficients

Use the existing fixed-degree directions and their exact Gaussian
Gram enclosures. The tuples below give a verified upper ratio
\(\beta/\beta_{\mathrm{old}}\) and an optional second row with
\(.003\) more angular variance. The same ratio applies to the
squared head coefficient after finite centering, with its old
normalization.

| Correlation | Harmonic | \(L\) | \(\delta\) | Upper ratio |
| --- | ---: | ---: | ---: | ---: |
| .920 | 1 | .708 | .12809 | .804 |
| .920 | 1 | .705 | .13109 | .823 |
| .920 | 2 | .696 | .13091 | .799 |
| .920 | 2 | .693 | .13391 | .817 |
| .950 | 1 | .812 | .08563 | .834 |
| .950 | 1 | .809 | .08863 | .863 |
| .950 | 2 | .805 | .08775 | .834 |
| .950 | 2 | .802 | .09075 | .862 |

The [checker](check_three_cell_angular_radial_rank_cap.py)
verifies positive pivots and the coefficient comparisons using
directed arithmetic with the same Laguerre directions and tail.

    .venv/bin/python -B research/plurality-stability/check_three_cell_angular_radial_rank_cap.py

## Use with existing price witnesses

With the original normalization \(X(h)\) and fixed test
\(\psi\), reducing its squared coefficient from \(1\) to
\(\lambda\) improves the existing tangent comparison by exactly
\[
 -(1-\lambda)\,|X(h)-X(\psi)|^2.                           \tag{RC2}
\]
In fact the residual to which the tangent is applied changes
by \(-(1-\lambda)X^*X\). Expanding the added tangent and the
changed outside term gives the displayed difference. Both
regimes use the same width profile. This allows either a
separate deficit from the distance to the template or a
tighter secant for the smaller head quadratic, with the
corresponding affine correction \(2(1-\lambda)X(\psi)\)
and constant \(-(1-\lambda)|X(\psi)|^2\). The older intercept
still bounds its original Gaussian integral. A change to the
variance coefficient itself likewise gives the additional
term \(-\delta_\alpha B_{m,N}(h-\psi)\).

No new radial support integration is needed to change the
quadratic. A complete moment-region certificate still requires
bounds for the adjusted outside expression.
