# Positive-ray ellipsoids around an upper-right reference head

Use the order-186 D900 first two physical probes and the four
three-label phase vectors \(Z_1,Z_2,X_1,X_2\), evaluated at
\(.920\). The exact input gives the center of the fourteen
coordinates after the first physical pair. The two comparisons
hold throughout \([.892,.920]\) on the following complete
ellipsoids for every balanced width profile.

| First physical rectangle | Squared tail radius | Directed \(.920\) gain upper |
| --- | ---: | ---: |
| \([.208,.229]\times[.106,.125]\) | .00459 | \(-.0003247002\) |
| \([.227,.229]\times[.124,.125]\) | .0055 | \(-.0001268552\) |

The input also gives a finitely supported reference width law
with exact ordinary Gaussian balance. Its physical pair lies
strictly in the upper-right rectangle. In either comparison
its tail squared distance from the rational center is less than
\(1.036\cdot 10^{-17}\).

## Tail ellipsoid comparison

Write the signed price bound at \(.920\) as
\(I+\ell\cdot b+q(b)\) after the inverse-Gram improvement of the
angular terms. The two radial probes contribute
\(\sum_{i,j=1}^2\Theta_{ij}\beta_i\cdot\beta_j\), where
\(\beta_i=(x_i,y_i-x_i,-y_i)\). The weighted sine squares use
\(\alpha_1,\alpha_2\). The last six coefficients use
\(\lambda_1=.804,\lambda_2=.799\). The angular rank
linear and constant terms are shifted by expanding
\(-(1-\lambda_m)|X_m-X_m(\psi_m)|^2\).

Let \(Q_\perp\) denote the quadratic matrix on the last fourteen
coordinates. Its radial block is
\(\Theta_{22}\begin{pmatrix}2&-1\\-1&2\end{pmatrix}\),
followed by the diagonal angular coefficients, each repeated
three times. For a fixed first physical pair, let \(F_0\) be
the value of the price bound at the rational tail center and
let \(g\) be its tail gradient there. On
\(w^{\mathsf T}Q_\perp w\le R^2\), the bound is at most
\[
  F_0+R\sqrt{g^{\mathsf T}Q_\perp^{-1}g}+R^2.
\]
At fixed tail head the original outside price is convex in
the first physical pair. Its supremum over that rectangle
therefore uses the four corners. This comparison retains the
ellipsoid as one constraint.

The two continuum prices were fitted against this joint outer
support. Directed Gaussian integrals bound their original
tangent intercepts. The displayed \(.920\) bounds use those
intercepts, the directed template rank moments and the
directed four-corner maximization. The algorithm that chose
the prices and the width law is not needed for the region
verification.

## Correlation join

The full first rectangle has left reserve \(.000607\) under
the directed \(.892\) exterior price. Its right reserve
\(.000300\) leaves strict normalized scaled-chord surplus
greater than \(1.0777\cdot10^{-5}\). The upper-right first
rectangle has left reserve \(.001030\). Its right reserve
\(.000100\) leaves normalized surplus greater than
\(3.0024\cdot10^{-6}\). Both joins keep the profile and its
head condition at \(.920\) fixed.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_positive_upper_right_0920.py --full-price

[Clipped .892 comparison](check_three_cell_d900_clipped_left_0892.py)
· [Inverse-Gram angular prices](THREE_CELL_ANGULAR_RADIAL_RANK_CAP.md)
· [Piecewise scaled chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
