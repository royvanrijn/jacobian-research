# Positive-ray comparison at the upper-left first-head corner

Take \(x_1\in[.208,.209]\) and \(y_1\in[.124,.125]\)
in the physical D900 head. The remaining fourteen coordinates
are the second physical pair \((x_2,y_2)\), the two three-label
weighted sine means \(Z_1,Z_2\), and the two three-label
rank-one moments \(X_1,X_2\). Use polar order 186 and evaluate
these coordinates at \(.920\). Their rational centers are
listed in the directed input.

The aligned-arc stability is strictly below the simplex value
throughout \([.892,.920]\) if the head belongs to one of the
following three regions.

| Region | Restriction on the fourteen coordinates | Directed \(.920\) gain upper |
| --- | --- | ---: |
| First box | Half-widths \(.054,.032,.018\) on the physical pair, sine means, and rank-one moments, respectively | \(-.0005753\) |
| Second box | Half-widths \(.053,.026,.019\) on the same groups | \(-.0010546\) |
| Ellipsoid | \(\mathcal Q(w)\le .0036\) for the displacement \(w\) from the same rational center | \(-.0005797\) |

The two boxes lie in the positive low ray. The ellipsoid comparison
also applies wherever its head condition holds in the specified
first-head corner.

## Directed comparison

The signed price gives
\[
 I+\ell\cdot b+q(b)
\]
for the gain at \(.920\). The radial part of \(q\) is the
positive two-probe form
\(\sum_{a,b}\Theta_{ab}\,\beta_a\cdot\beta_b\), where
\(\beta_a=(x_a,y_a-x_a,-y_a)\).
The angular part uses the retained variance coefficients
\(\alpha_1,\alpha_2\) on \(Z_1,Z_2\).
The inverse-Gram bound replaces each old rank square by its
coefficient \(\lambda_1=.804\) or \(\lambda_2=.799\), after
adding the linear term \(2(1-\lambda_m)X_m(\psi_m)\)
and the constant \(-(1-\lambda_m)|X_m(\psi_m)|^2\).
The checker uses directed Gaussian integrals for the template
rank moments and for the price intercepts.

On either box, maximize the radial convex quadratic at its
sixteen vertices. The angular quadratic is separable, so its
maximum uses the two endpoints of each interval. For the
ellipsoid let \(Q_\perp\) be the matrix of the residual quadratic
on the last fourteen coordinates. Its first block is
\(\Theta_{22}\begin{pmatrix}2&-1\\-1&2\end{pmatrix}\).
The other entries are the positive diagonal coefficients
\((\alpha_1,\alpha_2,\lambda_1,\lambda_2)\), each with three
labels. Thus \(\mathcal Q(w)=w^{\mathsf T}Q_\perp w\).
For a fixed first pair, write the outside form at the center
as \(F_0\) and its last fourteen derivatives as \(g\).
On \(w^{\mathsf T}Q_\perp w\le R^2\) its value is at most
\[
 F_0+R\sqrt{g^{\mathsf T}Q_\perp^{-1}g}+R^2.
\]
At fixed tail head the original outside form is convex in
the first physical pair. It suffices to check the four first
corners. The numerical fit only supplied the price coefficients
and the centers. These comparisons cover the complete stated
regions.

The clipped .892 price has reserve \(.0003919\) on the first
rectangle. With reserve \(.000500\) at .920, the directed
piecewise squared-rate chord gives strict normalized surplus
above \(2.2349\cdot10^{-5}\) for the same profile. The head
condition at .920 stays fixed during this interpolation.

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_positive_corner_0920.py --full-price

[Clipped .892 comparison](check_three_cell_d900_clipped_left_0892.py)
· [Inverse-Gram angular prices](THREE_CELL_ANGULAR_RADIAL_RANK_CAP.md)
· [Piecewise scaled chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
