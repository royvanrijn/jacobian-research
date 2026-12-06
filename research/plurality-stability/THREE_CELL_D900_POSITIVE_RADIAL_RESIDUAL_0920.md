# Retaining a radial residual in the upper-right .920 comparison

The two [upper-right price ellipsoids](THREE_CELL_D900_POSITIVE_UPPER_RIGHT_0920.md)
extend to larger ellipsoids when a single additional radial moment is
measured. Use the same tail centers and positive quadratic
\(\mathcal Q_\perp\) as in those price comparisons. For the corresponding
price and residual direction defined below, impose
\[
  \langle u,R_0(z-g)\rangle\ \ge\ \frac34\,\langle u,R_0u\rangle .
  \tag{RR1}
\]
Here \(z=p-(1/3,1/3,1/3)\) is the same centered width profile in the
original price. The following regions then give a strict comparison on
all of \([.892,.920]\).

| First physical head at .920 | Upper bound on \(\mathcal Q_\perp\) | Lower bound on \(\langle u,R_0u\rangle\) | Sufficient .920 deficit |
| --- | ---: | ---: | ---: |
| \([.208,.229]\times[.106,.125]\) | .0088 | .00893463 | .000300 |
| \([.227,.229]\times[.124,.125]\) | .0102 | .00898561 | .000100 |

## The radial square and its projection

Write \(d_*\) for the fine lower radial row and let \(c,e,\Theta\)
be the radial diagonal, tail allowance and physical head form of the
price. On each balanced label coordinate set
\[
 R_0=(c-e)M_{d_*}
 -\sum_{n=1}^{64}r^{2n} L_n\otimes L_n
 +\sum_{a,b}\Theta_{ab}\,\phi_a\otimes\phi_b,\qquad r=.920 .
\]
The inner product is in ordinary radial Gaussian measure, \(M_{d_*}\)
denotes multiplication, and \(\phi_a\) are the two fixed physical
probes. The [inverse-Gram comparison](THREE_CELL_D900_JOINT_MOMENT_0920.md)
shows \(R_0\succeq 0\) on balanced coordinates. The checker repeats
its finite matrix and tail test with the lower row used in the
price integral. The step coefficients in the template's fixed
cost were computed at a higher precision. The replay compares
them directly to verify that this cost encloses the same-row
template cost.

The radial completion for the original price replaces
\(-\langle z,R_0z\rangle\) with
\(-2\langle g,R_0z\rangle+\langle g,R_0g\rangle\).
The difference is exactly \(\langle z-g,R_0(z-g)\rangle\).
Retaining the difference while taking the same pointwise width
maximum therefore gives
\[
 S^{\rm arc}_{.920}(p)-S_{.920}(T)
 \le U_{\rm price}(p)-\langle z-g,R_0(z-g)\rangle .
 \tag{RR2}
\]
The existing sharp angular correction is unchanged in this identity.
The price intercept already encloses the radial and angular linear
costs, including their rounding and tails.

Let \(z_*\) be the step function of mean centered widths of the
rational balanced reference law included in the ellipsoid packet.
Define \(u=z_*-g\) for each price, on the common refinement of the
two step grids. The direction is exactly balanced. Put
\(C=\langle u,R_0u\rangle>0\). Cauchy–Schwarz for the positive form
gives
\[
 \langle z-g,R_0(z-g)\rangle
 \ge \frac{\langle u,R_0(z-g)\rangle^2}{C}.
 \tag{RR3}
\]
Thus (RR1) supplies an additive charge \(9C/16\) in (RR2).
This is a fixed affine moment restriction on the profile. It is
satisfied with value \(C\) at the mean radial reference.
The same proof with any positive threshold \(\lambda C\) yields
charge \(\lambda^2 C\). The radial operator and test direction can
be computed before tackling the remaining width support problem.

## One projection across the radial and angular blocks

The two angular residuals can be included in the same Gram charge.
Set \(A_m(t)=\sin(m\pi p(t))-\sin(m\pi/3)\mathbf1\)
componentwise for \(m=1,2\). Use \(K_m\) for the scaled full polar
kernel, with row \(D_m=K_m1\), and \(D_{m,186}\) for its finite row.
Let \(b_m=D_{m,186}/\sqrt{\int D_{m,186}}\), let \(x_m\) be
the centered rank probe, and write \(\alpha_m\) for the verified
variance coefficient. The angular operators after the sharpened
rank correction are
\[
 R_m=M_{D_m}-K_m-\alpha_m M_{D_{m,186}}
      +\alpha_m b_m\otimes b_m+\lambda_m x_m\otimes x_m,\qquad
 (\lambda_1,\lambda_2)=(.804,.799).
\]
They are positive by the [angular rank proof](THREE_CELL_ANGULAR_RADIAL_RANK_CAP.md).
The outside coefficient change from \(1\) to \(\lambda_m\)
and its template adjustment already account for
\((1-\lambda_m)|X_m(A_m)-X_m(\psi_m)|^2\).
The residual remaining in (RR2) is therefore the positive
form for \(R_m\) on \(A_m-\psi_m\), where \(\psi_m\)
is the angular template stored in the price.

Write \(F=(z,A_1,A_2)\), \(G=(g,\psi_1,\psi_2)\), and \(R=R_0\oplus R_1\oplus R_2\)
with the forms summed over the three labels. Let \(F_*\) consist of
the radial mean and the two mean centered sines of the same
rational step law, and take \(U=F_*-G\).
The same price upper bounds the gain after subtracting
\(\langle F-G,R(F-G)\rangle\).
Consequently one linear restriction
\[
 \langle U,R(F-G)\rangle\ge\tfrac34 C_{\rm joint},
 \qquad C_{\rm joint}=\langle U,RU\rangle
 \tag{RR4}
\]
pays \(9C_{\rm joint}/16\). This gives the following additional
regions throughout \([.892,.920]\).

| First physical head at .920 | Upper bound on \(\mathcal Q_\perp\) | Lower bound on \(C_{\rm joint}\) | Sufficient .920 deficit |
| --- | ---: | ---: | ---: |
| \([.208,.229]\times[.106,.125]\) | .0129 | .01687008 | .000300 |
| \([.227,.229]\times[.124,.125]\) | .0148 | .01685539 | .000100 |

The finite polar sum uses incomplete Gamma panel integrals. The
omitted terms in the norm of \(U\) are the nonnegative variances
for the omitted kernels, so the finite sum gives a lower bound
without a truncation allowance. Positivity in the projection
inequality is that of the full operator. The single condition
(RR4) keeps the radial and both harmonic responses on the same
width profile. The radial-only half-space (RR1) can also be used
on its own.

## Directed replay

The checker evaluates the multiplication term in \(C\) by exponential
and incomplete Gamma integrals on intersections of the radial steps.
It evaluates the Laguerre terms by antiderivatives, verifies positivity
of the inverse-Gram matrix and applies the same ellipsoid upper
calculation as the original price. The checked lower bounds on \(C\)
give the endpoint deficits in the table. The [.892 single-price
bounds](THREE_CELL_D900_RECENTER_0920.md#a-single-892-price-strengthens-the-whole-ray-join)
and the squared-rate chord apply to the same width profile.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_positive_radial_residual_0920.py --full-price

The [upper-right packet](three_cell_d900_positive_upper_right_0920.json.xz)
supplies the step directions and verified prices. The remaining cover
includes profiles outside these ellipsoids and profiles below their
respective projected residual thresholds.
