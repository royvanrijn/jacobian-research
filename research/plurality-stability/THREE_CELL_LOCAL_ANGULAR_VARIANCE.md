# Angular variance within radial panels

The finite polar angular kernel controls variation within radial
panels in addition to the global row-weighted variance. For the 46
consecutive radial panels specified below, one can retain the
following simultaneous coefficients.

| Correlation \(r\) | Harmonic \(m\) | Global coefficient \(1-r^2\) | Additional within-panel coefficient |
| --- | ---: | ---: | ---: |
| \(.920\) | \(1\) | \(.1536\) | \(.824\) |
| \(.920\) | \(2\) | \(.1536\) | \(.828\) |
| \(.950\) | \(1\) | \(.0975\) | \(.862\) |
| \(.970\) | \(1\) | \(.0591\) | \(.895\) |

The estimates hold for arbitrary functions in the corresponding
weighted space. In the width comparison they apply to the sines of
the three widths of a single profile. They retain the global
variance used by the [angular prices](THREE_CELL_ANGULAR_RADIAL_SPECTRAL_GAP.md)
and can be added to a remaining negative angular term. All row
weights in both variances are the finite polar row through order
186.

## The exact projected-resolvent condition

Fix \(r,m\), and a finite polar order \(N\ge m\). Let \(K,D,A\) be
the finite positive kernel, its multiplication row and the Gamma
column operator from the
[signed angular form](THREE_CELL_SIGNED_ANGULAR_GAMMA_SPLIT.md#the-weighted-operator-and-its-finite-gram).
In \(\mathcal H=L^2(D\,d\nu)\), the normalized kernel is \(AA^*\).
It fixes constants. Write \(A_\circ\) for the columns projected off
the constants and \(G_\circ=A_\circ^*A_\circ\). For a finite family
\(\mathcal I\) of disjoint radial panels, let \(Q\) be the orthogonal
projection onto the functions supported in the union of the
panels with zero \(D\,d\nu\) mean on each panel. Its squared norm
is the within-panel variance
\[
  \|Qf\|_{\mathcal H}^2
   = \sum_{I\in\mathcal I}\left[
     \int_I |f|^2D\,d\nu
      -\frac{\left|\int_I fD\,d\nu\right|^2}{M_I}\right],
  \qquad M_I=\int_I D\,d\nu .
\]

Fix a global coefficient \(\alpha\in(0,1)\) and put
\(\sigma=1-\alpha\). Suppose
\(\sigma I-G_\circ\succ0\) in the column space. For
\(0<\tau\le\sigma\), the inequality
\[
 \langle f,(D-K)f\rangle_\nu\ \ge\
    \alpha\|f-\bar f\|_{\mathcal H}^2+\tau\|Qf\|_{\mathcal H}^2
 \tag{LV1}
\]
holds for all \(f\) if and only if
\[
    A_\circ^*Q A_\circ
       \preceq (\sigma/\tau-1)(\sigma I-G_\circ).
 \tag{LV2}
\]
Here \(\bar f=(\int fD\,d\nu)/(\int D\,d\nu)\).

On the centered weighted space, the remaining quadratic operator
after the global variance is \(C=\sigma I-A_\circ A_\circ^*\).
The hypothesis makes \(C\) strictly positive. The inequality
\(C\succeq\tau Q\) is equivalent by conjugation and equality of
the nonzero singular values to \(QC^{-1}Q\preceq\tau^{-1}Q\).
Inserting
\[
 C^{-1}=\sigma^{-1}
   [I+A_\circ(\sigma I-G_\circ)^{-1}A_\circ^*]
\]
and applying the same singular-value identity proves (LV2).
Constants have zero energy on both sides of (LV1).
The omitted angular polar terms are positive row-minus-kernel
forms, so the same bound applies to the full angular loss.

## Directed estimates on the whole panel family

Use zero-based indices 17 through 62 of the
[central width law](three_cell_d900_central_template_hull_0920.json).
Their endpoints are exact rational numbers in the coordinate
\(s=e^{-t}\). They fix the panels independently of the function
being tested. The column Gram correction \(E=A_\circ^*Q A_\circ\)
can be computed before global centering because \(Q\) kills constants.
For each panel \(I\) its contribution is
\[
 E_{ij}(I)=\int_I\frac{f_i f_j}{D}\,d\nu
       -\frac{\int_I f_i\,d\nu\int_I f_j\,d\nu}{M_I},
 \qquad f_j=\sqrt{c_j}\,b_j .
\]
This shares the gamma integrals of the full Gram and subtracts
one rank-one matrix per panel. The first term is enclosed in
the variable \(x=t/(1-r^2)\). The positive polynomial \(P(x)\)
in the denominator satisfies \(0\le P'/P\le r^2\) and
\(0\le P''/P\le r^4\) by termwise coefficient comparison.
The relative error from replacing \(1/P\) by its secant on a
subinterval of length \(h\) is at most
\(r^4 h^2 e^{r^2h}/4\). This scalar bound gives a Loewner
enclosure for the Gram by integration against squares of
polynomials. The replay uses subintervals of length at most
\(1/100\) for the selected panels and the established full
Gram enclosure for \(G_\circ\). Directed positive pivots
verify the two strict matrix comparisons used in (LV2).

In the diagnostic central width law, the additional first-harmonic
debits on ordinary interlacing exceed .0464 at .920, .0512 at
.950 and .0551 at .970. The second-harmonic debit at .920
exceeds .0113. In this calculation each panel contributes its
exact within-panel variance over the three-width law. The means
and second moments refer to the same width law.

## Retaining the debit in an affine price

A step template \(g\) which is constant on the selected panels
satisfies \(Qg=0\). The affine tangent to \(C\) at \(g\) thus
also bounds \(C-\tau Q\). Using it for that remainder adds
the explicit term \(-\tau\|Qf\|^2\) to the upper price. For a piecewise constant vector \(v\)
on a finer subdivision, Cauchy–Schwarz gives the linear upper
correction
\[
 -\tau\|Qf\|^2
 \ \le\ \tau\|Qv\|^2-2\tau\langle Qv,f\rangle_{\mathcal H}.
 \tag{LV3}
\]
The mean subtracted from \(v\) uses the original panel and
the exact same gamma row as the price. Each fine radial support
still maximizes over a single width triangle. This gives a
low-dimensional fit of the additional linear slopes without
exposing the panel means as outer head coordinates.


## A directed repair of the frozen central price

Apply (LV3) to the first harmonic of the previously unsuccessful
whole-ball price with original radius .035. The angular template
is constant on each of the 46 original panels. Both templates
remain the same functions on subdividing the original 77 panels
four ways in the survival coordinate. Only the linear local
probe and its fixed cost are new. The checker subtracts the
row-weighted mean of the stored probe on each original panel
using incomplete Gamma masses. It adds that exact correction to
the same pointwise width-triangle maximization, including the
width and radial secant errors.

The directed intercept drops from .094714483 to at most
.093227746. At the same ten-coordinate center, the corrected
whole ball of radius .031 has gain upper below \(-.00027\)
at .920 inside the central first rectangle
\([.172,.201]\times[.166,.196]\). The known .892 reserve
.0006994055 and the right reserve .00023 give the positive
same-profile chord for the entire band \([.892,.920]\).
This pilot lies inside the
[larger independently priced central cover](THREE_CELL_D900_CENTRAL_RECENTERED_PRICE_0920.md).
It verifies the variance repair on a frozen price without
changing its global head coefficients.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_local_variance_price_0920.py --audit-old

[Directed corrected price](check_three_cell_d900_local_variance_price_0920.py)
· [Exact price and local probe](three_cell_d900_local_variance_price_0920.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_local_angular_variance.py

[Directed Gram and variance replay](check_three_cell_local_angular_variance.py)
