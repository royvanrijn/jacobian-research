# A directed one-dimensional gap and centroid rank from 0.88 to 0.97

For every \(r\in[.88,.97]\), a balanced three-label Gaussian
assignment in one dimension has stability more than \(7/1000\)
below the planar regular simplex. This holds also for fractional
assignments. For any balanced planar global maximizer \(A\)
on this band, its three-by-two matrix \(C\) of cell centroids
therefore satisfies
\[
             \lambda_{\min}(C^{\mathsf T}C)>1/32000 .
                                                               \tag{OD1}
\]
The bound uses the derivative energy in the least centroid
direction. A planar competitor at least as stable as the
simplex has Gaussian label distance greater than \(7/2000\)
from every balanced one-dimensional cylinder.

## Agreement triangles on a positive radial interpolation

Use the one-dimensional Mehler kernel against product Gaussian
measure,
\[
 M_r(x,y)=d^{-1/2}\exp\left(
            \frac{2rxy-r^2(x^2+y^2)}{2d}\right),\qquad d=1-r^2 .
\]
On \([-T,T]\), interpolate it quadratically in each variable
using the endpoints and midpoint of each cell. Use the
nonnegative Bernstein weights \((1-u)^2,2u(1-u),u^2\)
on the normalized coordinate \(u\) of a cell.
Their coefficient stencils use the two endpoint values and
the middle control \(2f_{\rm mid}-(f_{\rm left}+f_{\rm right})/2\).
Merge the endpoint weights of consecutive cells.
Add one weight for the entire exterior, with zero kernel row.
Let \(\omega_a\) be the Gaussian integral of the resulting weight
\(\psi_a\) for node \(a\). These masses sum to one.

If \(f\) is a balanced simplex-valued assignment, define
\(p_{ai}=\int\psi_a f_i\,d\gamma_1/\omega_a\) and
\[
             F_{ab}=\sum_i p_{ai}p_{bi}.
\]
Let \(K_{ab}\) be the signed kernel after applying the
two coefficient stencils to \(M_r\). Fubini gives the
interpolated agreement as \(\sum_{a,b}\omega_a\omega_b K_{ab}F_{ab}\).
No monotonicity of the stencil is required.
For every \(a,b\), \(0\le F_{ab}\le1\) and \(F_{aa}\ge1/3\).
Exact balance gives \(\sum_b \omega_b F_{ab}=1/3\).
For \(a<b<c\), the agreement events of three independent
label draws of respective laws \(p_a,p_b,p_c\) give
\[
                 F_{ab}+F_{bc}-F_{ac}\le1.                     \tag{OD2}
\]
The replay uses selected ordered triples. The diagonal
agreement may vary, as dictated by its own node law.

For an arbitrary signed price on each equality and
nonnegative price on each selected inequality, the weighted
right-hand sides plus the residual linear optimum on the
variable ranges bound the objective from above. In computing
that residual the coefficient of an off-diagonal \(F_{ab}\)
includes the two ordered objective pairs. This gives a
solver-free replay from a finite bank of integer multipliers
scaled by \(2^{32}\). The Gaussian Bernstein masses are exact
combinations of the first three Gaussian moments on each cell.
The nodes and their common cutoffs are rational.

## Absolute cubic transport error

The absolute unscaled Peano weight of quadratic interpolation
integrates to at most \(1/96\) in the evaluation variable,
as in the [cubic kernel transfer](THREE_CELL_QUADRATIC_RADIAL_INTERPOLATION.md#third-order-radial-error).
The Gaussian density ratio in a cell of length \(h\) is at
most \(e^{Th}\). The weighted \(L^1\) operator error is
therefore bounded by \(g\int |f'''|\,d\gamma_1\) on the
whole mesh, with \(g=h^3 e^{Th}/96\).

Under the exact two-variable Gaussian kernel,
\(A=\partial_x\log M_r\) and \(B=\partial_y\log M_r\)
both have marginal law \(N(0,\kappa)\), where
\(\kappa=r^2/d\), and \(\partial_x\partial_y\log M_r=r/d\).
Condition on each Gaussian coordinate to see the marginal law.
Thus the third derivative has integral of its absolute value
\[
 C_3=\kappa^{3/2}\,[8\phi(\sqrt3)+2\phi(0)] .
\]
For the mixed sixth derivative the four terms are
\(H_3(A)H_3(B)\), \(9(r/d)H_2(A)H_2(B)\),
\(18(r/d)^2 AB\), and \(6(r/d)^3\), times \(M_r\),
with Hermites scaled to variance \(\kappa\).
Their \(L^1\) sum is at most \(6(\kappa+r/d)^3\) by
Cauchy–Schwarz and the marginal Hermite norms.

Apply these errors to
\(I-I_xI_y=(I-I_x)+(I-I_y)-(I-I_x)(I-I_y)\).
The same-label assignment kernel lies in \([0,1]\), so the total
agreement increases over the interpolant by at most
\[
          4\overline\Phi(T)+2g C_3+6g^2(\kappa+r/d)^3.         \tag{OD3}
\]
The first term bounds the omitted exterior by the union bound.
The proof of (OD3) needs no regularity of an actual assignment.

The directed replays use \(T=7/2\).
Within each band use the one-dimensional upper at its right
endpoint and the simplex value at its left endpoint, by
Hermite monotonicity. The figures below are conservative
rounded lower bounds on the resulting gap.

| Correlations | Cells at right endpoint | One-dimensional gap |
|---|---:|---:|
| \([.88,.90]\) | 48 | .02517 |
| \([.90,.92]\) | 48 | .01771 |
| \([.92,.94]\) | 48 | .00725 |
| \([.94,.95]\) | 56 | .01528 |
| \([.95,.96]\) | 56 | .00818 |
| \([.96,.965]\) | 64 | .01428 |
| \([.965,.97]\) | 60 | .00863 |

The stability difference between two ordinary assignments is at
most twice their Gaussian label mismatch. In fact, the scores
paired with the signed transfer in the quadratic difference
lie in \([0,2]\) and the label transfer sums to zero.
This proves the stated distance bound.

## A centroid consequence for actual maximizers

For a balanced planar maximizer choose a unit vector \(v\).
Project each indicator \(1_{A_i}\) onto the Gaussian coordinate
\(v^\perp\). This gives a balanced fractional one-dimensional
assignment \(P1_A\). In the product Hermite expansion, every
omitted coordinate of total degree \(m\) has degree \(k\ge1\)
in direction \(v\). Its stability weight \(r^m\) is at most
\(r\) times the directional derivative weight \(kr^{m-1}\).
Consequently
\[
  S_r(A)-S_r(P1_A)\le r\,v^{\mathsf T}M_Av ,
\]
where \(M_A\) is the derivative matrix of
[(IB8)](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#a-global-matrix-bound-on-volume-flux).
For \(p_*=\phi(\Phi^{-1}(1/3))\) use the valid outward
flux constant \(\kappa_1=p_*\sqrt d/(r\sqrt{2/\pi})\) in (IB8).
The one-dimensional gap \(\Delta\) from the table then gives
\[
        |Cv|^2\ge
          \Delta\,\frac{(1-r)\kappa_1}{1-r^2\kappa_1}.
\]
On a band \([l,u]\), use \(1-u\) and \(\kappa_1(u)\) in
the numerator and \(1-l^2\kappa_1(u)\) in the denominator.
The fraction increases with \(\kappa_1\), which decreases
in the rate. The checker uses \(p_*>\phi(.431)\) from the
exact Gaussian quantile enclosure and verifies (OD1) on
every band. In particular these necessary centroid bounds
apply before any width or angular configuration hypothesis.
The planar reduction for unrestricted maximizers is
[Heilman–Tarter, Theorem 1.9](https://doi.org/10.1017/fms.2021.56).

[Directed checker](check_three_cell_one_dimensional_band.py) · [Rational triangle prices](three_cell_one_dimensional_band.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_one_dimensional_band.py
