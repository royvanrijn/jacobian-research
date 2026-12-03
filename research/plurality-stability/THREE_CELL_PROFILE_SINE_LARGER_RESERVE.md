# Relative radial deficit at \(31/40\)

The corrected comparison proves relative aligned-arc deficit with
reserve \(1/500\) at the exact rate \(\rho=31/40\). Together with the
[ordinary reserve at \(39/50\)](THREE_CELL_PROFILE_SINE_78.md) and
the [reflected curvature comparison](THREE_CELL_SHARP_REFLECTED_CURVATURE.md),
this gives balanced three-cell simplex optimality and uniqueness
throughout \([31/40,39/50]\).

For a fixed balanced radial width profile \(p\), write \(z=p-p_*\)
and let \(X_\rho\) be its aligned-arc gain over the constant simplex
widths. Set \(d=1-\rho^2\), and use the initial lower row for \(H_0\).
At any modal stage \(s\), the same profile satisfies
\[
 X_\rho/d\le \mathcal Q_s(z)-(2-\tau)\|z\|_{H_s}^2,
 \qquad W_s\ge W_0.
\]
Assuming \(X_\rho/d\ge-\delta\|z\|_{H_0}^2\), where
\(\delta=1/500\), implies
\[
 \mathcal Q_s(z)\ge(2-\tau-\delta)\|z\|_{H_s}^2.
\]
The replay uses this lower threshold in the spectral gap and
excess, the clipping resolvent, the first tilted-mean resolvent
and the higher-tilt mean resolvent. It reconstructs the live
ellipsoid at each priced support activation and checks the
support over the full rational domain.

| Zero-based stage | Priced first sine gain \(q\) | Priced boxes | Analytic boxes | Largest support upper bound, rounded |
|---:|---:|---:|---:|---:|
| 5 | \(9/5\) | 155 | 19 | 2.247187149 |
| 10 | \(12/5\) | 614 | 28 | 2.243964506 |
| 16 | \(53/20\) | 299 | 31 | 2.241014351 |
| 22 | \(14/5\) | 524 | 41 | 2.248931666 |
| 28 | \(3\) | 851 | 38 | 2.249748798 |

Stage 5 checks its low-amplitude branch with the
[full tilted residual metric](THREE_CELL_FULL_TILTED_RESIDUAL_METRIC.md),
price \(18/5\) and cutoff \(213/1000\). Its complementary boxes
use [SRF3](THREE_CELL_SIGNED_SPECTRAL_SINE_SUPPORT.md#srf3-pricing-a-high-amplitude-box)
with zero signed spectral-field price. The later stages use the
[balanced tilted resolvent](THREE_CELL_BALANCED_TILTED_RESOLVENT.md).
The corrected replay checks 38 updates, including the directed
mean-cap gain activations, and obtains a final norm plus tail
below \(1.961877<2-1/500\). This contradicts the assumed relative
lower bound whenever \(z\ne0\).

In physical radial coordinates the resulting bound is
\(X_\rho<-B_\rho(p)/500\), where \(B_\rho(p)\) integrates
\(|z|^2\) against the initial lower row and the ordinary radial law.
The initial row at \(31/40\) is the same one used in the curvature
comparison. Its exact row enclosure and the omitted-tail enclosure
are unchanged from the former trajectory.

The reflected curvature bound is \(C<8.819094\) in
\(u=\rho/\sqrt{1-\rho^2}\). For the two endpoints,
\((C/2)(u_+-u_-)^2<4(0.000446)<
(\sqrt{1/500}+\sqrt{10^{-5}})^2\).
The endpoint reserves therefore absorb the interpolation error
throughout \([31/40,39/50]\). Constant-width angular equality,
planar dimension reduction and Gaussian-to-discrete transfer give
simplex uniqueness and the sharp limiting balanced low-influence
voting bound throughout this band.

The archived \(1/500\) comparison on \([77/100,3081/4000]\)
requires a separate finite-arithmetic replay.
[Finite arithmetic audit](THREE_CELL_RADIAL_INTERVAL_ARITHMETIC_AUDIT.md)

[Directed checker](check_three_cell_finite_strong_775.py) · [Exact receipt](three_cell_finite_strong_775_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_finite_strong_775.py --workers 8
~~~
