# Relative radial reserve at correlation \(39/50\)

**Replay status.** The radial endpoint reserves and interval claims using the projected clipping or higher-tilt mean bank are pending corrected replay. [Finite arithmetic audit](THREE_CELL_RADIAL_INTERVAL_ARITHMETIC_AUDIT.md)


The aligned-arc gain at \(39/50\) obeys \(X_{39/50}<-B_{39/50}(p)/400\) for every balanced radial width profile with nonconstant widths. Here \(B_{39/50}\) uses the initial physical singleton row. This strengthens the [ordinary singleton comparison](THREE_CELL_PROFILE_SINE_78.md), which uses reserve \(10^{-5}\).

As in the [larger-reserve comparison](THREE_CELL_PROFILE_SINE_LARGER_RESERVE.md), assume \(X_\rho/(1-\rho^2)\ge-\delta\|z\|_{H_0}^2\) with \(\delta=1/400\). Since the updated row is at least the initial row, the required spectral inequality at each stage is \(\mathcal Q_s(z)\ge(2-\tau-\delta)\|z\|_{H_s}^2\). The replay uses this threshold for the gap and excess, the clipping resolvent, the first tilted-mean resolvent and the higher-tilt mean resolvent. It retains the [balanced tilted resolvent](THREE_CELL_BALANCED_TILTED_RESOLVENT.md) with \(\lambda=391/100\) for the low-amplitude cuts at stages 78 and 119.

| Zero-based stage | Priced first sine gain \(q\) | Priced boxes | Analytic boxes | Largest support upper bound |
|---:|---:|---:|---:|---:|
| 5 | \(9/5\) | 318 | 28 | 2.244234223 |
| 14 | \(12/5\) | 520 | 27 | 2.244665510 |
| 34 | \(53/20\) | 257 | 36 | 2.244393566 |
| 45 | \(14/5\) | 506 | 41 | 2.249708105 |
| 78 | \(3\) | 556 | 49 | 2.249908293 |
| 119 | \(16/5\) | 780 | 63 | 2.249984487 |

Every priced and analytic leaf is covered by these checks. After 135 updates the final centered norm plus the omitted spectral tail is below \(1.979927557<2-1/400\). This contradicts the assumed relative lower bound when \(z\ne0\). The constant-width angular equality case, dimension reduction and standard discrete transfer give simplex uniqueness and the asymptotic balanced low-influence voting bound at this rate.

[Directed singleton checker](check_three_cell_profile_sine_78_singleton.py) · [Exact stronger-reserve receipt](three_cell_profile_sine_78_strong_reserve_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_78_singleton.py --receipt research/plurality-stability/three_cell_profile_sine_78_strong_reserve_verification.json.xz
~~~

## The join to \(157/200\)

Use the signed-score and grouped radial Gram argument (SC6)–(SC7)
with endpoint rows \(s=39/50,157/200\). On this new band all degrees
\(m\ge6\) still give nonnegative quadratic curvature, since
\(3u^2<5\). For the six radial operator directions the directed
bounds are
\[
  (1.80,\ 1.42,\ 1.29,\ 1.04,\ 0.68,\ 0.31).
\]
Using these simultaneous coefficients, the joint angular head
is bounded by \(6.15 B_s(p)\). The same score curvature estimate
with coefficient \(9/32\) gives total curvature \(C<9.044\)
and \(C(u_+-u_-)^2/2<0.001941\).
Since \(0.001941<1/400\), a nonpositive aligned-arc gain at
\(157/200\) would prove strict deficit for every nonconstant
width profile throughout \(39/50\le\rho<157/200\).
Indeed at interpolation parameter \(t<1\) the upper bound is
\((1-t)[-1/400+0.001941\,t]B_*(p)\).
Strict comparison at the right endpoint itself would follow
from a strict aligned-arc bound there and the constant-width
angular equality case. The endpoint comparison at \(157/200\)
remains open.

[The joint curvature proof, SC6–SC7](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)
· [Directed constants for the next join](check_three_cell_reflected_bridge_785.py)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_reflected_bridge_785.py
~~~
