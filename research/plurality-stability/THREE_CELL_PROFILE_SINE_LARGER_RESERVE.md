# Relative radial deficit at the two continuation anchors

**Replay status.** The radial endpoint reserves and interval claims using the projected clipping or higher-tilt mean bank are pending corrected replay. [Finite arithmetic audit](THREE_CELL_RADIAL_INTERVAL_ARITHMETIC_AUDIT.md)


The directed comparison proves a relative aligned-arc deficit with coefficient \(1/500\) on the closed slab \([77/100,3081/4000]\) and at the singleton \(31/40\). These estimates are strong enough for the two-anchor interpolation across the intervening correlation interval.

For a fixed balanced radial width profile \(p\), write \(z=p-p_*\) and let \(X_\rho\) be its aligned-arc gain over the constant simplex widths. Set \(d=1-\rho^2\), and let \(H_0\) use the initial lower row of the applicable rate or slab comparison. At any modal stage \(s\), the same profile satisfies
\[
 X_\rho/d\le \mathcal Q_s(z)-(2-\tau)\|z\|_{H_s}^2,
 \qquad W_s\ge W_0.
\]
To prove the relative deficit, assume \(X_\rho/d\ge-\delta\|z\|_{H_0}^2\) with \(\delta=1/500\). The displayed inequality implies
\[
            \mathcal Q_s(z)\ge(2-\tau-\delta)\|z\|_{H_s}^2.
\]
The replay uses this lower threshold in all four calculations that depend on the adverse spectral ellipsoid. It recomputes the spectral gap and excess, the clipping resolvent, the first tilted-mean resolvent and the higher-tilt mean resolvent. Every live cap is used to recheck the priced profile supports. At the final stage the comparison verifies the norm plus the omitted spectral tail to be strictly below \(2-\delta\). This contradicts the assumed relative lower bound for \(z\ne0\).

| Scope | Stages of priced support activation | Gain updates | Final norm plus tail |
|---|---|---:|---:|
| \([77/100,3081/4000]\) | 6, 13, 22 | 33 | 1.983061072 |
| \(31/40\) | 5, 13, 25, 36 | 53 | 1.972499430 |

Both comparisons use the [mean-capped sine estimate](THREE_CELL_MEAN_CAPPED_SINE_FLOOR.md) within the existing first coefficient budget. The tabulated terminal inequalities follow from the centered norm test, so the optional angular terminal is disabled in this replay. The ordinary balance constraints, the phase budgets and the retained support and clipping witnesses are checked using the same directed arithmetic.

In physical radial coordinates the relative bound is \(X_\rho<-B(p)/500\), where \(B(p)\) integrates \(|z|^2\) against the initial lower row and the ordinary radial law. At the upper endpoint \(3081/4000\), the slab row uses the powers of its lower rate \(77/100\) through degree 96. Thus it dominates \(((77/100)/(3081/4000))^{96}\) times the singleton row at \(3081/4000\). The singleton calculation at \(31/40\) directly uses its own initial row. These are the endpoint bounds for the [two-anchor curvature estimate](THREE_CELL_PROFILE_SINE_COMPARISON.md#a-sufficient-reserve-for-the-wider-join-to-3140).

On \([3081/4000,31/40]\), the slope variable \(u=\rho/\sqrt{1-\rho^2}\) gives a directed chord error below \(0.001852 B_*\), with \(B_*\) the smaller of the two singleton row norms squared on the same profile. The lower slab's row conversion factor is greater than \(0.969\), and hence its effective endpoint reserve exceeds \(0.001938 B_*\). The upper endpoint reserve is at least \(0.002 B_*\). The chord therefore yields strict deficit for all nonconstant balanced width profiles throughout the closed joined interval. The constant-width angular equality case, dimension reduction and the adjoining lower comparisons give unrestricted regular simplex optimality and uniqueness for every \(0<\rho\le31/40\). Gaussian-to-discrete transfer gives the sharp asymptotic balanced low-influence voting bound throughout this range.

[Directed wider-join calculation](check_three_cell_two_anchor_curvature_775.py)

[Directed checker](check_three_cell_profile_sine_larger_reserve.py) · [Exact receipt](three_cell_profile_sine_larger_reserve_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_larger_reserve.py
~~~
