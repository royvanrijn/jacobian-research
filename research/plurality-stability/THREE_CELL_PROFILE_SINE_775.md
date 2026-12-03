# Three-cell simplex optimality at correlation \(31/40\)

At \(\rho=31/40=0.775\), the regular simplex uniquely maximizes Gaussian noise stability among balanced three-cell partitions in every admissible dimension. The comparison uses the [coupled sine floor](THREE_CELL_COUPLED_SINE_FLOOR.md) at this single rate.

| Zero-based stage | Priced first sine gain \(q\) | Priced boxes | Analytic boxes | Largest support upper bound |
|---:|---:|---:|---:|---:|
| 7 | \(9/5\) | 150 | 22 | 2.243634736 |
| 16 | \(12/5\) | 222 | 26 | 2.243965542 |
| 25 | \(53/20\) | 484 | 45 | 2.249874499 |
| 36 | \(14/5\) | 337 | 56 | 2.249959294 |

Each support upper bound is below \(9/4\). The replay covers the full support domain, verifies the conditional gains on the current tilted moments, and checks all 51 modal updates. The final norm plus the omitted spectral tail is below \(1.973868118<2-10^{-5}\). By the relative-reserve argument for the [profile-sensitive sine comparison](THREE_CELL_PROFILE_SINE_COMPARISON.md#fixed-comparison), this proves the strict aligned-arc deficit at this rate for every nonconstant balanced width profile. The constant-width angular equality case, dimension reduction and Gaussian-to-discrete transfer give simplex uniqueness and the sharp limiting balanced low-influence voting bound at \(31/40\).

The receipt certifies the singleton \(\{31/40\}\). The [connected interval proof](THREE_CELL_MEAN_CAPPED_SINE_FLOOR.md) reaches \(3081/4000\).

[Directed checker](check_three_cell_profile_sine_775_singleton.py) · [Exact receipt](three_cell_profile_sine_775_singleton_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_775_singleton.py
~~~
