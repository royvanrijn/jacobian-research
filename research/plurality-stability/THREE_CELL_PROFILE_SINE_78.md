# Three-cell simplex optimality at correlation \(39/50\)

**Replay status.** The radial endpoint reserves and interval claims using the projected clipping or higher-tilt mean bank are pending corrected replay. [Finite arithmetic audit](THREE_CELL_RADIAL_INTERVAL_ARITHMETIC_AUDIT.md)


At \(\rho=39/50=0.78\), the regular simplex uniquely maximizes Gaussian noise stability among balanced three-cell partitions in every admissible dimension. The comparison combines the [mean-capped sine estimate](THREE_CELL_MEAN_CAPPED_SINE_FLOOR.md) and [the tilted resolvent for the first radial gain](THREE_CELL_BALANCED_TILTED_RESOLVENT.md).

| Zero-based stage | Priced first sine gain \(q\) | Priced boxes | Analytic boxes | Largest support upper bound |
|---:|---:|---:|---:|---:|
| 5 | \(9/5\) | 275 | 26 | 2.244011747 |
| 14 | \(12/5\) | 520 | 27 | 2.245392755 |
| 34 | \(53/20\) | 250 | 34 | 2.244241315 |
| 52 | \(14/5\) | 435 | 44 | 2.249213051 |
| 84 | \(29/10\) | 242 | 40 | 2.249534356 |
| 92 | \(63/20\) | 928 | 50 | 2.249996345 |

The first four stages use the existing priced comparisons. The stage 84 and 92 checks verify the low-amplitude branch with the exact resolvent parameter \(\lambda=391/100\) and respective amplitude caps \(23/125\) and \(18/125\). The replay verifies each full rational cover and checks each priced and analytic leaf on its recorded domain. It checks all 108 radial modal updates, including the first-gain mean caps and the existing compatible phase budgets.

The final centered norm plus the omitted spectral tail is below \(1.997876080<2-10^{-5}\). By the [relative-reserve comparison](THREE_CELL_PROFILE_SINE_COMPARISON.md#fixed-comparison), the aligned-arc gain is strictly negative for every balanced radial profile with nonconstant widths at this rate. The constant-width angular equality case, dimension reduction and Gaussian-to-discrete transfer give simplex uniqueness and the sharp limiting balanced low-influence voting bound at \(39/50\).

The receipt is for the singleton \(\{39/50\}\). The [joint curvature proof](THREE_CELL_SHARP_REFLECTED_CURVATURE.md) joins this endpoint to the existing interval at \(31/40\).

[Directed checker](check_three_cell_profile_sine_78_singleton.py) · [Exact receipt](three_cell_profile_sine_78_singleton_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_78_singleton.py
~~~
