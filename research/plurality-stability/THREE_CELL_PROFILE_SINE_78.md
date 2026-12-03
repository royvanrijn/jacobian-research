# Three-cell simplex optimality at correlation \(39/50\)

At \(\rho=39/50=0.78\), the regular simplex uniquely maximizes Gaussian
noise stability among balanced three-cell partitions in every
admissible dimension. The corrected replay uses finite enclosures
throughout the projected clipping and higher-tilt residual squares.
[Finite arithmetic audit](THREE_CELL_RADIAL_INTERVAL_ARITHMETIC_AUDIT.md)

| Zero-based stage | Priced first sine gain \(q\) | Priced boxes | Analytic boxes | Largest support upper bound, rounded |
|---:|---:|---:|---:|---:|
| 5 | \(9/5\) | 277 | 25 | 2.246194615 |
| 9 | \(12/5\) | 614 | 28 | 2.246511061 |
| 15 | \(53/20\) | 299 | 31 | 2.246158355 |
| 21 | \(14/5\) | 524 | 41 | 2.249938204 |
| 27 | \(3\) | 842 | 38 | 2.249993561 |
| 37 | \(63/20\) | 928 | 50 | 2.249928348 |
| 55 | \(13/4\) | 768 | 76 | 2.249960709 |

The first five activations use the [balanced tilted resolvent](THREE_CELL_BALANCED_TILTED_RESOLVENT.md).
Stages 37 and 55 use the [full tilted residual metric](THREE_CELL_FULL_TILTED_RESIDUAL_METRIC.md)
with price \(14/5\) and amplitude cutoffs \(77/500\) and \(133/1000\).
The replay reconstructs the live spectrum at these activations
before checking their low-amplitude branches. All seven certificates
include exact rational covers of the complementary search domain and
directed checks of each priced and analytic leaf.

Stage 37 uses the usual priced sine support. Stage 55 also uses the
raw-moment and sine-window prices in
[SRF3](THREE_CELL_SIGNED_SPECTRAL_SINE_SUPPORT.md#srf3-pricing-a-high-amplitude-box).
Its signed spectral-field price is zero. The low-amplitude branches
use the same adverse threshold as the ordinary-reserve modal
comparison. The full replay checks all 64 modal updates and the
mean-cap gain activations, reaching a centered norm plus omitted tail
below \(1.995401<2-10^{-5}\).

The [relative-reserve comparison](THREE_CELL_PROFILE_SINE_COMPARISON.md#fixed-comparison)
now gives a strictly negative aligned-arc gain for every balanced
radial profile with nonconstant widths at this rate. The constant-width
angular equality case and dimension reduction give simplex uniqueness.
Gaussian-to-discrete transfer gives the sharp limiting balanced
low-influence voting bound at \(39/50\).

This receipt covers exactly \(39/50\) with relative reserve \(1/100000\).
The larger reserve and the correlation joins require separate
corrected replays.

[Directed checker](check_three_cell_finite_repaired_78.py) · [Exact receipt](three_cell_finite_repaired_78_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_finite_repaired_78.py --workers 8
~~~
