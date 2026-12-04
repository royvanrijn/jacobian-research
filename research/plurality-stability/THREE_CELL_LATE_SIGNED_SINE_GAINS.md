# Complete signed sine gains at two later stages

The supplied adverse-profile ellipsoids admit the following first-sine gains under the relative reserve \(10^{-5}\). Each directed cover includes the entire amplitude range and every sine coordinate and modal direction.

| Correlation | Stage | Sine gain | Low-amplitude cutoff | Upper on the signed support objective | Signed outer boxes |
|---:|---:|---:|---:|---:|---:|
| \(98/125\) | 65 | \(31/10\) | \(3/20\) | \(2.249073393\) | 130 |
| \(1561/2000\) | 55 | \(63/20\) | \(77/500\) | \(2.249283249\) | 102 |

Both upper bounds are strictly below \(9/4\). The high-amplitude proof uses the twelve-feature joint signed metric at the corresponding stage. The verifier checks exact rational outer-root coverage, reconstructs the common metric, and checks each rationalized field and price using directed quadrature. The \(98/125\) low-amplitude branch uses scalar resolvent price \(19/5\). The \(1561/2000\) branch uses the full residual metric at price \(14/5\), with 1400 radial panels and 128 raw-moment bins.

[Joint signed sine metric](THREE_CELL_JOINT_SIGNED_SINE_PRICING.md)
· [Directed checker](check_three_cell_late_signed_sine_gains.py)
· [Fixed-stage receipt](three_cell_late_signed_sine_gains_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_late_signed_sine_gains.py
~~~

Both statements are conditional on the supplied live stage data. A bootstrap dispatch can check that data against the receipt before applying the respective gain. Neither certificate establishes a terminal norm comparison.
