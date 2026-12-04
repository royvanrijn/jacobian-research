# Complete signed sine gains at eight later stages

The supplied adverse-profile ellipsoids admit the following first-sine gains under the relative reserve \(10^{-5}\). Each directed cover includes the entire amplitude range and every sine coordinate and modal direction.

| Correlation | Stage | Sine gain | Low-amplitude cutoff | Upper on the signed support objective | Signed outer boxes |
|---:|---:|---:|---:|---:|---:|
| \(98/125\) | 65 | \(31/10\) | \(3/20\) | \(2.249073393\) | 130 |
| \(1561/2000\) | 55 | \(63/20\) | \(77/500\) | \(2.249283249\) | 102 |
| \(98/125\) | 79 | \(16/5\) | \(13/100\) | \(2.249735785\) | 148 |
| \(1561/2000\) | 87 | \(33/10\) | \(109/1000\) | \(2.249992293\) | 140 |
| \(98/125\) | 92 | \(33/10\) | \(13/125\) | 2.249954749 | 154 |
| \(98/125\) | 112 | \(67/20\) | \(89/1000\) | 2.249914122 | 149 |
| \(98/125\) | 128 | \(169/50\) | \(19/250\) | 2.249960407 | 163 |
| \(98/125\) | 184 | \(171/50\) | \(13/250\) | \(2.249974093\) | 276 |

Each upper bound is strictly below \(9/4\). The high-amplitude proof uses the twelve-feature joint signed metric at the corresponding stage. The verifier checks exact rational outer-root coverage, reconstructs the common metric, and checks each rationalized field and price using directed quadrature. The stage-65 low-amplitude branch uses scalar resolvent price \(19/5\). The stage-55 branch uses the full residual metric at price \(14/5\), with 1400 radial panels and 128 raw-moment bins. The stage-79, stage-87, stage-92, stage-112, stage-128 and stage-184 branches use scalar resolvent price \(393/100\). The stage-184 cover uses a finer directed mesh of 1900 radial panels and grid size 235 on zero-based leaf 269.

[Joint signed sine metric](THREE_CELL_JOINT_SIGNED_SINE_PRICING.md)
· [Directed checker](check_three_cell_late_signed_sine_gains.py)
· [Fixed-stage receipt](three_cell_late_signed_sine_gains_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_late_signed_sine_gains.py
~~~

The statements are conditional on the supplied live stage data. A bootstrap dispatch can check that data against the receipt before applying the respective gain. The terminal comparison at \(1561/2000\) uses the [full live history](THREE_CELL_PROFILE_REFLECTED_JOIN_7805.md).
