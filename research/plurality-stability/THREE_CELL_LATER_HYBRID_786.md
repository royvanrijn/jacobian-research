# Two later live sine gains at \(393/500\)

At \(r=393/500\) and reserve \(1/4000\), the supplied stage-31 and
stage-41 adverse-profile states admit the following first sine gains.

| Stage | Gain | Low-amplitude cutoff | Ordinary priced boxes | Analytic boxes | Signed angular boxes |
|---:|---:|---:|---:|---:|---:|
| 31 | \(13/5\) | \(51/250\) | 236 | 19 | 54 |
| 41 | \(14/5\) | \(47/250\) | 460 | 23 | 102 |

Both low-amplitude branches use the full tilted residual metric at
price \(3\), with 1400 radial panels and 128 raw-moment bins. Their
directed raw bounds are below \(0.114583\) and \(0.088821\).
The high-amplitude proof uses the complete inherited rational
cover in each case.

The signed angular cells use the common-modal-vector pricing
inequality of the [earlier stage-26 checkpoint](THREE_CELL_EARLY_HYBRID_786.md).
The three rational calibration parameters are an upper bound on the
existing first coefficient \(f_1\), a lower bound on \(N/V\), and a
lower bound on the complementary coercivity \(\delta\). At stage 31
these are \((1833/1000,2/5,4/5)\), except on one cell, which uses
\((183231/100000,23/50,17/20)\). Stage 41 uses
\((200871/100000,57/100,17/20)\).
Each signed cell uses a fixed rational blend parameter and one
common dyadic price at the five enclosing modal-vector vertices.
The quadratic and angular terms use the same moment law.

The replay checks these two full covers on their supplied exact
states. A separate live continuation matched those inputs before
activating both gains. At stage 41 it advanced from a raw profile
cap of \(0.197651132223\) to \(0.169237418360\) by stage 46.
The terminal endpoint comparison at \(393/500\) remains open.

[Directed checker](check_three_cell_later_hybrid_786.py) ·
[Exact support receipt](three_cell_later_hybrid_786_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_later_hybrid_786.py --workers 3
~~~
