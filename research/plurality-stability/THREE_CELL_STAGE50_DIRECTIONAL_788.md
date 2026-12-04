# The complete stage-50 gain at \(197/250\)

At \(r=197/250\) with reserve \(1/200000\), the actual stage-50
radial state admits gain \(31/10\). The shared twelve-ellipse
low-amplitude calculation covers \(A\le1541/10000\) with first
tilted raw moment less than \(0.052285498\).

The remaining normalized domain is covered by directed anisotropic
support inequalities. Each uses the sum of the three sine moments to
condition the raw cap and uses the same shifted-Gram residual
inequality as the previous proof. The actual first angular calibration
is \(229891/100000\), and the complementary coercivity is \(43/50\).
The fixed checker verifies the union of all high-amplitude cells as
one exact rational partition.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage50_directional_788.py --workers 4

The default replay matches the live state before checking the last
gain. The optional fixed-state replay checks the last gain on the
given fixture. This establishes a bootstrap gain. The reserved
terminal comparison at this rate remains open.

[The stage-43 proof and row calibration](THREE_CELL_STAGE43_DIRECTIONAL_788.md).
