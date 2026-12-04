# The complete stage-66 gain at \(197/250\)

At \(r=197/250\) with reserve \(1/200000\), the actual stage-66
state admits the gain \(339/100\). The directed projected tilt
ellipses and 512 closed raw bins give the low-amplitude branch
through \(339/5000\), with raw moment less than \(0.008565759\).
The remaining amplitudes are covered by inherited directional
prices, new signed probes, and cells with an impossible raw
moment bound. The exact branch proof checks the entire
high-amplitude cover.

The signed prices use the same mean-conditioned negative-sine
shape and shifted-Gram bound as the previous gain. At this
stage we use first angular coefficient \(259911/100000\),
complementary coercivity \(87/100\), and global negative
angular floor \(947/1000\). The low-amplitude and high-amplitude
constraints are evaluated on the exact same live stage.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage66_directional_788.py --workers 4

The default checker rebuilds and matches the actual state before
applying the new gain. The fixed-state mode verifies the last
gain on the supplied fixture. The remaining endpoint comparison
is open.

[The stage-58 gain and joint angular floor](THREE_CELL_STAGE58_DIRECTIONAL_788.md).
