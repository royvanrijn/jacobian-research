# The complete stage-43 gain at \(197/250\)

At \(r=197/250\) with reserve \(1/200000\), the adverse state after
the first seven verified gains admits a stage-43 gain of \(59/20\).
The low-amplitude branch uses the twelve checked projected tilted
ellipses and 192 closed raw-moment bins. For \(A\le903/5000\),
its raw moment is less than \(0.077003624\). The complementary
high-amplitude support uses ordinary prices, inherited signed prices,
analytic bounds, a directed twelve-feature dictionary and the
anisotropic residual probes below. The checker verifies a complete
rational partition in the three sine moments, normalized amplitude,
and amplitude direction.

## Conditioning the negative sine term on all three sine moments

Let \(p=(p_1,p_2,p_3)\) be the circular widths of the profile at a fixed
radius, \(z=p-(1,1,1)/3\), and let \(s_i\) be the average of
\(\sin(\pi p_i)\) in the normalized first tilted radial measure.
By the sharp summed sine loss,
\[
 \sum_i\sin(\pi p_i)+(9\sqrt3-12)|z|^2
       \le \frac{3\sqrt3}{2}.
\]
For a cell whose lower sine endpoints are \(s_i^-\), the raw moment
\(R=\int|z|^2\) obeys
\[
 R\le \frac{3\sqrt3/2-\sum_i s_i^-}{9\sqrt3-12}.
\]
The replay instead divides by \(3588457/10^6<9\sqrt3-12\) with an
outward numerator. This is safe because the numerator is nonnegative
for every feasible profile. The displayed row uses the same tilted
measure as the raw moment and requires no independent marginal bound
on the three averages. The checker intersects it with the original
two sine caps, the live raw cap and the amplitude-conditioned
raw bound.

If \(m\) is the associated upper bound on the magnitude of the tilted
mean, the quartic parameter \(4/3-2\sqrt{2/3}\,m+2m^2-3R\) is
decreasing in \(R\), and also in \(m\) on the checked domain
\(m<\sqrt{2/3}/2\). Thus the smaller raw bound strengthens the same
negative sine floor and the same pointwise remainder. It introduces
no additional subtraction of the angular shape term. The directed
residual operator test is the previous shifted-Gram test with
coercivity \(17/20\). Ordinary signed inheritance uses its own
separately checked coercivity \(429/500\).

## Exact scope and replay

The proof applies only to the actual stage-43 state at the stated
rate and reserve. The full command reconstructs that state from the
earlier directed gains and checks exact equality before activation.
The optional fixed-state mode verifies the last gain on the supplied
state.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage43_directional_788.py --workers 4

This is a live bootstrap gain at the preserved joining reserve.
The reserved terminal comparison at this rate remains open.

[Stage-37 residual probe and proof](THREE_CELL_STAGE37_DIRECTIONAL_788.md).
[Sharp summed sine loss](THREE_CELL_EARLY_DIRECTIONAL_788.md).
