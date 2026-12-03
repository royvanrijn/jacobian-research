# Finite arithmetic in the radial residual bounds

The certified adjoining lower interval currently reaches \(18/25=0.72\).
The archived radial replays that invoke the two residual banks described
below require revalidation. This includes the former endpoint \(39/50\),
its stronger singleton reserve and the resulting conditional join to
\(157/200\).
The near-one proof and the high-rate local and grid-neighborhood
comparisons use separate calculations.

## Nonfinite interval squares

The radial support estimate bounds an inverse quadratic form by
\[
 h^{\mathsf T}M^{-1}h
 \le 2h^{\mathsf T}v-v^{\mathsf T}Mv
        +\frac{\|h-Mv\|^2}{\delta},\qquad M\succeq\delta I.
\]
Every displayed residual square requires a finite upper enclosure.
In the installed python-flint, the expression
\(\mathtt{arb("0","0.00862")**2}\) produces a nonfinite result.
A later maximum of zero and the nonfinite upper bound returns
zero. This can make a nonnegative inverse quadratic form appear
to vanish, yielding a mean or clipping bound that the calculation
does not justify.

The two affected calculations are the projected clipping bank
and the higher-tilt mean bank. A guarded replay reproduced the
nonfinite higher-tilt square on the first update of the \(39/50\)
archive. Corrected square arithmetic changes the subsequent
modal data at the fixed priced support activations. Replays of
the ordinary and stronger \(39/50\) archives and the two
\(1/500\)-reserve archives reject that data mismatch. A portable
receipt must verify the priced inequalities in the recomputed
enclosures before it can establish those endpoint results again.

For a finite interval \(V\), the corrected code uses the original
square when finite and otherwise encloses the square by
\((V\cdot V)\cap[0,\infty)\). This works for an added residual
square and for a square subtracted in a projected norm.
All nonnegative clamps in the implicated inverse estimates now
check finiteness before comparing to zero. The current checker
hashes therefore differ from the hashes in the affected archives.

## Scope of the repair

The exact first-phase comparison through \(18/25\) uses the earlier
full-row checker and does not invoke either bank. The next comparison,
from \(18/25\) to \(1819/2500\), uses the projected clipping bank.
The higher-tilt mean bank enters the priced comparison from
\(1819/2500\) to \(151/200\), and the later additive and priced
support replays inherit both banks.
The first slab of the next comparison, \([18/25,1441/2000]\),
matched its retained data under finite-square audit. A complete
revalidation of that adjoining cover is in progress.

The reflected angular curvature inequalities are comparisons
conditional on the endpoint reserves. Their scalar calculation
remains available separately. The near-one calculation at
\(1-\tfrac12\,10^{-1736}\), the closed chart error budget, the
depth-dependent local basin and the two clipped-polar grid
neighborhoods were replayed with finite arithmetic guards.
They retain their stated scopes.

[Exact first-phase coverage](THREE_CELL_JOINT_SHIFTED_PHASE_TILTS.md#directed-correlation-cover)
· [Projected clipping bank](check_three_cell_ellipsoidal_phase_tilts.py)
· [Higher-tilt mean bank](check_three_cell_ellipsoidal_priced_phase.py)
