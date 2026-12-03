# Finite arithmetic in the radial residual bounds

The certified adjoining lower interval reaches \(1527/2000=0.7635\).
The corrected \(31/40\) and \(39/50\) reserves also certify the
separate closed band \([31/40,39/50]\). The intervening slabs
and other historical reserves require corrected proof data.
The near-one theorem and the high-rate local and grid-neighborhood
comparisons use separate calculations.

[Adjoining lower interval](THREE_CELL_PROFILE_REFLECTED_JOIN_7635.md)
· [Separate restored band](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)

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
The ordinary \(39/50\) result now has a new portable receipt with
all seven support activations and 64 recomputed stages. Its wider
historical relative reserve still requires a separate replay.
[Corrected ordinary 39/50 proof and receipt](THREE_CELL_PROFILE_SINE_78.md)

For a finite interval \(V\), the corrected code uses the original
square when finite and otherwise encloses the square by
\((V\cdot V)\cap[0,\infty)\). This works for an added residual
square and for a square subtracted in a projected norm.
All nonnegative clamps in the implicated inverse estimates now
check finiteness before comparing to zero. The current checker
hashes therefore differ from the hashes in the affected archives.

The separate pointwise sine-floor checker also used interval
powers on balls containing zero. Its nonfinite values could
only make a strict positivity test fail and trigger subdivision.
Finite products with nonnegative square enclosures now give
a full triangle cover in 2,303 visited boxes. Every directed
conditional sine gain is unchanged.

## Scope of the repair

The exact first-phase comparison through \(18/25\) uses the earlier
full-row checker and does not invoke either bank. The next comparison,
from \(18/25\) to \(1819/2500\), uses the projected clipping bank.
The higher-tilt mean bank enters the priced comparison from
\(1819/2500\) to \(151/200\), and the later additive and priced
support replays inherit both banks.
The first slab of the next comparison, \([18/25,1441/2000]\),
matched its retained data under finite-square audit. All 24 adjoining slabs and the isolated \(73/100\)
comparison have now been recalculated with the corrected enclosure.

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

## Corrected adjoining phase comparison

The corrected base checker gives strict width deficit on
\([18/25,1819/2500]\) and at \(73/100\). The maximum enclosed
norm plus omitted trace on the base cover is below
\(1.996512162\). The priced checker then gives the full exact
cover \([1819/2500,151/200]\) in 35 adjoining slabs, with
final norm plus tail below \(1.995700521\). The finite guards
apply throughout. Where retained prices or stage data did
not replay, the proof recomputes new prices and checks the
corresponding slabs directly. The old slabs from \(1847/2500\) to \(3701/5000\)
and from \(1509/2000\) to \(151/200\) each use two adjoining
subslabs. The supplementary checker then covers
\([151/200,1513/2000]\) by six half-slabs and verifies
the isolated \(19/25\) comparison. The largest enclosed
norm on the supplemental interval is below \(1.988632104\).
The isolated \(19/25\) bound is below \(1.938902043\).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_phase_tilts.py --verify research/plurality-stability/three_cell_ellipsoidal_phase_tilts_verification.json.xz --workers 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_priced_phase.py --verify research/plurality-stability/three_cell_ellipsoidal_priced_phase_verification.json.xz --workers 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_priced_phase.py --verify research/plurality-stability/three_cell_ellipsoidal_priced_phase_extra_verification.json.xz --workers 4
~~~

[Corrected base proof](THREE_CELL_ELLIPSOIDAL_PHASE_COVER.md)
· [Corrected base receipt](three_cell_ellipsoidal_phase_tilts_verification.json.xz)
· [Priced phase proof](THREE_CELL_PRICED_PHASE_COMPARISON.md)
· [Corrected priced receipt](three_cell_ellipsoidal_priced_phase_verification.json.xz)
· [Corrected supplementary receipt](three_cell_ellipsoidal_priced_phase_extra_verification.json.xz)

## Contiguous lower interval and voting transfer

Join the independently established lower range through \(18/25\)
to the corrected base range and the priced range at their exact
closed endpoints. The strict norm margin controls every nonconstant
width profile, using actual circular rearrangement as an upper bound.
Constant widths with equality give the simplex by the fixed-width
angular equality statement. Dimension reduction for actual positive
correlation maximizers gives unrestricted optimality and uniqueness
for every \(0<\rho\le1513/2000\) and every \(d\ge2\).
The Gaussian-to-discrete transfer gives the sharp asymptotic balanced
low-influence voting inequality throughout that interval.

[Angular equality and radial comparison](THREE_CELL_ELLIPSOIDAL_PHASE_COVER.md#directed-correlation-comparison)
· [Balanced Gaussian-to-discrete transfer](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md)


## Reflected comparison through \(19/25\)

The fresh right-endpoint replay at \(19/25\) uses the
stronger live reserve \(1/1600\). The corrected last
ordinary slab gives a relative left reserve of at
least \(24/2500000\) on the singleton row at \(1513/2000\).
The directed reflected-curvature bound joins these
two endpoints and extends unrestricted Gaussian
optimality, uniqueness and the balanced voting
conclusion through \(19/25\).
[Exact reflected join and replay](THREE_CELL_PROFILE_REFLECTED_JOIN_76.md)
