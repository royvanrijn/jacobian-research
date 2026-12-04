# The complete stage-112 radial gain at \(393/500\)

At \(r=393/500\) and relative reserve \(1/4000\), the actual
live stage 112 admits the sine gain \(171/50\) on the full
adverse cone. It follows the gain \(17/5\) at stage 100
with the same joining reserve.

The low branch \(A\le1/20\) uses the complete tilted
resolvent at price 3 with 1400 radial panels. Its 128
amplitude bins give the directed raw moment bound
\(R<4146/10^6\) and establish the stated gain.
The high branch uses the shared residual and joint tilted
ellipse prices. The exact rational root cover has 74
inherited priced boxes and 365 signed directional leaves.
Twenty-nine directional leaves use a positive tilted
ellipse price. The largest inherited bound is below
\(2.248707384<9/4\). Every directional bound is strictly
negative. The verifier checks the full cover and every
chosen radial panel and angular mesh. Four initially
inconclusive leaves were split into two children each.

The live bootstrap matches the exact stage and activates
this increase. The preactivation stage also admits the
separate terminal small-amplitude exclusion through
\(A=21/500\) at the same reserve. The full gain and the
small-amplitude exclusion leave the complete terminal
comparison at \(393/500\) open.

## The remaining centered comparison at stage 125

After activation the live row updates reach stage 125,
with first raw and tilted mean caps about .08046 and .09145.
The checked updates with the retained gain stall there.
A diagnostic unequal first-row trial replaces the common
first coefficient by raw coefficient \(28449/10000\) and
mean coefficient \(30879/10000\), leaving the second-tilt
coefficient in its inherited form. Its directed centered
Rayleigh quotient exceeds \(4197/2000=2.0985\), before the
omitted-mode allowance. The terminal threshold at the
prescribed reserve is \(1.99975\). A proof based on this
relaxed centered norm alone fails at the trial.
The trial uses linear balance in the spectral space.
The nonlinear label constraints remain available.

The terminal exclusion at stage 112 also transfers to
the new modal coordinates. Each earlier amplitude component
is an ordinary integral of the normalized, exponentially
weighted earlier numerator against that label's \(z_i\).
The numerator's constant disappears by ordinary balance.
Represent the remaining numerator in the new row Hilbert
space by dividing it by the new row, then project off the
new ordinary balance vector. Write that representative as
\(\kappa\phi_{\rm new}+\zeta\), with
\(\zeta\perp\phi_{\rm new}\). Since the new residual
has norm at most \(h_{\rm new}A_{\rm new}\), the
triangle inequality and Cauchy–Schwarz give
\[
 A_{112}\le\left(|\kappa|+h_{\rm new}\|\zeta\|\right)A_{\rm new}.
\]
All three inner products use the new centered Gram
entries \(tt_{i+j}-uu_i uu_j/ww\) with the old and new
trial polynomial coefficients. This verifies that
\(A_{125}\le419/10000\) is excluded at the same reserve.
The larger amplitude region is still needed for a terminal
proof.

A direct shaped comparison gives a larger terminal branch
at this same stage. Use (ST1)–(ST2) with the inherited first
coefficient bounded by \(275121/100000\), complementary
constant \(179/200\), shape floor \(61/10\) and Taylor
coefficient \(1143/50\). The full tilted resolvent gives
\(R_2/A^2<9/10\) for the shared second-tilt correction,
and \(R/A^2<41/25\).

The terminal comparison keeps the correlation between the
first tilted raw moment \(R\) and the shape bound. Partition
\(R/A^2\) into 17 closed rational bins \([l,u]\) covering
\([0,41/25]\). In a bin and for \(A\le A_0\),
replace \(CR^2\) in (ST2) by \(C u A_0^2 R\).
For a rational price \(p\ge0\), add the nonnegative
slack \(p(R-l A^2)\); for \(p<0\), add \(p(R-u A^2)\).
This shifts the coefficient of \(R\) by \(p\) and
the normalized modal growth by the corresponding
opposite endpoint charge. All constraints use the same
profile. The exact pointwise shape minimum and radial
integral of (ST2) apply in that bin with these two
shifted coefficients.

At \(A_0=3/50\) every bin passes the directed comparison,
and the weakest margin exceeds \(.00103608896\).
This excludes the full small-amplitude branch with
relative reserve \(1/4000\). Its exact inputs match the
stage-125 live checkpoint.

The diagnostic and terminal branch replay on the recorded
stage-125 inputs.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_stage125_split_diagnostic.py
.venv/bin/python -B research/plurality-stability/check_three_cell_stage125_raw_conditional_terminal.py --workers 4
~~~

[Joint ellipse and stage 100](THREE_CELL_786_HIGH_ELLIPSE_PRICE.md)
· [Terminal small-amplitude branch](THREE_CELL_786_SHAPED_TERMINAL_BRANCH.md)
· [Conditional reflected join](THREE_CELL_REFLECTED_CHORD_TO_786.md)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage112_directional_786.py --workers 3
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_live_directional_786.py --workers 3 --through 125
~~~
