# The complete stage-112 radial gain at \(393/500\)

These intermediate comparisons feed the [complete stage-180 terminal proof](THREE_CELL_PROFILE_REFLECTED_JOIN_786.md)
at the same joining reserve \(1/4000\).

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

## The complete stage-125 gain

At the matched stage-125 state, the full comparison establishes
the larger sine gain \(69/20\) at the same relative reserve
\(1/4000\). The direct branch through \(A=3/50\) supplies the
low-amplitude exclusion and removes every retained normalized
cell whose amplitude interval ends within that branch.

On the remaining cells, use the signed residual comparison
with complementary constant \(179/200\) and first coefficient
bounded by \(275121/100000\). The tilted resolvent uses price 3
and 1400 radial panels. The signed prices include both the
residual-corrected inverse and joint tilted ellipse. They use
the same modal amplitude, balanced profile and tilt moments.
The checker evaluates each retained price at the five vertices
of its enclosing polar cell.

The normalized cover has 72 ordinary priced cells, 539
signed directional cells and 158 cells inside the exact
raw-conditional branch. Thirty-nine signed cells use a
positive whole-ellipse price. The ordinary upper bound is
less than \(2.24985364<9/4\). The checked tree has no remaining
cells. At the live stage, the exact row, trial and moment
caps must match the receipt before the algorithm applies the
gain.

The gain advances the reserved comparison at \(393/500\).
The full terminal comparison remains open. The conditional
reflected chord still requires the endpoint inequality at
reserve \(1/4000\).

[Fixed stage-125 checker](check_three_cell_stage125_directional_786.py)
and [exact receipt](three_cell_stage125_directional_786_verification.json.xz).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage125_directional_786.py --workers 8
~~~

## The stage-150 raw-conditional comparison

With the gain \(69/20\) active, the live comparison reaches
stage 150 at the same rate and reserve. The first-tilt raw
and mean caps are below .072334 and .085946. The centered norm
with the tail is below \(2.100733\), above the required
terminal threshold \(1.99975\).

The profile-sensitive test uses the same 17 raw ratio bins
covering \([0,41/25]\). The current first angular coefficient
is bounded above by \(278561/100000\). The complementary
constant is \(897/1000\). The second-tilt variance correction
uses \(R_2/A^2<9/10\). The pointwise floor \(61/10\) and Taylor
coefficient \(1143/50\) apply at the updated first coefficient.
At \(A_0=37/500\) all 17 exact bins pass. The smallest directed
margin exceeds .00086528403.

This excludes the small-amplitude part of the actual
stage-150 adverse cone at relative reserve \(1/4000\).
The larger amplitudes still require a reserved terminal
comparison at \(393/500\).

[Fixed stage-150 checker](check_three_cell_stage150_raw_conditional_terminal.py)
and [exact receipt](three_cell_stage150_raw_conditional_terminal_verification.json.xz).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage150_raw_conditional_terminal.py --workers 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_live_directional_786.py --workers 6 --through 150
~~~

## The complete stage-150 gain

The direct low-amplitude branch supplies the lower cutoff
\(A=37/500\) for the gain \(7/2\) at the same relative
reserve \(1/4000\). To reuse the stage-125 prices, first
convert the earlier normalized amplitudes to physical
modal amplitudes. Intersect each interval with the new
amplitude range and renormalize it for the stage-150
comparison. This changes the proposal partition for the
new modal coordinate. Every retained price is checked
again at the actual stage-150 state.

The 379 remapped parents consist of 70 ordinary and 309
signed directional cells. The inherited prices certify
all ordinary cells and 299 signed cells. The remaining
ten parents are covered by 12 repriced directional cells.
The exact rational high-amplitude cover therefore has
70 ordinary and 311 directional cells. Thirty-two use
positive tilted ellipse prices. The largest inherited
ordinary upper bound is less than \(2.24993949<9/4\).
The full exact cover matches the live stage and activates
the gain \(7/2\).

The terminal comparison at \(393/500\) still requires
exclusion of the entire reserved adverse cone after the
gain updates.

[Fixed stage-150 gain checker](check_three_cell_stage150_directional_786.py)
and [exact receipt](three_cell_stage150_directional_786_verification.json.xz).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage150_directional_786.py --workers 6
~~~

[Joint ellipse and stage 100](THREE_CELL_786_HIGH_ELLIPSE_PRICE.md)
· [Terminal small-amplitude branch](THREE_CELL_786_SHAPED_TERMINAL_BRANCH.md)
· [Conditional reflected join](THREE_CELL_REFLECTED_CHORD_TO_786.md)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage112_directional_786.py --workers 3
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_live_directional_786.py --workers 3 --through 125
~~~
