# Reflected-curvature join from 0.7565 to 0.76

The regular three-cell simplex uniquely maximizes balanced
Gaussian noise stability through \(19/25=0.76\), up to rotations,
relabelling and null sets. The extension from \(1513/2000\) uses
a stronger directed right-endpoint reserve and the reflected
curvature estimate for the same physical radial profiles.

[Corrected lower interval](THREE_CELL_RADIAL_INTERVAL_ARITHMETIC_AUDIT.md#corrected-adjoining-phase-comparison)
· [Reflected curvature](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)

## Two endpoint reserves

The last corrected priced slab is \([121/160,1513/2000]\).
It ends via the directed norm test, with no alternative angular
terminal bound. Its enclosed terminal norm is
\(1.963849889038306\). The spectral bootstrap and all three
resolvent thresholds use the ordinary fixed reserve \(10^{-5}\).
The norm test therefore proves this reserve relative to that
slab's initial flat row.

At \(s_-=1513/2000\), compare the slab row with the singleton
initial row \(B_-(p)\) evaluated at the same physical radius.
Both use the same scaled radius \(\sqrt{t/(1-s_-^2)}\) and
the same Gaussian factor. Every positive core coefficient has
a power of the rate of degree at most 96, including the initial
first-degree contribution. Replacing the left slab endpoint
by the singleton rate therefore loses a ratio of at most
\((3026/3025)^{96}\). The exterior floors are equal. The
directed check gives
\[
  (3025/3026)^{96}>24/25,\qquad
  X_{s_-}(p)\le-\frac{24}{2500000}B_-(p).
\]
Here \(X_r\) is the aligned-arc gain for the same balanced
width profile \(p\) throughout the comparison.

At \(s_+=19/25\), the corrected priced phase proof is
recomputed with reserve \(1/1600\). The canonical reserve
wrapper changes the adverse threshold in the spectral bootstrap,
the projected clipping bank, the first tilted-mean bank,
and the remaining tilted-mean bank. It also changes the terminal
cap to \(2-1/1600\) and disables the alternative angular terminal
test. The fresh endpoint run terminates with 23 updates,
eight field refreshes, and norm plus omitted tail below
\(1.965409452602\). Thus
\[
                X_{s_+}(p)\le-\frac1{1600}B_+(p)
\]
for the singleton initial row \(B_+(p)\). The original
22-update tape did not terminate at this stronger reserve.
The new directed gains and prices establish the endpoint
inequality at the claimed reserve.

[Slab-to-singleton scaling](THREE_CELL_PROFILE_SINE_COMPARISON.md#interpolation-between-two-relative-anchors)
· [Reserve wrapper](check_three_cell_profile_sine_larger_reserve.py)

## Directed chord comparison

Let \(u=r/\sqrt{1-r^2}\). The reflected calculation
(SC2), (SC6), and (SC7) applies on \([s_-,s_+]\) with both
singleton initial rows. The degrees at least six have
nonnegative curvature since \(3u_+^2<5\). For the six angular
modes the directed radial block bounds are
\[
                        (1.85,1.50,1.34,.95,.49,.05).
\]
These are verified on each endpoint row over eight directed
subintervals of \(u\). The corresponding joint angular
inequality has constant \(5.83\). With the signed reflected
score bound, the replay verifies \(C<9.188\) in
\[
        \partial_u^2X_r\ge-CB_-,\qquad \partial_u^2X_r\ge-CB_+,
        \qquad C(u_+-u_-)^2/8<0.000183207312 .
\]
The reported quarter chord uses the unrounded curvature enclosure.

Write \(B_*=\min(B_-,B_+)\). Subtracting the linear
interpolation of endpoint values and
\(\tfrac12 C B_* t(1-t)(u_+-u_-)^2\) from \(X_r\)
leaves a convex function with zero endpoint values,
where \(u=(1-t)u_-+t u_+\). The resulting upper bound is
strictly negative for nonconstant widths throughout the
open chord because
\[
   \left(\sqrt{24/2500000}+\sqrt{1/1600}\right)^2
                  >C(u_+-u_-)^2/2 .
\]
The directed margin in this squared inequality exceeds
\(0.00005669008\). The two relative endpoint inequalities
are strict for nonconstant widths. Constant widths with
equality give the simplex under the existing angular
equality comparison. This concludes the Gaussian comparison
on the entire join. Planar dimension reduction and the adjoining
established lower interval give the stated unrestricted result.
The Gaussian-to-discrete transfer gives the sharp asymptotic
balanced low-influence voting inequality through \(0.76\).

[Angular equality and radial comparison](THREE_CELL_ELLIPSOIDAL_PHASE_COVER.md#directed-correlation-comparison)
· [Gaussian-to-discrete transfer](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md)

~~~sh
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_reflected_join_76.py
~~~

[Directed join checker](check_three_cell_profile_reflected_join_76.py)
· [Retained right endpoint](three_cell_profile_reflected_join_76_verification.json.xz)
