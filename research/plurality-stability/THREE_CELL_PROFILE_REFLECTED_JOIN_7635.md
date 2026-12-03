# Reflected-curvature join from 0.76 to 0.7635

The regular three-cell simplex uniquely maximizes balanced
Gaussian noise stability through \(1527/2000=0.7635\), up to rotations,
relabelling and null sets. The extension from \(19/25\) uses the
proved \(1/1600\) left reserve and a fresh ordinary right reserve.
It requires neither intermediate radial subslabs nor a priced
sine support activation at the right endpoint.

[The stronger left endpoint](THREE_CELL_PROFILE_REFLECTED_JOIN_76.md)
· [The reflected curvature calculation](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)

## A live ordinary endpoint at \(1527/2000\)

Use the corrected polynomial-tilt phase comparison. At each
update test the canonical joint tilted-mean inequality with trial
gains \(n/50\) for \(n=169,168,\ldots,70\). This differs from
the late mean-cap search by allowing smaller initial gains
starting at the first update. Each newly retained gain satisfies
the same directed scalar check against the actual simultaneous
mean and raw-moment caps of that update. The lower search limit
does not change the required inequality or the adverse threshold.
The optional shifted clipping test is disabled as in the priced
sine replay.

The mean cap floor activates at step 8 with gain \(37/25\).
It reaches gain \(81/25\) at step 22 against the directed upper
bounds \(0.028588779\) for the raw moment and \(0.040051747\)
for the mean norm. The fresh run terminates after 23 updates
with norm plus omitted tail below \(1.984847697231\), without
an angular terminal bound. The ordinary adverse threshold used
\(10^{-5}\) at every update. Thus \(X_{s_+}(p)\le-10^{-5}B_+(p)\)
for \(s_+=1527/2000\) and its singleton initial flat row.
The retained replay validates the gains and their live
ellipsoids again. It contains no externally certified sine support.

[Directed joint tilted-mean floor](check_three_cell_profile_sine_mean_cap.py)
· [Signed polynomial tilt bounds](check_three_cell_polynomial_tilt_extension.py)

## Directed chord and equality

Use \(u=r/\sqrt{1-r^2}\) and the same aligned-arc gain \(X_r\)
for the balanced width profile \(p\) throughout \([19/25,1527/2000]\).
At each singleton endpoint row the directed bounds for the
six reflected angular modes are
\[
                        (1.84,1.48,1.32,.96,.52,.08).
\]
The checks use eight directed subintervals of \(u\). Joint
angular comparison gives constant \(5.83\) for the adverse
Hermite head. Together with the reflected score bound this
gives \(C<9.116\) in
\[
     \partial_u^2X_r\ge-CB_-,\qquad \partial_u^2X_r\ge-CB_+,
     \qquad C(u_+-u_-)^2/8<0.000188772452 .
\]
The degrees at least six have nonnegative curvature since
\(3u_+^2<5\).

The two relative endpoint reserves are \(1/1600\) and
\(10^{-5}\). Apply the chord comparison with
\(B_*=\min(B_-,B_+)\). The directed margin in the strict
coefficient test
\[
 (\sqrt{1/1600}+\sqrt{10^{-5}})^2>C(u_+-u_-)^2/2
\]
exceeds \(0.00003802407\). This excludes every nonconstant
width profile throughout the join. Constant widths with equality
give only the regular simplex by the fixed-width angular equality
argument. The adjoining interval, planar dimension reduction
and Gaussian-to-discrete transfer give the stated Gaussian
result and the sharp asymptotic balanced low-influence voting
inequality through \(1527/2000\).

~~~sh
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_reflected_join_7635.py
~~~

[Directed join checker](check_three_cell_profile_reflected_join_7635.py)
· [Retained right endpoint](three_cell_profile_reflected_join_7635_verification.json.xz)
· [Gaussian-to-discrete transfer](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md)
