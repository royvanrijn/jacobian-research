# Reflected-curvature join from 0.7635 to 0.7655

The regular three-cell simplex uniquely maximizes balanced
Gaussian noise stability through \(1531/2000=0.7655\), up to rotations,
relabelling and null sets. The extension from \(1527/2000\) uses
that endpoint's ordinary \(10^{-5}\) reserve and a fresh
\(1/780\) reserve at \(1531/2000\).

[The preceding reflected join](THREE_CELL_PROFILE_REFLECTED_JOIN_7635.md)
· [The reflected curvature bounds](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)

## A strong singleton reserve at \(1531/2000\)

Use the corrected polynomial-tilt phase comparison. The
canonical stronger-reserve wrapper uses \(2-\tau-1/780\)
in all the adverse resolvents and \(2-1/780\) in the final
norm test. It disables the alternative angular terminal
test. The directed tilted-mean trial gains are \(n/50\) for
\(n=169,168,\ldots,70\), tested against the simultaneous
raw and tilted-mean upper bounds from the current stage.

The stronger run recomputes the projected first sine bound at
stage 25. The earlier smaller-reserve support fails its
low-amplitude test in the larger adverse region. The fresh
tilted resolvent handles amplitudes through \(21/100\),
and the remaining rational domain is covered by 55 priced
and 32 analytic boxes with directed upper bound below
\(2.244767348<9/4\). This certifies the conditional gain
\(11/5\) for the same adverse profile set. The checker verifies
every box and the exact cover, and matches the live stage
data before applying the gain. The later scalar mean-cap
gains reach \(83/25\) at stage 34.

The retained proof ends after 35 updates with norm plus
omitted trace below \(1.971806641028\).
It establishes the strong singleton reserve \(1/780\)
relative to the initial flat row at \(1531/2000\).
The reserve is used throughout the gain chain.

[Consistent reserve wrapper](check_three_cell_profile_sine_larger_reserve.py)
· [Balance-projected tilted support](check_three_cell_tilted_resolvent_sine.py)

## Directed chord and equality

For the same balanced physical radial profile, let \(X_r\)
be the aligned-arc gain and use \(u=r/\sqrt{1-r^2}\).
The directed radial block norms for the reflected head
on each endpoint singleton row are
\[
                        (1.82,1.45,1.30,.96,.53,.10).
\]
Their joint angular bound is \(5.83\). Every Hermite degree
at least six contributes nonnegative curvature throughout the
join. The reflected score term and the head together give
\(C<9.045\) with
\[
    \partial_u^2X_r\ge-CB_-,\qquad \partial_u^2X_r\ge-CB_+,\qquad
                  C(u_+-u_-)^2/8<0.000063024555 .
\]
The two endpoint rows \(B_\pm\) are the singleton initial
flat rows in the corresponding directed phase proofs.

The chord comparison with \(B_*=\min(B_-,B_+)\) is strict
on nonconstant profiles because
\[
 (\sqrt{10^{-5}}+\sqrt{1/780})^2>C(u_+-u_-)^2/2 .
\]
The directed margin exceeds \(0.00126640\). The angular
equality statement handles constant widths. The preceding
contiguous interval, planar dimension reduction, and the
Gaussian-to-discrete transfer give the asserted unrestricted
Gaussian result and the sharp asymptotic balanced
low-influence voting inequality.

~~~sh
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_reflected_join_7655.py
~~~

[Directed join checker](check_three_cell_profile_reflected_join_7655.py)
· [Retained strong singleton](three_cell_profile_reflected_join_7655_verification.json.xz)
· [Gaussian-to-discrete transfer](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md)
