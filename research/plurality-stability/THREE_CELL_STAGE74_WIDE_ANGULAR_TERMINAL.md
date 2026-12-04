# Stage-74 carried angular comparison on the band \([3/40,2/25]\)

Let \(r_-=393/500\), \(r_+=197/250\), and \(d_\pm=1-r_\pm^2\).
Use the live Stage-74 state at \(r_+\) with lineage reserve \(1/200000\),
following the verified eleventh gain \(339/100\) at Stage 66.
For balanced circular widths with modal amplitude \(A_{74}\in[3/40,2/25]\)
in that Stage-74 state, the zero-reserve terminal comparison for
\(X_{r_+}(p)-D_{\rm wide}(p)\) is strict. The directed normalized
margin exceeds \(3/1000\). The penalty \(D_{\rm wide}\) below is
valid throughout the reflected chord.

[Stage-66 directional gain](THREE_CELL_STAGE66_DIRECTIONAL_788.md)
· [Carried angular comparison and reflected chord](THREE_CELL_STAGE66_CARRIED_ANGULAR_TERMINAL.md)

## A wider first-harmonic mass cube

Use the half-width \(\epsilon=7/100\), the tradeoff \(K=21/10\),
and \(\zeta=1+K r_+/4\). By GAC24–GAC25 the first-harmonic
deficit on this cube is bounded below by
\[
 c_\epsilon |p-q|^2,\qquad
 c_\epsilon=\frac{\sin^2(\pi(1/3-\epsilon))[1-\cos(2\pi\epsilon)]}
                   {12\pi^2\epsilon^2}.
\]
The two-mode absorption in GAC21 replaces the loss coefficient
by \(c_\epsilon a e^{-Ka/4}\) for the radial-angular parameter \(a\).
The checker verifies the trigonometric condition of GAC24 and
that \(K\) exceeds the cube's two-mode tradeoff.

As in CA3, use \(t=d_+ y^2\), the interval \(I=[1/2,11/5]\),
and the gamma probability measure
\[
 dm_\zeta(y)=\frac{4\zeta^{3/2}}{\sqrt\pi}y^2 e^{-\zeta y^2}dy.
\]
Let \(G=\{y\in I:\max_i|p_i(y)-1/3|\le\epsilon\}\).
The fixed carried penalty is
\[
 D_{\rm wide}(p)=d_+\iint_{G\times G}
    k_1(y,w)|p(y)-p(w)|^2\,dm_\zeta(y)\,dm_\zeta(w),
\]
\[
 k_1(y,w)=
 \frac{\pi r_-c_\epsilon}{2\zeta^3}
 \left(\frac{d_+}{d_-}\right)^2
 \exp\!\left[\frac{K r_-d_+}{4d_-}(y-w)^2\right].
\]
This is the first-term minorant of CA3 with its cube and first-mode
coercivity replaced by the values above. In particular
\(S_r(\mathcal A)-S_r(T)\le X_r(p)-D_{\rm wide}(p)\)
for \(r\in[r_-,r_+]\). Only the first-term minorant contributes;
the tighter two-mode cap-Gram coefficient verified on the original
cube is not used on the wider cube.

One may carry \(D_*=\max(D_{\rm narrow},D_{\rm wide})\) in
the reflected chord, using the original penalty \(D_{\rm narrow}\)
of CA3. Both bounds have the same baseline \(X_r\) and hold for
every \(r\) on the chord. The maximum is a single fixed lower
penalty, so it avoids spending either angular deficit twice and
preserves the chord curvature calculation.

[Wide-cube first-mode theorem and absorption](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#exact-first-mode-pairing-on-a-wider-mass-cube)

## Directed comparison on the Stage-74 metric

Use the same clipped scalar shape, paired residual estimate, and
common-good lower minimum as CA4–CA7. The normalization is
\(f=(p-p_*)/A_{74}\) in the live Stage-74 mode. Use first coefficient
\(269001/100000\), residual coercivity \(879/1000\), and signed-shape
constant \(C=24\). The stage's full first-tilt resolvent bounds
\(\theta=R/A_{74}^2<71/40\). As in the original raw-conditioned
comparison, the exact modal and balance prices shift the scalar
center. Each raw price contributes a concave charge in \(\theta\),
so its lower value over a closed raw bin is an endpoint minimum.
The same shifted objective and relaxation on the amplitude bin
enter the scalar calculation and the carried angular bonus.

The receipt contains 16 closed raw-ratio bins with rational prices.
The endpoints are consecutive multiples of \(47/400\), starting
at zero, with the last right endpoint clipped to \(71/40\).
The computation recomputes the signed coefficient, shape floor,
raw resolvent, and second-tilt correction, and uses 8000 radial
panels for the scalar bounds. It verifies all raw bins at once over
\([3/40,2/25]\). The smallest normalized directed margin
was greater than \(0.00328997\) on the fixed fixture.

The Stage-66 and Stage-74 modal amplitudes refer to different
ellipsoids. In the exact bank the radial row, length-normalization,
coefficients and centering differ. Consequently the Stage-66
comparison for \(A_{66}\le3/40\) and this comparison for
\(3/40\le A_{74}\le2/25\) are separate restrictions.
The fixed common angular penalty \(D_*\) accepts both conclusions
on their respective profile sets. The directed [modal transfer](THREE_CELL_STAGE74_MODAL_TRANSFER.md)
joins them through \(A_{74}=2/25\). The chord still needs the
larger-amplitude branch.

[Original raw-binned comparison on the Stage-66 metric](THREE_CELL_STAGE66_RAW_BINNED_ANGULAR_TERMINAL.md)

## Replay

The default route verifies the canonical eleven gain receipts and
continues the same recurrence from Stage 66 to Stage 74 before
matching the terminal fixture and checking the new comparison.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage74_wide_angular.py --workers 4

The `--reuse-proved-prefix` mode recomputes the live states and
matches all input fixtures while importing the already established
upstream support and angular certificates. The `--fixed-only`
mode checks the new directed comparison on the pinned Stage-74
state and does not authenticate the live prefix. The fixed replay
was executed. The Stage-74 fixture is from the exact warm
continuation using the eleventh gain. The full cold route has
not been replayed for this result.

[Directed checker](check_three_cell_stage74_wide_angular.py)
· [Exact fixture and raw-ratio prices](three_cell_stage74_wide_angular_verification.json.xz)
