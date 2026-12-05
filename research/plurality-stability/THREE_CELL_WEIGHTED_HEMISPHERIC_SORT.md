# Weighted reflection sorting with a hemispheric spill bound

Let \(f=1_A\) be an actual ordinary balanced planar three-cell
Gaussian noise-stability maximizer at \(r\in[.90,.91]\).
Fix a labeled centered simplex \(T\) with sector bisectors \(c_i\).
Write
\[
 \delta=\sum_i\gamma_2(A_i\cap\{x:c_i\cdot x<0\}).
\]
Then \(\delta\le7\cdot10^{-25}\) forces the simplex, by effective
entry into the directed winner basin. In addition, for the matching
cyclic projection \(P\), a maximizer with
\(S_r(f-Pf)\ge .06\) must have \(\delta>10^{-15}\). The second
statement can be applied for each choice of labeled reference.
[Hemispheric support comparison and original spill bound](THREE_CELL_HEMISPHERIC_COMPARISON.md)
· [Directed winner basin](THREE_CELL_LARGER_WINNER_BASIN.md)

The spill is directly observable on the cyclic average \(F=Pf\).
The three forbidden-hemisphere indicators are jointly rotation
and label equivariant, so their vector is fixed by \(P\).
By self-adjointness of \(P\), pairing with \(f\) or with \(F\)
gives the same \(\delta\). This allows the spill criterion and
the cyclic angular-loss trace to use the same projected field.

## Sorting the overlaps preserves or increases energy

The balanced hemispheric repair in (HC2) gives an ordinary balanced
\(B\) supported in the allowed hemispheres, at distance at most
\(2\delta\) from \(A\). Since agreement changes only when one of the
two endpoints changes label, its deficit
\(\epsilon=S_r(T)-S_r(B)\) satisfies \(0\le\epsilon\le4\delta\).

Each angular circle has three disjoint binary overlap intervals of
width \(2w=\pi/3\), separated by pure-label intervals. On each circle
and each overlap, keep the mass of each incident label exactly as
in \(B\). Increasingly sort the two labels inside each overlap
about its reference ray, keeping these masses. Denote the result
by \(B_{\mathrm{sort}}\). Then
\[
                           S_r(B_{\mathrm{sort}})\ge S_r(B).
                                                               \tag{HS1}
\]
To see this, maximize over fractional assignments supported in the
hemispheres with precisely these fixed overlap masses on almost
every radius. The feasible set is weakly compact in \(L^2(\gamma_2)^3\).
For weak closure of the conditional constraints, test each constrained
angular integral against bounded measurable functions of the radius.
The OU quadratic form is weakly continuous by compactness.

A maximizer is ordinary. Otherwise some two incident labels in
one overlap both exceed a fixed positive number on a set \(E\)
of positive mass. In each circular slice split \(E\) into two
equal angular masses, using the first position where its cumulative
angular mass reaches the halfway value. The split is measurable
by the rational tests for the cumulative mass. A signed transfer
between the labels with opposite signs in the two halves preserves
each circular overlap mass and is admissible in both directions
at small amplitude. Strict positivity of the OU quadratic form
excludes this fractional midpoint.

A reflection about any angle \(-w<\theta<w\) relative to an
overlap's reference ray swaps reversed pairs as in the hemispheric
comparison. Both ends of any reversal are in that same overlap.
Indeed the reversed labels must be \(i\) at the larger angle and
\(j\) at the smaller angle. The support restriction \(i\) to angles
at most \(w\) and \(j\) to angles at least \(-w\) puts both angles
in the overlap. Thus the swap preserves the fixed circular
overlap masses. Its gain is strictly positive whenever a positive
measure set is reversed, by the folded Mehler identity and the
ordered witness used below. Fubini over the reflection angle
forces the increasing sort on every overlap, up to null sets.
This identifies the constrained maximizer and proves (HS1).
[Reflection swap on a hemisphere](THREE_CELL_HEMISPHERIC_COMPARISON.md#polarization-inside-the-allowed-supports)

## A weighted inversion estimate

For a fixed overlap, measure positive angular displacement \(\psi\)
from a reflection axis \(\theta\). A reversed pair has
\(0<\psi\le w\) and radius \(s\). On the positive side of this
reflection take witness points of radial coordinate \(t\) and
relative angle \(\zeta\) in
\[
 \tfrac38s+\tfrac18\le t\le\tfrac38s+\tfrac38,\qquad
 w+|\theta|<\zeta<w+|\theta|+\pi/36.
\]
Write \(v=\mathbf e_j-\mathbf e_i\) for the increasing label
contrast. For each witness \(y\),
\(v\cdot(1_B(y)-1_B(R_\theta y))\ge1\). The positive point is
past the overlap, where it cannot have label \(i\). The negative
point cannot have label \(j\). The point at the smaller absolute
angle has absolute angle in \([w,w+\pi/36]\), in the corresponding
pure-label sector. This gives the stated margin even if the
farther point has the spectator label.

For \(0<s\le9/2\), the Gaussian-relative reflected kernel
\(W_\theta(x,y)=M_r(x,y)-M_r(x,R_\theta y)\) has
\[
                    \int_{\rm witness} W_\theta(x,y)\,d\gamma_2(y)
                     \ge \frac{s\psi}{8000}e^{-2s^2}.              \tag{HS2}
\]
Indeed the angular separation between \(x\) and the witness
is at most \(65^\circ\), so its cosine exceeds \(c_0=21/50\).
The conditional Gaussian density in \((t,\zeta)\) is bounded
below by
\[
 \frac{t}{2\pi(1-r^2)}
 \exp\left(-\frac{(t-rs c_0)^2+r^2s^2(1-c_0^2)}
                  {2(1-r^2)}\right).
\]
The bound follows by replacing the actual cosine by \(c_0\) in
the original exponent before completing the square. Here
\(|t-rs c_0|\le3/8\) and \(r^2(1-c_0^2)/(2(1-r^2))<2\).
Integration over the displayed radial and angular ranges gives
at least \(e^{-2s^2}/1000\) before the reflection factor.
The ratio of the two kernels at \(y,R_\theta y\) gives the
factor \(1-e^{-2r s t\sin\psi\sin\zeta/(1-r^2)}\). Its exponent
is at least \(u_0=(.90/(8(1-.90^2)))s\sin\psi\), using
\(t\ge1/8\) and \(\sin\zeta\ge1/2\). Since \(u_0\le27/20\)
on this truncated range, \(1-e^{-u_0}\ge u_0/(1+u_0)
\ge s\psi/8\). The checker verifies the scalar constants.

With \(E_\theta\) the reversed positive-side pairs, the gain
of swapping all these pairs is at least twice the integral
of (HS2) on \(E_\theta\cap\{s\le R\}\) for any \(R\le9/2\).
The other interactions are nonnegative by the reflection sort
identity. The swapped partition is still balanced and hemispheric,
so its stability is at most \(S_r(T)\) by (HC1), and the gain
is at most \(\epsilon\).
[Exact reflected gain](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#exact-comparisons-within-reflection-orbits)

Let \(m(s)\) be the angular Lebesgue mass of mistakes on either
side of the sorted switch at radius \(s\) in this overlap.
Every pair of mistakes on opposite sides constitutes an
inversion. The integral of their angular separation is at least
\(m(s)^3\). On each side the first moment of distance from the
switch is at least \(m(s)^2/2\), by filling the immediately
adjacent interval first. Use the other side's mass \(m(s)\)
to integrate the two distance terms. With
\(d\nu(s)=s e^{-s^2/2}ds\), integrate the reflection gain
over \(-w<\theta<w\). The change of variables
\((\alpha,\beta)=(\theta-\psi,\theta+\psi)\) gives
\(d\theta\,d\psi=\tfrac12 d\alpha\,d\beta\) and
\(\psi=(\beta-\alpha)/2\). It follows that
\[
  \int_0^R m(s)^3 s e^{-2s^2}\,d\nu(s)
             \le \frac{4\pi^2}{3}\,8000\,\epsilon .
\]
Hölder bounds \(\int_0^R m\,d\nu\) by the cube root of this
right side times
\[
 \left(\int_0^R \sqrt{s}\, e^{s^2/2}\,ds\right)^{2/3}
 \le \left(\frac{2}{\sqrt R}e^{R^2/2}\right)^{2/3}.
\]
The inequality uses \(R^2-s^2\ge R(R-s)\). The mismatch on
one overlap at fixed radius is \(m(s)/\pi\). Add the three
overlaps and the omitted radial probability to obtain
\[
 d(B,B_{\mathrm{sort}})
 \le e^{-R^2/2}+
        \left(\frac{144\cdot8000}{\pi R}e^{R^2}\epsilon\right)^{1/3}.
                                                               \tag{HS3}
\]

## Entry and the large-defect branch

The sharp arc estimate in the hemispheric comparison gives a
rotation \(T_\alpha\) of the labeled reference with
\(d(B_{\mathrm{sort}},T_\alpha)^2
 \le13000(S_r(T)-S_r(B_{\mathrm{sort}}))\).
The sorted partition satisfies the required angular spread,
since every switch lies in its designated overlap.
By (HS1) the deficit on the right is at most \(\epsilon\);
no sorting mismatch is charged to that deficit. Consequently
\[
 d(A,T_\alpha)\le 2\delta+e^{-R^2/2}
          +\left(\frac{144\cdot8000}{\pi R}e^{R^2}4\delta\right)^{1/3}
          +\sqrt{13000\cdot4\delta}.
\]
At \(R=21/5\) and \(\delta\le7\cdot10^{-25}\) the bound is
less than \(1/2500\), so the strict winner basin applies.
Since \(T_\alpha\) has the reference cyclic orientation, it is
fixed by \(P\). Orthogonal projection and OU contraction give
\[
                     S_r(f-Pf)\le\|f-1_{T_\alpha}\|_2^2
                                    =2d(A,T_\alpha).
\]
At \(R=3\) and \(\delta\le10^{-15}\) the distance bound is less
than \(.03\), which excludes \(S_r(f-Pf)\ge .06\). All margins
use the uniform rate band of the original hemispheric theorem.
[Arc distance bound](THREE_CELL_HEMISPHERIC_COMPARISON.md#sharpening-the-arc-distance-estimate-without-a-new-matrix-replay)

    .venv/bin/python -B research/plurality-stability/check_three_cell_weighted_hemispheric_sort.py
