# The relative reserve at \(197/250\) and its continuation

Let \(r_0=393/500\), \(r_1=197/250\), and \(r_2=3941/5000\).
For a balanced circular width profile \(p\), write \(X_r(p)\) for
its independent centered-arc gain relative to the simplex.
Keep the fixed angular penalty \(D_*=\max(D_{66},D_{74})\)
from the reflected join. Let \(B_{r_1}\) be the quadratic
norm in the initial flat row at \(r_1\). For all nonconstant
balanced widths,
\[
              X_{r_1}(p)-D_*(p) < -B_{r_1}(p)/200000.
                                                               \tag{R9a}
\]
The same angular correction is valid for genuine partitions
through \(r_2\). The consecutive certified simplex interval
extends through \(197/250+1/20000000=0.78800005\), with
relative reserve \(1/10000000\) at the new endpoint.
This includes uniqueness and the balanced low-influence
voting bound.
[Endpoint comparison and equality](THREE_CELL_PROFILE_REFLECTED_JOIN_788.md)

## Retaining the lineage reserve in the terminal comparison

Set \(d_1=1-r_1^2\), \(t=d_1 y^2\), \(z=p-(1/3)\mathbf1\),
and \(dn=2y e^{-d_1 y^2}\,dy\). Thus
\(B_{r_1}=d_1\int W_0 |z|^2\,dn\). Write
\(\epsilon=1/200000\). If \(X_{r_1}-D_*\ge-\epsilon B_{r_1}\),
then \(X_{r_1}\ge-\epsilon B_{r_1}\), which is precisely the
adverseness allowed in the live recurrence that supplies
stages \(66\) and \(74\). In each state
\[
           B_{r_1}/d_1
             \le\int W_j|z|^2\,dn
             \le N_j A_j^2,\qquad j=66,74 .
\]
The first inequality follows from the row updates. The checker
also compares the polynomial coefficients directly on \([0,10]\).
For a difference polynomial it bounds the constant coefficient
from below and charges each negative coefficient at the
largest power of \(10\). The two lower bounds exceed
\(0.59976\) and \(0.62549\) before the common Gaussian factor.
The exterior rows agree. The second inequality is the live
modal norm cap, and it excludes \(A_j=0\) for a nonzero defect.
[Positive-reserve recurrence](THREE_CELL_STAGE74_WIDE_ANGULAR_TERMINAL.md)

Keep the zero-reserve signed modal operators and their price
witnesses. Their completed-square inequalities depend on the
profile via the raw ratio and the second tilted budget. Their
algebraic fields are unchanged. Recompute the tilted resolvents
on the \(\epsilon\)-adverse cone. The first tilted raw ratios
are below \(1.879475\) and \(1.774094\), respectively. Thus the
two original raw grids through \(47/25\) and \(71/40\) still
cover them. If \(S_j(\epsilon)\) is the upper second tilted
coefficient used by the terminal comparison, its normalized
fee increases by at most
\[
             \frac{r_1^2}{32\pi^2}
                      \big(S_j(\epsilon)-S_j(0)\big)_+ .
\]
Together with \(\epsilon N_j\), this costs less than
\(5.969\cdot10^{-6}\) on Stage 66 and \(5.849\cdot10^{-6}\)
on Stage 74, in \(d_1 A_j^2\) units.

The Stage 66 unbinned comparison inserts the old directed
first-tilt cap \(R_{\rm old}\) directly in its signed scalar
shape. With the new cap \(R_{\rm new}\), the extra cost is at most
\[
 \frac{r_1}{2\pi}\,25(127/2000)^2 R_{\rm new}
                  (R_{\rm new}-R_{\rm old})_+
      <4.56\cdot10^{-7}
\]
in the same units. Indeed its coefficient multiplies the actual
raw ratio, which is at most \(R_{\rm new}\). The price witness
and its carried angular loss remain available after charging
this amount. At Stage 74 amplitudes at most \(3/40\), the
transport estimate integrates the same nonnegative first-tilt
shape. Adding the new overhead to its growth term leaves
positive slack greater than \(0.0013091\) against
\(\delta(41/100)^2\), so \(A_{66}<0.997 A_{74}\) still holds.
This joins the Stage 66 result to the Stage 74 strips.
[Modal transport and upper branches](THREE_CELL_STAGE74_MODAL_TRANSFER.md)
· [Unbinned Stage 66 comparison](THREE_CELL_STAGE66_CARRIED_ANGULAR_TERMINAL.md)

| Terminal branch | Minimum excess beyond the new reserve in \(d_1 A_j^2\) units |
| --- | ---: |
| Stage 66 unbinned | \(3.5759\cdot10^{-6}\) |
| Stage 66 raw bins | \(1.1403\cdot10^{-4}\) |
| Stage 74 through \(2/25\) | \(2.9941\cdot10^{-3}\) |
| Stage 74 through \(21/250\) | \(1.9415\cdot10^{-4}\) |
| Stage 74 through \(12/125\) | \(4.1511\cdot10^{-6}\) |

Above \(12/125\), the previous cover already gives
\(X_{r_1}/d_1<-1.39\cdot10^{-5}\) with the old tilt budget.
The revised upper on \((X_{r_1}+\epsilon B_{r_1})/d_1\) is
obtained by adding the Stage 74 overhead times
\((2552619/10000000)^2\). It is below \(-1.35\cdot10^{-5}\).
A separate replay with the enlarged tilt budget and each cell's
individual amplitude bound gives an upper below
\(-1.3819\cdot10^{-5}\). Since \(D_*\ge0\), this completes
the contradiction on the entire modal domain and proves (R9a).
[Complete signed-feature cover](THREE_CELL_PROFILE_REFLECTED_JOIN_788.md#complete-stage-74-endpoint-comparison)

## Validity of the fixed angular correction through \(3941/5000\)

Put \(d_j=1-r_j^2\) and \(R=11/5\). Both angular corrections
remain valid on the enlarged band \([r_0,r_2]\), with the original
radial coordinate \(t=d_1y^2\). Their maxima and good sets
continue to refer to the same physical profile.
[Original narrow correction](THREE_CELL_STAGE66_CARRIED_ANGULAR_TERMINAL.md#a-uniform-pair-coefficient)
· [Original wide correction](THREE_CELL_STAGE74_WIDE_ANGULAR_TERMINAL.md#a-wider-first-harmonic-mass-cube)

## First coefficient on each cube

Write \(d_r=1-r^2\), \(\Sigma=y^2+w^2\), \(a_r=2rd_1yw/d_r\), and
\(\zeta=1+Kr_1/4\). The true radial–angular coefficient in units of
\(d_1\,dm_\zeta(y)dm_\zeta(w)\), before the angular lower factor, is
\[
 H_r(y,w)=\frac{\pi d_1}{4d_r\zeta^3yw}
       \exp\big[(\zeta-d_1/d_r)\Sigma\big].
\]
On the appropriate mass cube, the first lower factor is
\(c a_r e^{-K a_r/4}\). The frozen first coefficient is
\[
 k_1(y,w)=\frac{\pi r_0 c}{2\zeta^3}
              \left(\frac{d_1}{d_0}\right)^2
            \exp\!\left[\frac{Kr_0d_1}{4d_0}(y-w)^2\right].
\]
The log ratio of the actual lower coefficient to \(k_1\) equals
\[
 \log(r/r_0)+2\log(d_0/d_r)
 +\left[\zeta-\frac{d_1}{d_r}\left(1+\frac{Kr}{4}\right)\right]\Sigma
 +\left[\frac{Krd_1}{4d_r}-\frac{Kr_0d_1}{4d_0}\right](y-w)^2 .
\]
The last term is nonnegative. Replace the first two terms by their
values at \(r_1\). The bracket on \(\Sigma\) is nonpositive and decreasing
on \([r_1,r_2]\), so replace it by its value at \(r_2\) and use
\(\Sigma\le2R^2\). The resulting lower log bounds exceed \(0.00785\)
for \(K=1531/1000\) and \(0.00667\) for \(K=21/10\).

## Second coefficient on the narrow cube

The separate narrow-cube coefficient has \(K=1531/1000\),
\(c=1/10\), and
\[
 k_2(y,w)=\frac{\pi d_1}{4d_0\zeta^3yw}
             \exp[(\zeta-1)\Sigma]\min\{C(a_0),C(a_1)\},
\]
where \(a_j=2r_j d_1 yw/d_j\), \(v=3/16\), and the two branches of \(C\)
are \(a e^{av}/10\) for \(a\le16/19\) and
\((1+v)a^2e^{1-a}/10\) thereafter.

Put \(\xi=a_0/a_1=r_0d_1/(r_1d_0)\). For \(a_1\ge5\), compare
\(k_2\) with \(k_1\) using \(\min C\le C(a_1)\) and \(\Sigma\le2R^2\).
The resulting log upper bound on \(k_2/k_1\) is
\[
 \log(1+v)-\log\xi+\log a_1+1-a_1+K\xi a_1/4
       +K(r_1-r_1\xi)R^2/2 .
\]
Its derivative is negative on \([5,\infty)\), and its value at \(5\)
is below \(-0.2833\). Thus that part of the window only needs \(k_1\).

For \(a_1\le5\), the inequality \((R^2-y^2)(R^2-w^2)\ge0\) gives
\(\Sigma\le U=R^2+(5/(2r_1R))^2\). Put \(D=d_1/d_2\) and
\(k=r_2D/r_1\). The actual angular parameter satisfies
\(a_1\le a_r\le k a_1\le5k<200/39\). In the second branch
\((\log C)'(a)=2/a-1>-61/100\) on this range. Its derivative in the
first branch is positive, and the two values join continuously.
Consequently
\(C(a_r)/\min(C(a_0),C(a_1))\ge e^{-(61/100)5(k-1)}\).
For \(D_r=d_1/d_r\in[1,D]\), use
\(\log D_r\ge(D_r-1)/D\). The true coefficient \(H_r C(a_r)\)
then exceeds the frozen \(k_2\) by a log margin at least
\[
 \log(d_0/d_1)-(D-1)(U-1/D)-(61/100)5(k-1)>2.93\cdot10^{-5}.
\]
This verifies both members of the maximum on the narrow cube.
The pair counting and the wide-cube coefficient are those of
the original corrections. The good sets and gamma measures are
unchanged because the physical coordinate and \(\zeta\) were fixed.

## The right step and the next reflected chord

The signed-strip Schur replay gives \(Q'_r/B_{r_1}<98\) for
all \(r\in[r_1,r_2]\). Score regret is nondecreasing at fixed
physical widths. Since \(D_*\) is independent of \(r\),
\(X_r-D_*\) therefore has upper slope \(98B_{r_1}\).
Integrating (R9a) to \(r_1+1/20000000\) leaves relative reserve
\[
     \frac1{200000}-\frac{98}{20000000}=\frac1{10000000}.
\]
The strict width comparison, equal-width equality case and
dimension reduction give the stated unconditional interval.
[Signed-strip derivative](THREE_CELL_SIGNED_STRIP_SLOPE_786.md)
· [Score-regret monotonicity](THREE_CELL_FIXED_ANCHOR_CONTINUATION_786.md#monotonicity-of-the-score-regret)

There is also a longer conditional join. In
\(u=r/\sqrt{1-r^2}\), the signed score integration and the
joint Hermite curvature bound give
\((X-D_*)''\ge-6.86 B_{r_1}\) on \([r_1,r_2]\).
The rate guards keep all degrees \(m\ge6\) in the favorable
curvature range. The lower-degree part uses the five-degree
reflected bound with the new initial row. The full chord
charge is below \(2.522238\cdot10^{-6}\), smaller than the
left reserve by more than \(2.477762\cdot10^{-6}\).
Consequently a nonpositive bound on \(X_{r_2}-D_*\) for
every balanced width profile suffices for strict comparison
at every interior rate of this band. Strictness of that
endpoint bound for nonconstant widths also gives uniqueness
at \(r_2\). The direct endpoint comparison at \(r_2\) remains open.
[Signed reflected curvature](THREE_CELL_FIXED_ANCHOR_CONTINUATION_786.md#conditional-chord-to-197250)

## Replay

The reserve checker can use the established terminal margins
as premises, or replay the underlying fixed-state comparisons.
The new directed bound retains the previously authenticated
gain sequence and does not change any gain price.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage74_relative_reserve.py --replay-high
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_frozen_angular_78820.py

[Relative reserve checker](check_three_cell_stage74_relative_reserve.py)
· [Frozen angular and right-band checker](check_three_cell_frozen_angular_78820.py)
