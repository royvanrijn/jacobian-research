# An angular deficit that can be carried through the reflected chord

Let \(r_-=393/500\), \(r_+=197/250\), \(d_\pm=1-r_\pm^2\),
and let \(X_r(p)\) be the aligned-arc gain for a balanced circular
width profile \(p\). We construct one nonnegative functional
\(D(p)\), independent of \(r\), such that every ordinary planar
partition \(\mathcal A\) with widths \(p\) satisfies
\[
           S_r(\mathcal A)-S_r(T)\le X_r(p)-D(p),
                   \qquad r_-\le r\le r_+.                 \tag{CA1}
\]
Consequently the reflected chord applies to \(X_r(p)-D(p)\) with
the same curvature bound as for \(X_r(p)\). A nonpositive
comparison for this adjusted quantity at \(r_+\) and all balanced
widths would close the open chord. Endpoint equality requires
separate rigidity there.
[Zero-reserve reflected chord](THREE_CELL_FIXED_ANCHOR_CONTINUATION_786.md)

At the actual stage-66 state of the ten-gain recurrence, the
zero-reserve terminal test for \(X_{r_+}(p)-D(p)\) is strict through
modal amplitude \(A=127/2000\) for nonconstant profiles.
Through \(A=27/500\) the test already works with \(D=0\).
The remaining amplitudes are open.

## A uniform pair coefficient

Write \(t=d_+ y^2\) for the radial variable in \(d\nu(t)=e^{-t}dt\).
Take the cube \(|p_i-1/3|\le1/20\). On two cube slices,
(TME8) bounds the first and second cap-Gram deficits below by
\(\gamma_1|p-q|^2\) and \(\gamma_2|p-q|^2\), with
\(\gamma_1=1/10\) and \(\gamma_2=3/40\). The two lower bounds
apply jointly in coefficients \(\lambda\ge4\mu\ge0\).
Use \(a=2r\sqrt{ts}/(1-r^2)\).
The derivative of the angular exponential is \(ae^{az}\) in
the variable \(z=\cos\theta\). Supporting it at
\(v=\gamma_2/(4\gamma_1)=3/16\) when \(a\le16/19\), and at
\(1/a-1\) when \(a\ge16/19\), gives a monotone remainder
with loss coefficient
\[
 C(a)=
 \begin{cases}
  ae^{av}/10,& a\le16/19,\\
  (19/16)a^2e^{1-a}/10,&a\ge16/19 .
 \end{cases}                                                \tag{CA2}
\]
In the first case the tangent has \(\lambda\ge4\mu\), and
in the second case it has \(\lambda=4\mu\). This is the
optimization in (GAC8). The function \(C\) increases to
\(a=2\) and then decreases, so an interval minimum is a
minimum of its endpoint values.

The scalar absorption in (GAC21) gives a second coefficient,
\(ae^{-K a/4}/10\), with \(K=1531/1000\) on this cube.
Take the larger of the two lower bounds on each radial pair.
Circular rearrangement gives a zero lower bound outside the
two cube slices. Thus the same angular kernel supplies at
most one loss per pair.
[Two-mode cap-Gram comparison (TME8)](THREE_CELL_SHARP_TWO_MODE_ENERGY.md#tme4-a-certified-cube-retaining-both-penalties)

[Monotone angular extraction (GAC21–GAC23)](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md)

Put \(\zeta=1+K r_+/4\) and
\[
       dm(y)=\frac{4\zeta^{3/2}}{\sqrt\pi}y^2e^{-\zeta y^2}\,dy.
\]
Use \(I=[1/2,11/5]\) for the two radii. Relative to \(dm(y)dm(w)\),
the Gaussian radial coefficient divided by \(d_+\) is
\[
  \frac{\pi d_+}{4(1-r^2)\zeta^3yw}
       \exp\!\left[\left(\zeta-\frac{d_+}{1-r^2}\right)
                          (y^2+w^2)\right].
\]
Multiplying by the first angular coefficient and using the
separation term in (GAC22) gives the common lower coefficient
\[
  k_1(y,w)=
       \frac{\pi r_+}{20\zeta^3}\frac{r_-}{r_+}
       \left(\frac{d_+}{d_-}\right)^2
                  \exp\!\left[\frac{K r_-d_+}{4d_-}(y-w)^2\right].
\]
Indeed \(2r/(1-r^2)^2\), \(Kr/(4(1-r^2))\), and
\(r^2/(1-r^2)+Kr/(4(1-r^2))\) are increasing in \(r\).
For (CA2) use instead
\[
  k_2(y,w)=
  \frac{\pi d_+}{4d_-\zeta^3yw}e^{(\zeta-1)(y^2+w^2)}
       \min\!\left\{C(2r_-d_+yw/d_-),\, C(2r_+yw)\right\}.
\]
Both bounds hold throughout \([r_-,r_+]\). Define \(k=\max(k_1,k_2)\),
and let \(G=\{y\in I:\max_i|p_i(y)-1/3|\le1/20\}\). Then the
single functional
\[
 D(p)=d_+\iint_{G\times G}
                    k(y,w)|p(y)-p(w)|^2\,dm(y)dm(w)        \tag{CA3}
\]
satisfies (CA1). Because \(D\) is independent of \(r\), the
left reserve and curvature comparison survive subtracting it.

## Pointwise minimization with the actual mass radius

Use the normalized defect \(f=(p-p_*)/A\) and the unit modal
direction \(e\) in the live spectral state.
The inner-product measure is \(W\,dn\) with
\(dn(y)=2y e^{-d_+y^2}\,dy\). For a closed amplitude bin
\(A\in[a_-,a_+]\), the existing signed shape, raw-moment
bound and second-tilt fee give the pointwise lower cost
\[
 V_y(f)=\delta|f-g(y)e|^2+
       \tau_y |f|^2\max(s,c-u|f|-v_4|f|^2),               \tag{CA4}
\]
where \(u=c_3a_+\), \(v_4=c_4a_+^2\),
\(s=F_0-P\), \(c=c_2-P\), and \(P\) includes
the \(a_+^2\) charge on the raw-moment square.
Here \(g\) includes the known modal and balance prices.
The object is to bound \(\int V_y\,W\,dn+D(p)/(d_+ A^2)\)
below by the existing scalar growth and price charge.
The proof of (CA4) and the charge is the same as in the
stage-58 test, evaluated in the stage-66 metric and with the
pointwise shape selected at \(a_+\).
[Stage-58 modal and balance prices](THREE_CELL_STAGE58_ZERO_RESERVE_LOW.md)

The width simplex gives \(|f|\le \sqrt{2/3}/a_-\) when \(a_->0\).
Write \(M\) for the corresponding outward upper cap used
in the scalar minimum, and take \(M=\infty\) if \(a_-=0\).
At fixed \(|f|\), alignment with \(g(y)e\) minimizes (CA4).
For \(g(y)\ne0\) write \(\eta=|f|/|g(y)|\); division by
\(|g(y)|^2\) leaves a scalar polynomial maximum of a
quartic and a quadratic. Use the actual upper constraint
\(\eta\le M/|g(y)|\) where it is below two. At larger
\(\eta\) the residual square alone gives at least \(\delta\),
the cost at \(\eta=0\). The pointwise value at \(g=0\)
can be bounded by zero.

The checker bounds the two polynomial branches separately,
using outward enclosures of the positive switch point.
On a quartic subinterval where the derivative has fixed sign,
it uses the appropriate endpoint. Otherwise it bisects
or applies the midpoint derivative error, giving a directed
lower minimum on the entire feasible interval. This keeps
the amplitude-dependent radius even near \(y=0\), where
\(g\) need not stay bounded.

## Pair loss in excess of the pointwise minima

For \(y\in I\), let \(x_*\) solve \(c-u x_*-v_4x_*^2=s\).
The checker bounds the scalar optimizer \(h\) of (CA4)
on the ray in the direction of \(g(y)e\).
It verifies \(h<x_*\), \(h<M\), and positivity of the
quartic derivative at \(x_*\). The derivative of the
quartic is concave on the nonnegative axis, so it has a
single crossing from negative to positive before \(x_*\)
when \(g\ne0\). The quadratic tail has larger derivative
at the join and stays increasing. If \(g=0\), take \(h=0\).

There is an exact quadratic growth bound about this
pointwise optimizer. With \(x=|f|\le x_*\) and using the
equation at \(h\),
\[
 V_y(x)-V_y(h)
  =(x-h)^2[\delta+\tau_y(c-u(x+2h)-v_4(x^2+2xh+3h^2))]
\]
on the aligned ray. Thus the right side is at least
\(b_y(x-h)^2\), where
\[
 b_y=\delta+\tau_y[s-2uh-v_4(2x_*h+3h^2)] .
\]
This bound extends to the floor branch. Its curvature
coefficient is \(\delta+\tau_y s\). Its right derivative
at the join, divided by \(2(x_*-h)\), is
\[
 \delta+\tau_y s-
   \tau_y h\,\frac{c-s-(3/2)uh-2v_4h^2}{x_*-h}
 \ \ge\ \delta+\tau_y[s-uh-v_4h(x_*+h)]\ \ge\ b_y.
\]
The first inequality uses \(c-s=u x_*+v_4 x_*^2\).
Also \(b_y\le\delta|g|/h\) when \(h>0\), by the
stationary equation at \(h\). Accounting for the squared
distance lost by changing the direction of \(f\) now gives
\[
 V_y(f)\ge \min_{|z|\le M} V_y(z)
               +b_y|f-\operatorname{sgn}(g(y))h(y)e|^2 .
                                                                  \tag{CA5}
\]
For \(h=0\) the direction term vanishes. The checker
verifies positive \(b_y\) on every retained angular interval.

Write \(H_y=\operatorname{sgn}(g(y))h(y)\) and
\(\ell_y=b_y(d(W\,dn)/dm)(y)/(2m(I))\).
The integral of the last term of (CA5) on \(I\) equals the
integral of its two copies over \(I\times I\), with
coefficients \(\ell_y,\ell_w\). If
\(|f(y)|,|f(w)|\le L=\sqrt{3/2}/(20a_+)\), both mass
vectors are in the cube. Weighted Cauchy–Schwarz bounds the
paired residual and angular loss below by
\[
 \frac{(H_y-H_w)^2}{\ell_y^{-1}+\ell_w^{-1}+k(y,w)^{-1}} .
                                                                  \tag{CA6}
\]
Otherwise at least one of the two residual charges is at
least the smaller of \(\ell_y(L-|H_y|)_+^2\) and
\(\ell_w(L-|H_w|)_+^2\).
Use the minimum of these cases. No additional residual
allowance is needed. The bound is in excess of the same
pointwise minima used in the clipped scalar comparison.
The verifier bounds the entire pair rectangle and uses
the exact gamma mass of each one-dimensional cell.

## A common good set for all pairs

The case minimum in (CA6) can be strengthened by requiring that
each radius makes the same good or bad choice for all its partners.
Let \(I'\) be a union of angular cells contained in \(I\) and use
\(m(I')\) in the two-copy residual allocation. In cell \(i\), let
\(m_i\) be the total mass and \(s_i\in[0,1]\) the fraction of it with
\(|f|\le L\). A bad point contributes its full residual cost
without allocating any of that cost to pairs. For good points,
allocate the residual only to pairs with other good points.
The integral of these allocations consumes at most the available
good residual, since their partner mass is at most \(m(I')\).

For each cell take a lower bound \(b_i'\) for the residual
density \(b_y\,d(W\,dn)/dm\), and a lower bound \(u_i\ge0\) for
\((L-|H_y|)_+^2\). For each pair of distinct cells take a
lower bound \(g_{ij}\) for the good cost in (CA6).
The resulting lower energy is
\[
  \sum_i m_i b_i'u_i(1-s_i)
     +2\sum_{i<j}m_i m_j g_{ij}s_is_j .                     \tag{CA7}
\]
On each coordinate this is affine, so it attains its minimum
at a vertex of the cube. All the displayed coefficients are
nonnegative, which permits replacing masses and costs by their
directed lower endpoints and rounding the resulting coefficients
down to the grid \(2^{-50}\mathbb Z\).

In the rounded energy, fix a vertex as good if its bad cost
is at least the sum of its edges to already good or undecided
vertices. Fix it as bad if its bad cost is at most the sum of
its edges to already good vertices. These choices preserve the
minimum. For any undecided vertices start from the all-good
value and subtract the positive excess of each vertex's incident
edge sum over its bad cost. This overestimates the decrease,
since deleting two bad vertices may remove their shared edge
only once. The result is a lower bound on (CA7). Take the maximum
of this bound and the pairwise case minimum, both on \(I\) and
on the union of cells with a strictly positive lower bad cost.
Thus all comparisons use the same angular budget.

## Replay

The checker uses the pinned stage-66 state from the ten-gain prefix.
[Verified tenth activation](THREE_CELL_STAGE58_DIRECTIONAL_788.md)
Each adjacent amplitude bin is closed. It sums the directed
clipped quartic comparison and the independent lower charge
(CA5)–(CA7) on bins above \(27/500\).
The weakest directed margin exceeds \(0.00024780\)
in the normalized comparison. The retained angular functional
is the same for every bin and every correlation on the chord.
The radial comparison uses 30,000 intervals on \([0,6]\),
and the pair comparison uses 180 intervals on \([1/2,11/5]\).
The default replay matches the live stage-66 state exactly.
Pass --fixed-late-only to replay the terminal calculation
on the pinned state.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage66_carried_angular.py --workers 4

[Directed checker](check_three_cell_stage66_carried_angular.py)
