# A balanced radial diffusion for smoothing exterior widths

Use \(t=\log R\). The radial Gaussian probability measure becomes
\[
        d\mu(t)=e^{2t}\exp(-e^{2t}/2)\,dt .
\]
The perimeter weight for angles, before division by \(2\pi\), is
\(d\nu(t)=e^{-t}\,d\mu(t)\). Define the reversible diffusion
\[
       L=\partial_t^2+(2-e^{2t})\partial_t,\qquad P_\tau=e^{\tau L}.
\]
It smooths circular label widths, preserves exact Gaussian balance,
and contracts a weighted derivative cost. The derivative cost
also controls the exact Gaussian perimeter of one-arc layouts.

## Balance, slope, and weighted derivative contraction

Let \(p:\mathbb R\to\Delta_3\) be a width profile with
\(\int p_i\,d\mu=1/3\), and set \(p^\tau=P_\tau p\) componentwise.
The diffusion has continuous paths solving
\(dX_s=\sqrt2\,dB_s+(2-e^{2X_s})\,ds\).
The upper bound by \(X_0+\sqrt2 B_s+2s\) on each finite time interval
also bounds the negative drift below on that interval, so paths are
nonexplosive. Integration by parts gives reversibility under \(\mu\).
Consequently \(p^\tau\) takes values in the label simplex and
\(\int p_i^\tau\,d\mu=1/3\).

The derivative intertwines with a diffusion having killing:
\[
 (P_\tau f)'=Q_\tau f',\qquad
                   Q_\tau=e^{\tau(L-2e^{2t})}.
\]
For smooth \(f\) of bounded derivative this follows by differentiating
the flow. Its derivative in the initial point is
\(\exp(-2\int_0^\tau e^{2X_s}\,ds)\). This also gives \(Q_\tau\le
P_\tau\) on nonnegative functions. The chain rule
\(L(g^2)-2gLg=2|g'|^2\) gives
\[
 P_\tau(f^2)-(P_\tau f)^2
    =2\int_0^\tau P_s |(P_{\tau-s}f)'|^2\,ds
    \ge 2\tau|(P_\tau f)'|^2 .
\]
For the last inequality use the intertwining, Cauchy–Schwarz
for the subprobability kernel \(Q_s\), and \(Q_s\le P_s\).
Approximation extends this variance bound to bounded measurable \(f\).
If \(|p_i-1/3|\le\epsilon\) almost everywhere and
\(\tau\ge2\pi^2\epsilon^2>0\), the variance bound gives
\[
                       |2\pi(p_i^\tau)'|\le1 .
\]
Thus small width oscillation suffices for slow smoothed widths,
without a bound on the derivative of the original profile.

The perimeter weight is adapted to \(Q_\tau\):
\[
        (L-2e^{2t})e^{-t}=-(1+e^{2t})e^{-t}\le -e^{-t}.
\]
Applying the Feynman–Kac representation to the nonnegative
supersolution gives \(Q_\tau e^{-t}\le e^{-\tau}e^{-t}\).
This use of the unbounded weight is justified by stopping the
nonnegative local supermartingale
\(\exp(s-2\int_0^s e^{2X_u}du)e^{-X_s}\) and applying Fatou.
The kernel \(Q_\tau\) is symmetric with respect to \(\mu\),
by diffusion reversibility and the path integral of its killing.
For \(\Phi(v)=\sqrt{1+|v|^2}-1\), scalar or vector,
subprobability Jensen's inequality therefore gives
\[
       \int\Phi((P_\tau f)')\,d\nu
           \le e^{-\tau}\int \Phi(f')\,d\nu .                \tag{WD1}
\]
To see this first with smooth \(f\), use
\(\Phi(Q_\tau f')\le Q_\tau\Phi(f')\), allowing the missing
probability at zero, then integrate and move \(Q_\tau\) onto
\(e^{-t}\). The same proof applies to \(\Phi(\lambda v)\)
for any fixed scale \(\lambda>0\).

For locally absolutely continuous bounded \(f\) of finite
right-hand side, \(\int |f'|\,d\nu<\infty\).
Truncate \(f\) to constant endpoint values outside bounded
intervals and approximate those truncated profiles smoothly.
Their derivatives converge to \(f'\) in \(L^1(\nu)\), and \(Q_\tau\)
is an \(L^1(\nu)\) contraction by the same weight comparison.
Thus the intertwining extends in distributions and almost
everywhere. For bounded locally BV profiles, (WD1) holds with
the additional budget
\(\int e^t e^{-e^{2t}/2}\,d|D^s f|(t)\) on its right. One can approximate by truncation and ordinary
mollification. On compact intervals apply Jensen to the
convolution of the absolutely continuous derivative and use
\(|\Phi(a+b)-\Phi(a)|\le|b|\) for the mollified singular derivative.
The continuous weight then passes to the limit. The bounded
variance estimate provides locally uniform derivative bounds
for the evolved profiles, so convex lower semicontinuity
passes (WD1) to the limit.

## One-arc profiles and the exact cost of missing pairs

Suppose \(p_i>0\) almost everywhere and \(p\) is locally absolutely
continuous with finite Gaussian width-variation budget.
For each width derivative \(2\pi p'(t)\), orient the three
label-pair vectors \(v_e\), and set
\[
 {\cal L}(2\pi p')=
 \min_{\sum_e v_e f_e=2\pi p'}\sum_e\sqrt{1+f_e^2}.
\]
This is the minimum interface length density of a profile with
one arc for each label and those widths. It is attained at
every radius simultaneously. To see it, fix one cyclic order
and write the three wall angles as
\(\theta(t),\theta(t)+2\pi p_2(t),\theta(t)+2\pi(p_2(t)+p_3(t))\).
The free angle derivative \(\theta'(t)\) runs through the
one-dimensional family of feasible fluxes, with consistent
signs. The strictly convex sum of the three length costs
has a unique minimizer which is measurable in the widths'
derivatives and locally integrable. Integrate that
\(\theta'\) to obtain the angles. They form ordinary arcs
because the prescribed widths sum to one. The resulting
Gaussian perimeter minus the simplex perimeter is
\[
         {\cal P}_{\rm cyc}(p)
             =\frac1{2\pi}\int
                        [{\cal L}(2\pi p')-3]\,d\nu .
\]

This minimum excess contracts under radial diffusion:
\[
                {\cal P}_{\rm cyc}(p^\tau)
                              \le e^{-\tau}{\cal P}_{\rm cyc}(p).
                                                               \tag{WD2}
\]
In fact the minimizing fluxes \(f_e\) are in \(L^1(\nu)\)
when the right-hand side is finite. The new fluxes \(Q_\tau f_e\)
have divergence \(2\pi(p^\tau)'\) by the intertwining.
The subprobability Jensen calculation, for the scalar length
excess \(\sqrt{1+f_e^2}-1\), gives (WD2) after testing these
fluxes in the new minimization. A local absolutely continuous
angle construction applies to the smoothed profile as well.

For comparison to an arbitrary ordinary finite-perimeter
partition \(A\) with original widths \(p\), use the polar flux
notation \(N_e,f_e\) of (PW1). If all three pair types occur
on a circle, each \(N_e\ge1\). Its actual perimeter density
\(\sum_e\sqrt{N_e^2+f_e^2}\) dominates the cyclic minimum by
testing its aggregate fluxes. If a pair type is absent,
then \(N\ge4\): the circular itinerary is a closed walk on
a path joining the three labels, so it traverses each
of the two edge types at least twice.
When in addition \(\max_i |2\pi p_i'|\le1\), a triangle
flow with one zero and the other two magnitudes at most
one gives \({\cal L}\le1+2\sqrt2<4\).
For arbitrary slopes on a missing-pair circle, extend
the actual two fluxes by zero on the missing edge.
This gives \({\cal L}\le1+\sum_e\sqrt{N_e^2+f_e^2}\).
Consequently, if \(B_{\rm fast}\) is the set of radii in
logarithmic coordinates where some pair is absent and
\(\max_i|2\pi p_i'|>1\), then
\[
 {\cal P}_{\rm cyc}(p)
 \le P_\gamma(A)-P_\gamma(T)+\frac{\nu(B_{\rm fast})}{2\pi}.
                                                               \tag{WD3}
\]
The singular part of the actual perimeter is nonnegative
and is not needed for this comparison.
If the exceptional set is null, exact-width projection to
the optimizing cyclic layout cannot increase total Gaussian
perimeter. The thin-annulus example in (PW1) shows why the
term for fast missing-pair radii cannot simply be deleted.

Equations (WD1)–(WD3) construct a mass-balanced one-arc layout
with smoothed widths and an explicit perimeter budget.
They control radial width movement in the Gaussian perimeter
problem. A relative estimate for the actual noise stability
of the projection, on the same error scale as the conjecture,
is still required.

[Polar flux bound and exact-width obstruction](THREE_CELL_PERIMETER_WIDTH_PROJECTION.md)
· [Signed angular and radial budgets](THREE_CELL_NEAR_ONE_EQUAL_MASS_RADII.md)
