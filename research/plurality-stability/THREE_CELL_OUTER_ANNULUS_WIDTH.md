# Exclusion near a width supported on the outer Gaussian annulus

Write \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\), and
\[
B=[\log 3,\infty),\qquad C=[0,\log 3).
\]
Thus \(\nu(B)=1/3\). A width profile is a measurable function
\(p:[0,\infty)\to\Delta_3\) with \(\int p_i\,d\nu=1/3\)
for each label \(i\). Let \(X_r(p)\) denote the aligned-arc gain relative
to the regular three-sector simplex.

For every \(r\in[.88,.98]\), if any width satisfies
\[
\int |p_i-1_B|\,d\nu\le \frac{9}{2000},
\]
then \(X_r(p)<0\). The other two widths are unrestricted apart from balance
and the pointwise simplex constraint. Circular rearrangement gives the
same exclusion for actual balanced partitions having such a width.

## Restricted split with a row correction

First fix \(p_3=1_B\). Write \(p_1=1/2+h\) and \(p_2=1/2-h\) on
\(C\), with \(\int_C h\,d\nu=0\) and \(|h|\le1/2\). Extend \(h\) by
zero on \(B\). For the reference profile \(p^{\rm ann}\), take \(h=0\).
The [exact binary split comparison](THREE_CELL_INNER_DISK_WIDTH.md)
applies with this choice of sets and gives
\[
X_r(p)\le X_r(p^{\rm ann})
 +2\left(\langle h,K_0h\rangle_\nu-\int_C J_r h^2\,d\nu\right),
\quad
J_r(t)=2\int_C K_0(t,s)\,\sigma_{2r\sqrt{ts}/(1-r^2)}\,d\nu(s).
\]
Here \(K_0\) is the radial Mehler kernel and \(\sigma_a=F_a(1)-1/2\)
as in [the sharp pair comparison](THREE_CELL_SHARP_ALIGNED_PAIR.md).

On each correlation slab, use a nonnegative step function \(U\) supported
on \(C\) and verify
\[
\langle h,K_0h\rangle_\nu\le \int_C(J_r+U)h^2\,d\nu
\]
for every ordinarily centered \(h\) on \(C\). Hence
\[
X_r(p)\le X_r(p^{\rm ann})+\frac12\int_C U\,d\nu.
\]
The term on the right charges the added row in ordinary radial mass, so
one may put more of it where the restricted comparison needs it. Here
\(U\) has value at least \(.03\) on \(C\) and a larger value on a few
inner bins of ordinary mass \(1/96\).

## Directed slabs

Use the positive odd polar powers for \(J_r(t)\) described in the
[inner-disk comparison](THREE_CELL_INNER_DISK_WIDTH.md), replacing the
gamma survival probability by
\(\Pr\{G_n\le (1+k)\log3\}\), where \(k=r^2/(1-r^2)\).
Each summand is separately log-concave in \(t>0\) and \(k>0\).
The radial factor \(e^{-kt}(kt)^{n/2}\) has that property.
The gamma cumulative distribution function of shape \(\alpha\ge1\)
is log-concave. Indeed the ratio of the cumulative distribution
function to its density \(f(x)\) equals
\(\int_0^x f(x-y)/f(x)\,dy\). For fixed \(y\) the integrand increases
in \(x>y\) by log-concavity of \(f\), and the domain expands.
Thus the logarithmic derivative of the cumulative distribution
function decreases.

The minimum among the four corner values of each summand bounds it
below on any rectangle in \(t,k\). This extends to the corner \(t=0\)
by continuity. Summing through odd degree 135 and adding \(U\) gives a
positive lower step row \(w(t)\le J_r(t)+U(t)\). For the finite head, the
checker constructs the ordinary-balanced Laguerre Gram matrix centered
under \(d\nu/w\), using the upper slab endpoint to bound the nonnegative
radial energies. A Parseval tail again costs \(u^{2(N+1)}/\inf_C w\)
in these units. Positive pivots verify the claimed bound with constant
one for the sum of the head and tail.

The fixed reference gain \(X_r(p^{\rm ann})\) is bounded by the value at
the upper slab endpoint plus the change in simplex stability across the
slab. The comparison uses the positive polar feature expansion. At
degree \(n\), after removing the factor \((1-r^2)r^n\), the feature
weights are
\[
\frac{\Gamma(1+n/2)^2}{((n-m)/2)!((n+m)/2)!}\le1
\qquad(|m|\le n,\ n-m\text{ even}).
\]
The inequality follows from log-convexity of the gamma function.
For each width profile under comparison, Parseval for its arc
indicators gives total squared angular coefficient norm one, and
Jensen preserves the upper bound after averaging under the degree's
radial gamma law. Consequently both positive tails are at most
\((1+r)r^{N+1}\) and this also bounds the difference of the tails.
The checker evaluates the two-panel gain by the same gamma survival
and the exact sine coefficients of half-circle and full-circle arcs.

The 75 adjoining slab checks, from \(.88\) to \(.98\), bound the sum
of the reference gain and the correction charge strictly below
\(-.009\). The last slab gives an upper enclosure below \(-.00910869\).
Finally, the balanced width transfer in the
[inner-disk comparison](THREE_CELL_INNER_DISK_WIDTH.md) applies to any
mass-third radial set \(B\). It costs at most
\(2\int|p_i-1_B|\,d\nu\). Here this is at most \(.009\), so the gain
is strictly negative over the entire width neighborhood.

[Directed checker](check_three_cell_outer_annulus_width.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_outer_annulus_width.py --workers 8
