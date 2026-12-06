# Quadratic width transport for score winners

Fix \(0<r<1\). Let \(f\) be an ordinary planar \(k\)-label
partition satisfying the stationary winner condition for its own
scores \(U_i=T_r f_i\) and fixed prices \(\beta_i\). At
\(t=|x|^2/2\), let \(p_i(t)\) be its circular widths and use
\(d\nu(t)=e^{-t}dt\). For any measurable target widths \(q(t)\)
with the same Gaussian masses, set
\[
  \Delta(t)=\frac12\sum_i|p_i(t)-q_i(t)|,\qquad
  L_r=\frac{r}{\sqrt{2\pi(1-r^2)}}.
\]
Assume that for almost every \(t\), each label with \(q_i(t)>0\)
maximizes \(U_i-\beta_i\) at some point of the radius-\(\sqrt{2t}\)
circle. Positivity of \(p_i(t)\) suffices for this assumption.

There is an ordinary partition \(g\) with widths \(q\), equal to
\(f\) on circles with \(p=q\), such that
\[
 \boxed{
 S_r(f)-S_r(g)
 \le 4\pi(k-1)L_r\int \sqrt{2t}\,\Delta(t)^2\,d\nu(t).
 }
 \tag{WT1}
\]
This comparison uses constant prices and global mass equality.
It applies without any hypothesis on the number, order or sizes
of the connected components on a circle.

## A circular allocation with a short score move

Measure angles in turns and let \(W_i(t)\) be the closed winner
set of label \(i\) on a given circle. Allow a point to receive
label \(i\) if its circular distance from \(W_i(t)\) is at most
\(\epsilon=\Delta(t)/2\). An empty winner set has empty
neighborhood. For any set of labels \(J\), the union of their
allowed neighborhoods has measure at least
\[
 \min\left(1,\sum_{i\in J}p_i(t)+2\epsilon\right)
 \quad\text{if }\sum_{i\in J}q_i(t)>0.
\]
Indeed the union of their closed winner sets is nonempty and
has measure at least \(\sum_{i\in J}p_i(t)\). For a nonempty
closed set on the circle, enlarging by \(\epsilon\) erases
\(\min(2\epsilon,\ell)\) from each complementary gap of length
\(\ell\). The sum erased is at least the minimum of
\(2\epsilon\) and the total complementary measure. By definition
of \(\Delta\), the displayed bound is at least
\(\sum_{i\in J}q_i(t)\). It follows from the finite max-flow
criterion, applied to the atoms of neighborhood membership,
that the target widths can be assigned within the allowed sets.

Among such assignments choose one minimizing changed mass.
An edge \(i\to j\) records positive mass originally labelled
\(i\) and now labelled \(j\ne i\). The transfer graph has no
directed cycles. If there is a cycle, restoring the same small
mass on every edge to its original label preserves all target
widths and reduces changed mass. Restoration is allowed because
the original label is a winner almost everywhere. An acyclic
flow with divergence \(p-q\) decomposes into paths from surplus
to deficit labels, each of length at most \(k-1\).
The total flow along these paths is at most
\((k-1)\Delta(t)\) when counted over edges.
This bounds the changed measure on that circle.

The allocation can be made measurable in \(t\). The winner
sets have closed graphs because the scores are continuous,
and their circular distance sublevel sets have closed graphs
by compactness of the angular variable. With a measurable
radius \(\epsilon(t)\), allowed membership therefore remains
measurable. Refine the membership atoms by original label.
Their masses are measurable functions of \(t\), and the
finite minimum-change transport has a fixed constraint matrix.
Choose the first optimal basic feasible solution in a fixed
ordering by comparing the finitely many feasible bases.
Cut each atom at quantiles of its cumulative angular measure
to realize its assigned masses as an ordinary partition.
This construction can use the original assignment when
\(\Delta=0\). Null exceptional circles have no effect.

On a changed point \(x\) of radius \(\sqrt{2t}\) carrying
original label \(i\) and new label \(j\), choose a recipient
winner point \(y\in W_j(t)\) within \(\Delta(t)/2\) turns.
Thus \(|x-y|\le\pi\sqrt{2t}\Delta(t)\). The directional
derivative formula for \(T_r\) gives
\[
 \|\nabla(U_i-U_j)\|_\infty
 \le\frac{r}{\sqrt{1-r^2}}\mathbb E|Z|=2L_r,\qquad Z\sim N(0,1).
\]
Here \(f_i-f_j\in[-1,1]\). Since label \(j\) wins at \(y\),
the adjusted score gap at \(x\) is at most
\(2\pi L_r\sqrt{2t}\Delta(t)\). Now
\[
 S_r(f)-S_r(g)
 =2\sum_i\langle f_i-g_i,U_i-\beta_i\rangle
   -\sum_i\langle f_i-g_i,T_r(f_i-g_i)\rangle .
\]
The prices cancel by equality of the total masses. Positivity
of \(T_r\) and the changed-measure and score bounds give (WT1).

## Combining independent core widths with the adverse tail family

Keep the entire tail family of (TA15). On the first 105 annuli
let the widths be
\[
 (x+H_c,\ b-H_c/2+g_c,\ b-H_c/2-g_c),
 \qquad |H_c|,\ |g_c|\le .00022 .
\]
Here \(H_c,g_c\) are arbitrary measurable functions on the core,
each of radial mean zero, and the widths are nonnegative.
If a balanced planar partition \(f\) with these widths satisfies
the score-winner condition, then throughout
\(r\in[.99488,.995016]\),
\[
                  S_r(T)-S_r(f)>6.2\cdot10^{-8}.
 \tag{WT2}
\]
In particular such a partition cannot be a balanced global
maximizer at its stated rate. The conclusion also holds for
any measurable core width law satisfying the label-presence
condition of (WT1) with its weighted debit strictly below
the lower margin in (TA15).

Take the target \(q\) to be the original core widths and the
same tail widths as \(f\). The smallest positive leading
reference core width is greater than \(.00028\), so every
positive target label is present in \(f\). Zero target widths
need no presence assumption. In the core,
\[
 \Delta
 =|H_c|/2+\max(|H_c|/2,|g_c|)\le .00033 .
\]
Write \(L=\log(4/3)\) and \(u=.995016\). The coefficient
multiplying the squared supremum of \(\Delta\) in (WT1)
has the uniform upper bound
\[
 8\pi L_u\left[
      \sqrt{\pi/2}\operatorname{erf}(\sqrt L)
       -\tfrac34\sqrt{2L}\right]<12.283 .
\]
This integrates \(\sqrt{2t}\) against \(\nu\) on the core
and uses the monotonicity of \(L_r\). The directed debit
is less than \(1.337574\cdot10^{-6}\), while (TA15) gives
\(S_r(T)-S_r(g)>1.4\cdot10^{-6}\) for the resulting ordinary
partition. The sharper quadratic transfer here depends on
the actual winner equations. For a general balanced partition
the unconditional linear width-transfer argument gives the
smaller radius of applicability.

There is also a joint core-and-tail subfamily with positive
aligned excess. In the subfamily \(|g|\le .0001\) of (TA15),
let the two new core amplitudes be at most \(10^{-5}\).
Changing the width of a centered arc changes its indicator
in \(L^1\) by exactly the width difference. The total masses
agree, and the sum of the two conditional scores for any
one label takes values in \([0,2]\). Subtracting the constant
one in the energy difference bounds the absolute aligned
stability change by \(2\int_{\rm core}\Delta\,d\nu\le
7.5\cdot10^{-6}\). Thus the entire subfamily still has
aligned excess greater than \(4.5\cdot10^{-6}\), while (WT2)
excludes all its balanced score winners at or above the
simplex stability.

[Independent tail comparison (TA15)](THREE_CELL_ASYMMETRIC_995_FAMILY.md#independent-mean-perturbations-on-the-entire-tail)
· [Stationary winner prices](THREE_CELL_BALANCED_COMPRESSED_WINNERS.md)
· [Directed constants](check_three_cell_winner_width_transport.py).
