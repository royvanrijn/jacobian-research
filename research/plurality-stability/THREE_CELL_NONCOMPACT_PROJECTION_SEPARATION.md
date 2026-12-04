# Projection separation for noncompact one-cone transfers

Fix \(0<r<1\). Let \(T\) be a centered planar regular simplex.
Use coordinates \((z,t)\) in which its outgoing \(1,2\) ray is the
positive \(z\) axis and \(T_1\) is on its positive \(t\) side.
Write
\[
  \Omega=\{z\ge\sqrt3|t|\},\qquad
  \tau_\pm=(-1/2,\pm\sqrt3/2),\qquad p_\pm(x)=x\cdot\tau_\pm .
\]
The remaining two forward reference rays are the \(1,3\) and
\(2,3\) interfaces in directions \(\tau_+\) and \(\tau_-\).

Let \(A\) obey the adjusted Gaussian winner rule, with scores
\(T_r1_{A_i}-\beta_i\). Split its discrepancy from \(T\) into an
ordinary binary transfer \(E\subset\Omega\) between labels 1 and
2 and an arbitrary remaining discrepancy \(F\). Suppose \(\xi\ge0\) and
\[
             F\subset\{p_+\ge -\xi,\ p_-\ge-\xi\}
                                                              \tag{PSL1}
\]
up to null sets. Then
\[
             E\subset\{z+\sqrt3|t|\le2\xi\}
             \quad\text{up to null sets}.                       \tag{PSL2}
\]
The assertion covers unbounded transfer sets and arbitrary masses and placements within the stated support constraints.

## Exact clean-ray constraints

The support assumption supplies both clean outer segments.
For \(s>2\xi\) on ray \(\tau_+\), one has \(p_+>0\) and \(p_-=-s/2<-\xi\).
Such a point lies outside both closed transfer regions, and the
strict inequalities persist on a neighborhood.
The same reasoning applies to \(\tau_-\).

Put \(g_i=1_{A_i}-1_{T_i}\), \(d=1-r^2\), and let
\(\gamma_{d I_2}\) be the Gaussian measure with covariance \(dI_2\).
Continuity of the adjusted scores and the correctly assigned open
sides of each clean segment give actual ties on it. The reference
pair scores coincide on their respective full lines by reflection.
Each of the functions
\(T_r(g_1-g_3)(s\tau_+)\) and \(T_r(g_2-g_3)(s\tau_-)\) is
real analytic in \(s\), so it is equal to the corresponding price
difference on the full real line.

Both constants are zero, using the backward endpoints of the
lines. Conditional on \(s\tau_\pm\) with \(s<0\), the Gaussian
source mean lies a distance at least \(r|s|/2\) outside \(\Omega\):
the normal to the corresponding lower or upper boundary of
\(\Omega\) has inner product \(1/2\) with \(\tau_\pm\) and is inward
for \(\Omega\). Thus the probability of \(E\) tends to zero as
\(s\to-\infty\). The leakage has \(p_\pm\ge-\xi\) whereas the
conditional projected mean is \(rs\), so its probability also
tends to zero. This argument allows unbounded supports.

For a bounded function \(h\) and one of the directions,
\[
 T_rh(s\tau)=e^{-r^2s^2/(2d)}
        \int h(x)e^{rs(x\cdot\tau)/d}\,d\gamma_{d I_2}(x).
\]
The Gaussian-weighted signed projections of \(g_1-g_3\) along
\(p_+\) and \(g_2-g_3\) along \(p_-\) are therefore both zero:
their bilateral Laplace transforms vanish on the real axis,
so the entire transforms vanish, and Fourier uniqueness applies.
In particular both marginals can be tested against a hinge.
The same transform occurs in [the compact slice identities (CD1)](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy). The use of the backward limit
allows the support restriction (PSL1) without compactness.

## Monotone hinge test

Write
\[
 (g_1,g_2,g_3)=(u,-u,0)+(k_1,k_2,k_3),
 \qquad  u=-\operatorname{sign}(t)1_E,
\]
where the second tuple is supported on \(F\).
Take the decreasing hinge \(\psi(s)=(-s-\xi)_+\).
Condition (PSL1) annihilates its leakage terms on both marginals.
Adding the two projection equalities gives
\[
   0=\int u(x)[\psi(p_+(x))-\psi(p_-(x))]
                       \,d\gamma_{d I_2}(x).
\]
For \(t>0\), \(p_+>p_-\) and \(u=-1\) on \(E\), so the integrand
is nonnegative. It is also nonnegative for \(t<0\), with the
signs reversed. It is strictly positive on any transfer with
\(\min(p_+,p_-)<-\xi\), apart from the null line \(t=0\).
Since
\(\min(p_+,p_-)=-[z+\sqrt3|t|]/2\), this proves (PSL2).

Whenever the two zero projected marginals are known, the same
calculation without (PSL1) gives a quantitative signed-leakage
test for any real \(\xi\):
\[
 \int_E |\psi(p_+)-\psi(p_-)|\,d\gamma_{d I_2}
 \ \le\
 2\int_F [\psi(p_+)+\psi(p_-)]\,d\gamma_{d I_2}.
\]
It is sharper to keep the exact two signed leakage terms in the
equality. Thus the obstruction can also be expressed as a linear
test on explicit weighted projected assignment moments.

## Application to the exact numerical collar branch

For the [matched numerical branch](THREE_CELL_RECIPROCAL_TRANSFER_LEAKAGE.md#matched-panel-tests-for-the-remaining-branch), all leakage lies in the two
collars
\[
     x=s\tau_\pm+y n_\pm,\qquad
     3/5\le s\le4/5,\quad |y|\le1/20,
\]
where \(n_\pm=(\sqrt3/2,\pm1/2)\) are the inward normals into the
incident nonspectator labels. Its projection on its own ray is
\(s\). Its projection on the other ray is at least
\[
   -2/5-\sqrt3/40>-9/20 .
\]
So (PSL1) holds with \(\xi=9/20\). Clean segments can also be taken with
\(1/5<s<7/20\) on both forward rays. The support \(\Omega\)
has projections \(p_\pm\le0\), the same collar has projection
at least \(3/5\), and the other collar has projection at most
\(-3/10+\sqrt3/40<-1/4\). These strict margins leave an open
neighborhood of each clean segment.

Since \(z+\sqrt3|t|\ge |x|\) in \(\Omega\), (PSL2) excludes
every nonzero main transfer supported at
\(|x|\ge\sqrt{2\log 2}\). In fact \(\sqrt{2\log2}>1>2\xi\).
Thus the whole specified numerical radius-six branch, with
arbitrary placements and any leakage masses inside its stated
collars, is ruled out for actual stationary winners at every
positive correlation. The numerical discretization and the
relative stability estimates are unnecessary for this
particular geometric class.

More generally if all leakage is contained in \(B_J\), use
\(\xi=J\) and take clean segments with \(s>J\), which are
automatically separated from both \(F\) and \(\Omega\).
Then (PSL2) confines \(E\) to \(B_{2J}\), again without assuming
the original main transfers are bounded. For \(J=1\), consider a balanced maximizer on \(r\in[.90,.95]\)
with both main-transfer masses in \([6/25000,13/50000]\), all
main transfers at radius at least \(\sqrt{2\log 2}\), and total
leakage at most \(10^{-5}\). This entire class is excluded.
Indeed (PSL2) places both main transfers inside \(B_2\), and
[the directed weighted Schur comparison](THREE_CELL_RECIPROCAL_TRANSFER_WEIGHTED_SCHUR.md)
gives strict deficit with \(R=2.60\).
