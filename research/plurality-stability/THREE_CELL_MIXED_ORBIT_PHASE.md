# Shared phase constraints on mixed rotation orbits

Let \(u\in\{1,\omega,\omega^2\}\) be the root-of-unity code of an
ordinary balanced planar Gaussian three-partition, with
\(\omega=e^{2\pi i/3}\). Write \(u_k\) for the rotation character
\(u_k(Rx)=\omega^ku_k(x)\). Use \(E_0,E_\pm,D\) for the physical
all-equal, positive, negative, and two-equal triplet sets. Write
\(D_j=1_Du_j\), \(U_\pm=1_{E_\pm}u_{1,2}\), and \(Q_r(v)=
\langle v,T_rv\rangle\) with the complex inner product conjugate
in its first slot. On \(D\) the rotation-coded tuple also has two
labels, and \(u_1\) encodes their mean. Write \(D^\ell\) for the
subset whose absent coded label is \(\ell\in\{1,\omega,\omega^2\}\).
These masks are determined by the positive cyclic projection.
[Physical orbit types](THREE_CELL_CYCLIC_ORBIT_EXCHANGES.md#oe1-exact-orbit-types-and-rotation-cuts)
· [Coded versus physical orbit types](THREE_CELL_CYCLIC_RADIAL_HEAD.md#exact-radial-feasibility-from-the-categorical-trace)

## Exact conditional phase and covariance

The root identity \(u^2=\bar u\), in rotation character two, gives
\(u_1^2+2u_0u_2=\bar u_1\). On \(D^\ell\), the two possible
coded means are obtained by multiplying
\(-1/2\pm i/(2\sqrt3)\) by \(\ell\). Substituting either gives
\[
             D_0D_2=-\bar\ell/3,\qquad
             D_2=-\bar\ell\,\overline{D_0}\quad\text{on }D^\ell,
                                                               \tag{PH1}
\]
where the second assertion uses \(|D_0|^2=1/3\).
For \(s\in(0,1)\), put \(p_\ell=T_s1_{D^\ell}\),
\(p=\sum_\ell p_\ell\), and \(a_\ell=T_s(1_{D^\ell}D_0)\).
The very same masked fields give
\[
 a=T_sD_0=\sum_\ell a_\ell,\qquad
 b=T_sD_2=-\sum_\ell\bar\ell\,\bar a_\ell .
\]
Each \(|a_\ell|\le p_\ell/\sqrt3\). Since two distinct roots are
at distance \(\sqrt3\),
\[
 \left|b+\bar\ell\,\bar a\right|\le p-p_\ell,\qquad
 \big||b|-|a|\big|\le p-\max_\ell p_\ell.                         \tag{PH2}
\]
These are pointwise score constraints on one assignment. They
hold for every smoothing rate.

One can also retain the exact conditional covariance of
\((D_0,\bar D_2)\). Put \(m=p/3\) and \(h=-\sum_\ell\bar\ell p_\ell/3\).
Using (PH1) for the off-diagonal entry gives
\[
 \begin{pmatrix}m&h\\ \bar h&m\end{pmatrix}
       -\begin{pmatrix}a\\\bar b\end{pmatrix}
                         \begin{pmatrix}\bar a&b\end{pmatrix}\succeq0 .
                                                               \tag{PH3}
\]
The condition is equivalent to the two diagonal bounds
\(|a|^2,|b|^2\le m\) together with
\[
 m(|a|^2+|b|^2)-2\operatorname{Re}(\bar h\,ab)
                              \le m^2-|h|^2 .
\]
The quartic terms cancel in the determinant. Since \(|h|\le m\),
this last inequality is convex quadratic in the score variables
when the three conditional palette masses are fixed. The diagonal
bounds remain part of the test when the Gram matrix is singular.

Taking \(s=\sqrt r\) in (PH2), let
\[
 \kappa_r=\|T_{\sqrt r}1_D-\max_\ell T_{\sqrt r}1_{D^\ell}\|_2 .
\]
Then \(\big|\sqrt{Q_r(D_0)}-\sqrt{Q_r(D_2)}\big|\le\kappa_r\).
For the \(B_r=\tfrac23(Q_r(u_0)+Q_r(D_2))\) of (OC1), the
physical radial head lower bound \(C\) of (CH1) satisfies
\(C\le\tfrac23 Q_r(u_0)\). Applying the triangle inequality to
\(u_0=D_0+1_{E_0}u_0\) gives the shared constraint
\[
 B_r\ge C+\left[\sqrt C-\sqrt{\tfrac23}
                 \bigl(\sqrt{\gamma_2(E_0)}+\kappa_r\bigr)\right]_+^2.
                                                               \tag{PH4}
\]
For \(E_-=\varnothing\), this \(B_r\) is the original cyclic
defect. In general it is the mixed and invariant contribution
after a chirality merge, as required in (OC4).
[Joint radial head ellipsoid (CH1)](THREE_CELL_CYCLIC_RADIAL_HEAD.md#a-shared-radial-energy-ellipsoid)

## The signed cross and the balanced exchange gain

For the cross \(C_s=\tfrac43\operatorname{Re}\langle D_2,T_sU_-\rangle\)
of (OC1), (PH1) gives
\[
 C_s=-\tfrac43\operatorname{Re}\sum_\ell
                  \int_{D^\ell}\ell D_0 T_sU_-\,d\gamma_2.
                                                               \tag{PH5}
\]
The same formula with the real self-adjoint pair operator
of (DC6) in place of \(T_s\) gives the actual \(C_{\mathscr D}\).
Thus these signed terms in (OC4) and the radial heads have the
same underlying invariant field. The latter uses
\(D_0+1_{E_0}u_0\). Their signs need not be assigned independently.

For a linear support probe \(\psi_0,\psi_2\) in physical characters
zero and two, consider the balanced coded-residual family
\(\mathcal H\) in (OC2). On \(D\) its three choices are
\((\zeta D_0,\bar\zeta D_2)\) with \(\zeta^3=1\). These are the
three positions of the singleton coded label. A single complex
price \(\xi\) imposes balance on the invariant field. If
\(\mathfrak h(z)=\max_{\zeta^3=1}\operatorname{Re}(\bar\zeta z)\),
the priced support is
\[
 \begin{split}
 L(\psi_0,\psi_2)=\inf_{\xi\in\mathbb C}\Big[
 &\sum_\ell\int_{D^\ell}
      \mathfrak h\bigl(\overline{D_0}
           (\psi_0-\xi-\bar\ell\,\overline{\psi_2})\bigr)\,d\gamma_2\\
 &+\int_{E_0}\max\{\mathfrak h(\psi_0-\xi),
                                \mathfrak h(\psi_2)\}\,d\gamma_2
 \Big].
 \end{split}                                                     \tag{PH6}
\]
On \(E_0\) the coded tuple consists of all three labels. Its
six choices are the three phases in character zero and the three
in character two. The three phases of the invariant choice at
each orbit put zero in the interior of its quota triangle,
uniformly on \(D\cup E_0\). The price is therefore exact by the
compact separation argument of (OBA1). If \(D\cup E_0\) is null,
the support is zero. Fractional weights in that argument can be
purified on the nonatomic orbit quotient with the two mass
moments and the real linear score preserved. Indeed, apply the
finite atomless vector-measure purification theorem to the
signed density coordinates for each action, keeping separate
coordinates for the permitted actions. One can split the
quotient by its permitted action set before applying it.
[Balanced price duality (OBA1)](THREE_CELL_BALANCED_ORBIT_ANCHOR.md#oa1-the-exact-quotient-orbit-support)
· [Dvoretzky–Wald–Wolfowitz, Theorem 4](https://msp.org/pjm/1951/1-1/pjm-v1-n1-p06-s.pdf)

The corresponding support for the pure reverse field \(V\) on
\(E_-\) is pointwise maximization over its three phases,
with no price. To compute the gain \(\Gamma_s\) in (OC2), use
\(Q_s(w)=\sup_Z[2\operatorname{Re}\langle w,T_{\sqrt s}Z\rangle
-\|Z\|_2^2]\) on each of the two competitor families
\(w=P_++J+V\) and \(w=P_++J+\bar V\). The two suprema over \(Z\)
and over the ordinary choices commute. The support at a fixed
\(Z\) is the sum of the fixed \(P_+\) term, (PH6), and the free
three-phase support on \(E_-\). Multiply the resulting largest
quadratic value by \(2/3\) and subtract
\(\tfrac23[Q_s(P_+)+Q_s(H)+Q_s(U_-)]\).
Keeping \(Z\) in degrees at most \(N\) gives a lower bound for
\(\Gamma_s\), with error at most \(\tfrac23s^{N+1}\) if those
retained degrees are optimized completely. This follows by Parseval
since each competitor is an ordinary root code of squared norm one.
The mixed phase in (PH6) therefore affects the same exchange gain
subtracted in (OC4).
[Signed upper anchor (OC2–OC4)](THREE_CELL_JOINT_ORBIT_UPPER_ANCHOR.md#signed-dilation-inequality)

## Two separately realizable scores violate the joint phase

The phase constraint can be missed even when both individual score
fields come from ordinary balanced partitions with the same cyclic
projection. Let \(\vartheta=\pi/9\) and take the cyclic projection
\(F=(T+T_\vartheta+T_{-\vartheta})/3\) of the centered labeled
simplex and its two planar rotations. In each fundamental orbit
assign its three rotated simplex labels to three coded slots.
Every such assignment has the stated projection. On \(D\), the
three \(D^\ell\) are the disjoint angular strips of half-width
\(\pi/9\) about the simplex rays. The complement is positive pure.
There are no \(E_0\) or \(E_-\) orbits in such a realization.

For an ordinary realization with small invariant score, first
choose any angular realization of the three slots. Divide the
Gaussian radial quantile coordinate into equal blocks. On the
three equal subblocks of each block apply the three cyclic slot
permutations. These keep \(u_1\) fixed and rotate \(D_0,D_2\)
by conjugate phases. The Gaussian mean of \(D_0\) vanishes
blockwise and the other characters have mean zero. The result
is ordinary and exactly balanced. As the blocks are refined its
invariant score tends to zero at each fixed observation point,
by approximating the integrable conditional kernel
against the radial quantile coordinate by blockwise constants.
The conditional kernels at that point are continuous in
\(L^1\) over any compact score-rate interval, so this convergence
is uniform there.

For a second ordinary realization, fix one reference ray and
its strip \(D^\ell\). For each orbit choose the slot permutation
maximizing the real reverse field on its source angle in this
strip. Its real part is at least \(1/(2\sqrt3)\). Use this angular
realization on the outer Gaussian radial third
\(|y|\ge\sqrt{2\log3}\), and its other two cyclic slot shifts
on the remaining two radial thirds. This is balanced by the
same averaging argument.

Consider the full observation window of angles within \(\pi/180\)
of the chosen ray and radii in \([11/5,4]\). At \(s=\sqrt r\) on
\(.90\le r\le.91\), the conditional probability of missing the
main strip is \(<.03166\). Each supporting halfplane failure is
bounded by a standard Gaussian tail at
\((11/5)\sqrt{r}\sin(\pi/9-\pi/180)/\sqrt{1-r}\).
The radial failure at the outer third is bounded by the tail of
the projection onto the chosen ray below \(\sqrt{2\log3}\).
The joint failure probability is \(<.05963\) by the union bound.
The upper bounds on these tails are largest at \(r=.90\).

It follows that the second realization has
\(\operatorname{Re}T_sD_2(x)>.2370\) on the window, allowing the
worst \(-1/\sqrt3\) on every failed point. The conditional kernel
continuity in the first realization is uniform over this compact
observation window and rate band, so choose its blocks fine enough
for \(|T_sD_0|\le .01\) there. Combining the individually realizable
channels gives a difference of score magnitudes \(>.2270\), whereas
their common palette forces a bound \(<.03166\) by (PH2).
The directed checker verifies that the left side in the determinant
condition of (PH3) exceeds \(.01428\) and its right side is below
\(.01363\), using \(|b|\le1/\sqrt3\) and
\(|h|\ge(1-2(.03165424))/3\) with the sharper replayed tail.
Thus allowing separate realizations of the two channels strictly
enlarges the feasibility problem on a set of positive Gaussian area
even with the whole cyclic palette fixed.

These examples are balanced partitions used to test feasibility,
with no maximizing or contact assertion. A comparison for all
unresolved actual contacts still needs a bound on the signed
terms in (OC4), using their common phase where the masked score
description is effective.

## Replay

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_mixed_orbit_phase.py
~~~

[Directed conditional probability and determinant margins](check_three_cell_mixed_orbit_phase.py)
