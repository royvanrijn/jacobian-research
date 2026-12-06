# Translation consistency of averaged angular scores does not impose radial widths

For a common uniform angular blur, one shared aggregate preimage can
attain all three independently aligned score laws while violating the
prescribed radial-width data. The example uses finite amplitude opposite
transfers. An admissible positive-width interval of latent layer-cake
components has a corresponding small-gap example. An unsmoothed width
support inequality detects the missing constraint directly in the
blurred scores.

## Exact box-kernel example

Use circular coordinate \(\theta\in\mathbb R/\mathbb Z\) and normalized
Lebesgue measure. Take \(b=1/3\) and \(L=1/m\), for an integer \(m\ge6\)
divisible by three, and set
\[
 k_L(\theta)=L^{-1}1_{\{|\theta|\le L/2\}} .
\]
Let the receiving radial group have two equally weighted width types
\[
     p^-=(b-L,b+L,b),\qquad p^+=(b+L,b-L,b).
\]
Its mean widths are \(b\) for each label. For the centered arcs,
write \(W_i=(1_{I_{p_i^-}}+1_{I_{p_i^+}})/2\) and
\(V_i^L=k_L*W_i\). For any actual assignment with the two width types,
the aggregate indicator \(v_i\) is the mean over the prescribed
receiving radial law, and the averaged angular scores are
\(U_i^L=k_L*v_i\). Circular rearrangement gives
\(U_i^L\preceq_{\rm cx}V_i^L\) in law at uniform angle.
The scalar independent alignment ceiling for the two independent
receiving radii and shifts is \(\sum_i\int (V_i^L)^2\).
[Latent angular scores and their marginal-law relaxation](THREE_CELL_LATENT_MARGINAL_MIXABILITY.md)

Retain the complete angular convolution equations for a single
common preimage \(v^0(\theta)\in\Delta_3\) with the correct mean widths.
For label 3, set \(v_3^0=1_{[2b,1)}\). On the complementary interval
set
\[
 v_1^0(\theta)=
 \begin{cases}
 1,&0\le\theta<b-L,\\
 2/3,&b-L\le\theta<b,\\
 1/3,&b\le\theta<b+L,\\
 0,&b+L\le\theta<2b .
 \end{cases}
 \qquad
 v_2^0=1-v_1^0-v_3^0 .
\]
Set \(v_1^0=0\) on the label-3 interval. These preimages sum to one
pointwise and each has integral \(b\). Each moving label has one
unit jump and three consecutive jumps of size \(1/3\), in the
opposite direction and spaced \(L\) apart. Hence the blurred
score \(U_i^0=k_L*v_i^0\) for either moving label has one unit
ramp of length \(L\) and one unit ramp of length \(3L\).
The three smaller ramps join without overlaps of positive
length. The two opposite unit ramps also do not overlap because
\(b\ge2L\). The law on interior scores \(s\in(0,1)\) thus has
constant density \(4L\). The atom at one has mass \(b-2L\) and
the atom at zero has mass \(1-b-2L\), from the lengths of the
flat pieces. Equivalently, once the interior density is known,
the remaining atoms are fixed by the mean \(b\).
For \(V_i^L\), each of the two arc boundaries gives a
unit ramp of length \(2L\). The two original half-height ramps
have adjacent supports because the arc half-widths differ by
\(L\). Thus the same density \(4L\) and the same two atoms
occur. Label 3 has an identical profile modulo rotation.
Consequently
\[
     U_i^0\overset{\rm law}=V_i^L\quad(1\le i\le3),\qquad
     \sum_i\int (U_i^0)^2=\sum_i\int(V_i^L)^2.                 \tag{ATM1}
\]
This is exact saturation of the relaxation with the three convex
order bounds, one common simplex-valued preimage with the prescribed
mean widths, and the exact periodic convolution relation. In
particular, all equispaced angular translation sum identities of
the box convolution hold. The radial width variation is
\(\mathbb E|p(R)-p(R^{\prime})|^2=4L^2>0\).

## The width support missing from the example

The specific preimage \(v^0\) cannot represent an average of
actual assignments with the two prescribed radial width types.
Its label-1 pure core of length \(b-L\) must be filled in every
slice, including every lower-width slice, whose whole width is
already \(b-L\). The higher-width slice must fill the complete
label-1 support, since that support has length \(b+L\).
Thus the averaged value in both intermediate strips would have
to be \(1/2\), in conflict with \(2/3\) and \(1/3\).

This discrepancy is measured by a width support inequality. For
every actual aggregate \(v_i\) and every angular measurable set
\(E\),
\[
                         \int_E v_i\le \mathbb E\min(p_i(R),|E|).
                                                               \tag{ATM2}
\]
Indeed each original slice has overlap with \(E\) at most the
minimum of the two widths. Here \(E=[0,b]\) and \(i=1\) give
\(b-L/3\) for \(v_1^0\), compared with the upper bound \(b-L/2\).
The violation is \(L/6\).

Moreover (ATM2) sees the violation at the level of the blurred
score itself, with no inverse estimate. Write \(q=b/L=m/3\).
For \(E\) translated by an angle \(\zeta\), the left side in
(ATM2) equals
\[
                   L\sum_{j=0}^{q-1}
                     U_1^L(\zeta+(j+1/2)L).
\]
These blur windows tile \(E+\zeta\).
For \(|\zeta|\le L/12\), the violation for \(v_1^0\) is at
least \(L/12\), since the integral changes by at most \(|\zeta|\)
for a function in \([0,1]\). Integrating the tiled test over these
shifts, whose windows of centers are disjoint, gives
\[
                        \|U_1^L-U_1^0\|_1\ge L/72.             \tag{ATM3}
\]
Rotating the entire argument gives the same separation from every
rotation of \(U_1^0\). This removes the specific saturated
score from the realizable class. By itself it does not give a
uniform upper bound on the objective over all other convolved
score functions satisfying (ATM2).

## A positive-width layer-cake extraction

The exact box comparison above is a layer-cake constituent. A
continuous decreasing angular kernel generally cannot remove a
positive atom of a single shorter box while keeping a decreasing
remainder. It can remove a common positive subdensity of an entire
interval of box lengths. Indeed for a differentiable angular
kernel \(k_R\) even and nonincreasing with angular distance,
\[
 k_R(\theta)=k_R(1/2)+\int_0^1
                  \omega_R(\ell) k_\ell(\theta)\,d\ell,\qquad
 \omega_R(\ell)=-\frac{\ell}{2} k_R^{\prime}(\ell/2).
\]
For the von Mises angular laws of the common-latent Gaussian
formula, \(\omega_R\) is positive and continuous for
\(0<\ell<1\) when the latent and receiving radii are positive.
On a compact receiving group away from zero, at a fixed positive
latent radius one can select a common positive subdensity
\(\omega_0(\ell)\le\inf_R\omega_R(\ell)\) on any compact interval
of lengths inside \((0,1)\). The remainder is again nonnegative
and decreasing. Its pairings with other decreasing components
are valid for circle rearrangement. Normalizing the common part
gives a mixed blur \(K\), and its mass squared is the factor in
the contribution of this common part at both receiving points.
[Common-latent angular decomposition](THREE_CELL_LATENT_TRIPLE_ANGULAR.md#lt1-exact-common-latent-bound)

Suppose this interval of lengths is supported on
\([L(1-\varepsilon),L(1+\varepsilon)]\), where \(m\ge9\) and
\(0<\varepsilon\le1/4\). The normalized receiving distribution
on the selected group gives the two displayed width types
equal mass. Then
\(\|K-k_L\|_1\le2\varepsilon\), since the \(L^1\) distance of
two unit-mass boxes of lengths \(\ell,L\) is
\(2|\ell-L|/\max(\ell,L)\). Write \(V_i^K=K*W_i\) and
\(\widehat U_i^K=K*v_i^0\). Each is within \(\varepsilon\)
in supremum norm of the corresponding \(L\)-blurred score, by
the total variation bound on convolution against \([0,1]\)-valued
functions. The score mean remains \(b\).

There is an exact feasible marginal comparison for this mixed
blur. Set \(\alpha=b-(2+\varepsilon)L>0\).
Each \(V_i^K\) has atoms of mass at least \(\alpha\) both at
zero and one. For the two changing labels, the one atom contains
the core of the smaller arc after removing one half of the maximal
blur width at each endpoint. The zero atom contains the complement
of the larger arc after the analogous removal. The fixed label
has at least the same bounds. Let \(T_Y(s)\) be the integral of
the top fraction \(s\) of the score distribution \(Y\).
Its concavity, the two atoms and the mean give
\[
             T_{V_i^K}(s)-bs\ge\alpha\min(s,1-s).
\]
Indeed at \(s=\alpha\) the left side is \((1-b)\alpha\),
and at \(s=1-\alpha\) it is \(b\alpha\), so its value at
\(1/2\) is at least \(\alpha/2\). Use concavity between
that point and the two zero endpoint values. The supremum norm
error and equal means give
\[
             T_{\widehat U_i^K}(s)-T_{V_i^K}(s)
                  \le2\varepsilon\min(s,1-s),
\]
using both upper and lower quantiles and (ATM1). Set
\(t=2\varepsilon/(\alpha+2\varepsilon)\) and replace \(v^0\)
by the simplex-valued
\((1-t)v^0+t(b,b,b)\).
The blurred law now satisfies all three exact convex order
bounds with \(V_i^K\), by the last two displays, and retains
the common angular preimage and exact convolution relation.

Each of the two squared-score sums before this shrinking changes
by at most \(2\|K-k_L\|_1\) when replacing \(k_L\) by \(K\).
Apply \(|a^2-b^2|\le2|a-b|\), convolution contraction and
the fact that the sum of input integrals is one. The shrinking
costs at most \((2t-t^2)(2/3)\), since the sum of the three score
variances is at most \(2/3\) on the simplex. Thus the normalized
aligned deficit of the relaxed objective is bounded above by
\(8\varepsilon+(4/3)t\), tending to zero as the extraction
interval narrows at fixed \(L\). The statements do not presuppose
a positive single box atom in the Gaussian kernel. They concern
only the common extracted component inside the selected receiving
group and a relaxation with mean widths, rather than a solution of
the original angular assignment problem. The explicit constraint
(ATM2) links that problem to the individual radial widths.
