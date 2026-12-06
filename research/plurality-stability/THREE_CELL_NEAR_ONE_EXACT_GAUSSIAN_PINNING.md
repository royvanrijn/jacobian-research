# Relative Gaussian pinning beyond the cubic launch scale

Let \(Y\) be the Euclidean unit-kernel regular tripod centered at
zero. Let \(U\) be any ordinary partition differing from \(Y\)
on a set of area \(m\) contained in \(B_Q\), \(Q\ge1\).
Write \(J=\mathcal J(U)\) for its ordered relative Euclidean cut.
Use the Gaussian midpoint weight \(W(z)=\exp(-\nu\cdot z-\eta|z|^2)\),
with \(\eta\ge0\), \(\sup W\le2\). For any pair-distance cutoff
\(T\ge1\), put \(L=Q+T/2\), \(a=|\nu|L\), \(b=\eta L^2\).
If \(a+b\le1/16\), then
\[
 \begin{split}
 J_W(U)\ \ge{}&
 \bigl(\tfrac34-1.5\cdot10^8\eta Q^2
                -1.3\cdot10^{11}\eta^3L^5Q^2
                -b^3/6-2a\bigr)J\\
 &-\bigl(12|\nu|+8e^{-T^2/2}\bigr)m .                         \tag{EP1}
 \end{split}
\]
The remaining linear drift can be estimated in a composed comparison
using \(m\le\sqrt{8\cdot10^6Q^3J}\) from (QJ6).
This statement has no mass, topology or graph assumption on the compact
perturbation, and its Euclidean reference is centered at the origin
used for the midpoint coordinates. It uses the two score estimates
already proved for every such \(U\) in (RC2)–(RC3).

## A relative estimate for reflection-invariant midpoint weights

For a bounded nonnegative Lipschitz midpoint weight \(V\) with Lipschitz
constant \(D_V\), put \(d=1_U-1_Y\). Replace the actual weight
in the quadratic transfer by \(\min(V(x),V(y))\) and use weight \(V(x)\)
in the linear score term. The result is
\(\int_0^\infty \mathcal J(U_t)\,dt\ge0\), where \(U_t\) uses \(U\)
on \(\{V\ge t\}\) and \(Y\) elsewhere. This is the ordered cut expansion
as in (WP2). The possible quadratic error is bounded by
\[
 \frac{D_V}{2}\iint |x-y|G(x-y)|d(x)||d(y)|\,dx\,dy.
\]
Use either \(2m\mathbb E|Z|\) for the integral, where \(Z\) is
standard planar normal, or \(20000L_{\rm sc}\) from (WP2), where
\(L_{\rm sc}\) is the Euclidean unit-kernel score regret.
Append the estimate \(L_{\rm sc}\le L_{\rm lin}\) from (QJ17);
\(L_{\rm lin}\) is the nonnegative reference linear score regret
in (RC3).

The pairwise error in the convolved score for a transfer \(i\to j\)
is
\[
 R_{ij}(x)=\int G(y-x)\,[V((x+y)/2)-V(x)](1_{Y_i}-1_{Y_j})(y)\,dy .
\]
Without any symmetry, its absolute value is at most
\(D_V\mathbb E|Z|/2\). If \(V\) is invariant under the three reflections
in the tripod's pair lines, the error is zero on the corresponding
pair line by reflection. Its global Lipschitz constant is at most
\(5D_V/2\). Indeed, differentiating the kernel costs
\((D_V/2)\mathbb E|Z|^2=D_V\), and differentiating the
bracket costs at most \(3D_V/2\). Smooth convolution approximation of
\(V\), preserving its Lipschitz bound and its reflection symmetries,
gives the same bound for a Lipschitz weight. Hence in this case
\(|R_{ij}(x)|\le(5D_V/2)\operatorname{dist}(x,\text{pair line})\).
The reference linear regret of that transfer is exactly the same distance.

Including the factor two in the linear score term, these estimates give
\[
 \begin{array}{ll}
 J_V\ge -4D_V m
       & \text{for general }V\ge0,\\[2pt]
 J_V\ge -10005 D_V L_{\rm lin}
       \ge-1.3\cdot10^{11} D_V Q^2 J
       & \text{for reflection-invariant }V\ge0 .
 \end{array}                                                    \tag{EP2}
\]
The general bound uses \(\mathbb E|Z|<2\).
For a signed bounded weight, add a constant \(\kappa\) to make it
nonnegative, apply (EP2), then subtract \(\kappa J\).

## Exact calibration for three common monotone tangent weights

Let \(w\) be an even bounded nonnegative function,
nonincreasing on \([0,\infty)\), with \(w'\) Lipschitz with
constant \(M_w\). For the three outgoing unit ray directions
\(\tau_j\), put \(A(z)=\sum_j w(\tau_j\cdot z)\). Then
\[
        J_A\ge\bigl(3\inf w-1.1\cdot10^8 M_w Q^2\bigr)J .    \tag{EP3}
\]
In each ray coordinate \((s,x)\), with \(x>0\) the right halfplane,
apply the exact weighted sorting and width comparison (TD2) using
the tangential weight \(w((s+t)/2)\). The rearrangement slacks are
at least \((\inf w)(J(U)-J(U^*))\). The nonnegative scalar
calibration slack of the centered interval filling is at least
\((\inf w)J(U^*)\). The remaining term is
\(2\int B_w(s,x)(1_{0<x<q_s}-1_{0<x<q_Y(s)})\,ds\,dx\),
where \(q_s\) is half the Lebesgue width of the actual spectator
fiber and \(q_Y(s)=\sqrt3(-s)_+\).

At \(p=(s,x)\), the calibration contrast is minus twice
the weighted third/right contrast of the translated tripod
through \(p\). Translate the displacement Gaussian from \(p\),
and use orthonormal coordinates \((t,n)\) along the
third/right reference ray and inward to the third phase.
With \(h=2x/\sqrt3\), the label contrast as a function of displacement
is \(\operatorname{sgn}n\,1_{\{t>-h-|n|/\sqrt3\}}\), denoted \(b_h\).
This is the two reflected cone description of (RC4). The
Gaussian integral of \(b_h\) vanishes. Writing \(z_s\) for the
component of the displacement in the original tangent direction,
\[
 \begin{split}
 B_w(s,x)&=-2\int G(z)[w(s+z_s/2)-w(s)]b_h(z)\,dz\\
         &=w'(s)K(x)+R_w(s,x),\\
 K(x)&=\frac{\sqrt3}{2}\mathcal A(2x/\sqrt3),
 \qquad
 \mathcal A(h)=2\int_0^\infty n\phi(n)\Phi(h+n/\sqrt3)\,dn .
 \end{split}
\]
The coefficient follows from \(z_s=-t/2-\sqrt3 n/2\) by integrating
the odd \(t\)-term in \(n\). In particular \(0\le K\le K_\infty<1\)
and \(0\le K'(x)\le\phi(2x/\sqrt3)\).
For fixed \(s\), the Taylor remainder \(R_w\) is \(M_w/3\)-Lipschitz
in \(x\). The factor in its integral is at most \(M_w z_s^2/4\).
The difference \(b_h-b_{h'}\) is supported on tangent sections
of length \(|h-h'|\) at every \(n\). The integral of
\(z_s^2G\) over those sections is at most
\(|h-h'|\int[\sup_t t^2\phi(t)+\phi(0)n^2]\phi(n)dn\),
which is bounded by \(|h-h'|\).
Since \(h=2x/\sqrt3\), this proves the claimed Lipschitz constant.
At fixed \(x\), \(B_w(s,x)\) is \(M_w\)-Lipschitz in \(s\):
the difference of the two increments
\(w(s+z_s/2)-w(s)\) is at most \(M_w|s-s'|\,|z_s|/2\).

Use one scalar function \(b_*(s)\) in all three orientations.
For \(s<0\) choose \(b_*(s)=B_w(s,q_Y(s))\).
Since \(w'(0)=0\), \(|w'(s)|\le M_w|s|\).
For \(x\ge q_Y/2\), \(|s|\,\phi(2x/\sqrt3)\le |s|\phi(|s|)<1\)
on the interval from \(x\) to \(q_Y\).
For \(x<q_Y/2\) use \(|s|\le2|x-q_Y|/\sqrt3\) and
\(|K(x)-K(q_Y)|\le1\). Together with \(R_w\) this gives
\[
                  |B_w(s,x)-b_*(s)|\le2M_w|x-q_Y|.
\]
For \(s\ge0\) choose
\(b_*(s)=w'(s)K_\infty+R_w(s,0)\).
Then \(w'(s)[K(x)-K_\infty]\ge0\), so
\(B_w(s,x)-b_*(s)\ge-M_w x/3\).
The two definitions of \(b_*\) agree at zero. On \(s<0\),
varying \(s\) at fixed \(x\), then varying \(q_Y\) by the displayed
estimate, bounds its Lipschitz constant by
\((1+2\sqrt3)M_w<5M_w\).
On \(s\ge0\), write \(b_*(s)=B_w(s,0)+w'(s)(K_\infty-K(0))\);
its Lipschitz constant there is at most \(2M_w\).

The remaining calibration bracket in each direction is therefore
bounded below by
\[
       2\int b_*(s)(q_s-q_Y(s))\,ds
                 -2M_w\int(q_s-q_Y(s))^2ds.
\]
On \(s<0\) this uses the absolute bound for either sign of the
width change. On \(s\ge0\) the width change is nonnegative.
By exact conservation of the ordinary spectator length in each
rearrangement, the sum of the three linear integrals is
\(\int\sum_i b_*(\tau_i\cdot x)(1_{U_i}-1_{Y_i})\,dx\), with
\(\tau_i\) opposite the bisector of the spectator label \(i\).
The difference of the two arguments at a transfer has magnitude
\(\sqrt3\) times its linear regret. Thus the sum is at least
\(-5\sqrt3 M_w L_{\rm lin}\). The squared widths for the three ray
directions cost at most \(2M_w\cdot3\cdot21384 Q^2 J\) by (RC2).
Use (RC3) for the linear regret. This proves (EP3) with the
stated constant.

## Assemble the true Gaussian weight

For \(|s|\le L\) use the even fourth-degree ridge
\[
                w(s)=\tfrac13-\tfrac23\eta s^2+\tfrac49\eta^2s^4 .
\]
On \([L,2L]\) extend its derivative linearly from \(w'(L)\) to zero,
and continue constantly beyond \(2L\), with an even extension on
the negative halfline. For \(b\le1/16\), this gives
\(M_w\le4\eta/3\), \(w\) nonincreasing on \([0,\infty)\),
\(w\le1/3\), and \(w\ge1/3-4b/3\ge1/4\).
The second and fourth moment identities in (QW1) give
\(A(z)=1-\eta |z|^2+\eta^2|z|^4/2\) on \(B_L\).

Let \(C(z)=e^{-\eta|z|^2}-A(z)\) on \(B_L\).
Its absolute value is at most \(b^3/6\) and its Lipschitz
constant on the ball is at most \(\eta^3L^5\).
For the latter, use
\(0\le e^{-u}-1+u\le u^2/2\) for \(u\ge0\) in its gradient.
Extend \(C\) to the plane via composition with the nonexpansive
Euclidean projection onto \(B_L\), preserving both bounds and
its reflection invariance. Apply the second line of (EP2)
after adding constant \(b^3/6\).

On \(B_L\) let \(F(z)=e^{-\eta|z|^2-\nu\cdot z}-e^{-\eta|z|^2}\).
Here \(|F|\le2a\) and \(|\nabla F|\le(2+4b)|\nu|\le3|\nu|\).
Extend by the same projection, now applying the first line
of (EP2) after adding \(2a\).
The reconstructed \(A+C+F\) equals \(W\) on \(B_L\), and
\(|A+C+F-W|\le4\) globally because \(\sup W\le2\).
Every pair with nonzero cut difference has at least one endpoint
in the changed set, so a pair with displacement at most \(T\)
has midpoint in \(B_L\). The discarded difference is at most
\(8m e^{-T^2/2}\). Combining (EP2) and (EP3) proves (EP1).

## Launch scale and limitations

For the true centered-physical Gaussian kernel based at a fitted
apex \(p\), \(\eta=e^2/(1+r)\) and \(\nu=2ep/(1+r)\).
With (CB5), \(Q\le3s_0/e\), \(s_0\le2K\ell\), \(|p|\le6w\),
and \(T\) on the order of \(\sqrt{\log(1/e)}\), we have \(L\le2Q\)
once the noise is small (enlarge the upper bound on \(Q\) to
\(3s_0/e\) if needed). The relative losses from (EP1) are
\[
 O_K(\ell^2)+O_K(\ell^7/e)+O_K(\ell^6),
\]
and its linear drift multiplied by the area-to-cut factor \(Q^{3/2}\)
is \(O_K(\ell^{5/2}/\sqrt e)\). In particular the weighted lower
bound has vanishing relative and linear errors if
\(L_1=O(e^\kappa)\) for any \(\kappa>3/5\) and fixed \(\alpha\).
Here \(\ell=\max\{L_1^{1/3}+\sigma\sqrt{24\log(1/\sigma)},\sigma^{2/5}\}\).
For example \(\ell^7/e\to0\) requires only \(\kappa>3/7\), and
the \(\nu\)-term after pinning requires \(\kappa>3/5\).
The improved weight comparison itself has no \(L_1/e\) requirement.

The score-regret bound \(L_1\le10^{52}e\) is already established by
the refined clock on the specific documented range
\(10^{-368}<e\le10^{-172}\), as recorded in (LR1)–(LR2).
A new rate assertion outside that range needs a valid regret bound
on that rate range, or a separately proved reduction. Even on
this range, the constants of (CB5) and the desired small model
accuracy have to be checked together.

The bound controls pinning at the launch scale. A uniform thin-exterior
entry theorem still needs a simultaneous taper, repair, and score-fit
comparison, with chart and tail estimates at the same rates.

[Relative linear score coercivity (RC2)–(RC3)](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md)
· [Weighted tangential calibration (TD2)](THREE_CELL_NEAR_ONE_TANGENTIAL_WEIGHT.md)
· [Quartic ray identity (QW1)](THREE_CELL_NEAR_ONE_NARROW_ANNULUS.md)
· [Coarse binary collars (CB5)](THREE_CELL_NEAR_ONE_COMMON_BINARY_COLLARS.md)
· [Refined clock (LR1)–(LR2)](THREE_CELL_REGRET_PHASE_CLEARING_AND_CUTS.md)
· [Weighted layer-cake comparison (WP2)](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)
· [Polynomial Euclidean pinning (QJ6)](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)
· [Exact scalar replay](check_three_cell_near_one_exact_gaussian_pinning.py).
