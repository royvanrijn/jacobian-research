# Absorb the radial midpoint curvature into the pinned tripod cut

Let \(Y\) be the centered Euclidean unit-Gaussian tripod and \(U\)
an ordinary partition differing from \(Y\) only in \(B_Q\), \(Q\ge1\).
Write \(m=|\{U\ne Y\}|\) and \(J=\mathcal J(U)\).
Use the ordered weighted cut \(J_W\) with midpoint weight
\[
  W(z)=\exp(-\nu\cdot z-\eta |z|^2),\qquad \eta\ge0.
\]
Let \(T\ge1\) be the pair-distance cutoff, \(L=Q+T/2\),
\(a=|\nu|L\) and \(b=\eta L^2\). If \(\sup W\le2\) and
\(a+b\le1/10\), then
\[
 \begin{split}
 J_W\ \ge{}&\bigl(\tfrac34-1.1\cdot10^8\eta Q^2\bigr)J\\
 &-\Bigl[2|\nu|+3|\nu|^2L+8\eta|\nu|L^2
       +\tfrac{16}{3}\eta^2L^3+2(a+b)^3+10e^{-T^2/2}\Bigr]m .
 \end{split}                                                    \tag{RC1}
\]
Thus the leading radial term in (QW2) has a relative cost of
order \(\eta Q^2J\). The bound uses the geometry of the reference
tripod and the rearrangement of ordinary partitions. The actual
interfaces may have arbitrary topology inside the comparison disk.

## Squared fiber deviations and linear score regret

Use the left-pinned chain of (QJ7), with interval length \(1/4\)
and \(N=\lceil 8Q\rceil\le9Q\). Let \(f\) be among the nonnegative
fiber deviations supported on \([-Q,Q]\) and bounded by \(4Q\),
and let \(E_f=\int_{\mathcal E}\Psi((f(s)-f(t))_+)\).
In a sampled chain, write \(S\) for the sum of increments at most
one and \(B\) for the sum of the others. Then
\[
 f(s_j)^2\le2S^2+2\min(B,4Q)^2\le2N\sum_{k\le j}\Psi(d_k).
\]
Here \(S^2\le N\sum_{\rm small}d_k^2\), while
\(\min(B,4Q)^2\le4QB\le NB\).
Average and integrate as in (QJ7). The factor \(1/\ell=4\)
converts the interval expectations into edge integrals, and
each edge contributes to at most \(N\) endpoints. Hence
\[
                     \int f^2\le648Q^2E_f.
\]
In each of the three ray orientations write \(a_s,b_s\) for the
matched thresholds, \(c_s=(a_s+b_s)/2\) and \(q_s=(b_s-a_s)/2\).
Set \(q_Y(s)=\sqrt3(-s)_+\). From (QJ9)–(QJ11) it follows that
\[
 \int c_s^2\le58320Q^2J,\qquad
 \int(q_s-q_Y(s))^2\le21384Q^2J .                              \tag{RC2}
\]
The pinning bounds \(|c_s|\le4Q\) and
\(|q_s-q_Y(s)|/\sqrt3\le4Q\) are the same as in (QJ7).

Let \(c_i^{\rm ref}=u_i/\sqrt3\), where \(u_i\) is the
unit reference sector bisector. Define the nonnegative
linear score regret
\[
       L_{\rm lin}=\int
         (c^{\rm ref}_{Y(x)}-c^{\rm ref}_{U(x)})\cdot x\,dx .
\]
Consider a transfer from reference label \(A\) to \(U\)-label \(B\)
in coordinates of the \(A/B\) ray, with normal coordinate \(x\)
increasing into \(B\). The reference pair scores differ there
by \(|x|\), and such a transfer has \(x\le0\).
At fixed tangent \(s\), use the matching right threshold \(b_s\).
On \(|x|\le2(-b_s)_+\) the integral of \(|x|\) is at most
\(2(-b_s)_+^2\le2|b_s-b_Y(s)|^2\), since \(b_Y=q_Y\ge0\).
On the complement \(x<b_s\) and \(b_s-x\ge|x|/2\).
This is a mismatch to the sorted right halfline.
Also \(|x|\le Q\) there, so
\(|x|\le2Q\min(b_s-x,1)\). The definition of \(L_B(s)\)
in (WP1) bounds its contribution by \(20Q L_B(s)\).
The \(B\)-to-\(A\) estimate uses \(a_s\) in the same way.
For each ray (WP1) gives
\(\int(L_A+L_B)\le180000 QJ\). The two squared
threshold deviations sum to \(2c_s^2+2(q_s-q_Y)^2\).
Summing over the three unordered pairs and using (RC2) gives
\[
                         L_{\rm lin}\le1.2\cdot10^7Q^2J .
                                                               \tag{RC3}
\]
The use of the transfer's own pair coordinates is essential to
avoid charging a spurious linear positive-ray width term.

## Signed coarea calibration of the quadratic ridges

Use the three tangent weights of (QW1), where the \(j\)-th
direction \(\tau_j\) is opposite the bisector of its spectator
label \(M\). Each weight is at least \(1/4\).
The rearrangement slacks and scalar order slacks in (TD2)
therefore give at least \(J/4\) for each weight, before its
linear calibration bracket. The parts of these brackets
coming from all monomials other than the radial ridges
\(-\tfrac23\eta c(s)^2\) use the Lipschitz bound in (TD2).
Together they cost at most
\[
       [2|\nu|+3|\nu|^2L+8\eta|\nu|L^2
                         +\tfrac{16}{3}\eta^2L^3]m .
\]

First treat the uncut radial ridge \(-\tfrac23\eta s^2\)
inside the bracket. In the halfplane \(x>0\) the translated
reference tripod through \((s,x)\) has \(M/B\) outward tangent
\(\tau=(-1/2,\sqrt3/2)\), inward normal to \(M\)
\(d=(-\sqrt3/2,-1/2)\), and radial parameter \(h=2x/\sqrt3\).
Its smoothed \(M/B\) score difference vanishes along that ray.
Its normal derivative there is
\[
 {\cal A}(h)=2\int_0^\infty n\phi(n)\Phi(h+n/\sqrt3)\,dn .
\]
This follows by pair reflection. In coordinates \((t,n)\)
of this ray, \(M\) is given by \(n>0,\ t>-n/\sqrt3\).
The binary limit is \({\cal A}_\infty=2\phi(0)\).
We have \(0\le{\cal A}\le{\cal A}_\infty<1\),
\(0\le{\cal A}'(h)\le\phi(h)\) for \(h\ge0\),
and \(|{\cal A}''(h)|\le1\) by differentiation under the
integral. In particular \(h{\cal A}'(h)\le1\).

The first \(s\)-derivative of this score difference at the ray
is \(-\sqrt3{\cal A}(h)/2\). Its second \(s\)-derivative is
\(\sqrt3{\cal A}'(h)/2\), because the normal-normal and
tangent-tangent second derivatives vanish by reflection and
constancy on the line. Gaussian differentiation represents
these derivatives as the first and second moments of the
tangential displacement against the two-label contrast. In
the latter identity the zeroth moment also vanishes.
Insert the ridge at the midpoint and expand its square.
The bracket, which is minus twice this weighted contrast
by (TD2), is exactly
\[
 B(s,x)=C[-s{\cal A}(2x/\sqrt3)+{\cal A}'(2x/\sqrt3)/4],
                   \qquad C=\tfrac23\sqrt3\,\eta.              \tag{RC4}
\]
Only the bracket is evaluated for the signed polynomial.
The lower bound for the nonnegative slacks used the full
positive clipped weight.

Choose the following single function of the tangent coordinate
for all three orientations:
\[
 b_*(s)=
 \begin{cases}
 B(s,q_Y(s)), & s<0,\\
 C[-s{\cal A}_\infty+{\cal A}'(0)/4],&s\ge0.
 \end{cases}
\]
It is continuous and \(5\eta\)-Lipschitz. For \(s<0\), its
derivative is \(C[-{\cal A}(-2s)+2s{\cal A}'(-2s)
-{\cal A}''(-2s)/2]\), which has absolute value at most
\(5C/2\). For \(s\ge0\) its derivative is \(-C{\cal A}_\infty\).

If \(s<0\) and \(x\ge q_Y/2\), the derivative in \(x\)
of (RC4) has magnitude at most \(4\eta\) between \(x\)
and \(q_Y\): there \(h\ge|s|\), so
\(|s|{\cal A}'(h)\le1\). If \(x<q_Y/2\), the same bound
\(|B(s,x)-b_*(s)|\le4\eta|x-q_Y|\) follows by using
\(|s|\le2|x-q_Y|/\sqrt3\), \(|{\cal A}-{\cal A}(2q_Y/\sqrt3)|\le1\)
and the Lipschitz bound for \({\cal A}'\).
For \(s\ge0\), \(q_Y=0\) and
\[
 B(s,x)-b_*(s)
  =C\left[s({\cal A}_\infty-{\cal A}(h))
                +({\cal A}'(h)-{\cal A}'(0))/4\right]\ge-\eta x.
\]
Thus the contribution of the centered spectator interval to the
bracket in each ray orientation is at least
\[
  2\int b_*(s)(q_s-q_Y(s))\,ds
                 -4\eta\int(q_s-q_Y(s))^2\,ds .
\]
The signs here apply to the signed integral from \(q_Y(s)\) to
\(q_s\), including a narrowing for \(s<0\).

By the exact preservation of spectator fiber length, the first
integral, with its factor two, equals
\(\int b_*(\tau_j\cdot z)(1_{U_M}-1_{Y_M})(z)\,dz\).
Over the three rays the integrals therefore sum to
\(\sum_i\int b_*(-u_i\cdot z)(1_{U_i}-1_{Y_i})(z)\,dz\).
For every transfer the difference of the arguments is
\(\sqrt3\) times its nonnegative linear reference score regret.
The signed sum is bounded below by
\(-5\sqrt3\eta L_{\rm lin}\).
Combining (RC2)–(RC3) bounds the full quadratic-ridge
loss by \(1.1\cdot10^8\eta Q^2J\).
This cancellation uses the same scalar function for each label.

To restore clipping, at a contributing \(s\in[-Q,Q]\) the
radial ridge can change only if the tangential displacement
\(z\) has \(|z|>T\).
The difference of the two squares is then at most
\(Q|z|+z^2/2\). Its Gaussian mean over that tail is at most
\((2Q+T+1)e^{-T^2/2}\).
The \(L^1\) difference of the two half-fiber spectator
indicators integrates to at most \(m/2\) in every orientation.
Accounting for the factor two in the bracket and the
factor two multiplying its integral gives total clipping
error at most
\(4\eta(2Q+T+1)m e^{-T^2/2}\le2m e^{-T^2/2}\),
using \(2Q+T\!=2L\) and \(\eta L^2\le1/10\).
The midpoint Taylor remainder and its pair-distance tail
are unchanged from (QW2). This proves (RC1).

## Remove launch amplification from the fitted-apex drift

In the through-crossing gluing let \(p\) be the actual triple
and \(v\) the fitted apex, in noise coordinates. Write
\(d=|v-p|\). Retain the checked conditions \(d<R/1000\),
\(Q=21R/80\), and \(U=u\) throughout \(B_{R/5}(p)\).
The last condition follows from the interior of the gluing
construction, since the shell starts above \(R/4-W_s\).
If \(d\ge16\), one reference phase of \(Y_v\) has distance
at least \(d/2\) from \(p\). It is absent from \(B_{d/4}(p)\),
while (DP2) gives its actual ordinary area on that disk
at least \(d^2/262144\). Retain the (DP2) physical-radius guard on that disk. It lies
inside the retained core and its noise-coordinate radius is at
least four.
It lies in \(B_{5d/4}(v)\), and \(1\le5d/4\le Q\).
Consequently (QJ13) gives
\[
    d^2/262144\le\sqrt{14\,000\,000}\,(5d/4)\sqrt{QJ},
    \qquad
    d\le 16+1.3\cdot10^9\sqrt{QJ}.
\]
The final inequality also covers \(d<16\).
With the physical pivot \(p_{\rm phys}\) and the original
midpoint variance \(a_{\rm var}^2\ge .99\), this gives
\[
        |\nu|\le \frac{100}{99}
           [e|p_{\rm phys}|+16e^2+1.3\cdot10^9e^2\sqrt{QJ}].
\]
The term \(2|\nu|m\) in (RC1) therefore charges at most
\(8\cdot10^{12}e^2Q^2J\) plus
\(2(100/99)(e|p_{\rm phys}|+16e^2)m\), by (QJ6).
Keep the original crude upper bound for \(|\nu|\) in the
higher-order midpoint terms and in the shell estimates.
The leading curvature terms now enter the same quadratic
absorption ledger as the volume repair.

The directed replay at \(e=10^{-191}\) gives a linear pinning
ratio about \(3.51\cdot10^{-6}\), compared with the former
\(0.00358\). With the same launch radius and the same stipulated
chart and pressure inputs at \(e=10^{-188}\), the new isolated
linear ratio is below \(0.12\), while the old bound exceeds \(3000\).
The latter is an isolated pinning check. The unpriced entrance,
far-interface fit and full chart have only been composed through
\(e=10^{-191}\), so no larger unconditional interval follows.

[Quadratic ridge decomposition (QW1)–(QW2)](THREE_CELL_NEAR_ONE_NARROW_ANNULUS.md)
· [Tangential calibration (TD2)](THREE_CELL_NEAR_ONE_TANGENTIAL_WEIGHT.md)
· [Pinned fiber bounds (QJ6)–(QJ13)](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)
· [Absolute sorting estimate (WP1)](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)
· [Directed checker](check_three_cell_near_one_relative_curvature.py)
