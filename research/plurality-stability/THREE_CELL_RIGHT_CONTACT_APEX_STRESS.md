# Quadratic displacement cost in the three-arm comparison

Fix \(0<r<1\) and \(\sigma=\sqrt{1-r^2}\). In the setting of (LO6)–(LO11), allow three injective unit-speed interface arcs \(X_i\) of length at least \(L\ge 3\sigma/2\) issuing from an arbitrary common point \(a\). The arcs are pairwise disjoint up to surface-null sets and each lies in one fixed tag. The tags may repeat and additional interfaces are allowed. Write \(p=|a|\), \(V_i(t)=X_i(t)-a\), \(\bar V=(V_1+V_2+V_3)/3\), and use the self- and cross-ray densities
\[
 k(t,s)=\frac{e^{-(t^2+s^2-2rts)/(2\sigma^2)}}{(2\pi)^2\sigma^2},
 \qquad j(t,s)=k(t,s)e^{-3rts/(2\sigma^2)}.
\]
Let \(k_L(t)=\int_0^L k(t,s)\,ds\) and define \(j_L\) likewise. Put
\[
 E_s=\frac2{1+r}\sum_i\int_0^L k_L(t)(t^2-|V_i(t)|^2)\,dt,\qquad
 E_c=\frac{9r}{2\sigma^2}\int_{[0,L]^2}j(t,s)|\bar V(\min(t,s))|^2\,dt\,ds .
\]
With \(E=E_s+E_c\), the label-plane surface interaction satisfies
\[
 \mathcal L_r(A)-\mathcal L_r(T)
 \ \ge\ E-C_r p\sqrt E-\frac{\mathcal L_r(T)}{1+r}p^2
                 -\frac{18}{2\pi\sigma}(1-\Phi(L)).            \tag{QA1}
\]
The rightmost term is zero for proper infinite arms. In particular at a hypothetical right contact with infinite arms, the centered stress \(E\) is at most
\[
 E\le
   \left(\frac{C_r+\sqrt{C_r^2+4\mathcal L_r(T)/(1+r)}}{2}\right)^2p^2 .
\]
For finite arms, the same quadratic bound on \(\sqrt E\) includes the explicit reference-tail term. Any violating geometry is excluded by (LO5), which gives \(\mathcal L_r(A)\le\mathcal L_r(T)\) at a right contact upon using \(S'_r(A)\le S'_r(T)\). The bound applies with arbitrary common apex and any extra interfaces permitted in (LO5).
[Label-plane first-variation comparison and the geometry of centered arms, LO5–LO11](THREE_CELL_LOCALIZED_INTERFACE_ORDER_TEST.md#the-label-plane-surface-interaction)

## Logarithmic kernel comparison

Write \(K\) for the relative Mehler kernel times the two ordinary Gaussian surface densities. The common shift \(a\) changes the logarithm of \(K(V_i(t),V_j(s))\) by exactly
\[
   -\frac{p^2+a\cdot(V_i(t)+V_j(s))}{1+r}.
\]
On each self-arc, the two squared-radius deficits \(u_i(t)=t^2-|V_i(t)|^2\) and \(u_i(s)\) improve the logarithmic lower bound by their sum divided by \(2(1+r)\), since \(|V_i(t)-V_i(s)|\le|t-s|\). For the six ordered cross-arcs, the calculation (LO7) saves at least \(3|\bar V(\min(t,s))|^2\) in the mean squared distance. To check this for \(t\le s\), set \(a_i=V_i(t)/t\), \(b_i=(V_i(s)-V_i(t))/(s-t)\). The term \(t^2\mathbb E_{i\ne j}|a_i-a_j|^2\) is at most \(3t^2-3|\bar V(t)|^2\), and the previous upper bounds on the two other terms still apply. The radial deficits in the cross term are nonnegative and may be discarded here. Apply convexity of the exponential to the averaged log ratio on the cross-arcs, then \(e^u\ge1+u\) on both the self and cross bounds. Their weights are two per self-arc and three total for the averaged cross-arcs. Repeated tags have a larger actual weight, so this remains a lower bound. After integration this proves the sharper signed form
\[
 \mathcal L_r(A)-\mathcal L_r(T)
 \ge E-\frac{
    p^2\mathcal L_r(T)+a\cdot\int_0^L (12k_L+6j_L)(t)\bar V(t)\,dt}
           {1+r}
      -\frac{18}{2\pi\sigma}(1-\Phi(L)).                      \tag{QA2}
\]
Here the finite-square reference is \(6\iint k+3\iint j\), and the missing Gaussian tail uses precisely the (LO9) bound. All comparisons first hold for finite \(L\). For infinite arms the lower bound passes to the limit by integrability of the reference weighted terms since \(|V_i(t)|\le t\).

## The displaced term is controlled by the centered stress

Use \(\delta=\sigma/2\), \(k_0=((2\pi)^2\sigma^2)^{-1}\), and
\[
 b=9r\delta^2 k_0 e^{-19/8}/\sigma^2,\qquad
 d=5 k_0\delta^3 e^{-5/4}/(1+r).
\]
On \((t,s)\in[\delta,2\delta]\times[2\delta,3\delta]\) the cross density is at least \(k_0e^{-19/8}\), and this rectangle and its transpose both contribute to \(E_c\). Choose \(t_0\in[\delta,2\delta]\) so that \(|\bar V(t_0)|^2\le E_c/b\). Write \(d_i(t)=t-|V_i(t)|\), a nonnegative nondecreasing function. On \(t\in[2\delta,3\delta]\) and \(s\in[0,\delta]\) the self density is at least \(k_0 e^{-5/4}\). As \(u_i(t)\ge t d_i(t)\), integration there gives \(\sum_i d_i(t_0)\le E_s/d\).

For \(t\ge t_0\), let \(u\) be the unit direction of \(V_i(t)\) (any unit direction if \(V_i(t)=0\)). Projection and unit speed give \(V_i(t_0)\cdot u\ge t_0-d_i(t)\). Since \(|V_i(t_0)|\le t_0\), this gives \(|V_i(t_0)-t_0u|\le\sqrt{2t_0d_i(t)}\). Thus
\[
        |V_i(t)-(t/t_0)V_i(t_0)|
                    \le (1+\sqrt2)t\sqrt{d_i(t)/t_0}.
\]
The same argument projecting onto the direction of \(V_i(t_0)\) for \(t\le t_0\) gives the bound \((1+\sqrt2)\sqrt{t d_i(t_0)}\). These inequalities also hold when the indicated direction is arbitrary because the endpoint is zero.

Write \(A_1=1/((2\pi)^{3/2}\sigma)\) and \(A_0=(2/3)\sigma^{3/2}A_1\). Integrating the bivariate Gaussian shows \(k_L(t)\le (2\pi\sigma)^{-1}\phi(t)\), hence \(\int_0^L t k_L(t)\,dt\le A_1\) and \(\int_0^{2\delta}\sqrt t\,k_L(t)\,dt\le A_0\). Average the last two estimates on the three arcs and use Cauchy–Schwarz. This gives
\[
 \int_0^L k_L(t)|\bar V(t)|\,dt
 \le \frac{A_1}{\delta\sqrt b}\sqrt{E_c}
    +\frac{1+\sqrt2}{\sqrt3}
         \left(\frac{A_0}{\sqrt d}
                         +\sqrt{\frac{A_1(1+r)}{2\delta}}\right)\sqrt{E_s}.
\]
Indeed the respective pieces are the \(t/t_0\) multiple of the shared mean at \(t_0\), the shorter times bounded using \(\sum_i d_i(t_0)\), and the longer times bounded from the weighted integral of \(t\sum_i d_i(t)\) in \(E_s\). Taking the Euclidean norm of the two coefficients times \(18/(1+r)\) defines \(C_r\) in (QA1), since \(j_L\le k_L\).

For example, the elementary constants satisfy \(C_r<39\) and \(\mathcal L_r(T)/(1+r)<1.31\) on \([0.788,0.790]\), by evaluating the elementary formula in 20 equal Arb intervals and using the upper bound \(\mathcal L_r(T)\le9/(2\pi\sigma)\). A correlation interval would require additional conditions forcing a violation of (QA1) by every nonsimplex right-contact maximizer.
