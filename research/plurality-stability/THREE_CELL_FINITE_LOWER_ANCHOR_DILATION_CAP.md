# Finite lower anchors bound the cyclic dilation moment

Let \(f=1_A\) be an ordinary balanced planar maximizing partition tying the regular simplex \(T\) at \(r\in[.90,.91]\). Use the cyclic score projection \(P\), \(F=P f\), \(R=f-F\), \(h=T_{\sqrt r}R\), \(b=\|h\|_2\), and \(B=b^2\). Use \(g\) for the radial-pair angular rearrangement loss of \(F\) from the simplex, as in the angular-matched contact identity. Thus \(0\le g\le1\) and its integral under the \(r\)-correlated radii is \(B\). Write \(U=|X|^2+|Y|^2\). The previous cyclic entry argument gives an unconditional small-\(b\) exclusion at \(b\le1.6\cdot10^{-7}\) through CDE4–CDE6. The result below gives a genuine finite-angle-anchor coupling of the fourth radial moment to measured latent score constraints.

Fix the angular-matching scale \(\lambda(s)^2=r(1-s^2)/(s(1-r^2))\). The exact cyclic deficit is
\[
 J(s):=S_s(T)-S_s(\lambda(s)F)
   =C(s)\mathbb E_r[g e^{k(s)U}],\quad
 C(s)=\frac{r^2(1-s^2)}{s^2(1-r^2)},\quad
 k(s)=\frac{1-r/s}{2(1-r^2)}.
\]
The decreasing angular moment at a lower anchor is the one used below. The exact cyclic-mixture comparison also provides an independently applicable way to lower-bound this moment.
[Balanced angular anchor](THREE_CELL_BALANCED_ANGULAR_ANCHOR.md)

## Conditional jet identity at a finite lower anchor

Take \(s<r\) such that the simplex is globally optimal at \(s\), and put
\[
 a=\lambda(s)^{-2},\qquad q=1-(1-s)a,\qquad
 v=\frac{s a}{q},\qquad v_0=\frac{a-(1-r)}r .
\]
Assume \(v_0>0\). Then \(q>r\) and \(v<1\). Write \(h_q=T_{\sqrt q}R\) and \(W_{v_0}=dN(0,v_0 I)/d\gamma\). The residual gain \(G(s)=S_s(\lambda(s)R)\) satisfies the exact conditional expansion
\[
 G(s)=\int W_{v_0}(z)
      \sum_{\alpha\in\mathbb N^2}
         \frac{((q-r)/r)^{|\alpha|}}{\alpha!}
                      |\partial^\alpha h(z)|^2\,d\gamma_2(z).     \tag{FLC1}
\]
Indeed \(G(s)=\|h_q\|_{L^2(N(0,vI))}^2\) by the latent identity. If \(X\sim N(0,v_0 I)\) and \(Z\sim\gamma_2\) independently, then \(\sqrt{r/q}X+\sqrt{1-r/q}Z\sim N(0,vI)\), using \(v=(r/q)v_0+1-r/q\). For fixed \(X=x\), the Hermite coefficients in \(Z\) of \(h_q(\sqrt{r/q}x+\sqrt{1-r/q}Z)\) are the displayed derivatives of \(h=T_{\sqrt{r/q}}h_q\), with the corresponding square-root weight. This follows by differentiation of the Gaussian density. Conditional Parseval, then integration over \(X\), gives (FLC1); all terms are nonnegative.

Equivalently, if \(\widetilde a_n\) are the degree energies of \(h\) in Gaussian measure \(N(0,v_0I)\), then
\[
 G(s)=\sum_{n\ge0}\left(1+\frac{q-r}{rv_0}\right)^n\widetilde a_n .
\]
The Gaussian derivative ladder gives
\(\sum_{|\alpha|=m}\|\partial^\alpha h\|_{\nu_{v_0}}^2/\alpha!
=v_0^{-m}\sum_n\binom nm\widetilde a_n\), and summation gives the identity. Thus one may retain finite stretched spectral degrees or conditional score jets rather than replace all terms by their zeroth order. The zeroth tilted mean equals the actual imbalance of the scaled partition:
\[
 \delta_{\rm mass}
   :=\big|\gamma_2(\lambda(s)A)-p_*\big|
    =\left|\int W_{v_0}h\,d\gamma_2\right|.
\]
To see this, integrate the smoothed residual under variance \(v_0\), which gives the original field under physical variance \(1-r+r v_0=a\). The cyclic part is balanced for every centered variance.

The exact balanced competitor comparison implies
\[
             J(s)\ge G(s)-\sqrt{8/3}\,\delta_{\rm mass}.           \tag{FLC2}
\]
The amount recolored is half the \(\ell^1\) quota error and its stability charge is at most twice that amount. A centered three-vector has \(\ell^1\) norm at most \(\sqrt{8/3}\) times its Euclidean norm, by minimizing its squared norm at fixed positive sum. A better exact mass repair can replace the explicit error in (FLC2).

For \(s<r\), set \(k_*=-k(s)>0\). Thus (FLC1)–(FLC2) lower-bound the decreasing radial Laplace moment \(\mathbb E[g e^{-k_*U}]/B\). This competes with the upper tail instead of reinforcing it.

## Fourth-moment certificate and explicit conditional entry

Suppose \(s=.88\), \(b>0\), and the actual assignment satisfies
\[
 \int |z|^2|h(z)|^2d\gamma_2(z)\le2B,\qquad
                         \delta_{\rm mass}\le B/200.              \tag{FLC3}
\]
Keeping only the zeroth jet and using Jensen against \(|h|^2/B\) gives
\(G(s)/B\ge v_0^{-1}\exp(-(1-v_0)/v_0)\). Hence the directed scalar check gives
\[
        \mathbb E_r[g e^{-k_0 U}]\ge .66 B,\qquad k_0=.059 ,
\]
using \(k_*\ge k_0\). This bound also applies when measured higher jets give the same normalized lower bound directly, even if the first condition in (FLC3) is not known.

Fix a positive cutoff \(c\), set \(\eta=c^2/(1-e^{-k_0c})\), and write \(w(U)=U^2-\eta(1-e^{-k_0U})\). Convexity, \(w(0)=w(c)=0\), and strict increase after \(c\) show that \(w_+\) is supported on \([c,\infty)\). The decreasing-moment lower bound gives the exact dual estimate
\[
           \mathbb E_r[U^2g]\le .34\,\eta B+\mathbb E_r[w(U)_+].
                                                                  \tag{FLC4}
\]
The last expectation for any \(r\in[.90,.91]\) is bounded by the value at \(.91\). Indeed \(U=2(1+r)E_1+2(1-r)E_2\) for independent unit exponentials, and expectation of any convex function of \(U\) is even and convex as a function of \(r\), hence nondecreasing for \(r\ge0\). The positive part is convex here. At \(.91\) the exact density is
\[
 \frac{e^{-u/3.82}-e^{-u/.18}}{3.82-.18},\qquad u>0 .
\]
The tail integral in (FLC4) therefore uses elementary exponential moments. For a scale \(\ell\), its contribution before the density denominator is
\[
 \ell e^{-c/\ell}(c^2+2\ell c+2\ell^2-\eta)
        +\frac{\eta e^{-c(k_0+1/\ell)}}{k_0+1/\ell}.
\]

Insert (FLC4) in (CDE4), and use the exact noncyclic cap
\(\mathscr D_r(R)\le(2+r+r^{-1})Y\), \(Y=\sum n^2r^nW_n(R)\).
The directed checks give the following actual conditional extensions, uniformly on \([.90,.91]\).

* With (FLC3), \(b\le2.1\cdot10^{-7}\) implies \(\mathcal A_b<2.497\cdot10^{-8}\) by (CDE6) and \(c=122\).
* With (FLC3) and the additional shared measured bound \(Y\le16B\), \(b\le4.2\cdot10^{-7}\) implies \(\mathcal A_b<2.445\cdot10^{-8}\) using \(c=117\).

Both fall below the existing chart-free cap \(1/40000000\) of (DC7). The actual contact is therefore the simplex in either case. In these very small ranges the degree-two spectral logarithmic cap from (CDE6) increases with \(B\), so testing the upper endpoint covers the full range. The improved caps apply on the weighted mass and shape class (FLC3). The equal-width cyclic entry still supplies the small-\(b\) cutoff for arbitrary maximizers.

For general measured data, put
\(L=(\text{jet lower gain}-\text{repair cost})/(C(s)B)\)
in the positive-part bound (BA6). The exactly balanced support (BA3)
supplies an alternative lower bound for \(L\).

The positive-part integrand's threshold set is a union of a low interval and a high tail by convexity. Both endpoints and integrals can be independently enclosed, without dividing the radial and spectral budgets into unrelated profiles. The same dual with \(U\) in place of \(U^2\) gives an upper bound suitable for the signed slope condition (AM1), including at macroscopic breaking energy. For example, on \([.90,.91]\) there is no actual right contact satisfying all of
\[
  B\ge 1/20,\qquad
  U_h:=B^{-1}\int |z|^2|h|^2d\gamma_2\ge1,\qquad
  N_h:=rS'_r(R)/B\le4,\qquad \beta\cdot d_{\rm flux}\ge0,
  \qquad L\ge .945
\]
at the test anchor \(s=.88\), where \(L\) is the same normalized measured lower-anchor reserve just defined. The elementary cap uses \(k_*\ge.059\), \(c=21\), \(\eta=c/(1-e^{-.059c})\) and positive-part weight \(U-\eta(1-e^{-.059U})\). Convex order again puts the expectation at \(r=.91\). The exact exponential tail jets give \(\mathbb E[Ug]/B<1.82\) using \(B\ge1/20\). However (AM1), \(D'_r\ge0\), and the displayed conditions require
\[
 \mathbb E[Ug]/B\ge4-8(1-r)^2/r-(1+r^2)/r\ge1.9 .
\]
Both subtracted terms decrease in \(r\) on this range. The reserve \(L\ge.945\) is a separate hypothesis on weighted lower-anchor gain. It allows a finite exclusion at the larger symmetry defect \(B\ge1/20\).

## Replay

    .venv/bin/python -B research/plurality-stability/check_three_cell_finite_lower_anchor_dilation_cap.py

The checker evaluates the finite \(s=.88\) lower Laplace constraint on 256 rate slabs and uses directed exact exponential tail moments. No optimization output is needed for either retained conditional radius.
