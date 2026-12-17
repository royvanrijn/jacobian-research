# A certified second-variation inequality at the tripod

This note proves one inequality for two explicit kernels at five parameter pairs. It moves no
interval in [the three-cell coverage](THREE_CELL_COVERAGE.md). The proof is computer assisted in
double precision with explicit padding, not with directed rounding. It is internal and unreviewed.

## TS1. Statement

Let \(0<r<1\), \(d=1-r^2\), \(t\ge0\), \(d\mu=y\,dy\) on \((0,\infty)\),
\(G(y)=e^{-y^2/(2d)}\), \(a=ryy'/d\) and
\[
 L(y,y')=\frac{G(y)G(y')}{d}\Big[\tfrac12e^{a}-\tfrac12e^{-a/2}+t\,ae^{-a}\Big],\qquad
 P(y,y')=\frac{G(y)G(y')}{d}e^{-a/2}.
\]
For bounded measurable \(f\) put
\[
 D(f)=\tfrac12\iint L\,(f(y)-f(y'))^2\,d\mu\,d\mu',\qquad
 \langle f,Pf\rangle=\iint P\,f(y)f(y')\,d\mu\,d\mu'.
\]
**For the pairs \((r,t)\) marked certified in the table below, every bounded measurable \(f\) with
\(\int_0^\infty f(y)e^{-y^2/2}d\mu=0\) satisfies \(\langle f,Pf\rangle\le D(f)\).**

| \(r\) | \(t\) | Outcome of the [checker](check_three_cell_tripod_form_certificate.py) |
|---|---|---|
| 373/400 | 1/4 | certified |
| 19/20 | 1/4 | certified |
| 24/25 | 1/4 | certified |
| 193/200 | 1/4 | certified |
| 373/400 | 0 | certified |
| 19/20 | 0 | not certified at this mesh |
| 97/100 | 1/4 | not certified at this mesh |
| 97/100 | 0 | fails, as it must |
| 197/200 | 1/4 | fails, as it must |

In the notation of [the ceiling note](THREE_CELL_CENTRED_ARC_CEILING.md#both-ceilings-are-second-variation-thresholds-at-the-tripod),
\(q_t(f)=\langle f,Pf\rangle-D(f)\). Thus \(t=0\) is the second-order form of the centred-arc value
and \(t=1/4\) is the form derived there by hand for the one-mode bound. TS1 concerns the two
kernels only. It does not assert that derivation. The two rows marked "not certified" are
true according to the floating-point eigenvalues of that note, with margins \(.012\) and \(.010\).
The last two rows have eigenvalue above one there, and serve as negative controls.

## Proof

Fix cells \(I_0=(0,h_0]\), \(I_1,\dots,I_n\) covering \((h_0,Y]\) and \(J_m=(Y+mh_t,Y+(m+1)h_t]\),
\(m\ge0\). For a set \(I\) write \(|I|=\mu(I)\), \(F_I=\int_If^2d\mu\), \(\mu_I=\int_If\,d\mu\). For the
core cells write \(F_j,\mu_j,|I_j|\). Note \(\mu_j^2\le|I_j|F_j\). Since \(L\ge0\), \(D(f)\) is at least
the sum of its parts over disjoint sets of pairs.

**Core pairs.** Let \(0\le\lambda_{jk}\le\inf_{I_j\times I_k}L\) be symmetric. Then
\[
 \sum_{j,k\ge1}\frac{\lambda_{jk}}2\iint_{I_j\times I_k}(f-f')^2=\sum_jA_jF_j-\mu^{\mathsf T}\lambda\mu,
 \qquad A_j=\sum_k\lambda_{jk}|I_k| .
\]
Two lower bounds for \(L\) on a rectangle are used. With
\(Q_c=(y^2+y'^2+c\,yy')/(2d)\) one has \(dL=\tfrac12e^{-Q_{-2r}}-\tfrac12e^{-Q_r}+ta\,e^{-Q_{2r}}\).
The convex \(Q_{-2r}\) is largest at a corner, and \(Q_r,Q_{2r},a\) increase in both variables.
Secondly \(\phi(a)=\tfrac12e^a-\tfrac12e^{-a/2}+tae^{-a}\) is increasing, so
\(dL\ge G(\mathrm{hi}_j)G(\mathrm{hi}_k)\phi(a(\mathrm{lo}_j,\mathrm{lo}_k))\).

**The kernel \(P\) on the core.** Let \(|P-p_{jk}|\le E_{jk}\) on \(I_j\times I_k\), with \(p,E\)
symmetric. For positive weights \(\theta\),
\[
 \langle f_c,Pf_c\rangle\le\mu^{\mathsf T}p\mu+\sum_{j,k}E_{jk}\sqrt{|I_j||I_k|F_jF_k}
   \le\mu^{\mathsf T}p\mu+\sum_j\kappa_jF_j,\qquad
   \kappa_j=\theta_j^{-1}\sum_kE_{jk}\sqrt{|I_j||I_k|}\,\theta_k ,
\]
where \(f_c\) is \(f\) on the core. Put \(C_j=A_j-\kappa_j\).

**The cell at zero.** Convexity gives \(e^a-e^{-a/2}\ge\tfrac32a\), so
\(L\ge\tfrac{3r}{4d^2}yy'G(y)G(y')\). For \(y\le h_0\) and \(y'\in I_k\) this is at least
\(y\sigma_k\), with \(\sigma_k=\tfrac{3r}{4d^2}G(h_0)\min(yG)\) over the endpoints of \(I_k\). Let
\(Z_0=\int_0^{h_0}f^2y^2dy\). For \(k\) in a set \(K\) of core cells,
\[
 \iint_{I_0\times I_k}y\sigma_k(f-f')^2\ \ge\ \sigma_k\Big[\tfrac12|I_k|Z_0-\tfrac{2h_0^3}{3}F_k\Big],
\]
using \((\int_0^{h_0}fy^2dy)^2\le Z_0h_0^3/3\) and the arithmetic–geometric mean inequality with
parameter \(1/2\). Put \(c_0=\tfrac12\sum_K\sigma_k|I_k|\).

**The tail.** Let \(J_{-1}\) be the union of the core cells inside \((Y-h_t,Y]\), and
\(u_m=Y+mh_t\). On \(J_m\times J_{m-1}\), \(m\ge0\),
\(Q_{-2r}\le(2h_t^2+(1-r)u_mu_{m+1})/d\). Also \(Q_r-Q_{-2r}=3ryy'/(2d)\) increases in both variables, and the checker verifies that it
exceeds one on \(J_0\times J_{-1}\), so \(1-e^{-(Q_r-Q_{-2r})}\ge\tfrac12\) on every link. Hence
\(L\ge\Lambda_m:=\tfrac1{4d}\exp(-(2h_t^2+(1-r)u_mu_{m+1})/d)\) there, and
\[
 \Lambda_m\iint_{J_m\times J_{m-1}}(f-f')^2\ge\Lambda_m\big[\tfrac12|J_{m-1}|F_{J_m}-|J_m|F_{J_{m-1}}\big].
\]
Summing over \(m\ge0\) gives \(\sum_m\tau_mF_{J_m}-\Lambda_0|J_0|F_{J_{-1}}\) with
\(\tau_m=\tfrac12\Lambda_m|J_{m-1}|-\Lambda_{m+1}|J_{m+1}|\). Since
\(\Lambda_{m+1}/\Lambda_m\le\varrho=e^{-2h_t(Y+h_t)/(1+r)}\) and
\(|J_{m+1}|/|J_{m-1}|\le\varsigma\), one has \(\tau_m\ge\Lambda_m|J_{m-1}|(\tfrac12-\varrho\varsigma)\).
Put \(T=\sum_m\tau_mF_{J_m}\). For \(c\ge1\) the terms
\(e^{-cu_m^2}/(\Lambda_m|J_{m-1}|)\) decrease at least by the factor
\(\exp(-2h_tY(c-\tfrac1{1+r})+h_t^2(\tfrac2{1+r}-c))\), so the two sums
\[
 R_G=\sum_m\frac{\int_{J_m}G^2d\mu}{\tau_m},\qquad R_w=\sum_m\frac{\int_{J_m}e^{-y^2}d\mu}{\tau_m}
\]
are bounded by their first terms times explicit constants, using
\(\int_{J_m}G^2d\mu\le\tfrac d2e^{-u_m^2/d}\) and \(\int_{J_m}e^{-y^2}d\mu\le\tfrac12e^{-u_m^2}\).

**Remaining parts of \(\langle f,Pf\rangle\).** Let \(g\) be \(f\) off the core. As \(P\le G(y)G(y')/d\),
\[
 \int|f_c|G\,d\mu\le\sum_jG(\mathrm{lo}_j)\sqrt{|I_j|F_j},\qquad
 \int|g|G\,d\mu\le\sqrt{h_0Z_0}+\sqrt{R_GT}.
\]
Let \(C^\circ_j\) be \(C_j\) minus the debits \(\tfrac{2h_0^3}3\sigma_k\) and \(\Lambda_0|J_0|\) charged
above, and \(B=\sum_jG(\mathrm{lo}_j)^2|I_j|/C^\circ_j\). For \(\varepsilon>0\),
\[
 2|\langle f_c,Pg\rangle|+|\langle g,Pg\rangle|\le2\varepsilon\sum_jC^\circ_jF_j
 +\Big(\frac{Bh_0}{\varepsilon d^2}+\frac{2h_0}d\Big)Z_0+\Big(\frac{BR_G}{\varepsilon d^2}+\frac{2R_G}d\Big)T .
\]
Collecting, with \(C^*_j=(1-2\varepsilon)C^\circ_j\) and \(c_0',c_\infty'\) the remaining coefficients
of \(Z_0\) and \(T\), all positive by the checker,
\[
 D(f)-\langle f,Pf\rangle\ge\sum_jC^*_jF_j-\mu^{\mathsf T}(\lambda+p)\mu+c_0'Z_0+c_\infty'T .   \tag{1}
\]

**Balance.** Let \(w=e^{-y^2/2}\) and choose constants \(c_j\). Then
\(\int_{I_j}fw\,d\mu=c_j\mu_j+e_j\) with \(e_j^2\le F_jV_j\), \(V_j=|I_j|\sup_{I_j}|w-c_j|^2\). Also
\(|\int_{I_0}fw\,d\mu|\le\sqrt{h_0Z_0}\) and \(|\int_{y>Y}fw\,d\mu|\le\sqrt{R_wT}\). The balance condition
and Cauchy–Schwarz give, for \(0<\vartheta<1\),
\[
 (c\cdot\mu)^2\le\Omega\Big[\vartheta\sum_jC^*_jF_j+c_0'Z_0+c_\infty'T\Big],\qquad
 \Omega=\sum_j\frac{V_j}{\vartheta C^*_j}+\frac{h_0}{c_0'}+\frac{R_w}{c_\infty'} .
\]
Using \(F_j\ge\mu_j^2/|I_j|\) on the other \((1-\vartheta)\) part, (1) becomes
\[
 D(f)-\langle f,Pf\rangle\ge\mu^{\mathsf T}\Big[\operatorname{diag}\frac{(1-\vartheta)C^*_j}{|I_j|}
      -(\lambda+p)+\frac{cc^{\mathsf T}}{\Omega}\Big]\mu .
\]
The checker shows that this matrix is positive definite. \(\square\)

## Parameters and replay

The mesh is geometric with ratio \(1.01\) from \(h_0=10^{-8}\) to \(1.5\) and then uniform with step
\(.005\) to \(Y=7\), in all 2991 cells. Further \(h_t=1/2\), \(\varepsilon=\vartheta=10^{-3}\), and \(K\)
consists of the cells inside \([.2,1]\). The weights \(\theta\) come from a fixed-point iteration,
and any positive weights are admissible. The rank-one coefficient is lowered to at most
\(4/|s\circ c|^2\) in scaled variables, which only weakens the matrix.

~~~sh
cd research/plurality-stability
../../.venv/bin/python check_three_cell_tripod_form_certificate.py 19 20 0.25
~~~

Each run takes about a minute and a few gigabytes of memory. For \(r=19/20,t=1/4\) it reports
\(c_0'=1.30\), \(c_\infty'=1.000000\), \(\Omega=.0238\) and least ratio \(C_j/A_j=.995\).

### What the computation assumes

* Every bound is computed in IEEE double precision and then moved by the relative amount
  \(10^{-9}\) to the unfavourable side, with \(10^{-300}\) added to upper bounds against
  underflow. This presumes that each expression, including `exp` and `expm1`, has relative error
  below \(10^{-12}\). It is not interval arithmetic.
* The matrix is scaled to unit diagonal part, shifted by \(-10^{-5}\) and factorized by LAPACK
  Cholesky. The checker bounds the rounding in forming the matrix and the backward error of the
  factorization, by the standard estimate \(\gamma_{n+1}n\|S\|\), together below \(10^{-8}\).
* A replay with directed rounding would remove both assumptions. It has not been written.

## Scope

* TS1 is a statement about the tripod alone. Profiles at positive distance are not covered, and
  [the ceiling note](THREE_CELL_CENTRED_ARC_CEILING.md) lists
  what is missing.
* The identification of \(t=1/4\) with the one-mode bound rests on a second-order expansion that
  has not been checked independently.
* Each certified row is one rate. No interval of rates is covered.
* At \(r=193/200\) the form with \(t=1/4\) is certified, while the floating-point eigenvalue for
  \(t=0\) exceeds one there. If confirmed, the one-mode term is necessary at that rate.
