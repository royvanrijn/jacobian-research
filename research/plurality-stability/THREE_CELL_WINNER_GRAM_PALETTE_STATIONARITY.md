# Winner-localizing score Grams and stationarity of finite reweightings

## Joint winner Grams

Let \(f_i=1_{A_i}\) be an ordinary maximizing assignment, \(U_i=T_rf_i\), and \(\beta\) its centered prices. For the square-root Mehler probes \(\psi_a(z)=\sqrt{M_q(x_a,z)}\) at any fixed \(0<q<1\), every matrix
\[
  W_{ij,ab}=\int f_i(z)\psi_a(z)\psi_b(z)
                 [U_i(z)-U_j(z)-\beta_i+\beta_j]\,d\gamma(z)
\]
is positive semidefinite. Multiplication by a nonnegative source-panel test preserves this statement. The support assignment and the score contrast are the same \(f\); there is no independent residual function per entry. This uses precisely the pointwise winner inequality on \(A_i\). It does not need a preassigned winner mask. The same matrices apply alongside the [two-sided winner masks in (AH10)](THREE_CELL_DILATION_SHARED_AFFINE_TEST.md).

For a fixed rational direction \(v\), put \(g=(\sum_a v_a\psi_a)^2\), including a nonnegative source-panel test if desired, and \(m=\int gf_i\,d\gamma\). Use the centroid map \(B_A w=m(\mathbf e_i-\mathbf e_j)\). The [translation identity (TP1)](THREE_CELL_SHARED_TRANSLATION_PRESSURE.md) rewrites the directional inequality exactly as
\[
 \langle g f_i,T_r(f_i-f_j)\rangle
       -\frac1{1+r}\sum_k\langle (w\cdot x) f_k,T_rf_k\rangle\ge0.
\]
For a bounded mass and centroid box, one can retain the same vector \(w\) through these exact coupling equations or enclose its full range in a directed certificate. Both terms are colored quadratic pair probes on the same assignment used in DC6. This eliminates the otherwise independent product \(m(\beta_i-\beta_j)\). Gaussian factors in \(g\) use the same midpoint observation formula as the score Gram, with source panels handled as ordinary Gaussian pair integrals.

The full family of positive score Grams and winner Grams implies exact winner realizability under label sum one and distinct score differences. The score Grams give \(f_i\ge0\). The winner Grams imply \(f_i(U_i-U_j-\beta_i+\beta_j)\ge0\) almost everywhere, by the same density argument applied to this signed field. Once \(f\ge0\) and the label sum is one, \(U_i\) and the priced contrasts are bounded and the signed fields are in \(L^2(\gamma)\). If \(f_i-f_j\) is nonconstant then \(T_r(f_i-f_j)-\beta_i+\beta_j\) is analytic and nonidentically zero, so its zero set is null. At almost every point there is at most one eligible label. Distinctness holds in particular at full centroid rank. Thus \(f\) is the actual deterministic winner without requiring Parseval as a separate premise in the all-probe limit.

## Full compact stationarity excludes every polynomial perturbation

Any actual stationary assignment with prices satisfies, distributionally,
\[
  \sum_i (T_rf_i-\beta_i)\nabla f_i=0.                         \tag{S}
\]
Indeed a smooth compact vector field gives the adjusted first variation. This is equivalent to the signed normal identity and follows by Gaussian integration by parts. To consider formal relaxed fields \(F_i\), impose (S) by testing its distributional form. If \(F_i=1_{T_i}+P_i\), each \(P_i\) a polynomial, with label sum one and ordinary balanced means, the condition forces \(P=0\).

On any open reference sector the distributional identity implies the analytic identity \(\sum_i(T_rF_i-\beta_i)\nabla P_i=0\), which extends to the plane. For each label \(j\), along interior rays of its reference sector \(T_r 1_{T_i}\) tends to \(\delta_{ij}\) exponentially in the squared distance, because the two reference halfspaces have linearly growing signed normal distances. The polynomial
\[
 Q_j=\sum_i(T_rP_i-\beta_i)\nabla P_i+\nabla P_j
\]
therefore decays exponentially along every one of these rays, up to a polynomial factor. Its restriction to each such ray is a polynomial tending to zero, hence is identically zero. Thus \(Q_j=0\) on an open cone and everywhere. Subtracting these equations gives that all \(\nabla P_j\) agree. Their sum is zero, so each polynomial is constant. The balanced means make these constants zero. This argument uses all compact priced stationarity tests, irrespective of how a finite solver encodes them.

## A directed finite test for the degree-eleven palette

Put \(P_i=\sum_{n=1}^{11} c_n p_{in}\) with \(p_{in}=\Pi_n1_{T_i}\). For every \(r\in[.90,.91]\), every nonzero \(c\) with \(\|c\|_2\le1/50\) fails compact priced stationarity on the finite test below. No particular scalar spectral reweight, curvature or anchor is assumed.

The simultaneous rotation by \(120^\circ\) and label cycle preserves this formal family. Hence the vector on the right of TP1 vanishes. The centroid map of \(F=1_T+P\) is \((1+c_1)B_T\), which is invertible on the centered label plane. Thus the exact translation pressure must be zero. At each of the 17 interior probes in the accompanying JSON, let
\[
 R_{p,\ell}(c)=\sum_i (T_rF_i)(x_p)\partial_\ell P_i(x_p)
            = [M_rc]_{p,\ell}+[N_r(c)]_{p,\ell},\qquad \ell=1,2.
\]
The two linearized coefficients are
\[
 M_{p,\ell,n}=\sum_i(T_r1_{T_i})(x_p)\partial_\ell p_{in}(x_p),
 \qquad
 N_{p,\ell}(c)=\sum_{n,m}c_n c_m r^n\sum_i p_{in}(x_p)\partial_\ell p_{im}(x_p).
\]
The rational matrix \(L\) in the JSON has its entries divided by \(2^{24}\). The checker verifies
\[
 \|LM_r-I\|_{\rm F}<.233,\qquad
 \|LN_r(c)\|_2<35.16\|c\|_2^2
\]
uniformly on the whole band. Consequently
\[
 \|LR(c)\|_2\ge (.767-35.16/50)\|c\|_2>.063\|c\|_2.
\]
An actual stationary formal field would have \(R(c)=0\) at each of these interior observations. This excludes the entire small eleven-coordinate palette, not only the two earlier fitted examples.

The projected polynomials are evaluated by the polar Laguerre formula. Their derivatives can be computed without trigonometric quadrature by writing \(t^{m/2}e^{im\theta}=((x+iy)/\sqrt2)^m\). The simplex scores at the center rate \(.905\) are bivariate Gaussian distribution functions of the two inward normal projections, with correlation \(1/2\). Their Plackett integrals use the directed three-point Gauss remainder from the six-probe proof. For the interval estimate, differentiate these probabilities explicitly. For thresholds \(a=r u/\sqrt{1-r^2}\), \(b=r v/\sqrt{1-r^2}\), the derivative is
\[
 \frac{u\phi(a)\Phi((2b-a)/\sqrt3)+v\phi(b)\Phi((2a-b)/\sqrt3)}
      {(1-r^2)^{3/2}}.
\]
The signed multiplication by \(L\) takes place before taking the interval norm. The replay has a center-rate error \(<4.359\cdot10^{-7}\), linear deviation \(<.232228\), and quadratic norm \(<35.150116\). The rational matrix only proposes the certificate. No numerical SVD is used in verification.

## An integrated transfer to actual assignments

Let an actual stationary \(f=1_T+P+e\) have balanced means, the same \(P\) as above, and \(0<\|c\|\le1/50\). There is an effective positive panel radius \(\delta\) for which the finite stationarity probes imply a relative lower bound on the residual \(e\).

For each observation \(x_p\) choose a common nonnegative \(C^1\) bump \(\eta_p(z)=\eta_\delta(z-x_p)\) inside the same open reference sector, with unit Lebesgue integral. One explicit choice is
\[
  \eta_\delta(x)=\frac{3}{\pi\delta^2}(1-|x|^2/\delta^2)_+^2 .
\]
Let \(\widetilde M,\widetilde N\) denote the averages of the previously defined rows at these bumps. Use the same \(L\). The error from replacing each observation by its average is bounded by the radius times the supremum of the first derivatives of each row on the fixed core panels. These derivatives have effective bounds from the fixed polynomials and the Gaussian score bound. For instance let \(C_M,C_N\) be the Frobenius norms of the respective entrywise gradient suprema, where \(C_N\) uses the coefficients of \(c_n c_m\). Choose \(\delta\) small enough that
\(\delta\|L\|_{\rm F}C_M\le.001,\quad
\delta\|L\|_{\rm F}C_N\le.1\), as well as respecting the reference sector. Then
\[
 \|L(\widetilde M c+\widetilde N(c))\|_2>.05\|c\|_2 .
\]

Let \(\varphi=\phi_2\) and use the compact vector field \(X_{p,\ell}=\eta_p\,\mathbf e_\ell/\varphi\). Its Gaussian divergence is exactly \(\partial_\ell\eta_p/\varphi\). For \(F=1_T+P\), write \(V=T_rf-\beta\). The stationarity equation for the actual \(f\), tested against \(X_{p,\ell}\), gives the exact volume decomposition
\[
 0=-\int\eta_p \sum_i (T_rF_i-\beta_i)\partial_\ell P_i
    +\sum_i \int e_i\,\operatorname{div}_\gamma(X_{p,\ell} V_i)\,d\gamma
    -\int\eta_p \sum_i (T_re_i)\partial_\ell P_i .
\]
There are no point derivatives of \(e\). Compact \(C^1\) tests follow from smooth tests by approximation. The integrals without \(d\gamma\) use Lebesgue measure. Define
\[
 A_{p,\ell}=2\|\partial_\ell\eta_p/\varphi\|_{L^2(\gamma)}
              +\frac{r}{\sqrt{1-r^2}}\|\eta_p/\varphi\|_{L^2(\gamma)},\qquad
 B_{p,\ell}=\sup_{\mathrm{supp}(\eta_p)}|\partial_\ell P|
\]
and \(K_p=\sup_{\mathrm{supp}(\eta_p)}\sqrt{M_r(x,x)}\).
Indeed \(|V|\le2\) using the centered price gauge and price oscillation at most one, and \(|\partial_\ell U|\le r/\sqrt{1-r^2}\) by conditional Gaussian Cauchy–Schwarz. Also \(|T_re(x)|\le \sqrt{M_r(x,x)}\|T_{\sqrt r}e\|_2\), by the Mehler semigroup. The integrated necessary lower bound is
\[
 .05\|c\|_2
   \le \|L\|_{\rm op}\!
    \left(\sum_{p,\ell}
      [A_{p,\ell}\|e\|_2+
       B_{p,\ell}(K_p\|T_{\sqrt r}e\|_2+|\beta|)]^2\right)^{1/2}.
                                                               \tag{R}
\]
Where \(e\) is a prescribed degree tail, the first term can instead use the norm of the projection of \(\operatorname{div}_\gamma(X V)\) onto that same tail. The absolute bounds here do not claim a useful small numerical constant for arbitrary candidates.

The price term in (R) shares the residual. Let \(\sigma\) be the least singular value of the actual centroid map on its two-dimensional range. The right side in TP1 vanishes for \(F\) by cyclic invariance. Polarize the two squared smoothed score norms to obtain, using Cauchy–Schwarz,
\[
 |\beta|\le
  \frac{2+(\sqrt{12}+\sqrt{11})\sqrt{2/3}\|c\|_2}{2\sqrt r\,\sigma}
       \|T_{\sqrt r}e\|_2.
\]
In each unit directional contraction, \(\|(w\cdot x)T_{\sqrt r}f\|_2\le1\) and the same holds for \(T_{\sqrt r}1_T\). Multiplication by \(w\cdot x\) on the retained polynomial \(T_{\sqrt r}P\) is bounded by \(\sqrt{12}+\sqrt{11}\) by the two raising and lowering terms. This proves the claimed price bound. Also
\(\sigma\ge (1+c_1)3/(4\sqrt\pi)-\|e\|_2\) by the exact simplex centroid matrix and Gaussian first-moment Cauchy–Schwarz. When \(\|e\|_2\le.1\) the displayed price bound is at most \(3.6\|T_{\sqrt r}e\|_2\) throughout the band. Thus (R) excludes actual candidates whose same-profile tail is smaller than the stated relative threshold. No implication that every actual contact falls in this neighborhood is asserted.

## Polynomial tests with only a smoothed residual

The preceding transfer can be strengthened in the norm \(\|T_{\sqrt r}e\|_2\), with no separate rough residual charge. Replace each compact vector test \(X_{p,\ell}\) by a polynomial vector test \(Y_{p,\ell}\) sufficiently close in \(L^2(\gamma)\). For the formal field \(F=1_T+P\), the distribution \(\sum_i(T_rF_i)\nabla F_i\) equals the smooth field \(R(c)=\sum_i(T_rF_i)\nabla P_i\) throughout the plane. Indeed the missing reference-interface term is the score contrast between the two simplex labels at the reference ray. Both \(1_T\) and its scalar Hermite blocks have the reflection symmetry that swaps those labels, so the contrast vanishes exactly on the whole reflection line. On the fixed formal class \(\|R(c)\|_2\le C\|c\|_2\) uniformly in the correlation band. Use boundedness of \(T_r1_T\) and the finite polynomial product norm for \(T_rP_i\nabla P_i\).

Therefore sufficiently close polynomial tests retain a uniform preconditioned lower bound greater than \(.04\|c\|_2\). Explicitly, it suffices to make the Euclidean collection of \(L^2\) errors at most \(.01/(\|L\|_{\rm op}C)\). Polynomial choice can be effective: project each \(X_{p,\ell}\) onto Hermite degrees through \(D\). Its coefficients \(\int\eta_p H_\alpha\,dz\) are exact polynomial moments of the translated disk. The projection error is at most \(\|\nabla X_{p,\ell}\|_2/\sqrt{D+1}\) by the Gaussian Dirichlet identity; the derivative norm has an explicit bound from \(\eta_p\), its derivatives and the infimum of \(\varphi\) on the support. This generic method may require high degree. It is not a claim that the test polynomials have already been optimized.

Write \(s=\sqrt r\), \(\mathsf D_Y=Y\cdot\nabla\), and \(\mathcal K_Y(F)=\sum_i\langle \mathsf D_Y F_i,T_rF_i\rangle\). With \(f=F+e\) one has the exact integrated identity
\[
  \mathcal K_Y(f)-\mathcal K_Y(F)
   =\sum_i\left\langle T_s e_i,\,
       T_s^{-1}\mathsf D_Y^*T_r f_i+T_s\mathsf D_Y F_i
                                      \right\rangle .
\]
The two operator compositions are bounded on Gaussian \(L^2\). For clarity, if \(Y\) has polynomial degree \(D\), their blocks connect only levels with \(|m-n|\le D+1\). Before the Gaussian multiplier, differentiation and polynomial multiplication cost at most \(C_Y(n+2D+2)^{(D+1)/2}\) in each block, with \(C_Y\) computed from the monomial coefficients, using \(\|\partial_j\Pi_n\|\le\sqrt n\) and the raising/lowering multiplication rule. The same bound with a sufficiently enlarged \(C_Y\) applies to \(\mathsf D_Y^*\) by transposition of the blocks. In the first composition the multiplier \(s^{2n-m}\), and in the second the multiplier \(s^m\), are both at most \(s^{n-D-1}\). The finite-band Schur sum gives, for example, an upper norm of
\[
  (2D+3) C_Y s^{-D-1}
      \sup_{n\ge0} s^n(n+2D+2)^{(D+1)/2}.
\]
The scalar supremum is bounded by the corresponding continuous optimization. Thus all expressions extend from finite polynomial sums to the distributional pairing, consistently with Gaussian cutoff exhaustion.

For an actual maximizing \(f\), the exact relation is
\(\mathcal K_Y(f)=\sum_i\beta_i\langle f_i,\mathsf D_Y^*1\rangle\).
The scalar absolute value of this pressure term is at most \(|\beta|\|\mathsf D_Y^*1\|_2\), since \(\|f\|_2=1\). Also
\(\|F\|_2\le1+\sqrt{2/3}\|c\|_2<1.02\).
In the price bound above one may replace the rough centroid correction \(\|e\|_2\) by \(\|T_s e\|_2/s\), because the centroid uses only degree one. Thus \(\|T_s e\|_2\le.09\) implies \(|\beta|\le3.6\|T_s e\|_2\) uniformly on the rate interval. Putting these estimates together gives the purely smoothed relative restriction
\[
 .04\|c\|_2
 \le \|L\|_{\rm op}\!
  \left(\sum_Y
    [\|T_s^{-1}\mathsf D_Y^* T_r\|_{\rm op}
       +1.02\|T_s\mathsf D_Y\|_{\rm op}
       +3.6\|\mathsf D_Y^*1\|_2]^2\right)^{1/2}\|T_s e\|_2 .
\]
The sum is over the retained polynomial tests. This uses exactly the residual norm that enters the noise-stability transfer and has no point derivatives of \(e\).

## Replay

From the repository root with the preexisting Arb-enabled Python environment:

    .venv/bin/python -B research/plurality-stability/check_three_cell_winner_gram_palette_stationarity.py

Keep the exact rational probe file three_cell_winner_gram_palette_probes.json alongside the checker. The rounded proposal of the matrix \(L\) is untrusted until directed replay. The integrated transfer inequality does not use a numerical radius claim.
