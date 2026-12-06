# Weighted origin flux and an obstruction to independent balancing shifts

Let \(f=(1_{A_i})\) be an actual ordinary balanced planar three-cell maximizing partition at correlation \(r\in(0,1)\). Write \(U=T_rf\), \(b=(1,1,1)/3\), \(d=1-r^2\), and \(\kappa=r^2/d\). Use the orientation and the interface measures of the [global interface bounds](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md), with \(N_e\) pointing out of label \(i\) on edge \(e=(i,j)\), \(d_e=e_i-e_j\), and stationary prices \(U_i-U_j=\beta_i-\beta_j\) on that edge. The results below allow disconnected cells and arbitrary actual interface topology.

## The exact origin-volume flux

Set \(t(x)=|x|^2/2\) and define
\[
 W(x)=d^{-1}e^{-\kappa t(x)},\qquad h(t)=\frac{1-e^{-\kappa t}}{2t},
 \qquad X(x)=h(t(x))x .
\]
Use \(h(0)=\kappa/2\). The field is smooth and bounded with bounded derivatives for fixed \(r\). Since \(2(th)'=\kappa e^{-\kappa t}\), its Gaussian divergence is
\[
 \operatorname{div}_{\gamma}X=2(th)'-2th=W-1.
\]
Let \(b_e(x)=x\cdot N_e(x)\), let \(m=U(0)-b\), and let \(b_0=\int (2-|x|^2)f(x)\,d\gamma(x)\). Gauss–Green gives the exact vector equations
\[
 m=\sum_e d_e\int_{\Sigma_e}h(t)b_e\,d\nu_e,\qquad
 b_0=\sum_e d_e\int_{\Sigma_e}b_e\,d\nu_e .                 \tag{OF1}
\]
Indeed \(W\,d\gamma\) is \(N(0,dI_2)\). The cutoff terms vanish by the polynomial interface growth proved in the global interface bounds. The vector \(b_0\) is twice the first radial Laguerre moment, with \(L_1(t)=1-t\).

Let \(a_e>0\) be the normal score derivative in the convention of those bounds and let \(\mathcal A_b=\sum_e\int a_eb_e^2\,d\nu_e\) as in [DC1](THREE_CELL_DILATION_CONICAL_ENTRY.md). For each real \(c\), set
\[
 J(c)=\sum_e d_ed_e^{\mathsf T}\int_{\Sigma_e}\frac{(h(t)-c)^2}{a_e}\,d\nu_e,
 \qquad J=\sum_e d_ed_e^{\mathsf T}\int_{\Sigma_e}a_e^{-1}\,d\nu_e.
\]
Cauchy–Schwarz against a fixed centered label vector and (IB1) give
\[
 (m-cb_0)(m-cb_0)^{\mathsf T}
 \preceq \mathcal A_b J(c)
 \preceq \mathcal A_b \max\{c^2,(\kappa/2-c)^2\}J,
 \qquad rJ\prec I_{\mathbf1^\perp}.                     \tag{OF2}
\]
Here \(0<h\le\kappa/2\). In the [AP4 center pressure](THREE_CELL_AP4_CENTER_PRESSURE.md) notation \(B_r=\sqrt d\,m\). Choosing \(c=0,\kappa/4\) gives the scalar consequences
\[
 |B_r|^2\le\frac{r^3}{4d}\mathcal A_b,\qquad
 \left|B_r-\frac{r^2}{4\sqrt d}\,b_0\right|^2
       \le\frac{r^3}{16d}\mathcal A_b .                  \tag{OF3}
\]
Both are strict for \(\mathcal A_b>0\). A hypothetical nonsimplex maximizer on the band of (OP1) therefore requires
\[
 \mathcal A_b>\frac{4d}{r^3}c_r^2 E_{r_-}.
\]
It also requires the vector-shifted inequality in (OF3), so this restriction can retain the ordinary degree-two radial head. No upper estimate for \(\mathcal A_b/E_{r_-}\) is used.

## A signed identity for the same pressure and flux

Let \(P,Q\) be a standard \(r\)-correlated pair in the active plane, and let \(H=1_{\{f(P)=f(Q)\}}\). Stationarity gives
\[
 2\beta\cdot m=
 \mathbb E H\left[
 (1+r^2)\bigl(W(P)+W(Q)\bigr)-\frac2d
       +\frac r d\bigl(h(t(P))+h(t(Q))\bigr)P\cdot Q
 \right].                                               \tag{OF4}
\]
To see this, push the cells forward by the diffeomorphism \(x\mapsto x+\epsilon X(x)\) for small \(\epsilon\). The first derivative of stability is \(2\beta\cdot m\), since the normal contribution at each edge is its stationary score difference times its volume derivative. Pull the joint Gaussian density back to the original cells and differentiate. Its derivative divided by its density is the sum, over its endpoints \(x,y\), of
\[
 \operatorname{div}_\gamma X(x)+ X(x)\cdot\nabla_x\log M_r(x,y).
\]
Here \(\nabla_x\log M_r(x,y)=(ry-r^2x)/d\) and \(h(t)|x|^2=1-dW(x)\). Substitution gives (OF4). Smoothness of \(X\) and Gaussian domination on a neighborhood of \(\epsilon=0\) justify density differentiation without a smoothness assumption on the indicator functions. The coefficient in (OF4) is positive near \(P=Q=0\) and negative near \(P=-Q\) of large norm, so its sign does not follow from \(H\ge0\).

The weighted dilation speed \(h(t)b_e\) gives a finite vector-field probe for the same two second-variation blocks as the [shared affine test](THREE_CELL_DILATION_SHARED_AFFINE_TEST.md). For clarity, write \(g=h(t)b_e\) in the weighted interface space, \(F g=m\) for the volume flux map, \(L v=v\cdot N_e\) for a translation speed and \(C=FL\). In the notation \(\mathcal K\) of (IB7), \(C\) is invertible and \(\tau=L C^{-1}m\) is the balancing translation. The two exact necessary signs are
\[
 \|g\|_a^2-r\langle g,\mathcal Kg\rangle_a\ge0,\qquad
 \|g\|_a^2-\langle g,\mathcal Kg\rangle_a+
 \frac{1-r}{r}\bigl(2\langle g,\tau\rangle_a-\|\tau\|_a^2\bigr)\ge0. \tag{OF5}
\]
The first follows from (G1). In the second, \(g-\tau\) is balanced and \(\mathcal K\tau=\tau/r\), so direct expansion gives the formula. Gaussian cutoff and the boundedness of \(h\) justify the use of (G1), (IB3) and translation identities. These conditions can be imposed jointly with the ordinary dilation by polarization, using the same actual interface.

## Shared volume formulas for the weighted second variations

The weighted terms in (OF5) can be retained as explicit shared pair integrals, extending (DC6). For a smooth radial multiplier \(v(t)\) let \(X_v=v(t)x\),
\[
 D_v(x)=2(tv)'-2tv,\qquad
 L_x=\frac{r x\cdot y-r^2|x|^2}{d},\qquad
 M_v(x,y)=D_v(x)+v(t(x))L_x .
\]
Use \(t=t(x)\) for unmarked arguments in an integrand and \(s=t(y)\). Let \(\mathcal A_{v,w}=\sum_e\int a_ev(t)w(t)b_e^2\,d\nu_e\) and \(\mathcal B_{v,w}=\langle v b,\mathcal K(w b)\rangle_a\), where \(b\) in the weighted space denotes the dilation speed. For \(v,w\) in the span of \(1,h\), direct integration by parts gives
\[
 \begin{aligned}
 \mathcal A_{v,w}
 &=\mathbb E H\Big[
       \kappa v(t)w(t)|P|^2
       -\big(M_v(P,Q)w(t)+2t v(t)w'(t)+v(t)w(t)\big)L_P\Big],\\
 \mathcal B_{v,w}
 &=\mathbb E H\Big[
      M_v(P,Q)M_w(Q,P)+(r/d)v(t)w(s)\,P\cdot Q\Big].
 \end{aligned}                                                    \tag{OF6}
\]
On the first line the unmarked radial argument is \(t=t(P)\), and on the second \(s=t(Q)\). In the first line the stationary normal relation identifies the surface term with \(\langle X_v\cdot\nabla f,X_w\cdot\nabla T_rf\rangle\). Integrate the distributional derivative in the first factor against the conditional kernel. The coefficient from its weighted adjoint is \(M_v(P,Q)\); differentiating \(w(t)L_P\) adds \(2t v(t)w'(t)L_P+v(t)w(t)(L_P-\kappa |P|^2)\). The second line integrates the two distributional derivatives, one at each endpoint. The adjoints give the product of the two \(M\) terms, and the mixed spatial derivative of \(\log M_r\) gives \((r/d)v(t)w(s)P\cdot Q\). Polynomial growth, boundedness of \(h,h'\) and Gaussian cutoffs justify the integrations. In particular \(v=w=1\) on the first line gives the unsymmetrized (DC6) kernel exactly.

If \(m_v=F(v b)\), the two by two matrix \((\mathcal B_{v,w}-m_v\cdot m_w)_{v,w\in\{1,h\}}\) is positive semidefinite by the constant mode projection in (IB1). The extra-coordinate block \((\mathcal A_{v,w}-r\mathcal B_{v,w})_{v,w\in\{1,h\}}\) is positive semidefinite by (G1). In particular \(\mathcal A_{h,h}\ge r|m|^2\). Thus the signed bound uses exactly the same joint assignment as the ordinary dilation-energy and contact-value tests, rather than a free independent adjustment of the measured origin pressure.

## Independent noisy shifts lose stability even with affine rebalancing

This statement applies to any fixed positive correlation \(r\) and any ordinary maximizing partition of prescribed masses with full centroid rank in its active space. Consider a finite-dimensional auxiliary standard Gaussian coordinate \(Z\), independent of the base input, and a vector \(S(Z)\) in the active plane with mean zero, covariance \(\Sigma\), and finite third absolute moment. For deterministic invertible matrices \(L_q\to I\), shifts \(\xi_q\to0\), and real \(q\to0\), define the ordinary competitor on the enlarged space
\[
 g_q(x,z)=f(L_qx+\xi_q+qS(z)).
\]
Suppose these competitors have the prescribed masses, or are repaired by relabelling a set of Gaussian mass \(o(q^2)\). If \(S\) has any nonzero higher Hermite coefficient, there is some \(c>0\) such that every sufficiently small nonzero \(q\) gives
\[
                 S_r(g_q)\le S_r(f)-c q^2                  \tag{OF7}
\]
also after the specified repair. If \(S\) is linear, the affine Gaussian construction has no stability gain after exact balancing under its own affine parameters. This covers independent balanced sign choices and arbitrary near-identity common affine recentering. It does not impose a restriction on endpoint selectors depending jointly on the base and auxiliary input.

Write \(\Lambda=\mathbb E[S(Z)S(Z')^{\mathsf T}]\) for a standard \(r\)-correlated auxiliary pair. It is symmetric and \(0\preceq\Lambda\preceq r\Sigma\). Indeed for every \(v\) the quadratic forms expand as \(\sum_{n\ge1}r^n\|\Pi_n(v\cdot S)\|_2^2\) and \(\sum_{n\ge1}\|\Pi_n(v\cdot S)\|_2^2\), respectively. Thus \(D=r\Sigma-\Lambda\) is positive semidefinite, and \(D=0\) exactly when \(S\) is linear. This is the rigid correlation case of the Hermite argument in [Nourdin, Peccati and Yang, Theorem 2.3 and Appendix](https://doi.org/10.1214/19-ECP241).

Replace \((S(Z),S(Z'))\) by an independent jointly Gaussian pair with the same mean and covariance. The resulting two transformed base points each have covariance \(V_q=L_qL_q^{\mathsf T}+q^2\Sigma\). After standardizing by \(V_q^{-1/2}\) and centering, their cross covariance is exactly
\[
 R_q=rI-q^2 V_q^{-1/2}D V_q^{-1/2},\qquad 0\preceq R_q\preceq rI.
\]
The Gaussian companion is therefore \(f_q(x)=f(V_q^{1/2}x+\xi_q)\), evaluated at anisotropic correlation \(R_q\). The law of the two transformed inputs and that of the companion differ in total variation by \(O(|q|^3)\). In fact condition on the selector pair and Taylor-expand the joint smooth Gaussian density from the base pair to degree two in its translation. The constant, linear and quadratic averages match. The \(L^1\) norm of the third translation derivative is uniformly bounded per unit translation direction because \(L_q\to I\) and \(r<1\). Translation invariance of \(L^1\) gives the requisite \(O(|q|^3)\) bound after averaging the finite third absolute moments. If the selector pair is centrally symmetric with finite fourth absolute moment, the same argument through degree three gives \(O(q^4)\). A scalar balanced sign has centrally symmetric pair law: each marginal is balanced, which forces the two matching sign-pair probabilities to agree and the two differing probabilities to agree.

If \(C(f_q)\) denotes the matrix of first Hermite moments, diagonalize \(R_q\) by a common rotation of the two base variables. In the corresponding Hermite basis the eigenvalues are products of the nonnegative coordinate correlations, each bounded by \(r\). Keeping just the change of degree one therefore gives
\[
 S_r(f_q)-S_{R_q}(f_q)
 \ge q^2\operatorname{tr}\!
       \bigl[V_q^{-1/2}D V_q^{-1/2}C(f_q)^{\mathsf T}C(f_q)\bigr].
                                                               \tag{OF8}
\]
The matrices \(C(f_q)\) tend to \(C(f)\). One justification is density of smooth functions in Gaussian \(L^1\), together with truncation to bounded domains and the change-of-variables estimate there for affine maps tending to the identity. Then boundedness of indicators and Gaussian tail integrability also give convergence of the moments. Hence the coefficient of \(q^2\) on the right of (OF8) has a strictly positive limit if \(D\ne0\) and \(C(f)\) has full rank.

The Gaussian companion has volume errors \(o(q^2)\) because the selector construction was balanced to this accuracy and the pair total variation bounds the marginal error. Relabelling the total positive volume surplus uses \(o(q^2)\) mass and changes stability by at most twice that mass. Thus maximality at the prescribed masses gives \(S_r(f_q)\le S_r(f)+o(q^2)\). Combine this fact, (OF8), and pair total variation to prove (OF7). If \(S\) is linear, the actual companion law is jointly Gaussian, \(R_q=rI\) exactly, and an exactly balanced construction is directly covered by maximality. For the normalized univariate construction \(L_q=\sqrt{1-q^2}\) in the shifted direction and \(\xi_q=0\), a linear selector just rotates into a larger Gaussian space.

For a scalar balanced sign, the covariance loss has the explicit lower bound \(r-\Lambda\ge r(1-r)(1-2/\pi)\). Indeed the degree-one energy of any sign of balanced Gaussian measure is at most \(2/\pi\): in each unit direction the first moment is maximized by assigning the positive sign to a halfspace, by the one-dimensional threshold comparison. The remaining energy is at eigenvalues at most \(r^2\). With the variance-normalized one-coordinate construction its marginal is standard Gaussian up to \(O(q^4)\), so a repair of only this order is sufficient. A single sign shared identically at the two observations would instead have \(\Lambda=1\). The inequality \(\Lambda\le r\) rules out that joint law for independent Gaussian auxiliary inputs at rate \(r\).

## Exact obstruction at finite amplitude

The exactly balanced independent affine construction cannot tie even at finite amplitude unless the selector is affine. Here \(L\) may be any invertible constant matrix and \(q\ne0\). No moment bound on a measurable \(S\) finite almost everywhere is needed for this statement.

Let the base maximize at the prescribed three positive masses, and suppose \(g(x,z)=f(Lx+\xi+qS(z))\) has those masses and ties. Then \(g\) is also a maximizer, so the [dimension-reduction theorem](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-active-dimension-is-impossible) gives a translation invariance subspace \(H\) of dimension at least \(\dim z\). The base \(f\) has no nonzero a.e. translation period: such a period would be another balancing translation, which [TD3](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md) excludes. For every fixed \((v,w)\in H\), Fubini, substitution using invertibility of \(L\), and absence of periods now yield
\[
 Lv+q\bigl(S(z+w)-S(z)\bigr)=0\quad\text{for almost every }z.
\]
Indeed the difference in the two arguments of \(f\) must be a period for almost every \(z\). The projection of \(H\) onto the auxiliary space is injective by setting \(w=0\) in this equation, hence is onto by dimension. Write \(v=Aw\) for the corresponding linear mapping. The measurable vector \(S(z)+LAz/q\) is invariant a.e. under every fixed translation \(w\). It is constant a.e. by Fubini applied jointly in \((z,w)\), followed by the change of variables from \((z,w)\) to \((z,z+w)\). Thus \(S\) is affine a.e. This finite obstruction needs exact masses. The perturbative estimate (OF7) supplies a loss rate and survives the indicated relabelling repairs.

## Remaining requirement

An upper bound for the actual origin imbalance below (OP1) would still need a quantitative link from geometry or actual maximality to the signed moments in (OF4) or the weighted norm in (OF5). The independent auxiliary comparison above rules out using that class of balanced affine shifts to supply the link. None of these implications extends the unrestricted correlation interval.
