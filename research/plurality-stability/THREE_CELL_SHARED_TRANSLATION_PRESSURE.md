# Translation determines the pressure of an actual winner

Let \(f_i=1_{A_i}\) be the indicators of an actual balanced planar
maximizer at \(0<r<1\). Write \(U_i=T_rf_i\), and use centered
prices \(\beta\) for which \(U_i-\beta_i\) is the adjusted score.
Let \(B_A\) have rows \(m_i^{\mathsf T}\), where
\(m_i=\int x f_i\,d\gamma_2\). It maps the active plane
invertibly onto the centered label plane for an actual planar
maximizer by the full centroid rank theorem.
[Centroid rank and first variation](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-active-dimension-is-impossible)

## Exact common translation identity

For a common translation \(q\), the Gaussian mass derivative is
\(-B_Aq\) to first order. In the Gaussian pair integral for
\(S_r(A+q)\), change variables by subtracting \(q\) from both
endpoints. The difference density does not change and the midpoint
density is evaluated at \(M+q\), where \(M=(X+Y)/2\) has covariance
\(a^2I\), \(a^2=(1+r)/2\). Hence for a direction \(w\),
\[
 D_wS_r(A+q)\big|_{q=0}
 =-a^{-2}\mathbb E[(w\cdot M)1_{\{A(X)=A(Y)\}}]
 =-\frac{2}{1+r}\sum_i\langle (w\cdot x)f_i,U_i\rangle .
\]
The second equality uses exchangeability of the endpoints.
The stationary first variation is \(-2w^{\mathsf T}B_A^{\mathsf T}\beta\).
Thus the exact pressure vector satisfies
\[
 B_A^{\mathsf T}\beta
   =\frac{1}{1+r}\sum_i\langle x f_i,T_rf_i\rangle
   =\frac{1}{2\sqrt r}\int x\sum_i(T_{\sqrt r}f_i)^2\,d\gamma_2 .
                                                               \tag{TP1}
\]
The first calculation can also be made with compact translated
speeds and then exhausted. The Gaussian tails and the bounded
scores justify the differentiation and exhaustion. For the last
equality, use
\[
 T_s(xg)=s xT_sg+\frac{1-s^2}{s}\nabla T_sg
\]
at \(s=\sqrt r\) and apply Gaussian integration by parts to the
smoothed square. This commutation follows by integrating the
conditional Gaussian density by parts. The pressure identity
uses two active-dimensional translation equations with the same
score fields as the winner constraints.

## Signed score probes for the same assignment

Let \(t=1_T\) for a labeled centered simplex, \(e=f-t\), and
\(v=T_{\sqrt r}e\). For a centered label contrast \(d\), take
the unique \(w\) satisfying \(B_Aw=d\). Define the reference probe
\[
 P_i^w(y)=(w\cdot y)U_i^T(y)+\frac{1-r}{r}\,w\cdot\nabla U_i^T(y),
 \qquad U_i^T=T_rt_i .
\]
The simplex term in (TP1) vanishes by cyclic symmetry.
Expanding the first expression in (TP1), the linear terms in
\(e\) give \(P_i^w\) by the displayed commutation at \(s=r\).
The quadratic term is evaluated by the last expression in (TP1).
This yields
\[
 d\cdot\beta
 =\sum_i\langle e_i,P_i^w\rangle
  +R_w,\qquad
 R_w=\frac{1}{2\sqrt r}\int(w\cdot y)\sum_i v_i(y)^2\,d\gamma_2(y).
                                                               \tag{TP2}
\]
In particular, at observation \(x\) the adjusted contrast obeys
\[
 d\cdot(U(x)-\beta-U^T(x))
 =\sum_i\big\langle e_i,\ d_iM_r(x,\cdot)-P_i^w\big\rangle-R_w .
                                                               \tag{TP3}
\]
The kernel \(M_r\) is relative to Gaussian source measure.
In a transfer from reference label \(j\) to assigned label \(i\),
the coefficient is exactly
\[
  (d_i-d_j)M_r(x,y)
   -(w\cdot y)(U_i^T(y)-U_j^T(y))
   -\frac{1-r}{r}\,w\cdot\nabla(U_i^T-U_j^T)(y).
\]
Thus one can price the signed source probe directly on the same
assignment used for the winner test. The changes from the reference
are signed, with all three ordinary balance equations retained.
There is no independent price slack in this formulation.
For \(d=e_i-e_j\), if \(w\) is a positive multiple of the \(ij\) reference
normal, the last two pressure terms for an \(ij\) transfer have
the same sign as the first score term before subtraction.
Indeed \(U_i^T-U_j^T\) has the sign of the normal coordinate and
is nondecreasing in that coordinate. For the actual \(w\) one
retains its certified range from the centroid head.

The reference gradient is available from the line integrals
\[
 \nabla U_i^T(y)=\frac{r}{\sqrt{1-r^2}}
   \sum_{j\ne i} n_{ij}
     \phi\!\left(\frac{r\,n_{ij}\cdot y}{\sqrt{1-r^2}}\right)
     \Phi\!\left(\frac{r\,u_{ij}\cdot y}{\sqrt{1-r^2}}\right),
\]
where \(n_{ij}\) points into \(T_i\) and \(u_{ij}\) is the
outgoing common reference ray. This follows by smoothing the
distributional gradient of the wedge indicator.

## A relative error budget

Put \(Q=\sum_i\|v_i\|_2^2\). Since \(\sum_i e_i^2\le2\) pointwise,
Jensen gives \(\sum_i v_i^2\le2\) pointwise. If \(Q>0\), the
probability density \(\sum_i v_i^2/Q\) relative to \(\gamma_2\)
is bounded by \(2/Q\). For any unit direction and \(z>0\),
its mean in that direction is at most
\(\log(2/Q)/z+z/2\), by the Gaussian moment-generating
function and Jensen. Optimize \(z\) and apply the same bound to
the negative direction. Consequently
\[
           |R_w|\le\frac{|w|}{2\sqrt r}\,Q\sqrt{2\log(2/Q)} .
                                                               \tag{TP4}
\]
At \(Q=0\) the remainder is zero. At an exact simplex contact
the transfer identity gives \(Q=2L_r\), where \(L_r\) is the
nonnegative simplex score regret. Thus the remainder can be
budgeted by the same variable as the signed stability comparison.
The quadratic logarithmic bound holds without a chart and without
any stationarity assumption on the reference-to-candidate transfer.
It does not bound the signed linear pressure probe independently
of the assignment.

For example, if entry is obtained from a consecutive three-arc
trace \(B_c\) at \(c\in[.93,\sqrt2]\) on \([.90,.91]\), then
\[
                        Q\le2400\mathcal A_b .                \tag{TP5}
\]
One uses precisely the argument of (DC9) with this \(c\).
The inner coefficient in its quotient is at most
\(\exp(c^2)/(4h^2)\), \(h^2=1-r^2\). The outer integral
of the critical reciprocal-gradient measure against \(t^{-4}\)
is less than \(43\): the stated sum over squares in (DC9)
is decreasing in its cutoff, and at cutoff \(.93\) and
shift \(.62\) its bound is
\[
 2.8(2\pi)\left[\frac{(.93+.62)^2}{2(.93)^4}
               +\frac1{2(.93)^2}+\frac{.62}{3(.93)^3}\right]<43 .
\]
It follows from (IB1) that \(Q_r(A-B_c)\le1900\mathcal A_b\).
Balancing the consecutive arc widths gives a centered labeled
regular tripod with \(d(B_c,T)\le d(A,B_c)\).
By (DC1),
\(d(A,B_c)^2\le(.93)^{-4}\mathcal A_b/.90<1.49\mathcal A_b\).
The integrated angular kernel in (DC2) has
\(\sup k_r=k_r(1)<8\) on this band. If \(d_1=d(B_c,T)\),
each angular indicator change has \(L^1\) norm at most \(d_1\)
and their sum is \(2d_1\). Thus
\(Q_r(B_c-T)\le16d_1^2\). The triangle inequality in the norm
\(\|T_{\sqrt r}(\cdot)\|_2\) proves (TP5) since
\((\sqrt{1900}+\sqrt{16\cdot1.49})^2<2400\).
For any aligned label distance \(D=d(A,T)\), the bound
\(\|B_A-B_T\|_{\rm op}\le\sqrt{2D}\) follows by testing a
unit vector in each centroid pairing and summing the three
squared bounds. Since the simplex singular value exceeds
\(.42\), we have \(|w|\le |d|/(.42-\sqrt{2D})\) whenever
the denominator is positive. For example, on the dilation cap
\(1/40000000\) with the DC7 trace, \(D<.0004\) and \(Q\le6\cdot10^{-5}\).
For \(d=e_i-e_j\), this gives \(|w|<3.62\), and (TP4)
bounds the quadratic remainder by \(.00053\).
The trace hypothesis of (TP5) is part of this error estimate.
[Conical trace and weighted radial telescoping](THREE_CELL_DILATION_CONICAL_ENTRY.md)

## A finite shared Hermite row

Write \(f_{i,n}=\Pi_n f_i\) and \(A_n=\sum_i\|f_{i,n}\|_2^2\).
Hermite raising and lowering in the first expression of (TP1)
give the equivalent exact form
\[
 B_A^{\mathsf T}\beta
   =\sum_{n\ge0}r^n\sum_i\langle f_{i,n},\nabla f_{i,n+1}\rangle .
                                                               \tag{TP6}
\]
Each degree pair occurs with the factors \(r^n\) and \(r^{n+1}\)
before division by \(1+r\). A tail starting at \(n=N\) has
directional bound
\[
 \left|\sum_{n\ge N}r^n
            \sum_i\langle f_{i,n},\partial_wf_{i,n+1}\rangle\right|
 \le\frac{|w|}{\sqrt r}
     \left(\sum_{n\ge N}r^n A_n\right)^{1/2}
     \left(\sum_{n\ge N+1}nr^n A_n\right)^{1/2}.                 \tag{TP7}
\]
Use \(\|\partial_w f_{n+1}\|\le |w|\sqrt{n+1}\|f_{n+1}\|\)
and Cauchy–Schwarz. This tail shares the contact value and
slope budgets already available in the Hermite model. The head
entries are linear in the shared lifted Gram entries of adjacent
degrees. For signed spatial probes use (TP3) at fixed \(w\), or
enclose the dependence of \(w\) on the contracted centroid box.
Equivalently keep \(\beta\) and impose the two common translation
equations (TP6), using the same centroid and head variables. Either
form ties the price to the actual candidate.
