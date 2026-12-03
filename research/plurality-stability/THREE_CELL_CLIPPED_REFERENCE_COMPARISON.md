# Conditional exact aligned-arc comparison around a projected reference

The exact independently aligned-arc objective is strictly below the simplex value at \(r=3/4\) for the modal sector specified below. The comparison uses the distance to a reference clipped to the label simplex and leaves the Fourier objective exact up to a directed tail. The inequalities apply to any finite family of modes and any \(0<r<1\) for which the stated kernel norm is finite.

Let \(b=(1,1,1)/3\), \(d=1-r^2\), \(d\nu(t)=e^{-t}dt\), \(e_r(t,s)=d^{-1}\exp[-r^2(t+s)/d]\), and \(a=2r\sqrt{ts}/d\). Write \(B_a(x,y)=[G_a(x+y)-G_a(x-y)]/2\), with \(G_a''(u)=k_a(u)=\exp[a\cos(\pi u)]\) and \(G_a(0)=G_a'(0)=0\). The exact independently aligned-arc objective is
\[
  S_{\mathrm{arc}}(p)=\iint e_r(t,s)\sum_i B_a(p_i(t),p_i(s))\,d\nu(t)d\nu(s).
\]
Let \(H=L^2(W\,d\nu)\) for any positive radial weight \(W\). A common constant change in \(W\,d\nu\) is immaterial if carried through the formulas. The centered label plane is \(\mathbf1^\perp\). Suppose \(p-b=z\) has pointwise values in \(\Delta_3-b\), has \(\int z\,d\nu=0\), and satisfies
\[
  \langle z,\varphi_j\rangle_H=a_j,\qquad
  Y=\sum_j\varphi_j a_j,\qquad
  \|z-Y\|_H^2\le R^2.
\]
Use any finite family of orthonormal scalar modes orthogonal to \(1/W\), with \(1/W\in H\), and let \(a_j\) be centered label vectors. The one-mode case has \(a_1=Av\), \(|v|=1\), and \(R=A\eta\).

## Exact residual contraction in the moment slice

For arbitrary modal and balance prices \(\ell=\sum_j\varphi_j\sigma_j+\xi/W\), with centered \(\sigma_j,\xi\), put \(p_0=\Pi_{\Delta_3}(b+Y+\ell)\) pointwise. Then
\[
  \|p-p_0\|_H^2
  \le R^2+\|\ell\|_H^2-\|p_0-b-Y-\ell\|_H^2=:\tau^2 .
  \tag{C1}
\]
Indeed \(\langle z-Y,\ell\rangle_H=0\), and the projection inequality gives \(|p-(b+Y+\ell)|^2\ge |p-p_0|^2+|p_0-(b+Y+\ell)|^2\) at each radius. The right side in (C1) can be negative, in which case the slice is empty. The reference itself need not satisfy the affine moment constraints. A full label price vector is important: the projection of a scalar direction \(v\) to \(\Delta_3\) can leave the line spanned by \(v\), and it can violate the perpendicular label balance.

An arbitrary simplex-valued piecewise constant reference \(q\) also admits a direct support bound that avoids dividing interval enclosures by small radial weights. Write \(z_q=q-b\). Expanding the norm and taking pointwise support in the triangle gives
\[
 \|p-q\|_H^2
 \le R^2-\|Y\|_H^2+\|z_q\|_H^2-2\langle Y,\ell\rangle_H
   +2\int W\ \max_i\big[(Y+\ell-z_q)_i\big]\,d\nu .
 \tag{C2}
\]
Here \(Y+\ell-z_q\) is centered pointwise and \(\langle z,\ell\rangle_H=\langle Y,\ell\rangle_H\). If \(q=p_0\), the normal-cone inequality is saturated at \(p_0\) in the pointwise support, and (C2) becomes (C1).

## Exact upper Hessian and price subtraction

The second derivatives of \(B_a\) satisfy
\[
  \partial_{11}B_a(x,y)=\tfrac12(k_a(x+y)-k_a(x-y))\le0,\qquad
  0\le\partial_{12}B_a(x,y)=\tfrac12(k_a(x+y)+k_a(x-y))\le e^a
  \tag{C3}
\]
for \(x,y\in[0,1]\). The first inequality uses \(\cos(\pi(x-y))-\cos(\pi(x+y))=2\sin(\pi x)\sin(\pi y)\ge0\). Let \(C_r\) be the operator norm of the positive semidefinite kernel \(e_r e^a\) in \(H\), using the bilinear pairing \(\iint e_r e^a f(t)g(s)\,d\nu(t)d\nu(s)\). Integrating the Taylor formula along segments in the simplex and bounding the mixed term by \(C_r\||h|\|_H^2\) gives
\[
 S_{\mathrm{arc}}(p)
 \le S_{\mathrm{arc}}(q)+DS_{\mathrm{arc}}(q)[p-q]+C_r\|p-q\|_H^2.
 \tag{C4}
\]
The Hessian bound is \(2C_r\), which yields the coefficient \(C_r\) after integrating \(1-u\) in Taylor's formula. The trace of the rank-one expansion of \(e_r e^a\) is a valid, readily certified substitute for \(C_r\). In scaled coordinates \(y=\sqrt{t/d}\) and \(d\nu'=d\nu/d=2y e^{-d y^2}dy\), if the norm is \(L^2(W\,d\nu')\), that trace is exactly
\[
  2d\int_0^\infty \frac{y e^{-(1-r)^2y^2}}{W(y)}\,dy.
  \tag{C5}
\]
For a constant slabwise exterior row \(W=c\) on \(y\ge y_0\), its exterior contribution is \(d[c(1-r)^2]^{-1}e^{-(1-r)^2y_0^2}\). The same trace supplies a dominating bound for differentiating under the double integral along the segment, or the formula can first be applied on bounded windows and passed to the limit by the finite trace.

Let \(g_q\) be the \(H\)-gradient on the centered label plane. If \(\ell'\) is any linear combination of the orthogonal modal and balance probes, then
\[
   S_{\mathrm{arc}}(p)-S_{\mathrm{arc}}(b)
   \le S_{\mathrm{arc}}(q)-S_{\mathrm{arc}}(b)
     +\tau\|g_q-\ell'\|_H+\langle \ell',Y-z_q\rangle_H+C_r\tau^2,
  \tag{C6}
\]
using either (C1) or (C2) for \(\tau\), provided the slice is nonempty. The known price term is generally nonzero. Taking \(\ell'=0\) avoids the price term and the need to enclose a gradient projection.

For \(q\) piecewise constant, the retained Fourier terms of \(S_{\mathrm{arc}}(q)-S_{\mathrm{arc}}(b)\) are computed by integrating the scaled Gamma densities \(2y^{n+1}e^{-y^2}/\Gamma(1+n/2)\) on the panels. The omitted difference is bounded in absolute value by \((1+r)r^{N+1}\). The omitted derivative as an \(H\)-functional has norm at most
\[
 2\big((1+r)r^{N+1}C_r\big)^{1/2}.
 \tag{C7}
\]
To see this, differentiate the positive Fourier-feature squares and apply Cauchy–Schwarz across their positive weights. The first square sum is the omitted stability of \(q\) and is bounded by the stated tail. For the other sum use \(|d(\sin(\pi m q)/(\pi m))[h]|\le |h|\) and \(|d(q)[h]|\le|h|\). Summing those positive weights for all Fourier frequencies at each radial degree gives the power series of \(e^a\), so the second square sum is at most \(C_r\|h\|_H^2\). Discarding the pointwise nonpositive Taylor terms is unnecessary for (C6) but can strengthen its Hessian or feature estimates.

## Directed sector at three quarters

Use \(y=\sqrt{t/(1-r^2)}\) and \(dn=d\nu/(1-r^2)=2y e^{-(1-r^2)y^2}dy\). The Hilbert norm is \(L^2(W\,dn)\). Let \(Q(y)\) be the 96-coefficient row from the full-row comparison, with the initial first tilt gain \(12/25\) and all other gains zero. Use
\[
  W(y)=
  \begin{cases}
  yQ(y)e^{-r^2y^2}/4,&0\le y<10,\\
  11/25,&y\ge10.
  \end{cases}
\]
The same row and feature coefficients are used in the flat-row complementary estimate. Let \(q_j\), \(0\le j\le224\), be the 225 positive kernel feature coefficients, and use the exact dyadic trial direction \(u_j=m_j/2^{44}\) in the receipt. Put
\[
  P(y)=\sum_{j=0}^{224}u_j\sqrt{q_j}\,y^j,\qquad
  c_0=\frac{\int e^{-r^2y^2}P(y) W(y)^{-1}dn}{\int W(y)^{-1}dn}.
\]
Define \(\varphi=(e^{-r^2y^2}P-c_0)/(W\sqrt N)\), where \(N=\int (e^{-r^2y^2}P-c_0)^2 W^{-1}dn\). The directed checker verifies \(N>0\). This exact trial fixes the sign convention and gives \(\|\varphi\|_H=1\) and \(\int\varphi\,dn=0\). The spectral norm estimate motivates this mode but is unnecessary for the conditional comparison.
[Full-row coefficient convention](THREE_CELL_FULL_ROW_TILT_COMPARISON.md#centering-in-the-full-row-norm)
[Flat row and complementary spectrum](THREE_CELL_FLAT_ROW_SPECTRAL.md)

For a balanced radial profile, set \(A v=\langle p-b,\varphi\rangle_H\), \(A>0\), \(|v|=1\), and \(\eta=\|p-b-A\varphi v\|_H/A\). The replay proves
\[
  S_{\mathrm{arc}}(p)-S_{\mathrm{arc}}(b)<-\frac{462}{10^6}
\]
whenever
\[
 \frac{305}{2000}\le A\le\frac{311}{2000},\qquad
 \left|v-\frac{(1,-1,0)}{\sqrt2}\right|\le\frac3{500},\qquad
 \eta\le\frac9{25}.
\]
The triangle constraint holds at every radius and the balance constraint is with respect to the ordinary Gaussian radial measure. The statement includes the label permutations of the displayed sector. It excludes any actual balanced partition whose circular widths satisfy one of those conditions, because independent circular rearrangement upper bounds its stability. The comparison does not imply exclusion at every amplitude, every label direction, or other correlations.

For (C1), center the retained modal and balance prices at \(A=77/500\) and \(v_0=(1,-1,0)/\sqrt2\). On each radial interval a dyadic vector \(g\) supplies the lower bound
\[
 \operatorname{dist}(x,\Delta_3)^2\ \ge\ 2g\cdot x-2\max_i g_i-|g|^2
\]
by completing the square against every point of the simplex. Take \(x=b+Y+\ell\). Multiplying by the radial weight first removes the apparent division at \(y=0\). Use \(A\eta\) for the residual upper bound and enclose \(Av\) throughout the stated sector. On \([0,8]\) the checker bounds the distance from the exact projection \(p_0\) to a piecewise constant reference \(q\) by enumerating the seven nonempty simplex faces on each subinterval. This enumeration is of faces only. No approximation to the actual profile is assumed. The reference equals \(b\) for \(y\ge8\). The tail approximation error is bounded using \(|p_0-b|^2\le2\). The triangle inequality adds the two distance bounds \(\|p-p_0\|_H\) and \(\|p_0-q\|_H\).

The kernel in (C4) expands in the positive rank-one terms with features \(y^n e^{-r^2y^2}/W(y)\) and coefficients \(d(2r)^n/n!\). For the first 225 terms the replay verifies \(7I-G\succ0\) in the uncentered feature Gram matrix, with directed LDL pivot above \(4.23037\). Subtracting the enclosed finite trace from (C5) bounds the remaining positive operator norm by its trace, below \(0.011464\). Therefore \(C_r<1753/250\). The squared distance to \(q\) is less than \(0.001174091\). For (C6), use the raw centered gradient with \(\ell'=0\). The first 45 polar coefficients give an excess at \(q\) below \(-0.0187169489\). The full centered gradient including (C7) has norm less than \(0.292358\). All quadratures and error bounds in the replay use Arb. Floating-point calculations only propose the dyadic mode, reference values and support normals, which are supplied in the receipt.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_clipped_reference_comparison.py --verify
~~~

[Checker](check_three_cell_clipped_reference_comparison.py)
· [Directed receipt](three_cell_clipped_reference_comparison_verification.json.xz)

The exact aligned Hessian and the uniform small-profile comparison apply separately. The principal open step for this route is covering all remaining width profiles, using a directed residual constraint and one or more references on every retained modal sector.
[Exact aligned Hessian and small-profile comparison](THREE_CELL_EXACT_ALIGNED_HESSIAN.md)
