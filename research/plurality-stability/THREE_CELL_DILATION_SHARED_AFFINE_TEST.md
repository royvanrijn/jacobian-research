# Shared signed axial constraints for the dilation volume probe

Let \(f_i=1_{A_i}\) be an actual ordinary balanced planar maximizer at \(r\). Write \(f_n=\Pi_n f\), \(a_n=\|f_n\|_2^2\), and use the same sum over labels in all scalar products. Let \(\mathsf D_X=X\cdot\nabla\) for an affine vector field and let \(\mathcal A_{X,Y}=\int a(X\cdot N)(Y\cdot N)\,d\nu\) be the polarized volume probe. The identities of Gaussian integration by parts and the stationary outward normal relation give
\[
  \mathcal A_{X,Y}=\langle\mathsf D_X f,\mathsf D_Y T_rf\rangle,\qquad
  \mathcal B_{X,Y}=\langle\mathsf D_X f,T_r\mathsf D_Y f\rangle.
\]
The latter is the tagged surface interaction. Both forms are symmetric for actual stationary assignments. The surface and volume expressions agree by the same cutoff and convergence argument as G24. Equivalently, the finite Gaussian Hermite sums converge absolutely: derivatives of affine fields shift Hermite degree by at most two and increase weighted coefficient norms by at most a polynomial in the degree, while \(r<1\). Signs between the distributional individual label derivatives and the oriented speed cancel in the products.

## Exact dilation and shared maximality signs

For \(b(x)=x\), let
\[
 C_n=\langle f_n,\Delta f_{n+2}\rangle,\qquad
 D_n=\|\Delta f_{n+2}\|_2^2.
\]
The Ornstein–Uhlenbeck equation on the \(n\)-th degree is \(x\cdot\nabla f_n=n f_n+\Delta f_n\). Thus the absolute spectral weights and the DC6 probe are connected by
\[
 \mathcal A_b=\sum_{n\ge0}r^n[n^2a_n+n(1+r^2)C_n+r^2D_n],\qquad
 \mathcal B_b=\sum_{n\ge0}r^n[n^2a_n+2nC_n+D_n].
\]
The first extra-coordinate second variation on speed \(b\) has value \(\mathcal A_b-r\mathcal B_b\ge0\). The extra-coordinate lift has mean zero independently of the base interface, so no mass correction is needed for it. It provides the exact necessary condition
\[
  \sum r^n[n^2a_n+n(1-r)C_n-rD_n]\ge0 .
\]
For the zero block, let \(v_X\) be the translation with the same first-order mass flux as \(X\). The centroid matrix has full rank for an actual maximizer. For \(X(x)=B x\), the equations for \(v_X\) are
\[
  m_i\cdot v_X=\int_{A_i}(x^{\mathsf T}B x-\operatorname{tr}B)\,d\gamma ,
\quad m_i=\int_{A_i}x\,d\gamma .
\]
Then \(\mathcal A_{X-v_X}-\mathcal B_{X-v_X}\ge0\). The mixed kernel term is \(\mathcal B_{X,v}=\mathcal A_{X,v}/r\) for a translation field \(v\), since \(\partial_v T_r=rT_r\partial_v\). Expanding the quadratic gives the exact necessary sign
\[
 \mathcal A_X-\mathcal B_X+\frac{1-r}{r}(2\mathcal A_{X,v_X}-\mathcal A_{v_X})\ge0.
\]
Each mixed entry uses the same weighted Hermite blocks:
\[
 \mathcal A_{X,v}
 =r\sum_{n\ge0}r^n\langle \Pi_n \mathsf D_X f,\partial_v f_{n+1}\rangle.
\]

## All affine Gram entries on one Hermite profile

Let \(v=T_{\sqrt r}f\). With \(a_i=\partial_i\) and
\(a_j^\dagger=x_j-\partial_j\), write
\[
 P_B=\sum_{i,j}B_{ij}a_j^\dagger a_i,\qquad
 \Delta_B=\sum_{i,j}B_{ij}a_j a_i .
\]
For \(X(x)=Bx+d\), set
\[
 B_X=P_B+r^{-1}\Delta_B+r^{-1/2}\partial_d,\qquad
 C_X=P_B+r\Delta_B+r^{1/2}\partial_d.
\]
Gaussian Hermite conjugation in the first pairing and factorization
in the second give
\[
 {\cal A}_{X,Y}=\langle B_Xv,C_Yv\rangle,\qquad
 {\cal B}_{X,Y}=\langle B_Xv,B_Yv\rangle.                 \tag{AH1}
\]
Indeed \(T_{\sqrt r}\mathsf D_X f=B_Xv\) and
\(\mathsf D_YT_rf=T_{\sqrt r}C_Yv\). The identity for \({\cal A}\)
holds for the distributional pairing by Gaussian exhaustion.
The bounds on the degree-\(n\) operator norms of \(P_B,\Delta_B\)
and \(\partial_d\) are respectively \(n\|B\|_F\),
\(\sqrt{n(n-1)}\|B\|_F\) and \(\sqrt n|d|\). They follow by
applying the matrix on each of the \(n\) symmetric tensor factors
or contracting against one or two of them. These bounds justify
the convergent Hermite calculations at each \(0<r<1\).

By the symmetry of \({\cal A}\), for all matrices \(B,E\)
and translations \(d\) one has
\[
 \langle P_Bv,\Delta_Ev\rangle=\langle P_Ev,\Delta_Bv\rangle,
                                                               \tag{AH2}
\]
\[
 \langle\partial_d v,(P_B-\Delta_B)v\rangle=0.                  \tag{AH3}
\]
For the quarter-turn \(J\), one has \(\Delta_J=0\) and thus
\[
 \langle P_Jv,\Delta_Bv\rangle=0.                              \tag{AH4}
\]
The two full forms imposed jointly are
\({\cal A}-r{\cal B}\succeq0\) on all affine vector fields, and
\({\cal A}-{\cal B}\succeq0\) on the subspace with zero first-order
volume flux. The first uses a linear independent Gaussian
coordinate, and the second uses the ordinary balanced variation.
See (G1), (G2), (G17) and (G24) in the
[maximizer variation identities](THREE_CELL_GLOBAL_OBSTRUCTIONS.md).

## Joint signed axial trace

Use the four affine fields \(X_{ij}=x_j e_i,\ i,j\in\{1,2\}\) simultaneously. With creation and annihilation operators \(a_i^\dagger=x_i-\partial_i\) and \(a_i=\partial_i\), the degree-\(n\) block of \(\mathsf D_{X_{ij}}f\) is
\[
 P_{ij}f_n+L_{ij}f_{n+2},\qquad P_{ij}=a_j^\dagger a_i,\quad L_{ij}=a_j a_i .
\]
The corresponding block after smoothing multiplies these two terms by \(r^n\) and \(r^{n+2}\), respectively. Hence
\[
 \mathcal A_X-\mathcal B_X=-(1-r^2)\sum_{n\ge0}r^n
    [\langle P_{ij} f_n,L_{ij}f_{n+2}\rangle+\|L_{ij}f_{n+2}\|^2].
\]
Summing over \(i,j\), number-operator identities give
\[
 \sum_{ij}\|a_j a_i f_{n+2}\|^2=(n+2)(n+1)a_{n+2},\qquad
 \sum_{ij}\langle a_j^\dagger a_i f_n,a_j a_i f_{n+2}\rangle
       =n\langle f_n,\Delta f_{n+2}\rangle .
\]
For the second identity first move \(a_j^\dagger\) by adjunction, then commute the derivatives and move \(a_i\) back to obtain the number operator on \(\Delta f_{n+2}\). For the first identity, summing over \(j\) gives the number operator \(n+1\) on every \(a_i f_{n+2}\) and summing over \(i\) gives \(n+2\).

Let
\[
 C=\sum_{n\ge0} nr^n C_n,\qquad
 R=\frac1{r(1+r)}
       \sum_{ij}(2\mathcal A_{X_{ij},v_{X_{ij}}}-\mathcal A_{v_{X_{ij}}}).
\]
The corrected zero-block signs now give the candidate restriction
\[
 C\le -S_r''(A)+R.
\]
This imposes a linear upper bound on the same adjacent-degree cross sum which appears in the DC6 volume probe, with the exact positive curvature tail. The translation correction \(R\) can be retained using the shared probes and the centroid and second moment flux equations. Giving it an independent a priori upper bound may discard the useful sign.

There is also a useful exact two-dimensional simplification. With \(J\) the quarter-turn and \(\mathcal A_{\rm rot}=\mathcal A_{Jx}\), \(Jx\cdot\nabla\) preserves the Hermite degrees and commutes with \(T_r\). In the complex circular creation basis, the degree-\(n\) eigenspace with angular integer \(m\) diagonalizes the angular generator and the Laplacian square. Their squared coefficients are \(m^2\) and \(n^2-m^2\), respectively. One can see this by writing the angular number difference \(m=j-k\), total degree \(n=j+k\), and the lowering operator \(2a_+a_-\), whose squared coefficient is \(4jk\). Thus
\[
 r^2\sum_{n\ge0}r^n D_n=\sum_{n\ge0}n^2r^n a_n-\mathcal A_{\rm rot}.
\]
It follows that, with \(M=\sum n^2r^n a_n\),
\[
 \mathcal A_b+\mathcal A_{\rm rot}=2M+(1+r^2)C
 \ \le\ 2r S'_r(A)-(1-r^2)S''_r(A)+(1+r^2)R .
\]
The value and one-sided slope constraints act on the same absolute Hermite weights, so the two inequalities above do not introduce independent arbitrary probe moments.

The scalar radial dilation signs, even combined with value, slope, balance and Parseval, do not suffice. At the formal coefficient level take \(a_n=W_n(T)\) for every degree and choose each \(f_n\) as a normalized combination of the two degree-\(n\) harmonic polynomials in the two centered label directions. Take both directions in degree one to give full centroid rank. Then \(\Delta f_n=0\) in all degrees, so the dilation mass correction is zero and \(\mathcal A_b=\mathcal B_b=M\), positive and much larger than the near-cone cap. Value and both slopes match the simplex exactly, and both radial signs pass. This construction is a fake coefficient profile, not an ordinary assignment. It explains the need for the other axial fields, for ordinary assignment constraints or for finite competitor tests.

## A finite product-free balanced competitor aligned with DC6

In an auxiliary independent scalar Gaussian coordinate \(y\) use the flow \(\Phi_h\) of
\[
 V(x,y)=(yx,2-|x|^2).
\]
Its Gaussian divergence vanishes. It is complete since \(d(|x|^2+y^2)/dh=4y\), giving at most linear norm growth. Consequently it preserves three-dimensional Gaussian measure, and \(f_i\circ\Phi_h\) is an exactly balanced ordinary partition for every \(h\). Dimension reduction permits such a competitor against a planar global maximizer. In radial coordinates \(t=|x|^2/2\) the equations are \(t'=2yt,\ y'=2(1-t)\), with constant \(t-\log t+y^2/2\) for \(t>0\). The angle is fixed. The same construction for an affine \(X(x)=B x+d\) uses \(V=(yX,\operatorname{div}_{\gamma_2}X)\), also Gaussian-preserving and complete since the squared norm derivative is \(2\operatorname{tr}(B)y\).

At a simplex tie, maximality gives \(\sum_{n=1}^N r^n\|\Pi_n(f\circ\Phi_h)\|^2\le S_r(T)-1/3\) for every \(N,h\). It is a convex quadratic constraint on the linear projected moments of \(f\) with probes \(x\mapsto \mathbb E_y[H_\alpha(\Phi_{-h}(x,y))]\). The infinitesimal test gives precisely the first extra-coordinate sign on \(b\); finite \(h\) yields valid tests without products of unknown masses or free stationarity slacks. The leading first-degree shift explicitly compares the radial mass imbalance and the signed third-degree centroid:
\[
 W_1(f\circ\Phi_h)=W_1(f)+h^2\sum_i
 \left[ \left(\int(2-|x|^2) f_i\,d\gamma\right)^2
    +m_i\cdot \int x(3-|x|^2) f_i\,d\gamma\right]+o(h^2).
\]
Indeed the derivatives of the pullback linear coordinate \(y\) start with \(2-|x|^2\), whereas the auxiliary mean of the second derivative of the \(x\) coordinates is \(x(3-|x|^2)\). The first derivative of the latter mean is zero, and \(h\mapsto \Phi_h\) is reversed by reflecting \(y\). All three moments have the stated cancellations for a cone, since the width integral is constant radially and the two-dimensional Gaussian radius satisfies \(\mathbb E R^3=3\mathbb E R\). The finite competitor can therefore probe the actual surviving signed radial-axial moment direction.

## Conditional norm constraints on the same scores

For an ordinary partition and \(u=T_q f\), let
\(b_\alpha=((1-q^2)/q^2)^{|\alpha|/2}(\partial^\alpha u)/\sqrt{\alpha!}\)
be a three-component column. At every \(x\) the vector \(b_\alpha(x)\)
is the coefficient of the normalized Hermite polynomial \(H_\alpha(Z)\)
in \(f(qx+\sqrt{1-q^2}\,Z)\). This follows by differentiating
the Gaussian density in the mean \(qx\). The conditional products
of distinct label indicators vanish. Parseval for this conditional
Gaussian therefore gives
\[
 \operatorname{diag}(u(x))=\sum_\alpha b_\alpha(x)b_\alpha(x)^{\mathsf T}.
                                                               \tag{AH5}
\]
In particular for each finite list of derivatives the partial
sum is bounded above in PSD order by \(\operatorname{diag}(u(x))\).
All derivative moments are linear in the original assignment.
The inequality can be imposed for a fixed label probe by a
rotated cone with the exact gradient or Hessian polynomials,
or integrated with any nonnegative spatial probe using the same
score fields. It is valid at \(q=r\) for the stationary scores
and at \(q=\sqrt r\) for (AH1). With an unweighted spatial integral
and only the sum over labels, it loses its extra geometry:
the term at derivative degree \(k\) becomes
\[
 \sum_{n\ge k}\binom nk (q^2)^{n-k}(1-q^2)^k W_n(f).
\]
Thus a purely scalar use of (AH5) does not improve the scalar
spectrum. Its local matrix form retains the label and spatial
dependence.

The affine restrictions alone cannot give the small DC7 cap,
even with exact balance, Parseval, and all scalar anchors. See
the [directed relaxed obstruction](THREE_CELL_RELAXED_DILATION_OBSTRUCTION.md).
The finite balanced-flow inequalities and the conditional norm
constraints are additional requirements on the actual candidate.
No complete exclusion of the large-energy branch follows here.
