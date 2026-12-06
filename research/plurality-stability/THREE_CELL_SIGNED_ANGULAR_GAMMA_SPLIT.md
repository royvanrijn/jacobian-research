# Signed finite-row angular forms at .920 and .950

The first two finite polar angular kernels admit a directed
decomposition with two positive directions each, including
the constant direction. The comparison retains an explicit
negative form on the remaining angular functions. It applies
at \(\rho=.920\) and \(.950\), with the polar order \(N=186\)
used in the signed D900 prices.

## The weighted operator and its finite Gram

Use \(d\nu(t)=e^{-t}\,dt\), \(d=1-r^2\), and \(m=1,2\).
For \(n=m+2j\le N\) let \(a_j=m/2+j\) and use the finite
polar coefficients and tilted densities
\[
 c_j=\frac{2d\,r^{m+2j}\Gamma(a_j+1)^2}
              {(m\pi)^2 j!(m+j)!},
 \qquad
 b_j(t)=\frac{e^{-r^2t/d}(t/d)^{a_j}}
               {d\,\Gamma(a_j+1)}.
\]
Write \(f_j=\sqrt{c_j}\,b_j\),
\(K=\sum_j f_j\otimes f_j\), \(D=K1\), and \(M=\int D\,d\nu\).
Set \(\mathcal H=L^2(D\,d\nu)\). The operator
\(A\) from the finite coefficient space to \(\mathcal H\)
has columns \(f_j/D\). Thus the angular form in
\(\mathcal H\) has operator \(AA^*\). The constant
direction is an eigenfunction of eigenvalue one.

Let \(A_\circ\) be \(A\) followed by the removal of its
weighted mean. If \(G=A^*A\) and \(w_j=\sqrt{c_j}\),
then \(G_\circ=A_\circ^*A_\circ=G-ww^{\mathsf T}/M\).
In the coordinate \(x=t/d\), put
\[
  P(x)=\sum_j \frac{c_j}{\Gamma(a_j+1)}x^j .
\]
The entries of \(G\) use the single sequence of integrals
\[
 G_{ij}
 = \frac{\sqrt{c_i c_j}}{\Gamma(a_i+1)\Gamma(a_j+1)}
   \int_0^\infty \frac{e^{-x}x^{m/2+i+j}}{P(x)}\,dx .
\]
This coordinate leaves no reciprocal factor of \(d\) in
the Gram.

## The signed split

The replay verifies
\[
   G_\circ\preceq T=\tau I+V\,\Gamma\,V^{\mathsf T}
\]
with two rational columns of \(V\) and a positive diagonal
\(2\times2\) matrix \(\Gamma\). It also verifies
\(B=V^{\mathsf T}G_\circ V\succ0\).
Let \(E=\mathrm{ran}(A_\circ V)\) in \(\mathcal H\), let
\(P_E\) be its orthogonal projection, and put
\[
 Z(u)=M^{-1/2}\int Du\,d\nu,\qquad
 u^\circ=u-M^{-1}\int Du\,d\nu,\qquad
 Y=V^{\mathsf T}A_\circ^*u.
\]
The inequality for \(T\) gives
\(A_\circ T^{-1}A_\circ^*\preceq I\).
By the finite-rank inverse identity,
\[
 I-\tau T^{-1}=V H V^{\mathsf T},\qquad
 H=(\tau\Gamma^{-1}+V^{\mathsf T}V)^{-1}.
\]
It follows that for each threshold \(\sigma>\tau\)
listed below,
\[
\begin{split}
 \langle u,Ku\rangle_\nu-\sigma\|u\|_{\mathcal H}^2
 &\le (1-\sigma) Z(u)^2
    +Y^{\mathsf T}\bigl(H-(\sigma-\tau)B^{-1}\bigr)Y\\
 &\hspace{12mm}-(\sigma-\tau)\|(I-P_E)u^\circ\|_{\mathcal H}^2 .
 \tag{SA1}
\end{split}
\]
The last step uses \(\|P_E u^\circ\|^2=Y^{\mathsf T}B^{-1}Y\).
The replay uses a directed upper \(B^+\succeq B\)
so that \((B^+)^{-1}\preceq B^{-1}\), followed by an
upper diagonal enclosure \(\operatorname{diag}(s_1,s_2)\)
of \(H-(\sigma-\tau)(B^+)^{-1}\).

| Rate | Harmonic | \(\sigma\) | \(s_1\) | \(s_2\) | \(\sigma-\tau\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| .920 | 1 | .70814 | .15551479 | -.00456842 | .11514 |
| .920 | 2 | .69613 | .15990132 | -.00465943 | .11613 |
| .950 | 1 | .81250 | .09692349 | -.01590217 | .12250 |
| .950 | 2 | .80549 | .09907728 | -.0187578 | .12849 |

The positive index is exactly two. Equation (SA1) gives a
strictly negative form on the subspace \(Z=Y_1=0\).
The constant is positive. For the centered test \(A_\circ v_1\),
its Rayleigh quotient for \(A_\circ A_\circ^*\) is at least
\(v_1^{\mathsf T}G_\circ v_1/\|v_1\|^2\) by Cauchy–Schwarz.
The replay bounds this quantity strictly above \(\sigma\).
The verified positive index also holds for the actual price
thresholds \(1-\alpha_m\). The replay recomputes their
finite-row centering correction and checks that the
centered Rayleigh quotient still strictly exceeds them.

## Consequence for the signed angular price

For the common residual of the
[.920 and .950 angular rank prices](THREE_CELL_ANGULAR_RADIAL_RANK_CAP.md),
use \(u=A_m-\psi_m\) for the centered sine field minus its
price template. The omitted polar contribution to
\(\langle u,(D_m-K_m)u\rangle\) is a positive variance.
After discarding it, the negative angular residual is bounded
by the signed finite-row form at threshold \(1-\alpha_m\),
minus \(\alpha_m Z(u)^2+\lambda_m X(u)^2\).
In (SA1) the mean coefficient at threshold \(1-\alpha_m\)
is exactly \(\alpha_m\). The two mean terms cancel there.
Since \(1-\alpha_m\ge\sigma\), the displayed centered negative
bounds still apply. The residual term \(-\lambda_m X(A_m-\psi_m)^2\)
also cancels the outside \(\lambda_m X(A_m)^2\) coefficient,
leaving an affine price and a constant from those two squares.

Thus the angular quadratic that remains in the outer optimization
has just the mean and the first gamma-row observation as positive
variables, and retains the second observation and the entire
unobserved complement as negative quadratics. On a finite
radial law the negative squared distance to \(E\) can be kept
by introducing auxiliary coordinates for a vector in \(E\)
and maximizing the joint concave negative squared error.
The pointwise angular cost can be evaluated before averaging
widths within a panel. For a panel law, substituting the
conditional mean for that cost would discard its conditional
variance.

## A concave roof for the same-label means

A separate consequence of the finite rows couples the two
positive mean terms. Let \(\mu_m=D_m\,d\nu/M_m\) for the
finite row of harmonic \(m\). The directed checker bounds
\(\|\mu_1-\mu_2\|_1\) by \(.177475\) at .920 and \(.142755\)
at .950. For one label of width \(p(t)\), put
\[
 U=\int\sin(\pi p)\,d\mu_1,\qquad
 W=\int\sin(2\pi p)\,d\mu_2,\qquad f(u)=2u\sqrt{1-u^2}.
\]
The pointwise identity for the absolute second sine and
concavity of \(f\) give
\[
 |W|\le f(U)+\|\mu_1-\mu_2\|_1 .
 \tag{SA2}
\]
This is a common-profile bound and does not require independent
choices for the two harmonics.

For \(a\ge0\), \(b>0\), arbitrary linear prices \(e_1,e_2\),
and a verified distance bound \(\eta\), (SA2) gives the upper
\[
 aU^2+bW^2+e_1U+e_2W
 \le aU^2+b(f(U)+\eta)^2+e_1U+|e_2|(f(U)+\eta).
 \tag{SA3}
\]
This roof is concave in \(U\) on any subinterval with
\(U^2\ge(a+4b)/(24b)\). Indeed the nonaffine terms are
\((a+4b)U^2-4bU^4\) and a nonnegative multiple of the
concave function \(f(U)\). Centering the sines changes only
the linear prices and constant in this calculation.
The estimate can therefore handle both squared means at once
on a head region satisfying that lower bound. Joint width
support can give tighter roofs.

## Directed quadrature

The positive coefficients of \(P\) imply
\(0\le P'/P\le r^2\) and \(0\le P''/P\le r^4\).
The reciprocal's second derivative has magnitude at most
\(2r^4/P\). At mesh size \(h=3/50\) its linear interpolant
on a panel has relative error at most
\(r^4 h^2 e^{r^2h}/4\). The replay integrates the interpolation
exactly using incomplete Gamma recurrences, hence gets
Loewner upper and lower bounds by multiplying the whole
Gram by the corresponding factors. For the omitted tail
\(x\ge240\) it uses \(P(x)\ge P(240)\) and bounds the
operator by the trace. The resulting trace upper is below
\(4\cdot10^{-27}\) in all four cases.

For the row distance use the nonnegative square-root
coordinate \(s=\sqrt x\). Each density is a positive polynomial
times \(e^{-s^2}\), including the factor \(2s\) in the
Jacobian. Interpolating the difference, integrating its
absolute value from endpoint absolute values, and adding
the second derivative bound gives the stated \(L^1\)
enclosures. The omitted Gamma masses bound the tail.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_signed_angular_gamma_split.py

The [exact replay packet](three_cell_signed_angular_gamma_split.json)
retains the two witness columns and the signed coefficients.
This comparison verifies the angular operators and the paired
roof. A joint negative price on the remaining head region is
still required for a complete ray cover.
