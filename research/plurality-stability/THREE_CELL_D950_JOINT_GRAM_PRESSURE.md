# A larger fixed-probe neighborhood from joint phase support

Use the degree-80 radial probe pair \(\varphi=(\varphi_1,\varphi_2)\)
in the wide comparison. For a balanced width profile \(p\) put
\(z=p-(1,1,1)/3\), \(B_{ji}=\int z_i\varphi_j\,d\nu\), and \(s=\|B\|_F\).
Throughout \([.88,.90]\), the aligned-arc excess satisfies
\[
 X_r(p)\le-s^2/15000\qquad (0<s\le1/200).
\]
At \(s=0\) the excess is strictly negative unless \(p=(1,1,1)/3\)
almost everywhere. Pointwise widths can lie anywhere in the label
simplex. The same reserve holds for \(0<s\le7/1000\)
throughout \([.89,.90]\) and for \(0<s\le1/100\) throughout \([.895,.90]\).

[Fixed radial directions](THREE_CELL_HIGH_ALIGNED_HERMITE.md)
· [Two-probe phase price](THREE_CELL_D950_MATRIX_PRESSURE.md)
· [Scaled phase transport](THREE_CELL_D950_WIDE_SMALL_PRESSURE.md)

## A tighter radial majorant

Let \(D_-\) be the directed lower sharp row at \(r=.88\), and put
\(E(z)=\int D_-|z|^2\,d\nu\). For the first 80 Laguerre modes of one
label at \(r=.90\), take the centered reciprocal-\(D_-\) Gram matrix
\(G\). Centering uses balance. For their moment vector \(x\),
\[
 x^\mathsf{T}G^{-1}x\le E(z).
\]
Indeed the left side is the squared norm of the orthogonal projection
of \(z\) onto the 80 representers in \(L^2(D_-\,d\nu)\). If \(V\)
contains the two fixed probe coefficients in this basis and
\(\Theta\) is the supplied symmetric penalty matrix, the directed test is
\[
 k G-G(I-V\Theta V^\mathsf{T})G\succ0 .
\]
This test still applies when \(I-V\Theta V^\mathsf{T}\) is
indefinite. It gives \(x^\mathsf{T}(I-V\Theta V^\mathsf{T})x\le
k E(z)\). Add the directed Laguerre tail and use monotonicity of the
radial Hermite squares. The resulting comparison throughout
\([.88,.90]\) is
\[
 Q_r(z)\le c E(z)+\operatorname{tr}(B^\mathsf{T}\Theta B)
 \qquad(c<.860001).
\]
This inequality uses the same fixed probes on the full band.

## The phase price

Use \(t=(1-r^2)u^2\), \(v=\min(u,1)\), and a two-coordinate step
function \(Z(u)\) in the angular variance price. Write
\(h_m(i)=a_m(p_i)-a_m(1/3)\) and \(d_m=\cos(m\pi/3)\), where
\(a_m(x)=\sin(m\pi x)/(m\pi)\).
For the \(n\)-th tilted Gamma law the step correction \(w_n\) satisfies
\(\int(1-w_n)^{-1}\,d\mu_n=1\). Hence Cauchy–Schwarz bounds the
variance of \(h_m-d_m B^\mathsf{T}Z\) below by its \(w_n\)-weighted
second moment. Expand this variance about \(d_m B^\mathsf{T}Z\).
Use the two moment-price identities and the ordinary balance
price to obtain the bound
\[
 X_r(p)\le\operatorname{tr}(B^\mathsf{T} Q B)
                  +\int \big(\langle B,L\rangle-C\big)\,d\nu .
\]
The column of \(L\) for label \(i\) is a linear combination of
\(z_i\) and \(h_m(i)\). The cost \(C\) is the exact diagonal loss
minus \(cD_-|z|^2\) plus the signed sum of \(|h_m|^2\). The constant
matrix \(Q\) consists of \(\Theta\), the symmetric moment price
with a minus sign, and the positive semidefinite step covariances
from the variance expansion. The tilt transport and directed
coefficient bounds follow the scaled phase comparison. The checker
retains phase degrees \(n\le56\) and \(m\le20\). It keeps every
harmonic in each retained diagonal degree.

## A pointwise bound on a common probe Gram matrix

Center the columns of \(L\) in the label plane, which leaves its
pairing with \(B\) unchanged. Choose the fixed symmetric invertible
matrix \(W\) in the checker. Put
\[
 \widehat L=WL,\qquad
 \widehat B=W^{-\mathsf{T}}B/s,\qquad
 G_0=\widehat B\widehat B^\mathsf{T},\qquad
 S=\widehat L\widehat L^\mathsf{T}.
\]
After dividing the integral by \(s^2\), use measure \(d\nu/v\)
and write its integrand as \(y\langle \widehat B,\widehat L\rangle-
(C/v)y^2\) with \(y=v/s\). Let \(s_{\max}\) be the claimed radius. Let \(C_0>0\) be a lower bound for
\(C/v\) and \(y_0\) a lower bound for \(v/s_{\max}\) on the radial
panel. If \(P>0\) bounds \(\|L\|_F\), set \(x=C_0 y_0/P\).
The positive part of the maximum over \(y\ge y_0\) is at most
\(\chi\langle\widehat B,\widehat L\rangle^2/(4C_0)\), with
\(\chi=1\) for \(x\le1/2\), \(\chi=4x(1-x)\) for \(1/2<x<1\),
and \(\chi=0\) for \(x\ge1\). This follows by maximizing a
scalar quadratic and using
\(|\langle \widehat B,\widehat L\rangle|\le\|L\|_F\).

The nuclear norm inequality in two probe dimensions gives
\[
 \langle \widehat B,\widehat L\rangle^2
       \le \operatorname{tr}(G_0 S)+2\sqrt{\det G_0\det S}.
\]
For example, write \(\widehat B=G_0^{1/2}U\) with
\(\|U\|\le1\) and square the sum of the two singular values
of \(G_0^{1/2}\widehat L\). This argument includes singular
\(G_0\). For \(k=\chi/(4C_0)\) it therefore suffices to find
a positive semidefinite \(N\) with
\[
 N-kS\succeq0,\qquad \det(N-kS)\ge k^2\det S .
\]
Indeed \(\operatorname{tr}(G_0(N-kS))\ge
2\sqrt{\det G_0\det(N-kS)}\). These inequalities apply
simultaneously to all possible \(G_0\).

On each radial panel let \(A\) be the rank-one positive semidefinite
matrix of the midpoint tangent in whitened probe coordinates, divided
by four times the lower tangent cost. Set \(N=A+\theta I\).
If \(a,b\) bound the diagonal entries of \(kS-A\) from above,
\(f\) bounds the absolute off-diagonal entry, and \(g\) bounds
\(k\sqrt{\det S}\), use
\[
 \theta=\frac{a+b+\sqrt{(a-b)^2+4f^2+4g^2}}2 .
\]
This is at least \(\max(a,b)\), and multiplication of its two
diagonal gaps gives the directed determinant inequality. Take
the maximum of this correction and zero over the widths.

For small widths, use the signed cubic expansion of the cost
and of the sine responses. If \(e=|z|\) and
\(z^{(2)}_i=z_i^2-e^2/3\), the centered cubic vector is
\((e^2/2)z\), while \(|z^{(2)}|=e^2/\sqrt6\).
The bounded residual in each response row has norm at most
\(e^4\sum_m |L_m|(m\pi)^3/48\), where \(L_m\) is the
corresponding harmonic multiplier. Both row Gram entries and
their determinant are then bounded from the row expansion
in \(z,z^{(2)}\) and the residual. With
\(\overline C\ge c_0e^2\) one can apply the same inequalities
to \(S/e^2\) and \(k=\chi/(4c_0)\).

For larger widths, perform sum-preserving dependent rounding to
the width lattice, with the original profile as the barycenter.
The upper second derivative of the exact cost bounds the scalar
rounding loss, while the componentwise sine second derivatives
bound the norm of the centered remainder in each row. At each
lattice vertex enclose the Gram entries of its response plus
this arbitrary bounded remainder. The centered Gram uses one
third of the sum of products of pairwise label differences.
Its determinant is the square of the oriented area of the
two centered response rows. That area is the alternating
product of two label differences divided by \(\sqrt3\).
A Gram bound for each rounded vertex and its permitted remainder
bounds the starting width, by averaging the linear response
and lower quadratic cost before taking the scalar supremum.

Integrate \(N\succeq0\) with the upper radial density
\(2d_{\max}u e^{-d_{\min}u^2}\), using \(d\nu/v\) as above.
The tail beyond \(u=8\) uses the polynomial pressure and
the explicit Gaussian diagonal tail bound. The 14 adjoining directed slabs cover all three ranges. The verifier
checks that the sum of the integrated matrices and
\(WQW^\mathsf{T}\) is less than \(-I/1000\) in positive
semidefinite order. Since \(\|W\|_F^2<15\), this proves
\(X_r(p)\le -s^2/15000\). For \(s=0\), use the radial
majorant and the strictly larger sharp diagonal cost.

[Directed checker](check_three_cell_d950_joint_gram_pressure.py)
· [Step shapes and prices](three_cell_d950_joint_gram_pressure.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d950_joint_gram_pressure.py
