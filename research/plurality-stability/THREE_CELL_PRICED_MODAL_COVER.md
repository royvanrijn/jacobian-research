# An all-direction modal comparison at three quarters

Let \(p(y)\in\Delta_3\) be any balanced radial profile, let \(b=\mathbf1/3\), and use the exact weight \(W\), scaled measure \(dn\), and first trial \(\varphi\) of the clipped-reference comparison at \(r=3/4\). Set
\[
  a=\langle p-b,\varphi\rangle_{L^2(W\,dn)},\qquad A=|a|.
\]
If
\[
 \frac1{10}\le A\le\frac{21}{100},\qquad
 \|p-b-a\varphi\|_{L^2(W\,dn)}\le \frac9{25}A,
 \tag{PM1}
\]
then the exact independently aligned-arc stability of \(p\) is below that of the three-sector simplex by more than \(10^{-5}\). This holds for every direction of the vector \(a\) in \(\mathbf1^\perp\). Independent rearrangement gives the same strict comparison for every actual balanced partition whose circular widths satisfy (PM1). The bound on the residual in (PM1) is a hypothesis.
[Exact row and trial convention](THREE_CELL_CLIPPED_REFERENCE_COMPARISON.md#directed-sector-at-three-quarters)

## A priced upper bound in the modal vector

Write \(H=L^2(W\,dn)\), \(z=p-b\), and \(S=S_{\mathrm{arc}}\). For a simplex-valued reference \(q\), set \(x=q-b\). Let \(G_q\) denote the \(H\)-gradient on the centered label plane. Use any \(C\) that bounds the mixed-kernel norm in (C4) of the clipped-reference comparison and choose \(\epsilon>0\). Put \(\lambda=C+\epsilon\). The upper Taylor estimate gives
\[
 S(p)-\lambda\|z\|_H^2
 \le S(q)-\lambda\|x\|_H^2
       +\langle G_q-2\lambda x,z-x\rangle_H
       -\epsilon\|z-x\|_H^2 .
 \tag{PM2}
\]
Thus the penalized objective admits a strongly concave upper tangent at any reference. The reference does not have to satisfy balance or the modal constraints.

Write \(G_{q,N}\) and \(S_N(q)\) for the derivatives and values from the first \(N+1\) nonnegative polar orders. Set
\[
 \tau_N=(1+r)r^{N+1},\qquad
 E_N(q)=\tau_N+2\sqrt{\tau_N C}\left(A_{\max}\sqrt{1+\eta^2}+\|x\|_H\right).
\]
Here \(A_{\max}\) and \(\eta\) are the upper limits of the chosen domain. The objective and derivative tail bounds (C7) imply that replacing \(S(q)-S(b)\) and \(G_q\) in (PM2) costs at most \(E_N(q)\). Ordinary balance and the exact mode moment yield
\[
  \langle \varphi\pi+\xi/W,z\rangle_H=\pi\cdot a
\]
for centered label prices \(\pi,\xi\). Orthogonal projection gives
\(\|z\|_H^2\le(1+\eta^2)|a|^2\). Subtract the prices from the derivative, and take a pointwise upper bound for the remaining support over the mass triangle. This gives
\[
 \boxed{
 S(p)-S(b)\le c(q,\pi,\xi)+\lambda(1+\eta^2)|a|^2+\pi\cdot a ,
 }
 \tag{PM3}
\]
where
\[
\begin{aligned}
 c(q,\pi,\xi)
={}& S_N(q)-S_N(b)+\lambda\|x\|_H^2-\langle G_{q,N},x\rangle_H+E_N(q)\\
 &+\int\max_{u\in\Delta_3-b}\left[
    L(y)\cdot u-\epsilon W(y)|u-x(y)|^2
 \right]dn(y),\\
 L(y)={}&W(y)\big(G_{q,N}(y)-2\lambda x(y)-\varphi(y)\pi\big)-\xi .
\end{aligned}
 \tag{PM4}
\]
The three coupled label masses enter one support over the triangle. The modal coordinates occur only in the final quadratic and linear terms of (PM3). A single directed evaluation of \(c(q,\pi,\xi)\) can therefore cover a disk in the entire modal plane.

## Directed support and a complete cover

Use \(C=1753/250\), \(\epsilon=1/2\), and \(N=72\). The explicit mixed-kernel cap is replayed with the trial normalization. The reference is constant on 512 equal radial panels in \(0\le y\le8\) and equal to \(b\) for \(y\ge8\). The reference fractions and the prices have common denominator \(2^{24}\). Integrals of the polar features on each such panel are differences of incomplete gamma functions.

For the support integral, include the density \(2y e^{-(1-r^2)y^2}\) in both the linear coefficient and the quadratic coefficient. At a positive radial node with quadratic coefficient \(d_0>0\) and linear coefficient \(L_0\), the maximizing point is the projection of \(q+L_0/(2d_0)\) onto \(\Delta_3\). The replay tests the seven nonempty simplex faces and encloses all compatible projection branches. At zero the integrated coefficient vanishes. On each of four subdivisions of a reference panel, the coefficients are polynomials times Gaussians. A uniform second derivative bound holds for every fixed \(u\in\Delta_3-b\) because \(\sum_i u_i=0\) and \(|u-x|^2\le2\). Linear interpolation at the two ends of the interval therefore bounds the entire support integral, with an error bounded by one eighth of the squared subinterval width times this derivative bound and the subinterval length. On the outside half-line, dropping the nonpositive quadratic part allows an upper bound by absolute polynomial moments and a Gaussian tail. All these estimates are directed in Arb.

Permuting labels reduces the direction of \(a\) to
\[
 a=A\left[\frac{(2,-1,-1)}{\sqrt6}\cos\theta
          +\frac{(0,-1,1)}{\sqrt2}\sin\theta\right],
 \qquad 0\le\theta\le\pi/3.
\]
At fixed direction the right side of (PM3) is convex in \(A\). On any angle interval where the linear price term is nonpositive its angular factor is also convex, since its second derivative is its negative. Where this sign is not enclosed, the replay uses a direct trigonometric interval upper bound. A bisection cover certifies the whole closed rectangle in \((A,\theta)\), testing both amplitude endpoints on each leaf. In particular it includes the endpoints of the amplitude interval and both symmetric label directions. There is no remaining box in this modal domain.

The retained references and prices were proposed by a numerical search on the concave regularized objective in (PM2). The proof uses only their directed verification in (PM3)–(PM4). Profiles satisfying other residual or amplitude bounds require additional comparisons. In particular (PM1) does not follow from the known one-mode spectral residual bound alone.
[One-mode complementary spectrum](THREE_CELL_FLAT_ROW_SPECTRAL.md)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_priced_modal_cover.py --verify
~~~

[Checker](check_three_cell_priced_modal_cover.py)
· [Directed receipt](three_cell_priced_modal_cover_verification.json.xz)
