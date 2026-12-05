# Mixed width comparison with one measured exponential tilt

Let \(p(t)\in\Delta_3\) be balanced under \(d\nu(t)=e^{-t}dt\) and set \(z=p-(1,1,1)/3\). Take \(I=[1/4,4]\) and assume \(\max_i|z_i(t)|\le 2/25\) on \(I\) almost everywhere. The widths in \(I^c\) can be arbitrary. In particular this admits arbitrary clustering in a central region and an exterior of total \(\nu\)-mass \(1-e^{-1/4}+e^{-4}>.23\).

At \(r=23/25\), the directed point comparison is
\[
 X_r(p)\le |\beta_r|^2-\frac7{100}E_r(p),
 \qquad
 E_r(p)=\int D_{r,I}(t)|z(t)|^2\,d\nu(t).
 \tag{MT1}
\]
Here \(X_r\) is the aligned-arc gain over the simplex, \(D_{r,I}\) is the mixed row specified below, and
\[
 \beta_a=\frac{1}{\sqrt{1-a^2}}\int e^{-a^2t/(1-a^2)}z(t)\,d\nu(t)
 =\sqrt{1-a^2}\sum_{n\ge1}a^{2n}\int L_n(t)z(t)\,d\nu(t).
 \tag{MT2}
\]
The second equality follows from the Laguerre generating function and ordinary balance. The series converges absolutely by \(L^2(\nu)\) orthogonality and Cauchy--Schwarz. This tilt can be included as one exact coordinate or recovered from the measured radial head with a relative tail.

The sufficient comparison \(|\beta_r|^2<.07 E_r\) is relative and allows arbitrary width jumps on \(I^c\).

## The mixed radial operator

Write \(d=1-r^2\), \(\kappa=r^2/d\), \(W=d^{-1}e^{-\kappa(t+s)}\), and \(a=2r\sqrt{ts}/d\). Denote by \(k_{\rm AP}(a),d_{\rm AP}(a)\) the global AP4 pairing and diagonal factors in the sharp paired-arc inequality. Use the exponential mixture \(k_T(a)=\tfrac12(e^{ac}+\sum_j w_je^{av_j})\), \(d_T(a)=\tfrac12(e^{ac}-\sum_j w_je^{av_j})\) from the signed Taylor width comparison.

The mixed pairing is \(K_{r,I}=W[k_{\rm AP}+1_I(t)1_I(s)(k_T-k_{\rm AP})]\). Its row is \(D_{r,I}(t)=\int W[d_{\rm AP}+1_I(t)1_I(s)(d_T-d_{\rm AP})]d\nu(s)\). Applying the appropriate pair inequality on each region and integrating gives \(X_r(p)\le\langle z,K_{r,I}z\rangle-\int D_{r,I}|z|^2d\nu\). The rank-one polar term of degree zero is the same in both pairings. Its quadratic form is exactly \(|\beta_r|^2\).

## Exact finite comparison

Bound the AP part by the signed Laguerre matrix. Retain the local pairing correction through \(n=94\), whose coefficients relative to \(a^n/n!\) are all positive for this box. The remaining positive coefficients are at most \(2\). The core Poisson bound evaluated at \(2rT/(1-r^2)\), \(T=4\), and the row's reciprocal mass bound pay its tail. The AP tail is the existing positive Laguerre tail.

Include the normalized exponential tilt as one extra column, with weight \(-1\). On a band one may instead charge \(\alpha|\beta_{a_0}|^2\) for any frozen probe \(a_0\) and positive \(\alpha\), and insert its extra column at weight \(-\alpha\). For all blocks center the reciprocal-row Gram matrix by ordinary balance. The AP finite positive coefficient blocks are positive definite as witnessed by directed Cholesky. Apply that factor to the corresponding Gram blocks while retaining the local positive features individually. If \(G,h,v\) are the Gram blocks for the positive feature family, the one negative feature and the cross interaction, a directed Schur test is
\[
 k+h>0,\qquad kI-G+vv^{\mathsf T}/(k+h)\succ0.
\]
Use \(k\) equal to the chosen norm cap less the two positive tails and any rate transport. This avoids inversion of the poorly conditioned Gram matrix of the combined polynomial features.

At the point \(r=.920\), use AP head degree \(N=60\), angular frequency \(M=60\), local correction degree \(94\), width-cell mesh 160 and 960-bit Arb. The operator cap is \(.93\), the total omitted positive tail is below \(.000861\), the final pivot exceeds \(.41324\), and the reciprocal row mass is below \(1.05612\).

## Safe interval transport

For a fixed \(t=x^2\) and polar degree \(n\), the rate factor in the diagonal row is
\[
 f_n(r,t)=\left(\frac{2r}{\sqrt{1-r^2}}\right)^n
                    \exp[-r^2t/(1-r^2)] .
\]
The sign of the logarithmic derivative is the sign of \(n-2r^2t/(1-r^2)\). It decreases with \(r\), so the minimum is at an endpoint. This keeps the correlation between the coefficient and radial Gaussian. The masked Gamma probability is \(P(b)=F_\gamma(Tb)-F_\gamma(Lb)\), where \(b=1/(1-r^2)\) and the shape \(k=1+n/2\). It attains its minimum at an endpoint and its possible maximum at \(b=k\log(T/L)/(T-L)\). Use its interval in the affine combination of the two diagonal coefficients. Sum the resulting termwise lower bounds on both endpoints in \(x\) of a radial panel. A second derivative bound on each exponential monomial gives a secant correction. For a pointwise minimum of the two rate-endpoint functions, the same correction follows by taking the larger second derivative bound and the minimum at each radial endpoint.

Bound the AP pairing across the slab using the lower rate on negative angular energies and the upper rate on positive angular energies. For the compact correction freeze the right endpoint and charge its derivative by a relative Schur bound. For a cosine \(v\) and \(x=\sqrt t,y=\sqrt s\), set \(S=[-r^2(x-y)^2+2r(v-r)xy]/d\). The derivative of \(W e^{av}=d^{-1}e^S\) is the kernel itself times
\[
  \frac{2r}d+\frac{2[((1+r^2)v-2r)xy-r(x-y)^2]}{d^2}.
\]
Enclose its absolute integral over \(s\in I\) by an \(x,y\) grid. If an interval crosses zero, square it via interval multiplication and take the nonnegative part, so the bound remains finite.

The AP pairing has a nonnegative angular convolution weight at most \(4/3\), independent of \(r\). The derivative row of the transition kernel has absolute integral at most \(\sqrt{|X|^2/d+4r^2/d^2}\) in dimension two. Indeed its logarithmic derivative under \(Y=rX+\sqrt d\,Z\) is \(X\cdot Z/\sqrt d + (r/d)(2-|Z|^2)\), and its mean square is the expression under the square root. Multiply by \(4/3\) to bound the AP part of the compact derivative. Divide the sum of the two absolute row bounds by the positive minimum of the certified lower row on \(I\), and multiply by the slab length. This proves an operator error relative to the same lower row used in the Gram comparison.

## A complete comparison band with a shared measured tilt

All 14 rate slabs of width \(.002\) in \([.892,.920]\) pass with the same frozen tilt \(a_0=.906\) and its penalty \(\alpha=5/4\). The checked operator cap is \(.97\). Thus throughout the entire band,
\[
 X_r(p)\le \frac54|\beta_{.906}|^2-\frac3{100}E_r(p).
 \tag{MT3}
\]
In particular a nonconstant profile in the mixed width class has strictly smaller stability whenever \(|\beta_{.906}|^2<.024 E_r(p)\). The complete run has a minimum positive pivot exceeding \(.36997\), transport below \(.065122\) and total debits below \(.065999\). It uses the same \(I=[1/4,4]\), width \(.08\), radial degree, angular frequency count, correction degree, mesh and precision as the point run.

A fully measured sufficient condition follows from any retained joint probe array. Let \(B\) be its matrix of measured moments and \(G\) its centered Gram under the reciprocal of the directed lower row on a slab. If \(G\) is invertible, orthogonal projection gives \(E_r(p)\ge \operatorname{tr}(B^{\mathsf T}G^{-1}B)\). It suffices that \(\frac54|\beta_{.906}|^2<.03\operatorname{tr}(B^{\mathsf T}G^{-1}B)\). The same statement with the pseudoinverse applies to redundant probes. From the first \(N\) ordinary \(L_n\) moments, the remainder in (MT2) has norm at most
\[
  \frac{\sqrt{1-a_0^2}\,a_0^{2N+2}}{\sqrt{1-a_0^4}}
  \left(\int|z|^2\,d\nu\right)^{1/2}.
\]
This follows from Parseval and the geometric coefficient square sum.

## Replay

Run the point and band checks from the canonical repository root.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_mixed_width_tilt.py --penalty 1 --cap .93 --precision 960 --N 60 --M 60 --J 94 --mesh 160
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_mixed_width_tilt.py --band --workers 2 --cap .97 --precision 960 --N 60 --M 60 --J 94 --mesh 160

[Check the exact point and band comparisons](check_three_cell_mixed_width_tilt.py)
· [Global paired width comparison (AP4)](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Signed width comparison](THREE_CELL_HIGH_ALIGNED_HERMITE.md#wider-pointwise-width-basins-through-92)

The comparison concerns the stated mixed width class. Entry into that class and exclusion when the measured tilt is large remain open.
