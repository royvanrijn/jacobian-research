# Finite-circle bounds with error relative to simplex score regret

The signed transfer comparison admits a shared-circle hierarchy
whose error is proportional to the score regret. The bound is
uniform over measurable radial profiles, including arbitrarily
small defects. Importance sampling compensates for the Gaussian
tail and the vanishing angular score gap at radius zero.

## Angular score regret controls squared mismatch

Fix \(0<\rho<1\), put \(d=1-\rho^2\), and use the planar
Gaussian radial law \(d\nu(r)=r e^{-r^2/2}\,dr\) and normalized
angular measure \(d\sigma\). Let \(T\) be the centered simplex
partition, \(s_i=T_\rho1_{T_i}\) its scores, and \(F\) a
simplex-valued assignment, including ordinary partitions.
Write \(i_T(r,\theta)\) for the simplex label and set
\[
 m(r)=\int [1-F_{i_T}(r,\theta)]\,d\sigma,\qquad
 l(r)=\int\sum_i F_i(r,\theta)
                       [s_{i_T}(r,\theta)-s_i(r,\theta)]\,d\sigma .
\]
Thus \(L=\int l\,d\nu\) is the score regret. If
\(\phi\) is the standard normal density, put
\[
        \ell_\rho(r)=\frac{\phi(2)}3
                             \min\{\rho r/\sqrt d,1\}.
\]
Then every slice satisfies
\[
                       l(r)\ge\ell_\rho(r)m(r)^2.            \tag{ER1}
\]

Indeed, for two labels \(i,j\), take the shared ray as the
tangential coordinate axis and the normal pointing into \(T_i\).
The sector \(T_i\) is \(y_n\ge0,\ y_t\ge-y_n/\sqrt3\);
reflection in the ray's supporting line gives \(T_j\).
For \(x\in T_i\), write \(a=\rho x_n/\sqrt d\ge0\),
\(b=\rho x_t/\sqrt d\ge-a/\sqrt3\). Integrating the two
shifted Gaussian densities gives the score difference
\[
 s_i(x)-s_j(x)=
 \int_0^\infty[\phi(u-a)-\phi(u+a)]\,\Phi(b+u/\sqrt3)\,du .
\]
On \(u\ge a\) the last factor is at least \(1/2\), so the
gap is at least \(\tfrac12(\Phi(2a)-1/2)\ge\phi(2)\min(a,1)\).
For a point at angular distance \(\delta\) from the nearer
boundary of its sector, its normal distance to either
supporting line is at least \(r\sin\delta\). Consequently
the score gap to either competing label is at least
\((2\phi(2)/\pi)\min(\rho r/\sqrt d,1)\delta\).
On the whole circle \(\sigma\{\delta\le z\}=3z/\pi\) for
\(0\le z\le\pi/3\). Among weights in \([0,1]\) of mass \(m\),
the integral against \(\delta\) is minimized at the lowest
\(\delta\)'s and equals \(\pi m^2/6\) there. This proves (ER1).

## A relative error for transfer optimization

Use the Hermite feature \(\Phi_\rho(r,\theta)\) of the Gaussian
Mehler density, as in [EA1–EA3](THREE_CELL_EMPIRICAL_ANGULAR_BOUNDS.md).
For a slice \(F\) let
\[
 \xi_r(F)=\int (F-1_T)(r,\theta)\otimes
                  \Phi_\rho(r,\theta)\,d\sigma\in\mathbf1^\perp\otimes\ell^2 .
\]
The transfer energy is \(\|\int \xi_r\,d\nu\|^2\); the exact
stability difference for an assignment on the plane is
this energy minus \(2L\).

Consider any measurable feasible mismatch and regret profiles
\(m(r),l(r)\), optionally also fixing all three slice widths.
Let \(B\) be the supremum of \(\|\int\xi_r(F)\,d\nu\|\) over
assignments with those profiles. Fractional slices can be
used in this supremum, which suffices for upper bounds on
ordinary partitions. Fixing the widths preserves any exact
Gaussian balance supplied by them. We take \(L>0\);
if \(L=0\), (ER1) gives \(m=0\) a.e. and the transfer vanishes.

Set
\[
 \begin{split}
 K_\rho(r)&=M_\rho(r,\theta;r,\theta)
       =d^{-1}\exp\left(\frac{\rho r^2}{1+\rho}\right),\\
 \eta(r)&=(1+\rho r^2/d)^{-1},\\
 J_\rho(r)&=(1+\pi/\sqrt{\eta(r)})(1+\eta(r)\rho r^2/d)K_\rho(r),
 \qquad \Lambda_\rho=\int J_\rho/\ell_\rho\,d\nu,\\
 d\mu_\rho(r)&=J_\rho(r)\,d\nu(r)/(\Lambda_\rho\ell_\rho(r)),
                       \qquad w=d\nu/d\mu_\rho .
 \end{split}
\]
The proposal is a probability law: the integrand is locally
integrable at zero since \(d\nu=O(r\,dr)\) and
\(\ell_\rho\) is linear there, and at infinity the Gaussian
exponent remains negative. It depends only on the correlation.

Sample \(R_1,\ldots,R_n\) independently from \(\mu_\rho\).
Let \(B_n\) be the supremum over one feasible slice \(F^a\)
per sample radius of
\(\|n^{-1}\sum_a w(R_a)\xi_{R_a}(F^a)\|\).
Then
\[
 \begin{split}
 B&\le\mathbb E B_n
       \le B+2\sqrt{2\pi\Lambda_\rho L/n},\\
 \operatorname{Var} B_n&\le4\Lambda_\rho L/n,\qquad
 B\le\sqrt{2\Lambda_\rho L}.                               \tag{ER2}
 \end{split}
\]
Let \(Q_n\) be the expectation of the largest normalized sum of
the off-diagonal inner products of the weighted slice features,
with the same slice shared across its partners and \(n\ge2\).
Then \(Q_n\) decreases with \(n\), and
\[
 \frac{B^2}{L}\le\frac{Q_n}{L}
 \le\frac n{n-1}\left[
     \left(\frac{B}{\sqrt L}+2\sqrt{2\pi\Lambda_\rho/n}\right)^2
                  +\frac{4\Lambda_\rho}{n}\right].             \tag{ER3}
\]
Thus the convergence to the optimum of the signed comparison
has a uniform relative rate. In particular there is no additive
error when the regret of the candidate profiles tends to zero.

To prove this, the angular derivative of the Mehler feature exists
in Hilbert norm and
\(\|\partial_\theta\Phi_\rho(r,\theta)\|^2
  =(\rho r^2/d)K_\rho(r)\).
This follows by taking the mixed angular derivative of its
kernel at \(\theta=\varphi\); the same difference-quotient
identity gives strong differentiability from smoothness of the
kernel. Thus \(J_\rho\) is the trace of the positive angular
operator
\[
 C(r)=(1+\pi/\sqrt{\eta(r)})\int\bigl(\Phi_\rho\otimes\Phi_\rho+
                  \eta(r)\partial_\theta\Phi_\rho\otimes
                       \partial_\theta\Phi_\rho\bigr)d\sigma .
\]
For unit dual vectors \(v,v'\) in the centered label Hilbert
space let \(s_r(v)\) be the support of the feasible slice
features. Pointwise
\(\|F-1_T\|_2\le\sqrt2(1-F_{i_T})\).
Also the circle Sobolev bound
\(\|u\|_\infty^2\le(1+\pi/\sqrt\eta)
\int(|u|^2+\eta|u'|^2)d\sigma\)
follows by Cauchy–Schwarz on the Fourier coefficients
and the integral upper bound on
\(\sum_{k\in\mathbb Z}(1+\eta k^2)^{-1}\).
Hence in an orthonormal basis of the centered label space
\[
 |s_r(v)-s_r(v')|^2
 \le 2m(r)^2\sum_{j=1}^2
                 \langle v_j-v'_j,C(r)(v_j-v'_j)\rangle .
\]
After importance weighting, the expected trace of this
increment bound is at most
\(4\Lambda_\rho\int\ell_\rho m^2d\nu\le4\Lambda_\rho L\).
Symmetrization, replacement of signs by Gaussian multipliers,
and Gaussian increment comparison as in (EA2) therefore give
the first upper bound of (ER2).

For clarity, the support interchange used here can be made
with measurable fractional slices. Their common weak-star compact
space is metrizable, and the prescribed slice constraints
are finitely many weak-star continuous linear integrals,
measurable in the radius. The constrained support, also on
any closed subset of that space, is the decreasing limit
of the maxima with an increasing penalty for constraint
violation. These penalized maxima are measurable by a
countable dense subset of the closed space. Selecting nested
closed balls of shrinking diameters intersecting the exact
maximizing set then gives measurable maximizing slices.
Taking the supremum over a countable dense set of dual vectors
justifies the empirical and population support formulas.

For the other estimates use
\(\|\xi_r(F)\|\le\sqrt2\,m(r)\sqrt{K_\rho(r)}\).
Its weighted squared integral under \(\mu_\rho\) is bounded
by \(2\Lambda_\rho L\), by (ER1) and \(K_\rho\le J_\rho\).
The bound on \(B\) and the lower expectation bound on
\(B_n\) follow by Jensen. Resampling one radius changes the
supremum defining \(B_n\) by at most \(1/n\) times the sum
of its old and new weighted slice norm bounds.
Efron–Stein gives the variance bound. Finally, averaging
deletions proves monotonicity of \(Q_n\), and testing a fixed
common assignment gives its lower bound. Adding the
nonnegative diagonal squared norms gives
\(Q_n\le n\mathbb EB_n^2/(n-1)\), proving (ER3).

To obtain a new correlation interval from this hierarchy one must
still compare its finite optima to \(2L\) on the admissible
profiles. The relative rate removes a source of error in that
comparison even for profiles converging to the simplex.
