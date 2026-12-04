# Finite-sample shared-radius bounds at fixed correlation

At each fixed \(0<\rho<1\), an exact hierarchy of finite shared-circle
problems decreases to the best Gaussian noise stability with prescribed
circular widths. The convergence rate is \(O_\rho(m^{-1/2})\) in
the number \(m\) of sampled radii, uniformly over all measurable width
profiles. Optimization with exact empirical balance also approximates
the unrestricted balanced planar optimum to that accuracy.

## The exact kernel and the shared-circle hierarchy

Use planar Gaussian measure with radial law \(d\nu(r)=r e^{-r^2/2}\,dr\)
and normalized angular measure \(d\sigma\). The Mehler density relative
to the product of two Gaussian laws is
\[
 M_\rho(r,\theta;s,\varphi)
 =\frac{1}{1-\rho^2}
   \exp\left(\frac{2\rho rs\cos(\theta-\varphi)
                      -\rho^2(r^2+s^2)}{2(1-\rho^2)}\right).
\]
Sample \(R_1,\ldots,R_m\) independently from \(\nu\).
For a measurable circular width profile \(p(r)\), let \(\Gamma_m(p)\)
be the expectation of the largest
\[
 \frac1{m(m-1)}\sum_{a\ne b}\sum_i
      \iint 1_{F^a_i}(\theta)1_{F^b_i}(\varphi)
               M_\rho(R_a,\theta;R_b,\varphi)\,d\sigma(\theta)d\sigma(\varphi)
\]
over one collection of circular partitions \(F^a\) whose widths are
\(p(R_a)\). Supremum can replace largest in this definition.
Then \(\Gamma_2(p)={\cal U}_\rho(p)\), the exact independent-pair
envelope in [AK1–AK3](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md).
For every \(m\ge2\),
\[
       S^*_\rho(p)\le\Gamma_{m+1}(p)\le\Gamma_m(p).          \tag{EA1}
\]
The lower bound tests any common partition on the sampled circles.
For monotonicity, the objective on an \((m+1)\)-tuple is the average
of the objectives on its \(m\)-tuples obtained by deletion.
Optimize the latter independently and take expectations.
The sampling here is with respect to the one-point Rayleigh law.
The exact kernel weights already supply the two-point Gaussian law.

## Hilbert-space representation and a uniform rate

Let \(\Phi(x)=(\rho^{|\alpha|/2}H_\alpha(x))_\alpha\), using
the orthonormal Gaussian Hermite polynomials on the plane.
Mehler's identity gives \(\langle\Phi(x),\Phi(y)\rangle=M_\rho(x,y)\).
Write \(T=(1-\rho)^{-2}=\mathbb E_\gamma\|\Phi(X)\|^2\);
this follows by summing \(n+1\) basis terms of degree \(n\).
The feature is norm continuous, since its squared distance is
determined by the continuous kernel and its diagonal.
Let
\[
 C(r)=\int\Phi(r,\theta)\otimes\Phi(r,\theta)\,d\sigma,\quad
 a(r)^2=\operatorname{tr} C(r),\qquad \pi=\mathbf1/3 .
\]
For a slice \(F\), let
\(\xi_r(F)=\int (1_F(\theta)-\pi)\otimes\Phi(r,\theta)\,d\sigma\),
where \(1_F\) denotes the three-vector of indicators.
Thus \(\xi_r\) lies in \(\mathbf1^\perp\otimes\ell^2\) and
\(\|\xi_r(F)\|\le\sqrt{2/3}\,a(r)\).

Define \(b(p)=\sup_{F:p_F=p}\|\mathbb E_\nu\xi_R(F(R))\|\)
and \(B_m(p)=\sup_{F^a:p(F^a)=p(R_a)}
\|m^{-1}\sum_a\xi_{R_a}(F^a)\|\).
Orthogonal projection onto the constant label direction gives
\(S^*_\rho(p)=1/3+b(p)^2\); the mean of \(\Phi\) is the
unit coordinate of the constant Hermite polynomial.
In particular \(b(p)\le\sqrt{2/3}\) by Gaussian contraction.

For a centered unit vector \(v\), put
\(s_{r,p}(v)=\sup_{p(F)=p(r)}\langle v,\xi_r(F)\rangle\).
Then \(b(p)=\sup_{\|v\|\le1}\mathbb E_\nu s_{R,p}(v)\), and
\(B_m(p)=\sup_{\|v\|\le1}m^{-1}\sum_a s_{R_a,p}(v)\).
The population support interchange can be checked on finite
angular grids: average the linear scores on each angular interval,
optimize the resulting finite mass transportation problem,
and allocate the prescribed lengths within that interval.
Measurable choices follow by enumerating the finite list of
linear-program bases. For each fixed \(v\), continuity on each
circle and the integrable bound \(a(r)\) justify refinement.
The slice support is continuous in the width vector at each
fixed radius by transferring angular mass from surplus labels
to deficient labels. The finite sample objectives are likewise
continuous in radii and widths by relabelling and kernel continuity;
a countable dense set of \(v\)'s suffices for the support suprema.
Fractional slices give the same support or stability supremum:
approximate by their per-angular-interval lengths using ordinary
assignments. This also preserves any finite list of exact
slice or averaged mass constraints.

In an orthonormal basis of \(\mathbf1^\perp\) the increments obey
\[
 |s_{r,p}(v)-s_{r,p}(v')|^2
 \le \frac23\sum_{\ell=1}^2
              \langle v_\ell-v'_\ell,C(r)(v_\ell-v'_\ell)\rangle ,
\]
by Cauchy–Schwarz and \(\int |1_F-\pi|^2d\sigma=2/3\).
Symmetrize the expectation of the supremum of the empirical
support error by an independent sample, then by Rademacher signs.
Replacing the signs by Gaussian multipliers costs at most
\(\sqrt{\pi/2}\), by Jensen conditional on the signs of those
multipliers. For fixed sampled radii the Gaussian process of the
support values has increments bounded by those of a linear
Gaussian process with covariance \((2/3)I_2\otimes\sum_a C(R_a)\).
Sudakov–Fernique bounds its supremum by the mean norm of that
linear Gaussian vector, at most the square root of the trace.
The comparison on finite sets extends to the Hilbert ball
through increasing finite subsets of a countable dense set.
This gives, uniformly in \(p\),
\[
 0\le \mathbb E B_m(p)-b(p)\le
             q_m:=2\sqrt{2\pi/3}\sqrt{T/m},\qquad
 \operatorname{Var} B_m(p)\le 4T/(3m).
\]
The first lower bound is Jensen on any fixed common realization.
For the variance, resampling one radius changes \(B_m\) by at
most \(\sqrt{2/3}(a(R)+a(R'))/m\) and Efron–Stein gives the result.
[Gaussian increment comparison](https://arxiv.org/abs/math/0510424)

Including the nonnegative diagonal inner products in the finite
circle objective gives at most \(m/(m-1)\) times its squared
empirical mean feature norm. The constant label component there
is \(\frac13\|\frac1m\sum_a\int\Phi(R_a,\theta)d\sigma\|^2\),
whose expectation is at most \([1+(T-1)/m]/3\).
Consequently
\[
 \Gamma_m(p)\le \frac m{m-1}
 \left[S^*_\rho(p)+2\sqrt{2/3}\,q_m+q_m^2+
                                     \frac{5T-1}{3m}\right].
                                                              \tag{EA2}
\]
No continuity assumption on \(p(r)\) enters the rate.
The joint optimization on the sampled circles uses one angular
assignment per radius throughout.

## Optimization with empirical balance

Let \(b_{\rm bal}=\sup\|\mathbb E_\nu \xi_R\|\), with the
supremum over all balanced planar partitions, so their optimal
stability is \(1/3+b_{\rm bal}^2\). Let \(B_{m,\rm bal}\) be
the supremum of the norm of the empirical centered feature
mean over all \(m\) sampled slices, with their *average*
angular mass vector equal to \(\pi\).
The constant Hermite component vanishes for exact balance, so
remove it from \(\Phi\) in this section and denote the resulting
feature by \(\Phi^\circ\). It has mean zero and trace \(T-1\).
Then
\[
 \mathbb E B_{m,\rm bal}
       -2\sqrt{\pi(1+8\rho/3)}\sqrt{T/m}\ \le\ b_{\rm bal}\
 \le\ \mathbb E B_{m,\rm bal}+2\sqrt6\sqrt{(T-1)/m}.         \tag{EA3}
\]

For the right inequality, take any balanced partition in the
population and write \(m_i\) for the corresponding empirical
mean label masses. Repair balance using one common mass
transfer matrix across slices: a label \(i\) with surplus
transfers the fraction \((m_i-1/3)/m_i\) to deficient labels
in prescribed proportions. The repaired fractional assignment
has the exact average masses. Its pointwise change in the sum of
absolute label intensities is at most
\(6\|m-\pi\|_2\). The expected feature repair error is at most
\(6\sqrt{(2/3)(T-1)/m}=2\sqrt6\sqrt{(T-1)/m}\), by Cauchy–Schwarz,
since \(\mathbb E\|m-\pi\|_2^2\le2/(3m)\).
Use Jensen on the uncorrected empirical feature norm and take
the supremum over balanced population partitions.

For the other inequality fix \(\|v\|\le1\) with centered
label coordinates. The population balanced support equals
the unpriced maximum obtained by adding a centered vector of
prices \(\lambda_i\) to the scores
\(\langle v_i,\Phi^\circ(r,\theta)\rangle\). This follows by taking
a supporting hyperplane at the interior point \(\pi\) of the
concave optimal score as a function of the masses.
At an optimal balanced assignment every used label maximizes
its priced score pointwise. If \(i\) has minimum price and
\(j\) maximum price, the difference
\(\langle v_i-v_j,\Phi^\circ\rangle\) is at least
\(\lambda_j-\lambda_i\) on a set of Gaussian measure at least
\(1/3\). Use a subset of this set of measure exactly \(1/3\).
The \(L^2\) norm of the centered indicator of that subset is
\(\sqrt2/3\). The score difference has mean zero and squared
\(L^2(\gamma)\) norm at most \(\rho\|v_i-v_j\|^2\le2\rho\),
because all feature degrees are at least one.
Cauchy–Schwarz thus bounds the price oscillation by \(2\sqrt\rho\).
The squared norm of three centered prices with oscillation
\(D\) is at most \(2D^2/3\), by sorting the prices and expressing
their squared norm as a third of the sum of squared pair
differences. Hence \(\|\lambda\|^2\le8\rho/3\).
For empirical balance one may bound the support from above
using this same population price, since the price term
again integrates to zero against the prescribed average masses.

The empirical support excess is therefore bounded above
by the one-sided uniform empirical error for
\[
 h_{v,\lambda}(r)=\int\max_i[
        \langle v_i,\Phi^\circ(r,\theta)\rangle+\lambda_i]\,d\sigma
\]
on the combined centered ball \(\|(v,\lambda)\|\le\sqrt{1+8\rho/3}\).
The same symmetrization and Gaussian comparison apply to
the augmented feature \((\Phi^\circ,1)\). The squared increments
are bounded by its two-label-coordinate covariance, of
expected trace \(2T\), by the Lipschitz bound on the
maximum and Cauchy–Schwarz. This gives
\(2\sqrt{\pi(1+8\rho/3)}\sqrt{T/m}\), as claimed.

Equations (EA1)–(EA3) provide uniform rates for shared
angular comparisons with the exact Mehler kernel and
for the finite empirical balance constraint. They leave the
finite optimization bounds needed for a new global optimality
interval unresolved.
