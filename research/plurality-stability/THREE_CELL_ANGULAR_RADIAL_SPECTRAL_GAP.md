# A uniform spectral gap for the angular radial kernels

Let \(0<r<1\), \(d=1-r^2\), and \(d\nu(t)=e^{-t}dt\) on the half-line. For every integer angular frequency \(m\ge0\), define
\[
 K_m(t,s)=\frac{1}{d}\exp\!\left(-\frac{r^2(t+s)}{d}\right)
              I_m\!\left(\frac{2r\sqrt{ts}}{d}\right),
 \qquad
 w_m(t)=\int K_m(t,s)\,d\nu(s).
\]
Here \(I_m\) is the modified Bessel function. The row-normalized kernel
\[
 P_m f(t)=\frac{1}{w_m(t)}\int K_m(t,s)f(s)\,d\nu(s)
\]
is reversible with probability measure \(w_m\,d\nu/\int w_m\,d\nu\).
Its operator norm on centered \(L^2\) is at most \(r^2\).
Consequently, for every \(f\in L^2(w_m\,d\nu)\),
\[
 \frac12\iint K_m(t,s)|f(t)-f(s)|^2\,d\nu(t)d\nu(s)
 \ge
 d\left[\int w_m |f|^2\,d\nu
       -\frac{\left|\int w_m f\,d\nu\right|^2}{\int w_m\,d\nu}\right].
 \tag{AR1}
\]
The same bound holds for vector-valued \(f\) by summing the scalar inequalities.

## The conditional radial transition

For \(m=0\), \(w_0=1\) and the radial Laguerre eigenvalues of \(P_0\) are \(r^{2j}\). For \(m>0\), write \(a=1+m/2\) and \(\lambda=r^2t/d\). Expand \(I_m\) into its positive power series. Conditional on \(t\), the transition \(s\) is a gamma mixture. The latent nonnegative integer \(N\) has weights proportional to
\[
 \frac{\lambda^n}{n!}\frac{\Gamma(n+a)}{\Gamma(n+m+1)},\qquad n\ge0,
\]
and \(s/d\) given \(N=n\) has gamma shape \(n+a\) and unit scale. Indeed the factor involving \(s\) at power \(n\), after multiplying by \(d\nu(s)\), is \(e^{-s/d}(s/d)^{n+m/2}\).

Let \(Y\) have a \(\mathrm{Beta}(m/2,a)\) law tilted by \(e^{-\lambda Y}\). The beta integral
\[
 \frac{\Gamma(n+a)}{\Gamma(n+m+1)}
   =\frac{1}{\Gamma(m/2)}\int_0^1 v^{n+a-1}(1-v)^{m/2-1}\,dv
\]
shows that \(N\) given \(Y\) can be drawn as a Poisson variable of mean \(\lambda(1-Y)\). The density of \(\lambda Y\) on \((0,\lambda)\) is proportional to
\[
  x^{m/2-1}e^{-x}(1-x/\lambda)^{m/2}.
\]
As \(\lambda\) increases these densities are stochastically increasing. On the common support the ratio at \(\lambda_2>\lambda_1\) is a positive constant times
\(\big[(1-x/\lambda_2)/(1-x/\lambda_1)\big]^{m/2}\), an increasing function. The extra support is entirely on the right, so the two densities cross at most once from the smaller distribution to the larger one. In particular \(\lambda\mathbb E_\lambda Y\) is nondecreasing. Thus
\(\mathbb E_\lambda N=\lambda-\lambda\mathbb E_\lambda Y\) increases by at most \(\lambda_2-\lambda_1\).

The conditional laws of \(N\) themselves are stochastically increasing with \(\lambda\), since their pointwise likelihood ratio is proportional to \((\lambda_2/\lambda_1)^n\). Coupling the counts by their quantiles and adding independent exponential variables to the gamma sample for each increment of the count gives an ordered coupling of the transitions from \(t<u\). In this coupling the expected absolute difference is the difference of the means:
\[
  \mathbb E|s(u)-s(t)|
     =d(\mathbb E N(u)-\mathbb E N(t))
     \le r^2 |u-t|.
\]
This proves \(\operatorname{Lip}(P_m f)\le r^2\operatorname{Lip}(f)\).

## From Lipschitz contraction to the quadratic bound

The bound \(I_m\le I_0\) follows from the circular Fourier integral, so \(0<w_m\le w_0=1\) almost everywhere. The invariant probability \(\pi_m=w_m\,d\nu/\int w_m\,d\nu\) has finite second moment. Symmetry of \(K_m\) gives the claimed reversibility, and a Markov operator is a contraction in its invariant \(L^2\) space. For centered Lipschitz \(f\), invariance and two independent draws from \(\pi_m\) give
\[
 \|P_m^j f\|_{L^2(\pi_m)}^2
   \le r^{4j}\operatorname{Lip}(f)^2\operatorname{Var}_{\pi_m}(t).
\]
By the spectral theorem the spectral measure of \(f\) for the self-adjoint operator \(P_m\) is supported on \([-r^2,r^2]\). Bounded Lipschitz functions are dense in \(L^2(\pi_m)\), giving the norm bound on the full centered space. The left side of (AR1) equals
\((\int w_m\,d\nu)\langle f,(I-P_m)f\rangle_{\pi_m}\).
This use of Lipschitz contraction is the reversible spectral gap argument of [Ollivier, Proposition 30](https://arxiv.org/abs/math/0701886).

## Retaining angular variance in a width price

For a width profile \(p(t)\), use \(h_{m,i}(t)=\sin(m\pi p_i(t))/(m\pi)\), so the two signs of frequency \(m>0\) have total weight two. Write \(A_m=w_m-K_m\) for the angular Dirichlet form, with \(w_m\) acting by multiplication. Define the mean-removal form
\[
 B_m(f)=\int w_m|f|^2\,d\nu
                  -\frac{|\int w_m f\,d\nu|^2}{\int w_m\,d\nu}.
\]
By (AR1), \(A_m-dB_m\) is positive semidefinite. In the [exact diagonal-variance comparison](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md), retain the explicit negative term \(-dB_m(h_{m,i})\) and apply a signed tangent only to \(A_m-dB_m\). The favorable part of the retained term is a square of the weighted mean sine. Thus the repair keeps these means as shared angular moments and leaves the remaining radial and angular templates linear in each profile feature.

Fixing the relevant weighted mean sine moments makes the effect on the earlier [local width-law relaxation](THREE_CELL_D900_WIDTH_GRAPH_OBSTRUCTION_0920.md) explicit. Let \(\mu_t\) be a law on the width simplex at each \(t\), and let \(\bar h(t)=\int h(t,p)\,d\mu_t(p)\). A fully optimized tangent to \(-A_m\) evaluates at \(\bar h\). If its remainder alone is tangent and \(-dB_m\) is retained, the diagonal part of \(-dB_m\) evaluates at \(\int |h|^2\,d\mu_t\), while its mean square depends on \(\bar h\). The difference from the earlier relaxed value, for this single label and harmonic, is exactly
\[
 -d\int w_m(t)\Big(\int|h(t,p)|^2\,d\mu_t(p)-|\bar h(t)|^2\Big)\,d\nu(t).
 \tag{AR2}
\]
The same identity holds for any selected subset of frequencies. It does not change the aligned objective of a deterministic profile. For the directed .920 local mixture in the linked obstruction, retaining this charge in all harmonics changes its relaxed value to less than \(-.0061\) for every \(c<1\). That computation concerns a single rational mixture. A uniform comparison must also control the compatible weighted mean sines and optimize over the remaining profile laws.
