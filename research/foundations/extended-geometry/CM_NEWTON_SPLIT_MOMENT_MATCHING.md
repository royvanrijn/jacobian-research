# Exact Sato–Tate moments and square-root prime sums with one failed label

At each large split rational prime we can prescribe which factor of a
real-multiplication threefold is nonordinary and still match many moments
of three independent semicircle laws. A single choice of a local isogeny
class at each prime even gives square-root cancellation up to logarithms
in the sums of the corresponding characters. The three coordinates at
a prime always come from **one** Frobenius trace.

## Exact moments at one split prime

Fix a totally real cubic field \(F\) with ordered real embeddings
\(\sigma_i\). For a rational prime \(p\) split completely in \(F\),
choose one \(\mathfrak q_p\mid p\), a positive integer \(D_p\) prime
to \(p\), and a class \(b_p\in\mathcal O_F/D_p\mathcal O_F\). Let
\(E_p\) consist of the vectors
\[
 x(a)=(\sigma_i(a)/\sqrt p)_{i=1}^3\in(-2,2)^3,\qquad
 0\ne a\in\mathfrak q_p,\qquad a\equiv b_p\bmod D_p\mathcal O_F .
\]
Write \(d\mu(x)=\prod_i \sqrt{4-x_i^2}\,dx_i/(2\pi)\) on the closed cube.

**Theorem.** There is a constant \(c_F>0\) such that for every sufficiently
large split \(p\) and every integer
\(1\le L\le c_F p^{1/12}/\sqrt{D_p}\), there is a probability measure
\(\nu_p\) supported on \(E_p\) with
\[
        \int P\,d\nu_p=\int P\,d\mu
        \qquad (\deg_{x_i}P\le L\text{ for each }i).
\]
Every node comes from a simple abelian threefold over \(\mathbb F_p\)
with real multiplication by \(F\), relative Frobenius polynomial
\(Z^2-aZ+p\), and exactly the prescribed failed factor.

Indeed, the [split trace lattice bound](CM_NEWTON_SPLIT_TRACE_FOURIER_CRITERION.md#sharp-spatial-scale-and-locally-realizable-data)
gives the realization and an \(h\)-net in supremum norm with
\(h=C_F D_p p^{-1/6}\), provided \(D_p p^{-1/6}\) is sufficiently small.
The degree hypothesis ensures this after decreasing \(c_F\). In particular
\(0<|N_F(a)|<8p^{3/2}<p^2\) precludes a second failed factor.

We use the principle that a sufficiently fine net admits a positive
quadrature formula. [Filbir and Mhaskar, Theorem 5.5](https://arxiv.org/pdf/1006.5123)
give such a result for diffusion polynomials under their manifold and
heat kernel hypotheses, with degree bounded by a constant times the
inverse mesh size. We give the argument for the product semicircle
measure directly, including the loss at the endpoints.

Put \(x_i=2\cos\theta_i\) on the three-dimensional torus with normalized
Lebesgue measure. Weighting by \(w=\prod_i 2\sin^2\theta_i\) pushes this
measure forward to \(\mu\). The inverse image of \(E_p\) is a
\(\delta\)-net with \(\delta\ll\sqrt h\). Indeed, on \([0,\pi]\)
the cosine difference in absolute value is at least
\(2\sin^2(|\theta-\phi|/2)\) by the difference formula, and we may
reflect angles independently.

For trigonometric polynomials \(T\) of individual degrees at most
\(L\ge1\) we claim
\[
           \|\partial_i T\|_{1,w}\le C L\|T\|_{1,w}.
\]
It suffices by integration to prove this on one circle. First, for
degree at most \(n\ge1\), convolution with \(2F_{2n}-F_n\) reproduces
the polynomial, where
\(F_n=|\sum_{j=0}^{n-1}e^{ij\theta}|^2/n\) has Fourier coefficients
\((1-|k|/n)_+\). Differentiating the square and using Cauchy–Schwarz
and orthogonality gives
\(\|F_n'\|_1\le 2\sqrt{n\sum_{j<n,\,j\ge0}j^2}/n\le 2n\).
Thus the unweighted derivative costs at most \(10n\) in \(L^1\).

For a degree at most \(L\) polynomial \(S\) on the circle, the Fourier
coefficient bound gives \(\|S\|_\infty\le(2L+1)\|S\|_1\).
Consequently \(|\sin\theta|<c/L\) carries at most half the \(L^1\)
mass for a sufficiently small absolute \(c>0\). On the complement
we obtain \(\|S\|_1\ll L^2\|S\sin^2\theta\|_1\). Cauchy–Schwarz now
gives \(\|S\sin\theta\|_1\ll L\|S\sin^2\theta\|_1\). Apply the
unweighted derivative estimate to \(S\sin^2\theta\) of degree at most
\(L+2\) and use the product rule to obtain the claim.

The estimate iterates because differentiation preserves the degree bound.
Taylor expansion and summation over all nonzero multi-indices give
\[
 \int \sup_{\|u\|_\infty\le\delta}|T(\theta+u)-T(\theta)|\,w(\theta)
            \frac{d\theta}{(2\pi)^3}
 \le (\exp(3CL\delta)-1)\|T\|_{1,w}.
\]
Indeed each integrated term is bounded by
\((CL\delta)^{|\alpha|}\|T\|_{1,w}/\alpha!\), a summable majorant.
Take \(c_F\) small enough that the parenthesis is less than \(1/2\).

If the vector of \(\mu\)-moments of the indicated monomials were
outside the convex hull of their evaluation vectors on the finite set
\(E_p\), strict separation and subtraction of the mean would give a
real polynomial \(P\) of those degrees positive on \(E_p\) and of
mean zero. For \(T(\theta)=P(2\cos\theta_1,2\cos\theta_2,2\cos\theta_3)\),
the negative part then has weighted integral \(\|T\|_{1,w}/2>0\).
At each negative point the oscillation to a nearest node dominates
that negative part, contradicting the last estimate. Convex hull
membership supplies the asserted probability weights.

## One deterministic sequence of local traces

Let \(\mathcal P\) be the sufficiently large split rational primes.
Fix \(0\le\eta<1/6\) and make all the prescriptions above with
\(D_p\le p^\eta\). Choose the lower cutoff depending on \(F,\eta\)
so that \(c_F p^{1/12-\eta/2}\ge1\) throughout, ensuring \(E_p\ne\varnothing\).
Let \(u_j(p)\), \(j\ge1\), be any countable family
of complex weights of modulus at most one fixed before choosing the
traces, including \(u_1=1\). For \(\mathbf m\in\mathbb Z_{\ge0}^3\) set
\[
 \chi_{\mathbf m}(x)=\prod_{i=1}^3 U_{m_i}(x_i/2),\qquad
 U_m(\cos\theta)=\frac{\sin((m+1)\theta)}{\sin\theta}.
\]
These are the product characters of \(\mathrm{SU}(2)^3\).

**Corollary.** There is one choice \(x_p\in E_p\) for each \(p\in\mathcal P\)
such that, for each fixed \(j\) and all sufficiently large dyadic
\(Y=2^k\), uniformly for \(Y\le Z\le2Y\) and
\(0<\|\mathbf m\|_\infty\le (c_F/2)Y^{1/12-\eta/2}\),
\[
 \left|\sum_{\substack{p\in\mathcal P\\Y<p\le Z}}
      u_j(p)\chi_{\mathbf m}(x_p)\log p\right|
             \ll \sqrt Y\,(\log Y)^2 .
\]
Thus for each fixed nonzero \(\mathbf m\) and \(j\) the sum up to \(X\)
is \(O_{\mathbf m,j,F,\eta}(\sqrt X(\log X)^2)\), by summing the
geometric bounds and absorbing finitely many initial blocks. For the
zero mode the sum equals the weighted prime count exactly.

For the proof, work on one dyadic block at a time. Sample independently
at its primes using the theorem with
\(L=2\lfloor(c_F/2)Y^{1/12-\eta/2}\rfloor\). Sine orthogonality gives
\(\int\chi_{\mathbf m}\,d\mu=0\) for nonzero \(\mathbf m\) and
\(\int\chi_{\mathbf m}^2\,d\mu=1\). The same holds for each sampling law
in the indicated range since the square has individual degrees at most
\(L\). The geometric sum for \(U_m\) gives \(|U_m|\le m+1\), hence
\(|\chi_{\mathbf m}|\ll_F Y^{1/4}\).

Fix a prefix, a mode and a weight. Divide each summand by \(\log(2Y)\)
and take its real or imaginary part \(V_p\). These independent real
variables have mean zero, second moment at most one and absolute value
\(O_F(Y^{1/4})\). For \(s=\pm\log Y/\sqrt Y\) we have \(|sV_p|\le1\)
for large \(Y\), so \(e^t\le1+t+t^2\) on this interval gives
\(\mathbb E e^{sV_p}\le e^{s^2}\). There are at most \(Y\) terms.
Applying Markov's inequality with both signs gives
\[
 \Pr\left(\left|\sum V_p\right|>3\sqrt Y\log Y\right)
          \le 2\exp(-2(\log Y)^2).
\]
There are at most \(Y+1\) prefixes, \(O_F(Y^{1/4})\) modes and two
parts per sum. Taking the first \(k\) weights on block \(2^k\), the union
bound tends to zero. Choose any successful assignment on every large
block and arbitrary allowed assignments on the initial blocks. Each
fixed weight is included eventually. This proves existence without any
randomness in the resulting sequence.

## Scope of the obstruction

[Saha's survey, Theorems 6.1 and 6.2](https://drive.google.com/file/d/1nDNHbssd7UH2sUpFBiCtylaklH9fvTDu/view)
motivates the comparison with fixed representation errors and product
semicircle laws. The construction uses neither assertion as a premise.
It matches the size of the error for nonconstant product characters on
the indicated prime set. It also permits, for example, restriction to
prescribed subsets by taking their indicators as weights. The bound is
absolute and need not save anything on sparse subsets. No estimate
of the prime count itself is needed.

At each \(p\) the [balanced additive character](CM_NEWTON_SPLIT_TRACE_FOURIER_CRITERION.md#a-short-additive-character-for-each-coefficient-prime)
for \(\mathfrak q_p\) still takes the value one. It depends on the
same \(p\) as the trace and has frequency of order \(p^{1/6}\) in
the normalized coordinates. The other two coefficient primes at that
\(p\) are ordinary. These are local models indexed once per rational
prime. The choices do not supply a compatible Galois system or the
reductions of a single number-field threefold. Density-one ordinarity
for such a fixed threefold on the split class remains a separate question.
