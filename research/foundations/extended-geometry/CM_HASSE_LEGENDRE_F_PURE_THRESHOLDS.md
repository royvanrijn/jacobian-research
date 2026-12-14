# F-pure thresholds of Legendre and Fermat cones

The [Legendre family used for the Gauss–Manin calculation](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md) gives a concrete instance of the Hasse-invariant transfer. The threshold computation for this plane cubic is already in [Pagi, Theorem 1.1 and Corollary 3.3](https://arxiv.org/pdf/1706.07309).

## Threshold and congruence classes

For a finite field \(k\) of characteristic \(p>3\) and \(\lambda\in k-\{0,1\}\), put
\[
 f_\lambda=y^2z-x(x-z)(x-\lambda z),\qquad
 H_p(\lambda)=\sum_{i=0}^{m}\binom mi^2\lambda^i,\qquad m=(p-1)/2 .
\]
The affine equation double covers the \(x\)-line with three distinct finite branch points, and the point at infinity \([0:1:0]\) is smooth since the \(z\) derivative there is 1. The projective cubic is thus smooth and adjunction gives trivial canonical class. In Bhatt–Singh's notation the ambient projective dimension is \(n=2\), so both characteristic conditions in Theorem 1.1 hold. The Hasse invariant in that theorem is Frobenius on the line \(H^1(\mathcal O)\). The degree-three hypersurface sequence identifies its scalar, up to trivialization, with the coefficient of \((xyz)^{p-1}\) in \(f_\lambda^{p-1}\) by the local-cohomology description in §4. That coefficient is \(\binom{2m}{m}H_p(\lambda)\): pick exactly \(m\) copies of \(y^2z\), and in the one-variable specialization of the other factor take the coefficient of \(x^{2m}\) in \([x(x-1)(x-\lambda)]^m\), which is \((-1)^m H_p(\lambda)\). The sign from the defining equation cancels it. The binomial prefactor is a \(p\)-adic unit. [Bhatt–Singh, Theorems 1.1 and 4.1, Definition 4.3](https://arxiv.org/pdf/1307.1171v2).

At a point where \(H_p\) is nonzero the order of vanishing on the versal deformation space is zero. At a zero it is positive and at most \(\dim X=1\) by the theorem, hence equals one. Therefore the threshold at the cone vertex is
\[
 \operatorname{fpt}(f_\lambda)=
 \begin{cases}
  1,&H_p(\lambda)\ne0,\\
  1-1/p,&H_p(\lambda)=0.
 \end{cases}
\]
This also determines the global threshold since the divisor outside the vertex is smooth. For \(\lambda=-1\) the coefficient test uses \([x^m](x^2-1)^m\), zero for odd \(m\) and a signed nonzero binomial coefficient modulo \(p\) for even \(m\). Thus the \(j=1728\) member has threshold 1 for \(p\equiv1\bmod4\) and \(1-1/p\) for \(p\equiv3\bmod4\). The \(\lambda=2\) member used in the Gauss–Manin note has the same criterion, by \(x\mapsto z-x\), \(y\mapsto\sqrt{-1}\,y\) over the algebraic closure, which changes the defining equation only by a nonzero scalar. Thresholds are preserved under this finite field extension, as is also immediate from the Frobenius-power monomial membership test.

## Simultaneous comparison of ideals for each rational member

Fix \(\lambda\in\mathbb Q-\{0,1\}\) and any prime \(p>3\) where \(\lambda\) is integral and reduces away from \(0,1\). The multiplier ideal of \(f_\lambda^t\) in characteristic zero is \((f_\lambda^{\lfloor t\rfloor})\) for all \(t\ge0\). Blowing up the origin resolves the cone divisor. The strict transform is smooth and meets the exceptional plane transversely along the smooth cubic. The exceptional divisor has multiplicity 3 and discrepancy 2, so the log canonical threshold is 1. For \(0\le t<1\) the ideal is the unit ideal. For general \(t\), subtracting the integral part of the exponent in the log-resolution formula pulls out \(f_\lambda^{\lfloor t\rfloor}\).

The analogous identity for the test ideals of the reduction holds simultaneously for all \(t\ge0\) if and only if \(H_p(\bar\lambda)\ne0\). In the nonvanishing case the first jump is 1, and principal Skoda iterates the identity from \(0\le t<1\). In the vanishing case the test ideal is proper at the vertex for \(1-1/p<t<1\), while the reduced multiplier ideal is the unit ideal. [Mustaţă–Yoshida, §2, principal Skoda identity](https://arxiv.org/pdf/0706.1124v3).

This comparison concerns the specified principal ideals. The implication in [Mustaţă–Srinivas, Theorem 1.3](https://arxiv.org/pdf/1012.2818) assumes bijectivity of Frobenius on top coherent cohomology on a Zariski-dense set of closed points for every smooth projective characteristic-zero variety and establishes the corresponding general test-ideal comparison conjecture.

The higher-dimensional question has a concrete answer for all Fermat Calabi–Yau hypersurfaces. The independent computation below of the order in the full embedded family is important. The height alone only detects whether the order is zero.

## Fermat cones in every dimension at least two

Let \(d\ge4\), \(m=d-2\), \(f=\sum_{i=1}^d x_i^d\), and
\(X=(f=0)\subset\mathbb P^{d-1}\). Work over a finite field at
**every** prime \(p\nmid d\). The partials have no common projective
zero. Adjunction gives trivial canonical class and the hypersurface
sequence gives vanishing intermediate coherent cohomology and
\(H^m(X,\mathcal O_X)\simeq H^{d-1}(\mathbb P^{d-1},\mathcal O(-d))\)
of dimension one. Over the algebraic closure, the Artin–Mazur formal
group has height one for \(p\equiv1\bmod d\) and infinite height otherwise
by [van der Geer and Katsura, Theorem 5.1](sources/van-der-geer-katsura-2003.pdf).
Their Theorem 2.1 detects height one by nonzero Frobenius on the first
Witt cohomology group in degree \(m\), exactly the coherent line above
since \(W_1\mathcal O_X=\mathcal O_X\). Nonvanishing can be checked
after this field extension.

Write \(p=qd+r\) with \(1\le r<d\), and \(M=\prod x_i\).
In the chart fixing the coefficient of \(x_1^d\), write \(F=f+U\)
with an independent parameter for every other degree-\(d\) monomial
in \(U\). This is the space of embedded hypersurfaces near \(X\).
The Hasse section in this chart is
\[
 [M^{p-1}] F^{p-1}.
\]
Indeed the Frobenius pullback of the hypersurface sequence uses
\(F^p\), so comparison to the original sequence multiplies by
\(F^{p-1}\) on the negative twist. Of the terms of
\(F^{p-1}/M^p\) only the multiple of \(1/M\) survives in top
Čech cohomology, as in [Bhatt–Singh, §4](sources/bhatt-singh-1307.1171v2.pdf).
Every contribution with \(j\) parameter factors can use at most
\(q\) original copies of each \(x_i^d\). Thus \(p-1-j\le dq\).
Conversely along \(U=sM\) the coefficient of \(s^{r-1}\) is
\[
 \frac{(p-1)!}{(q!)^d(r-1)!}\ne0\pmod p .
\]
This proves order **exactly \(r-1\)** on the full embedded deformation
space. The one-parameter computation by itself would give only an upper
bound.

For \(n=d-1,\ p>d,\ p\ge n^2-n-1\), Bhatt–Singh, Theorem 4.1
therefore gives \(1-(r-1)/p\) at the vertex. The partials generate
a primary ideal at the origin as required there. For the entire range
of good primes [Hernández, Corollary 3.5](sources/hernandez-1112.2425v1.pdf)
gives the exact answer
\[
 \alpha=\operatorname{fpt}_{0}(f)=
 \begin{cases}
 1-(r-1)/p & p>d,\\
 p^{-\ell}& p^\ell<d<p^{\ell+1},\quad \ell\ge1 .
 \end{cases}
\]
In particular \(\alpha=1\) precisely at height one. The order formula
\(\alpha=1-(r-1)/p\) holds exactly when \(p^2>d\) among good primes.
Indeed for \(p<d\) its right side is \(1/p\), which agrees only for
\(\ell=1\). For instance \(d=5,\ p=2\) gives order one and threshold
\(1/4\). For \(d=4,\ p\equiv3\bmod4\) the quartic K3 cone has
threshold \(1-2/p\), including \(p=3\).

## First jump and comparison for the Fermat family

Write \(\mathfrak m=(x_1,\ldots,x_d)\). The test ideal at the first
jump is \((f)\) if \(\alpha=1\), and is \(\mathfrak m\) for \(p>d\)
and \(\alpha<1\) by [Hernández, Theorem 3.3](sources/hernandez-1112.2425v1.pdf)
since the reciprocal exponents sum to one. For \(p<d\) put \(Q=p^\ell\)
as above. Lemma 1.7 and Definition 1.3 there give
\[
 \tau(f^{1/Q})=(f)^{[1/Q]}=(x_i^{\lfloor d/Q\rfloor}:1\le i\le d).
\]
Indeed \(x_i^d=(x_i^{\lfloor d/Q\rfloor})^Q x_i^{d\bmod Q}\)
and the residual monomials are distinct basis elements since \(p\nmid d\).
Away from the vertex the cone divisor is smooth.

Over characteristic zero blowing up the vertex resolves the cone,
with exceptional discrepancy \(d-1\) and multiplicity \(d\). As for the
cubic, the multiplier ideal is \((f^{\lfloor t\rfloor})\) for all
\(t\ge0\). For each good prime, simultaneous agreement of its reduction
with all test ideals holds exactly for \(p\equiv1\bmod d\). Use
[principal Skoda](https://arxiv.org/pdf/0706.1124v3) from the unit
interval when \(\alpha=1\). Otherwise the first jump already gives a
proper ideal below one. This is a comparison for the stated cones only.
