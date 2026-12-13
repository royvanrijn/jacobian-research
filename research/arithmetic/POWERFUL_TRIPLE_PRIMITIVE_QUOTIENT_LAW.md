# Quantitative law of the primitive quotient of a full triple

Use the fixed orders at least six and admissible truncations of the
[full-triple expansion](POWERFUL_TRIPLES_COMMON_DIVISOR_BOUND.md#unrestricted-ratios-from-six-onwards).
Write \(M=\max(s_A,s_B,s_C)\), and let \(q=(u,v,w)\) run over
ordered positive primitive triples \(u+v=w\). Let \(a_q(X)\) count the
triples with quotient \(q\) after division by their common divisor.
The total count is \(A(X)=\sum_q a_q(X)\).

## Summation in total variation

For every admissible truncation \(J\), define
\[
 \mu_j(q)=b_j(\operatorname{rad}(uvw))\,w^{-1/(M+j)}
             \sum_{f\ {\rm allowed}} f^{-1/(M+j)}
 \qquad(0\le j\le J),
\]
using the same factors as in formula (PC). The sign of \(\mu_j(q)\)
is \((-1)^j\), and \(\sum_q \mu_j(q)=C_{\boldsymbol s,j}\).
In fact
\[
 \sum_q\left|a_q(X)-\sum_{j=0}^J
            \mu_j(q) X^{1/(M+j)}\right|
 \ll_{\boldsymbol s,J,\varepsilon} X^{1/(M+J+1)+\varepsilon}.
\]
To see this, apply the coprimality-uniform single-integer expansion
separately to each allowed \(f\) and each \(q\). Its pointwise remainder
is bounded by
\[
  O_{\boldsymbol s,J,\sigma}
     \left(2^{(J+1)\omega(\operatorname{rad}(uvw))}
                      (X/(wf))^\sigma\right)
\]
for \(\sigma>1/(M+J+1)\) sufficiently close to that endpoint.
The [dyadic estimate for summing the common factors](POWERFUL_TRIPLES_COMMON_DIVISOR_BOUND.md#unrestricted-ratios-from-six-onwards)
proves that the sum of these majorants is \(O(X^\sigma)\).
The triangle inequality applies before any sum over quotients.

In particular \(C_{\boldsymbol s,0}>0\), and the quotient of a
uniformly chosen ordered full triple with \(c\le X\) has law
\(\mathbb P_X(q)=a_q(X)/A(X)\). Its limiting distribution is
\(\mathbb P_\infty(q)=\mu_0(q)/C_{\boldsymbol s,0}\), with
\[
 \|\mathbb P_X-\mathbb P_\infty\|_{\rm TV}
 \ll_{\boldsymbol s,\varepsilon} X^{-1/(M(M+1))+\varepsilon}.
\]
Indeed the \(J=0\) remainder is bounded in \(\ell^1\) by
\(O(X^{1/(M+1)+\varepsilon})\), the scalar normalizing error has the
same bound, and \(A(X)\asymp_{\boldsymbol s}X^{1/M}\).

## Uniform tail in the primitive height

The dyadic summability proof has a fixed negative exponent of the
height scale \(W\), uniformly over the boxes of radicals, simple-prime
products and exact repair costs. Consequently, restricting the majorant sum
to \(w>Y\) gives \(O_{\boldsymbol s,J,\sigma}(Y^{-\delta})\) times
\(X^\sigma\) for some \(\delta>0\). The same tail estimate holds for the
coefficient sums since \(1/(M+j)>\sigma\). With \(J=0\) and
\(A(X)\asymp X^{1/M}\) this gives
\[
 \mathbb P_X(w>Y)+\mathbb P_\infty(w>Y)
       \ll_{\boldsymbol s} Y^{-\delta}
\]
uniformly for all sufficiently large \(X\) and \(Y\ge1\).

## The first correction and the four-full event

Use also the [lower-order ranges](POWERFUL_TRIPLES_COMMON_DIVISOR_BOUND.md#fourth-moments-and-lower-orders).
For every admissible two-term expansion write \(\Delta=1/(M(M+1))\).
[Corollary 7.1](../../unpublished/powerful-triple-asymptotics/paper.pdf#page=8)
gives
\[
 \|\mathbb P_X-\mathbb P_\infty\|_{\rm TV}
 \sim \tfrac12\|\mu_1/C_0-C_1\mu_0/C_0^2\|_1 X^{-\Delta}.
\]
The coefficient is strictly positive. Uniformly under omission of primes
from the Euler products, \(|\mu_1(q)|/\mu_0(q)\gg_{M,\varepsilon}
w^{\Delta-\varepsilon}\), so the two measures cannot be proportional.
This includes all orders at least six, giving \(\Delta=1/42\) for
\((6,6,6)\) and \(\Delta=1/10100\) for \((6,6,100)\).

For \((4,4,4)\), let \(E\) mean that the quotient after gcd division
is still four-full, equivalently \(D(q)=1\). This set of primitive
quotients is finite because \(\operatorname{rad}(uvw)\le w^{3/4}\)
and strict subunit radical budgets give only finitely many exceptions.
For each such quotient the allowed multipliers are exactly the four-full
integers, since every prime misses at least two quotient entries.
Hence the exact numerator of the probability is
\(\sum_{q\in E} B_4(X/w;1)\), in the notation of Lemma 4.1.
Using that lemma and Theorem 6.1 gives
\[
 \mathbb P_X(E)=
 \frac{b_0(1)}{C_{(4,4,4),0}}\sum_{q\in E}w^{-1/4}
 + O_\varepsilon(X^{-1/84+\varepsilon}).
\]
The limit is positive if and only if the
[existence question in Erdős #939](ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md)
has a positive answer. By contrast the probability that the original
triple has gcd one is \(O(X^{-1/4})\), since its numerator is bounded
by \(|E|\). The unrestricted leading term already receives a positive
contribution from \(1+1=2\), which lies outside \(E\).
