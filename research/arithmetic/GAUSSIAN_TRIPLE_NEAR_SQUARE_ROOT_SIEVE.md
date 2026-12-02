# The consecutive Gaussian triple and the sieve cutoff

Let \(b(n)\) indicate positive sums of two integral squares and let \(K\)
be the Landau–Ramanujan constant. For the triple at \((0,1,2)\) the
predicted coefficient on \(X/(\log X)^{3/2}\) is
\[
 C_{012}=\frac K4\prod_{p\equiv3\bmod4}
                   \left(1-\frac{2}{p(p-1)}\right).
\]
Cochrane and Dressler prove an upper bound of that order. The coefficient
is the example in Freiberg–Kurlberg–Rosenzweig, §2.2. The
[fixed-shift model theorem](FIXED_SHIFT_MULTIPLICATIVE_MODELS.md)
gives the same coefficient for the arithmetic model, and a separate
reduction to a centered cubic. This note gives a direct large-prime
comparison for the actual count and two sufficient pair-distribution
estimates, one for the lower bound and one for the exact coefficient.
[Cochrane–Dressler, pp. 301–304](https://www.math.ksu.edu/~cochrane/research/sumsquare.pdf)
· [Freiberg–Kurlberg–Rosenzweig, Conjecture 1.1 and §2.2](https://arxiv.org/abs/1701.01157)

## Large inert primes

For \(t>0\), let
\[
 b_z(t)=\mathbf 1_{\operatorname{oddpart}(t)\equiv1\bmod4}
        \prod_{\substack{p\le z\\p\equiv3\bmod4}}
                         \mathbf1_{2\mid v_p(t)} .
\]
Every Gaussian norm satisfies \(b_z(t)=1\). If a value passes this test but
fails to be a norm, its inert prime factors above \(z\) have positive even
total multiplicity. For \(z^3>t\), the failing value therefore has exactly
two distinct inert primes above \(z\), each with exponent one. This is the
same parity mechanism used by Kurlberg, Lester and Rosenzweig to bound the
sieve tail in a Gaussian-prime almost-prime problem. The count below uses
the other shifted norm slots to supply the required upper-sieve factors.
[Kurlberg–Lester–Rosenzweig, Lemma 2.4 and §2.3](https://arxiv.org/abs/1910.04262)

**Theorem (Gaussian cutoff tail).** Fix \(k\ge1\) and pairwise distinct
integer shifts \(h_1,\ldots,h_k\). Put \(L=\log X\) and \(H=3X/z^2\).
For \(X^{2/5}\le z\le\sqrt{3X}\) and all sufficiently large \(X\),
\[
 0\le \sum_{X<n\le2X}
       \left(\prod_i b_z(n+h_i)-\prod_i b(n+h_i)\right)
 \ll_{\mathbf h} \frac{X(\log(3H))^{3/2}}{L^{(k+3)/2}}+X^{5/8}.
 \tag{1}
\]
In particular \(z=\sqrt X/(\log X)^B\), with fixed \(B>0\), changes the
count by \(O_{\mathbf h,B}(X(\log\log X)^{3/2}/L^{(k+3)/2})\).
The same bound applies if only a subset of the slots is truncated.

**Proof.** For sufficiently large \(X\) every shifted argument is positive
and at most \(3X\). On a counted discrepancy choose one failing slot \(i\).
Write \(n+h_i=mpq\) with inert primes \(z<p<q\), \(b(m)=1\),
\(m\le H\), and \(p\le\sqrt{3X/m}\). Then \(q\) lies in an interval of
length at most \(X/(mp)+1\). For the upper bound keep the primality of
\(q\) and the absence of valuation one at small inert primes in the
other \(k-1\) slots \(mpq+h_j-h_i\).

Use the fixed-dimensional upper sieve at primes \(\ell\le X^{1/1000}\),
omitting \(\ell\le2k+2\) and primes dividing any shift difference. These
primes are smaller than \(p\) and \(q\). If \(\ell\nmid m\), the
primality test excludes \(q=0\bmod\ell\). At an inert \(\ell\), each other
slot excludes the \(\ell-1\) classes of valuation one modulo \(\ell^2\)
above its distinct nonzero root. Thus the excluded proportion is
\[
 \frac{1}{\ell}+
          (k-1)\mathbf1_{\ell\equiv3\bmod4}\frac{\ell-1}{\ell^2}.
\]
If \(\ell\mid m\), all other slots are units and only the primality
test remains. The densities are bounded away from one and are
\(O_k(1/\ell)\), which gives the upper dimension condition. In a
squarefree sieve atom \(d\), the Chinese remainder theorem bounds the
error by \(k^{\omega(d)}d\), since a prime contributes at most \(k\ell\)
classes modulo \(\ell^2\).

Richert's Theorem 11.7 at divisor level \(X^{1/100}\) gives a bounded
upper sieve factor, since the ratio of logarithms of level and cutoff
is ten. Its weighted remainder
\(\sum_{d\le X^{1/100}}(3k)^{\omega(d)}d\) is \(O_k(X^{1/40})\).
By Mertens in fixed progressions the unmodified density product is
\(\asymp_{\mathbf h} L^{-(k+1)/2}\). Restoring the changes at \(\ell\mid m\)
costs at most \(J(m)=\prod_{\ell\mid m,\ \ell\equiv3\bmod4}(1+C_k/\ell)\)
for a fixed \(C_k\). The number of \(q\) for each \(m,p\) is therefore
\[
 \ll_{\mathbf h}\frac{X}{mp\,L^{(k+1)/2}}J(m)+X^{1/40}.
\]
[Richert, Theorem 11.7](sources/richert-sieve-methods-1976.pdf)

Chebyshev's bound on the number of primes in consecutive doubling
intervals from \(z\) to \(\sqrt{3X/m}\) gives
\(\sum_p1/p\ll\log(3H)/L\), uniformly in \(m\). Also
\(\sum_{m\le H} b(m)J(m)/m\ll_k \sqrt{\log(3H)}\). Indeed, bound the sum
by its positive Euler product over primes up to \(H\). The split primes
give the square root of a logarithm by Mertens, the prime \(2\) gives a
bounded factor, and at each inert prime the even positive exponents
give an Euler factor \(1+O_k(\ell^{-2})\), including the multiplier
\(1+C_k/\ell\). Finally the number of \((m,p)\) used in the remainders is
\(O(\sqrt X\sum_{m\le H}m^{-1/2})=O(\sqrt{XH})\).
Since \(H\le3X^{1/5}\), the accumulated remainder is \(O(X^{5/8})\).
Sum over the finitely many choices of \(i\) to obtain (1). For a mixture
of actual and truncated slots, the comparison is pointwise bounded by
the one with every slot truncated. \(\square\)

For the consecutive triple, (1) shows that the asymptotic for the
actual indicators is equivalent to the corresponding \(b_z\)-asymptotic
on the dyadic range at \(z=\sqrt X/(\log X)^B\). The model at the much
smaller cutoff \(\exp((\log X)^{2/5})\) has a different normalization.
Here the high-cutoff weight is the raw indicator \(b_z\).

The cutoff already matters for the coefficient of a single slot.
For \(z=\sqrt X/(\log X)^B\), (1) and Landau's theorem give
\(\sum_{X<n\le2X}b_z(n)\sim KX/\sqrt L\). Multiplying the marginal Haar
masses would give \(\tfrac12\prod_{p\le z,\ p\equiv3\bmod4}p/(p+1)\).
By the Selberg–Delange normalization and Mertens this is asymptotic to
\(K\sqrt{\pi}e^{-\gamma/2}/(2\sqrt{\log z})\), where \(\gamma\) is Euler's
constant. At this cutoff the latter coefficient differs from the actual
one by the factor \(\sqrt{\pi/(2e^\gamma)}\).
[Marginal constant normalization](MULTIPLICATIVE_HARDY_LITTLEWOOD.md#1-euler-indicators-and-density-constants)

## A lower bound from distribution of one Gaussian pair

Write \(\mathcal P=\{p:p\equiv3\bmod4\}\). For squarefree \(d\) supported
on \(\mathcal P\), let
\[
 A_d(X)=\sum_{\substack{X<n\le2X\\ n\equiv0\bmod 8\\d\mid(n+2)/2}}
                         b(n)b(n+1),\qquad
 g(d)=\prod_{p\mid d}\frac{p+1}{p(p-1)} .
\]
The [fixed-progression Gaussian pair comparison](FIXED_SHIFT_MULTIPLICATIVE_MODELS.md#two-sparse-slots-with-dense-restrictions)
under its ZF and G inputs gives \(A_d(X)\sim g(d)X/(8L)\) for every fixed
\(d\). Indeed the dyadic norm condition on \(n\in8\mathbb Z_2\) has mass
\(1/16\) for the pair, as \(n+1\) is automatically \(1\bmod4\) and half of
\(8\mathbb Z_2\) satisfies the condition on \(n\). This is one quarter of
the unrestricted dyadic pair mass \(1/4\). At an inert \(p\), the class
\(n\equiv-2\bmod p\) makes both pair arguments units, so its mass is
\(1/p\) against the full pair mass \((p-1)/(p+1)\).

**Corollary (conditional lower bound below level one-half).**
There is an absolute \(\delta_0>0\) with the following property.
Assume \(A_1(X)\sim X/(8L)\).
For some fixed \(0<\delta<\delta_0\), take
\(D=X^{1/2-\delta}\), \(z=X^{1/2-2\delta}\), and lower weights
\(\lambda_d^-\) of level \(D\) from Iwaniec's half-dimensional sieve
at cutoff \(z\). If
\[
 \sum_{\substack{d\le D\\d\mid\prod_{p\in\mathcal P,\ p\le z}p}}
      \lambda_d^-\bigl(A_d(X)-g(d)A_1(X)\bigr)=o(X/L^{3/2}),
 \tag{2}
\]
then \(\sum_{X<n\le2X}b(n)b(n+1)b(n+2)\gg_\delta X/L^{3/2}\).
A bound of \(o(X/L^{3/2})\) for the sum of absolute remainders also
suffices because \(|\lambda_d^-|\le1\).

**Proof.** The product \(\prod_{p\in\mathcal P,\ w\le p\le z}(1-g(p))^{-1}\)
has dimension \(1/2\), with multiplicative error \(1+O(1/\log w)\),
by fixed-progression Mertens and \(g(p)=1/p+O(p^{-2})\). Also \(g(p)<1\)
for every \(p\) including \(3\). Put \(s=\log D/\log z\).
Iwaniec's lower sieve gives a main term \(A_1(X)V(z)(f_{1/2}(s)+o(1))\),
where \(V(z)=\prod_{p\in\mathcal P,\ p\le z}(1-g(p))\asymp L^{-1/2}\)
uniformly for \(\delta\) in a fixed small interval. Here \(f_{1/2}\)
denotes the normalized lower sifting function. The formula in Iwaniec's
Lemma 7 for \(1<s\le3\) gives
\[
 f_{1/2}(s)=\sqrt{\frac{e^\gamma}{\pi s}}
                       \int_1^s\frac{dt}{\sqrt{t(t-1)}}.
\]
Thus \(f_{1/2}(s)\gg\sqrt\delta\), since
\(s-1=\delta/(1/2-2\delta)\). The pointwise lower weights count the
pair starts with no inert prime up to \(z\) in \((n+2)/2\)
from below. Condition (2) yields a lower bound
\(c\sqrt\delta\,X/L^{3/2}+o(X/L^{3/2})\) for these starts, with \(c>0\)
independent of small \(\delta\).
[Iwaniec, Theorem 1, (3.5)–(3.6), and Lemmas 7 and 17](sources/iwaniec-half-dimensional-sieve-1976.pdf)

For each retained start \((n+2)/2\equiv1\bmod4\), so the third slot
passes the \(b_z\) test. If it fails to be a norm, it belongs to the
discrepancy bounded in (1). For \(k=3\) that bound costs
\(O(\delta^{3/2}X/L^{3/2})+o(X/L^{3/2})\). Choose \(\delta_0\) small
enough that this cost is less than half the lower main term and
\(z\ge X^{2/5}\). \(\square\)

The pending estimate in this approach is the signed remainder (2) on
the Gaussian pair in the inert progressions \(n\equiv-2\bmod d\).
Fixed-\(d\) asymptotics leave (2) open. Even that estimate supplies a
lower bound through the half-dimensional sieve, while the conjectural
coefficient requires an asymptotic for the high-cutoff count in (1)
or a separate comparison at the same accuracy.

## The coefficient from asymptotic half-dimensional sieving

Extend \(A_d(X)\) to all integers supported on \(\mathcal P\) by the same
divisibility condition and extend \(g\) multiplicatively by
\(g(p^a)=(p+1)/(p^a(p-1))\) for \(a\ge1\). The progression
\(n\equiv-2\bmod p^a\) still forces both pair slots to be units, so its
Haar mass is \(p^{-a}\) against the full pair mass \((p-1)/(p+1)\).

**Corollary (conditional leading coefficient).** Assume
\(A_1(X)\sim X/(8L)\). If for each sufficiently small fixed
\(\varepsilon>0\) the pair satisfies
\[
 \sum_{\substack{d\le X^{1-\varepsilon}\\ p\mid d\Rightarrow p\in\mathcal P}}
             |A_d(X)-g(d)A_1(X)|=o_\varepsilon(X/L^{3/2}),
 \tag{3}
\]
then the consecutive Gaussian triple count on \(X<n\le2X\) is
\(\sim C_{012}X/L^{3/2}\).

**Proof.** Apply Iwaniec's Theorem 4, using the finite set of
odd integers \(u=(n+2)/2\) coming from the pair starts counted by \(A_1\).
The map is injective and every \(u\equiv1\bmod4\). Every Gaussian triple
has \(n\equiv0\bmod8\): odd \(n\) would give two odd norms differing by
two, even \(n\) forces \(n\equiv0\bmod4\) by \(n+1\), and the odd part
of \(n+2\) then forces \(n\equiv0\bmod8\). Since \(b(2u)=b(u)\), the
theorem's norm count on this set is exactly the triple count.

The sieve main-mass parameter is \(A_1(X)\), and the maximum \(M\) of
the set lies between \(X/2\) and \(X+1\). The multiplicative sieve
weight is \(\omega(p^a)=p^a g(p^a)=(p+1)/(p-1)\) on \(\mathcal P\)
and zero elsewhere, with \(0\le\omega(p)<p\). The two logarithmic
density sums in the theorem differ from
\(\sum_{p\in\mathcal P}\log p/p\) on every prime interval by bounded
amounts, giving dimension \(1/2\) with fixed constants. The
prime-power weights are constant in \(a\) as required. The proof in
§9 partitions by inert square part and uses remainders for the
resulting original moduli through \(M/Q\). Assumption (3) includes
these prime-power moduli.
[Iwaniec, Theorem 4, p. 72 and proof §9](sources/iwaniec-half-dimensional-sieve-1976.pdf)

Take \(Q=X^{2\varepsilon}\) with \(\varepsilon<1/16\). Then \(Q^8<M\)
for large \(X\) and \(M/Q\le X^{1-\varepsilon}\). The theorem's
absolute error \(O(M/Q)\) is negligible, and (3) pays its summed
remainder. Its remaining relative error is
\(O(\varepsilon^\gamma)+o_\varepsilon(1)\) for an absolute
\(\gamma>0\). The main term is
\[
 \frac{\sqrt2\,A_1(X)}{\sqrt{\log M}}
       \prod_{p\in\mathcal P}(1-p^{-2})^{-1/2}
                   \left(1+\frac{1-\omega(p)}p\right).
\]
The two prime factors combine to give \(2K\prod_{p\in\mathcal P}
(1-2/[p(p-1)])\) including the prefactor \(\sqrt2\). Substituting
the pair mass gives \(C_{012}\). Let \(X\) tend to infinity and then
\(\varepsilon\) tend to zero. \(\square\)
