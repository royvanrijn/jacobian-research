# Approximate positive returns and prime-square dilations in Erdős #675

Let \(E\) be the positive sums of two integral squares and
\(A_N=E\cap[1,N]\). Throughout, a shift \(t\) is a **positive**
integer. Define
\[
 B_N(t)=\#\{a\in A_N:t+a\notin E\}.
\]
Only the original positive positions are tested. For \(M\ge2\) put
\[
 \mathcal P_M(t)=\{p\equiv3\bmod8:\ p\text{ prime},
                      \ t+p^2a\in E\ \text{for every }a\in A_M\},
 \qquad
 S_M(t,Y)=\sum_{\substack{p\le Y\\p\in\mathcal P_M(t)}}\frac1p .
\]
This varies the offsets by a common square, keeping the shift fixed.

**Theorem (two criteria for exact returns).** The following are equivalent.

1. For every \(N\) some \(t\) gives the [full return (T.1)](ERDOS_675_TRANSLATION_PATTERNS.md#1-the-actual-prior-proof-and-the-problems-quantifiers)
   for \(E\), including the missing positions.
2. There are \(N\to\infty\) and shifts \(t=t_N\) with
   \(B_N(t)=o(\sqrt{N/\log N})\).
3. For each fixed \(M\ge2\), writing \(D=\lfloor\sqrt{M/2}\rfloor\),
   \[
     \limsup_{Y\to\infty}
       \left(\sup_{t\ge1} S_M(t,Y)
                     -\frac{\log\log\log Y}{2D}\right)=+\infty .    \tag{1}
   \]

If a single \(A_M\) has no positive translate into \(E\), then for
**every** \(t\) and all sufficiently large \(N,Y\) we have
\[
 B_N(t)\gg_M\sqrt{N/\log N},\qquad
 S_M(t,Y)\le\frac{\log\log\log Y}{2D}+O_M(1).                       \tag{2}
\]
In the other direction, full returns give the entire available mass in
(1), \(\frac14\log\log Y+O(1)\), by taking a return through \(MY^2\)
and using [Williams, Theorem 1](sources/williams-mertens-ap-1974.pdf).
The shift may depend on \(Y,M\). No bounded-height claim about this
shift is intended.

The [fixed tuple lower bound](HEIMRATH_GAUSSIAN_FIXED_TRIPLES.md#the-fixed-correlation-route-to-erdos-675)
would count starts with all the prescribed positive positions. Here we
need no multiplicity of starts at a given length. The two criteria above
are still open. In particular a correlation averaged over independent
shifts does not supply (1).

## Recovering the missing positions

It suffices that every \(A_M\) have a positive translate into \(E\).
Indeed the [forced valuation bound](ERDOS_675_TRANSLATION_PATTERNS.md#forced-prime-divisors-of-a-return)
uses only the positive positions. For fixed inert \(p\equiv3\bmod4\)
and fixed \(k\), it forces \(p^k\mid t\) for any such translate
once \(M\) is sufficiently large. For each \(a\le N\) outside \(E\)
choose an inert \(p\) with \(v_p(a)\) odd and take \(k=v_p(a)+1\).
There are finitely many requirements. A positive translate through a
sufficiently large \(M\ge N\) then has
\(v_p(t+a)=v_p(a)\) at each chosen witness. This proves the full
return through \(N\).

The divisibility argument below uses the same local obstruction as
[Liu, Lemmas 6 and 7](https://leon2k2k2k.github.io/assets/pdf/erdos/erdos675a.pdf).
We count many distinct witnesses when an inert prime power is missing.

## Allowing errors among the positives

Fix \(M\) and suppose that \(A_M\) has no positive translate into \(E\).
First consider any inert prime power \(p^r\le N^{1/10}\), \(r\ge1\),
for which \(p^{2r}\nmid t\). Put \(v=v_p(t)<2r\). There is a pair
of residue classes for \(x,y\bmod p^{2r}\) forcing
\(v_p(t+x^2+y^2)\) odd.

* If \(v\) is odd take both classes zero.
* If \(v=2j\), choose \(u,w\) with
  \(u^2+w^2\equiv p-t/p^{2j}\pmod{p^2}\). The target is a unit.
  The two sets of squares and the target minus squares modulo \(p\)
  intersect by cardinality, and a nonzero coordinate permits lifting
  by changing it by a multiple of \(p\). Take
  \((x,y)\equiv p^j(u,w)\pmod{p^{2r}}\). The valuation is \(2j+1\)
  since \(2r-j\ge2\).

In the positive box \(x,y\le\sqrt{N/2}\) these classes give
\(\gg N/p^{4r}\ge N^{3/5}\) pairs, up to an absolute constant.
Each integer \(a=x^2+y^2\) occurs \(O_\epsilon(N^\epsilon)\)
times by Gaussian unique factorization. Indeed there are at most
\(4\prod_{\ell^e\Vert a}(e+1)\) choices by distributing split
factors between conjugates. For \(\ell\ge2^{1/\epsilon}\) one has
\(e+1\le\ell^{\epsilon e}\), and smaller primes cost a fixed
additional factor. Taking \(\epsilon=1/20\) proves
\(B_N(t)\gg N^{11/20}\) in this case.

We may therefore suppose that \(p^{2r}\mid t\) for **every** inert
prime power \(p^r\le N^{1/10}\). Write \(V=\sqrt{N/M}\). There are
\[
 \gg_M\sqrt{N/\log N}
 \quad\text{squarefree }d\in[V/2,V]\text{ composed of inert primes }
                  \le N^{1/10}.                                  \tag{3}
\]
Here are details to keep the logarithmic factor. Choose a squarefree
\(w\le N^{1/200}\) supported on inert primes up to \(N^{1/1000}\).
The sum of \(1/w\) over these choices is \(\gg\sqrt{\log N}\).
Without the size restriction the product is
\(\prod(1+1/p)\asymp\sqrt{\log N}\) by Williams. Under the normalized
product weights the mean of \(\log w\) is
\(\sum(\log p)/(p+1)\le (\log N)/1000+O(1)\), even summing over
all primes in range. Markov's inequality proves the assertion.
Here and below the fixed-progression prime estimates follow from
[Green, Proposition 4.2 (4.4)](sources/green-roth-primes-2005.pdf)
and partial summation, with moduli one and four.

Next choose five distinct inert primes from
\([N^{0.081},N^{0.083}]\). Their ordered products have reciprocal
sum bounded below by a positive constant, by Mertens in progressions
and the negligible contribution of repeats. Let \(u\) be such a product
times \(w\). The interval \([V/(2u),V/u]\) has endpoints between
\(N^{0.079}\) and \(N^{0.096}\) for large \(N\), since
\(N^{0.405}\le u\le N^{0.420}\). The prime number theorem modulo
four gives \(\gg V/(u\log N)\) inert choices there even after removing
the five primes. Multiplying \(u\) by this sixth prime produces \(d\).
The small part \(w\) is recoverable and there are at most \(6!\)
orders for the other factors. Summation gives (3).

For every such \(d\), \(d^2\mid t\). Apply failure at \(M\) to the
positive shift \(t/d^2\). Some \(a\in A_M\) has \(t/d^2+a\notin E\).
Multiplication by a square preserves membership in \(E\) in both
directions, so \(d^2a\in A_N\) is missed by \(t\).
Each missed integer arises for at most \(|A_M|\) choices of \(d\),
since fixing \(a\) determines \(d\). This proves the first bound of
(2), hence the implication from condition 2 to condition 1.

## Counting successful prime-square dilations

Fix \(M,t\) and write \(\mathcal P=\mathcal P_M(t)\). Define
\[
 \mathcal B=\{p\in\mathcal P:p\nmid t,\ p>4D+4\},\qquad
 H(y)=\sum_{p\le y,\ p\in\mathcal B}1/p .
\]
We prove the bound for \(H\) without assuming failure of recurrence.
A prime of \(\mathcal P\) dividing \(t\) must have \(p^2\mid t\),
by the test at \(a=1\). Then \(t/p^2\) translates \(A_M\) into \(E\).
Thus if \(M\) fails, \(S_M(t,y)=H(y)+O_M(1)\).

For each \(p\in\mathcal B\) choose \(g\in\{1,2\}\) so that \(-t/g\)
is a nonzero square modulo \(p\), possible since \((2/p)=-1\).
All \(g j^2\) with \(1\le j\le D\) belong to \(A_M\). A successful
prime \(q\) must avoid valuation one at \(p\) in
\[
                          t+g j^2 q^2 .
\]
As congruences in \(q\) modulo \(p\) the roots are \(2D\) distinct
units, since \(p>2D\). Each has exactly one lift modulo \(p^2\)
that is still a root. Consequently \(2D(p-1)\) unit classes modulo
\(p^2\) are forbidden.

For large \(x\) put \(z=x^{1/20}\). Sieve the integers in \((x,2x]\)
at every prime \(p<z\), forbidding zero modulo \(p\) to retain primes,
and at \(p\in\mathcal B\) forbid the additional unit classes just found.
The removed proportion is
\[
 \beta_p=1/p+\mathbf1_{\mathcal B}(p)\,2D(p-1)/p^2 .
\]
These proportions are bounded away from one and
\(p\beta_p\le1+2D\). The dimension condition (11.4) of
[Richert, Theorem 11.1](sources/richert-sieve-methods-1976.pdf)
holds with \(\kappa=1+2D\) by
\(\sum_{p<z}(\log p)/p=\log z+O(1)\).
To use the divisibility formulation, attach to each integer the
product of the primes at which it is forbidden, counting with
multiplicity in the resulting sequence. For squarefree \(d\) supported
on the sieving primes the remainder is at most
\((1+2D)^{\omega(d)}d\) by CRT modulo \(d^2\). Thus the weighted
remainder up to \(z^2\) is
\(O_M(z^4(\log z)^{O_M(1)})\), by bounding the sum of
\(C^{\omega(d)}/d\) by its Euler product for fixed \(C\).
The main product is exactly
\[
 \prod_{p<z}(1-1/p)\prod_{p<z,\ p\in\mathcal B}(1-2D/p).
\]
Since \(H(2x)-H(z)=O(1)\) by Mertens, the upper sieve gives
\[
 H(2x)-H(x)\ll_M\frac{\exp(-2D H(2x))}{\log x}+x^{-1/2}.
\]
The possible prime equal to \(z\) costs a bounded factor.
Multiply by \(2D\exp(2D H(2x))\), which is at most a fixed power
of \(\log x\) times a constant. The mean value theorem gives
\[
           \exp(2D H(2x))-\exp(2D H(x))\ll_M 1/\log x .
\]
Summing over dyads gives \(\exp(2D H(Y))\ll_M\log\log Y\), uniformly
in \(t\). This proves the second bound of (2) and completes the
equivalence.

The sieve also separates the possible witnesses in (1). All but at
most \((2D)^{-1}\log\log\log Y+O_M(1)\) of the reciprocal mass must
come from primes with \(p^2\mid t\). A single such success suffices
for a positive translate at length \(M\). Proving the excess in (1)
for every \(M\) remains the arithmetic difficulty.

## Allowing a vanishing fraction of misses on a split-prime progression

**Proposition (split progression criterion).** Fix any \(0<\eta<1\). Put \(k=|A_N|\) and
\[
 Q_{N,\eta}=\prod_{\substack{p\le N^\eta\\p\equiv1\bmod4}}p
\]
over primes. Full recurrence is equivalent to finding \(N\to\infty\)
and \(t\ge1\) with \(Q_{N,\eta}\mid t\) and \(B_N(t)=o(k)\).

The forward implication follows from
[ModularReturn](ERDOS_675_TRANSLATION_PATTERNS.md#4-returns-on-any-prescribed-modulus).
Conversely, if \(A_M\) has no positive translate into \(E\), then
\[
 |A_M| B_N(t)\ \ge\ \#\{d\le N/M:d\mid t,\ d\in E\}.
\]
Indeed \(t/d\) misses some \(a\in A_M\). Multiplying by \(d\)
preserves every inert valuation parity, so \(t\) misses \(da\).
Fixing \(a\) and \(da\) determines \(d\).

There are \(\gg_{\eta,M}N/\sqrt{\log N}\) such \(d\) dividing \(Q_{N,\eta}\).
Choose an integer \(r>2/\eta\) and squarefree \(w\le N^{1/(10r)}\)
supported on split primes up to \(N^{1/(100r)}\). As in (3),
\(\sum_w1/w\gg_r\sqrt{\log N}\) by Mertens and Markov. Multiply \(w\)
by \(r-1\) distinct split primes in
\([N^{1/r-1/(10r^2)},N^{1/r}]\) to form \(u\). Their ordered products
have reciprocal sum \(\gg_r1\) by Mertens. A last distinct split prime
in \([N/(2Mu),N/(Mu)]\) has \(\gg_{r,M}N/(u\log N)\) choices by the
prime number theorem modulo four. This interval lies between
\(N^{0.8/r}\) and \(N^{1.2/r}\) for large \(N\). The small part \(w\)
is recoverable and there are at most \(r!\) possible orders. This proves
the count, contradicting \(B_N(t)=o(k)\) by the
[Gaussian counting asymptotic](HEIMRATH_POISSON_QUADRATIC_FORMS.md#bernays-counting-and-the-classgenus-comparison).
The argument recovering missing positions above now applies.

## How much weight can Chen's covering give to positive returns?

Write \(L=\log X,\ J=\log L,\ T=L/J\). We use the progression estimate
of [Chen, v1, Theorem 3, (4)](https://hexagonmath.org/pdf/2612.01536v1#page=2)
as an explicit hypothesis. For fixed \(0<\delta<1/10\), suppose
\(W\ge0\), with exceptional primes \(\mathcal H\) in
\((LJ^2,L^2]\) of reciprocal sum \(o(1)\), satisfies
\[
 \sum_{\substack{1\le t\le X\\t\equiv a\bmod R}}W(t)
 =\frac X R(1+O(e^{-TJ^{2/3}}))                                      \tag{4}
\]
uniformly for \(R\le X^{1-\delta}\) coprime to \(\mathcal H\) and
all classes \(a\). Chen's construction (17) targets up to
\(\lfloor(\log J)/1000\rfloor\lfloor\delta T/1000\rfloor\)
distinct labels \(s\in[1,LJ^2]\) by imposing \(q_s\parallel t-s\)
at distinct inert primes. The slot primes have the indicated size and
reciprocal sum by §§3, 5 and (22). Translating the argument of the weight by a fixed integer depending
on \(X\) preserves the estimate by the interval uniformity in Chen's
theorem. The weight \(W=1\) satisfies (4)
directly with no exceptional primes.

**Proposition (rarity of a fixed fraction of hits).** Suppose \(N\le LJ^2,\ N\to\infty\). Let \(Q=1\)
or \(Q_{N,\eta}\) as above, so \(Q=X^{o(1)}\). For any fixed \(0<\theta\le1\)
write \(\mathcal R=\{t:k-B_N(t)\ge\theta k\}\). Under (4), for some
\(c>0\) depending on \(\theta,\delta\),
\[
 \frac QX\sum_{\substack{1\le t\le X\\Q\mid t}}W(t)\mathbf1_{\mathcal R}(t)
 \ll \exp(-c\min(k,T)).                                             \tag{5}
\]
The same bound holds for the contribution with two represented neighbours
\[
 \frac {dQ}X\sum_{\substack{1\le m\le X/d\\Q\mid dm}}
 W(dm)\mathbf1_{\mathcal R}(dm)b(m)F_g(dm),                         \tag{6}
\]
uniformly for \(d=1\) or either family in the
[prime multiplier comparison](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#two-families-of-multipliers).
Here \(b=\mathbf1_E,\ g(z)=(z)_2\), with window \([1,H]\) for
\(H=O(\sqrt L)\). Constants may depend on the window bound and bands.
This is an absolute upper bound on (6), without normalization by the
total contribution of represented triples.

### A fixed fraction of prescribed hits

Fix \(A>3\), to be chosen large in terms of \(\theta\).
Use the inert primes \(p\in[L^3,L^A]\) as tests. Consider any probability
law on \(t\) giving each class modulo a product \(R\le X^{1/2}\) of
distinct test-prime squares probability
\[
 R^{-1}(1+O(e^{-TJ^{2/3}/2})).
\]
The law proportional to \(W\) on multiples of \(Q\) has this property by (4) and CRT.

For any \(s\) distinct sites in \(A_N\), all \(s\) hits require
avoiding \(p\parallel t+a\) at each site \(a\) for each test prime.
The forbidden proportion at \(p\) is \(u_p=s(p-1)/p^2\), since \(p>N\).
By Mertens, \(\lambda=\sum_p u_p=(\tfrac12\log(A/3)+o(1))s\).
Choose \(A\) so the coefficient exceeds \(h=\log(4/\theta)+1\).
Bonferroni through \(2\lceil C_A s\rceil\) terms bounds the probability by
\[
 e^{-\lambda}+
 \frac{\lambda^{2\lceil C_A s\rceil+1}}{(2\lceil C_A s\rceil+1)!}
 + O(e^{-TJ^{2/3}/2+\lambda}).
\]
Indeed the independent product is at most \(e^{-\lambda}\), the two
adjacent truncations differ by at most the factorial term and the absolute
sum of the independent intersection terms is at most \(e^\lambda\).
Take \(C_A\) large so the factorial term is at most \(e^{-hs}\), then
\(s=\lfloor c_0\min(k,T)\rfloor\) with \(c_0>0\) sufficiently small
that \(s\le\theta k/2\) and \(L^{4A\lceil C_A s\rceil}\le X^{1/2}\).
Thus each subset has probability \(O(e^{-hs})\) of all hits.
For \(t\in\mathcal R\) a uniform \(s\)-subset has all hits with
probability at least \((\theta/2)^s\). Averaging proves (5).

### Retaining the two neighbours

Expand \(F_g\) as a sum over \(1\le j\le H\) and distinct nonzero
\(h_1,h_2\in[1,H]-j\) of \(b(dm+h_1)b(dm+h_2)\). For each pair
majorize the three indicators by a nonnegative sieve square that
preserves the test-prime estimate. Put \(D=X^{1/100}\),
\(\Delta=h_1h_2(h_1-h_2)\).
Use inert primes \(7<\ell\le D\) outside the test band and
\(\mathcal H\), omitting divisors of \(d\Delta\). Call \(\ell\) bad if
it exactly divides one of \(m,dm+h_1,dm+h_2\). Its bad proportion is
\(v(\ell)=3(\ell-1)/\ell^2\). All divisor indices below are squarefree
products of these primes. Extend \(v\) and \(u(\ell)=v(\ell)/(1-v(\ell))\)
multiplicatively. Put
\[
 G=\sum_{r\le D}u(r),\qquad
 \lambda_e v(e)=G^{-1}\sum_{\substack{r\le D\\e\mid r}}\mu(r/e)\mu(r)u(r),
 \qquad
 S(m)=\left(\sum_{\substack{e\le D\\\ell\mid e\Rightarrow\ell\ {\rm bad}}}
                  \lambda_e\right)^2 .
\]
Here \(\lambda_1=1\), so the square majorizes the product. Also
\(|\lambda_e|\le u(e)/v(e)\le2^{\omega(e)}\), where \(\omega\) counts
distinct prime factors. By inversion,
\[
 \sum_{e,f\le D}\lambda_e\lambda_f v([e,f])
 =\sum_{r\le D}\frac1{u(r)}
    \left(\sum_{\substack{e\le D\\r\mid e}}\lambda_e v(e)\right)^2
 =1/G .
\]
The first equality uses \(\sum_{r\mid(e,f)}1/u(r)=1/v((e,f))\).

The weight \(W(dm)S(m)\) on \(1\le m\le X/d,\ Q\mid dm\) has mass
\(X/(dQRG)\) in each test class of \(dm\) modulo \(R\), up to relative error
\(O(e^{-TJ^{2/3}/2})\). Indeed \(d=X^{o(1)}\), and its prime factors
exceed \(L^A\). Apply (4) after CRT modulo \(dQR[e,f]^2\le X^{1-\delta}\).
The total absolute error divided by \(X/(dQR)\) is at most
\[
 O(e^{-TJ^{2/3}})\sum_{e,f\le D}|\lambda_e\lambda_f|v([e,f])
 \ll e^{-TJ^{2/3}}\prod_\ell(1+8v(\ell)).
\]
Both this product and \(G\le\prod_\ell(1+u(\ell))\) are polynomial
in \(L\) by Mertens. Taking \(R=1\) and normalizing proves the required
test-prime property.

Finally
\[
 G^{-1}\ll_A L^{-3/2}
 \prod_{\ell\mid\Delta,\ \ell\ {\rm prime}}(1+C/\ell).
\]
Indeed expand \(\prod_\ell(1+u(\ell))\) over allowed primes through
\(D^{1/10}\). With probability proportional to the expanded weights,
the mean logarithm of the resulting integer is at most
\(\sum_{\ell\le D^{1/10}}3(\log\ell)/\ell\le0.3\log D+O(1)\),
so truncating at \(D\) retains at least half the mass. Mertens gives
the bound since the test band, \(\mathcal H\) and the at most two
prime factors of \(d\) cost bounded factors. The product over
\(\Delta\) has bounded mean over the pairs by Hölder applied to its
three factors at \(h_1,h_2,h_1-h_2\). Each has bounded third moment
by expanding over squarefree divisors and using \(\prod_\ell(1+O(\ell^{-2}))<\infty\).
Applying the fixed-fraction estimate to each normalized square and
summing costs \(O(H^3L^{-3/2})=O(1)\), proving (6).

Consequently even on the prescribed split progression, shifts meeting
the new criterion are exponentially rare for these weights. Neither
bound excludes individual successful shifts. Finding them remains open.

## Preserving every negative and many prescribed positives

At the scale of Chen's gap theorem the covering argument does yield
partial returns. Use as inputs
[Chen v1, Theorem 3](https://hexagonmath.org/pdf/2612.01536v1#page=2)
and the [weight (17)](https://hexagonmath.org/pdf/2612.01536v1#page=8),
including (4) on intervals of length comparable to \(X\) and after
deleting one prime from one slot. We impose the small-prime part of
every site simultaneously and sieve each positive site separately
under the same weight.

**Proposition (partial returns under Chen's covering estimate).**
Assume the inputs above. Put \(R=\lfloor(\log J)/1000\rfloor\) and
\[
 N=\left\lfloor c_0 LR/\sqrt{\log R}\right\rfloor
\]
for a sufficiently small absolute \(c_0>0\). For all sufficiently
large \(X\) there are \(X^{1-o(1)}\) shifts \(X/2<t<X\) divisible
by \(Q_{N,\eta}\) which preserve every negative site through \(N\) and retain
\(\gg N/\sqrt L\) prescribed positive sites. This lower bound exceeds
\(\sqrt N\) by an unbounded factor but is only of order
\(k\sqrt{J/L}=o(k)\).

**Cover.** Fix \(\delta=1/20\), set \(Z=L/R\) and impose
\[
 M_0=\prod_{p\le Z}p^{2+\lfloor\log N/\log p\rfloor},
 \qquad t\equiv0\pmod{M_0}.
\]
Here \(Q_{N,\eta}\mid M_0\) eventually and \(\log M_0\ll\pi(Z)\log N=o(L)\).
All valuations at \(p\le Z\) are preserved for \(t+a,\ a\le N\).
Each negative site without a small inert witness has \(a=qv\), where
\(q>Z\) is inert and \(v\in E\), since \(Z^2>N\). There are
\[
 \ll (N/J)\sum_{v\in E,\ v\le N/Z}1/v
 \ll (N/J)\sqrt{\log(N/Z)}\ll c_0TR
\]
such sites by the prime number theorem and the Euler product over
split primes and inert squares, as in Chen (21). Use \(n=t+N+1\)
and give each such site the label \(N+1-a\). For sufficiently small
\(c_0\) the list fits \(R\lfloor\delta T/1000\rfloor\) slots. On
\(n\in I=(0.6X,0.9X)\), Chen's (17) gives a common nonnegative
weight \(W(n)\le X^{o(1)}\) forcing the remaining negative sites by
exact inert divisibility. Its total on the progression is
\((1+o(1))Y_0\), \(Y_0=|I|/M_0\).

**One positive site.** For any \(a\in A_N\) put
\(a_*=\prod_{p\le Z}p^{v_p(a)}\). Then \(F_a=(t+a)/a_*\) is prime to
all primes through \(Z\), and \(F_a\equiv a/a_*\equiv1\bmod4\) since
\(4a_*\mid M_0\) and all inert valuations in \(a\) are even.
If no inert prime below \(z=\sqrt X\) divides \(F_a\), then none
divides it at all. In fact their number with multiplicity is even
and \(F_a<X\) on this interval. As \(a_*\in E\), this gives a hit.

Take \(\mathcal P\) to be all inert primes above \(Z\) outside the
slot primes \(\mathcal H\). For every squarefree \(d\le D=X^{3/4}\)
on \(\mathcal P\), divisibility \(d\mid F_a\) cuts out one class
modulo \(M_0 d\) in \(n\), giving weight
\(Y_0 d^{-1}(1+O(e^{-TJ^{2/3}}))\) by (4). The
[half-dimensional sieve of Iwaniec, Theorem 1, p. 71](sources/iwaniec-half-dimensional-sieve-1976.pdf#page=2)
with \(s=\log D/\log z=3/2\) gives weight
\[
 \gg Y_0 V,\qquad
 V=\prod_{\substack{p<z\\p\in\mathcal P}}(1-1/p)\asymp\sqrt{J/L}
\]
having no such divisor prime below \(z\). Indeed the normalized
lower function is positive for \(1<s\le2\). In Iwaniec's
\((\Omega_2)\) the upper constant is absolute by
\(\sum_{w\le p<y,\ p\equiv3\bmod4}(\log p)/(p-1)
=\tfrac12\log(y/w)+O(1)\). Deletions can only decrease this sum.
The lower constant may grow by \(\sum_{p\le Z\ {\rm or}\ p\in\mathcal H}
(\log p)/p\), which does not enter the error. The pointwise sieve
inequalities (3.5)–(3.6) apply with nonnegative weights. The summed
absolute remainder is \(O(Y_0 L e^{-TJ^{2/3}})\). Mertens and
\(\sum_{\ell\in\mathcal H}1/\ell=o(1)\) give the size of \(V\).

For \(\ell\in\mathcal H\), on the class \(\ell\mid t+a\) no slot
selecting \(\ell\) can contribute. Its assigned label would correspond
to a different site within distance \(N<\ell\). By (17), \(W\) there
is bounded by the weight after deleting \(\ell\) from its slot.
Apply the upper bound of the same sieve on this class with that
deleted weight and unchanged \(\mathcal P,z,D\). The divisibility
moduli \(M_0\ell d\le X^{1-\delta}\) are coprime to all remaining
slot primes, so (4) applies with base mass \(Y_0/\ell\).
This costs \(O(Y_0 V/\ell)\), summing to \(o(Y_0 V)\).
Thus each prescribed positive site is hit with weight \(\gg Y_0 V\)
under the original weight, uniformly in \(a\).

Summing gives \(\sum W(n)(k-B_N(t))\gg Y_0 kV\) on the progression.
Since \(k\asymp N/\sqrt J\), shifts with at least \(c kV\) hits
for small enough fixed \(c>0\) carry weight \(\gg Y_0 V\), by bounding
the count above by \(k\). The weight cap and \(Y_0 V=X^{1-o(1)}\)
give the asserted number of shifts.

The upper bound (5) also applies to this construction with \(Q=M_0\),
interval \(I-(N+1)\), weight \(W(t+N+1)\) and normalization
\(M_0/|I|\). Indeed \(M_0=X^{o(1)}\) is coprime to every test and
slot prime, as required in the fixed-fraction argument. Thus these
first moments leave open how to find even one shift preserving a
\(1-o(1)\) fraction on the split progression. Bound (6) only uses
the original choices \(1,Q_{N,\eta}\).
