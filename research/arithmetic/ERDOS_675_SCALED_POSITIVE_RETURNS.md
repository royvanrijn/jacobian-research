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
