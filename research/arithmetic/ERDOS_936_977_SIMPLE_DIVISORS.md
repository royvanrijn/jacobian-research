# Simple prime divisors near powers and factorials

A prime is **simple** in \(M\) if \(p\parallel M\). Write \(S(M)\) for
the product of those primes, \(S_{>n}(M)\) for the part above \(n\), and
\(P_1(M)\) for the largest simple prime, with empty products and the empty
maximum equal to 1. All logarithms are natural. Put
\[
 L=\log\log n,\qquad T_0(u)=u,\quad T_{i+1}(u)=2^{T_i(u)}.
\]

For [#936](https://www.erdosproblems.com/936) it suffices to find one
simple prime in each of \(2^n\pm1,n!\pm1\) for large \(n\).
For [#977](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/977.lean)
we need primes growing faster than \(n\) in \(2^n-1\) and \(n!+1\).
We obtain both signs in both problems. The power argument locates a
common order for several bases. For instance, for large \(n\) the same
odd divisor \(r\) of \(n\) works for \(2,3,5/2\), with orders \(n/r\)
on the minus side and \(2n/r\) on the plus side. The primes can differ. Here \(r\) is absolutely
bounded for three bases. The [varying-field argument](ERDOS_977_FULL_ORDERS.md)
gives \(r=1\) for every sufficiently large \(n\), with no restriction
on the number of bases.

We use the [imported rational inequality (A)](ALPOGE_ABC_RATIONAL_STATEMENT.md#the-imported-inequality).
For a primitive positive sum of height \(H\) and radical \(R\),
\[
 H\le K_m R^{1+1/(m+1)},\qquad K_m=T_3(12m+90),\quad m\ge0
 \text{ integral}.                                                    \tag{1}
\]
The deductions here are written proofs. The external proof of (1) has
not been replayed locally.

## A finite bound for all four sequences

**Proposition 1 (Powerful values).**
If \(n\ge1\) and a positive term
of any of the four sequences in #936 is powerful, then
\(n\le 9+4T_2(102)\).

*Proof.* Write \(K=K_1\). For \(A=2^n\), a powerful neighbor \(M=A\pm1\)
gives \(R\le2\sqrt{2A}\) in the sum with terms \(1,A,M\). Thus
\(A\le K(2\sqrt{2A})^{3/2}\), or \(A\le2^9 K^4\).

For \(F=n!\) use \(\operatorname{rad}(F)\le4^n\). Indeed, for \(n=2k+1\)
the primes in \((k+1,2k+1]\) divide \(\binom{2k+1}{k}\le 2^{2k}\)
by symmetry. Induction from 1 gives the assertion at odd indices and
even indices \(>2\) introduce no new prime. The case 2 is immediate.
Now \(F\le K(4^n\sqrt{2F})^{3/2}\), giving \(F\le8K^4 4^{6n}\).
For \(n\ge2^{28}\), \(F\ge(n/2)^{n/2}\ge 2^{13.5n}\), hence
\(2^n\le K^4\). Smaller indices already satisfy the bound. \(\square\)

This leaves the exact exceptions undetermined. The separate
[4-full neighbor argument](ERDOS_366_FULL_NEIGHBORS.md#consequences-for-blocks-and-powers)
gives \(1,9\) for the powers of two under additional hypotheses.
At \(n=1\) the zero factorial term is irrelevant to finiteness.

## A uniform radical estimate

**Lemma 2 (Loss in the logarithm).**
For sufficiently large \(n\), every primitive positive sum satisfies
\[
 \log R\ge \log H-O((\log H+n)/L).                                  \tag{2}
\]
More precisely, as \(H\to\infty\), writing \(\lambda=\log\log\log H\),
\[
 \log R\ge\left(1-\frac{12\log 2+o(1)}{\lambda}\right)\log H.     \tag{2a}
\]

*Proof.* In (1) choose \(m=\lfloor(\lambda-\sqrt{\lambda})/(12\log 2)\rfloor\).
Then \(2^{12m+90}\le2^{90}e^{-\sqrt{\lambda}}\log\log H\), so
\(\log K_m=(\log H)^{o(1)}\). Since the reciprocal exponent in (1)
is \(1-1/(m+2)\), this proves (2a). If \(\log H\ge\sqrt n\) then
\(\lambda\ge L-\log 2\). Smaller heights satisfy (2) trivially.
See also [Pineda Montoya, Proposition 10.1](https://hexagonmath.org/pdf/2612.02704v1#page=15)
for the parameter choice at exponential height. \(\square\)

## Moving factorial shifts

**Theorem 3 (Simple primes above the index).**
Let \(F=n!\), let
\(0<|h|\le F\) be integral, \(M=F+h>0\), \(g=\gcd(F,h)\), and let
\(D=\prod_{p\mid h,\ p>n}p\). Uniformly in the shift,
\[
 \log S_{>n}(M)\ge\log(F/g)-2\log D-O(\log F/L)
 \ge \log F-2\log |h|+\log g-O(\log F/L).                           \tag{3}
\]
In particular, for fixed \(0\le\theta<1/2\) and \(0<|h|\le F^\theta\),
\[
 P_1(F+h)\ge (1-2\theta-O(1/L))\,n\log n .                            \tag{4}
\]
If \(h\) has all prime factors at most \(n\) and
\(|h|\le F^\theta\), (4) holds with \(1-\theta\) in place of
\(1-2\theta\) for every fixed \(0\le\theta<1\).

*Proof.* Divide \(F+h=M\) by \(g\) and move the negative term if
needed. The resulting sum is primitive, of height \(F/g\le H\le2F/g\).
All primes at most \(n\) are covered by \(\operatorname{rad}(F)\).
Above \(n\) the shift contributes \(D\), and division by \(g\) leaves
the valuations in \(M\) unchanged. For a prime of valuation at least two,
its contribution to the radical is at most the square root of its prime power, so
\[
 R\le4^n D\sqrt{(M/g)S_{>n}(M)} .
\]
Apply (2), using \(M/g\le2F/g\) and
\(\log F=n\log n+O(n)\) by integral comparison. This gives (3) since
\(D\mid |h|/g\). When \(D=1\) use \(g\le |h|\) in the first bound.

For \(x=P_1(M)\), \(\log S_{>n}(M)\le\pi(x)\log x\). In either range
the positive lower bound forces \(x>n\) for large \(n\).
[Dusart, Theorem 6.9, (6.5)](sources/dusart-primes-1002.0442v1.pdf)
gives \(\pi(x)\log x\le x(1+1.2762/\log x)\) there. This yields
the two stated coefficients. \(\square\)

## Choosing a common divisor

**Lemma 4 (Totient sum).**
Uniformly for \(1\le u\le2n\) and
\(2\le Y\le\log n\),
\[
 \sum_{\substack{r\mid u\\r\le Y}}\frac{\varphi(u/r)}{u}
 \gg \frac{\log Y}{L},\qquad \frac{\varphi(u)}u\gg\frac1L.            \tag{5}
\]

*Proof.* The squarefree integers up to \(Y\) have reciprocal sum
\(\gg\log Y\). Indeed deleting multiples of \(j^2\) for \(j\ge2\)
costs at most \(\sum_{j\ge2}j^{-2}<1\) times the full harmonic sum.
Split a squarefree integer \(k\) as \(\gcd(k,u)\) times its coprime
remainder. Then
\[
 \log Y\ll
 \left(\sum_{\substack{r\mid u\\r\le Y}}\frac1r\right)
 \prod_{\substack{p\le Y\\p\nmid u}}(1+1/p).
\]
Use \(\varphi(u/r)/u\ge(\varphi(u)/u)/r\).
Since \((1+1/p)^{-1}\ge1-1/p\), the ratio of \(\varphi(u)/u\)
to the displayed product is bounded below by
\[
 \prod_{p\le\log n}(1-1/p)
 \prod_{\substack{p\mid u\\p>\log n}}(1-1/p).
\]
The first product is \(\gg 1/L\) by
[Rosser and Schoenfeld, Theorems 7–8](sources/rosser_schoenfeld_1962.pdf).
The second is at least \(1-\log(2n)/(L\log n)\), by counting its
factors. This also proves the second assertion of (5). \(\square\)

## Simultaneous orders for both signs

**Theorem 5 (A common cofactor).**
There is an absolute \(C>1\) such
that for all sufficiently large \(n\), given \(1\le s\le L/C\) pairs \(a_i>b_i\ge1\) of coprime integers, there is one odd divisor
\[
 r\mid n,\qquad r\le\exp(Cs)                                     \tag{6}
\]
with the following property for each pair \((a,b)\) and each row
\[
 \begin{array}{c|c}
 M& d\\ \hline
 a^n-b^n&n/r\\
 a^n+b^n&2n/r
 \end{array}
 \qquad
 \sum_{\substack{p\parallel M,\ p\ {\rm odd}\\
                  \operatorname{ord}_p(a/b)=d\\
                  p>\varphi(d)^2\log a/64}}\log p
 \ \ge\ \tfrac14\varphi(d)\log a.                                   \tag{7}
\]
Each counted prime satisfies \(p^2\nmid a^{p-1}-b^{p-1}\).
There is no bound on the sizes of the bases. If
\(\varphi(n)/n\ge C/L\), then \(r=1\) works simultaneously for **all**
coprime pairs. This last condition holds on a set of natural density one.

*Proof.* Fix one pair and sign. For the sum with terms \(a^n,b^n,M\),
\(H\ge a^n\) and \(R\le ab\sqrt{M S(M)}\). Thus (2) and
\(M\le2a^n\) give
\[
 \log M-\log S(M)\ll n\log a/L.                                     \tag{8}
\]
Indeed the left side is at most \(2\log M+2\log(ab)-2\log R\).
All constants are absolute.

Factor \(M\) into homogeneous cyclotomic values \(\Phi_d(a,b)\).
The indices are \(d\mid n\) for the difference and \(d\mid2n\),
\(d\nmid n\) for the sum. In each factor remove the odd primes that are
simple in the **whole** \(M\), and let \(B_d\) be the logarithm of
what remains, counted with multiplicity. Then
\[
 \sum_d B_d\le\log M-\log S(M)+\log 2 .
\]
An odd prime removed from \(\Phi_d\) has order \(e\mid d\).
For the plus sign \(e\nmid n\). If \(e<d\), the prime divides a factor
of \(a^e-b^e\) indexed by a divisor of \(e\), necessarily \(e\)
itself by minimality. That factor also occurs in \(M\), contradicting
simplicity. Thus \(e=d\). Since the two signs are coprime at odd primes,
\(p\parallel a^{2n}-b^{2n}\), hence \(p\parallel a^d-b^d\).
Raising \(a^d,b^d\) to \((p-1)/d\) preserves valuation one in the
difference by the geometric sum, proving the assertion modulo \(p^2\).

Let \(u\) be the odd part of \(n\). For \(r\mid u\) put
\(w_r=\varphi(u/r)/u\). In (7) the first row gives \(\varphi(d)/n=w_r\) for odd \(n\) and
\(\varphi(d)/n=w_r/2\) for even \(n\). The second gives \(w_r\) in both cases.
For this pair and sign discard \(r\) when
\(B_d>\varphi(d)\log a/4\). By (8) the discarded weight is \(O(1/L)\).
For all the pairs and both signs the union costs \(O(s/L)\).
In (5) take \(Y=\exp(Cs)\le\log n\). For \(C\) sufficiently
large the weight \(\gg Cs/L\) exceeds this cost. One \(r\le Y\)
survives. If \(\varphi(n)/n\ge C/L\), the weight of \(r=1\) already
exceeds the cost for each individual pair and sign. This works even
when the pairs range over the entire infinite set.

For a surviving \(r\), \(n/\log n\le d\le 2n\).
Möbius inversion of the cyclotomic product gives
\[
 |\log\Phi_d(a,b)-\varphi(d)\log a|\le\tau(d)\log a
\]
since \(1/a\le1-(b/a)^k\le1\) for every \(k\ge1\).
Here \(\tau(d)\le2\sqrt d=o(\varphi(d))\) uniformly by (5).
Subtracting \(B_d\), the odd simple primes of order \(d\) contribute
at least \(\varphi(d)\log a/2\).

Finally put \(X=\varphi(d)^2\log a/64\). By (5), \(X\ge d^{3/2}\)
for large \(n\), even at \(a=2\). The primes of order \(d\) lie
in the reduced class \(1\bmod d\). Applied to \((1,1+X]\),
[Montgomery and Vaughan, Theorem 2, (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)
bounds the log contribution up to \(X\) by
\[
 \frac{2X\log X}{\varphi(d)\log(X/d)}
 \le\frac{6X}{\varphi(d)}<\tfrac14\varphi(d)\log a .
\]
This proves (7).

For the density assertion use
\(m/\varphi(m)=\sum_{k\mid m}\mu^2(k)/\varphi(k)\).
The mean up to \(x\) is bounded by the convergent product
\(\prod_p(1+1/(p(p-1)))\). On \([\sqrt x,x]\) the exceptional
proportion is therefore \(O(1/L(\sqrt x))\), writing
\(L(t)=\log\log t\). \(\square\)

## Consequences and the remaining order question

**Corollary 6 (Simple primes in both problems).**
Uniformly in coprime integers \(a>b\ge1\),
\[
 P_1(a^n\pm b^n)\gg \varphi(n)^2\log a
 \gg \frac{n^2\log a}{L^2},\qquad
 P_1(n!\pm1)\ge (1-O(1/L))n\log n.                               \tag{9}
\]
Thus all four families in #936 have only finitely many powerful terms,
and both ratios in #977 tend to infinity even with \(P_1\) in place
of the greatest prime factor.

*Proof.* At \(s=1\), (6) gives \(r\le e^C\).
In both rows \(\varphi(d)\ge\varphi(n/r)\ge\varphi(n)/r\).
Apply (7) and (5). Alternatively [full orders](ERDOS_977_FULL_ORDERS.md#order-and-size)
give the first inequality from a varying-field input.
The factorial assertion is (4) at \(\theta=0\). \(\square\)

**Corollary 7 (Prime orders).**
For every sufficiently large prime
\(q\) and every \(a\ge2\) there is an odd prime
\(p\gg q^2\log a\) with \(\operatorname{ord}_p(a^2)=q\),
\(p\parallel\Phi_q(a^2,1)\) and \(p^2\nmid a^{p-1}-1\).

*Proof.* Apply (7) to \((a^2,1)\) at \(n=q\), with the minus sign
and \(r=1\). If \(p^2\) divided \(a^{p-1}-1\), it would divide
\(a^{2(p-1)}-1\). \(\square\)

The [all-prime result for #366](ERDOS_366_EVEN_POWERS.md#other-consequences)
requires \(a^2-1\) powerful and the even-power exclusion. Corollary 7
removes these two requirements for large prime indices only.

**Open question 8 (Prescribing the full order).**
Can one deduce from rational (1) alone that for
every sufficiently large \(n\) some \(p\parallel 2^n-1\) has
\(\operatorname{ord}_p(2)=n\) and \(p\gg\varphi(n)^2\)?
It would suffice to prove \(B_n\le \varphi(n)\log 2/4\) for the minus
sign at \((2,1)\) when \(\varphi(n)/n<C/L\). In this range (8) gives only
a bound of comparable size with an insufficient constant. The
[full-order theorem](ERDOS_977_FULL_ORDERS.md#order-and-size) gives
the prime using varying fields. The question concerns the rational
method alone. Over squarefree divisors of an integer with many
distinct prime factors, [Theorem 4](ERDOS_364_FORCED_PRIME_GROWTH.md#orders-at-a-typical-divisor)
gives both full orders outside a small exceptional set, simultaneously
for all bases.

## The kernel and trace of a powerful pair

**Proposition 9 (Joint loss in a pair).**
Suppose \(m,m+1\) are powerful. Write \(m(m+1)=D v^2\) with \(D\)
squarefree, \(T=2m+1\), \(\lambda(x)=\log\log\log x\), and set
\(E=\log D+2\log(v/\operatorname{rad}v)\). As \(m\to\infty\),
\[
 E\le(24\log 2+o(1))\frac{\log T}{\lambda(T)},\qquad
 E+\log(T/S(T))\le(48\log 2+o(1))\frac{\log T}{\lambda(T)}.       \tag{10}
\]
Thus \(\log S(T)\sim\log T\). With the
[period notation for #365](ERDOS_365_CONSECUTIVE_POWERFUL_TARGET.md#exact-count-by-pell-periods),
\[
 \log N(X)\le (24\log 2+o(1))\frac{\log X}{\lambda(X)},\qquad
 \log A(Y)\le (24\log 2+o(1))\frac{Y}{\log\log Y}.               \tag{11}
\]

*Proof.* Powerfulness gives \(D\mid v\) and \(2\mid v\). The radical
of \(1+m=m+1\) is \(\operatorname{rad}v\). Its square is
\(m(m+1)\exp(-E)\). Apply (2a) to this sum. For the other bound
use \(1+4Dv^2=T^2\). The square of its radical is at most
\[
 4(\operatorname{rad}v)^2 T S(T)=(T^2-1)\exp(-E)T S(T).
\]
Apply (2a) at height \(T^2\). Both \(\lambda(m+1)\) and
\(\lambda(T^2)\) are asymptotic to \(\lambda(T)\).

The first bound in (10) limits \(\log D\) uniformly for \(m\le X\)
by the right side of the first estimate in (11), since
\(\log x/\lambda(x)\) is eventually increasing and a fixed initial
range costs a constant. Each \(D\) gives \(O(\log(X+2))\) pairs by
the period formula and the lower bound \(2+\sqrt3\) for the unit.
Finally \(A(Y)\le N((\cosh Y-1)/2)\). These estimates strengthen the
[fixed-exponent comparison](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#erdős-365-and-the-pell-periods)
but do not give polynomial growth of \(A(Y)\). For more information
on \(P_1(T)\) see the [bound in terms of the index](ERDOS_977_FULL_ORDERS.md#a-trace-bound-for-every-consecutive-powerful-pair).
\(\square\)

## Comparison with previous results

* Stewart already obtained the Mersenne limit for the greatest prime
  factor. [Pineda Montoya, §1.2](https://hexagonmath.org/pdf/2612.02055v1#page=3)
  compares it with the \(n^{2-\epsilon}\) result of Murty and Wong for
  fixed bases and the loss \(\epsilon n\) in the simple part of a single
  cyclotomic factor. [Theorem 1.4](https://hexagonmath.org/pdf/2612.02055v1#page=5)
  gives a uniform result for that factor on a density-one set under
  rational \(abc\), with a stronger prime threshold for almost all
  indices of a fixed pair. The all-index result in Theorem A uses
  a separate height hypothesis (V). Stewart's original question allows
  repeated prime factors.
* [Pineda Montoya, Theorem H](https://hexagonmath.org/pdf/2612.06748v1#page=4)
  counts common orders with an upper bound on the primes and on the
  rational bases. In (6)–(7) the input index \(n\) is prescribed and
  the prime bound is from below.
* [Pham, §§5–6](https://hexagonmath.org/pdf/2612.03202v1#page=8)
  uses a spectral hypothesis for the exact power exceptions and a
  positive lower coefficient at scale \(n\log n\) in the factorial
  problem. The [introduction](https://hexagonmath.org/pdf/2612.03202v1#page=2)
  records the coefficient 1 of Murty and Wong under \(abc\) for the
  greatest prime in \(n!+1\). Formula (3) tracks multiplicity one
  and allows moving shifts.

These comparisons supply context. No spectral estimate or external
finite classification is used here.
