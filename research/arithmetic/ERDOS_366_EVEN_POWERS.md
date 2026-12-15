# Simple prime factors immediately before even powers

For a positive integer \(m\), let \(P(m)=\prod_{p\parallel m}p\). An integer is
powerful if \(P(m)=1\), and cube-full if each positive prime valuation is at
least three. In [Erdős #366](https://www.erdosproblems.com/366) the larger
number is cube-full and its predecessor is powerful.

**Proposition (Square and cube-full centers).**

Assume the two progression inequalities specified below. If \(N>1\) is a square or cube-full, then \(N^2-1\)
has an odd prime factor of valuation one. In particular every \(a^{2r}-1\),
with integers \(a\ge2,\ r\ge2\), has such a factor. Apply the proposition to
\(N=a^r\), which is a square for \(r=2\) and cube-full for \(r\ge3\).
For \(r=1\), \(3^2-1=8\) is powerful.

## Reduction to finite ranges

The hypotheses are from [OpenAI, *The Erdős–Mollin–Walsh conjecture and
gaps in powerful progressions*](sources/openai-powerful-progressions-2026-12-14.pdf),
release [d8a83e95](https://github.com/openai/math/commit/d8a83e95f2784780115951f4e26343f0de305676).
The argument uses the inequalities below. The Family 385
[Lean scope](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/385.md)
covers the Beal and Fermat results. The progression inequalities remain
external hypotheses in this repository. The conditional conclusion here
is independent of the step-one and step-two computations in Theorem 1.1.

Suppose \(N\) is a square or cube-full and \(N^2-1\) is powerful. Then
\(P(N)=P(N^2-1)=1\). If \(N\) is even then \(N^2-1\) is odd. If \(N\) is
odd then \(8\mid N^2-1\). Thus any simple prime factor is odd.

**Square center.** Theorem 1.2(ii), p. 1, gives
\[
 P(N)P(N^2-1)>\frac{N^\chi}{2345},
 \qquad \chi=\frac53-\sqrt{\frac52}.
\]
Putting \(N=x^2\) gives \(x<2345^{1/(2\chi)}<51\cdot10^{18}\).

**Cube-full center.** In Definition 15.2 and Theorem 15.3, pp. 159–160,
take \(D=1\) and \(b=\sqrt3\). The hypotheses \(N>D>0\) and
\(\gcd(N,D)=1\) hold. The terms involving \(P\) and \(\log D\) vanish.
Across the four columns for odd \(D\), the largest constant is \(15.625\).
Consequently
\[
 A_0\log W_*(N)<15.625,\qquad A_0=2-\frac{19}{6\sqrt3}.
\]
For \(p^m\parallel N\) with \(m\ge3\), the exponent of \(p\) in
\(W_*(N)\) is \(m+3.09+1.801(m-3)\ge2.03m\). Hence
\(N<\exp(15.625/(2.03A_0))<3\cdot10^{19}\).
The [exact verifier](erdos366/certify.py) checks both strict numerical
bounds by rational enclosures for square roots and logarithms.

## Cube-full centers through the cutoff

Generate the cube-full \(1<N\le3\cdot10^{19}\) by adjoining primes in
strictly increasing order, each to an exponent at least three. Stop adding
primes when the cube exceeds the remaining budget. This enumerates each
cube-full \(N\) once. The sieve extends through \(4{,}000{,}000\), whose
cube exceeds the larger search cap \(51\cdot10^{18}+1\).

The gcd of \(N-1\) and \(N+1\) divides two, so a powerful \(N^2-1\)
requires both odd parts to be powerful. The search examined 14,056,013
centers. Every center failed at least one of these two tests. The
second search enumerates all \(u^3v^4w^5\) in the same range, with
repetition, using the fact that every integer exponent at least three is
a nonnegative combination of \(3,4,5\). It also found zero survivors.

## Fourth powers through the cutoff

Let \(X=51\cdot10^{18}\). Factor
\[
 x^4-1=(x-1)(x+1)(x^2+1).
\]
No odd prime divides two of these three factors. If the odd parts of
\(x-1\) and \(x+1\) are powerful, write
\[
 x-1=2^{e_-}a_-^2 b_-^3,\qquad x+1=2^{e_+}a_+^2 b_+^3
\]
with \(a_\pm\) odd and \(b_\pm\) odd squarefree. Each \(b_\pm\) is the
product of the odd primes of odd valuation in its factor. Such primes
can also divide \(a_\pm\). Split at \(B=1400\).

**Both \(b\) values at most \(B\).** Let \(D\) be the squarefree part of
\(x^2-1\). Its odd part is \(b_-b_+\), so \(D\le2B^2\). Also \(D>1\)
since \((x-1)^2<x^2-1<x^2\) for \(x\ge2\). Write \(x^2-Dy^2=1\).
Every odd prime of \(D\) must divide \(y\) to avoid a simple factor.
The reduced fraction \(x/y\) is a convergent of \(\sqrt D\) by Legendre's
continued-fraction criterion, since
\[
 \left|x/y-\sqrt D\right|=\frac{1}{y^2(x/y+\sqrt D)}
 <\frac1{2y^2}.
\]
The convergent at index \(i\) has norm \((-1)^{i+1}d_{i+1}\) for the
next complete quotient \((\sqrt D+m_{i+1})/d_{i+1}\). In fact if
\(P_i/Q_i\) is the convergent, substitution of that quotient in the
continued fraction gives
\(P_i=m_{i+1}Q_i+d_{i+1}Q_{i-1}\) and
\(D Q_i=m_{i+1}P_i+d_{i+1}P_{i-1}\).
It follows that the norm is \(d_{i+1}(P_iQ_{i-1}-P_{i-1}Q_i)\).
The determinant is \((-1)^{i+1}\) by the convergent recurrence. This
tests norm one without squaring \(x\) in machine arithmetic.

Enumerate convergents until the numerator first exceeds \(X\).
The search covered 2,383,095 squarefree \(D\) and 290,373 Pell solutions.
There were 63 with both neighboring odd parts powerful. Testing \(x^2+1\)
for odd simple primes up to \(10{,}000\) left 13 candidates.

**At least one \(b>B\).** Enumerate every \(h=2^e b^3 a^2\le X+1\) with
\(b>B\) odd squarefree, \(e\ge0\), and \(a\) odd. Try \(x=h\pm1\) in
range and write \(w=h\pm2\) for the other neighbor with the same sign.
This covers either location of the large \(b\). Reject an odd simple
prime in \(w\) or \(x^2+1\) among the first 32 odd primes. The search
examined 514,569,812 oriented cases, including repetitions, and
61,905,462 passed that sieve. None had powerful odd part in \(w\).
The inputs to the sieve for \(x^2+1\) are reduced modulo the relevant
squared prime before multiplication.

For each residual Pell candidate the [prime certificates](erdos366/certify.py)
give an odd prime \(p\) dividing \(x^2+1\) and check \(p^2\nmid x^4-1\)
on arbitrary-precision integers. Ten primes are checked by trial division.
The three larger primes use Lucas certificates with a complete factorization
of \(p-1\) and a certified unit of order \(p-1\). This finishes the
finite exclusion of powerful \(x^4-1\) throughout \(2\le x\le X\).

## Exact tests and replay

To test the odd part of \(m\le51\cdot10^{18}+1\), remove powers of two.
Remove all powers of odd primes through \(10{,}000\), rejecting if any
such prime occurs exactly once. The remaining integer has at most four
prime factors counted with multiplicity because \(10{,}000^5\) exceeds
the cap. It is powerful exactly when it is a square or cube, including
one. The program tests both by integer binary search.

The two searches use the exact finite caps in their source. The
second uses \(B=1200\), 40 odd primes in the large-kernel sieve,
an alternative cube-full enumeration and additional modular checks
of the Pell norm. It examines 558,000,670 oriented large-kernel
cases and leaves the same 13 Pell candidates. The searches share
code and both retain the odd-part test above.

From the repository root run

~~~sh
(cd research/arithmetic/erdos366 && bash replay.sh)
~~~

The search sources, verifier, script and [first](erdos366/expected.txt)
and [second](erdos366/cross-expected.txt) expected outputs are the exact
files from the internal *Analyze Mathematics Insights* verification archive.
On Ubuntu 24.04 WSL, both complete searches reproduced their transcripts
using GNU C++ 13.3.0 with OpenMP and Python 3.12.3 on 15 December 2026.
The rational cutoff checks and all 13 prime certificates passed.
Running the Python verifier alone checks the cutoffs, transcript counts
and individual witnesses. The C++ replay supplies the exhaustive
enumeration. This is an internal replay. The inequalities and the
deduction await external mathematical review.

## The square-successor equivalence

For \(N\ge2\), \(N^2\) is cube-full if and only if \(N\) is powerful:
at each prime divisor \(2v_p(N)\ge3\) is equivalent to \(v_p(N)\ge2\).
Also \(\gcd(N,N^2-1)=1\). Thus
\[
 N^2-1\text{ powerful},\quad N^2\text{ cube-full}
 \quad\Longleftrightarrow\quad
 (N-1)N(N+1)\text{ powerful}.
\]
The witness correspondence is \(n=N^2-1\) in #366 and the width-three
block centered at \(N\) in [#137](https://www.erdosproblems.com/137).
Every such block is a width-at-least-three witness for #137, and every
square-successor witness is a witness for #366. A triple of individually
powerful numbers in [#364](https://www.erdosproblems.com/364) gives a
powerful product and hence a witness in both questions.

Under the two inequalities, a surviving width-three center \(N\)
is powerful and lies outside the square and cube-full classes. It
therefore has a prime of valuation exactly two and another of odd
valuation at least three. Equivalently, a surviving square successor
\(N^2\) has a prime of valuation four and another of valuation
\(2\bmod 4\) at least six. For the
[odd-center lattice search](ERDOS_137_ODD_CENTERS.md#two-lattices-for-the-upper-test)
this eliminates \(s=1\) and all cube-full centers. Requiring oddness
for all survivors also uses the manuscript's separate Theorem 1.1
through the even-center exclusion. The general width-three existence
question and #366 with nonsquare successors remain open here.

## Other consequences

**Power centers in #364.** If the center \(N=a^r\), \(a,r\ge2\), of
three individually powerful terms existed, \(N^2-1\) would be powerful.
The even-power exclusion therefore rules out every perfect-power center
under the two inequalities. In particular, the base-two sweep in the
[exact order criterion](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#power-of-two-centers-and-forced-non-wieferich-primes)
cannot stabilize under those hypotheses.

**Pell traces in #365.** For any \(n\ge1\) with \(n,n+1\) powerful, the
trace \(T=2n+1\) in the Pell equation has
\(T^2-1=4n(n+1)\) powerful. The same inequalities imply that \(T\) has a
prime of valuation one or two and some prime of odd valuation, possibly
the same prime. This is a restriction on traces in the
[Pell parametrization](ERDOS_365_CONSECUTIVE_POWERFUL_TARGET.md#exact-count-by-pell-periods).
The polylogarithmic counting problem in [#365](https://www.erdosproblems.com/365)
remains open here.

**Even Mersenne exponents in #936.** Take \(a=2\): \(2^{2r}-1\) has a
simple prime for every \(r\ge2\) under the two inequalities.
The odd exponents, the plus sign and the factorial sequences in
[#936](https://www.erdosproblems.com/936) are outside this conclusion.

**Prescribed orders.** Suppose \(a\ge2\) and \(a^2-1\) is powerful. For
each prime \(q\), apply the even-power exclusion at \(r=q\).
An odd simple prime \(p\) in \(a^{2q}-1\) cannot divide \(a^2-1\), since
otherwise \(p^2\) would divide \(a^{2q}-1\). Therefore
\[
 \operatorname{ord}_p(a^2)=q,\qquad p\parallel\Phi_q(a^2),\qquad
 p^2\nmid a^{p-1}-1 .
\]
Indeed \(q\mid p-1\), and raising \(a^{2q}\) to \((p-1)/q\), which is
prime to \(p\), preserves valuation one in the difference from one.
Since \(p\mid a^{p-1}-1\) and \(p\) is odd, passing from \(a^{2(p-1)}-1\)
to \(a^{p-1}-1\) preserves the valuation too. In particular there is a
base-three non-Wieferich prime with \(\operatorname{ord}_p(9)=q\) for
every prime \(q\), using \(3^2-1=8\). The progression manuscript,
Corollary 15.16, treats the count of non-Wieferich primes; the
conclusion here prescribes an exact order at each prime index for the
specified bases.

## Prior bounded computation

[Bhav Jain, Theorem 1.1 and Corollary 1.2(a), (e)](https://doi.org/10.5281/zenodo.25139770)
report exclusion for all cube-full successors through \(10^{31}\), and
for width-three products ending at most at \(10^{31}\) with a cube-full
member anywhere in the triple. The cutoffs above instead bound the
square and cube-full centers using Family 385, and the retained searches
supply the finite exclusions directly.
