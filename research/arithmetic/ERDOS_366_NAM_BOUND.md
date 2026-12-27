# A finite center bound and the remaining Pell indices

The size theorem of Nam and Nam cuts the width-three product problem
down to \(N<2^{228}\). A proper power or a nonfundamental Pell trace
has a smaller integer parameter. At an odd prime exponent the parameter
is below \(2^{76}\), and both of its neighbors are powerful away from
two specified primes. The same finite calculation therefore treats
both kinds of center.

## The imported bounds

Nathan Dae Hyun Nam and Brandon Yoonsu Nam,
[*An unconditional bound for Erdős Problem 366 and a formal conditional deduction*](https://hexagonmath.org/pdf/2612.09075v1),
December 26, 2026, Theorem 1.2, prove that a positive powerful \(n\)
with cube-full \(n+1\) satisfies \(n+1<2^{456}\). The
[wrapper](https://github.com/NathanNam/erdos366-conditional/blob/786dd577ad972747f004230426daedb5290c8178/Erdos366Short.lean)
uses exactly these hypotheses. Theorem 1.1 on nonexistence also needs
the stable comparison with tolerance at most \(0.0514157\) and the
finite search (Hypotheses A and B). Neither is used below.

In [Consecutive.lean](https://github.com/NathanNam/erdos366-conditional/blob/786dd577ad972747f004230426daedb5290c8178/Consecutive.lean),
the following statements are unconditional. Here a positive integer is
\(k\)-full when every prime in it has exponent at least \(k\), as in
[Finish93.lean](https://github.com/NathanNam/erdos366-conditional/blob/786dd577ad972747f004230426daedb5290c8178/Finish93.lean).

* For adjacent positive integers \(a,b\), with \(a\) cube-full and
  \(b\) powerful, `uniform` gives \(\max(a,b)<2^{456}\) in **either**
  order. Theorem 1.2 is `original_bound` with \(a=n+1,b=n\).
  The proof takes \(B=-b\) or \(b\) so \(|B-1|=a\). It applies
  `OcticGlobal.bound` to the two signs of \(\sqrt B\) using
  `comparison` from the one-band spectral theorem and local bridge.
  For \(b\ge2^{182}\) the local sum contributes
  \(0.10006125\log a-\log 2-\log 3\), against \(\log b/12\) plus
  constants. `OcticScore.finish` bounds the combined constants by
  \(5.284\) and absorbs the log difference of adjacent terms.
* If both are cube-full, `three_three` bounds both by \(2^{172}\)
  strictly. The separate `four_three` takes an extra `FourPair.EmptyScan`
  premise. We do not use that exclusion.
* Let \(A(m)=\prod_{v_p(m)=2}p\) and \(H(m)=\prod_{p^e\parallel m,\ e\ge4}p^e\).
  These are the [two parts in PairBound.lean](https://github.com/NathanNam/erdos366-conditional/blob/786dd577ad972747f004230426daedb5290c8178/PairBound.lean).
  In the direction of #366, the second inequality of `powerful_three`
  gives
  \[
    (n+1)^{16} H(n+1)^4 H(n)^3 < 2^{2768} A(n)^{135}. \tag{1}
  \]

These bounds supersede the [three-level cutoffs](ERDOS_366_FULL_NEIGHBORS.md#effective-cutoffs)
for these questions. The earlier rational arguments remain independent
routes to finiteness.

## Width three

**Theorem 1 (Center bound).**
For \(N\ge2\) with \((N-1)N(N+1)\) powerful,
\[
 N<2^{228},\qquad N^{40}H(N^2-1)^3<2^{2768} A(N^2-1)^{135}.
\]
This covers both parities in #137 and every triple in #364.

*Proof.* By the [square-successor equivalence](ERDOS_366_EVEN_POWERS.md#the-square-successor-equivalence),
\(n=N^2-1>0\) is powerful and \(N\) is powerful. Hence \(N^2\)
is 4-full. Take square roots in \(N^2<2^{456}\). In (1),
\(H(N^2)=N^2\), giving the second assertion. In particular if \(n\)
is cube-full then \(A(n)=1\) and \(N<2^{346/5}\). \(\square\)

The [all-width exclusion](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-all-width-exclusion-through-ten-to-the-nineteenth)
requires \(N+1>10^{19}\). The following comparisons specify the
remaining gaps.

* For \(N=r^2s^3\) with \(s\) squarefree, \(s<2^{76}\) and
  \(r<2^{114}/s^{3/2}\). At odd nonsquares the
  [281 lattice jobs](ERDOS_366_EVEN_POWERS.md#odd-nonsquare-centers)
  exclude \(Ns^3\le5\cdot2^{129}\). The new bound leaves
  \(5\cdot2^{129}/s^3<N<2^{228}\), intersected with \(N\ge s^3\)
  and the other restrictions. Even at \(s=3\) the upper endpoint
  exceeds the search cap. The [even-center step-one search](ERDOS_366_EVEN_POWERS.md#even-centers)
  also uses a weighted cap, \(Ns^3\le2^{114}\).
* For a cube-full center the [direct search](ERDOS_366_EVEN_POWERS.md#cube-full-centers-through-the-cutoff)
  reaches \(3\cdot10^{19}\). A cube-full integer need not be a perfect
  power. For a square \(N=x^2\) the new restriction is \(x<2^{114}\).
  The calculation below improves the lower endpoint to \(x\ge2^{76}\).
* The [restricted-list test](ERDOS_137_WEIGHTED_TRIPLES.md#a-finite-bound-and-its-consequence)
  still requires \(N\lfloor\sqrt{d^3}\rfloor>2^B\) with \(c=1\),
  \(d=s/\gcd(s,6)\) and the tabulated \(B\). Even \(B=68\) does
  not conflict with Theorem 1. The weighted estimate (W) would
  contradict the list test, and gives \(\log_2N\le51.5\) directly
  at even centers. Neither (W) nor the [estimate (F)](ERDOS_364_FORCED_PRIME_GROWTH.md#explicit-conditional-estimates-at-smaller-indices)
  follows here. The direct certificates [below](#certified-primes-beyond-the-four-cutoffs)
  recover one of their four continuation counts.

## A common finite test

Write \(C_j(X)\) for the Chebyshev polynomials \(C_0=1,C_1=X\),
\(C_{j+1}=2XC_j-C_{j-1}\). Put \(P(z)=(z-1)z(z+1)\).

**Lemma 2 (Finite exclusions).**
Let \(p<228\) be an odd prime and \(x\ge2\) an integer with
\(x^p<2^{228}\). Suppose every prime outside \(\{2,p\}\) dividing
either \(x-1\) or \(x+1\) has valuation at least two there. Then

1. \(x^{2p}-1\) has a simple prime.
2. If \(C_p(x)<2^{228}\), then \(P(C_p(x))\) has a simple prime.
3. For \(p=3\), both \(x^4-1\) and \(P(C_2(x))\) have a simple
   prime, as does \(P(C_4(x))\) if \(x<2^{57}\).

Here and below a simple prime has valuation one. The proof by enumeration
and prime certificates is given [below](#coverage-of-the-finite-test).

**Theorem 3 (Power centers).**
For all integers \(a\ge2,\ r\ge3\), the integer \(a^{2r}-1\)
has an odd simple prime. This also holds for \(r=2,\ a<2^{76}\).

*Proof.* If the difference were powerful, \(N=a^r\) would satisfy
Theorem 1. If \(p\mid r\) is odd prime, put \(x=a^{r/p}\). Then
\(x^p=N<2^{228}\), so \(p<228\). For any odd \(\ell\mid x^2-1\),
the factor \(\sum_{i=0}^{p-1}x^{2i}\) is \(p\bmod\ell\).
Thus the hypothesis of Lemma 2 holds and part 1 contradicts the
assumption. If \(4\mid r\), take \(x=a^{r/4}<2^{57}\).
No odd simple prime of \(x^4-1\) can be lost in \(x^8-1\), since
\(\gcd(x^4-1,x^4+1)\mid2\). For every \(2\le x<2^{76}\),
powerfulness of \(x^4-1\) would force the neighbor condition for
\(p=3\), since odd divisors of \(x^2-1\) are coprime to \(x^2+1\).
Part 3 excludes this, also treating \(r=2\) in the stated range.
For even \(a\) the difference is odd. For odd \(a\) it is divisible by eight.
\(\square\)

For \(a^2-1\) powerful and \(a\ge2\) this gives a non-Wieferich
prime of order \(q\) for \(a^2\) at **every odd prime** \(q\), and
at \(q=2\) when \(a<2^{76}\), in particular for \(a=3\).
Indeed an odd simple divisor \(\ell\) of \(a^{2q}-1\) cannot divide
\(a^2-1\). Its order for \(a^2\) is \(q\), and raising \(a^{2q}\)
to \((\ell-1)/q\) preserves simplicity. Thus
\(\ell^2\nmid a^{\ell-1}-1\).

## Pell indices

**Theorem 4 (Possible indices).**
Let \(N\ge2\) with \(P(N)\) powerful. Write \(N^2-1=DY^2\) with
\(D>1\) squarefree, and \(N+Y\sqrt D=\epsilon^k\) for the fundamental
positive integer Pell unit of norm one \(\epsilon=t+u\sqrt D\).
Then \(k=1\) or \(k=2\). In the second case \(N\) is odd and
\(2^{76}\le t<2^{114}\). In particular **every #364 triple must
have fundamental center**.

*Proof.* The [Pell parametrization](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#pell-descent-and-minimal-repair)
applies because \(N^2-1\) is strictly between consecutive squares.
If \(j\mid k\), write \(\epsilon^{k/j}=x+y\sqrt D\). Then
\(N=C_j(x)\ge x^j\), by convexity applied to the two positive
conjugates. Moreover
\[
 N^2-1=(x^2-1)V_j(x)^2,\qquad
 V_j(x)=\sum_{i\ge0,\ 2i+1\le j}
 {j\choose 2i+1}x^{j-2i-1}(x^2-1)^i .
\]
This follows by taking the radical coefficient of the \(j\)-th
power. At an odd prime \(\ell\mid x^2-1\) the sum is
\(jx^{j-1}\bmod\ell\). Thus simple odd factors of \(x\pm1\)
must divide \(j\). For an odd prime divisor \(j=p\), Theorem 1 gives
\(x^p<2^{228}\) and Lemma 2(2) excludes the trace. If \(4\mid k\),
use \(j=4\), \(x<2^{57}\) and Lemma 2(3), allowing the extra prime 3.
Only indices one and two remain. At index two \(N=2t^2-1\), so
\(t<2^{114}\). The same argument with \(j=2\) and Lemma 2(3)
excludes \(t<2^{76}\). An odd center has a neighbor \(2\bmod4\),
impossible in #364. \(\square\)

Consequently the count \(C(X)\) in the [Pell reduction](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#pell-descent-and-minimal-repair)
equals its fundamental count \(F(X)\) for every \(X\).
The remaining #364 test is exact. Seek squarefree \(D\equiv7\bmod8\)
with \(t\) even and powerful, \(D\mid u\) and
\(10^{19}\le t<2^{228}\). Necessarily \(D<2^{152}\) since
\(D^3\le Du^2=t^2-1\). Conversely \(D\mid u\) makes \(t^2-1\)
powerful, and evenness makes its two factors coprime. This has not
been exhausted. For #365, \(N=2m+1\) with \(m,m+1\) powerful has
\(N^2-1=4m(m+1)\) powerful. Its trace must therefore have a simple
prime outside the allowed indices and heights. This gives no
polylogarithmic count for #365.

## Consequences for the sweeps

**Corollary 5 (Four divergent sweeps).**
The base-two sweep and the three Pell sweeps for \(D=7,4099215\)
and \(39028039587479\) are unbounded.

*Proof.* Already Theorem 1 suffices with the recorded certificates.
At \(2^k\) one needs \(k<228\), while the [certified divisor](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#power-of-two-centers-and-forced-non-wieferich-primes)
exceeds \(10^{6283}\). In fact \(3,7,43\) suffice, since each
occurs simply in \(2^{2j}-1\) at \(j=1,3,7\), respectively.
Lifting forces \(3\cdot7\cdot43=903\mid k\).
In each Pell field \(2^k<\epsilon^k<2N<2^{229}\), whereas the
[three required index divisors](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#exact-bounds-for-three-pell-fields)
have 353, 45 and 3423 digits respectively. A bounded nondecreasing
integer product would stabilize and yield a witness by the corresponding
order criterion. \(\square\)

More generally the odd squarefree products in the [two sweep tests](ERDOS_364_FORCED_PRIME_GROWTH.md#the-two-tests)
can stabilize **only at 1**. In the power test a stable value \(M>1\)
would be odd, giving a forbidden exponent by Theorem 3. In the Pell
test it would be a nonfundamental index by Theorem 4. Thus the power
sweep for even \(b\) stabilizes exactly when \(b^2-1\) is powerful,
and the Pell sweep exactly when \(R=1\) and the fundamental trace
is powerful. In either row once \(M=M_B>1\), the corresponding
\(W_M=b^{2M}-1\) or \(T_M\) has a simple prime. In the Pell case
\(R\mid M\) already ensures \(T_M^2-1\) is powerful.
[The forcing lemma](ERDOS_364_FORCED_PRIME_GROWTH.md#the-two-tests)
places such a prime in \((B,W_M]\) and forces it into the product.
This guarantees at least one new prime at each continuation.

### Certified primes beyond the four cutoffs

There are also direct counts, independent of the height theorem and
the weighted estimates. Let \(M=M_B\) at the cutoffs of the
[four-product table](ERDOS_364_FORCED_PRIME_GROWTH.md#four-recorded-products).
The following are lower bounds on the number of distinct primes dividing
\(M_{W_M}/M\). The last column gives one such prime in each row.

| Sweep | \(B\) | Certified count | Example |
|---|---:|---:|---:|
| Base two | \(10^9\) | 6 | 1591582393 |
| \(D=7\) | \(10^8\) | 9 | 106988897 |
| \(D=4099215\) | \(10^8\) | 21 | 239919971 |
| \(D=39028039587479\) | \(10^8\) | 89 | 100205251 |

The six [binary certificates](verify_erdos_364_power_center_certificate.py)
use indices dividing the original product of 789 primes. For Pell, the
[certificates and verifier](erdos366/check_continuations.py) start
with \(R=7,1,1\), respectively. A row \((p,j)\) certifies
\(p\parallel T_j\) with \(j<p\) dividing the product so far. The rank
of \(p\) divides \(j\), and lifting preserves valuation one at that
rank. Thus every such \(p\le B\) belongs to \(M\) by induction.
The verifier never adds a prime above \(B\) to the working product.
For every certified \(p>B\) we have \(j\mid M\) and \(p\nmid M\), so
\(p\parallel T_M\). The same lifting works for the power row.
Now apply the forcing lemma. The displayed primes also verify the
first-prime upper bounds \(W_Q\) and \(T_{RQ}\) in the four-product
table, since they are less than \(2^{Q-1}\) in their respective rows.

The verifier uses the continued fraction up to the first positive
norm-one convergent, computing both coordinates modulo
\(4D\prod p^2\) over the rows. It evaluates the traces by doubling.
Trial division proves primes up to \(10^{11}\) and the Lucas test
described below proves the larger ones. The candidates for the first
and third Pell fields came from extending the search through
\(150000000\). For the middle field we instead tried primes of the
form \(4jk\pm1\) for divisors \(j\) of the original product and
\(1\le k\le250000\). Only the successful certificates are required.

In particular the count of eight for \(D=4099215\) follows without
(F) or (W). The other three exponential counts in the table still
require those estimates.

## Both binary signs in #936

**Corollary 6 (Binary neighbors).**
For \(m\ge1\) the only powerful \(2^m\pm1\) are \(2^1-1=1\)
and \(2^3+1=9\).

*Proof.* For \(m\ge3\) the number \(2^m\) is cube-full. Apply
`uniform` in the appropriate direction to obtain \(m<456\).
Among the 910 signed cases with \(1\le m\le455\), the
[checker](erdos366/check_repair.py) verifies a simple prime in
each of the 908 other values. \(\square\)

The [factorial signs](ERDOS_936_977_SIMPLE_DIVISORS.md#a-finite-bound-for-all-four-sequences)
are separate.

## Coverage of the finite test

*Proof of Lemma 2.* Put \(L=2^{76}\). A neighbor \(h\) satisfying
the restriction in the lemma has the unique form
\[
 h=c b^3 a^2,\quad c\mid 2p,\quad (b,2p)=1,\quad b\ \text{squarefree}.
\]
Take the parity of the valuations at \(2,p\) in \(c\), and every
other prime of odd valuation in \(b\). The latter have valuation
at least three. Conversely every such product passes the restriction.
For each odd prime \(5\le p<228\), the [enumerator](erdos366/repair.cpp)
takes \(h=x-1<2^{\lceil228/p\rceil}\) and tests \(h+2\).
This gives 259 hits from 30,780,579 choices. The checker applies
\(x^p<2^{228}\) exactly.

At \(p=3\) both neighbors are at most \(L\). Split at \(B=5400\).

* If both \(b\)'s are at most \(B\), the squarefree part \(D\) of
  \(x^2-1\) satisfies \(1<D\le6B^2\), since the exceptional primes
  can each occur only once in \(D\). Solve \(x^2-Dy^2=1\) by the
  [continued-fraction argument](ERDOS_366_EVEN_POWERS.md#fourth-powers-through-the-cutoff).
  The norm of convergent \(i\), numbering from zero, is
  \((-1)^{i+1}d_{i+1}\) and all solutions occur before the numerator
  reaches \(L\). Test \(D/\gcd(D,6)\mid y\), necessary at every
  prime of \(D\) outside \(2,3\), and both neighbors exactly.
  The 106,362,901 fields give 2,657,458 Pell solutions and 132 hits.
* If either \(b>B\), enumerate that side through \(L\) and test
  both possible opposite sides \(h\pm2\) in range. There are
  6,030,991,326 such \(h\) and no hits. Repetitions across the two
  searches would be harmless.

For the exact test, remove primes through 40000, rejecting a simple
prime outside the two exceptions. Since \(40000^5>L\), at most four
prime factors remain with multiplicity. A powerful remainder must be
a square or cube, and conversely. Integer comparisons correct the
square root and the cube root uses bisection.

To speed up the second case, first remove primes through 127 with
the same rejection rule. Every nonsquare powerful remainder is
\(a^2b^3\) with both factors free of these primes, \(b>127\)
squarefree, \(a<200000000,\ b<43000000\). Enumerate these 844,798,905
products through \(L\) and set three bits per product by atomic OR.
The test rejects only when a required bit is missing. All possible
matches go through the exact test, so collisions cannot give an
incorrect decision. The bit index uses the low 64 bits of a product
modulo \(2^{64}\). Ordinary products use at most 128 bits. The first
over-budget rough product is at most \(\max(43000000^3,256^2L)\)
by the checked bound on successive rough roots. The Pell recurrences
use partial quotients at most \(2\sqrt{6B^2}\), and side loops with
consecutive positive multipliers overshoot by at most a factor four
after the first term. In the higher-prime loop the budget is at most
\(2^{46}\), so even the first excess product fits 64 bits.

The [391 retained pairs](erdos366/repair_roots.txt) suffice. Using exact
powers and the trace recurrence, [the verifier](erdos366/check_repair.py)
finds a simple divisor in every required value.

| Value tested | Tests |
|---|---:|
| \(x^{2p}-1\) | 369 |
| \(P(C_p(x))\) | 344 |
| \(x^4-1\) | 132 |
| \(P(C_2(x))\) | 132 |
| \(P(C_4(x))\) | 94 |

For each test, including the binary signs above, the verifier checks
\(q\mid z,\ q^2\nmid z\) for a prime \(q\). Trial division covers primes
through 100000. Each larger prime has a [Lucas certificate](erdos366/repair_primes.txt).
A row \(q,a,\ell_1,\ldots,\ell_s\) gives the complete factorization
\(q-1=\prod\ell_i\) into previously proved primes. The checks
\(a^{q-1}\equiv1\bmod q\) and
\(\gcd(a^{(q-1)/\ell_i}-1,q)=1\) force order \(q-1\) at every prime
divisor of \(q\), proving primality. PARI/GP 2.15.4 and the
[Cunningham tables](https://homes.cerias.purdue.edu/~ssw/cun/pmain1126a.txt)
supplied candidate factors. The verification needs neither. \(\square\)

## Reproduction and assurance

Use the pinned [Nam checkout](https://github.com/NathanNam/erdos366-conditional/tree/786dd577ad972747f004230426daedb5290c8178)
and [OpenAI checkout](https://github.com/openai/math/tree/d8a83e95f2784780115951f4e26343f0de305676),
with the latter's Beal modules built as for the
[adjacent-full checker](erdos366/check_adjacent_lean.py). From the
repository root, set NAM and MATH to the respective checkout roots.

~~~sh
d=research/arithmetic/erdos366
python3 "$d/check_nam.py" "$NAM" "$MATH" --jobs 6
g++ -std=c++20 -Wall -Wextra -Werror -O3 -fopenmp "$d/repair.cpp" -o /tmp/repair366
OMP_NUM_THREADS=14 /tmp/repair366 > /tmp/roots366.txt
python3 "$d/check_repair.py" /tmp/roots366.txt
python3 "$d/check_continuations.py"
~~~

[The Lean checker](erdos366/check_nam.py) checks revisions including
Mathlib d13f23b7 and matches all 809 OAI sources byte for byte. It
reuses compiled OAI and Mathlib libraries. Lean 4.34.1 rebuilt the 43
Nam modules for Consecutive and accepted the local
[width-three theorem](erdos366/NamCenter.lean), covering the strict
size bound in Theorem 1. The axiom queries for comparison, uniform,
original_bound, three_three, powerful_three, by_square_part and
NamCenter.width_three returned only propext, Classical.choice and
Quot.sound. The unrelated conditional wrapper was inspected separately.
This was a local Lean check without proof export or independent kernel
replay.

The finite checks used GCC 13.3.0 and Python 3.12.3. The bit table takes
4 GiB. The Python checker alone verifies the retained list against a
direct sieve through the smaller of 100000 and each enumeration cap,
then verifies the 167 Lucas rows and the simple divisors. Only the C++
run checks exhaustiveness at full height. The three Pell sweeps and the
base-two sweep with its six additional certificates were also replayed
using the commands in the linked proof. These computations are internal
and outside Lean.

A second full run built with `-DKERNEL_LIMIT=7200` covered 189,089,636
fields, 3,568,281 Pell solutions and 5,209,934,902 large sides. It
returned the same 391 pairs after sorting. The verifier rejected test
copies with a missing pair or a corrupted Lucas witness.
