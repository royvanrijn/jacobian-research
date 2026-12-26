# Effective \(abc\) and powerful numbers

Let \(\operatorname{rad}(m)\) denote the product of the distinct prime divisors of \(m\). A positive integer is \(s\)-full when every positive prime valuation is at least \(s\), with \(1\) included. Powerful means \(2\)-full.

## Imported height bound

Write \(T_0(u)=u\), \(T_{i+1}(u)=2^{T_i(u)}\), and \(B_j=T_6(10^{15}j)\). The external input in this note is the following assertion for every real \(\delta>0\) and every positive coprime sum \(a+b=c\):
\[
 c\ \le\ \max\{B_{1+\lceil1/\delta\rceil},\ \operatorname{rad}(abc)^{1+\delta}\}.       \tag{1}
\]
This is the maximum form of [OpenAI, *The abc conjecture*, Theorem A, (1.1) and §13.2](sources/openai-abc-2026-12-11.pdf), at release commit [2c4c41bc](https://github.com/openai/math/commit/2c4c41bc28c6b9ea621a8ca587988cfff55c269c). Section 13.2 specializes the height and contact count on \((\mathbb P^1,\{0,1,\infty\})\) and invokes [*Vojta’s conjecture and strong Bombieri–Lang*, Appendix A, Theorem A.1](sources/openai-vojta-2026-12-11.pdf) for the numerical threshold. The maximum in (1) is stronger than the multiplier form obtained by replacing it with a product. In the formal release, [the solution module](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/OAI/NumberTheory/ABC/Effective/Main.lean) derives `log_radical_bound` from `Rational.log_radical_bound_of_nonvanishing Line.nonvanishing one_target`. Its `explicit_abc_bound` declaration states the multiplier form. The separate audit of the printed Appendix A proof remains open. The next argument obtains (1) directly from a checked log inequality.

For every fixed \(0<\lambda<1\), apply (1) with \(\delta=1/\lambda-1\). If \(\operatorname{rad}(abc)<c^\lambda\), then \(c\le B_{1+\lceil1/\delta\rceil}\). This implication applies to the DAG’s existing strict-radical finiteness goal.

## From the checked log inequality to the maximum

The mathematical input used here is the **logarithmic** theorem in the [EffectiveABC challenge](sources/openai-effective-abc-challenge-0a7d702b.lean), lines 12, 21–28 and 57–64. In [OpenAI's solution at 0a7d702b](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Main.lean), the declaration is
`OAI.NumberTheory.ABC.Effective.log_radical_bound`. For \(0<\eta<1/2\), put
\[
 q=\lceil64000/\eta\rceil,\quad w=2^q,\quad d=2^{w^{50}},\quad H(\eta)=2^{d^3}.
\]
For positive naturals with \(a+b=c\) and \(\gcd(a,b)=1\) its conclusion is
\[
 \log c\ge H(\eta)\quad\Longrightarrow\quad
 \operatorname{rad}(abc)>c^{1-\eta}.                              \tag{L}
\]
Indeed the source defines the radical by a product over the finite set of prime factors. The casts are to real numbers, log is natural, \(c>0\), and exponentiation of the strict logarithmic inequality preserves its direction.

Set \(J(\eta)=T_4(50q+3)\). Since \(d^3=2^{3\cdot2^{50q}}\), we have \(H(\eta)\le T_3(50q+2)\). Also \(\log J(\eta)=(\log 2)T_3(50q+3)>H(\eta)\), by at least a doubling in the tower before multiplication by \(\log 2\). Thus (L) holds whenever \(c\ge J(\eta)\). For arbitrary \(\delta>0\), take
\(\eta=\min(1/3,\delta/(1+\delta))\) and \(j=1+\lceil1/\delta\rceil\).
Then \(1/\eta\le\max(3,j)\), \(50q+3\le10^7j\) and \((1-\eta)(1+\delta)\ge1\). Consequently
\[
 c\le\max\{T_4(10^7j),\operatorname{rad}(abc)^{1+\delta}\}.
\]
This implies (1) with room to spare. The same proof allows replacement of every \(B_j\) in the deductions below by \(T_4(10^7j)\). The [project 11 multiplier inequality](ALPOGE_ABC_RATIONAL_STATEMENT.md#the-numerical-radical-inequality) independently implies the numerical (L). Its bound (C) permits the smaller \(T_3(12j+79)\) for every use of \(B_j\) below.

## Uniform counts and a moving radical budget

Let \(N_\lambda(X)\) count ordered positive primitive sums with
\(c\le X\) and \(R=\operatorname{rad}(abc)<c^\lambda\).
For each integer \(q\ge128001\) set
\[
 H_q=2^{\,2^{3\cdot 2^{50q}}},\qquad \lambda_q=1-64000/q .
\]
In (L) take \(\eta=64000/q\). Then \(0<\eta<1/2\), the ceiling
in (L) is exactly \(q\), and \(\log c\ge H_q\) implies
\(R>c^{\lambda_q}\). Thus even for a budget depending on the triple,
\[
 R\le c^{\lambda_{q(c)}}\quad\text{is impossible if}\quad
 q(c)=\max\{q\ge128001:H_q\le\log c\}
\]
whenever the set is nonempty. The exponent in this lower bound tends to one as the
height grows. The choice \(q=128000\) is excluded by the strict hypothesis in (L).

For \(0<\lambda<1\) set \(q=\max(128001,\lceil64000/(1-\lambda)\rceil)\)
and \(Y=\min(X,\exp H_q)\). We have \(\lambda\le\lambda_q\), so
\[
 N_\lambda(X)=N_\lambda(Y)\le N_1(Y)
 \ll_\varepsilon Y^{1070000267/2000000686+\varepsilon}.
\]
The last step uses the [two-tall-term bound at unit budget](ABC_EXCEPTIONAL_SET_AND_POWERFUL_TRIPLES.md#exceptional-set-bounds-from-the-two-tall-terms).
Its constant is independent of \(\lambda\). With the additional
[two-factor estimate](ERDOS_943_RADICAL_AMPLIFICATION.md#the-unit-radical-budget),
the same inclusion gives \(N_\lambda(X)\ll_\varepsilon Y^{1/3+\varepsilon}\)
uniformly even for moving \(\lambda<1\). This changes the counting
exponent only. The cutoff \(Y\) stays the same and the new implied
constant is not evaluated. Either estimate gives a saving in the
exponent of \(X\) for moving budgets when \(H_q\le\theta\log X\) with
fixed \(0<\theta<1\). If \(H_q=o(\log X)\) the count is \(X^{o(1)}\).
Independently, for any fixed \(0<u<1\), just counting all ordered
pairs up to the cutoff for \(u\) gives \(O_u(1)\) simultaneously
for \(0<\lambda\le u\). Qualitative strict-radical finiteness alone
also suffices by inclusion in \(N_u\). This covers the earlier
small-budget counts with extra letter restrictions and every fixed
budget below one. It gives no constant bound at \(\lambda=1\).

## Original rows on small-budget charts

Take \(n=X^L\), positive primitive original rows \(A+B=C\) with
\(C\ge X^{h_0}\) for fixed \(h_0>0\), and
\(\operatorname{rad}(ABC)\le n^{K+o_X(1)}\) at each fixed \(L>0\).
If \(LK<h_0\), choose \(LK/h_0<u<1\). For all sufficiently large
\(X\) we get \(\operatorname{rad}(ABC)<C^u\). The uniform finite
set for this \(u\) has bounded heights, so eventually there are
**no** such rows. This works also for \(X/2<C\le X\) by choosing
\(LK<h_0<1\). In particular when \(K\) stays bounded and the height
limit precedes \(L\downarrow0\), the original rows disappear at each
sufficiently small fixed budget.

This settles the numerical [three-cap lift count](ABC_SHALLOW_RESIDUE_REGISTER_SATURATION.md#sharpness-and-the-lifting-requirement).
The argument uses primitivity, a lower height bound and all three
original radical caps. It says nothing about a raw congruence model,
a single alphabet, an auxiliary quotient with different height, or
an independent extraction argument for the hypothetical rows.

## Scope and replay of the external input

[Andrew Sutherland's verification report](https://math.mit.edu/~drew/abc/#EffectiveABC) ([retained copy](sources/sutherland-abc-2026-12-13.html)) uses OpenAI commit `0a7d702ba75db81ba09de7600adeefcd637588c1`, Lean 4.34.1 and Mathlib `d13f23b7`. The report records successful comparison for EffectiveABC, including the theorem above, and kernel checks of the solution. A comparison failure reported for MinimalFourTermException concerns a different challenge. The supplied [challenge file](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/EffectiveABC.lean) is a statement template with placeholders. Its SHA-256 matches the one served by MIT. The proof is in the solution export.

The [local replay](verify_erdos935_abc_export.py) used the two uncompressed EffectiveABC exports from that report. In verified mode, both con-ron and con-leche from the [Lean 4.36.0 Linux release](https://github.com/leanprover/lean4/releases/tag/v4.36.0) accepted 100030 declarations each. The complete solution export contains just the axiom declarations `propext`, `Classical.choice` and `Quot.sound`. The checker also compares the exported target type and the types and defining terms of `radical`, `wittLength`, `digitCount` and `heightThreshold` after resolving local indices and ignoring binder names. All matched. This narrow comparison relies on Sutherland's separate full challenge comparison for the imported library context. Two checkers on the same export share that input. There was no local Lean source rebuild or formalization of the deductions in this note.

To reproduce from the repository root, use Python 3.12.3, zstd and the indicated Linux binaries. The script checks the uncompressed export hashes, executable hashes and local challenge hash before replay. The large downloads stay outside version control.

```bash
mkdir -p .scratch/width3
(
  set -eu
  cd .scratch/width3
  for name in challenge solution; do
    file="EffectiveABC.$name.ndjson"
    curl -fLsS "https://math.mit.edu/~drew/abc/exports/$file.zst" -o "$file.zst"
    zstd -dfq "$file.zst"
  done
  curl -fLsS https://github.com/leanprover/lean4/releases/download/v4.36.0/lean-4.36.0-linux.tar.zst -o lean.tar.zst
  echo '2b7ab1ed8b92d2e6abfaf41344823b510064dbc9c0260cac73eb496ab2dea6eb  lean.tar.zst' | sha256sum -c -
  tar -I zstd -xf lean.tar.zst lean-4.36.0-linux/bin/con-ron lean-4.36.0-linux/bin/con-leche
)
python3 research/arithmetic/verify_erdos935_abc_export.py .scratch/width3 .scratch/width3/lean-4.36.0-linux/bin
```

## A uniform cutoff for primitive full triples

Suppose \(a+b=c\) is a positive primitive \((p,q,r)\)-full triple with integers \(p,q,r\ge2\) and \(1/p+1/q+1/r<1\). The greatest reciprocal sum strictly below one is \(41/42\). To see this, sort the orders as \(u\le v\le w\). For \(u\ge4\) the sum is at most \(3/4\). For \(u=3\), the choice \(v=3\) requires \(w\ge4\), and \(v\ge4\) gives at most \(1/3+2/4\). For \(u=2\), the choice \(v=2\) is impossible. The choices \(v=3,4,\ge5\) give upper bounds \(1/2+1/3+1/7\), \(1/2+1/4+1/5\), and \(1/2+2/5\), respectively. The first is attained at \((2,3,7)\).

The [radical inclusion](ABC_EXCEPTIONAL_SET_AND_POWERFUL_TRIPLES.md#radical-and-powerfulness-scopes) gives \(R=\operatorname{rad}(abc)<c^{41/42}\), since \(a,b<c\) and \(\operatorname{rad}(m)\le m^{1/s}\) for \(s\)-full \(m\). At \(\delta=1/41\), \(R^{1+\delta}<c\), so (1) gives **\(c\le B_{42}\)** uniformly in the orders. The [three-level bound](ALPOGE_ABC_RATIONAL_STATEMENT.md#consequences-for-full-triples-and-short-blocks) sharpens this to \(c<T_3(583)\). In particular the count is bounded as \(X\) grows throughout the range of the [high-powerful primitive counting result](POWERFUL_TRIPLES_ABC_ENDPOINT_TRANSFER.md) with reciprocal sum below one, by (1). A fixed-target count without a full target, or a count with common factors, needs its own reduction. For example, scaling an admissible triple by powers of a new prime can preserve fullness and produces unbounded height.

For [Erdős #939](ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md), \(R^4\le abc\le c^3/4\). Use \(\delta=1/3\) in (1) to obtain the sharper **\(c\le B_4\)** for any primitive 4-full solution. The same application of (C) gives \(c<T_3(127)\). The [extended search](ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md#direct-coverage-of-the-public-height-bound) rules out \(\max(a,b)<2^{74}\). The effective \(abc\) bound alone leaves a residual range. The [Family 385 height proof](Erdos939.lean) gives \(c<2^{74}\), so the search excludes every primitive 4-full sum.

## Erdős #364 and width three in #137

For an integer \(t\ge2\),
\[
 1+(t-1)(t+1)=t^2,\qquad
 R=\operatorname{rad}((t-1)t(t+1)).
 \tag{2}
\]
This is already a positive primitive sum. If \(t-1,t,t+1\) are powerful, \(R\le((t-1)t(t+1))^{1/2}<t^{3/2}\). Thus (1) at \(\delta=1/3\) gives **\(t^2\le B_4\)**. This is the effective version of [Granville’s reduction on p. 996](https://dms.umontreal.ca/~andrew/PDF/polysq3.pdf#page=6). It makes the [existence question](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md) a finite test with an astronomical upper limit. Equation (2) uses spacing one.

For width three in [Erdős #137](ERDOS_137_UNIFORM_SMALL_COEFFICIENT_COUNTS.md), the hypothesis is that the product in (2) is powerful. Any odd prime divides at most one term. When \(t\) is even the terms are pairwise coprime, so all three are powerful. When \(t\) is odd, one even neighbor has 2-adic valuation one and the other has valuation at least two. The middle term and the other even neighbor are powerful, and dividing the valuation-one neighbor by two makes it powerful. These conditions also suffice for the product to be powerful. In both parity cases the product itself gives \(R<t^{3/2}\), so **\(t^2\le B_4\)** here as well. In both problems [the stronger bound (C)](ALPOGE_ABC_RATIONAL_STATEMENT.md#consequences-for-full-triples-and-short-blocks) gives \(t^2<T_3(127)\). A witness for #364 is a width-three witness for #137 with start \(n=t-2\). The converse for width three requires the odd-center alternative to be excluded, or the particular witness to satisfy individual powerfulness.

The [progression estimates and odd-center reduction](ERDOS_137_ODD_CENTERS.md) separate the conditional exclusion of #364 from the remaining upper and lower neighbor tests in #137.

## The all-width exclusion through ten to the nineteenth

**Finite result.** For \(3\le k\le M\le10^{19}\), at least one prime
occurs exactly once in the product of \(M-k+1,\ldots,M\). This combines
a bounded exact enumeration with elementary estimates and Dusart's
prime-count bounds. It uses no \(abc\) hypothesis.

### A density test after one prime division

Let \(\mathcal A\) consist of integers with no simple prime above 13,
where simple means of valuation one. Put \(m=M-k+1\).
First suppose that \(m\ge2^{26}\) and \(m>256 k^2\).
The [finite checker](verify_erdos137_all_widths.cpp) supplies two facts.

* No \(t\ge2^{26}\) with \(t+2\le10^{19}\) has
  \(t,t+1,t+2\in\mathcal A\).
* Within \([1,10^{19}]\) any set of members of \(\mathcal A\) with
  minimum \(z\) and span at most \(\sqrt z/16\) has at most \(C=16\)
  elements. The run actually gives 12 as an upper bound.

For \(k\le17\) a powerful block would be wholly in \(\mathcal A\).
For \(18\le k\le20\) only 17 and 19 can be simple above 13 in a
member. Removing at most four positions leaves at least 14 entries in
at most five runs, one of length at least three. Both cases contradict
the first fact. This argument for \(k\le20\) only needs \(m\ge2^{26}\).

For larger widths write \(h_p=\lceil k/p\rceil\) and let \(s\) count
simple primes of the whole product. We have the general inequality
\[
  2k\le 2s+2C+\sum_{13<p<k}\big(h_p+\min(C,h_p)\big),              \tag{SD}
\]
summing over primes. To see it, remove at most \(s\) entries containing
a simple prime at least \(k\). Such a prime can divide only one entry.
Among the remaining entries let \(N_i\) count those with exactly \(i\)
simple primes above 13. Then \(\sum iN_i\le\sum h_p\), and
\(2(k-s)\le2N_0+N_1+\sum iN_i\). Clearly \(N_0\le C\).
For each entry contributing to \(N_1\) divide by its unique such
prime \(p\). The quotients for fixed \(p\) are distinct members of
\(\mathcal A\) of span at most \((k-1)/p\), less than
\(\sqrt{m/p}/16\) and hence less than \(\sqrt z/16\) for their
actual minimum \(z\). This gives \(N_1\le\sum\min(C,h_p)\).
The proof works at any height with a corresponding local bound \(C\).
In particular it specifies the density estimate needed at larger heights.

For every \(21\le k\le2\,000\,000\), the checker finds that \(2k\)
minus the right side at \(s=0\) is at least 2. A prime enters the sum
with cost 4 at \(k=p+1\). Subsequent increments at \(k=jp+1,\ j\ge2\)
are \(1+\mathbf1_{j<C}\). This checks all widths in one sieve.

### Complementary starts and widths

If \(k\le511\) and \(m<2^{26}\), the checker sieves the largest
simple prime of each integer up to \(2^{26}+511\). Multiples of each
prime except its square multiples receive that prime's label. A
nonzero sentinel on the other composites prevents mistaking a prime
power for a prime. For each start and tested width \(k\), let \(p\)
be the largest label in the block, or zero if none. If \(p\ge k\),
all admissible widths from \(k\) to \(p\) at this start have that
simple prime. Otherwise the checker tests primes \(q<k\) directly
for one multiple and a quotient prime to \(q\). This handles 1,558
residual blocks. For \(m\ge2^{26}\) these widths satisfy \(m>256k^2\).

Now take \(k\ge512\). If \(M\le2k\), a prime in \((M/2,M]\)
belongs to the block and occurs once. For \(512\le M<1200\) the
primes 509, 997 and 1193 cover the range, and for \(M\ge1200\)
[Dusart (6.5)](sources/dusart-primes-1002.0442v1.pdf#page=9)
gives the assertion by subtraction.
For \(2k\le M\le k^2\), the ratio \(\binom Mk/M^{\pi(k)}\)
is increasing in \(M\), by factoring out \(M^k\) in the numerator.
At \(2k\) it exceeds one since
\[
 2^{2k}>(2k+1)(2k)^{\pi(k)} .
\]
For \(512\le k<4096\) the checker bounds the base-two logarithm
of the right side above by the bit length of \(2k+1\) plus
\(\pi(k)\lceil\log_2((2k)^8)\rceil/8\).
For \(k\ge4096\), after taking natural logarithms and dividing by
\(k\), Dusart gives an upper bound
\(\log(2k+1)/k+(1+1.2762/\log k)(1+\log2/\log k)<1.26\),
decreasing from the endpoint. Use also
\(\binom{2k}k\ge2^{2k}/(2k+1)\).
Since each prime power in the binomial coefficient is at most \(M\)
by the factorial floor differences, there is a prime above \(k\),
necessarily simple for \(M\le k^2\).

For \(M>k^2\), \(\binom Mk\ge(M/k)^k>M^{k/2}\).
As in [Venkat, proof of Theorem 3.1](sources/venkat-ramanujan-primes-2611.00598v1.pdf#page=3),
at most \(\pi(Z)+\lfloor M/Z^2\rfloor\) prime divisors can be at
most \(Z\ge k\) or divide the block nonsimply. Indeed each larger
nonsimple prime has \(bp^2\) in the block, and for fixed \(b\)
there is at most one by spacing. If \(k\ge2\,000\,000\), take
\(Z=3k\). Dusart gives \(\pi(3k)<0.22k\) and
\(M/(9k^2)\le10^{19}/(9k^2)<0.14k\).
For smaller \(k\ge512\) and \(M\le257k^2\), take \(Z=2k\).
The checker verifies \(\pi(2k)+64<k/2\) throughout.
Otherwise \(m>256k^2\) and \(m\ge2^{26}\), as needed for (SD).
This exhausts the domain.

### Enumeration and replay

Every member of \(\mathcal A\) has a unique form \(h r^2\) with
\(h=d b^3,\ d\mid30030,\ b\) squarefree and coprime to 30030.
Assign odd valuations at primes through 13 to \(d\) and odd valuations
at larger primes to \(b\), leaving even nonnegative exponents. Conversely
every such number belongs to \(\mathcal A\). Enumerate all \(h\) using
\(b\le\lfloor(10^{19})^{1/3}\rfloor=2154434\).

Split at squares \(u^2\) beginning with \(u=8\), taking
\(v=u+\min(2^{\lfloor\log_2u\rfloor},2^{19})\) for the next root.
On the job \([u^2,v^2)\), truncate at the height limit and use bins
of length \(w=2^{\lfloor\log_2u\rfloor}/8\) in integer coordinates.
Since \(v\le2^{1+\lfloor\log_2u\rfloor}\), for any first point \(z\)
in the job we have \(w\ge\sqrt z/16\). Below 64 the span bound
permits at most one point. Include an extra bin beyond the job,
still capped at \(10^{19}\), so any qualifying set is contained in
the first point's bin and the next. The same holds for triples
starting at \(t\ge2^{26}\). The checker counts bins and scatters
the exact values into the corresponding ranges of a single array,
testing both successors of every possible triple start there.
It uses integer-corrected square roots, wide products for \(hr^2\),
and a checked 32-bit job size for offsets. The total excludes the
overlap and must equal the separate sum of
\(\lfloor\sqrt{10^{19}/h}\rfloor-\lfloor\sqrt{63/h}\rfloor\).
This consistency check shares the coefficient list with the scan.

Replay from the repository root with GCC 13.3.0 and OpenMP.

~~~sh
g++ -std=c++20 -O3 -Wall -Wextra -fopenmp research/arithmetic/verify_erdos137_all_widths.cpp -o /tmp/verify137
OMP_NUM_THREADS=12 /tmp/verify137
~~~

~~~text
widths 21..2000000 minimum_slack 2
low_starts 67108863 residual_blocks 1558
top 10000000000000000000 coefficients 6155735 jobs 6047 total 31531893728 expected 31531893728 maximum_pair_of_bins 12 consecutive_triples 0
PASS
~~~

This is an internal finite computation. Together with the
[three-level cutoff (F)](ALPOGE_ABC_RATIONAL_STATEMENT.md#an-all-width-cutoff-for-erdős-137)
it confines any witness to \(10^{19}<M<T_3(150)^{10}\).

### How the density test depends on Erdős 942

Let \(C(X)\) be the largest size of a subset of
\(\mathcal A\cap[1,X]\) with minimum \(z\) and span at most
\(\sqrt z/16\). Let \(H(X)\) be the maximum, over integers \(q\ge1\),
of the number of powerful integers in
\([q^2,(q+1)^2)\cap[1,X]\). For \(X\ge1\),
\[
 \frac{H(X)}{32}\le C(X)\le128H(X).
\]
Indeed the integer points of a square interval lie in
\([q^2,q^2+2q]\), covered by 32 intervals of length \(q/16\).
Conversely in a set counted by \(C(X)\), split by the 64 possible
values of \(d\) in the enumeration. Dividing by \(d\) leaves powerful
integers with square roots in an interval of length at most
\(1/(32\sqrt d)\). Each class therefore meets at most two square
intervals. Thus a uniform logarithmic upper bound of a given power
for \(C(X)\) is equivalent to that power for the occupancy in #942.

For every \(\varepsilon>0\) and all sufficiently large \(X\),
\[
 \frac{\log X}{\log\log X}\ll C(X)
       \ll_\varepsilon X^{24/211+\varepsilon}.
\]
The upper bound follows from the
[two-cubic estimate](ERDOS_942_COPRIME_SQUARE_INTERVALS.md#uniform-upper-bound-from-two-local-cubics).
For the lower bound use simultaneous approximation as in the
[occupancy problem](ERDOS_942_COPRIME_SQUARE_INTERVALS.md).
For large \(r\), take \(r\) distinct primes \(p_i\le r^2\) by Dusart,
and put \(Q=128r^3\). Partition the unit cube in dimension \(r\)
into \(Q^r\) equal boxes. Two of the fractional-part vectors of
\(j(p_i^{-3/2})_i\), \(0\le j\le Q^r\), occupy one box.
Their index difference \(1\le q\le Q^r\) gives positive integers
\(a_i\) with \(|q-a_i p_i^{3/2}|<1/128\).
The powerful numbers \(a_i^2p_i^3\) are distinct by their squarefree
parts. Their span is at most \(q/32\), less than \((q-1/128)/16\).
They lie below \((Q^r+1)^2\), which is at most \(X\) for
\(r=\lfloor\log X/(10\log\log X)\rfloor\) and large \(X\).

In (SD) one may use \(C(M)\) in the first term involving the cap
and \(C(M/p)\) inside each minimum. No constant works at all heights.
There is also a separate width obstruction. Even without the cap
terms, \(\sum_{13<p<k} h_p\ge k\sum_{13<p<k}1/p>2k\) eventually
by divergence of the reciprocal prime sum. Thus extending this
test to all widths requires more information about overlaps between
the prime divisibilities, or a growing cutoff in place of 13.

## Multiplier targets for the two primitive questions

A restricted inequality \(c\le K\operatorname{rad}(abc)^{11/10}\)
would suffice at the constants below. **Neither multiplier bound
has been proved here.** The log theorem (L) has a very large height
threshold and cannot be used at these constants. At \(\eta=1/4\)
it does give \(c<T_4(12800003)\) in both cases since the radicals
are strictly below \(c^{3/4}\).

**Three consecutive powerful integers.** For a center \(t\), put
\(c=t^2\) in (2). The plain radical bound gives \(K>t^{7/20}\),
or about \(5.01\cdot10^7\) at \(t=10^{22}\). There is an extra
factor from the [Pell kernels](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#pell-descent-and-minimal-repair).
Write \(t+i=b_i^3 a_i^2\) with \(b_i\) squarefree, and
\(D=b_{-1}b_0b_1\). Then \(D\ge14\). Indeed \(4\mid t\).
For \(t\equiv4\bmod8\) the odd outer kernels are 3 and 5 modulo 8,
giving \(D\ge15\). Otherwise the outer product \(q\equiv7\bmod8\)
is either at least 15 or equal to 7. In the latter case the fundamental
Pell unit is \(8+3\sqrt7\) (test second coordinates 1 and 2).
The trace \(t\) comes from an odd power, so \(v_2(t)=3\) by the
odd Chebyshev expansion in the linked proof. Thus \(2\mid b_0\).
Consequently
\[
 R\le\sqrt{(t^3-t)/D},\qquad K>14^{11/20}t^{7/20}.
\]
The all-width exclusion above forces \(t+1>10^{19}\), so even
\(K\le19\,070\,866\) would suffice using only this local search.
With a separate exclusion through \(t=10^{22}\), the sufficient
constant rises to \(213\,978\,638\). We do not use that larger
reported search as a premise.

**Primitive four-full triples.** Here \(R^4\le abc\le c^3/4\).
The [finite search](ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md#exhaustive-search-in-a-finite-height-range)
gives \(c>10^{22}\), hence \(K>4^{11/40}10^{22\cdot7/40}\),
approximately \(10364.93\). In fact \(abc/R^4\ge2\). Otherwise
each term is a fourth power by primitivity, contrary to the descent
below. Thus \(R^4\le c^3/8\) and
\[
 K>8^{11/40}10^{22\cdot7/40}>12541.
\]
A bound with \(K\le12541\) would therefore suffice.

For the descent, suppose \(x^4+y^4=z^2\) with \(z\) least positive
and \(x,y>0\). The pair is coprime and, modulo 4, one is even,
say \(y\). Parametrize the primitive right triangle as
\(x^2=r^2-s^2,\ y^2=2rs,\ z=r^2+s^2\), with \(r>s\) coprime
and \(r\) odd by reduction modulo 4. Thus \(r=u^2,\ s=2v^2\).
The primitive triangle \(x^2+(2v^2)^2=u^4\) similarly gives
\(u^2=h^2+j^2,\ v^2=hj\) with \(h,j>0\) coprime. Both are squares,
giving a new solution with right-hand square root \(u<z\).
The parametrization used twice here follows by factoring the square
of half the even leg into the coprime half-sum and half-difference
of the hypotenuse and odd leg.

## Erdős #137 with growing width

The closest precedent is [Granville, *On the scarcity of powerful binomial coefficients*](sources/granville-powerful-binomial-coefficients-1999.pdf), §3, Proposition 3 and (3), which extracts a three-term window and applies (2). Theorem 1 treats the binomial coefficient with \(3\le k\le M/2\), where \(M\) is the last entry. To transfer a simple prime from \(\binom{M}{k}\) directly to the unnormalized product it must exceed \(k\). Corollary 4(ii) supplies such a prime for all sufficiently large widths, since the product of the simple primes at least \(k\) grows exponentially with \(k\). The argument below quantifies the small-width part for the unnormalized product itself and gives two ways to cover the other widths.

Write the block as \(n+1,\dots,n+k\), \(n\ge0\), \(k\ge3\), and assume its product is powerful. For each member \(m=f_m q_m\), let \(f_m\) be the product of the primes with valuation exactly one in \(m\). Then \(q_m\) is powerful and \(f_m\) has support on \(p<k\), since a prime \(p\ge k\) can occur in at most one member. The product over the block satisfies
\[
 \log\prod_m f_m
 \le \sum_{p\le k}(k/p+1)\log p
 \le k\log k+2\vartheta(k)
 \le k\log k+8k\log 2 ,
\]
where \(\vartheta(k)=\sum_{p\le k}\log p\). For the second inequality use \(\log(k!)\ge\sum_{p\le k}\lfloor k/p\rfloor\log p\). For the last, sum \(\vartheta(2m)-\vartheta(m)\le\log\binom{2m}{m}\le2m\log2\) over dyadic \(m\) up through the least power of two covering \(k\).

Divide the block into \(j=\lfloor k/3\rfloor\) disjoint consecutive triples, discarding at most two final members. Some triple centered at \(t\) has \(f_{t-1}f_tf_{t+1}\le(2^8k)^{k/j}\le 2^{45}k^3\). The last inequality uses \(k/j\le3+2/j\le5\) and \(k\le3j+2\le5^j\), so \(k^{2/j}\le25<2^5\). Since \(\operatorname{rad}(m)\le\sqrt{mf_m}\), (2) gives
\[
 R<2^{45/2} k^{3/2} t^{3/2}.
\]
If \(k\le n^{1/4}\), use \(k\le t^{1/4}\) and \(\delta=1/32\) in (1). When \(t^2>B_{33}\), the inequality forces \(t^{17/256}<2^{1485/64}\), hence \(t<2^{350}\). In (3) one may replace \(B_{33}\) by \(T_3(475)\) using (C). In this width range every powerful block therefore satisfies
\[
 n\le \max\{2^{350},\lfloor\sqrt{B_{33}}\rfloor\}.                         \tag{3}
\]

[Tao, arXiv:2603.27990v3, Lemma 3.1](https://arxiv.org/html/2603.27990v3#S3) states \(k<n\) for any powerful block and \(k\le \exp((\log n)^{2/3+o(1)})\) as \(n\to\infty\). Thus there is \(N_0\) such that every candidate with \(n>N_0\) is covered by (3). Using (1) and this width input, there are only finitely many pairs \((n,k)\). That route to an explicit all-width search requires a numerical \(N_0\), or a numerical exclusion for the complementary widths from another source, followed by a certificate covering the remaining pairs. The small-width threshold (3) uses only (1) and the displayed elementary estimates.

## Five entries and one square target

For \(M=n+k\), let \(S_k(n)\) count the primes occurring exactly once in the product of \(n+1,\ldots,M\). Call an integer \(u\ge2\) exceptional if
\[
  \operatorname{rad}((u-1)u(u+1))<u^{48/25}.                       \tag{4}
\]
The following implication is elementary and uses no \(abc\) hypothesis.

**Five-entry test.** Suppose \(M\ge 2^{10^6}\) and \(10^4\le k\le\sqrt M\). Split the block from the left into \(\lfloor k/5\rfloor\) disjoint groups of five, ignoring the final remainder. Then
\[
 S_k(n)<k/2000\quad\Longrightarrow\quad
 \#\{t\text{ a group center}:u(t)=(t^3-3t)/2\text{ is exceptional}\}>k/1000 .
 \tag{5}
\]
Thus a sparse supply of simple primes forces many violations of one radical estimate at cubic arguments. The map \(u(t)\) is strictly increasing here. It is integral by parity, and
\[
 2(u-1)=(t+1)^2(t-2),\qquad 2(u+1)=(t-1)^2(t+2).
\]
In particular the radical in (4) divides the product of \(t^2-3\) and the five entries, since every prime in \(u(u^2-1)\) occurs in \(8u(u^2-1)\). This cubic substitution is the third Chebyshev polynomial evaluated at \(t/2\).

Let \(f_m\) again be the product of primes of valuation one in \(m\), now without assuming the whole block powerful. Put \(F_t=\prod_{i=-2}^2 f_{t+i}\). The radical in (4) is at most
\[
 (t^2-3)\left(F_t\,t(t^2-1)(t^2-4)\right)^{1/2}<t^{9/2}\sqrt{F_t}.
\]
For a nonexceptional image, \(u\ge t^3/4\) gives
\[
 F_t>2^{-8}t^{63/25}
      >2^{-11} M^{63/25},                                      \tag{6}
\]
using \(t>M/2\). The upper bound on the product of the \(f_m\) from the three-entry argument applies to the primes \(\le k\) in any block. Each prime \(>k\) contributing to an \(f_m\) occurs just once in the entire block. Hence
\[
 \prod_m f_m\le(2^8 k)^k M^{S_k(n)} .
\]
If at most \(k/1000\) centers have exceptional images, at least \(0.1989k\) centers satisfy (6), because \(\lfloor k/5\rfloor\ge k/5-1\). Comparing the two products and taking logarithms to base \(M\) yields
\[
 \frac{S_k(n)}k
 \ge 0.1989\cdot\frac{63}{25}-\frac12-\frac{11/5+8}{10^6}
 >\frac1{2000}.
\]
This proves (5). In particular, if its conclusion holds, two such centers differ by \(5j\) for some \(1\le j\le 400\). Otherwise more than \(k/1000\) centers with successive distances above \(2000\) would span more than \(k\) positions. Eventual separation for these finitely many shifts would suffice in this range even if infinitely many individual exceptional images survived.

## The complementary range and the exact minimum

Write \(D(x)=\pi(x)-\pi(x/2)\). The following explicit comparison uses [Dusart, Theorem 6.9, (6.5)](sources/dusart-primes-1002.0442v1.pdf), which gives
\[
 x/\log x\le\pi(x)\le(1+1.2762/\log x)x/\log x\qquad(x\ge599).
\]
All logarithms in this comparison are natural. Suppose \(\log k\ge10^4\). For \(x\ge k\) this gives
\[
 .49x/\log x<D(x)<.51x/\log x.                                 \tag{7}
\]
Indeed \(1+1.2762/\log(x/2)<1.001\) and \(\log x/\log(x/2)<1.001\). For \(x\ge3k/2\), monotonicity of \(x/\log x\) now gives \(D(x)>D(k)\).

For \(M\le k^2\) the following cases cover every offset.

* If \(0\le n\le k/2\), primes \(\le k/2\) occur at least twice and primes \(>k/2\) have the same valuations as in \(M!\). Hence \(S_k(n)=D(M)\).
* If \(k/2<n\le k\), each prime in \((M/2,M]\) occurs once, so \(S_k(n)\ge D(M)>D(k)\).
* If \(2k<M\le64k\), every prime in \((n,M]\) occurs once. With \(L=\log k\), the displayed bounds for \(\pi\) give
  \[
  \pi(M)-\pi(n)\ge \frac M{L+5}-(1+2/L)\frac{M-k}{L}
  \ge (1-448/L)\frac{k}{L}>D(k).
  \]
* If \(64k<M\le k^2\), then \(\binom Mk\ge(M/k)^k\ge64^k\). For each prime \(p\) its valuation in the binomial coefficient is a sum of floor differences, each zero or one, over \(p^j\le M\). Its entire prime power is thus at most \(M\). Primes \(p\le k\) contribute at most \(M^{\pi(k)}\). Each remaining prime exceeds \(\sqrt M\), occurs once and survives multiplication by \(k!\). Consequently
  \[
  S_k(n)\ge k\log(64)/\log M-\pi(k)>.9k/L>D(k).
  \]

In particular every block with \(M\ge2^{10^6}\) and \(M\le k^2\) has a simple prime, since then \(\log k\ge10^4\).

For any integer \(K\) with \(\log K\ge10^4\), suppose (5) has at most \(k/1000\) exceptional images whenever \(k\ge K\) and \(M\ge k^2\), with \(K^2\ge 2^{10^6}\). Then \(S_k(n)\ge k/2000>D(k)\) in this last range. With the complementary comparison this proves, for every \(k\ge K\),
\[
 \min_{n\ge0} S_k(n)=\min_{k\le x\le3k/2}D(x)=\min_{x\ge k} D(x)=\pi_R(k).
 \tag{8}
\]
Here \(\pi_R(k)\) counts the indices \(i\ge1\) whose Ramanujan prime, the least positive integer \(r\) with \(D(x)\ge i\) for all real \(x\ge r\), is at most \(k\). The function \(D\) is constant between successive integers including the left endpoint. This proves both the attainment via \(n\le k/2\) and the last equality. The comparison and (5) also prove (8) under eventual separation of the exceptional images for the 400 shifts above, for all sufficiently large \(k\).

[Venkat, Theorem 1.1 and §2](sources/venkat-ramanujan-primes-2611.00598v1.pdf) gives the eventual identity under ordinary \(abc\), using Granville’s uniform binomial bound in Lemma 2.2. The localization of the minimum here follows that argument. The five-entry test replaces the large-offset input with a local sparsity condition on a single cubic sequence and permits a numerical onset from a single exponent in (1).

## Explicit consequences for all widths

Let \(T\ge 2^{10^6}\) be an integer such that (4) fails for every \(u>T\). Then
\[
 \boxed{\quad S_k(n)=0,\ k\ge3\quad\Longrightarrow\quad M=n+k\le 2T.\quad} \tag{9}
\]
Indeed if \(M>2T\), the complementary comparison handles \(M\le k^2\). For \(M>k^2\) and \(k\ge10^4\), every group center \(t>M/2>T\) has \(u(t)>T\), contradicting (5). For \(3\le k<10^4\), suppose the block is powerful and take the last three entries with center \(v=M-1\). Each \(f_m\) divides \(k!\) and is less than \(2^{140000}\), since \(k<2^{14}\). Thus
\[
 \operatorname{rad}((v-1)v(v+1))<2^{210000}v^{3/2}<v^{48/25},
\]
contradicting \(v>T\). Also (8) holds for every \(k\ge\lfloor\sqrt{2T}\rfloor+1\).

The qualitative strict-radical finiteness goal at \(\lambda=24/25\) alone implies the existence of such a \(T\), by (2). For an explicit value, (1) at \(\delta=1/24\) suffices on sums \(1+(u^2-1)=u^2\) alone. Any exceptional \(u\) has \(u^2\le B_{25}\), so take \(T=\lfloor\sqrt{B_{25}}\rfloor\). This removes the need to quantify Tao’s asymptotic width bound in the all-width decision. A negative answer to #137 would still need to exclude every surviving pair with \(3\le k\le M\le 2T\) or use another argument. The tower in (1) puts a direct exhaustive computation far beyond reach.

## Erdős #365 and the Pell periods

For any positive consecutive powerful pair \(n,n+1\), write \(n(n+1)=D v^2\) with \(D\) squarefree. Powerfulness and coprimality imply \(D\mid v\) and \(\operatorname{rad}(n(n+1))\mid v\). Use (1) on \(1+n=n+1\). For \(n+1>B_{1+\lceil1/\delta\rceil}\), it gives
\[
 (n+1)^{1/(1+\delta)}\le \operatorname{rad}(n(n+1))
 \le \sqrt{\frac{n(n+1)}{D}}<\frac{n+1}{\sqrt D}.
\]
In particular \(D<(n+1)^{2\delta/(1+\delta)}\). The [exact Pell-period formula](ERDOS_365_CONSECUTIVE_POWERFUL_TARGET.md#exact-count-by-pell-periods) counts at most \(O(\log(X+2))\) pairs per kernel for \(n\le X\), since every fundamental positive norm-one unit has \(T\ge2\) when written as \(T+U\sqrt D\). Hence for every fixed \(\delta>0\) the pair count is
\[
  N(X)\le B_{1+\lceil1/\delta\rceil}
          + O\!\left((X+1)^{2\delta/(1+\delta)}\log(X+2)\right).
\]
This gives the known \(abc\)-conditional \(X^{o(1)}\) growth (see [Tao, discussion after (1.16)](https://arxiv.org/html/2603.27990v3#S1.SS2)) and makes the restriction on the Pell kernels explicit. The cutoff depends on \(\delta\). This yields an exponential bound with arbitrarily small fixed exponent for the period counting function \(A(Y)\). The polynomial bound for \(A(Y)\) required for the polylogarithmic count and the convergence question for the Pell rates both remain open.
