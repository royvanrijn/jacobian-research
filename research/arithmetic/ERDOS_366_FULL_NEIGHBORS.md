# Full neighbors in Erdős problem 366

A positive integer is \(r\)-full when every prime dividing it has order at
least \(r\). The integer 1 is \(r\)-full for every \(r\).
[Erdős #366](https://www.erdosproblems.com/366) asks for a 2-full \(n\) with
\(n+1\) 3-full. Its weaker variant asks for two consecutive 3-full integers.
The [square-successor case](ERDOS_366_EVEN_POWERS.md#square-successors) is
treated separately. This note records what bounds for primitive sums give
for two consecutive integers. The [direct tests](#a-direct-search-for-fourth-full-integers-and-cubes)
exclude a 6-full neighbor of a cube-full integer. The
[unit-gap comparisons](#unit-gaps-beyond-the-direct-tests) give separate
conditional routes for general #366.

The [Nam and Nam bounds](ERDOS_366_NAM_BOUND.md#the-imported-bounds)
give \(n+1<2^{456}\) unconditionally in #366 and \(n+1<2^{172}\)
when both terms are cube-full. They also give the
[exact binary exceptions in #936](ERDOS_366_NAM_BOUND.md#both-binary-signs-in-936)
with a separate finite check. The older effective bounds below retain
their distinct proofs.

**Theorem (Heights of full neighbors).**
Let \(n\ge1\). If one of \(n,n+1\) is 3-full and the other is 6-full, then
\(n+1<2^{65}\). If one is 3-full and the other is 5-full, then
\(n+1<2^{129}\).

**Proposition (Order three in both neighbors).**
Assume Corollary 7.3 of the Beal manuscript. If \(n\ge1\) and \(n,n+1\) are
both 3-full, then each of them is divisible by a prime \(p\ge5\) of order
exactly three. In particular no positive 3-full integer is adjacent to a
positive 4-full integer. In a solution of #366, either \(n\) has a prime of
order two, or both \(n\) and \(n+1\) have a prime \(p\ge5\) of order three.

**Proposition (Effective cutoffs).**
With \(T_0(u)=u\) and \(T_{i+1}(u)=2^{T_i(u)}\), the
[imported rational inequality (A)](ALPOGE_ABC_RATIONAL_STATEMENT.md#the-imported-inequality)
gives \(n+1<T_3(151)\) for every solution of #366. Two consecutive
3-full integers \(n,n+1\) satisfy \(n+1<T_3(115)\).

**Proposition (Four-exponential alternative).**
From the separate maximum inequality every solution of #366 has
\(n+1\le T_4(6\cdot10^7)\), and two consecutive 3-full integers
\(n,n+1\) have \(n+1\le T_4(3\cdot10^7)\).

The theorem is a Lean theorem without hypotheses over OpenAI's
formalization. The first proposition is conditional on the written
manuscript. The four-exponential alternative follows from the
[maximum form](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#from-the-checked-log-inequality-to-the-maximum)
of the effective \(abc\) inequality. None of these statements excludes a
solution of #366 with \(n\) only 2-full.

## The primitive sum

For \(n\ge1\) the terms of
\[
 1+n=n+1
\]
are positive and pairwise coprime. The term 1 is \(r\)-full for every \(r\).
A bound for primitive sums of full integers therefore applies to two
consecutive full integers, with the order of the third term free.

## Heights from the formal bound

Write \(T,U,V\) for the three terms of a primitive sum in any order. The
public interface
[`RationalBounds`](sources/openai-beal-RationalBounds-d8a83e95.lean) of the
Beal formalization at
[release d8a83e95](https://github.com/openai/math/commit/d8a83e95f2784780115951f4e26343f0de305676)
contains the bound `c6`: if \(T\) is 3-full, \(U\) is 5-full and \(V\) is
6-full, then
\[
 0.40026\log T\le\log\bigl(U^{1/3}+V^{1/3}\bigr)+3.002+\frac{\log U}{30}.
 \tag{1}
\]
The [implementation](sources/openai-beal-Rational-d8a83e95.lean) derives
`c6` from the fiber of degree six, with the
[constants](sources/openai-beal-FiberNumbers-d8a83e95.lean) `valid_six` and
`expense_six`.

**Order six.** Let \(T\) be the 3-full integer among \(n,n+1\), let \(V\) be
the 6-full one, and put \(U=1\). Then (1) reads
\(0.40026\log T\le\log(1+V^{1/3})+3.002\). Suppose \(n+1\ge2^{65}\) and put
\(L=\log(n+1)\). Since \(V\ge2^{63}\),
\[
 \log(1+V^{1/3})\le\tfrac13\log V+V^{-1/3}\le\tfrac13L+2^{-21},
 \qquad \log T\ge L-\tfrac1n .
\]
Hence \((0.40026-\tfrac13)L<3.0024\), while
\((0.40026-\tfrac13)\cdot65\log2>3.0153\).

**Order five.** Let \(U\) be the 5-full integer and put \(V=1\). Suppose
\(n+1\ge2^{129}\). The same estimates with \(U\ge2^{126}\) give
\[
 \bigl(0.40026-\tfrac13-\tfrac1{30}\bigr)L<3.0024,
\]
while the left side is at least \(0.0335933\cdot129\log2>3.0037\).

The [Lean file](erdos366/Erdos366AdjacentFull.lean) proves the four
statements `six_then_three`, `three_then_six`, `five_then_three` and
`three_then_five` from
`rationalBounds (global_of_spectral @Spectral.inequality localBridge)`,
with no hypothesis. The [checker](erdos366/check_adjacent_lean.py) runs
Lean 4.34.1 on it inside a checkout of the release in which the four
modules of the [#939 height verifier](verify_erdos_939_height.py) are
built, and compares the axiom lists. Every theorem of the file uses only
`propext`, `Classical.choice` and `Quot.sound`. This is one local Lean
check. There was no proof export or verified-mode replay of this file, and
no audit of the imported formalization.

## The finite ranges

**Order six.** By the theorem, a 6-full neighbor of a 3-full integer is
excluded by the following finite assertion, the premise `sixScan` of the
Lean file: no 6-full \(N<2^{65}\) has a positive 3-full neighbor
\(N\pm1\). The Lean theorems `erdos_366_six_full` and
`erdos_366_weaker_six_full` deduce from it, with the definition of
`Nat.Full` in Formal Conjectures, that no \(n>0\) is 6-full with \(n+1\)
3-full and that no \(n>0\) is 3-full with \(n+1\) 6-full.

The [scan](erdos366/adjacent_full_scan.py) lists the 6-full integers below
\(2^{65}\) by increasing primes and tests both neighbors exactly. It first
compares its generator, its fullness test and its scan with the
factorization of every integer through \(10^6\), and it must find the
consecutive powerful pairs \(8y^2,x^2\) from \(x^2-8y^2=1\) below
\(2^{36}\). A second run covers every 3-full integer below \(2^{65}\)
without a prime \(p\ge5\) of order three. This particular script
has not been run. The first assertion follows from the stronger direct
4-full test below. The second class is larger than the 4-full class.

**Order five.** The density of 5-full integers suggests on the order of
\(10^9\) of them below \(2^{129}\); this is an estimate, not a count. No scan
of this range has been made.

**Order four.** For two consecutive 4-full integers the bound `c4_lt` gives
\(n+1<2^{74}\). The [#939 search](ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md#direct-coverage-of-the-public-height-bound)
covers this range. The Lean theorem `no_consecutive_four_full` is the case
\(a=1\) of its premise.

## A direct search for fourth-full integers and cubes

**Theorem (Two bounded neighbor tests).**

* For every 4-full \(1<A<2^{68}\), neither neighbor is powerful.
* For every cube \(1<A<2^{88}\), the only powerful neighbors occur at
  \((A,B)=(8,9),(12167,12168)\).

**Corollary (Orders six and three).**
No positive 6-full integer has a positive 3-full neighbor. In particular
a solution of #366 must have a prime of order two through five in \(n\).

*Proof.* The first test is the finite assertion of
[Pineda Montoya, Proposition 7.3](https://hexagonmath.org/pdf/2612.06748v1#page=40).
The [local calculation](verify_erdos366_neighbors.cpp) generates the
integers by adjoining prime powers in increasing order of their primes.
At a partial product \(a\), try every larger prime \(p\) with
\(ap^4<2^{68}\), and recurse on every \(ap^j<2^{68}\) for \(j\ge4\).
This gives each integer once by unique factorization. The prime table
through \(2^{17}\) suffices. The run tested 1,078,601 integers greater
than one and both signs, with no hit.

For cubes we use the factorization in
[Pineda Montoya, Lemma 6.3](https://hexagonmath.org/pdf/2612.06748v1#page=37).
For \(\epsilon=\pm1,\ z\ge2\) put \(t=z+\epsilon\). Then
\[
 z^3+\epsilon=t q,\qquad
 q=z^2-\epsilon z+1=t^2-3\epsilon t+3,\qquad
 \gcd(t,q)=\gcd(t,3).
\]
If \(3\mid t\) then \(q\equiv3\bmod9\). Thus \(tq\) is powerful
exactly when \(t\) has no simple prime except possibly 3 and
\(q/\gcd(t,3)\) is powerful. Put \(Z=\lfloor\sqrt[3]{2^{88}-1}\rfloor
=676414963\). Enumerate \(1\le t\le Z+1\) by the same prime recursion,
now permitting every positive exponent at 3 and requiring at least
two elsewhere. If the factor 4 is too large the factor 3 must still be
tried. The prime table suffices since \(\sqrt{Z+1}<2^{17}\).
Keep \(2\le t-\epsilon\le Z\). There were 73,108 candidates with
minus sign and 73,107 with plus sign. Only the plus sign gave hits,
at \(z=2,23\). The paper tests the larger range \(z<2^{30}\),
so its count of candidates differs. In particular \(12168=2^3\,3^2\,13^2\).

In both tests the integer checked for powerfulness is at most \(2^{68}\).
For the second test this follows from \(q\le Z^2+Z+1\).
Remove primes below \(2^{14}\), rejecting any multiplicity one. The
remaining cofactor has at most four prime factors with multiplicity,
so it is powerful exactly when it is a square or a cube, including one.

Now a 6-full integer next to a 3-full one must be below \(2^{65}\)
by the height theorem. It is 4-full and the other is powerful.
The first test excludes the pair unless the 6-full integer is one,
whose only positive neighbor is 2. This also supplies the mathematical
premise `sixScan` without formally checking the enumeration in Lean.
\(\square\)

From the repository root with GCC 13.3.0 run

~~~sh
g++ -std=c++20 -Wall -Wextra -Werror -O3 -fsanitize=signed-integer-overflow -fno-sanitize-recover=all research/arithmetic/verify_erdos366_neighbors.cpp -o /tmp/neighbors366
/tmp/neighbors366
~~~

All root estimates are corrected by integer comparisons. The computation
uses signed integers up to 128 bits with overflow traps. Its scope omits
general cube-full noncubes.

## Unit gaps beyond the direct tests

For \(A>1\) cube-full, \(B\) powerful with \(|A-B|=1\), put
\(X=\max(A,B)\). We separate the following external height claims.
Each includes the author's application of the cited spectral input.
None is established by the direct tests.

| Claim | Scope at unit distance | Source |
|---|---|---|
| (P48) | \(X<2^{81}\), improved to \(2^{80}\) for noncubes and \(2^{68}\) for 4-full \(A\) | [Pineda Montoya, Theorems A and B](https://hexagonmath.org/pdf/2612.06748v1#page=3), using OpenAI Theorem 10.2 and Lemma 10.3 |
| (P24) | \(A<2^{87.351}\), improved to \(2^{83}\) for noncubes | [Pineda Montoya, Theorem 4.1](https://hexagonmath.org/pdf/2612.06748v1#page=11) and Proposition 6.1, using OpenAI Theorem 3.3 |
| (J84) | \(X<2^{84}\) | [justin, Theorem 1](https://hexagonmath.org/pdf/2612.02830v1#page=1) at \(K=1\), using the independent-orders comparison |

The relative and rational comparisons have different hypotheses. In
particular the one-mark order-two input in the
[binomial argument](ERDOS_137_LARGE_SIMPLE_PRIMES.md#the-spectral-input)
does not by itself supply (P24). The applications of the spectral
inequalities may share inputs, so these routes give no independent
review of one another.

For noncubes let (F81) and (F84) denote the reported absence of hits
for both signs in \(1<A<2^{81}\) and \(2^{81}\le A<2^{84}\),
respectively. [Pineda Montoya, Lemma 6.3 and §11](https://hexagonmath.org/pdf/2612.06748v1#page=48)
reports 483,942,057 and 486,210,855 noncubes in these two CPU runs.
The decomposition \(A=z^3u^4v^5\) uses squarefree coprime \(u,v\)
and unrestricted \(z\). Each prime exponent congruent to 1 or 2 modulo
three contributes a 4 or 5 before division of the remaining exponent
by three. Thus \(uv>1\) selects the noncubes exactly. Neither large
run has been replayed here. The larger search up to \(2^{88}\) in that
paper and the [reported search through \(10^{31}\)](ERDOS_366_EVEN_POWERS.md#prior-bounded-computation)
are unnecessary for the following implications.

**Proposition (Conditional unit-gap classification).**
For cubes \(A>1\), any one of the three height claims suffices for the
two-pair list. For 4-full \(A>1\), (P48) alone excludes both signs.
For all cube-full \(A>1\), the two-pair list follows from (P48) and
(F81), or from either (P24) or (J84) with both finite bands.

*Proof.* In the cube and 4-full cases the respective bounds fall
inside the direct tests. Every other cube-full \(A\) falls in the first
band under (P48), or in the union under (P24) or (J84). This gives
the stated list and agrees with [Theorem 6.4](https://hexagonmath.org/pdf/2612.06748v1#page=37)
and [Corollary 2](https://hexagonmath.org/pdf/2612.02830v1#page=2).
Both pairs have \(B=A+1\). Thus the full list excludes every powerful
predecessor of a cube-full integer, including nonsquare successors in
#366. It also excludes consecutive cube-full integers. \(\square\)

**Corollary (Remaining noncubes).**
Assume (P48) alone. Any solution of #366 has \(A=n+1<2^{80}\)
with a prime of exponent three and another prime whose exponent is
at least four and is not divisible by three. Moreover \(A\) is nonsquare.

*Proof.* The cube case has no powerful predecessor by the direct test
and (P48). The fourth-full case has none either. Thus some prime has
exponent exactly three, so \(A\) cannot be a square. Since it is not a
cube, some other exponent is not divisible by three. Now apply the
noncube row of (P48). This reduction uses neither external finite band.
\(\square\)

## Consequences for blocks and powers

**Corollary (Powers of two and neighboring squares).**
Suppose neither neighbor of any 4-full integer greater than one is
powerful. Then the only powerful values of \(2^m\pm1\) for \(m\ge1\)
are \(1,9\), and \(N^2-1\) is never powerful for a powerful \(N>1\).

*Proof.* For \(m\ge4\) use \(A=2^m\). The first three exponents give
\((1,3),(3,5),(7,9)\). For the second assertion \(A=N^2\) is 4-full.
Thus (P48) alone gives both assertions by the direct 4-full test.
The complete two-pair classification also suffices since \(8,12167\)
are not 4-full. These are the exponential families of #936.
[Both signs and both factorial families](ERDOS_936_977_SIMPLE_DIVISORS.md#a-finite-bound-for-all-four-sequences)
have a separate finiteness proof from (A). See also
[Pineda Montoya, Corollary 7.2 and Proposition 7.3](https://hexagonmath.org/pdf/2612.06748v1#page=39).
\(\square\)

The second conclusion is the [square-successor exclusion](ERDOS_366_EVEN_POWERS.md#the-square-successor-equivalence)
and hence the width-three exclusion of #137. It implies #364. It does
not require the externally reported noncube searches under (P48).

## Order three in the written manuscript

[Corollary 7.3](sources/openai-beal-2026-12-14.pdf#page=35) of *Beal's
conjecture and primes of order three* states that in every primitive sum of
3-full integers at least two terms each have a prime divisor \(p\ge5\) of
order exactly three. Apply it to \(1+n=n+1\) with \(n,n+1\) both 3-full. The
term 1 has no prime divisor, so the two terms are \(n\) and \(n+1\). A
4-full integer has no prime of order three, which gives the second
assertion of the proposition. In a solution of #366 the integer \(n\) is
2-full; if it has no prime of order two it is 3-full, and the first
assertion applies.

For \(P(t)\) the product of the primes \(p\ge5\) of order exactly three in
\(t\), [Theorem 1.2](sources/openai-beal-2026-12-14.pdf#page=1) gives for
two consecutive 3-full integers
\[
 n+1<2^{65}P(n)^{37500/5027},\qquad
 n+1<2^{65}P(n+1)^{37500/5027},\qquad
 n+1<2^{42}P(n(n+1))^{17550000/4362877}.
\]
The corollary and the theorem are imported from the written manuscript,
including the finite computation in the proof of the corollary. They were
not checked here.

## Effective cutoffs

Let \(a+b=c\) be \(1+n=n+1\). If \(n\) is 2-full and \(n+1\) is 3-full, then
\[
 \operatorname{rad}(abc)\le n^{1/2}(n+1)^{1/3}<(n+1)^{5/6}.
\]
Put \(K_m=T_3(12m+90)\). Using (A) at \(m=5\) gives
\(c<K_5 c^{35/36}\), so
\[
 c<K_5^{36}=T_3(150)^{36}<T_3(151).
\]
For consecutive 3-full integers use \(\operatorname{rad}(abc)<c^{2/3}\).
At \(m=2\), \(c<K_2 c^{8/9}\), so \(c<T_3(114)^9<T_3(115)\).
Both comparisons use \(T_2(t+1)=T_2(t)^2\).
This also implies the following weaker bounds.

The maximum bound \(c\le\max\{T_4(10^7j),\operatorname{rad}(abc)^{1+\delta}\}\),
\(j=1+\lceil1/\delta\rceil\), at \(\delta=1/5\) gives
\(n+1\le T_4(6\cdot10^7)\). If \(n\) and \(n+1\) are 3-full, then
\(\operatorname{rad}(abc)<(n+1)^{2/3}\) and \(\delta=1/2\) gives
\(n+1\le T_4(3\cdot10^7)\). Thus #366 and its weaker variant each have at
most finitely many solutions, below a tower of four exponentials.

## What these bounds do not reach

The formal bounds come from one inequality,
`Fiber.on_PrimSum` in the implementation. For a fiber of degree \(d\) it
needs \(T\) to be \(m\)-full with \(m\ge3\) and a valid pair \((m,j)\), \(V\) to be
\(d\)-full, and \(U\) to be \(u\)-full with a rate \(r\ge0\) such that
\(ru+u/d\ge1\). It gives
\[
 j\log T-r\log U\le\log\bigl(U^{2/d}+V^{2/d}\bigr)+\text{expense}.
\]
The release proves three valid pairs:
\((d,m,j)=(6,3,0.40026)\), \((4,4,0.54638)\) and \((3,7,0.70260)\).
For two consecutive integers with \(V=1\) the coefficient of \(\log n\) is
\(j-r-2/d\) with \(r=\max(0,1/u-1/d)\).

- **A 2-full term.** In #366 the term \(n\) is only 2-full, so \(U=n\) with
  \(u=2\) and \(T=n+1\) with \(m=3\). Of the three proved pairs only
  \((6,3,0.40026)\) applies to a 3-full \(T\). It has \(r=1/3\) and
  coefficient \(0.40026-2/3<0\). The proved constants do not bound a
  solution of #366 in which \(n\) has a prime of order two.
- **Order four next to order three.** With \(T\) 3-full and \(U\) 4-full the
  coefficient is \(0.40026-1/12-1/3<0\). With \(T\) 4-full and \(U\) 3-full
  it is \(0.54638-1/12-1/2<0\). Among the cited Beal bounds,
  order four is covered by the written
  Theorem 1.2, whose clause for two terms that are 4-full outside the prime
  3 gives \(n+1<2^{57}\).
- **Order seven.** The bound `c3_lt` gives \(n+1<2^{112}\) for a 7-full
  neighbor of a 3-full integer. The theorem above is stronger.

[Theorem 15.3](ERDOS_366_EVEN_POWERS.md#necessary-conditions-for-an-arbitrary-pair)
of the progressions manuscript bounds three terms in progression and leaves
one term free at each of its centers.
