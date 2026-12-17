# Full neighbors in Erdős problem 366

A positive integer is \(r\)-full when every prime dividing it has order at
least \(r\). The integer 1 is \(r\)-full for every \(r\).
[Erdős #366](https://www.erdosproblems.com/366) asks for a 2-full \(n\) with
\(n+1\) 3-full. Its weaker variant asks for two consecutive 3-full integers.
The [square-successor case](ERDOS_366_EVEN_POWERS.md#square-successors) is
treated separately. This note records what bounds for primitive sums give
for two consecutive integers.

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
With \(T_0(u)=u\) and \(T_{i+1}(u)=2^{T_i(u)}\), every solution of #366 has
\(n+1\le T_4(6\cdot10^7)\), and two consecutive 3-full integers
\(n,n+1\) have \(n+1\le T_4(3\cdot10^7)\).

The theorem is a Lean theorem without hypotheses over OpenAI's
formalization. The first proposition is conditional on the written
manuscript. The cutoffs follow from the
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
without a prime \(p\ge5\) of order three. **The scan has not been run.**
Until it is, the exclusion at order six rests on the written corollary
below.

**Order five.** The density of 5-full integers suggests on the order of
\(10^9\) of them below \(2^{129}\); this is an estimate, not a count. No scan
of this range has been made.

**Order four.** For two consecutive 4-full integers the bound `c4_lt` gives
\(n+1<2^{74}\). The [#939 search](ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md#direct-coverage-of-the-public-height-bound)
covers this range. The Lean theorem `no_consecutive_four_full` is the case
\(a=1\) of its premise.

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
  it is \(0.54638-1/12-1/2<0\). Order four is covered only by the written
  Theorem 1.2, whose clause for two terms that are 4-full outside the prime
  3 gives \(n+1<2^{57}\).
- **Order seven.** The bound `c3_lt` gives \(n+1<2^{112}\) for a 7-full
  neighbor of a 3-full integer. The theorem above is stronger.

[Theorem 15.3](ERDOS_366_EVEN_POWERS.md#necessary-conditions-for-an-arbitrary-pair)
of the progressions manuscript bounds three terms in progression and leaves
one term free at each of its centers.
