# Which gaps occur in the cubic family of powerful triples?

Write \(x<y<z\) for positive powerful integers, \(b=z-x\) and
\(h=\min(y-x,z-y)\). A number is powerful if every prime divisor has
exponent at least two. This includes 1. Call a triple **primitive** if
\(\gcd(x,y,z)=1\). Pairwise coprimality is stronger.

The question comes from the spacing problem in the remarks on Erdős #364.
The cubic family in [justin, Theorem 2 and Corollary 3](https://hexagonmath.org/pdf/2612.02694v2#page=1)
explains a sharp constant at \(h=2\). Its rational parameter also allows a
classification for every fixed \(h\). The denominator forces a cube at
each odd prime of \(h\) in the primitive case. Conversely, powerful pairs
at a different prescribed distance supply the numerator.

| Restriction on the triple | Exactly the gaps \(h\) admitting the cubic family |
|---|---|
| None | \(h\) even with powerful odd part |
| Primitive | \(2s^3\) with \(s\) odd, or \(4s^3\) with any \(s\) |
| Pairwise coprime | \(2s^3\) with \(s\) odd, or \(4s^3\) with \(s\) even |

Here \(s\) is a positive integer. The table and infinite constructions
are unconditional. Its interpretation as an exhaustive list of small
spans uses the preprint's small-gap theorem, retained as an explicit
hypothesis below.

## Exact classification

**Theorem 1 (Cubic triples).**
For \(t>1\) rational consider
\[
 (x,y,z)=\frac h2\big((t-1)(2t+1)^2,(t+1)(2t-1)^2,4t^3\big). \tag{1}
\]
In each row of the table, a positive integer \(h\) occurs for a powerful
integer triple of that type if and only if it meets the stated condition.
For each admissible \(h\) there are infinitely many such triples, with
\(x\to\infty\) and \(b^3/x\to 27h^2/16\).

*Proof.* The first two coordinates are \(h(4t^3-3t\mp1)/2\).
Consequently \(y-x=h\), \(z-y=h(3t-1)/2>h\), and
\[
 b=h(3t+1)/2,\qquad 2(2b-h)^3=27zh^2. \tag{2}
\]
The limit follows as \(t\to\infty\).

Let \(p\) be an odd prime dividing \(h\) with exponent \(a\).
If \(v_p(t)=-k<0\), each entry has valuation \(a-3k\).
If \(v_p(t)\ge0\), all three valuations are at least \(a\). When
\(a=1\), powerfulness of \(z\) would force \(p\mid t\) in the local
ring, leaving valuation one in \(x\). Thus the odd part is powerful,
and primitivity requires \(a=3k\) at every such prime.

Put \(a=v_2(h)\). If \(t\) is 2-adically integral and even, the first
two valuations are \(a-1\), so \(a\ge1\) and primitivity requires
\(a=1\). If \(t\) is a 2-adic unit, \(v_2(z)=a+1\) forces \(a\ge1\),
and both other valuations are at least \(a\). If \(v_2(t)=-1\), then
\(v_2(z)=a-2\), while \(v_2(t\pm1)=-1\) and \(v_2(2t\pm1)\ge1\).
Thus \(a\ge2\), primitivity requires \(a=2\), and pairwise coprimality
is impossible. Finally, if \(v_2(t)=-k\) with \(k\ge2\), all valuations
are \(a+1-3k\), necessarily zero in the primitive case. These alternatives
give exactly the necessary conditions in the table.

For sufficiency we use [W. L. McDaniel, Theorem 3, p. 87](https://www.fq.math.ca/Scanned/20-1/mcdaniel.pdf#page=3).
Every positive integer occurs infinitely often as the difference of
coprime powerful numbers. In particular for each \(d>0\) we can choose
unbounded integers \(r>d\) with \(r-d,r+d\) coprime and powerful, by
using the difference \(2d\). Both numbers are odd and \(\gcd(r,d)=1\).
This use includes \(2d\equiv2\bmod4\), the separate case in McDaniel's
proof where a Pell solution gives two coprime factors of a powerful number.

* For \(h=2s^3\) with \(s\) odd take \(d=s,\ t=r/s\). Formula (1) becomes
  \[
   ((r-s)(2r+s)^2,\ (r+s)(2r-s)^2,\ 4r^3).
  \]
  All entries are powerful. The first two are odd and units at every
  prime of \(s\), so their difference \(2s^3\) makes them coprime.
  They are also units at every prime of \(r\).
* For \(h=4s^3\) take \(d=2s,\ t=r/(2s)\). Now \(r\) is odd and we get
  \[
   ((r-2s)(r+s)^2,\ (r+2s)(r-s)^2,\ r^3).
  \]
  All entries are powerful and both first entries are coprime to \(r\).
  Their common primes must divide \(4s^3\), and primes of \(s\) are
  excluded. Thus the triple is primitive, and pairwise coprime exactly
  when \(s\) is even.

For the unrestricted row, whenever \(h/2\) is powerful, multiply
all three entries of a gap-two example by \(h/2\). In the remaining admissible case
\(v_2(h)=2\),
scale a gap-four example by its powerful factor \(h/4\). Products of
powerful numbers are powerful, and scaling preserves (1). \(\square\)

## From a cubic identity to a sharp span

The external input is the implication in [Theorem 2, equations (4)–(6)](https://hexagonmath.org/pdf/2612.02694v2#page=1)
of *Lower bounds for the span of three powerful numbers*, version 2,
16 December 2026. Assuming its joint radical inequality (J2), there is a
fixed \(\delta>0\) such that, for sufficiently large \(x\) and
\(h\le x^\delta\), either \(b>x^{2/5+\delta}\) or (1) holds. We may
decrease \(\delta\) to at most \(1/40\).

The two-coordinate input (J2) matches the [rational specialization](formal/square-full/README.md#proof)
in the repository. In lowest terms \(0<a_i<c_i\), the height of \(a_i/c_i\)
is \(\log c_i\). Take the two coordinates and the common squarefree cover
\(\operatorname{rad}(\prod_{i=1}^2 a_i(c_i-a_i)c_i)\). The logarithm of
this cover counts each prime once. The polynomial is fixed before the
coordinates are chosen. This gives precisely the bound in (J2) for
\((1-\rho)\log(c_1c_2)\) with an additive constant for each rational
\(0<\rho<1\). The deduction from (J2) to the small-gap alternative,
including its exceptional-curve analysis, remains an external assumption.
No numerical starting point follows here.

**Theorem 2 (Fixed smaller gap).**
Assume the small-gap alternative above.
Fix \(h\ge1\) and choose a row of the table. As \(x\to\infty\) over
triples in that row with smaller gap \(h\),
\[
 \liminf \frac{b^3}{x}=
 \begin{cases}
  27h^2/16 & \text{if the row admits }h,\\
  +\infty & \text{otherwise}.
 \end{cases}
\]
In the second case every sufficiently large such triple has
\(b>x^{2/5+\delta}\). The exclusion also holds for varying inadmissible
\(h\le x^\delta\). In the finite case the limit inferior is attained
along a sequence of consecutive terms of the increasing sequence of
powerful numbers.

*Proof.* Off (1), \(b^3/x>x^{1/5+3\delta}\) in the stated range.
On (1) apply Theorem 1. For fixed \(h\) the resulting examples have
\(b=O_h(x^{1/3})\). No three powerful numbers sufficiently far out
can have span at most \(2h\), by the same alternative with smaller gap
at most \(h\). Indeed in (2) a bounded span and positive integral gap
bound \(z\). This excludes an extra entry between \(x,y\) or within
\(h\) above \(y\). Any remaining intermediate entry \(w\) between
\(y,z\) forces (1) for \(x,y,w\) with the same \(h\), since the larger
exponent is impossible. Strict increase of \(4t^3-3t-1\) for \(t>1\)
fixes \(t\), hence \(w=z\). \(\square\)

## What remains outside the cubic family

**Proposition 3 (Upper bound for every gap).**
For every fixed \(h\)
there are infinitely many pairwise coprime powerful triples of smaller
gap \(h\) and \(b\le x^{1/2+o(1)}\), unconditionally.

*Proof.* Use McDaniel again, now at difference \(h\), to choose
\(x,y=x+h\) coprime and powerful. Put \(m=xy\), and let \(k\) count
its distinct prime divisors. Among the first \(L=2\cdot4^k\) integers
strictly above \(\sqrt{x+2h}\), inclusion-exclusion counts at least
\(L\prod_{p\mid m}(1-1/p)-2^k\ge2^k\) integers coprime to \(m\).
Choose one, \(u\), and put \(z=u^2\). Then \(z-y>h\).
Since \(m\ge k!\) and \(m\asymp_h x^2\), we have \(L=x^{o(1)}\).
Expanding \((\sqrt{x+2h}+L)^2-x\) gives the result. \(\square\)

**Question 4 (Gap one).**
Is the limit inferior of \(\log b/\log x\)
at \(h=1\) equal to \(1/2\)? Proposition 3 gives the upper bound.
Theorem 2 gives a conditional lower bound \(2/5+\delta\). In the
unrestricted row the same exponent is obtained on consecutive terms
by retaining the adjacent integers and replacing the third entry by
the nearest powerful neighbor on its side. This only decreases the span and
leaves the first entry unchanged or increases it.
This question concerns asymptotic spacing. Even a strict exponent gain
leaves the finite existence question for #364 undecided.
