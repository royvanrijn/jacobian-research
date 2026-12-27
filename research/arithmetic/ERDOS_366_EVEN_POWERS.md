# Simple prime factors immediately before even powers

For a positive integer \(m\), let \(P(m)=\prod_{p\parallel m}p\). An integer is
powerful if \(P(m)=1\), and cube-full if each positive prime valuation is at
least three. In [Erdős #366](https://www.erdosproblems.com/366) the larger
number is cube-full and its predecessor is powerful.

The [unconditional center bound](ERDOS_366_NAM_BOUND.md#width-three)
and [finite power test](ERDOS_366_NAM_BOUND.md#a-common-finite-test)
give the odd simple divisor below for every \(r\ge3\), and for
\(r=2,\ a<2^{76}\). The unresolved square-center range is
\(2^{76}\le a<2^{114}\). The progression hypotheses below would
also cover this interval and cube-full centers that are not powers.

**Proposition (Square and cube-full centers).**

Assume the two progression inequalities specified below. If \(N>1\) is a square or cube-full, then \(N^2-1\)
has an odd prime factor of valuation one. In particular every \(a^{2r}-1\),
with integers \(a\ge2,\ r\ge2\), has such a factor. Apply the proposition to
\(N=a^r\), which is a square for \(r=2\) and cube-full for \(r\ge3\).
For \(r=1\), \(3^2-1=8\) is powerful.

With the manuscript's step-one Theorem 1.1 and an exhaustive odd-center
search, every square successor is excluded; see
[Square successors](#square-successors). The
[unit-gap classification](ERDOS_366_FULL_NEIGHBORS.md#unit-gaps-beyond-the-direct-tests)
also covers nonsquare successors under separate hypotheses.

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
through the even-center exclusion. The odd search below then closes the
width-three case under Theorems 1.1 and 15.3; see
[Square successors](#square-successors). Erdős #366 with nonsquare
successors remains open here.

## Even centers

For even \(N\ge2\) the integers \(N-1,N,N+1\) are pairwise coprime. A
powerful \(N\) with \(N^2-1\) powerful would give three consecutive powerful
integers, which [Theorem 1.1](sources/openai-powerful-progressions-2026-12-14.pdf#page=1)
with \(d=1\) excludes. This is the even-center exclusion of the
[width-three note](ERDOS_137_ODD_CENTERS.md#what-the-progression-estimates-give).
Unlike the two inequalities above, Theorem 1.1 rests on the manuscript's
step-one search, Proposition 16.1 with \(d=1\). We reran OpenAI's
unmodified programs for both steps on 17 December 2026 (about 1.8
core-hours, GCC 13.3.0 and Clang 18.1.3), and every recorded output was
reproduced byte for byte; see the [replay record](erdos366/openai-replay.txt).
This is a replay of their code, not an independent implementation of the
Section 16 reduction, and Theorem 15.4 remains an imported hypothesis.

The [separate Lean submission for step one](ERDOS_137_ODD_CENTERS.md#a-separate-lean-submission-for-step-one)
would also give the even-center exclusion directly if its full proof
is valid. This replaces only the even case in the written argument.
The odd-center inputs and the assumptions of the local Lean bridge
remain unchanged.

## Odd nonsquare centers

**Proposition (Odd nonsquare centers).**

Assume Theorem 15.3 of the
progression manuscript at \(D=1\) and \(b=\sqrt3\). If \(N>1\) is odd,
powerful and not a square, then \(N^2-1\) is not powerful.

Write \(N=r^2s^3\) with \(s\) squarefree. Then \(s\) is the product of the
primes of odd valuation in \(N\), and \(s\ge3\) because \(N\) is odd and
not a square.

**Height.** Suppose \(N^2-1\) is powerful. As for cube-full centers,
Theorem 15.3 with \(D=1\), \(b=\sqrt3\) and the column \(v_2(N)=0\) gives
\(A_0\log W_*(N)<15.625\). Every prime of \(s\) has valuation at least three
in \(N\), so \(s\mid T(N)\) and
\[
 Ns^3\le NT(N)^{3.09}\le W_*(N)<e^{15.625/A_0}<H:=5\cdot2^{129}
 \approx3.40\cdot10^{39}.
\]
Since \(N\ge s^3\), also \(s^6<H\), that is, \(s\le3{,}878{,}286\).
The [verifier](erdos366/certify_odd.py) checks the strict comparison with
\(H\) and the sixth-root cap by rational enclosures and integer arithmetic.
The [weighted restriction](ERDOS_137_ODD_CENTERS.md#the-weighted-restriction)
\(W_*(N)\ge s^{6.09}\) gives the smaller cap \(s\le3{,}080{,}844\); the
search covers the larger range so that it needs only \(Ns^3<H\).

**Upper and lower tests.** Here \(\gcd(N-1,N+1)=2\) and
\(8\mid N^2-1\), so \(N^2-1\) is powerful exactly when the odd parts of
\(N+1\) and \(N-1\) are both powerful. The first condition is the upper
test of the [odd-center reduction](ERDOS_137_ODD_CENTERS.md#two-lattices-for-the-upper-test):
in its notation \(C=m/\rho\) differs from the odd part of \(N+1\) only by
a power of two with exponent zero or at least two.

**Search.** The [search](erdos366/odd_centers.cpp) implements that
two-lattice proposition at height \(\lfloor H/s^3\rfloor\) for every odd
squarefree \(3\le s\le3{,}878{,}286\). It prints every odd powerful
\(N=sh^2\) with \(s\mid h\), \(Ns^3\le H\) and powerful odd part of
\(N+1\), possibly with repetitions. Beyond the written proposition it
uses the following reductions, each justified by the completeness proof.

- The ideal \(J=\mathbb Za+\mathbb Z(x+\theta)\) is enumerated as the
  primitive reduced form \([a,2x+\delta-1,c]\) with
  \(c=\operatorname{Nm}(x+\theta)/a\), so \(s=ac-x^2\) for \(\delta=1\)
  and \(s=4ac-t^2\), \(t=2x+1\), for \(\delta=2\). The proof shows
  \(\operatorname{Nm}(x+\theta)\ge a^2\), so \(a\le c\). Conjugating
  \(R,J,u,v\) replaces \(h\) by \(-h\) and the middle coefficient by its
  negative, so it is nonnegative. Both index-two ideals \((2,\theta)\) and
  \((2,\theta-1)\) are tried when \(s\equiv7\bmod8\). When \(s\equiv3\bmod8\)
  the prime two is inert and only \(\rho=1\) occurs; for \(\delta=1\) the
  only ideal is the ramified \((2,1+\omega)\) with \(\rho=2\).
- The products \(U^2V^3=\rho^2a^6R\) lie in \(\rho^2a^6O\), so
  \(\ell(u^2v^3)/(\rho^2a^6)\) is an integral binary form in the long
  vector. The program asserts this divisibility for every coefficient.
  Since \(\alpha\) is primitive in \(O\), both \(u\) and \(v\) are primitive
  lattice vectors. The program takes primitive short vectors and searches
  the long vector by Stern–Brocot subdivision of three unimodular cones
  covering a half-plane, as in §16.2 of the manuscript. A cone is dropped
  when all its coefficients have one sign or its first interior vector
  exceeds the norm cap. The first drop is valid since the form has \(r\)
  distinct real root directions, so it is not a constant times a single
  linear power. Signs \(\ell(\gamma)=\pm1\) account for \(-v\).
- Both normalized norms divide \(C\), which is prime to \(s\) since
  \(s\mid N\). They are odd when \(\rho=2\). Short norms violating either
  condition are skipped.
- All arithmetic uses 64- or 128-bit integers with checked addition,
  subtraction and multiplication. An overflow aborts the job. The height
  \(5\cdot2^{129}\) is never formed; only \(\lfloor H/k\rfloor\) for
  \(k\ge27\) is computed exactly.

The [driver](erdos366/run_odd.py) splits \(s\le1000\) by the residue of
the short-vector index and larger \(s\) into consecutive intervals.
The [transcript](erdos366/odd-transcript.txt) records every job and its
output. The verifier checks that the jobs cover each \(s\) in
\([3,3{,}878{,}286]\) and every residue class, that each output is complete,
and that each hit is an odd \(N=sh^2\) with \(s\mid h\), \(Ns^3\le H\) and
\(N+1=\delta^2\rho D^2E^3\).

**Result and lower test.** The 281 jobs return 101 records at 25
distinct centers, all with \(s\le79\). The smallest are \(675\), \(12167\)
and \(1431125\) from the [width-three note](ERDOS_137_ODD_CENTERS.md#checks-and-remaining-computation);
the largest is
\[
 N=14011290769703123885369432169674556675=3^3\cdot720372608567392555^2,
 \qquad Ns^3\approx2^{128.15}.
\]
For each center the [witness file](erdos366/odd-witnesses.json) names an
odd prime \(p\) with \(p\parallel N-1\); for the largest, \(p=191\). The
verifier checks every valuation on Python integers. It proves 24 of the
primes by trial division and \(p=24{,}344{,}874{,}116{,}653\), for
\(N=48689748233307\), by a Lucas certificate with a complete
factorization of \(p-1\) and witness 2. PARI/gp 2.15.4 only proposes the
witnesses. Therefore no odd nonsquare center below the height passes the
lower test, which proves the proposition.

The full search ran once on Ubuntu 24.04 WSL with GNU C++ 13.3.0 and
Python 3.12.3 on 17 December 2026. It took 35,395 CPU seconds, about
9.8 core-hours, on 14 workers. From this directory run

~~~sh
bash replay_odd.sh            # full search, transcript diff, certification
bash crosscheck_odd.sh | diff odd-crosscheck.txt -
python3 certify_odd.py        # verifier alone, on the recorded transcript
~~~

The verifier alone checks the cutoffs, coverage, hits and witnesses of
the recorded transcript; the enumeration itself requires the replay. This
is an internal run. The search has not been replayed independently.

**Cross-checks.** The lattice search and two independent direct
enumerations agree on the distinct centers at smaller heights. The
[Python enumeration](erdos366/odd_direct.py) lists all odd
\(N=r^2s^3\) with \(Ns^3\le X\) and compares the upper neighbor with the
powerful numbers through \(X+1\). The [C++ window check](erdos366/odd_window.cpp)
tests \(N+1\) by trial division through \(B\) with \(B^5>N+1\); the
cofactor then has at most four prime factors and is powerful exactly
when it is one, a square or a cube.

| Height \(X\) | Kernels | Direct | Lattice |
| --- | --- | --- | --- |
| \(2\cdot10^6,\ 10^9,\ 2^{40},\ 2^{44}\) | all \(s\ge1\) | 5, 9, 12, 14 | same centers |
| \(2^{60},\ 2^{64}\) | all \(s\ge3\) | 8, 10 | same centers |
| \(10^{24}\) | \(201\le s\le1000\) | 0 | 0 |
| \(10^{27}\) | \(2001\le s\le4000\) | 0 | 0 |
| \(H\) | \([600001,603000]\), \([2000001,2003000]\), \([3870001,3878286]\) | 0 | 0 |

The rows with \(X\le2^{44}\) use the Python enumeration, the others the
window check. The small-height comparisons were also run in a build with
the address and undefined-behavior sanitizers, split into three
short-vector strides. The [cross-check script](erdos366/crosscheck_odd.sh)
rebuilds all programs from the current sources and reproduces the
[recorded report](erdos366/odd-crosscheck.txt). At \(2^{64}\) the centers with
\(s\ge3\) are
\[
 675,\ 12167,\ 1431125,\ 4931691075,\ 5425069447,\ 11968683934831,
\]
\[
 28821995554247,\ 48689748233307,\ 17050177433963583,\ 36005300067391875.
\]
The last three comparison rows are consistent but vacuous.

## Square successors

**Theorem (Square successors).**

Assume Theorem 1.1 at step one and Theorem 15.3 of the progression
manuscript on both quadratic intervals. Then no integer \(N\ge2\)
has \((N-1)N(N+1)\) powerful. Equivalently, there is no positive powerful
\(n\) with \(n+1\) a cube-full square.

By the [square-successor equivalence](#the-square-successor-equivalence),
\(N\) and \(N^2-1\) would both be powerful.
The even case is excluded by Theorem 1.1 and the odd nonsquare case by
the proposition above. For an odd square \(N=x^2\), Theorem 15.3 at
\(D=1\) on the interval \(b_*=1+\sqrt{5/8}\), column \(2\nmid D\),
\(v_2(N)=0\), gives
\[
 A_{b_*}\log N<16.35881,\qquad A_{b_*}=2-\frac{4b_*}{9}-\frac{11}{6b_*}>0.18029,
\]
since \(P(N)=P(N^2-1)=1\) and \(W_*(N)\ge N\). Hence
\(\log x<45.37<\log(2^{15}3^4 5^{19})\) and
\(x<50625\cdot10^{15}\le51\cdot10^{18}\), so the
[fourth-power search](#fourth-powers-through-the-cutoff) excludes it.
Theorem 1.2(ii) and the cube-full exclusion are not needed. The
width-three case of [#137](https://www.erdosproblems.com/137) is therefore
closed under the same hypotheses.

The [Lean bridge](erdos366/Erdos366SquareBridge.lean) checks this
deduction. Its inputs are six explicit hypotheses: Theorem 15.3 at
\(D=1\) for centers divisible by four (\(b=\sqrt3\), constant 13.3491),
for odd centers (\(b=\sqrt3\), 15.625) and for odd centers on the second
interval (\(b_*\), 16.35881), and the outcomes of three finite searches:
Proposition 16.1 at step one, the fourth-power search through
\(51\cdot10^{18}\) and the odd search at height \(H\). It derives
Theorem 1.1 at step one from the first and fourth inputs, following the
manuscript's proofs of Theorems 15.4 and 1.1, with the height
\(e^{13.3491/A_0}<2^{114}\). It also proves \(e^{15.625/A_0}<H\),
\(x<50625\cdot10^{15}\) and \(Ns^3\le W_*(N)\). Thus every input is an
instance of Theorem 15.3 or a finite search that has been run here; the
step-one search was [replayed](erdos366/openai-replay.txt) with OpenAI's
programs. It concludes four statements in the exact form of the Formal
Conjectures problems at commit `dafc97c4`:

- `erdos_364`, no three consecutive powerful integers;
- `erdos_366` restricted to square successors, with
  `(2).Full n ∧ (3).Full (n + 1) ∧ IsSquare (n + 1)`;
- `erdos_137` at width three, that no `∏ x ∈ Finset.Ioc n (n + 3), x`
  is powerful;
- `erdos_366.variants.weaker` restricted to square successors.

Lean 4.33.1 with the Mathlib and `Nat.Full` of Formal Conjectures accepts
the file using only `propext`, `Classical.choice` and `Quot.sound`. The
Lean file does not verify any hypothesis, either search or the manuscript.

## Necessary conditions for an arbitrary pair

Let \(n\) be powerful and \(n+1\) cube-full. Theorem 15.3 at \(D=1\) and
\(b=\sqrt3\) gives two necessary conditions, with
\(A=A_0=2-19/(6\sqrt3)\), \(Y=2-2/\sqrt3\), \(R=7/\sqrt3\) and the largest
constant \(C_2=15.625\).

**Center \(n+1\).** Here \(P(N)=1\) for \(N=n+1\), and
\(W_*(N)\ge N^{2.03}\) as in the cube-full cutoff. Every simple prime of
\(N^2-1=n(n+2)\) is odd and divides \(n+2\) exactly once, because \(n\)
is powerful. Hence
\[
 P(n+2)\ge P(N^2-1)>\exp\Bigl(\tfrac{2}{R}\bigl(2.03A_0\log N-15.625\bigr)\Bigr)
 \ge\frac{(n+1)^{0.1725}}{2282}.
\]

**Center \(2n+1\).** Put \(T=2n+1\). Then \(T^2-1=4n(n+1)\) is powerful
and \(T\) is odd, and \(W_*(T)\ge T\). Hence
\[
 P(2n+1)>\exp\Bigl(\frac{A_0\log T-15.625}{Y}\Bigr)
 \ge(2n+1)^{0.2031}e^{-18.49}.
\]

The [verifier](erdos366/certify_odd.py) checks the four rounded constants
by rational enclosures. It also checks that the larger exponent \(0.2032\)
and the smaller constant \(2281\) would not follow.

Neither condition bounds \(n\). In the first the free neighbor \(n+2\)
enters with coefficient \(R/2>2.02\) on \(\log P(n+2)\le\log(n+2)\),
against a left side of \(2.03A_0\log N<0.3487\log N\). In the second the
free center enters with \(Y>A\). Thus Theorem 15.3 bounds a center only
when both of its neighbors are controlled, which is why the bounded
cases here are the square successors \(n+1=N^2\).

The gap is quantitative, not only structural. In (15.2) the higher powers
of a neighbor are not rewarded: multiplicity two in \(N\pm D\) only
avoids a loss, so the cube-full term \(n+1\) contributes nothing at
center \(2n+1\). Suppose a variant of Theorem 15.3 rewarded a cube-full
neighbor at the center rate, that is, added \(A_0\log(W_*(n+1)/(n+1))\ge
1.03A_0\log(n+1)\) to the left side. The left side would still be at most
\((A+1.03A_0)\log T<0.36\log T\) on either interval, against \(Y\log P(T)\) with
\(Y=0.8453\) on the first interval (\(A=0.1803\), \(Y=0.8830\) on the
second). A bound for \(n\) needs a two-term estimate whose gain exceeds
the free-center cost by a factor of about \(2.4\), beyond any
reweighting of (15.2).

Bounds for primitive sums apply to the two-term sum \(1+n=n+1\) directly.
The note on [full neighbors](ERDOS_366_FULL_NEIGHBORS.md) records what
they give: heights when \(n\) or \(n+1\) is 5-full or 6-full, the
order-three condition from Corollary 7.3 of the Beal manuscript, and the
effective cutoff for #366 itself.

## Other consequences

**Proposition (A simple prime in a Pell trace).**
If \(n,n+1\) are powerful positive integers and \(T=2n+1\), then
\(T\) has a simple prime whenever \(T+1\le10^{19}\). The same holds
without the size restriction under any square-successor exclusion.

*Proof.* The integer \(T^2-1=4n(n+1)\) is powerful. If \(T\) were
powerful as well, the block \(T-1,T,T+1\) would have powerful
product. This contradicts the [finite block bound](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-all-width-exclusion-through-ten-to-the-nineteenth)
in the stated range and the square-successor exclusion in general.
\(\square\)

The square-successor exclusion also gives the opening proposition
directly. A square or cube-full \(N>1\) is powerful, so \(N^2-1\)
has a simple prime. It must be odd since for odd \(N\) the difference
is divisible by eight and for even \(N\) it is odd. This propagates
any proof of the exclusion to even powers and the prescribed-order
argument below. In particular [(W)](ERDOS_137_WEIGHTED_TRIPLES.md#even-centers-and-order-sweeps)
and the [relative unit-gap claim (P48)](ERDOS_366_FULL_NEIGHBORS.md#unit-gaps-beyond-the-direct-tests)
give separate sufficient hypotheses. Neither route proves a counting
estimate for #365.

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
The [4-full exclusion](ERDOS_366_FULL_NEIGHBORS.md#consequences-for-blocks-and-powers)
also treats the odd exponents and the plus sign under other hypotheses.
The [binary classification](ERDOS_366_NAM_BOUND.md#both-binary-signs-in-936)
now covers all these exponents unconditionally.
The factorial sequences in [#936](https://www.erdosproblems.com/936)
are treated separately by the
[bound for moving factorial shifts](ERDOS_936_977_SIMPLE_DIVISORS.md#moving-factorial-shifts).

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
specified bases. For sufficiently large prime indices,
[Corollary 7](ERDOS_936_977_SIMPLE_DIVISORS.md#consequences-and-the-remaining-order-question)
applies to every base and gives a quadratic lower bound for the prime.

## Prior bounded computation

[Bhav Jain, Theorem 1.1 and Corollary 1.2(a), (e)](https://doi.org/10.5281/zenodo.25139770)
report exclusion for all cube-full successors through \(10^{31}\), and
for width-three products ending at most at \(10^{31}\) with a cube-full
member anywhere in the triple. The cutoffs above instead bound the
square and cube-full centers using Family 385, and the retained searches
supply the finite exclusions directly.
