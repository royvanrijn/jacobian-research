# A finite set of signed prime sums for each block length

Fix a nontrivial binary code \(C\) of size \(k\) and its
[theta reading](THETA_PATTERNS.md#the-fixed-reading-and-its-field)
\(W(q)=(2^{-h}c(M_jq)\bmod 2)_j\). Fix one eligible unit class
\(r\bmod D\), where \(D=1724\), \(r\equiv3\bmod4\) and
\((r/431)=-1\). All primes below are in this class unless specified.
Consecutive means consecutive in the full class, with no restriction
on the intervening primes in other classes.

One can bypass the sharp small-gap lower bound in
[the earlier criterion](THETA_CONSECUTIVE.md#a-sufficient-estimate-at-the-scale-of-the-mean-gap).
For each length \(t\), a **single** span of twice the expected
length of \(t-1\) gaps already captures at least half the starts
asymptotically. To pass from arbitrary tuples in that span to
consecutive blocks, one can approximate exclusion of extra primes
by a polynomial of bounded degree. This gives a finite list of
sufficient **cancellation estimates**, all with the original field
and multipliers. Proving the cancellation remains open here.

## What the sharper estimate would cost

Write
\[
  \Phi=\varphi(D)=860,\qquad B=X/(\Phi\log X),\qquad
  H=\lambda\Phi\log X .
\]
Use increasing \(t\)-tuples in \((X,2X]\) with diameter at most \(H\).
The earlier estimate (3) asks for \(\gg_w B\lambda^{t-1}\) tuples
with prescribed list \(w\), for arbitrarily small fixed \(\lambda\)
with a constant independent of \(\lambda\).

**Proposition (Consequence for ordinary prime gaps).**
Already for one prescribed pair, (3) implies
\(\gg_{w,D}\eta X/\log X\) pairs of consecutive **ordinary** primes
in \((X,2X]\) at distance at most \(\eta\log X\), for arbitrarily
small fixed \(\eta\). The subsequential version gives the corresponding
subsequential conclusion.

**Proof.** Set \(\eta=\Phi\lambda\). Forget the labels and class,
retaining \(\gg_w \eta X/(\Phi^2\log X)\) pairs. Each pair containing
an ordinary prime in its interior gives a distinct triple by inserting
the first such prime. The [unmarked sieve bound (4)](THETA_CONSECUTIVE.md#a-sufficient-estimate-at-the-scale-of-the-mean-gap)
with \(s=3\) costs \(O(\eta^2 X/\log X)\). Take \(\eta\) small enough.
The same bound for \(s=2\) gives the matching order from above.

[Goldston, Pintz and Yıldırım, Theorems 1 and 2](https://arxiv.org/pdf/1103.3986#page=1)
distinguish positivity at each fixed gap fraction from the linear
upper bound in that fraction. The implied constant in the former
depends on the fraction. [Mastrostefano, Theorem 1.4](https://arxiv.org/pdf/1812.11784#page=2)
counts intervals with a prescribed number of primes in one
Chebotarev class. Its lower bound involves a power of the interval
fraction with an exponent growing exponentially in that number.
It leaves the other word classes unrestricted. In
[Maynard, Theorems 3.1 and 3.5](https://arxiv.org/pdf/1405.2593v2)
the consecutiveness clause in Theorem 3.1 assumes the full prime set.

## The signed sums

For \(u\in C^\vee=\operatorname{Hom}(C,\mathbb F_2)\) put
\(\chi_u(q)=(-1)^{u(W(q))}\). For \(u\ne0\) this is the trace
of the three-dimensional standard representation at Frobenius in
one fixed \(S_4\)-field. Indeed \(u(G^{\mathsf T}x)\) is a nonempty
parity of the data bits. Its [affine action on four points](THETA_INTERVALS.md#a-single-parity-field)
has two fixed points for parity zero and none for parity one.
Subtract the constant line from the permutation representation.
This uses only the algebraic part of the parity-field calculation.

For a tuple \(P=(q_1,\ldots,q_t)\) in the indicated span, let
\(m(P)\) count the **additional** primes in the class strictly
between its endpoints. Write, for \(u=(u_1,\ldots,u_t)\),
\[
  S_j(u)=\frac1B\sum_P\binom{m(P)}j\prod_{i=1}^t\chi_{u_i}(q_i)
       \qquad (j\ge0).                                         \tag{1}
\]
Equivalently, sum over all increasing \(t+j\) primes in the span,
marking the endpoints and any \(t-2\) interior positions in order.
Only the marked positions carry characters. In this expression
there is no exclusion of any further prime and there are at most
\(t\) nontrivial traces, regardless of \(j\).

**Theorem (Finite signed tests at one span).**
Fix \(t\ge2\) and take
\[
 \lambda=2(t-1),\qquad R=1+\frac1{960\lambda},\qquad
 M=\frac{(480\lambda)^t}{\lambda}.
\]
Choose any integer \(J\ge0\) with
\(MR^{-J}/(R-1)\le1/(8k^t)\). If at arbitrarily large \(X\)
one has simultaneously
\[
 \max_{\substack{0\le j\le J\\ u\in(C^\vee)^t,\ u\ne0}}
               |S_j(u)|\le\frac{1}{8k^t(J+1)},                 \tag{2}
\]
then **every** list of length \(t\) occurs on consecutive primes
infinitely often. On those intervals the number of such starts per
list is at least \((1/(4k^t)-o(1))B\). If a list occurs only finitely
often, some test in (2) fails at every sufficiently large \(X\),
and a fixed test fails along an unbounded sequence.

No asymptotic for the unsigned higher moments is assumed. The
constants are deliberately loose. We prove the theorem below.

## A sieve bound with explicit dependence on the order

**Lemma (Ordered factorial moments).**
Let \(U_s\) count increasing \(s\)-tuples in the same class and span,
without labels. For each fixed \(s\ge2\) and fixed \(\lambda>0\),
\[
             \limsup_{X\to\infty} U_s/B
                         \le 240^s\lambda^{s-1}.                \tag{3}
\]

**Proof.** We give the details of the singular-series averaging and
sieve, following the strategy of
[Gallagher, sections 1 and 2](https://doi.org/10.1112/S0025579300016442).
Put \(L=\lfloor H/D\rfloor\) and take \(0=d_1<d_2<\cdots<d_s\le L\).
The forms are \(Dn+r+Dd_i\), with the first in \((X,2X]\).
For primes \(p\nmid D\) write \(\nu_p\) for the number of distinct
\(d_i\bmod p\). A tuple with \(\nu_p=p\) is impossible for \(X>s\).

Take \(z=X^{1/10}\) and \(Y=z^{1/(4s)}\). On squarefree indices
\(a\le z\) coprime to \(D\) put \(f(p)=\nu_p/p\),
\(g(p)=f(p)/(1-f(p))\), extended multiplicatively, and \(G=\sum_a g(a)\).
The [squared sieve weights](THETA_CONSECUTIVE.md#a-sufficient-estimate-at-the-scale-of-the-mean-gap)
give an upper bound \(X/(DG)+O(z^6)\) per shift vector.
Indeed invert \(\sum_{a\mid d}l_df(d)=\mu(a)g(a)/G\) on this set.
Then \(l_1=1,\ |l_d|\le1/f(d)\le d\), and the quadratic main term
is \(1/G\) since \(1/f((d,e))=\sum_{a\mid(d,e)}1/g(a)\).
The error per unweighted pair is bounded by \([d,e]\).
The expansion of \(\prod_{p\le Y,p\nmid D}(1+g(p))\), normalized to
mass one, has mean log index at most \(2s\log Y\), using
\(\sum_{p\le Y}(\log p)/p\le2\log Y\) by counting multiples in a
factorial. At least half the mass has index at most \(z\). Thus
\[
 \frac1G\le 2\left(\frac{40sD}{\Phi\log X}\right)^s
 \prod_{\substack{p\le Y\\p\nmid D}}
            \frac{1-\nu_p/p}{(1-1/p)^s}.
\]
Here the full inverse Euler product dominates the harmonic sum.

The mean of the last product over the shift vectors is at most
\(1+o(1)\) for fixed \(s\). For any fixed cutoff \(A>2s\), the
product through \(A\) has limiting mean one. Indeed we may randomly
permute the positive shifts. Their residues modulo the fixed product
of primes become independent uniform residues. For a further
uniform residue to avoid all shifts, it must avoid zero, then avoid
the other \(s-1\) choices, giving \((1-1/p)^s\).

For \(p>A\) without a collision the normalized factor is at most
one. With collisions it is at most \((1-1/p)^{-s}\). Thus the tail
is bounded above by \(\prod_{i<j}F_A(d_j-d_i)\), with
\(F_A(n)=\prod_{p\mid n,\ p>A}(1-1/p)^{-s}\).
For every fixed integer \(a\ge1\),
\[
 \frac1L\sum_{n\le L}(F_A(n)^a-1)
 \le\prod_{p>A}(1+((1-1/p)^{-sa}-1)/p)-1=o_{A\to\infty}(1).
\]
Expand over squarefree divisors to see the inequality. Each
difference has probability \(O_s(1/L)\) at each positive value.
Hölder over the pairs thus bounds the second moment of the tail
majorant by \(1+o_{A\to\infty}(1)\), uniformly for large \(L\).
The majorant is at least one, so its difference from one tends
to zero in mean square. The product through \(A\) has bounded
second moment uniformly in \(A\) by the same argument with all
primes, whose displayed product converges. Cauchy–Schwarz proves
the asserted upper mean, first letting \(X\) grow and then \(A\).

Summing and dividing by \(B\) gives the bound
\(2(40s)^s\lambda^{s-1}/(s-1)!\), since
\(\binom L{s-1}z^6=o(B)\). Now use \(s!\ge(s/e)^s\) and
\(2s\le2^s\) for \(s\ge2\). This proves (3).

## Removing the extra primes

**Proof of the finite signed tests theorem.** Let \(a_m(X)\) be
\(1/B\) times the number of tuples with \(m(P)=m\). Counting marked
positions gives
\[
  \sum_m \binom mj a_m(X)
       =\binom{t+j-2}{j}U_{t+j}/B .
\]
By (3) the limsup is at most \((480\lambda)^{t+j}/(4\lambda)\).
On any sequence tending to infinity extract a further sequence
on which each \(a_m(X)\) converges to \(a_m\). Every fixed
polynomial moment passes to the limit, because one higher moment
controls the tail. By nonnegativity and the binomial theorem,
\[
 \sum_m R^m a_m
   = \sum_{j\ge0}(R-1)^j\sum_m\binom mj a_m
   \le \frac{(480\lambda)^t}{4\lambda}\sum_{j\ge0}2^{-j}\le M .
\]
This exponential bound is for the limiting masses. No uniformity
in a growing sieve dimension has been used.

We approximate \(\mathbf 1_{m=0}\) by a polynomial \(Q_J(m)\).
Put \(z(v)=(1+Rv)/(1+v/R)\). It maps \(0\) to \(1\), \(-1/R\)
to \(0\), and the unit circle to the circle of radius \(R\).
Take the Taylor series of \(z(v)^m\) at zero, truncate through
degree \(J\), and evaluate at \(-1/R\). Cauchy's estimate gives
\[
   |Q_J(m)-\mathbf 1_{m=0}|
      \le R^m R^{-J}/(R-1).
\]
In fact,
\[
   Q_J(m)=\sum_{j=0}^J(-1)^j b_j\binom mj,\qquad
   b_0=1,\quad
   b_j=(1-R^{-2})^j\sum_{n=j}^J\binom{n-1}{j-1}R^{-2(n-j)}
    \quad(j\ge1).
\]
Expand \(z(v)^m=(1+(R-1/R)v/(1+v/R))^m\) to obtain the
coefficients. The infinite negative binomial sum gives \(0\le b_j\le1\).
Integrating the approximation error against \(a_m(X)\) has limsup at
most \(MR^{-J}/(R-1)\). Indeed the absolute error has polynomial
growth for fixed \(J\), so the subsequence argument applies before
using the exponential bound.

Let \(T(u)\) denote (1) with the binomial weight replaced by
\(\mathbf 1_{m(P)=0}\). We have proved the unconditional inequality
\[
 \limsup_{X\to\infty}
 \left|T(u)-\sum_{j=0}^J(-1)^j b_j S_j(u)\right|
                           \le MR^{-J}/(R-1).                   \tag{4}
\]
Thus on the specified sequence (2) gives
\(|T(u)|\le 1/(4k^t)+o(1)\) for every \(u\ne0\).

There are \((1+o(1))B\) starts of length \(t\) fully inside the
dyadic interval, by the prime number theorem in the fixed class.
Their diameters sum to at most \((t-1)X\) since each gap is counted
at most \(t-1\) times. Therefore \(T(0)\ge1/2-o(1)\).
Character orthogonality makes the normalized count of a specific
consecutive list \(w\) in the span equal to
\[
 k^{-t}\left(T(0)+\sum_{u\ne0}(-1)^{\sum_i u_i(w_i)}T(u)\right)
                   \ge \frac1{4k^t}-o(1).
\]
The failure statement follows by contraposition and finiteness of
the test family. This proves the theorem.

The same argument also gives a frequency criterion. Suppose that
for fixed \(t\) and each fixed positive integer \(\lambda\), (1)
tends to zero for all fixed \(j\) and all nonzero \(u\).
Use (4) at that \(\lambda\) with \(J\) arbitrarily large, so
\(T(u)=o(1)\). Removing the diameter cut costs at most
\((t-1)/\lambda\) after normalization. Sending \(\lambda\) to
infinity gives frequency \(k^{-t}\) on dyadic intervals and hence
on prefixes by geometric summation. No Poisson law for the number
of primes is required.

## Why a fixed bound on the number of signs is insufficient

The next construction identifies a limitation of distribution
arguments. It concerns artificial labels on the actual primes.

**Theorem (A fixed-order obstruction).**
For any integer \(d\ge2\) there is a deterministic \(C\)-labelling
of the primes in the class with all the following properties.

* It has the [finite-complexity product law](THETA_PATTERNS.md#the-local-criterion-and-the-count)
  for prime tuples restricted to this class, including the same
  main terms for any fixed congruence refinements.
* For every fixed \(t,j\) and positive integer \(\lambda\), all
  sums (1) with between one and \(d\) nontrivial characters are
  \(o(1)\), even if there are many additional unmarked positions.
* All the single-letter discrepancies (2) of
  [the recurrence theorem](THETA_CONSECUTIVE.md#how-many-lists-must-recur)
  have the stated absolute omega bound.
* The list of \(2d+1\) zero words never occurs consecutively.

**Proof.** Partition the ordered primes of the class into successive
groups of \(d+1\). Choose each group independently and uniformly
among the strings summing in \(C\) to a fixed nonzero word. Each
selection of at most \(d\) coordinates in a group is independent
uniform, since any \(d\) determine the last. Every \(2d+1\) adjacent
positions contain a whole group. In particular no such run is all zero.

For concentration we use the elementary bounded differences bound.
For independent groups with individual change bounds \(c_i\), the
probability of deviation at least \(y\) from the expectation is at
most \(2\exp(-2y^2/\sum_i c_i^2)\). Indeed reveal groups in turn.
Each conditional expectation increment has conditional mean zero and
range of length at most \(c_i\). Its conditional log moment generating
function at \(v\) is at most \(v^2c_i^2/8\), by integrating its
second derivative, a tilted variance bounded by \(c_i^2/4\).
Iterating and optimizing the exponential bound gives the claim.

The unnormalized sums (1) have mean zero for the indicated
characters. Changing one group affects \(O_{d,t,j,\lambda}((\log X)^{t+j-1})\)
summands after expanding the binomial coefficient into choices.
There are \(O(X)\) groups. Deviations of size \(X^{3/4}\) have
summable probabilities over integer \(X\). To cover real \(X\) use
all possible integer diameter cuts up to \(O_\lambda(\log X)\)
for each integer endpoint parameter and both possible upper
endpoints \(\lfloor 2X\rfloor\). This still gives summable bounds.
Almost surely all the claimed signed estimates hold.

Next take a fixed system of \(a\) affine forms in \(s\) variables
as in the product law, at scale \(N\). Count parameter points in a
fixed rational subbox of the scaled box, with any fixed residue
conditions, requiring primes in the class. If two output primes
belong to the same group, there are \(O(N)\) choices for this pair
of values and \(O(N^{s-2})\) preimages per pair by independence of
the two linear parts. This issue is absent for a single form.
Elsewhere the expected fraction with any specified labels is \(k^{-a}\).
Changing one group affects \(O(N^{s-1})\) points by fixing one output.
There are \(O(N)\) groups. Deviations of size \(N^{s-1/4}\) have
probability \(O(\exp(-c\sqrt N))\), summable even after taking
the union over \(O(N^a)\) integer intercept choices bounded by a
fixed multiple of \(N\). Thus the error from \(k^{-a}\) times the
unlabelled count is \(o(N^s/(\log N)^a)\).

For clarity about varying convex regions, use a fixed rational grid
in the scaled box. Only \(O_s(L^{s-1})\) boxes of a grid with \(L\)
pieces per side meet the boundary. Indeed assign a supporting normal
at each boundary point of the closure and group by a signed coordinate
of largest absolute value. Within each group, two such points differ
in that coordinate by at most the sum of their other coordinate
differences, by the support inequalities at both points. This gives
boundedly many heights per projected cell. The same bound covers
lower-dimensional sets. By the unlabelled prime-pattern theorem on
each grid box, the normalized mass of all boundary cells is
\(O(1/L)+o_L(1)\), since the local constants are bounded for fixed
linear parts and modulus. In fact only finitely many primes can
cause proportionality of two linear parts or a zero linear part
modulo a prime, and the remaining normalized factors are uniformly
\(1+O(p^{-2})\). Let \(L\) grow after \(N\). Countably many systems,
grids, bounds and residue restrictions suffice.

Finally center each group's vector of letter counts by subtracting
its mean. On the real zero-sum subspace its covariance is
\((d+1)/k\) times the identity by pairwise independence. Divide
the groups into independent batches of sizes \(2^{3^n}\).
Let \(Z_n\) be the sum for batch \(n\), divided by the square
root of its size. Its covariance is unchanged. Every coordinate has
bounded fourth moment uniformly in \(n\), since only terms with
no singleton index survive in the fourth-power expansion. By
independence and Chebyshev's inequality, along \(N=2^j\) the averages
\(N^{-1}\sum_{n\le N}Z_n Z_n^{\mathsf T}\) tend almost surely
entrywise to the covariance matrix. Indeed the error probabilities
for each fixed tolerance are \(O(1/N)\), summable along these \(N\).
This gives a positive limsup of \(|u^{\mathsf T}Z_n|\) simultaneously
for every nonzero vector \(u\) in the zero-sum subspace. The
contribution of all earlier batches under the same scaling tends
to zero even with the trivial bound. Consequently
every nonzero zero-sum letter weight has prefix discrepancies of
order at least the square root of the prefix length along a sequence.
The prime number theorem in the class gives the claimed omega bound.
Fix any realization in the intersection of these probability-one
events.

This does not construct an exceptional theta reading. It shows
precisely why the product law, discrepancy and cancellation with a
bounded number of nontrivial signs cannot alone prove the requested
all-length assertion.

## Finite check on the original multipliers

Use the [four-word example](THETA_CONSECUTIVE.md#the-same-four-word-example)
in \(7\bmod1724\), \(t=2,\ X=10^{10},\ \lambda=2\). There are
496,315 primes of the class in \((X,2X]\) and the span cut is 39,604.
The entries below are **before** division by \(B\).

| Extra positions \(j\) | Unsigned count | Largest absolute sum over the 15 nonzero character pairs |
|---:|---:|---:|
| 0 | 894,727 | 2,717 |
| 1 | 707,380 | 2,180 |
| 2 | 322,572 | 2,448 |
| 3 | 94,193 | 1,949 |

The table alone already certifies consecutive occurrences. For any
odd \(l\) the polynomial \(\sum_{j=0}^l(-1)^j\binom mj\) is at most
\(\mathbf1_{m=0}\), since for \(m>0\) it equals
\(-\binom{m-1}l\). Apply it to each tuple of a prescribed list.
Writing \(A_j=B S_j(0)\) and \(E_j=B\max_{u\ne0}|S_j(u)|\),
character orthogonality bounds the number of consecutive occurrences
of **each** list from below by
\[
  \frac1{k^t}\left(\sum_{j=0}^l(-1)^j A_j
                 -(k^t-1)\sum_{j=0}^l E_j\right).
\]
Here \(l=1\) gives \((187347-15\cdot4897)/16\), hence at least
7,119 occurrences per list from pairs and triples alone. With
\(l=3\) the bound is \((415726-15\cdot9294)/16\), hence at least
17,270. This shorter test uses the observed unsigned counts. The
general theorem works from the prime number theorem and an upper
sieve without prescribing those higher counts.

At most seven additional primes occurred. Exact inversion using
all eight orders gives 431,980 consecutive pairs in the span, with
counts from 26,599 to 27,206 among the sixteen ordered lists.
The \(j=0\) maximum alone exceeds the right side of (2) after
normalization for every \(J\ge1\). This verifies neither the
asymptotic cancellation nor the sharp lower bound.

Run `sage -python research/combinatorics/replay/check_theta_short_tuples.py` from
the repository root. The [checker](replay/check_theta_short_tuples.py)
uses Sage 10.9 and PARI/GP 2.15.4. It reuses the prime sieve and
cubic readings, compares inversion with the actual adjacent pairs,
checks the rational Taylor coefficients at three radii through
degree nine and tests the parity construction for two and four
letters through order four. These are internal finite checks.
