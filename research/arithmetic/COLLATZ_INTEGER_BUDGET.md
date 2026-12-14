# Finite integer budgets for Collatz descent

Use the shortcut map \(T\), halving an even input and sending an odd
input to \((3x+1)/2\). The [rational balance](COLLATZ_BALANCE.md)
decreases strictly but has no smallest positive unit. Here we round
**after each update** and use the rounded result at the next step.
This produces an integer countdown and a test that can fail. The
failure frequency for a first descent with \(K\) initial units has
order \((1+\log K)/K\) in a growing range. The cost of funding every
test through \(N\), with a cutoff at each input, has order
\(N(\log N)^2\).

The endpoint of a test from \(b>1\) is either the first state below
\(b\), or the first 1, as specified. Running out of units on the step
that reaches the endpoint is allowed. Exhaustion at an earlier state
is inconclusive.

## Integer update and sharp pathwise comparison

Write \(x_0=b,\ x_{i+1}=T(x_i)\), let \(k_i\) count earlier odd steps
and put
\[
 m_i=\lfloor\log_5\max_{j\le i}x_j\rfloor,\quad
 B_i=30x_i+1,\quad
 F(B)=\frac{B^3-31^3}{B^4},\quad
 U_i=3^{k_i}2^{-i} F(B_i),\quad R_i=U_i5^{-m_i}.
\]
The rule needs only the current integer, the next record threshold
\(5^{m_i+1}\) and the remaining units \(I_i\). Start at \(I_0=K\).
While \(I_i>0\) and the endpoint has not been reached, set
\[
 q_i=\frac{R_{i+1}}{R_i}
    =\frac{3^{x_i\bmod 2}F(B_{i+1})}{2F(B_i)5^{m_{i+1}-m_i}},
 \qquad I_{i+1}=\lfloor q_i I_i\rfloor .                       \tag{1}
\]
Increase the record threshold by a factor five exactly when the next
state reaches it. The rational balance theorem gives \(0\le q_i<1\).
Thus the test uses at most \(K\) steps. No rounding of a real
logarithm or storage of the exact rational history is needed.

**Theorem (integer cost).** For a path with first arrival at the
specified endpoint in \(s\) steps, put
\[
 w_i=5^{m_i-m_0},\qquad W=\sum_{i=0}^{s-1}w_i .
\]
The least successful integer \(C\) satisfies
\[
                 \frac56 W\le C\le\frac85 W.                 \tag{2}
\]
It is computed exactly by \(c_{s-1}=1\) and
\(c_i=\lceil c_{i+1}/q_i\rceil\) in reverse for \(i<s-1\), with
\(C=c_0\). For a path with no arrival set \(C=\infty\).

The last step needs one unit. At every earlier step \(q_i>0\) and
\(\lfloor q_i I_i\rfloor\ge c_{i+1}\) is equivalent to
\(I_i\ge c_i\). Expanding the ceilings with a loss of at most one
per step gives
\[
 C\le\sum_{i<s}R_0/R_i=\sum_{i<s}w_i U_0/U_i .
\]
All pre-arrival states are distinct by determinism and are greater
than one. The [reserve comparison](COLLATZ_BALANCE.md) gives
\(U_i/U_0>5/8\) here. This use of the finite-path four-thirds bound
is needed for the displayed upper constant. The later distribution
argument has an independent short-path estimate.

For the other direction, \(w_i I_i\) never increases since \(U_i\)
decreases. At each step without a record crossing it drops by at
least \(w_i\). A crossing cannot be the final step, since neither
endpoint sets a new record. Crossings cannot be consecutive, since
each step multiplies a positive state by at most two and \(2^2<5\).
Pair each crossing with the following noncrossing step, of weight
five times as large. The noncrossing weights therefore contribute
at least \(5W/6\). Telescoping gives the lower bound. This lower
argument applies to every successful test without a residue estimate.

For clarity, the charges can be large even on a simple finite
prefix. Starting from \(b=2^a-1\) for \(a\ge2\), the first \(a\)
steps reach \(3^a-1\) by odd steps alone. From there it takes at
least \(\lfloor\log_2((3^a-1)/b)\rfloor\) more steps to descend
below \(b\). The units left at the peak are at most
\(5Kb/(3^a-1)\) since \(U\) decreases. Consequently the first
descent needs \(\gg a(3/2)^a\) initial units, even if it eventually
occurs. A budget merely linear in input bit length cannot cover
this family.

## Frequency of insufficient budgets

Let \(C(b)\) now always denote first-descent cost. The next estimates
are for a uniform integer in a complete dyadic interval. They do
not assume that the states seen later in the same orbit are uniform.

**Theorem (budget tail).** For every sufficiently large \(d\), uniformly
in integers \(1\le K\le 2^{d/20}\),
\[
 \frac{\#\{2^d\le b<2^{d+1}: C(b)>K\}}{2^d}
                  \asymp \frac{1+\log K}{K}.                 \tag{3}
\]
This includes nonarrivals among the failures.

The first \(d\) parity bits are independent fair bits on this interval.
Indeed each parity prefix of length \(i\) specifies one residue modulo
\(2^i\), and adding \(2^i\) changes the current state by the odd number
\(3^{k_i}\), splitting the next bit. For the probability calculations
continue trajectories through any hit of 1. The multiplicative gain
\(G_i=3^{k_i}/2^i\) is a positive martingale with
\[
  \mathbb E\sqrt{G_i}=\chi^i,\qquad
  \chi=(1+\sqrt3)/(2\sqrt2),\qquad \chi^{20}<1/2.
\]
The last strict inequality follows, for instance, by substituting
\(\sqrt3<173206/100000\) into \(\chi^2=(2+\sqrt3)/4\).
The gain and its tilted reciprocal also occur in
[Weaver, paper 219, §2](https://rstation.ai/problems/collatz/papers/219/v1),
which studies the search for remote visitors. Here the gain measures
the cost of carrying units past a high record.

Write \(\tau\) for first descent. For \(i\le\min(\tau,d)\) the
odd corrections give
\[
 1\le x_i/(bG_i)
       =\prod_{j<i:\, x_j\ {\rm odd}}(1+1/(3x_j))
       \le e^{d/(3b)} .
\]
In particular \(x_i/b\le2G_i\). By the same identity and
\(U_i/U_0=(bG_i/x_i)\,g(x_i)/g(b)\), where
\(g(x)=30xF(30x+1)\), we have \(U_i/U_0>1/2\) for \(i<\tau\)
through \(d\) for all sufficiently large \(d\). Indeed
\(5/6<g(x)<1\) for \(x\ge2\).

For the upper bound take \(L=\lceil\log K/\log(1/\chi)\rceil\)
for \(K\ge2\), so \(L\le d\). If \(\tau>L\), then \(G_L\ge1/2\),
an event of probability at most \(\sqrt2\chi^L\le\sqrt2/K\).
If \(\tau\le L\), the ceiling expansion in the proof of (2) gives
\[
 C(b)\le2\sum_{i<\tau}w_i
          \le20 L\max_{i\le L}G_i .
\]
Here \(w_i\le5\max_{j\le i} x_j/b\). The maximal inequality for
the gain martingale gives the claimed upper bound. Use the trivial
bound for \(K=1\).

For the lower bound set \(A=32K/(1+\log_2 K)>1\). Stop \(G\)
when it falls strictly below 1 or reaches at least \(A\), or at
\(d\), whichever comes first. The stopped mean is one. The lower
exit contributes at most \(1/4+1/2\) to it, since an initial even
step gives gain \(1/2\) with probability \(1/2\), and all other
lower exits are on the initial odd half. No exit by \(d\) contributes
at most \(\sqrt A\,\chi^d\le1/8\) for large \(d\), uniformly in
the stated range. On the upper exit the gain is at most \(3A/2\).
Thus the probability of upper exit is at least \(1/(12A)\).

At such an exit there has been no descent, since \(x_i\ge bG_i\)
and all gains through the crossing were at least one. The state is
now at least \(Ab\). If the test has not already failed, at most
\(5K/A\) units remain. At least \(\lfloor\log_2 A\rfloor\)
additional steps are necessary, since a step cannot more than
halve its input. This exceeds \(5K/A\), as is seen by writing
\(z=\log_2 K\ge0\) and using
\(\log_2(1+z)\le 1+z/2\). Hence the test fails. This gives
the matching lower bound and proves (3). No parity assumptions
after date \(d\) enter the argument.

## Combining tests without replenishment

**Corollary (prepaid descent tests).** Put
\(K_b=\lfloor 2^{\lfloor\log_2 b\rfloor/20}\rfloor\) and
\(a_b=\min(C(b),K_b)\), for \(b\ge2\). Then
\[
           A(N)=\sum_{b=2}^N a_b\asymp N(1+\log N)^2
                  \qquad(N\to\infty).                       \tag{4}
\]
Only \(O(N^{19/20}(1+\log N))\) starting values \(b\le N\)
fail their own capped first-descent test. One can fund a sequence
of tests from \(N\) with \(A(N)\) units in advance. It reaches 1
or stops at the failure of one of those exceptional tests.

Indeed \(a_b\) is computable by running (1) with \(K_b\) units,
and applying the reverse recurrence if successful. The cutoff is
an integer twentieth root. For a full dyadic interval, sum (3) at
\(K=1,\ldots,K_b-1\), adding one for the zero-budget failure.
The mean clipped cost is comparable to \((1+d)^2\). At the cutoff
itself (3) gives a failure fraction \(O((1+d)2^{-d/20})\).
Summing dyadic intervals, taking a complete preceding interval for
the lower cost bound, proves both claims.

When the running minimum is \(b\), keep \(A(b-1)\) units reserved
and use \(a_b\) as the current balance in (1). The total of the
reserve and active balance decreases strictly at every step.
Arriving at \(y<b\) allows the next test to start with total
\(A(y)\le A(b-1)\), discarding any surplus. This is a finite
allocation, with each lower starting value funded at most once.
The cost in (4) counts assigned units. It is not a bound on the
bit operations to compute the allocation. It does not show that
a trajectory avoids the exceptional set. Even a single exceptional
value could be reached by many starting values. The test stops
when a local budget is exhausted without descent.

## Reproduction

Run `python3 research/arithmetic/verify_collatz_integer_budget.py`
for the exact checks. To run a particular test use
`--start 27 --units 3182`, or `--start 27 --units 4652 --to-one`.
For starts 2 through 4096 the checker verifies both endpoints at
the computed minimum and failure with one fewer unit. It checks
complete parity tables through 13 bits and the clipped sum identity
on three small intervals. These finite checks do not prove the
asymptotic estimates or universal convergence.
