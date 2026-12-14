# Exactly when the Collatz charge is a power of five

The [integer budget](COLLATZ_INTEGER_BUDGET.md) looks like a
rational computation at every step. For small enough balances its
exact update is just **subtract one, then divide by five if a new
power of five was reached**, discarding the remainder. For the
[pooled balance](COLLATZ_POOLED_BUDGET.md) this means charging the
current record weight, a power of five. We give an exact test
for when this remains true even at large balances.

These deterministic rules hold on arbitrary finite prefixes.
In particular they require no distribution hypothesis on the
states of one orbit. The last section separately uses an external
counting input to test how much these observations reveal about
convergence.

## The exact bill

Use the shortcut Collatz map, with odd step \((3x+1)/2\).
A leg from \(a>1\) runs to its first strict descent. Take any
nonempty path of \(s\) steps from \(a\) whose preterminal
states exceed 1. Carry the original record even across leg
boundaries. Write \(x_i=T^i(a)\), \(k_i\) for the odd count before
date \(i\), and set
\[
 m_i=\lfloor\log_5\max_{j\le i}x_j\rfloor,\quad
 w_i=5^{m_i-m_0},\quad r_i=w_{i+1}/w_i\in\{1,5\},\quad
 W_t=\sum_{i<t}w_i .
\]
The balance of the rational rule before the record factor is
\[
 U_i=\frac{3^{k_i}}{2^i}
       \frac{(30x_i+1)^3-31^3}{(30x_i+1)^4},
 \qquad e_i=1-U_{i+1}/U_i .
\]
By the [balance theorem](COLLATZ_BALANCE.md), (2),
\(1/(31x_i)\le e_i\le3/x_i\) and \(0<e_i\le1\).
Starting with \(I_0=K\), the rounded test requires positive
units before each step and sets
\(I_{i+1}=\lfloor(1-e_i)I_i/r_i\rfloor\). Exhaustion at the
endpoint is allowed. Let \(C_s\) be the least successful \(K\).

**Theorem (exact power charges).** For every such prefix,
\[
 C_s\ge W_s,\qquad
 C_s=W_s\quad\Longleftrightarrow\quad
 W_s\le \min_{0\le i<s}
       \left(W_i+w_i\lfloor1/e_i\rfloor\right).               \tag{1}
\]
In particular equality holds if \(3W_s\le L=\min_{i<s}x_i\),
and strict excess is forced for \(W_s>31a\). On a prefix
of a single leg \(L=a\).

Indeed start the backward minimum at \(c_{s-1}=1\).
At earlier dates \(e_i<1\), so
\[
 c_i=\left\lceil\frac{r_i c_{i+1}}{1-e_i}\right\rceil
               \ge 1+r_i c_{i+1}.
\]
The strict positive loss before taking a ceiling is essential.
The recurrence with equality would give \(v_i=(W_s-W_i)/w_i\).
Any strict discrepancy propagates to the beginning. Given
\(c_{i+1}=v_{i+1}\), equality at \(i\) holds exactly when
\((v_i-1)/(1-e_i)\le v_i\), or \(e_i v_i\le1\). This last
condition also holds automatically at the final input. Taking
all dates gives (1). The small-bill criterion uses \(e_i\le3/L\)
and \(v_i\le W_s\), and the large-bill obstruction uses \(i=0\).

The right side of (1) is a running minimum of integers. It can
only decrease while \(W_s\) increases. Until the first violation,
the incremental pooled charge at date \(i\) is exactly \(w_i\).
At the first violation the increment is strictly larger. For
example, from 27 the first excess occurs at step 23, when
\(W_{23}=107\), the threshold is 85 and \(C_{23}=109\).
From 79 the entire first leg has \(W_8=C_8=32\).

There is also a direct forward implementation. If \(0<I_i\le x_i/3\)
then \(0<e_i I_i\le1\), so exactly
\[
                   I_{i+1}=\lfloor(I_i-1)/r_i\rfloor.         \tag{2}
\]
For \(K\le a/3\) this condition persists while the leg continues
and units remain. Induction using nested integer division gives
\(I_t=\lfloor(K-W_t)/w_t\rfloor\) on each funded prefix.
Thus \(W_t\) is the amount the pooled rule must spend, while
\(I_t\) is the rounded balance in current units inside the leg.

## A guaranteed stretch for every start

A phase from \(b>1\) concatenates fresh legs until the first
state at most \(b/2\). Its bill on a prefix includes the exact
prefix cost of the last leg. Let \(V_s\) be the sum of the \(s\)
record weights with these resets, and \(P_s\) the bill.

**Theorem (deterministic phase test).** With \(K=\lfloor b/6\rfloor\),
\[
                  P_s\le K\quad\Longleftrightarrow\quad
                  V_s\le K,
 \qquad P_s=V_s\ \text{on success}.                          \tag{3}
\]
Every start has enough for at least
\[
             \left\lfloor\log_{3/2}(1+b/120)\right\rfloor     \tag{4}
\]
steps or until the phase finishes, whichever comes first.
If the budget first fails on step \(s\), the peak among the
first \(s\) inputs is greater than \(b^2/(60s)\).

Indeed each leg start \(a>b/2\) has \(K\le a/3\), so (1)
proves both implications. At local time \(j\) in a leg,
\(x_j+1\le(3/2)^j(a+1)\), and \(w_j\) is at most five times
the largest ratio of a state so far to \(a\). At global time
\(i\ge j\) it is therefore at most \(10(3/2)^i\).
Summing gives \(V_s\le20((3/2)^s-1)\), proving (4).
If the peak is \(M\), each weight is at most \(10M/b\).
At failure \(10sM/b\ge V_s>\lfloor b/6\rfloor\) and the
integrality of \(V_s\) gives \(V_s>b/6\), as required.

In particular a cumulative allocation \(A(b)=\lfloor b/3\rfloor\)
leaves at least \(K\) available while reserving \(A(\lfloor b/2\rfloor)\).
Paying the weights and keeping surplus allows continued phases
without replenishment whenever (3) succeeds. The test can fail.
It gives no upper bound for the duration to halving. On a
hypothetical least nonconvergent start even (4) only pays for
a finite prefix.

## Can the exact charges predict which paths reach 1?

Here we use the per-row lower bound [(5) of the prescribed-clock
proof](COLLATZ_PRESCRIBED_CLOCKS.md), with its external inverse
word input. It guarantees a lift of **each** low parity word of
length \(l=\lfloor\gamma N\rfloor\) to a start reaching a chosen
unit \(u\) (an integer prime to three) from above at time \(H\)
and odd count \(N\), whenever \(N\) is large and
\(|H-2N|\le cN\). The window is
\[
       W(u-1/4)<n<Wu,\qquad W=2^H/3^N.                       \tag{5}
\]
Indeed a single low residue is a fused row of block exponent zero.
For its count \(q\) the inverse length is \(N-1-q\), with extra
depth \(q\) and discrepancy \(H-2N+2q-l+O(1)\). Taking
\(\gamma,c\) sufficiently small puts even extreme words in the
range of that bound. Its positive real lower count implies
existence for each row, however small the bound is. We decrease
\(\gamma\) further to have \(\gamma<\min(c/2,1/10)\).

**Theorem (matching charge histories).** There is an absolute
\(\epsilon>0\) such that every sufficiently large octave
\([2^d,2^{d+1})\) contains starts reaching 1 whose first leg
alone costs more than \(2^{\epsilon d}\).

Moreover, suppose a positive nonconvergent start exists. For
every large \(N\) and **any** word of \(l\) parity bits as above,
there are starts \(n,n'\) of bit lengths \(\asymp N\), with
\(|n'-n|/n=O(2^{-N})\), realizing that word with identical
strict minimum dates, base-five record thresholds and exact
incremental pooled charges through \(l\) steps. One reaches 1
and the other never does. Their suffix orbits after those steps
need not agree. The comparison concerns this specified information,
not the full integers or their exact rational balances.

For the first assertion take \(u=1\). Write \(\lambda=\log_2 3\)
and choose \(N=d/(2-\lambda)+O(1)\) with an integer \(H\) giving
\(4/3\le W/2^d\le5/3\). Such an \(N\) exists because finitely
many consecutive iterates of the irrational rotation by
\(\lambda\) visit the interior of every translate of the fixed
logarithmic interval. This follows by density and compactness.
Then \(H-2N=O(1)\) and (5) lies in the desired octave. Take the
all-odd word. Its state at \(l\) is \((3/2)^l(n+1)-1\).
The subsequent first descent requires at least
\(\lfloor l\log_2(3/2)\rfloor\) further steps, each with
record weight at least \((3/2)^l/5\). Apply (1). This works for
any fixed \(0<\epsilon<\gamma\log_2(3/2)/(2-\lambda)\).

For the second assertion fix a nonconvergent unit \(v\). Such
a unit exists by taking one shortcut step from the least
nonconvergent integer, which must be odd. Among the units from
\(2^N\) to \(2^Nv\) the two endpoints have different outcomes
by halving. Thus consecutive units \(u<u'\) with distinct
outcomes exist there, with \(u'-u\le2\).

Let \(G_i=3^{q_i}/2^i\) for the specified parity prefix, and
allow \(H=2N+j\) with \(0\le j\le l+1\). For either target and
any lift in (5), the actual states at dates \(0\le i\le l\)
lie in
\[
    [P_{ij}(1-\delta),P_{ij}(1+\delta)],\qquad
    P_{ij}=2^j(4/3)^N u G_i,\qquad \delta=8\cdot2^{-N}.
\]
Indeed the initial relative deviation is at most \(3\cdot2^{-N}\),
and the correction product over any subsegment is bounded by
\(\exp(l2^l/(3n))=1+o(2^{-N})\) for the corresponding start
\(n\gg (8/3)^N\). This latter estimate uses \(\gamma<1/10\).

For each fixed \(i\) at most one \(j\) gives an interval containing
a power of five. Otherwise the ratio of two such powers would
differ from \(2^{j'-j}\) for \(j'>j\) by \(O(2^{l+1}\delta)<1\).
The ratio is an integer power of five with nonnegative exponent.
Equality with a positive power of two is impossible. There are
\(l+1\) dates and \(l+2\) clock choices, so choose one avoiding
every boundary. Apply (5) at this common clock for both targets.

The integer states at each date now have equal base-five
logarithm floors across the two paths. Every comparison of a later
state to an earlier one has the sign of the relative gain minus
one, since that gain has denominator at most \(2^l\), never
equals one at a positive lag, and the relative correction is
\(1+o(2^{-N})\). Thus the leg cuts and all record weights agree.
The entire weight sum is at most \(20(3/2)^l\) by the same
per-leg estimate as for (4), while every state is at least
\(\min(n,n')2^{-l}\). By (1) every leg prefix is charged
exactly its weights. The two outcomes are inherited from the
chosen targets. This proves the claim.

The conditional construction can include a completed expensive
first descent. Prescribe \(h=\lfloor l/2\rfloor\) odd inputs
followed by even inputs through \(l\). The relative gain first
falls below one at \(\lceil h\lambda\rceil\le l\), which is
also the actual first descent by the comparison just proved.
The expense through that shared descent is \(\gg h(3/2)^h\)
by the peak argument. Thus even a fully observed large bill of
this form cannot by itself separate the two possible outcomes
if a counterexample exists.

## Reproduction

Run `python3 research/arithmetic/verify_collatz_power_charges.py`
from the repository root with assertions enabled. Through 8192
the checker verifies (1) on 28457 first-leg prefixes. There are
22 first legs with strict excess and 249 starts failing (3)
on their phase. It also checks the matching histories of nearby
lifts on all 4096 words of length 12 starting from the octave
of exponent 60. The lifts check agreement only. No distinct
eventual outcomes are asserted in this experiment.
