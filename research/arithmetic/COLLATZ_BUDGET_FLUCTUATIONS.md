# Fluctuations of the original integer Collatz budget

How much can the exact arithmetic dependencies between successive
roundings suppress fluctuations? Two different arguments give
information for **every** start.

* Over an initial stretch growing with the starting value, the
  interval counts follow independent stochastic rounding up to a
  small error. This gives the spatial variance estimate for the
  original rule on that stretch.
* On an arbitrarily long segment of distinct inputs, only a limited
  number of dates can have small variance in the accumulated rounding
  error. The budget runs continuously from the beginning. The proof
  works even with resonances between the rounding errors.

All frequencies here average over integer **budgets** on one
deterministic orbit. There is no distribution on the starting state
or its parity word.

## Setting and related results

Write \(x_0=x,\ x_{i+1}=T x_i\) for the shortcut rule, halving
even inputs and taking \((3n+1)/2\) on odd inputs. Stop at 1.
Use the [record-free balance](COLLATZ_BALANCE.md)
\[
 B_i=30x_i+1,\quad R_i=B_i^3-31^3,\quad
 q_i=1-e_i=\frac{3^{x_i\bmod 2}B_i^4 R_{i+1}}{2B_{i+1}^4 R_i}.
\]
Work before the last halving, so \(1/2<q_i<1\) and
\(1/(31x_i)\le e_i\le3/x_i\). Put
\[
 I_0(k)=k,\quad I_{i+1}(k)=\lfloor q_i I_i(k)\rfloor,\quad
 Q_i=\prod_{j<i}q_j,\quad E_i(k)=Q_i k-I_i(k).
\]
Thus \(E_i\) is the accumulated error relative to exact multiplication.
Let \(A_i=\operatorname{Var}_k E_i(k)\) in spatial frequency.
For rational \(q_i\) this just uses a uniform integer over any
full period. Indeed for
\(D_i=\operatorname{lcm}_{0\le j\le i}\operatorname{den}(Q_j)\),
translation of \(k\) by \(D_i\) translates each \(I_j\), \(j\le i\),
by \(D_i Q_j\), by induction.

For \(H\ge1\) fix the window length and let
\[
 Y_i(k,H)=I_i(k+H)-I_i(k),\qquad V_i(H)=\operatorname{Var}_k Y_i(k,H).
\]
This counts jumps of \(I_i\) in the window. Its mean is \(Q_i H\).
Since \(Y_i-Q_iH=E_i(k)-E_i(k+H)\), we have the exact bridge
\[
             \frac1{D_i}\sum_{H=1}^{D_i} V_i(H)=2A_i.         \tag{1}
\]
Indeed \(k\) and \(k+H\) are independent modulo \(D_i\) under
the double average. The average over all lengths in (1) and the
variance for a prescribed length are different observables.

[Vladimirov, Theorem 9](https://arxiv.org/pdf/1501.04237)
obtains independent uniform quantization errors for an iteratively
nonresonant fixed linear operator. For a finite sequence of
expanding homotheties rounded to nearest integers,
[Guihéneuf and Monge, §3.1, Proposition 3.2 and (3.4)](https://arxiv.org/pdf/2206.07991)
give the equidistribution result attributed to Flockermann under
rational independence of the indicated products together with 1,
and express the cumulative error as a weighted sum.
Here the operators vary, contract and use floors. All products
are rational. The [two-step obstruction](COLLATZ_BUDGET_RESPONSE.md)
even rules out an exact independent displacement law for all
sufficiently large starts. We use the products to measure the
size of a conditional grid, then use correlations of continuous
sawtooth functions to obtain a separate estimate without large grids.

## What the denominators supply

**Lemma (conditional grids).** For any finite sequence of rational
contractions, take \(k\) uniform modulo \(D_r\). There is a coupling
of the phases \(\phi_i=\{q_i I_i(k)\}\), \(0\le i<r\), with independent
uniform \(U_i\) on \([0,1)\) satisfying
\[
              |\phi_i-U_i|\le 1/h_i,\qquad h_i=D_{i+1}/D_i.
\]
For \(m\) specified window lengths, couple the entire displacement
paths through \(r\) to the processes
\[
 Z_0(H)=H,\qquad Z_{i+1}(H)=\lfloor q_i Z_i(H)+U_i\rfloor
\]
using the same uniforms for all lengths. The probability of any
disagreement is at most \(m\sum_{i<r}1/h_i\).

Indeed, conditional on \(k\bmod D_i\), earlier phases are fixed.
The next digit is uniform modulo \(h_i\). Increasing the digit
by one adds \(D_i Q_{i+1}\) to the phase modulo one, of exact
order \(h_i\). The conditional grid has one point in each half-open
cell of length \(1/h_i\). Sample \(U_i\) afresh and use its cell
to choose the digit. Given agreement up to date \(i\), the actual
update is the displayed one with \(\phi_i\) replacing \(U_i\).
For each length at most one cell can straddle the threshold for
changing its integer output. A union bound proves the assertion.

**Theorem (original rounding on an initial segment).** There is
an absolute \(c>0\) such that, for every sufficiently large \(x\)
and \(1\le r\le c\sqrt{\log x}\), all \(h_i\) through step \(r\)
are at least \(x^3\). Consequently the path disagreement probability
above is at most \(mr/x^3\). Uniformly for every \(N\ge1\),
\[
 \frac1N\sum_{H=1}^N V_r(H)\asymp\sum_{i<r}\min(1,N/x_i).
                                                               \tag{2}
\]
Also \(A_r=r/12+o(1)\) uniformly in this range. If \(r\to\infty\)
in the same range, the spatial distribution of
\((E_r-r/2)/\sqrt{r/12}\) tends to the standard normal law.

To see the grid bound, write \(k_l\) for the odd count through
\(l\) steps. For \(l\ge1\),
\[
 Q_l=\frac{3^{k_l} B_0^4 R_l}{2^l B_l^4 R_0},\qquad
 D_{l-1}\mid 2^{l-1} R_0\prod_{1\le j<l}B_j^4=:P.
\]
Hence \(h_{l-1}=\operatorname{den}(D_{l-1}Q_l)\) is at least
\(\operatorname{den}(P Q_l)\). Now
\(2B_{j+1}=3^{x_j\bmod 2} B_j+c_j\) with \(c_j=1\) or \(29\).
Iterating from \(j\) to \(l\) gives a strictly positive additive
integer at most \(29\cdot3^{l-j}\) after clearing \(2^{l-j}\),
by the sum of the mixed powers of 2 and 3. Thus
\(\gcd(B_j,B_l)\le29\cdot3^{l-j}\). Since \(3\nmid B_l\) and
\(\gcd(B_l^4,R_l)\le31^4\) (compare valuations at 31),
\[
 h_{l-1}\ge\frac{B_l^4}
 {31^4\prod_{0\le j<l}(29\cdot3^{l-j})^4}
 \ge x^4\exp(-C l^2)
\]
for an absolute \(C\), using \(x_l\ge x/2^l\).
Taking \(c\) small gives the claim. It also excludes repeated
states through this range, since equality \(B_j=B_l\) would
violate the same gcd bound.

For each \(H\) both centered displacements have absolute value
at most \(r\) by their recursions, with the same mean before
centering. Their variances therefore differ by at most \(r^3/x^3\).
Apply the [variance and heights theorem](COLLATZ_BUDGET_RESPONSE.md)
to the independent process. The right side of (2) is at least
\(1/x\), so the error is negligible even at the shortest windows.

Finally \(E_{i+1}=q_i E_i+\phi_i\). Hence under this coupling
\[
 \left|E_r-\sum_{i<r}U_i\right|
 \le r/x^3+r\sum_{i<r}e_i\le r/x^3+3r\,2^r/x .
\]
This bound times \(r\) tends to zero, giving the variance formula
by comparison of the first two moments. The normal limit follows
from the ordinary central limit theorem for independent uniforms.

## A long path with no restart

The following argument needs no lower bound for the grid sizes.
Its main point is a one-sided comparison. Roundoff errors can
cross a discontinuity of a sawtooth, but the crossing subtracts
a whole unit and cannot fill in the lower tail.

**Lemma (variance on a segment with small total loss).** For
any \(r\ge4\) rational contractions with
\(\sqrt r\sum_{i<r}e_i\le1/20\), one has \(A_r\ge r/100\).

Take a continuous uniform \(u\) on \([0,D_r)\) and put
\[
 P_i(u)=Q_i u-I_i(\lfloor u\rfloor),\qquad
 \psi_i(u)=\{-(Q_i-Q_{i+1})u\}.
\]
Thus \(P_0=\{u\}\), \(0\le P_i\le i+1\), and
\[
 P_{i+1}=P_i+\psi_i-\lfloor\psi_i+e_iP_i\rfloor.              \tag{3}
\]
Indeed the phase before flooring is
\(\{-e_i I_i(\lfloor u\rfloor)\}=\{\psi_i+e_i P_i\}\).
Each \(\psi_i\) is uniform since \(D_r(Q_i-Q_{i+1})\) is a
positive integer. Even without independence the expectation of the
last floor in (3) is at most \((i+1)e_i\), by replacing \(P_i\)
with its upper bound and integrating the shifted uniform.

Put \(S=\sum_{i<r}\psi_i\). Its distribution is symmetric about
\(r/2\) by reflection of \(u\). Its variance is at least \(r/12\)
by the Franel identity, recalled in
[McIntosh, equation (1)](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/936912084FB88C78A5610F0EB2478E34/S1446788700037599a.pdf/franel-integrals-of-order-four.pdf).
Indeed for positive integer frequencies \(a,b\) and a uniform
\(v\in[0,1)\),
\[
 \operatorname{Cov}(\{av\},\{bv\})=\frac{\gcd(a,b)^2}{12ab}.
\]
Divide out the common divisor using invariance of uniform measure.
For coprime \(a,b\) write \(v=(j+w)/(ab)\) with independent
uniform \(j\bmod ab\) and \(w\in[0,1)\). Conditional on \(w\),
the two fractional parts are independent by the Chinese remainder
theorem. Their conditional means have slopes \(1/b,1/a\) in
\(w\), proving the formula. Apply this to \(v=u/D_r\), reversing
both signs, which leaves covariances unchanged.

For the comparison, retain \(P_0\) instead of discarding it.
Write \(L=P_0+S-P_r\ge0\), so
\(\mathbb E L\le r\sum e_i\).
Since \(P_r-P_0=E_r(\lfloor u\rfloor)-(1-Q_r)\{u\}\),
\[
 \begin{aligned}
 \sqrt{A_r+(1-Q_r)^2/12}
   &=\operatorname{sd}(S-L)\\
   &\ge\|(\mathbb E(S-L)-(S-L))_+\|_2\\
   &\ge\|(r/2-S)_+\|_2-\mathbb E L\\
   &\ge\sqrt{r/24}-\sqrt r/20 .
 \end{aligned}
\]
The first equality uses independence of integer and fractional
parts. Since \(1-Q_r\le\sum e_i\), this proves the lemma.

**Theorem (few dates with small variance).** Consider any stretch
of \(T\ge1\) distinct shortcut inputs with positive multipliers,
using one budget from its beginning. For every \(h\ge0\),
\[
 \#\{0\le t\le T:A_t\le h\}
        \ll (1+h) T^{49/149}.                                \tag{4}
\]
In particular a positive fraction of dates have
\(A_t\gg T^{100/149}\), and their mean over all dates is
\(\gg T^{100/149}\). On an escape the proportion of dates with
\(A_t\le h(T)\) tends to zero whenever \(h(T)=o(T^{100/149})\).
By (1) these are also statements about spatial number variance
averaged over one period of lengths at each date.

First, the [packing argument](COLLATZ_BALANCE.md) gives
\[
            Q_t\ge c_*>0,\qquad \sum_{i<T} e_i^{49/50}\ll1. \tag{5}
\]
For the second assertion the two exponents for counting inputs
up to \(X\) there are \((3/5)\log_2 3\) and \(H_2(3/5)\),
both strictly below \(49/50\), with \(H_2\) binary entropy.
Indeed raising the entropy comparison to powers reduces it to
\(5^{50}<2^{49}3^{30}2^{20}\). The discarded \(O(\log X)\)
dates do not affect summability. Sum dyadically using \(e_i\le3/x_i\).
The product bound follows as well from \(e_i<1/2\).

Now take two dates \(s<t\), put \(r=t-s\), and let \(E_{s,t}\)
be the rounding error function for just those \(r\) edges.
The exact composition identity is
\[
 E_t(k)-(Q_t/Q_s)E_s(k)=E_{s,t}(I_s(k)).                     \tag{6}
\]
Under uniform translation of \(k\) the law of \(I_s(k)\)
modulo any positive integer \(d\) dominates \(Q_s\) times
uniform measure. Indeed take a multiple \(M\) of \(D_s d\).
On \(0\le k<M\), the nondecreasing function \(I_s\) takes
every integer from 0 to \(M Q_s-1\), since it starts at zero,
ends at \(I_s(M)=M Q_s\) and never jumps by more than one.
These integers cover each residue \(M Q_s/d\) times. We may
also take \(M\) divisible by \(D_t\). Use \(d\) a period of
\(E_{s,t}\). Minimizing the second moment about a constant gives
\[
 Q_s\operatorname{Var} E_{s,t}
     \le \operatorname{Var}_k E_{s,t}(I_s(k))
     \le(\sqrt{A_s}+\sqrt{A_t})^2.                           \tag{7}
\]
This is what allows the segment estimate to apply to a budget
already in motion. It requires no independence from its past.

Select the earliest date with \(A_t\le h\), then repeatedly
the earliest such date at distance at least
\(b=\lceil 4+401h/c_*\rceil\) from the last selected date.
Every qualifying date is covered by the \(b\) dates beginning
at some selected date. In any gap of length \(r\) between two
selected dates, (7) precludes the lemma's small loss hypothesis.
Consequently
\[
 \sum_{s\le i<t}e_i^{49/50}
 \ge \left(\sum_{s\le i<t}e_i\right)^{49/50}
 \gg r^{-49/100}.
\]
If there are \(m>0\) such gaps of lengths \(r_j\), convexity
and (5) give
\[
 1\gg\sum_j r_j^{-49/100}\ge m^{149/100}T^{-49/100}.
\]
Counting the covered dates proves (4). Taking \(h\) a sufficiently
small fixed multiple of \(T^{100/149}\) gives the positive fraction
and mean conclusions for sufficiently large \(T\). For bounded
\(T\), the first step has variance
\((1-\operatorname{den}(q_0)^{-2})/12\ge1/16\) by its uniform
grid, so the constants can be adjusted.

## Scope of the two bounds

Equation (2) controls every cutoff in window length, over a
limited number of steps. Equation (4) has no time restriction
before repeats, but averages over an entire period of lengths.
Periods can be large. Neither result interchanges the infinite
depth limit with an average over growing windows. In particular
(4) does not give a lower bound for the variance of the limiting
mark process at a fixed window length.

Growth of variance by itself is compatible with ordinary arrival.
For example \(x=2^{T+1}\) gives \(T\) distinct positive-multiplier
steps before the last halving. The result limits cancellation
of rounding errors on such paths and on any putative escape.
It does not bound the budget required to reach 1 or exclude a cycle.
