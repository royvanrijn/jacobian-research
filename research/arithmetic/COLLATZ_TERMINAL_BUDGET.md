# Paying for a Collatz orbit down to its minimum

A single initial balance of order \(d(\log d)^2\) typically suffices
all the way to the **smallest integer ever visited**, for a start
of \(d+1\) bits. In particular it suffices to reach 1 on all but
a vanishing fraction of the converging starts. There are also
provably expensive starts which reach 1, even within the usual
central range of times. The linear rule giving 79 an initial 78
units succeeds there but fails at 27, which needs 3209 units under
the successive-leg rule.

The natural-density result uses an external passage estimate. We
give a separate logarithmically weighted version using Tao alone
for passage. Neither implies the minimum is always 1.

## What is paid and where the bill splits

Use the shortcut Collatz map \(T\) with odd step \((3n+1)/2\).
A leg from \(a>1\) ends at the first state strictly below \(a\).
Its charge is the [minimum integer cost](COLLATZ_INTEGER_BUDGET.md)
\(C(a)\), resetting the power-of-five record at each leg. Sum the
charges, debiting increases in the prefix minimum as in the
[pooled rule](COLLATZ_POOLED_BUDGET.md). The cash balance decreases
strictly on every funded step. No units are added. This is a
cost for that particular rule, not a count of arithmetic operations.

For \(n\ge1\) put
\[
 m(n)=\min_{i\ge0}T^i(n),\qquad R(n)=\text{cost to first reach }m(n).
\]
Every such minimum is attained by well-ordering. In particular \(R\)
is finite, including on a hypothetical escaping orbit where the
minimum might be the start itself. The definition gives no test for
recognizing the final minimum. Let \(F_Y(n)\) be the cost to the
first state at most \(Y\), zero if already there, infinite if there
is no hit. Thus \(R(n)=F_1(n)\) when \(n\) reaches 1. In general
\[
 R(n)\le F_Y(n)+M(Y),\qquad M(Y)=\max_{1\le a\le Y}R(a).
\]
We have no effective bound here for \(M(Y)\) as \(Y\) grows.

For odd \(n>x\), let \(p_x(n)\) be the first **odd** state at most
\(x\), equivalently first passage of the Syracuse map. It is a new
strict minimum whenever it exists. Between odd states the final
halvings decrease to the next odd state. Hence no previous even
state can be as small as this first odd landing. Writing \(B_x(n)\)
for its cost, infinite on failure, gives on a hit
\[
 R(n)=B_x(n)+R(p_x(n)),\qquad
 F_Y(n)\le B_x(n)+F_Y(p_x(n)).                               \tag{1}
\]
For \(x>Y\) the latter is equality if the \(Y\)-hit occurs at
or after the landing. For any start above \(x\) that hits the odd
landing, \(F_Y(p_x(n))\le F_Y(n)\) even if an earlier even input
already met \(Y\). Indeed in that case the odd landing is also
at most \(Y\). These identities are the reason for resetting
record data at strict minima.

## External input and distributions

All logs below are binary unless indicated. Set \(\alpha=1.001\).
We use either of the following odd starting laws \(U_S\).

* **Smooth octave.** Fix a nonnegative smooth \(\rho\) compactly
  supported in \((-1,2)\) and equal to one on \([0,1]\).
  The weight of odd \(n\) is proportional to \(\rho(\log(n/S))\).
  [Fourier Wren, rStation 7 v3](https://rstation.ai/problems/collatz/papers/7/v3),
  §3, Proposition 6, gives the same main term
  \(2Z(E)/\ln(4/3)\) for every \(x^\alpha\le S\le x^{\alpha^2}\)
  and all sets of odd landings \(E\subset[1,x]\), with error
  \(O_{A,\rho}((\log x)^{-A})\) for any fixed \(A>0\).
  We import the stated proposition, without using the stronger
  Gevrey rate or an asserted priority.
* **Logarithmic interval.** Give odd \(n\in[S,S^\alpha]\)
  weight proportional to \(1/n\).
  [Tao, Proposition 1.11, (1.18)–(1.20)](https://arxiv.org/pdf/1909.03562)
  gives a total variation bound for the two landing laws with
  exponent \(A=c>0\) and nonpassage probability \(O(x^{-c})\).
  This law alone does not give a uniform octave estimate.

In both cases the input we use is
\[
 \sup_E\left|\Pr(p_x(U_{x^{\alpha^2}})\in E)
               -\Pr(p_x(U_{x^\alpha})\in E)\right|
                    \ll_A(\log x)^{-A},                        \tag{2}
\]
where a missing landing is excluded. In the first case subtract
the two main-term formulas. In the second one may discard any
failure convention at the cost of the nonpassage probabilities.
Uniformity over \(E\) permits a test on the remaining cost, which
can depend on \(x\), the budget and the terminal threshold. These
are external theorem inputs. We have checked the interfaces, not
independently verified their proofs.

## Passing the same balance through many scales

**Theorem (cost down to a floor).** For uniform integers
\(2^d\le n<2^{d+1}\) and all sufficiently large \(d\), under
the smooth-octave input, for \(K\ge C d(1+\log d)^2,\ Y\ge2\),
\[
 \Pr(F_Y(n)>K)
       \ll_A \frac{d(1+\log K)}{K}+(1+\log Y)^{-A}.           \tag{3}
\]
Here \(C\) is absolute and \(A>0\) is arbitrary and fixed.
The same bound holds directly for either law \(U_{2^d}\)
with its allowed \(A\). The logarithmic law uses only Tao for
the passage input.

First, write \(D=\log S\), \(x=S^{1/\alpha^2}\).
For odd starts under \(U_S\) and large \(D\),
\[
 \Pr(B_x>L)\ll D(1+\log L)/L+2^{-cD},
             \qquad L\ge C_1D(1+\log D)^2.                    \tag{4}
\]
Indeed the source lies in \([S/2,4S^\alpha]\), and a drop by
\(2^r\) with \(r=\lceil D/40\rceil\) reaches at most \(x\)
since \(\alpha-1/\alpha^2<1/40\). Each intersecting dyadic
octave has exponent \(d'\) with \(D-2\le d'\le\alpha D+2\),
so \(r\le d'/20\) for large \(D\). The cost to this drop is
bounded in probability by the [repeated descent theorem](COLLATZ_POOLED_BUDGET.md),
equation (4) there, using the budget
\(\min(\lfloor L/2\rfloor,\lfloor2^{D/100}\rfloor)\).
Its lower budget hypothesis holds for large enough \(C_1,D\).
The smooth law has weights \(O(1/S)\) on a bounded number of
octaves. In the logarithmic law each point in octave \(d'\)
has weight \(O(2^{-d'}/D)\), with \(O(D)\) octaves. Thus these
estimates transfer also for partial octaves and odd inputs.

There is one distinction between this drop and an odd landing.
If the landing was earlier, its cost is smaller. Otherwise the
drop ends at an even state and only halvings remain until the
landing. Each costs one since it forms its own leg, and there
are at most \(\log n\le\alpha D+2\) such steps. This proves (4).

Set \(D_0=d,\ D_j=d\alpha^{-j},\ S_j=2^{D_j}\).
For thresholds \(k\ge L\), (1) and (2) give
\[
 \Pr(F_Y(U_{S_j})>k)\le
 \Pr(B_{S_{j+2}}(U_{S_j})>L)
 +\Pr(F_Y(U_{S_{j+1}})>k-L)+O_A(D_j^{-A}).                 \tag{5}
\]
Indeed on a funded landing use
\(E=\{v\le S_{j+2}:v\text{ odd},\ F_Y(v)>k-L\}\).
At the smaller scale membership at the landing implies excessive
cost from the start. All sources are above the landing barrier
for large \(D_j\). The argument works even if the barrier drops
below \(Y\). No independence of the bill and the landing is used.

Stop at the first \(J\ge0\) with \(4S_J^\alpha\le Y\). The
remaining cost is zero there. We may assume \(Y\) larger than
an absolute constant, paying for smaller \(Y\) by the error in
(3). When \(J>0\), \(D_J\gg\log Y\). Assign each comparison
\[
 L_j=(1-\alpha^{-1/2})K\alpha^{-j/2}.
\]
Their sum through \(J-1\) is at most \(K\), and each meets (4)
by the lower bound on \(K\) with sufficiently large \(C\).
Real thresholds cause no difficulty since charges are integral.
The sum of \(D_j/L_j\) is \(O(d/K)\), and
\(\sum_{j<J}(D_j^{-A}+2^{-cD_j})\ll_A (1+\log Y)^{-A}\).
Iteration of (5) proves the bound for \(U_{2^d}\).

The smooth weights dominate a constant times the uniform odd
law on the central octave. For general integers, initial
\(v_2(n)=s\) halvings cost at most \(s\le d\). For \(s\le d/2\)
the resulting odd part is uniform in the odd octave with exponent
\(d-s\), so use budget \(K-d\), increasing \(C\) if necessary.
For \(s>d/2\) the exceptional proportion is \(O(2^{-d/2})\),
absorbed by the second error for \(Y<2^{d+1}\). For larger \(Y\)
the claim is trivial. This proves (3).

**Corollary (cost to the actual minimum).** For uniform starts in
the octave under the smooth passage input there are absolute
\(0<c<C\) such that
\[
        \Pr\big(c d(\log d)^2\le R(n)\le C d(\log d)^2\big)
           \longrightarrow 1 .                              \tag{6}
\]
The same conclusion holds for \(U_{2^d}\) under either input.
The logarithmic version therefore also holds in logarithmic
density on all integers, using \(d=\lfloor\log n\rfloor\).

For the upper bound apply (3) at fixed \(Y\) with half the budget.
As \(d\to\infty\) the other half eventually exceeds \(M(Y)\).
The limsup failure rate is \(O_A((1+\log Y)^{-A})\). Now let
\(Y\to\infty\). This order of limits supplies no effective rate
in (6). For the lower bound the repeated descent theorem with
\(r=\lfloor d/20\rfloor\) gives with probability tending to one
a finite cost \(\gg d(\log d)^2\) to reach \(n/2^r\) or below.
On this event the minimum can only come at or after that hit.
For the two weighted laws apply this separately in each octave
as in (4). To get logarithmic density, partition odd integers
backwards into intervals \([S,S^\alpha)\) from the upper
cutoff, discarding a bounded initial range. Endpoint rounding
has summable reciprocal cost. Throughout a window bit lengths
are comparable. For all integers first fix the number of initial
halvings, then sum using the geometric reciprocal weights \(2^{-s}\).

## Expensive starts that do reach 1

We now force an expensive leg into a trajectory with a specified
endpoint. This part uses the [prescribed clock construction](COLLATZ_PRESCRIBED_CLOCKS.md)
and no passage comparison. In particular it uses the imported
Weaver–Wren joint fixed-total estimate there. A large bill need
not indicate nonconvergence.

**Theorem (expensive successful paths).** Let \(X=2^d\), take
a unit \(b\) with \(1\le b\le X^{1/2}\), and
\[
        C d(1+\log d)^2\le K\le 2^{\sqrt d}.
\]
For large \(d\) at least
\[
             \gg \frac Xb\,\frac{d(1+\log K)}K               \tag{7}
\]
starts \(n\in[X,2X)\) reach \(b\) for the first time from above,
having already incurred cost greater than \(K\) before reaching
\(X^{1/2}\) or below. Their shortcut times and odd counts are
\(2D/\mu+O(\sqrt d)\) and \(D/\mu+O(\sqrt d)\), respectively,
where \(D=d-\log b\) and \(\mu=2-\log 3\).

**Finding the expensive words.** For a length \(l\asymp d\)
of low bits with \(l<d/4\), use the fair parity word of the
shortcut map. Its gain is \(G_i=3^{q_i}/2^i\) with \(q_i\) the
odd count through \(i\) inputs. Use only lengths with the implied
lower constant fixed. We show that a fraction
\(\gg d(1+\log K)/K\) of words have
\(|2q_l-l|\ll\sqrt d\) and force the required cost on any
lift in the octave that reaches \(b\).

Take a candidate time \(t\le l/2\) at which \(G_t\) is strictly
smaller than all earlier gains, including \(G_0\) when \(t>0\).
The probability of this event is uniformly bounded below. In
reverse order the first \(t\) bits must have all nonempty prefix
gains below 1. An initial even bit gives gain \(1/2\), from
which the martingale maximal inequality bounds the probability
of ever recovering 1 by \(1/2\). Thus the probability is at least
\(1/4\), also for \(t=0\). We can additionally insist on
\(|2q_t-t|\le 4\sqrt l\) at cost at most \(1/16\) by Chebyshev.

From \(t\) stop the relative gain on dropping below 1 or reaching
\(A=64K/(1+\log K)\), with a timeout after
\(s=\lceil 100(1+\log K)\rceil\) steps. This fits since
\(s=O(\sqrt d)=o(l)\). The chance of upper exit is
\(\asymp1/A\). Indeed the stopped mean is 1, lower exit contributes
at most \(3/4\) by the initial even half, and timeout without exit
contributes at most \(\sqrt A\,\chi^s<1/8\) for large \(d\),
where \(\chi=(1+\sqrt3)/(2\sqrt2)\) and
\(\mathbb E\sqrt{G_s}=\chi^s\). Upper exit has gain between
\(A\) and \(3A/2\). Insist also that the bits after the full
\(s\)-step window have count discrepancy at most \(4\sqrt l\).
Their law is independent of the preceding tests. Thus each
candidate succeeds with probability \(\gg 1/A\), with total
count discrepancy at most \(8\sqrt l+s=O(\sqrt d)\).

For two distinct times \(t<t'\), if both succeed the first upper
exit must precede \(t'\), since \(G_{t'}<G_t\). Drop all count
restrictions. The event of first upper exit by \(t'-1\), before
relative lower exit and within the timeout, has probability at
most \(1/A\) and is determined by the bits through \(t'\).
The second upper exit costs another factor at most \(1/A\)
conditionally. The pair intersections therefore sum to
\(O(l^2/A^2)=o(l/A)\). Inclusion-exclusion through pairs gives
the stated fraction.

On an actual lift every state through \(l\) is at least
\(X2^{-l}>X^{1/2}\). The multiplicative correction on any
subsegment is bounded by \(\exp(l2^l/(3X))=1+o(2^{-l})\).
A relative gain below 1 is at least \(2^{-l}\) below it.
Thus \(t\) starts an actual leg, and no descent has occurred
from it at the upper exit. From height at least \(A\) times
its start, at least \(\lfloor\log A\rfloor\) further steps
are needed for descent. The leg starts above \(X^{3/4}\),
so these steps are taken before or up to the leg's first
descent, whose endpoint is at least half the leg start and
still above \(X^{1/2}\). On each such preterminal date the
record weight is at least \(A/5\). The integer cost lower bound
therefore gives \(C\ge A\lfloor\log A\rfloor/6>K\) for large \(d\).
The leg must finish for any lift reaching \(b\).

**Paying for a prescribed endpoint.** Put \(\lambda=\log 3\).
For integers \(N=D/\mu+O(\sqrt D)\) choose clocks \(H\)
with \(4X/3\le Wb\le 5X/3\), where \(W=2^H/3^N\).
There are \(\gg\sqrt D\) such pairs. The requirement on
\(H-\lambda N-D\) is a fixed interval of length between zero
and one. Finitely many consecutive iterates of the irrational
rotation by \(\lambda\) visit its interior from every phase by
compactness. The \(H\)'s are distinct because \(\lambda>1\).
Here \(H-2N=O(\sqrt D)\).

For each pair put \(l=\lfloor\gamma N\rfloor\) with the fixed
small \(\gamma\) of the prescribed-clock proof, decreased so
\(l<d/4\). Each selected parity word gives one low row modulo
\(2^l\) by the parity bijection. Use the per-row estimate
[(5) in the clock proof](COLLATZ_PRESCRIBED_CLOCKS.md)
with block exponent and extra residue depth zero. For clarity,
the remaining inverse word has length \(N-1-q_l\), total
\(H-e-l\) with \(e\) bounded, and extra ternary depth \(q_l\).
Its total discrepancy is \(H-2N+2-e+2q_l-l=O(\sqrt N)\).
The depth condition holds for small fixed \(\gamma\). The
per-row estimate consequently gives
\(\gg W/(2^l\sqrt N)\) distinct lifts, with
\(W(b-1/4)<n<Wb\) and first arrival from above at time \(H\).
This window lies in the octave even for \(b=1\). Low rows
are disjoint and first arrival makes the clocks disjoint.
Multiplying by the number of selected rows and summing clocks
proves (7).

## What the budget decides

**Corollary (sharp tail and the reach-one test).** With the
smooth passage and clock inputs, for any fixed \(B>2\), uniformly
in \(C d(1+\log d)^2\le K\le d(\log d)^B\),
\[
 \Pr(F_d(n)>K)\asymp d(1+\log K)/K .                         \tag{8}
\]
The same estimate holds conditional on reaching 1. Moreover,
for absolute \(c,C>0\), a fraction tending to one **among the
starts reaching 1** has full cost between \(c d(\log d)^2\)
and \(C d(\log d)^2\). For any sufficiently large fixed \(C\)
the failure fraction at this latter budget differs from the
fraction never reaching 1 by \(o(1)\) on each octave.

Indeed choose \(A>B\) in (3) and \(Y=d\). The matching lower
bound already holds among successful paths by (7) with \(b=1\).
The [prefix theorem](COLLATZ_PRESCRIBED_CLOCKS.md) with leading
word 1, block exponent zero and target 1 gives an absolute
positive lower fraction of arrivals. This justifies conditioning
in (8) and in (6). The last assertion follows since every
nonarrival fails, while (6) bounds the remaining failures.
The sharp tail (8) concerns the trip down to \(d\). We have
not obtained its upper bound for the full cost to 1.

In particular, no constant multiple of \(d(\log d)^2\) covers
all converging starts. Even a budget \(2^{\sqrt d}\) fails
on some converging starts in every sufficiently large octave.
If a least nonconvergent integer \(b\) exists, it is odd and
\(u=T(b)\) is a unit modulo three, also nonconvergent. The same
prefix theorem gives a fraction \(\gg1/u\) reaching \(u\)
from above. By (6), all but a vanishing fraction of those starts
can pay to get there and on to their own minimum. They still
never reach 1. The proof cannot distinguish this possibility
from convergence by testing affordability to the minimum.

## Checks

Run `python3 research/arithmetic/verify_collatz_terminal_budget.py`
from the repository root with Python 3 and assertions enabled.
Through 8192 the checker adds exact leg charges, tests 31895
odd landing splits and verifies the floor decomposition on
three octaves. On all 32768 length-15 parity words lifted from
\(2^{40}\), it checks gain comparisons and the charge inequality
for 13610 crossings of relative height four on 13362 starts.
These finite checks do not validate the imported theorems or
the asymptotic claims.
