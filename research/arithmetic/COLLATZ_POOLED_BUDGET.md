# Paying for Collatz excursions from the levels crossed

The first descent from 79 reaches 76 in eight shortcut steps. Its
[integer cost](COLLATZ_INTEGER_BUDGET.md) is 32 units. With one
unit assigned to each level above 1 it crosses only three funded
levels. One more step takes 76 to 38. The two legs together cost
33 and cross 41 levels. Continuing to 1 from 38 costs another 39,
so the original 78 units suffice with six to spare. The surplus
matters even after the first halving.

We prove that waiting for a halving can save an unbounded factor
in the amount that must be assigned to levels. We also give a
single sublinear allocation that pays for a phase from most starting
values. Across many legs the typical bill to reduce a start by a
factor of \(2^r\) has order \(r(\log r)^2\) in the range proved
below. Following one particular orbit can still lead to an unpaid
phase.

## The exact accounting rule

Use the shortcut Collatz map, with odd update \((3x+1)/2\). From
\(b>1\) a leg ends at the first \(y<b\). Write \(C(b)\) for its
minimum initial budget under the rounded update (1) of the
[integer cost theorem](COLLATZ_INTEGER_BUDGET.md). Start each leg
with fresh record data. A phase concatenates legs from \(b\) up
to the first state \(z\le\lfloor b/2\rfloor\). This state necessarily
ends a leg. Let \(P(b)\) be the sum of the leg costs. Missing
endpoints give infinite costs.

A nondecreasing integer function \(A\), with \(A(1)=0\), assigns
\(A(i)-A(i-1)\) units to level \(i\). Immediate settlement requires
\(C(b)\le A(b)-A(y)\). Pooled settlement requires
\(P(b)\le A(b)-A(z)\). In both rules the allocation is a guarantee
for any one starting value. Different hypothetical runs can use the
same level. Levels used within a run are disjoint.

The charge can be made online. For the first \(s\) steps of a leg,
compute the exact minimum to survive those steps, allowing exhaustion
on the last step. This is 0 for the empty path. Otherwise start
with 1 at date \(s-1\) and apply \(v\mapsto\lceil v/q_i\rceil\)
backwards for \(i=s-2,\ldots,0\), where \(q_i\) is the local
rounded-update ratio. Every ratio used is strictly between 0 and 1.
Extending the path adds at least one unit of cost, since the new
requirement at the old last input is at least 2 and the backward
maps increase by at least one per unit. Debit only the increase.
Close out a leg with its actual charge and start the next prefix
calculation at zero. This uses stored path data and may recompute
the cost. The cash balance strictly decreases at every funded step.

A sufficient test from \(b\) is to reserve \(A(\lfloor b/2\rfloor)\)
and pay from the difference. On success at least \(A(z)\) is left.
One can keep any surplus. With the exact settlement rule one may
instead spend up to the available balance, checking the required
reserve at arrival. A failed test gives no dynamical conclusion.

**Proposition (minimum allocation).** For any finite collection of
completed tests \(b\mapsto y_b\) of cost \(c_b\), one per listed
start, the least possible total allocation equals the maximum total
cost of pairwise disjoint intervals \((y_b,b]\). On a full range
\(2,\ldots,N\) with all descents completed, the pooled minimum
is at most the immediate minimum.

Indeed the pointwise least allocation satisfies
\[
 A_*(1)=0,\qquad A_*(b)=\max\{A_*(b-1),\,c_b+A_*(y_b)\},
\]
omitting the second term for unlisted starts. This follows by
induction on \(b\). The maximum over disjoint intervals satisfies
the same recurrence by splitting according to the last interval.
Each phase inequality follows by adding the immediate inequalities
along its legs. This proves the comparison.

## Sharp frequency of unpaid phases

Put \(X=2^d\), use uniform \(b\in[X,2X)\) and set \(\delta=1/20\).
Logarithms in the proofs below are binary.

**Theorem (pooled tail).** Uniformly for large \(d\) and integers
\(1\le K\le X^\delta\),
\[
                 \Pr(P(b)>K)\asymp (1+\log K)/K .             \tag{1}
\]
The allocation \(A(b)=\lfloor b^\delta\rfloor-1\) fails on
\(\asymp d X^{1-\delta}\) phase starts in this interval, even
with the sufficient reserve test. For each fixed \(B>0\), every
allocation with \(A(2X)\le B X^\delta\) fails exact pooled
settlement on at least \(\gg_B d X^{1-\delta}\) starts.

The lower tail follows from \(P\ge C\) and the
[budget tail](COLLATZ_INTEGER_BUDGET.md). Its lower bound still
holds up to \(K\le (1+B)X^\delta\). Indeed the only range-dependent
error there is \(\sqrt{32K/(1+\log K)}\,\chi^d=o(1)\), with
\(\chi=(1+\sqrt3)/(2\sqrt2)\) and \(\chi^{20}<1/2\). For the
lower bound on failures take \(K=\lceil B X^\delta\rceil\).
The smooth allocation releases at least
\((1-2^{-\delta})X^\delta-1\) before touching the reserve.
Thus the upper tail suffices.

Let \(G_i=3^{k_i}2^{-i}\) with \(k_i\) the odd count through \(i\)
steps and \(x_i=T^i(b)\). The first \(d\) parity bits are uniform
by the parity bijection. Hence \(G_i\) is a positive martingale
through \(d\) and \(\mathbb E\sqrt{G_i}=\chi^i\). Until and
including the first halving of the starting level, for \(i\le d\),
\[
 1\le x_i/(bG_i)
   =\prod_{j<i:\,x_j\ {\rm odd}}(1+1/(3x_j))
   \le \exp(2d/(3b))\le2 .
\]
For \(K\ge2\) take \(L=\lceil\log K/\log(1/\chi)\rceil\le d\).
No halving by \(L\) implies \(G_L\ge1/4\), of probability at most
\(2\chi^L\le2/K\).

Otherwise each leg starts at \(a>b/2\). Its record weight at
any preterminal date is
\(w=5^{\lfloor\log_5(\text{leg maximum so far})\rfloor-\lfloor\log_5 a\rfloor}
\le20\max_{i\le L}G_i\).
The cost of a leg is at most twice its sum of weights here. Indeed
the ceiling expansion in the integer cost proof weights each term
by at most \(\exp(2d/(3b))\,6/5<2\), applying the same product
bound within that leg and \(5/6<30xF(30x+1)<1\) for \(x\ge2\),
where \(F(B)=(B^3-31^3)/B^4\).
Thus \(P(b)\le40L\max_{i\le L}G_i\). The martingale maximal
inequality gives probability at most \(40L/K\) of exceeding \(K\)
in this case. The bound for \(K=1\) is immediate. This proves (1).

Summing dyadic intervals gives \(O(N^{19/20}(1+\log N))\)
possible failed phase starts through \(N\). With only
\(\lfloor N^{1/20}\rfloor-1\) units one can therefore reach 1
or identify such a failure. The [earlier allocation](COLLATZ_INTEGER_BUDGET.md)
assigns a separate clipped cost to every level and has order
\(N(1+\log N)^2\) with the same order of upper bound on exceptions.
The exceptional sets differ. These one-phase estimates alone do not
control how many orbits enter those sets.

## High excursions that end in a very small drop

The following argument counts excursions which bring a large bill
and cross very few levels at first descent. A single further step
then supplies a long interval of levels. The gain tilt also appears
in [Weaver, paper 219, §2](https://rstation.ai/problems/collatz/papers/219/v1)
in a search for remote visitors. We give the counting proof here.

**Lemma (positive drift bridges).** Let independent identically
distributed steps have two possible values \(a>0>-b'\), both of
positive probability, and mean \(m>0\). Fix \(0<c<a\) and \(D>0\).
For a possible endpoint \(u\) with \(|u-mn|\le D\sqrt n\), the
probability of ending at \(u\) and having every proper nonempty
prefix and suffix sum greater than \(c\) is \(\gg n^{-1/2}\)
for all sufficiently large \(n\), uniformly in \(u\).

Force the first and last \(J\) steps positive. For fixed \(J\)
and large enough \(n\) the remaining target is attainable within
\((D+1)\sqrt{n-2J}\) of its mean. Conditional on the forced steps
the endpoint probability is at least \(c_0/\sqrt n\) by Stirling,
with \(c_0\) independent of \(J\). For a prefix of length
\(J+i\le n/2\), a violation requires the free sum to be at most
\(c-Ja\). By Hoeffding its probability is at most
\(C\exp(-c_1(J+i))\), since the deviation is \(Ja-c+mi\).
Given this prefix, the remaining free steps have maximum atom
\(O(1/\sqrt n)\) by the binomial formula. Sum these joint bounds.
For lengths above \(n/2\) a violation alone has probability
\(O(\exp(-c_2 n))\) per length by positive drift, with the forced
letters only helping. Apply the same estimates in reverse. Choose
\(J\) large enough to lose less than half the endpoint lower bound
for large \(n\), then include the fixed probability of the forced
steps. This proves the lemma.

**Theorem (separation of settlement rules).** For every fixed \(B>0\),
on infinitely many dyadic intervals every allocation satisfying
\(A(2X)\le B X^\delta\) fails immediate settlement on at least
\[
                         \gg_B X^{1-\delta}d^{3/2}              \tag{2}
\]
starts that the smooth pooled rule pays for. All these starts
reach half in two legs and have \(P(b)\ll_B X^\delta/d\).
On the collection of excursions constructed below, the minimum
immediate allocation exceeds the minimum pooled allocation by
a factor \(\gg d\).

Write \(\lambda=\log 3\). Take arbitrarily large integers \(h\)
with \(k=\lfloor h/\lambda\rfloor\) and
\(0<h/\lambda-k<1/h\), using convergents from below to the
irrational \(1/\lambda\). Put \(\epsilon=h-k\lambda\).
Then \(0<\epsilon<\lambda/h\) and
\(1-2^{-\epsilon}\ge2^{-h}\) by integrality.

Under fair parity bits, \(S_i=\log G_i=k_i\lambda-i\) has mean
increment \(-\mu=\lambda/2-1\). Under independent bits with odd
probability \(3/4\) the mean is \(\nu=3\lambda/4-1>0\).
The tilted probability of any prefix is its fair probability
times \(2^{S_i}\). Set
\[
 \gamma=\frac{\mu\nu}{\mu+\nu},\qquad H=2^{\gamma h}.
\]
In particular \(\gamma>\delta\), as follows from
\(1.58<\lambda<1.59\) by integer powers.

For each integer \(j\) within \(\sqrt h\) of
\(\mu h/(\mu+\nu)\), choose \(a=\lceil(j+\gamma h)/\lambda\rceil\)
and \(u=a\lambda-j\in[\gamma h,\gamma h+\lambda)\).
Then \(u=\nu j+O(\sqrt h)\) and
\(u+\epsilon=\mu(h-j)+O(\sqrt h)\). The prescribed odd counts
\(a,k-a\) are feasible for large \(h\) since both are within
\(O(\sqrt h)\) of the corresponding interior means.

Apply the lemma with \(c=1/10\) to the tilted prefix ending at
\(u\). All intermediate heights are strictly between 0 and \(u\).
Under the fair law this event has probability \(\gg1/(H\sqrt h)\).
On the independent fair suffix apply the lemma to the **negatives**
of the increments, of mean \(\mu\), ending at \(u+\epsilon\).
Its probability is \(\gg1/\sqrt h\). At each interior suffix
date the downward displacement is between \(c\) and
\(u+\epsilon-c<u\). This last margin ensures positive height
until the final step even though \(S_h=-\epsilon\).
The maximum occurs uniquely at \(j\), so the events for distinct
\(j\) are disjoint. Append one even bit. The resulting collection
of length \(h+1\) words has fair mass
\[
                            \gg 1/(H\sqrt h).                   \tag{3}
\]

Fix a small \(\eta>0\) depending on \(B\), and take
\[
 d=\lfloor\delta^{-1}\log(\eta Hh^2)\rfloor,\qquad X=2^d .
\]
Then \(d/h\to\gamma/\delta>1\), so \(h/X=o(2^{-h})\).
Every lift of these words to \([X,2X)\) stays above \(b\) through
dates \(1,\ldots,h-1\). At date \(h\) the ratio \(y/b\) lies
between \(2^{-\epsilon}\) and
\(2^{-\epsilon}\exp(h/(3b))<1\). Thus the first descent is
at \(h\), with \(b/2<y<b\) and
\(b-y\le b\epsilon\ln 2<4X/h\). The extra even bit gives
\(z=y/2\le b/2\) and \(z<X\).

The peak is at least \(bH\) and all states up to descent are at
most \(6bH\). From \(j\) to \(h-1\) each record weight is at
least \(H/5\). The [integer cost lower bound](COLLATZ_INTEGER_BUDGET.md)
gives \(C\ge\sum w_i\).
The short-path upper bound above also applies. Hence, with absolute
constants independent of \(\eta\) for sufficiently large \(h\),
\[
                  c_* hH\le C(b)<P(b)=C(b)+1\ll hH .
\]
Since \(X^\delta\asymp\eta Hh^2\), the smooth pooled allocation
pays all these bills even with the reserve.

Partition \([X,2X)\) into \(h\) equal half-open intervals. Expand
each leftwards by four interval lengths. Extend \(A\) to real
arguments by taking floors. The sum of its variations from the
expanded left endpoints to the original right endpoints is at
most \(5B X^\delta\) by telescoping in five residue classes.
At least half the intervals have variation at most
\(10B X^\delta/h\), less than \(c_*hH\) if \(10B\eta<c_*\).
For every selected word lifted into these intervals the immediate
bill exceeds \(A(b)-A(y)\).

Each interval contains \(\gg X/(h2^{h+1})\) complete periods of the
parity table. By (3) the number of such failures is therefore
\(\gg X/(H\sqrt h)\asymp_B X^{1-\delta}d^{3/2}\), proving (2).
For the allocation ratio use the entire collection of lifts.
Taking one from every sixth interval gives disjoint immediate
intervals costing \(\gg h^2 H\) together. All pooled intervals
contain level \(X\), so putting the largest pooled charge there
costs only \(O(hH)\). This proves the claimed ratio.

## Paying for many descents on the same orbit

Here one balance is carried until the value is reduced by a prescribed
factor. We control the cost across the entire run, including every
intermediate minimum. The exact rounded charge can depend on high
bits of the current integer. Conditioning on the charge and treating
the remaining parity bits as independent would be unjustified.

**Theorem (cost of repeated descent).** Let \(X=2^d\), take a uniform
integer \(b\in[X,2X)\). Put \(\ell=\log 3\),
\(\delta_*=1-\ell/2\), and \(H_2(p)=-p\log p-(1-p)\log(1-p)\).
Fix
\[
 0<\delta<\delta_*,\qquad
 0<\lambda<I(\delta)=1-H_2((1-\delta)/\ell).
\]
Let \(1\le r\le\delta d\) be an integer. Write \(Q_r(b)\)
for the sum of the leg costs up to the first
\(x_i\le b/2^r\), infinite if never reached. For some absolute
\(C_0\), uniformly for large \(d\) and
\[
       C_0 r(1+\log r)^2\le K\le X^\lambda,
\qquad
       \Pr(Q_r(b)>K)\asymp \frac{r(1+\log K)}{K}.             \tag{4}
\]
As \(r\to\infty\), with probability \(1-O(1/\log r)\) the cost
lies between two positive absolute multiples of \(r(\log r)^2\).
In particular, for \(r=\lfloor d/20\rfloor\) a single initial
budget of order \(d(\log d)^2\) typically pays all the way down
to at most \(2b^{19/20}\). No new units are issued.
Examples of admissible \((\delta,\lambda)\) include
\((0.05,0.02),(0.075,0.02),(0.20,0.00005)\).
The typical cost conclusion also holds at
\(r=\lfloor\delta_*d-3\sqrt{d\ln\ln d}\rfloor\), reaching
\(b^{\log_4 3+o(1)}\) or below. No exponential tail range is
asserted at this moving endpoint.

### A comparison using only parity words

Extend the first \(d\) fair bits by independent artificial fair bits.
Use the multiplicative gain \(G\) alone. Cut this walk into legs
whenever the gain falls strictly below its value at the last cut.
For one such leg let \(g_i\) be the gain relative to its beginning,
\(g_0=1\), let \(\sigma\) be its length, and put
\[
   V=\sum_{i<\sigma}\max_{0\le j\le i} g_j,\qquad
   D=-\log g_\sigma\in(0,1].
\]
The bound \(\Pr(\sigma>n)\le\chi^n\) gives finite legs almost
surely. The pairs \((V_j,D_j)\) over successive legs are independent
and identically distributed by stopping on fair bits. Their two
coordinates need not be independent. Set
\(M=\min\{j:\sum_{\ell=1}^j D_\ell\ge r\}\).
Then \(M\ge r\), \(\mathbb E M\le2r\) and
\(\Pr(M>n)\le e^{-c n}\) for \(n\ge4r\), since each leg starting
even has \(D_j=1\) and these are independent fair events.

Put \(m=d-\lceil2\log d\rceil\). Missing the gain target
\(G_i\le2^{-r}\) by \(m\) requires \(k_m>(m-r)/\ell\).
The binomial Chernoff bound gives
\[
 \Pr(\text{miss})\le
  2^{-m(1-H_2((m-r)/(m\ell)))}
  \le 2^{-dI(\delta)+O_\delta(\log d)}.                       \tag{5}
\]
Indeed the threshold fraction stays above \(1/2\) and its minimum
is at least \((1-\delta)/\ell-O_\delta((\log d)/d)\).

Through \(m\) every cut agrees with the actual first descent from
that cut's start. For a cut at \(j\) the start is \(x\ge2^{d-j}\).
Until the first strict relative gain drop the actual states are
at least \(x\). At the drop after \(h\le m-j\) steps the relative
correction is bounded by \(\exp(h/(3x))-1=O(m2^{j-d})=o(2^{-h})\),
smaller than the gap below one by the dyadic denominator. This
proves the assertion by induction. At the first gain hit of
\(2^{-r}\) or below the correction in units of the original start
is at most
\[
    2^{-r}\big(\exp(m2^r/(3b))-1\big)=O(m2^{-d})=o(2^{-m}).
\]
Indeed all earlier states exceed \(b2^{-r}\). Strict undershoot
has gap at least \(2^{-m}\) since a hit has date at least \(r\).
Equality requires precisely \(r\) initial even steps with zero
correction. Neither type of actual hit can occur earlier than its
gain counterpart.

Within each such leg, a record weight lies between \(1/5\) and
10 times the corresponding running maximum of relative gain.
The cost comparison used for (1) therefore gives
\[
             \frac16\sum_{j=1}^r V_j
             \ \le Q_r(b)\le\ 20\sum_{j=1}^M V_j .           \tag{6}
\]
Only the exceptional probability (5) is lost when transferring
probability estimates. No artificial bits are used to simulate
the actual trajectory beyond date \(d\).

### Cost of the independent legs

For real \(v\ge1\),
\[
                     \Pr(V>v)\asymp(1+\log v)/v .
\]
Indeed except on a set of probability \(O(1/v)\), the duration
is \(O(1+\log v)\) by the bound on \(\sigma\). Apply the gain
maximal inequality. In the other direction stop at first drop
or at gain at least \(A=32v/(1+\log v)\). The stopped martingale
is bounded by \(3A/2\) and its lower exit contributes at most
\(3/4\) to its mean, using the initial even half. Upper exit
therefore has probability at least \(1/(6A)\). It contributes at
least \(A\lfloor\log A\rfloor>v\) to \(V\), because the gain can
at most halve in a step. The strict inequality follows from
\(\log(1+z)\le1+z/2\) for \(z=\log v\ge0\).

Write \(Y_j=\min(V_j,K)\). Tail integration gives
\(a_K=\mathbb E Y_j\asymp(1+\log K)^2\) and
\(\mathbb E Y_j^2\ll K(1+\log K)\).
For the lower bound in (4), the probability among the first \(r\)
legs of any \(V_j>6K\) is \(\gg r(1+\log K)/K\) by independence
and the lower cutoff on \(K\). For the upper bound, the probability
of any \(V_j>K\) through \(M\) is at most
\(\mathbb E M\,\Pr(V>K)\), since \(\{M\ge j\}\) uses only earlier
legs. The same observation gives
\[
  \mathbb E\left(\sum_{j=1}^M(Y_j-a_K)\right)^2
    =\mathbb E M\,\operatorname{Var}(Y_1)
    \ll rK(1+\log K)
\]
by orthogonality, first truncating the sum and then taking its
mean-square limit. Choose \(C_0\) so large that \(K/(40a_K)\ge4r\)
throughout the range. This is possible since
\(K/(1+\log K)^2\) is eventually increasing and at the lower
cutoff its ratio to \(r\) grows uniformly with \(C_0\).
The event \(Ma_K>K/40\) thus has probability
\(O(\exp(-c' K/(1+\log K)^2))\). Chebyshev at \(K/40\) on the
centered sum gives the required upper bound in (6). The error
(5) is \(o(r(1+\log K)/K)\) uniformly, proving (4).

Finally take \(K=C_0 r(1+\log r)^2\), which is in range for
large \(d\). The upper tail is \(O(1/\log r)\). For the lower
side \(\sum_{j=1}^r Y_j\) has mean \(ra_K\asymp r(\log r)^2\)
and variance \(O(rK(1+\log K))\). Chebyshev at half its mean and
(6) prove the assertion. At the moving endpoint,
\((m-r)/\ell-m/2\ge 2\sqrt{d\ln\ln d}/\ell\) eventually.
Hoeffding bounds the miss probability by
\(\exp(-8d\ln\ln d/(m\ell^2))=o(1/\log d)\).
The same truncated-sum argument at the typical budget still
works, since it only needs this smaller error there. We do not
assume fresh parity information beyond the original word.

For a comparison with a continuous record on the identical path,
and additional checks at this horizon, see the
[record comparison](COLLATZ_RECORD_COMPARISON.md).

## Reproduction and limits

Run `python3 research/arithmetic/verify_collatz_pooled_budget.py`.
The checker compares incremental charges to reverse costs through
4096 and checks both allocation recurrences against exhaustive
disjoint subsets through 16. The minimum totals through 4096 are
80801 immediate and 37442 pooled. With \(A(b)=b-1\), respectively
109 and 101 starts fail their own local tests. The checker also
counts words at one prescribed peak for each of \(h=8,27,65,485\)
by integer dynamic programming and lifts a representative to
\([2^{2h},2^{2h+1})\) to check the two legs. These examples test
the excursion construction at illustrative scales. The checker
compares cuts and charges for all 4096 words of length 12 lifted
from the interval starting at \(2^{30}\), recording 10484 first
hits across the four factors 2, 4, 8 and 16. The finite checks
test the algebra. The asymptotic counts use the proofs above.

An orbit that never falls below its start would also fail to
halve. The estimates allow such starts. Even the elementary family
\(2^a-1\) eventually costs more than the entire smooth allocation
by the [first-descent lower bound](COLLATZ_INTEGER_BUDGET.md).
Thus universal convergence would require a further argument. For
example, one would have to handle the remaining expensive starts
and any nonarrivals without assuming a uniform distribution of the
running minima.
