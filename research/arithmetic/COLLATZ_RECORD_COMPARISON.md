# Carrying the record versus resetting it on the same Collatz path

Both rules pay to reach exactly the same state on exactly the same
trajectory. Keeping the record can be much cheaper. For instance
\(6,3,5,8,4,2,1\) costs 6 with the original record and 19 with
resets. In the first rule the climb from 3 to 8 crosses no new
power of five. In the second it crosses 5. The reverse ordering
also occurs. From 79 to 1 the two bills are 112 and 72.

For a typical \(d+1\)-bit start the ratio of reset cost to
continuous-record cost diverges in probability. Its fixed interior
quantiles are of order \((\log d)^2\). We prove this first for
a prescribed dyadic drop, then down to the orbit minimum using
additional passage estimates. The latter minimum need not be known
to the person running the test. The results do not prove that it
is 1.

## Conventions and inputs

Write \(x_0=b,\ x_{i+1}=T(x_i)\), with shortcut odd step
\((3x_i+1)/2\) and even step \(x_i/2\). Unless indicated otherwise
\(b\) is uniform on the integers in \([X,2X)\), \(X=2^d\), and
logs are binary. Put
\[
 \ell=\log 3,\qquad \delta_*=1-\ell/2,\qquad
 G_i=3^{k_i}2^{-i},\quad k_i=\#\{j<i:x_j\text{ odd}\}.
\]
For an endpoint first reached at time \(s\) let \(C_*\) be the
least successful [integer budget](COLLATZ_INTEGER_BUDGET.md)
carrying the initial record, and set
\[
 w_i=5^{\lfloor\log_5\max_{j\le i}x_j\rfloor-\lfloor\log_5 b\rfloor},
 \qquad W=\sum_{i<s} w_i .
\]
The cost \(Q\) with resets is the sum of the corresponding minima
on legs between successive strict minima, restarting the record
on each leg. Endpoints below the start here are strict minima.
Both bills are zero for an empty path and infinite for nonarrival.
A ratio is evaluated on nonempty completed paths. The omitted
events have probability tending to zero in the comparisons below.

We use the [exact charge criterion](COLLATZ_POWER_CHARGES.md)
on the entire path. Write \(e(x_i)=1-U_{i+1}/U_i\), the fractional
loss before removing the record factor. It depends only on the
current state, with \(0<e(x_i)\le3/x_i\) for \(x_i>1\). Then
\[
 C_*\ge W,\qquad C_*=W\quad\Longleftrightarrow\quad
 e(x_i)\sum_{j=i}^{s-1} w_j/w_i\le1\quad(0\le i<s).           \tag{1}
\]
In particular \(3W\le\min_{i<s}x_i\) suffices. The two
probabilistic inputs below are imported statements.

* [Inselmann, arXiv:2402.03276, Definition 2.6 and Theorem 2.18](https://arxiv.org/pdf/2402.03276)
  gives, for fixed \(\xi>0\), simultaneously at integer dates
  \(0\le i\le(\log b)/\delta_*\),
  \[
       b^{1-\xi}2^{-\delta_*i}\le x_i\le b^{1+\xi}2^{-\delta_*i} .       \tag{2}
  \]
  The exceptional count through \(2X\) is \(O_\xi(X^{1-c_\xi})\)
  for some \(c_\xi>0\), so the octave failure probability is
  \(O_\xi(X^{-c_\xi})\). Only the iterate bounds are used.
* For results explicitly using smooth passage we take
  [Fourier Wren, rStation 7 v3, §3, Proposition 6](https://rstation.ai/problems/collatz/papers/7/v3)
  in the [two-scale form (2)](COLLATZ_TERMINAL_BUDGET.md).
  The source laws give odd \(n\) probabilities proportional to
  \(\rho(\log(n/S))\), with a fixed nonnegative smooth bump
  supported compactly in \((-1,2)\) and equal to one on \([0,1]\).
  At \(S=x^\alpha,x^{\alpha^2}\), \(\alpha=1.001\), probabilities
  that the first odd landing at or below \(x\) belongs to an
  arbitrary set of odd integers at most \(x\) differ by
  \(O_A((\log x)^{-A})\) for any fixed \(A>0\). Missing landings
  are excluded. We use this uniformity for tests of future paths.

## The continuous record down to a fixed power

**Theorem (continuous record).** Fix \(0<\beta<1\). Stop on the
first \(x_s\le b^\beta\), or use any threshold between two fixed
positive multiples of \(b^\beta\). Under (2) there is \(\eta>0\)
such that
\[
 \Pr(s<\infty,\ C_*=W)=1-O(X^{-\eta}),\qquad
 \Pr(C_*>u d)\asymp 1/u\quad(1\le u\le X^\eta).               \tag{3}
\]
The constants can depend on the fixed parameters. Also
\(s/d\to(1-\beta)/\delta_*\) in probability.

For large \(d\), necessarily \(s\ge(1-\beta)d-O(1)\), since one
step at most halves. At the last integer date of (2) the upper
bound is \(O(b^\xi)\). Taking \(\xi<\beta\) ensures arrival by
then. Bracketing the first hit by (2) gives
\[
 ((1-\beta-\xi)\log b)/\delta_*-O(1)
 \le s\le ((1-\beta+\xi)\log b)/\delta_*+O(1)
\]
off the exceptional set. This proves the clock limit. Choose
\(\xi<\min(\beta/3,\delta_*(1-\beta)/6)\) and
\(m=\lfloor(1-\beta)d/3\rfloor\). No state from \(m\) through
arrival exceeds \(b\) on this event.

Through \(m\) the parity bits are independent and fair, by the
parity bijection. Hence \(G_i\) is a mean-one martingale with
\(\mathbb E\sqrt{G_i}=\chi^i\), where
\(\chi=(1+\sqrt3)/(2\sqrt2)<1\). Also
\[
 1\le x_i/(bG_i)=\prod_{j<i:\,x_j\ {\rm odd}}
          (1+1/(3x_j))\le\exp(m2^m/(3b)) .
\]
Write \(M_m=\max_{i\le m}G_i\). Then \(W\le10sM_m\)
and \(\Pr(M_m>A)\le1/A\). Further excluding
\(M_m>X^{\beta/2}\) gives \(3W\le\min_{i<s}x_i\) for large \(d\).
Apply (1), then the maximal bound once more, taking \(\eta\)
small enough to absorb both exceptional probabilities in \(1/u\).

For the lower bound stop at first strict drop of \(G_i\) below
one, first crossing of \(A=20u/(1-\beta)\) or time \(m\).
Lower exit contributes at most \(1/4+1/2\) to the stopped mean
by the initial even half. Timeout without exit contributes at
most \(\sqrt A\,\chi^m=o(1)\) after decreasing \(\eta\).
Upper exit has gain at most \(3A/2\), so occurs with probability
\(\gg 1/A\). All weights from that exit onward are at least
\(A/5\) for at least \((1-\beta)d-m-O(1)\) dates if the
target is reached. This gives \(C_*>ud\) either way, completing
(3). A fixed multiple of \(d\) cannot suffice with probability
tending to one.

For the specific threshold \(b2^{-\lfloor d/20\rfloor}\), (3)
also follows **without** (2). Take \(m=\lfloor d/100\rfloor\)
and use the same initial gain calculation. Until the target is
reached, through date \(d\) the actual correction is at most
\(\exp(d2^{d/20}/(3b))\). Missing the target by \(d\) thus costs
at most \(2^{(1+d/20)/2}\chi^d\) in probability. Any new record
above \(b\) from \(m\) to the hit by \(d\) requires \(G_i\ge1/2\)
for some such \(i\), of probability at most
\(\sqrt2\sum_{i=m}^d\chi^i\). Both errors decay exponentially in
\(d\). Now \(s\ge\lfloor d/20\rfloor\), so the previous proof
applies with a sufficiently large constant in \(A\).

**Corollary (same path comparison).** For that specific threshold
\(Q/C_*\) diverges in probability, and every fixed quantile of
order in \((0,1)\) is comparable to \((\log d)^2\). More generally
the same holds at every fixed power \(b^\beta\) using (2) and
smooth passage.

Indeed at the dyadic threshold the [repeated descent theorem](COLLATZ_POOLED_BUDGET.md)
puts \(Q\) between two fixed positive multiples of \(d(\log d)^2\)
with probability tending to one. At any fixed power, use the same
lower estimate at the earlier drop \(r=\lfloor c_\beta d\rfloor\)
for \(0<c_\beta<\min(1/20,1-\beta)\), and for the upper estimate
use [the cost to a floor](COLLATZ_TERMINAL_BUDGET.md) at
\(Y=X^\beta\), which is no larger than the target. For every
fixed error tolerance, (3) and the deterministic length bound
put \(C_*\) between positive multiples of \(d\) with at least
the desired confidence for large \(d\). Intersect these events,
choosing the tolerance below both quantile tail probabilities.
No independence of bills is needed. This comparison does not
give the full exponential range of reset tails at all powers.

## Control after a late descent

**Lemma (remaining paths above a floor).** Use smooth passage.
Fix \(A>0\). For all sufficiently large \(Y\le X\), off an
event of probability \(O_A((\log Y)^{-A})\), the first date
\(t\) with \(x_t\le Y\) is finite. At every earlier date \(i\),
\[
 t-i\le C\log x_i,\qquad
 \max_{i\le j\le t}x_j\le 2x_i^{9/8},\qquad
 w_j/w_i\le10x_i^{1/8}\quad(i\le j\le t).                    \tag{4}
\]
In particular the continuous cost to this floor equals its
weight sum on the same event.

Call a state \(z>Y\) good if after \(h=\lceil(\log z)/8\rceil\)
steps its value is at most \(z^{0.99}\). We show that every state
before the first hit is good with the stated probability. Goodness
is a test of the state itself, even when some steps of the test
occur after the hit. Chaining good dates up to the hit decreases
logarithms geometrically, so takes at most \(C\log x_i\) steps
starting at \(x_i\). A missed hit forever would contradict this
decrease. Within each chain segment growth is at most \(2^h\),
which proves the peak bound, and the factor five for record
rounding gives the last bound. Thus at each earlier date
\(e(x_i)\sum_{j=i}^{t-1} w_j/w_i\ll x_i^{-7/8}\log x_i<1\)
for sufficiently large \(Y\), as needed in (1).

Here is the local estimate for goodness. For a smooth odd
source at \(S=2^D\), put \(x=S^{1/\alpha^2}\).
Except with probability \(O(2^{-cD})\), the first odd landing
at most \(x\) occurs by \(\lfloor D/10\rfloor\) and every state
through that date is good if above \(Y\). To check this, use
parity bits through \(\lfloor D/3\rfloor\). The smooth law is
dominated by a constant times the uniform law on a bounded
mixture of full dyadic octaves. In each octave these bits are
fair and independent. Outside probability \(O(2^{-cD})\), every
segment of length at least \(D/25\) in these bits has odd
fraction at most \(0.54\), by Hoeffding and a union bound.
Its gain is at most \(2^{-0.14h}\) for length \(h\) since
\(1-0.54\ell>0.14\). The real correction for any segment is
\(1+O(D2^{-2D/3})\) since the initial source exceeds \(S/2\).
Consequently all states between dates \(\lceil D/20\rceil\)
and \(\lfloor D/10\rfloor\) lie below \(x\) for large \(D\).
The probability of no odd input in that interval is exponentially
small. Through date \(\lfloor D/10\rfloor\), state logarithms lie
between \(0.89D\) and \(1.11D\), so every goodness test fits in
the checked bits. Since \(0.14/8>0.01\), all tests succeed.
The same initial estimate holds under uniform octave sampling.

Let \(B_Y(n)\) mean that some state before first hit of the floor
fails its goodness test, looking forever in case of nonarrival.
If the local estimate succeeds and \(B_Y(n)\) occurs, the first odd
landing \(p_x(n)\) exists and satisfies \(B_Y(p_x(n))\).
Conversely, from either source above \(x\), a landing with
\(B_Y(p_x(n))\) implies \(B_Y(n)\). Indeed the landing exceeds
\(Y\) in this case and is a strict minimum, also relative to
earlier even states. Apply the two-scale comparison to the set
of odd landings with \(B_Y\). This bounds its source failure
probability at \(S\) by that at \(S^{1/\alpha}\) plus
\(O_A(D^{-A})\). Iterate until \(4S_j\le Y\), with
\(S_j=S^{\alpha^{-j}}\). The errors sum geometrically to
\(O_A((\log Y)^{-A})\) since the last logarithm is
\(\gg\log Y\) whenever a comparison is needed.

The smooth law dominates a constant times uniform odd sampling
on its central octave. For a general start first impose the local
estimate and require at most \(d/10\) initial even steps. This
costs \(O(2^{-cd})\) and covers all dates before the first odd
state. Bound failure from there by dropping these restrictions
except the specified number of initial halvings. Conditional on
that number the odd part is uniform in its odd octave. The bound
just proved applies there too, including when that octave starts
below \(Y\), by stopping the comparison immediately if \(4S\le Y\).
Summing with the probabilities of the initial runs proves (4).

## Down to the actual minimum

Write \(s_0\) for the first time the smallest value on the
entire forward orbit is attained. This is finite by well-ordering.
Use \(C_0,W_0,Q_0\) here for the two costs and continuous weight
sum to that date. Let \(R_d\) be the largest continuous weight
through that date, including the initial weight 1.

**Theorem (terminal continuous cost).** Under (2) and smooth
passage, for uniform \(b\in[X,2X)\),
\[
 \frac{s_0}d\ \longrightarrow\ \frac1{\delta_*},\qquad
 \frac{C_0}d-\frac{R_d}{\delta_*}\ \longrightarrow\ 0
 \quad\text{in probability},\qquad C_0-W_0=O_{\Pr}(1).        \tag{5}
\]
Both \(R_d\) and \(C_0/d\) are bounded in probability.
The same ratio and quantile comparison as above holds for
\(Q_0/C_0\), also conditional on eventual arrival at 1 using
the [positive fraction of arrivals](COLLATZ_PRESCRIBED_CLOCKS.md)
with target 1, leading word 1 and block exponent zero.
The excess estimate is tightness, without an assertion of
exact equality with probability tending to one.

Fix a large constant \(Y\) and use (4). After first reaching
\(z\le Y\) there are only finitely many possible remaining paths
to the minimum, one per \(z\). Their lengths, peaks and costs
are bounded by constants depending on \(Y\), with no effective
growth bound needed. In particular there is no new record there
for \(b\) sufficiently large. At any fixed \(0<\beta<1/2\),
(2) gives the clock down to \(b^\beta\). From that first hit
to \(Y\) the extra time is at most \(C\beta\log b\) by (4).
Let \(d\) grow, then let \(Y\) grow and \(\beta\) decrease, to
obtain the first clock limit. The constant in (4) is absolute.

For the record, use the fixed power \(1/2\). The peak after that
hit and before reaching \(Y\) is at most \(2b^{9/16}\), below
the initial value. Up to that hit, (2) as used in (3) rules out
new records after date \(\lfloor d/6\rfloor\). For dates from
\(J\) to \(\lfloor d/6\rfloor\), exceeding \(b\) has probability
at most \(\sqrt2\sum_{i\ge J}\chi^i\) using the gain correction
and Markov. Thus with arbitrarily high probability all records
through the minimum occur by a fixed \(J\), first choosing \(Y,J\)
large enough. This gives \(R_d=O_{\Pr}(1)\) and
\(0\le s_0R_d-W_0=O_{\Pr}(1)\).

To bound the excess, let \(c_i\) be the reverse requirement to
the minimum, with \(c_{s_0}=0\) and final input requiring one.
For \(i<t\), expansion of ceilings down to the first \(Y\)-hit
gives
\[
 c_i\le
 \left(\prod_{j=i}^{t-1}(1-e(x_j))^{-1}\right)
 \left(\sum_{j=i}^{t-1}w_j/w_i+(w_t/w_i)c_t\right).
\]
The product is bounded uniformly, since \(x_j\ge2^{(t-j)/C}\)
by (4) and \(e(x_j)\le3/x_j\le1/2\). The finite terminal paths
give \(c_t=O_Y(1)\). Hence
\(c_i\ll_Y x_i^{1/8}(1+\log x_i)\). At any \(x_i>Z(Y)\)
with \(Z(Y)\) sufficiently large, \(e(x_i)c_i<1\), so the
backward ceiling is exactly \(1+(w_{i+1}/w_i)c_{i+1}\).
Indeed with \(a=(w_{i+1}/w_i)c_{i+1}\) the added amount before
rounding is \(e(x_i)a/(1-e(x_i))\le e(x_i)c_i\).
Enlarge \(Z(Y)\) to include all terminal states after date \(t\).
At the first state at most \(Z(Y)\) there are again only finitely
many suffixes to the minimum. The excess at the start is the
suffix excess multiplied by the record weight there, at most
\(O_Y(R_d)\). This proves tightness by taking \(Y\) large after
fixing an error tolerance. Equation (5) follows.

Finally the [reset budget to the minimum](COLLATZ_TERMINAL_BUDGET.md)
is of order \(d(\log d)^2\) with probability tending to one.
Combine this with (5), \(R_d\ge1\) and tightness. Conditioning on
a set of uniformly positive probability preserves vanishing errors
and tightness, giving the assertion for arrivals at 1. We do not
assume the maximum and eventual convergence are independent.

## The effect of powers of five

**Proposition (subsequence laws).** Along any subsequence with
\(\{d\log_5 2\}\to\theta\), let \(U\) be uniform on \([1,2]\)
independent of an infinite fair parity sequence. Write
\(M=\sup_{i\ge0}3^{k_i}2^{-i}\) on this sequence, and set
\[
 R(\theta)=5^{\lfloor\theta+\log_5(UM)\rfloor-
                    \lfloor\theta+\log_5 U\rfloor}.
\]
The continuous cost divided by \(d\) at \(b^\beta\) converges
in distribution to \((1-\beta)R(\theta)/\delta_*\) under (2).
At the actual minimum its limit is \(R(\theta)/\delta_*\)
under the inputs of (5). In each case there is no single limit
law across all octaves.

Indeed for fixed \(J\), \(b/X\) and its first \(J\) parity bits
converge jointly to the product law, because each fixed word
is a single residue modulo \(2^J\). On those dates \(x_i/b-G_i\)
tends uniformly to zero. The floor discontinuities have measure
zero by the independent continuous \(U\). Truncation at \(J\)
changes the limiting peak with probability at most
\(\sum_{i>J}\chi^i\), and the preceding early-record argument
gives vanishing error as \(J\to\infty\) for the actual paths.
Use (5) for the minimum. For \(b^\beta\) the same early-record
argument up to its hit uses (3) alone, including exactness with
probability tending to one.

The phases 0 and \(\log_5(5/2)\) are both subsequential by
irrationality. At these phases the probability of weight 1 is
respectively \(\Pr(UM<5)\) and \(\Pr(UM<2)\), ignoring null
endpoints. They differ strictly. The first two bits odd then even
give gains \(3/2,3/4\). With conditional probability at least
\(1/2\) no later gain exceeds \(3/2\), by the maximal inequality.
This gives positive mass at \(M=3/2\), and \(U>4/3\) then
separates the tests.

## A deterministic obstruction to exactness

**Corollary (exactness at 1).** Under the smooth passage and
prescribed-prefix inputs, the fraction of all starts in the
octave that both reach 1 and have \(C_*=W\) there tends to one
if and only if every integer \(z>1\) prime to three satisfies
\[
              \tau_1(z)\le \lfloor1/e(z)\rfloor,              \tag{6}
\]
where \(\tau_1\) is shortcut time to 1, infinite for nonarrival.

If a fixed unit \(z\) violates (6), the prescribed-prefix theorem
gives a fraction \(\gg 1/z\) of starts reaching it from above.
They either never reach 1 or violate (1) at \(z\), since the
remaining sum of relative weights is at least \(\tau_1(z)\).
Conversely (6) forces convergence also for multiples of three,
since after initial halvings the first odd step produces a unit.
Fix \(Y\) and work on the good event of (4). The suffix argument
in (5) gives exact backward increments above \(Z(Y)\) without
using (2). From first reaching \([1,Z(Y)]\) there are finitely
many paths to 1 and no further record increases for sufficiently
large \(b\). Except on \(O_Y(d+1)\) starts in the octave, this
first small state is a unit. Otherwise only initial halvings
have occurred and \(b=2^j z\) for \(z\le Z(Y)\). From a unit
all later states remain units. The suffix therefore has every
relative weight equal to 1, and (6) is exactly the required
test (1) there. Unroll the exact earlier increments and let
\(Y\) grow. This proves the equivalence. Condition (6) imposes
a linear deadline in addition to convergence. It is not proved.

## Reproduction and limits

Run `python3 research/arithmetic/verify_collatz_record_comparison.py`
from the repository root with assertions on. On Python 3.12.3
the checks give the following results.

* For starts 2 through 4096 the lower bound holds at first descent
  and at 1, with respectively 19 and 483 strict inequalities.
* With one `Random(404)` stream, take 2000 successive
  `randrange(1 << d, 2 << d)` draws at each
  \(d=16,24,32,48,64,96\) in order. At the first state at most
  \(\lfloor\sqrt b\rfloor\), 11998 of 12000 continuous bills equal
  their weight sums. The two exceptions are below. Both the
  reverse recurrence and a forward test with \(C_*\) and \(C_*-1\)
  check the boundary.
* The longer gain coupling in the [reset proof](COLLATZ_POOLED_BUDGET.md)
  passes for all 520192 starts with \(12\le d\le18\) and 3000
  further seeded draws. The comparisons use integer arithmetic
  at every date through \(d-\lceil2\log d\rceil\).

| Start | Last state | Steps | \(W\) | \(C_*\) | \(Q\) |
|---:|---:|---:|---:|---:|---:|
| 91463 | 244 | 194 | 406154 | 406156 | 968818 |
| 113383 | 289 | 137 | 1099441 | 1099449 | 677632 |

These tests concern the arithmetic. They do not establish the
asymptotics or certify the external passage and inverse-count
theorems. Neither budget comparison gives an initial allocation
guaranteeing convergence on every start.
