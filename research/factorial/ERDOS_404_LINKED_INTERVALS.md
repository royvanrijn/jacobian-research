# Incoming frequencies for linked factorial intervals

The [absolute phase obstruction](ERDOS_404_RECIPROCAL_DEFICIT.md#the-arithmetic-test-has-to-link-different-intervals)
needs a single fine frequency on the first half of a prescribed
window. We count the incoming frequency states that can pass
**consecutive** tests, even after allowing arbitrary changes of
the higher frequency digits. We also give simultaneous lower bounds.
All probabilities in the counts vary the numerator at one fixed
boundary. There is no averaging over boundaries.

* At every boundary the fraction passing a run of \(m\) sites in
  the range below, even allowing a vanishing fraction of failed
  tests, is \(W^{-(5/16+o(1))m}\) on every specified low prefix,
  outside one possible cluster of run starts. The range goes up to
  order \(\sqrt{W/\log W}\). At a missed target, the spectrum of
  one set of actual legal witnesses must concentrate on sets this
  sparse at almost all the indicated cuts, with a stronger exponent
  from the absolute phase bound.
* If the boundary is divisible by the full modulus, the range
  extends to order \(W/\log W\). At the midpoint at most
  \(p^{(11/16+o(1))u}\) of the \(p^u\) possible incoming states
  can extend to a common frequency with at most \(W^{0.70}\)
  failed tests anywhere in the first half. The absolute phase
  hypothesis reduces \(11/16\) to \(0.63\).
* At those same boundaries **one primitive frequency** can pass
  \(\gg_p W^{3/4}/\log W\) spread-out tests. For every boundary
  the corresponding lower bound is \(\gg_p W^{1/2}/\log W\).
  The passing tests can be prescribed subject to spacing and the
  possible cluster described below.

These statements do not prove that the exceptional states are
absent. In particular the lower bounds do not give a frequency
passing *almost all* tests.

## State at a cut

Use \(p=257\) and the [polynomial schedule](ERDOS_404_RECIPROCAL_DEFICIT.md#a-legal-allocation-chosen-at-the-prescribed-boundary)
with \(R\le r<R^3,\ s=R-1,\ W=p^a,\ a=\lceil9\log_p R\rceil\).
Write \(A=N-W,\ J(i)=v_p(i!),\ D=J(W-1),\ Q=p^{D+r}\)
for any positive \(N\) divisible by \(p^r\). Throughout, \(W\)
is sufficiently large. A fine frequency is
\(b=p^{r-t}z\), with \(s<t\le r\) and \(z\) a unit modulo
\(p^{D+t}\). For \(A\le n<N\) put \(w_n=n!/A!\). Write
\[
 u(n)=t+J(N-1-n),\qquad
 x_n=\frac{z w_n}{p^{D+t}}\pmod1.
\]
We have \(v_p(N-d)=v_p(d)\) for \(0<d\le W\), since \(a<r\).
Consequently \(x_n\) has exact denominator \(p^{u(n)}\),
and the state \(z\bmod p^{u(n)}\) determines the whole suffix
from \(n\). This differs from a local unit numerator by a fixed
unit. We read from right to left, increasing the precision.
The exact recurrence is \(x_{n+1}=(n+1)x_n\bmod1\).

Write
\[
 L=\lfloor W^{1/4}\rfloor,\quad H=\lfloor W^{1/16}\rfloor,\quad
 C=A+L\lfloor W/(2L)\rfloor .
\]
Partition \([A,C)\) into the original tests of \(L\) sites.
By [the signed coefficient test (9)](ERDOS_404_RECIPROCAL_DEFICIT.md#the-arithmetic-test-has-to-link-different-intervals),
a test passes exactly when \(\sum\|x_n\|\le1/(8H)\) on it.
The norm is circular distance to zero in turns.

Consider a run \([n,n+m)\subseteq[A,C)\) of whole tests, with
\(m=kL\), and define
\[
 u=u(n),\qquad d=u(n)-u(n+m)=J(n+m)-J(n).
\]
Here \(d=O_p(m+a)=O_p(m)\), by counting multiples of each power
up to \(p^a\). Choose \(d<g<u\) and prescribe **any** unit
\(z\bmod p^{u-g}\). A uniform extension through \(u\) digits
gives
\[
 (x_{n+i})_{0\le i<m}
   =\left(c_i+\frac{vF_i(N)}{p^g}\right)_{0\le i<m}\pmod1,\qquad
 F_i(X)=\prod_{j=1}^i(X-(N-n-j)),                                \tag{1}
\]
where \(v\) runs uniformly modulo \(p^g\). Indeed the unit
part of \(w_n\) permutes the lift parameter. The integers
\(N-n-j\) in the polynomials are fixed offsets. The shift
\(c_i\) is fixed by the choice of a representative of the low
prefix. No Taylor terms have been discarded.

## A short relation test uniform in the start

Allow any integer height \(W^{1/4}\le K\le W^{1/2}\).
Say that a run is regular at \(g,K\) if
\[
 \sum_{i<m}h_i F_i(N)\not\equiv0\pmod{p^g}
 \quad\text{for all nonzero integer vectors with }|h_i|\le K .
                                                                    \tag{2}
\]
Use the two digit budgets
\[
 g_0(m)=\lceil(m+2)\log_p W\rceil,\qquad
 g_1(m)=\lceil 4m^2\log_p W\rceil .
\]

**Lemma (Separated starts cannot both have short relations).**
For one fixed \(m,N\), all the starts failing (2) at
\(g\ge g_1(m)\) lie in an interval of length \(m+2K+4\).
If \(p^{g_0(m)}\mid N\), all starts are regular already at
\(g\ge g_0(m)\).

**Proof.** This uses the [factorial resultant method](ERDOS_404_RESULTANT_BRIDGE.md)
with bounded integer coefficients. A relation gives a nonzero
integer polynomial \(P=\sum h_iF_i\) by triangularity. At
precision \(g_1(m)\) it cannot be constant. Each complex root
is within \(K+2\) of an offset \(N-n-j\). Otherwise the last
nonzero term dominates the others by the geometric series with
ratio \(1/(K+2)\), since its leading multiplier has magnitude
at least one. Two starts farther apart than the stated length
therefore give polynomials \(P_1,P_2\) with no common root.
Their nonzero resultant is divisible by \(p^{g_1(m)}\), by the
integer resultant identity evaluated at \(N\). But at every root
\(\xi\) of \(P_1\) we have \(|P_2(\xi)|\le mK(3W)^m\).
Thus the absolute resultant is bounded by
\(K^m(mK(3W)^m)^m<p^{g_1(m)}\), a contradiction.

For the other assertion reduce modulo \(p^{g_0(m)}\) at zero.
All factors have absolute value between \(W/2\) and \(W\).
Again the last term dominates, and the absolute value of the
sum is at most \(mK W^{m-1}<p^{g_0(m)}\).
\(\square\)

## How many incoming states can work

The applicable integration fact is the shifted lattice identity
in [Hickernell and Dick, Lemma 6, (20)](https://www.math.ualberta.ca/ijnam/Volume-5-2008/No-2-08/2008-02-01.pdf#page=10).
It needs avoidance of the nonzero dual frequencies in the polynomial
being integrated. We proved this for a box in (2). In the present
case the identity follows immediately by summing
\(\exp(2\pi i v\sum_i h_iF_i(N)/p^g)\) over \(v\) in (1).
Thus every trigonometric polynomial of coordinate degrees at most
\(K\) has exactly its torus integral under (1), for any fixed shift.

**Theorem (Pass counts at a prescribed frequency prefix).**
Let \(B=32HL,\ l=2\lceil10\log W\rceil,\ K=lB\). Assume (2)
and \(d<g<u\). Among the \(p^{g-d}\) incoming states modulo
\(p^{u-d}\) above the prescribed prefix, count those admitting
*some* extension modulo \(p^u\) with at most \(j\) failed tests
in the run. Their fraction \(P_j\) satisfies
\[
 \frac{1}{2(Bl)^m}\le P_0\le P_j
       \le p^d\,2^k\left(\frac{C_1}{B}\right)^{m-jL}
                           \qquad(0\le j\le k),                 \tag{3}
\]
for an absolute constant \(C_1\). The bounds also hold for the
fraction of full extensions passing, with \(p^d\) omitted.
In particular when \(j/k=o(1)\) the two fractions are both
\[
                      W^{-(5/16+o(1))m}.                       \tag{4}
\]
This includes \(j=0\) for any \(k\). The statements are uniform
in the shift and in \(t\).

**Proof.** Write
\[
 f(y)=\left|B^{-1}\sum_{h=0}^{B-1}e^{2\pi i h y}\right|^2 .
\]
This is at most one, with integral \(1/B\), and at most
\(1/(4B^2\|y\|^2)\) away from zero. For
\(a_l=\int f^l\) we have \(a_l\ge1/(Bl)\) by the collision
probability of a sum of \(l\) independent uniform digits in
\([0,B-1]\), which has at most \(Bl\) values.
Tilt the uniform probability in (1) by
\(\prod_{i<m} f(x_{n+i})^l/a_l\), with the division inside the
product. Its total is one by the integration identity.
The tilted probability of \(\|x_{n+i}\|>2/B\) is at most
\(16^{-l/2}/a_l\) by replacing \(f^l\) at this one position
by \(16^{-l/2} f^{l/2}\) on the event, then integrating the
upper bound over all positions. The sum of these bounds is
less than \(1/2\). On the complementary event every test
passes, since \(2L/B<1/(8H)\). The tilt is at most \((Bl)^m\),
giving the lower estimate.

For the upper bound cover a passing test by grid boxes with
centers \(j_i/B\) and radii \(1/(2B)\). Using centered integer
representatives for the centers, rounding gives
\(\sum |j_i|\le B/(8H)+L/2\le5L\), so there are at most
\(2^L{6L\choose L}\) boxes. Inside a box,
\(f(x_{n+i}-j_i/B)\ge4/\pi^2\) on each constrained coordinate
by the sine formula. The product integral on \(m-jL\)
constrained sites therefore bounds the probability of one box
there by \((\pi^2/(4B))^{m-jL}\). Choose which \(j\) tests to
ignore, in at most \(2^k\) ways. This proves the full-extension
upper bound. Every incoming state has exactly \(p^d\) lifts, so
the incoming fraction is between the full fraction and \(p^d\)
times that fraction. Finally \(\log B=(5/16+o(1))\log W\),
\(\log l=o(\log W)\) and \(d=O_p(m)\), giving (4).
\(\square\)

We also need a version for the absolute distance on a whole run.
If \(1\ll V\), \(V\le W^{0.4}\) and (2) holds with
\(K=\lceil V\rceil\) or larger, the incoming fraction admitting
\(\sum_{i<m}\|x_{n+i}\|\le m/V\) is at most
\[
                         p^d(C_2/V)^m .                         \tag{5}
\]
Indeed use the upper bound proof with grid size \(\lceil V\rceil\)
in all coordinates. The sum of absolute center indices is at most
\(3m\), giving at most \(2^m{4m\choose m}\) boxes.

## Consecutive tests at every prescribed boundary

**Corollary (A restriction at most cuts for one physical law).**
Take \(m\) to be the largest multiple of \(L\) at most
\(\sqrt{W/(100p\log_p W)}\). Use consecutive disjoint runs of
\(m\) sites from \(A\), dropping a remainder. Take \(g=g_1(m)\).
For every \(N\) as above, all but \(O(1)\) runs satisfy (3),
with all unit prefixes allowed.

If a fine \(b\) has at most \(W^{0.70}\) failed tests, on
\(1-o(1)\) of the runs its incoming state belongs to a set of
conditional fraction \(W^{-(5/16+o(1))m}\) on **every** low
prefix. Here the set is specified independently of \(b\) at
each \(t\), by allowing a fraction \(W^{-0.02}\) of failures
on the run.

Under the [missed-target hypotheses](ERDOS_404_RECIPROCAL_DEFICIT.md#moving-from-free-sites-to-all-sites),
one fixed legal intermediate law has spectral probability at
least \(1/2-o(1)\) on the following event at each of \(1-o(1)\)
of these runs. Its incoming state admits an extension with total
absolute distance at most \(mW^{-0.37+o(1)}\) there. For each
\(t\) and each low prefix separately, the event has incoming
fraction at most
\[
                        W^{-(0.37-o(1))m}.                       \tag{6}
\]
The event is on pairs of order and incoming state. The spectral
mass statement is for their joint law, without conditioning
that law to assign positive mass to any particular prefix.

**Proof.** Throughout this half, \(u(n)\ge W/(3p)\), while
\(g\le W/(25p)+1\) and \(d=O_p(m)\). Take height
\(K=\lfloor W^{0.4}\rfloor\), larger than \(lB\) for large \(W\)
and \(o(m)\). By the lemma, the excluded cluster meets \(O(1)\)
run starts. The failure fraction in all tests is \(O(W^{-0.05})\)
under the first hypothesis, so only \(O(W^{-0.03})\) of the
runs can exceed the allowed fraction. Apply (4).

For the last assertion, by the absolute phase theorem at least
half the spectral probability of the same legal intermediate
law satisfies \(\sum\|x_i\|\le W^{0.63+\epsilon_W}\) over the
whole window, for a uniform \(\epsilon_W\ge0\) tending to zero.
Use \(V=W^{0.37-\epsilon_W}/\log W\). For each such character
only \(O(1/\log W)\) of the runs have sum above \(m/V\).
Averaging over the spectrum, on all but
\(O(1/\sqrt{\log W})\) of the runs the lost probability from
this half is \(O(1/\sqrt{\log W})\). Use (5) for (6).
\(\square\)

## A bound on the actual midpoint state when the boundary is highly divisible

**Theorem (Removing incoming states with failed tests allowed).**
Suppose \(Q\mid N\). For any fixed \(s<t\le r\), write \(u_*=u(C)\).
Among unit states modulo \(p^{u_*}\), at most
\[
                  p^{(11/16+o(1))u_*}                            \tag{7}
\]
have any extension with at most \(W^{0.70}\) failed tests in
\([A,C)\). The same upper bound holds on the number of such
full numerators modulo \(p^{D+t}\). For the stronger requirement
\(\sum_{A\le n<C}\|x_n\|\le W^{0.63+o(1)}\), both counts are
at most \(p^{(0.63+o(1))u_*}\).

**Proof.** Use the run ending at \(C\) of length
\[
       m=L\left\lfloor
       \frac{(1-1/\log W)u_*}{L\log_p W}\right\rfloor .
\]
Then \(u_*=\Theta_p(W)\), \(m\sim u_*/\log_p W\) and
\(g_0(m)<u_*\). We may take \(g=g_0(m)\) since \(Q\mid N\).
We have \(W^{0.70}=o(m/L)\), so (4) applies even if *all*
the failures concentrate in this run. Summing over the disjoint
low prefixes and using \(m\log_p W\sim u_*\) proves (7).
For the absolute distance condition use (5) with \(V=m\)
divided by the allowed sum, hence \(V=W^{0.37+o(1)}\).

Here are details on extending a fixed midpoint state. They also
apply to any of the prescribed boundaries. In tests declared
failed transmit all new numerator digits. In a passing test
transmit only those at its leftmost \(O_p(a)\) sites. Everywhere
else there is at most one continuation to the left through that
test, in the sense that any two passing paths agreeing on the
right agree until they reach this left margin.

Indeed a first difference in reading backwards must occur at a
layer end \(Y\) of depth \(j>0\), since unit steps are invertible.
Use the [unique prediction proposition](ERDOS_404_COMMON_BOUNDARY_PREDICTIONS.md#a-deterministic-prediction-at-any-interior-jump)
on the \(L_j=p^{1+\lceil\log_p j\rceil}\le p^2 a\) sites
immediately before \(Y\). If the interval fits in the test, both
paths would be descendants of the same incoming state with the
same boundary, and each would have squared error at most
\[
            (8H)^{-2}<1/(36p^{13}j^3)
\]
for large \(W\), since \(j\le a=O_p(\log W)\). This contradicts
uniqueness. The local numerators at a cut differ from our states
only by a fixed unit. The proposition applies since \(t>s\ge a\)
and these are interior ends. If the interval does not fit, we
are already in the transmitted margin. Each test costs
\(O_p(L+a)\) digits if failed and \(O_p(a)\) otherwise.
Even transmitting a bit for every test flag, the price is
\[
          O_p\big(W^{0.70}(L+a)+aW/L\big)=o(W)
\]
digits. For the absolute distance hypothesis the number of
failed tests is at most \(8H W^{0.63+o(1)}<W^{0.70}\).
The upward counts therefore differ from the midpoint upper
bounds by at most \(p^{o(u_*)}\). \(\square\)

## A simultaneous obstruction to testing only separated intervals

**Proposition (One frequency passing prescribed separated runs).**
Use runs of length \(m\) as in (3), all regular with the same
\(g\). Suppose the bands of frequency digits
\[
                    [u(n)-g,u(n))
\]
are disjoint, with \(u(n)>g>d\) at every chosen start \(n\).
Fix all numerator digits outside those bands arbitrarily, subject
to the unit condition. Among choices of the remaining digits the
fraction passing every test in the chosen runs is
\[
                        W^{-(5/16+o(1))m h}                      \tag{8}
\]
for \(h\ge1\) chosen runs. In particular there is always a common
numerator, even for prescribed untested digits. This is a count
on frequency space and makes no demand on physical masks.

**Proof.** Expose the disjoint bands from least to most significant,
equivalently from right to left in the factorial window.
Each success condition depends only on the current and lower
digits, by (1). Condition on any earlier choices, including the
prescribed digits. The full-extension bounds in (3) apply with
\(j=0\), uniformly in the resulting prefix. Multiply the bounds,
without assuming independence of the success events.
\(\square\)

For \(m=L\) and \(g=g_1(L)\), spacing the starts by at least
\(p(g+1)\) sites suffices since the change in \(u\) counts at
least the intervening multiples of \(p\). Use the nearest larger
multiple of \(L\) for the spacing. Omit the single possible
cluster of width \(L+2lB+4=o(g)\). This gives
\(\gg_p W^{1/2}/\log W\) passing tests at **every** boundary,
taking \(t=r\) for a primitive character.
When \(p^{g_0(L)}\mid N\), take \(g=g_0(L)\) with no cluster.
This yields \(\gg_p W^{3/4}/\log W\) simultaneous passes,
more than \(W^{0.70}\) for sufficiently large \(W\).
There are \(\asymp W^{3/4}\) tests in total, so there is still
room for more than \(W^{0.70}\) failures.

## What remains for the linked estimate

In the long consecutive runs, the digit bands just used overlap.
The conditional counts in (3) allow all choices of the upper
digits of the incoming state. A successful continuation from the
right can have already fixed those digits. Multiplying the counts
in (6) or using them for the actual spectral probability without
a further argument would be unjustified.

One concrete contradiction to seek at a missing target is to
bound that spectral probability below \(1/2-c\), for some fixed
\(c>0\), on a positive proportion of the runs in (6). The bound
would have to apply to the intermediate witness sets supplied by
the reciprocal deficit argument. Even the much stronger spacing of
states in (7) permits individual exceptional paths. The asserted
lower bound on failed tests for **every** common frequency is
open, as is \(f(1,257)=\infty\). Any asymptotic exclusion would
also need a finite bridge from the [base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md).
