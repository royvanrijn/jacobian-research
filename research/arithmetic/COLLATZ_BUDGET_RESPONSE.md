# Changing one multiplier in an integer Collatz budget

A finite experiment and a limiting frequency can respond differently
to the same change. Here we alter one multiplication on a fixed
orbit, by an amount tending to zero. Every fixed budget eventually
gives its old answer. Yet the fraction of old marks lost in a growing
window distinguishes arrival, escape and entry into another cycle.
On escape, moving the change along the path recovers the actual
step multipliers. Their successive contributions add up to a
quantity measured by the opposite rounding direction.

There is a second connection with rounding. For dyadic multipliers,
the frequency distribution of the number of surviving units in an
interval is **exactly** a stochastic rounding law. The randomness
comes entirely from the position of the interval. We give an
arithmetic obstruction to applying that law directly at the
original rational multipliers. The one-step perturbation theorem
does not require any stochastic model.

## Setup

Use \(x_i=T^i x\) for the shortcut map (even \(n/2\), odd
\((3n+1)/2\)), stopping on first reaching 1 at \(\tau\). Use
the [record-free budget](COLLATZ_BUDGET_WORD.md). With
\(F(b)=(b^3-31^3)/b^4\), the multipliers are
\[
 q_i=1-e_i=\frac{3^{x_i\bmod 2}F(30x_{i+1}+1)}{2F(30x_i+1)}.
\]
Write \(I_0(K)=J_0(K)=K\) and
\[
 I_{i+1}(K)=\lfloor q_i I_i(K)\rfloor,\qquad
 J_{i+1}(K)=\lceil q_i J_i(K)\rceil .
\]
An initial budget \(K\) is marked when the lower rule pays for
one more step than \(K-1\). This means a positive balance before
each paid step. Stop on arrival even if some units remain.
At any date \(j\) let \(S_j\) be the set of marks for the suffix
beginning there. When the path ends put all later sets empty.

We recall the facts used below. On a nonarrival,
\[
 S_j=\{1\}\ \cup\ \{\lceil s/q_j\rceil:s\in S_{j+1}\}.         \tag{1}
\]
Indeed a backward requirement of \(s\) units costs
\(\lceil s/q_j\rceil\). These maps are strictly increasing
and the union is disjoint. The same relation holds on positive
multipliers of a finite path, whose last input 2 has mark set
\(\{1\}\). The [budget word theorems](COLLATZ_BUDGET_WORD.md)
give the following.

* On an escape each \(S_j\) is approximable by periodic sets in
  upper density of the symmetric difference, and has natural density
  \(\rho_j=\prod_{i\ge j} q_i\in(0,1)\).
* On a path entering a different cycle of length \(p\) and odd
  count \(k\), the increasing marks of each suffix satisfy
  \(c_t\asymp_j (2^p/3^k)^{t/p}\), with \(2^p/3^k>1\).
* On distinct input segments with positive multipliers,
  \(\sum_i 1/x_i\) is bounded by an absolute constant by orbit
  packing, and products of the multipliers are bounded away from
  zero. Also \(1/(31x_i)\le e_i\le3/x_i\), and \(0<e_i<1/2\)
  for \(x_i>2\), by the [balance formulas](COLLATZ_BALANCE.md).

## One change and two limits

For fixed \(j\) change only \(q_j\) to \(q_j+\epsilon\), where
\(0<\epsilon<1-q_j\). Make no change at or after the final
halving. All states, stopping rules and other multipliers stay
fixed, even on a later visit to the same state. Write
\(S^{(j,\epsilon)}_0\) for the resulting mark set. Measure
\[
 L_j(N,\epsilon)=
 \frac{\#((S_0\setminus S^{(j,\epsilon)}_0)\cap[1,N])}
      {\#(S_0\cap[1,N])},
\]
taking zero for an empty denominator. A mark replaced at the same
integer by a different step is still present. The sign of the change
is chosen so that a ceiling at an integer is stable.

**Theorem (one-step response).** For every positive integer \(x\)
and fixed \(j\), each fixed finite word of initial bits is unchanged
for all sufficiently small \(\epsilon>0\). For any
\(\epsilon_N\to0^+\) with \(N\epsilon_N\to\infty\) and
\(\log(1/\epsilon_N)/\log N\to\beta\), the limiting lost fraction is
\[
 \lim_{N\to\infty}L_j(N,\epsilon_N)=
 \begin{cases}
 0&\text{arrival at 1},\\
 1-\rho_j&\text{escape},\\
 1-\beta&\text{entry into a cycle avoiding 1}.
 \end{cases}                                                  \tag{2}
\]
The escape conclusion does not need the logarithmic limit.
If \(N\epsilon_N\to0\), there is eventually no loss in any case.

In particular, choose \(\epsilon_N=1/\log(N+2)\), ignoring
finitely many initial windows. Then (2) gives respectively zero,
a number strictly between zero and one, and one. For comparison,
a power change \(N^{-\beta}\) with \(0<\beta<1\) scans a whole
interval of responses in the cyclic case.

### A dilation fact

Let \(S\) be a set of positive integers approximable by periodic
sets as above, of density \(d\), and put
\[
       D_q S=\{\lceil s/q\rceil:s\in S\},\qquad 0<q<1 .
\]
For rational \(q\), as \(X\to\infty,\ \epsilon\to0^+\) with
\(X\epsilon\to\infty\),
\[
 \frac1X\#(D_q S\cap D_{q+\epsilon}S\cap[1,X])
                      \longrightarrow (qd)^2 .              \tag{3}
\]
The moduli in this statement approach one another. Fixed rational
Beatty intersections, for comparison, are studied in
[Simpson, Intersecting Rational Beatty Sequences, §§1–2](https://www2.math.ethz.ch/EMIS/journals/INTEGERS/papers/n50/n50.pdf).

First take \(S\) periodic modulo \(m\), with residue set \(R\).
Write \(q=a/b\) in lowest terms. Membership of \(n\ge1\) in
\(D_q S\) means that \(qn\bmod m\) lies in
\[
                 \bigcup_{r\in R}[r,r+q)\pmod m.
\]
This follows from \(q(n-1)<s\le qn\). The test is periodic
modulo \(bm\) and has density \(qd\), also seen by counting
\(s\le qX\). On each fixed class modulo \(bm\), the test for
\(q+\epsilon\) moves around the same circle in steps of
\(bm\epsilon\), with interval widths \(q+\epsilon\).
Its frequency tends to \(qd\) on **every** class. Indeed each
complete turn has a bounded counting error per interval relative
to length divided by step size. The relative total error is
\(O_{q,m}(\epsilon+1/(X\epsilon))\) including incomplete turns.
This proves (3) for periodic sets. For general \(S\) the cost of
replacing it by a periodic approximation \(R'\) in either test
is bounded in count by \(\#((S\triangle R')\cap[1,X])\),
uniformly in both factors below one. Pass to the approximation
limit. This proves (3) without independence assumptions.

### Proof of the response theorem

For \(q=a/b\), the moving endpoints of \((q(n-1),qn]\)
do not change which integers belong to the interval if
\(X\epsilon<1/b\) and \(1\le n\le X\). At an integral endpoint
the open left and closed right conventions give the same conclusion
for a small rightward motion. This proves the claimed stability,
and settles finite paths since their number of marks is fixed and
each individual cost is eventually unchanged.

For a nonarrival reduce to the changed date. The first \(j\)
marks at the original start are identical. The others arise by
applying the same increasing injection
\(G_j=f_0\circ\cdots\circ f_{j-1}\), \(f_i(s)=\lceil s/q_i\rceil\),
to the two suffix sets. Consequently intersections and differences
are preserved and the cutoff becomes
\(X=I_j(N)=(\prod_{i<j}q_i)N+O_j(1)\). This follows by successively
reversing \(f_i(s)\le v\). The initial finite marks are negligible.
On escape apply (3) to \(S_{j+1}\). The old density at date \(j\)
is \(q_j\rho_{j+1}=\rho_j\), and the intersection density tends
to \(\rho_j^2\). This gives (2).

In the cyclic case put \(\lambda=2^p/3^k\). The marks \(s_t\)
of \(S_{j+1}\) satisfy \(s_{t+p}=\lambda s_t+O_j(1)\)
by the lap recurrence in the budget word theorem. Thus in each
residue class \(l\) modulo \(p\),
\[
                s_{mp+l}=b_l\lambda^m+O_j(1),\qquad b_l>0 .
\]
Divide by \(\lambda^m\) and sum the geometric tail of the errors.
Positivity follows from the exponential lower bound. Among pairs
of comparable marks, say with ratio between \(1/2\) and 2, the
two exponents \(m\) differ by a bounded amount. The possible
ratios of the leading terms therefore form a finite set. Every
sufficiently large pair with ratio sufficiently close to one
has **equal leading terms** and hence bounded additive difference.
No separation of individual adjacent marks is assumed.

An intersection at \(n\) requires \(s=qn+O(1)\) and
\(s'=(q+\epsilon)n+O(1)\) from this same list. For all small
\(\epsilon\) and large \(n\) the bounded-difference conclusion
forces \(n\ll_j1/\epsilon\). Conversely every old mark up to
\(1/(2b\epsilon)\) stays by the endpoint argument. Since the old
count through \(X\) is \(p\log X/\log\lambda+O_j(1)\), the
intersection count is \(p\log(1/\epsilon)/\log\lambda+O_j(1)\)
when \(X\epsilon\to\infty\). This finishes the proof.

## A conservation law and its inverse

**Corollary (response profile).** Let \(s_j\) be the response in
(2) at the logarithmic perturbation. On escape it decreases to
zero, with
\[
  1-s_j=q_j(1-s_{j+1}),\qquad
  s_j-s_{j+1}=e_j(1-s_{j+1}),\qquad
  s_0=\sum_{j\ge0}e_j(1-s_{j+1}).                            \tag{4}
\]
The entire profile uniquely determines the escaping start. For
\(0<\sigma<1\) it also satisfies
\[
 \sum_{j\ge0}(s_j-s_{j+1})^\sigma
       \asymp_\sigma
 \sum_{K\ge1}\frac{J_\infty(K)-(1-s_0)K}{K^{1+\sigma}}.        \tag{5}
\]
Here \(J_\infty\) is the permanently remaining upper budget.

The products giving \(\rho_j\) tend to one by summability of
the losses. Equation (4) follows by factoring off one term.
Since \(1-s_{j+1}\) is uniformly bounded below, the left side
of (5) is comparable to \(\sum_j x_j^{-\sigma}\). Now use
[reflection and occupation, (9)](COLLATZ_BUDGET_WORD.md).
Thus perturbations of the lower rule and remainders of the
unchanged upper rule measure the same summability threshold.

For uniqueness, (4) determines every \(e_i\). From the exact
[balance update](COLLATZ_BALANCE.md), as \(n\to\infty\),
\[
  1/e(n)=\begin{cases}
           30n+2+O(1/n)& n\ {\rm even},\\
           (90n+32)/29+O(1/n)& n\ {\rm odd}.
         \end{cases}
\]
Indeed the respective losses differ from \(1/(30n+2)\) and
\(29/(90n+32)\) by \(O(n^{-3})\). For the four successive
parity pairs \(00,01,10,11\), the ratios \(e_{i+1}/e_i\) are
asymptotic respectively to \(2,58/3,2/29,2/3\).
These constants separate the parities at every sufficiently
late date. Rounding the appropriate inverted affine formula
then gives the exact state there. Two escaping paths with the
same profile must therefore agree eventually. For the backward
step the possible distinct predecessors of \(y\) are \(2y\)
and \((2y-1)/3\), the latter odd. When both exceed 1, \(y\ge5\).
Their losses differ since
\[
  e(2y)\le1/(60y+2)+9/(8y^3)<3/(16y)
                <e((2y-1)/3),
\]
using the odd bound \(e(n)>1/(8n)\). This proves uniqueness all
the way back. It is not a finite algorithm for deciding escape.

## Where the discarded units go

Fix \(r\) edges with positive multipliers. In this section one
can also use other rational contractions \(q_i=a_i/b_i\in(0,1)\)
in lowest terms. Put \(Q_i=\prod_{l<i}q_l\). Define the integer
displacement
\[
             Y_i(k,H)=I_i(k+H)-I_i(k),\qquad H\ge1 .
\]
This counts jumps of the floor composition in a window, equivalently
the elements of the [periodic set of requirements](COLLATZ_BUDGET_WORD.md)
\(M_i\) in \((k,k+H]\). It is a finite-depth object, distinct
from counting the initial marks in that window.

**Theorem (integer displacement).** Over integer translations \(k\)
the exact minimum, mean and maximum of \(Y_r\) are
\[
                    I_r(H),\qquad Q_r H,\qquad J_r(H).        \tag{6}
\]
The mean uses one full period. For \(D=\prod_{i<r}b_i\) there is
also the pointwise conservation
\[
                  I_r(D-H)+J_r(H)=D Q_r                      \tag{7}
\]
for \(0\le H\le D\). At every date, the fraction of a unit
discarded from the first budget equals the fraction added to
the second by rounding up.

Suppose further that
\[
             \gcd(b_i,\prod_{l<i}a_l)=1\quad(0\le i<r).       \tag{8}
\]
For uniform \(k\bmod D\), the entire displacement path has the
law of the following process with fresh independent uniform
\(U_i\in[0,1)\):
\[
        Z_0=H,\qquad Z_{i+1}=\lfloor q_i Z_i+U_i\rfloor .      \tag{9}
\]
One common sequence of \(U_i\) works jointly for all lengths \(H\).
In particular (8) holds whenever all denominators are powers
of the same prime. This is independence obtained from the input
digits. The Collatz steps have no probability law imposed on them.

For the proof extend the floors to all integer inputs.
Translation by \(D\) shifts \(I_i\) by the integer \(DQ_i\)
for every \(i\le r\). Also \(I_i(-H)=-J_i(H)\), giving (7)
at all dates. At the next step the two real outputs sum to
\(DQ_{i+1}\), proving the claim about fractions. Each difference
of two floors is either the floor or the ceiling of the difference
of the arguments. Induction bounds \(Y_i\) between the two
extremes in (6), attained at \(k=0,-H\), respectively.
Summation over \(k\bmod D\) gives the mean by translation.

The actual phase in the difference update is
\(\{q_i I_i(k)\}\). Write \(D_i=\prod_{l<i}b_l\).
Condition on \(k\bmod D_i\). All earlier phases are fixed.
The next digit, the coefficient of \(D_i\) modulo \(b_i\),
is uniform. Increasing it by one changes \(I_i(k)\) by
\(\prod_{l<i}a_l\). Condition (8) therefore makes the new
phase uniform on \(\{0,1/b_i,\ldots,(b_i-1)/b_i\}\), independently
of the preceding phases. Replacing the grid phase by a continuous
uniform variable in the same grid cell changes none of the
integer outputs. This proves (9).

## A variance identity for the two roundings

For arbitrary contractions consider (9) in its own right.
It has mean \(HQ_r\) at time \(r\). It has support exactly the
integers in \([I_r(H),J_r(H)]\), since both adjacent roundings
of each nonintegral output have positive probability, and
images of consecutive inputs leave no gap. Set \(V_r(H)=
\operatorname{Var}Z_r\). Under (8) this is the actual spatial
variance in (6). Without (8) it is a separate quantity.

**Theorem (variance and heights).** For \(1/2\le q_i<1\),
\[
 V_r(H)\le2\min\{HQ_r-I_r(H),\,J_r(H)-HQ_r\}.                 \tag{10}
\]
On every distinct Collatz segment with positive multipliers,
\[
 \frac1N\sum_{H=1}^N V_r(H)
 \asymp \frac1N\sum_{H=1}^N (J_r(H)-HQ_r)
 \asymp \sum_{i<r}\min(1,N/x_i).                             \tag{11}
\]
The same holds for any choice of rational multipliers on those
states with \(q_i\ge1/2\) and losses between half and twice the
original ones. The formulas extend to an infinite escape.

For background on conditional centering see
[Connolly, Higham and Mary, Lemma 5.2](https://tmary.perso.lip6.fr/doc/StochRound.pdf).
Here all roundings are to integers. With \(v(u)=\{u\}(1-\{u\})\)
the two possible outputs give the exact recurrence
\[
 V_{i+1}=q_i^2 V_i+\mathbb E\,v(e_i Z_i),\qquad e_i=1-q_i.
\]
Write \(D_i^+=J_i-HQ_i,\ D_i^-=HQ_i-I_i\), suppressing \(H\).
They satisfy \(D_{i+1}^\pm=q_i D_i^\pm+\delta_i^\pm\), where
\(\delta_i^+=\{e_iJ_i\}\) and \(\delta_i^-=\{q_i I_i\}\).
Since \(v\) is at most distance to the nearest integer, comparison
with either endpoint gives
\[
             \mathbb E\,v(e_i Z_i)\le\delta_i^\pm+e_iD_i^\pm .
\]
Now \(2q_i^2+e_i\le2q_i\) gives (10) by induction from zero.

On the specified paths all products \(Q_i\) are bounded below
by an absolute constant, by packing. The upper estimate for
\(D_r^+\) follows by summing
\(\delta_i^+\le\min(1,Ne_i)\). To bound the mean variance below,
couple all \(H\) using the same \(U_i\). At each date
\(Z_i(0)=0\) and increments in \(H\) are zero or one.
Since \(0\le Z_i(N)\le N\) and its mean is \(NQ_i\), the event
\(Z_i(N)\ge NQ_i/2\) has probability at least \(Q_i/2\).
On this event every value from 1 through \(Z_i(N)\) occurs.
For \(0<e\le1/2\) and integer \(m\ge1\),
\[
                 \sum_{h=1}^m v(eh)\gg m\min(1,me).
\]
For \(me\le1/2\) sum \(eh/2\). For \(1/2<me<1\) use the
initial \(\lfloor1/(2e)\rfloor\) terms, a fixed fraction of
\(m\). Otherwise in each complete unit interval count the
integers \(h\) with \(eh\) in the closed middle half. There are
at least \(\lfloor1/(2e)\rfloor\) per interval. Thus the mean
innovation variance at date \(i\) is \(\gg\min(1,Ne_i)\).
In the expanded recurrence all weights \((Q_r/Q_{i+1})^2\)
are bounded below. This proves (11). The coupled integers decrease
weakly in time, so bounded convergence for each \(H\) gives
the infinite version, using summability of the losses.

For a prime-power rule on an escape, (10) gives sublinear
variance in \(H\) since \(\sum_i\min(1,H e_i)=o(H)\).
This is also the number variance of its actual infinite mark
word in the limiting frequency law. Indeed the proof of the
[pattern frequency theorem](COLLATZ_BUDGET_WORD.md) uses only
strict rational contractions and a positive limiting product.
The density of disagreement with the depth-\(r\) jump set is
\(Q_r-Q_\infty\), tending to zero. For each fixed \(H\)
both moments therefore pass to the limit. The largest count of
positive limiting frequency is exactly \(J_\infty(H)\).
To see attainment, wait until this upper value \(m\) stabilizes,
then go far enough that \(me_i<1/2\) thereafter. The finite
support statement puts positive mass at \(m\), and the probability
of staying there is the positive product of the remaining
\(1-me_i\). No larger count is possible in the limit.

## Why a precision limit cannot simply replace the original rule

**Proposition (two-step obstruction).** On every sufficiently
large starting integer the spatial law of \(Y_2(k,2)\) for the
original rule differs from the independent rounding law (9).
This already happens on two consecutive positive multipliers,
without any question of long-term dynamics.

Write \(q_0=A/B,\ q_1=C/D\) in lowest terms, \(g=\gcd(A,D)\).
Translation of the input by \(BD/g\) shifts the intermediate
integer by \(AD/g\), a multiple of \(D\). The spatial probability
of \(Y_2(k,2)=0\) is therefore a multiple of \(g/(BD)\). In (9)
it is exactly
\[
                        2(B-A)(D-C)/(BD),
\]
since the first update must leave one unit and the second must
lose it. Both multipliers exceed \(1/2\). The integer \(g\) is
coprime to both \(B-A\) and \(D-C\). Equality would require
\(g\mid 2\).

In fact \(g\gg y-1\) for \(y=T x\). To check cancellation write
\(b_v=30v+1,\ R_v=b_v^3-31^3,\ z=T y\). Before reduction the
two ratios are
\[
 \frac{3^{x\bmod2} b_x^4 R_y}{2b_y^4 R_x},
 \qquad
 \frac{3^{y\bmod2} b_y^4 R_z}{2b_z^4 R_y}.
\]
The shared factor \(y-1\) divides \(R_y\).
Its gcd with \(2b_y^4 R_x\) and with \(3^{y\bmod2}b_y^4 R_z\)
is bounded absolutely. Indeed on fixing the two parities,
\(x=2y\) or \((2y-1)/3\) and \(z=y/2\) or \((3y+1)/2\).
After clearing constant denominators the two expressions are
integer polynomials in \(y\) nonzero at 1. There \(b_x\) is
61 or 11 and \(b_z\) is 16 or 61. The gcds divide the respective
nonzero evaluations. Thus apart from a bounded divisor the
factor survives in both \(A\) and \(D\), proving the claim.

For example, approximate each positive multiplier from above
by dyadic rationals strictly below one, with losses at least
half the original losses. Leave the last zero unchanged. For
each fixed finite list of inputs and budgets the lower updates
eventually agree exactly, by stability from above. But their
two-step spatial laws converge to (9) by continuity of its
finite transition probabilities. The proposition shows that
this limit can disagree with the original frequency. The
discrepancy is an obstruction to an independence argument, not
a disproof of a variance bound for the original spatial law.

## What remains open

The response formula and the identities for complementary
budgets apply to the original multipliers. The stochastic model
has a deterministic realization for the prime-power variants.
Establishing comparable spatial variance bounds for the original
rational composition would require control of its arithmetic
dependencies. Neither a vanishing perturbation nor agreement
on every fixed finite window supplies that control. We have
no proof of continuity in the growing-window sense of (2) for
all starts. Such continuity at the logarithmic perturbation
would imply universal arrival. No finite search is used here.
