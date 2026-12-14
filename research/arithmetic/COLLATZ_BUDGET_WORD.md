# What one extra unit buys on a Collatz orbit

Fix any positive integer \(x\). Mark a positive integer \(K\)
when a budget of \(K\) pays for one more step than \(K-1\).
We use the [integer rule without record changes](COLLATZ_TERMINAL_EXCESS.md)
throughout. Each bit is computable in finite time independently of
whether the orbit reaches 1. We study this one infinite binary word
for each start.

Two facts coexist. On a hypothetical escape a positive fraction of
the budgets are marked. Yet for every length there are periodic
blocks of that length containing no marks, even arbitrarily far
out. The reason is that composing rational ceilings produces exact
periods in the possible initial requirements. The periods are
finite at each depth and need not be bounded across depths.

We obtain a description of the frequencies of all finite words,
an obstruction to reading the bits by a finite automaton in any
integer base, and an analytic dichotomy for the series of marks.
On **every prefix of distinct states** a two-sided estimate
relates the cost of rounding to how much time the path spends
at each height. Rounding up instead gives a second observation
of exactly the same path. It recovers the sum of reciprocal
powers of the visited heights up to fixed factors.
None of these results assumes a random law for a Collatz orbit.

## The binary word

Take \(T(x)=x/2\) on evens and \((3x+1)/2\) on odds. Put
\(x_i=T^i x\) and stop on first reaching 1 at \(\tau\), which
may be infinite. With \(F(B)=(B^3-31^3)/B^4\), set
\[
  q_i=1-e_i=\frac{3^{x_i\bmod 2}F(30x_{i+1}+1)}
                         {2F(30x_i+1)} .
\]
By the [balance theorem](COLLATZ_BALANCE.md), \(0<e_i\le1\),
\(1/(31x_i)\le e_i\le3/x_i\), and \(q_i=0\) only on the last
step from 2. Start with \(I_0=K\), set
\(I_{i+1}=\lfloor q_i I_i\rfloor\) and stop at zero or arrival.
Write \(A_x(K)\) for the number of steps paid for, including
the step that empties the budget. It is at most \(K\).
Let \(a_x(0)=0\) and
\[
 a_x(K)=A_x(K)-A_x(K-1),\qquad
                  B_x(z)=\sum_{K\ge1}a_x(K)z^K .
\]
For \(x=1\) everything is zero. Otherwise for \(0\le r<\tau\)
let
\[
 f_i(v)=\lceil v/q_i\rceil,\quad
 G_r=f_0\circ\cdots\circ f_{r-1},\quad
 P_r=\prod_{i<r}q_i^{-1},\qquad G_0(v)=v,\ P_0=1 .
\]
No zero multiplier is inverted. For \(1\le t\le\tau\), the
minimum cost of paying for \(t\) steps is
\[
                c_t=G_{t-1}(1).
\]
Indeed each backward requirement is the least integer whose
forward update meets the next requirement. Each \(f_i\) is
strictly increasing on integers and \(f_i(1)\ge2\). Thus the
\(c_t\) increase strictly. The marks are exactly these costs,
so \(a_x\) is binary and \(B_x(z)=\sum_{1\le t\le\tau}z^{c_t}\).

For example, the path from 7 has eleven steps. Its first eleven
budgets are all marked. In contrast the path from 3 starts
\(3,5,8,4,2,1\), so its marks stop at 5. The issue here is what
happens for arbitrarily many steps without imposing an endpoint.

## Integer translations and missing intervals

**Theorem (periodic sets of requirements).** For \(0\le r<\tau\)
put \(M_r=G_r(\mathbb Z)\). These are nested periodic sets of
density \(1/P_r\). The marks \(c_{r+1},c_{r+2},\ldots\), as far
as defined, belong to \(M_r\). The first of them is the smallest
positive integer in \(M_r\). There is a positive integer \(D_r\)
such that for every \(l\ge1\)
\[
               lD_r+1,\ \ldots,\ lD_r+c_{r+1}-1               \tag{1}
\]
contain no marks. In fact \(c_{r+1}-1\) is the largest possible
number of consecutive integers missing from \(M_r\).

To see this, reduce \(1/q_i=u_i/v_i\) to lowest terms. Put
\(D_r=\prod_{i<r}u_i,\ E_r=\prod_{i<r}v_i\). Then
\[
                    G_r(y+E_r)=G_r(y)+D_r .
\]
The inner shift starts divisible by every denominator still to
be used, with its multiplicity. Applying one ceiling replaces
that denominator by its numerator. Strict increase and
\(G_r(0)=0\) give exactly \(E_r\) residues per period. Nesting
follows by composition, and the same composition gives the
claim about the marks. Moreover \(G_r\) is subadditive on the
integers since each factor is increasing and subadditive.
Hence consecutive gaps are at most \(G_r(1)\), attained just
after every multiple of \(D_r\). Earlier marks are smaller than
\(c_{r+1}\le D_r\), proving (1).

For an infinite orbit the gaps are unbounded since \(c_{r+1}\ge r+1\).
No infinite arithmetic progression of positive step can consist of
marks. For a proposed step \(d\), use (1) with \(r\ge d\).
This reasoning applies to **any** sequence of strictly contracting
positive rational multipliers. It also applies if the original
power-of-five record divisors are restored. The density and size
results that follow use the record-free rule.

## Three possibilities for a single orbit

**Theorem (density and growth).** Exactly the following alternatives
occur, with no assertion that the last two are realized.

* At arrival, only the first \(\tau\) costs exist and the word
  has finite support.
* On an escape, \(P=\lim_r P_r\) is finite, \(P>1\), and
  \[
                 c_t/t\longrightarrow P,\qquad
                 A_x(K)/K\longrightarrow 1/P.
  \]
* On entry into a cycle avoiding 1, let \(p\) be its length and
  \(k\) its odd count per lap. With \(\lambda=2^p/3^k>1\),
  \[
    c_t\asymp_x\lambda^{t/p},\qquad
    c_{t+p}=\lambda c_t+O_x(1),\qquad
    A_x(K)=p\log K/\log\lambda+O_x(1).
  \]

A nonrepeating infinite orbit escapes every finite set. On any
segment of distinct inputs greater than 1 avoiding the zero update,
all products of consecutive \(q_i^{-1}\) are bounded by an absolute
constant \(B\). For completeness, the [elementary packing argument](COLLATZ_BALANCE.md)
bounds the reciprocal sum uniformly. Among inputs up to \(X\ge2\)
discard the final \(d=\lfloor\log_2 X\rfloor\) dates of the segment.
The remaining \(d\)-step images are distinct. With at most \(0.6d\)
odd steps these images are at most \(3\cdot3^{0.6d}\) by the affine
iteration formula. With more odd steps the number of inputs is
at most \(2\sum_{j>0.6d}\binom dj\), since every parity word fixes
one residue modulo \(2^d\). Both bounds save a fixed power of \(X\).
Dyadic summation bounds \(\sum 1/x_i\). Since \(e_i\le3/x_i\) and
the finitely many remaining small states have positive multipliers,
this proves the product bound without an imported numerical constant.

Expanding ceilings gives \(c_t\le\sum_{j<t}P_j\). Conversely,
for fixed \(r<t\) the last \(t-r\) steps need at least \(t-r\)
units, so \(c_t\ge P_r(t-r)\). On an escape let \(t\) and then
\(r\) tend to infinity. Inverting the increasing sequence gives
the stated density. Equivalently, on an escape with
\(g(x)=30xF(30x+1)\),
\[
 \frac1P=\frac1{g(x)}
     \prod_{i\ge0:\,x_i\ {\rm odd}}\frac{3x_i}{3x_i+1}.
\]
This follows by telescoping the ratios and using \(g(x_i)\to1\).
Thus the real survival product, also used in
[Weaver, paper 176, §1](https://rstation.ai/problems/collatz/papers/176),
is recovered from integer frequencies after a fixed normalization.

On a cycle the \(F\) ratios telescope, giving exactly \(\lambda\)
for a backward lap. There is at least one odd step, and strict
contraction gives \(\lambda>1\). If the transient has length \(l\),
then \(G_l(v)=P_l v+O_x(1)\) uniformly in \(v\). Inserting one
whole lap immediately after the transient applies
\(v\mapsto\lambda v+O_x(1)\) there. This yields the recurrence.
The lower bound \(c_t\ge P_{t-1}\) and the upper bound by the
sum of the products give the exponential order and its inverse.

## A compact group model for all finite patterns

**Theorem (pattern frequencies).** Every finite word in the budget
bits has a limiting frequency for each fixed start. On an escape
let \(\widehat{\mathbb Z}\) be the profinite integers, equivalently
a compatible choice of residues at every modulus, with Haar
probability \(\mu\). A periodic set defines a clopen subset by
the same residue test. Write
\[
        S=\bigcap_{r\ge0}\widehat M_r .
\]
This is a closed set of measure \(1/P\) with empty interior and
no positive integer points. The frequency of any finite pattern
at offsets \(j\ge0\) is exactly the probability of that pattern
in \(({\bf1}_S(y+j))_j\) for Haar-uniform \(y\).

Indeed the upper density of disagreement between the marks and
\({\bf1}_{M_r}\) equals \(1/P_r-1/P\), since only finitely many
marks can be outside \(M_r\). The density error in a test of \(l\)
bits is at most \(l\) times this. For the periodic approximation
each test has exactly its Haar frequency by residue counting.
Take \(r\to\infty\), using continuity from above for the sets and
the same union bound for Haar errors. No positive integer belongs
to all \(M_r\) since their first positive elements grow unboundedly.
Each nonempty open set contains positive integers, so the interior
is empty. In the other two cases the frequency law is concentrated
on the all-zero word by density zero.

This is a model of *frequencies*. Evaluating \({\bf1}_S\) at the
ordinary positive integers would give the wrong word. The budget
bits are rationally almost periodic in the sense of
[Bergelson, Kułaga-Przymus, Lemańczyk and Richter, Theorem 3.12](https://arxiv.org/abs/1611.08392).
Here the actual sets giving the approximation are explicit.
The frequency process is a factor of addition by one on the
profinite integers. In particular it has rational discrete spectrum,
since functions of a single residue are spanned by roots-of-unity
characters and such functions are dense in \(L^2(\mu)\).

There are arbitrarily long finite progressions of marks on an
escape, even though no infinite one exists. For length \(l\)
choose \(r\) with \(l(1/P_r-1/P)<1/P_r\). The density of starting
positions with all \(l\) terms marked at spacing \(D_r\) is at
least \(1/P_r-l(1/P_r-1/P)>0\) by periodicity and the union bound.

## Finite machines and analytic continuation

**Theorem (recognizability and the unit circle).** For every positive
start \(x\), the following are equivalent.

1. The orbit reaches 1.
2. The set of marked budgets is recognizable by a finite automaton
   reading the ordinary digits of \(K\) in some fixed base \(b\ge2\).
3. For some prime \(p\), \(B_x\) reduced modulo \(p\) is algebraic
   over \(\mathbb F_p(z)\).
4. \(B_x\) continues analytically through some open arc of the unit
   circle.

In the arrival case the series is a polynomial and every base
and prime work. Otherwise no base and no prime work, and the
series has a **strong natural boundary**. On each nonempty open
arc \(J\),
\[
             \sup_{0<r<1}\int_J |B_x(re^{i\theta})|\,d\theta
                    =\infty .
\]

First suppose an automaton recognizes an escape word, reading
most significant digit first without leading zeros. There are
arbitrarily long intervals without marks by (1). Thus for
arbitrarily large \(m\) a whole aligned interval
\([v b^m,(v+1)b^m)\), \(v\ge1\), has no marks. The state reached
after reading \(v\) rejects every extension of length \(m\).
Some such state recurs for unbounded \(m\). Fix one positive
prefix \(v_0\) reaching it. The intervals for \(v_0\) and these
same \(m\) are empty, contradicting the positive limiting density
by subtracting counts at their endpoints. This proves the needed
gap test directly.

Next suppose a cycle avoiding 1 has a recognizable mark set.
An infinite regular language of canonical base-\(b\) expansions
contains words \(u v^j w\) for all \(j\ge0\), with \(u\) starting
with a nonzero digit and \(|v|=a>0\). Take a repeated state after
the first digit of a sufficiently long accepted word. The
corresponding marked integers \(c_{t_j}\) are strictly increasing
and the ratio of successive ones tends to \(b^a\), by the
geometric sum of the repeated digit block.

The exponential order above bounds \(t_{j+1}-t_j\) uniformly.
In each group of \(p+1\) successive indices two agree modulo
the cycle length \(p\). Infinitely often such a pair has the
same positive separation \(l\) in the word family and the same
positive separation \(hp\) in step indices. The limiting ratio
on these pairs is both \(b^{al}\) and \(\lambda^h\), by the
lap recurrence. The latter is a reduced fraction with denominator
\(3^{kh}>1\). This is impossible. Reversing the reading direction
does not change recognizability, since regular languages are
closed under reversal.

By [Christol's theorem, as stated and proved in Bridy, Theorem 1.1 and §3.2](https://arxiv.org/abs/1604.08241),
an algebraic series over the prime field has a \(p\)-automatic
coefficient sequence. Here the coefficients 0 and 1 stay distinct
for every prime. This proves the finite-field assertion.

On any nonarrival the bounded coefficients contain ones arbitrarily
far out, each immediately preceded by arbitrarily long runs of zeros
along a subsequence. Indeed take the next mark after a gap (1),
letting its length grow. This is precisely (1.10)–(1.11) of
[Breuer and Simon, Theorem 1.6](https://arxiv.org/abs/1002.0823).
Their gap theorem gives the strong boundary. This part also holds
with record divisors, since only (1) and infinitude of the marks
were used.

[Bell and Lagarias, Theorem 1.2](https://arxiv.org/abs/1408.6884)
study series indexed by members of a backward orbit. Here the index
is a budget for one fixed forward orbit. A hypothetical periodic
orbit avoiding 1 would give a nonperiodic budget word even though
its state sequence eventually repeats.

## How orbital heights enter the integer cost

The analytic dichotomy does not measure the size of the rounding
effect. There is also a two-sided estimate using just a finite
segment. All comparison constants below are absolute unless
indicated.

**Theorem (mean cost discrepancy).** Take any \(N\ge1\) paid steps
whose inputs \(x_0,\ldots,x_{N-1}\) are distinct and greater
than 1. With \(h_i=\max(i+1,x_i)\),
\[
 \frac1N\sum_{t=1}^N (tP_{N-1}-c_t)
       \asymp \sum_{0\le i<N-1}\frac{\min(N,h_i)}{x_i}.        \tag{2}
\]
The absence of the last input on the right is intentional. Its
step needs one unit regardless of its multiplier.

For a fixed \(t\), let \(v_{i,t}\) be the backward requirement
at date \(i<t\), so \(v_{t-1,t}=1\). Set
\(\alpha_i=q_i^{-1}-1\) when the multiplier is nonzero, and
\(\langle y\rangle=y-\lceil y\rceil+1\in(0,1]\). Expanding
each ceiling exactly gives
\[
 tP_{N-1}-c_t=
 \sum_{j<t}(P_{N-1}-P_j)+
 \sum_{i<t-1}P_i\langle\alpha_i v_{i+1,t}\rangle.             \tag{3}
\]
Both terms are nonnegative. By the product bound above,
\(1\le P_i\le B\), \(\alpha_i\asymp1/x_i\), and
\(P_{i+1}-P_i\asymp1/x_i\) for \(i<N-1\).
In the first term each increment at \(i\) occurs
\(\min(t,i+1)\) times. Its average multiplicity lies between
\((i+1)/2\) and \(i+1\).

For the second term fix \(i<N-1\). As \(t\) runs from \(i+2\)
to \(N\), the \(m=N-i-1\) integers \(v_{i+1,t}\) increase
strictly and lie in \([1,Bm]\), by the prefix cost bounds
applied to the suffix. We claim
\[
 \sum_{t=i+2}^N\langle\alpha_i v_{i+1,t}\rangle
                     \asymp m\min(1,m/x_i).                  \tag{4}
\]
The upper bound follows from \(\langle y\rangle\le\min(1,y)\)
for \(y>0\). For the lower bound write \(\alpha=\alpha_i\).
If \(\alpha Bm\le1\) the sum is at least
\(\alpha m(m+1)/2\). Otherwise put \(\epsilon=1/(8B)\).
For \(\alpha\le\epsilon\) there are at most
\[
         (\alpha Bm+1)(\epsilon/\alpha+1)
                  \le 2Bm(\epsilon+\alpha)\le m/2
\]
integers \(v\in[1,Bm]\) with \(\langle\alpha v\rangle
\le\epsilon\). Count the intervals just to the right of each
integer in the range of \(\alpha v\). The selected requirements
are distinct, so at least half contribute at least \(\epsilon\).
Finally \(\alpha>\epsilon\) allows only finitely many states
since \(\alpha_i\ll 1/x_i\). Their rational \(\alpha_i\)
have bounded denominators, giving a uniform positive lower bound
on every positive fractional part in our convention. This proves
(4) without any assumption of independent rounding.

For \(i+1\le N/2\), (4) after division by \(N\) contributes
order \(\min(1,N/x_i)\). Adding \((i+1)/x_i\) gives the summand
of (2) up to constants. For \(i+1>N/2\) the first term alone
already gives the correct order and the second is \(O(N/x_i)\).
This proves (2), including \(N=1\) with both sides zero.

There is also a pointwise consequence. Uniformly on the same
prefixes for some absolute \(\eta>0\),
\[
             0\le\sum_{j<t}P_j-c_t\ll t^{1-\eta}
                       \qquad(1\le t\le N).
\]
Indeed the second sum in (3) is bounded by a constant times
\(\sum_{i<t-1}\min(1,t/x_i)\). The elementary packing bound
above counts \(O(X^{1-\eta})\) inputs through \(X\). Apply it
first through \(t\), then to the dyadic shells above \(t\).
Thus the running sum of reciprocal survival factors gives
a sublinear absolute error uniformly, even at a first arrival.
Replacing those factors by the final one introduces the separate
time-weighted term in (3).

**Corollary (escape and a weighted orbit sum).** On an escape,
\[
 \frac1N\sum_{t=1}^N(tP-c_t)
      \asymp\sum_{i\ge0}\frac{\min(N,h_i)}{x_i}.               \tag{5}
\]
The mean discrepancy is \(o(N)\) and at least of order
\(\log N\) for each fixed start as \(N\to\infty\). For \(0<s<1\)
one has
\[
 \sum_{t\ge1}\frac{tP-c_t}{t^{1+s}}
            \asymp_s \sum_{i\ge0}\frac{h_i^{1-s}}{x_i}.        \tag{6}
\]
In particular the integer costs alone, including their limiting
slope, determine the convergence range of the orbit sum on the
right.

Indeed replacing \(P_{N-1}\) by \(P\) adds
\((N+1)(P-P_{N-1})/2\), comparable to
\(N\sum_{i\ge N-1}1/x_i\). This proves (5). Divide by \(N\)
and use summability of the reciprocals for the upper limit.
For the lower bound \(x_i+1\le(3/2)^i(x+1)\), so at least
order \(\log N\) initial terms have \(h_i\le N\) and each
contributes at least one. Multiply (5) by \(N^{-1-s}\)
and sum in \(N\). Nonnegativity permits interchange,
\(\sum_{N\ge t} N^{-2-s}\asymp_s t^{-1-s}\), and
\(\sum_{N\ge1} N^{-1-s}\min(N,h)\asymp_s h^{1-s}\).
This gives (6) also when the sums diverge.

## The other rounding direction reads the heights

There is a second integer rule on exactly the same path. It
keeps the unit that the original rule discards. Put
\[
           J_0(K)=K,\qquad J_{i+1}(K)=\lceil q_i J_i(K)\rceil .
\]
On a nonarrival, \(J_\infty(K)\) exists for each nonnegative
integer \(K\) since the integers decrease weakly. This does
not supply a stopping test for the last decrease. On arrival
at 1 the last update sends every budget to zero. For that case
one can observe the entire path up to state 2 before this update.

**Theorem (reflection and occupation).** For \(r<\tau\) and \(K\ge0\),
\[
        J_r(K+1)-J_r(K)={\bf1}_{M_r}(-K).                     \tag{7}
\]
On an escape the same identity holds at infinity with \(S\)
in place of \(M_r\). In particular the *negative* integer side
of the compact group model has an exact dynamical meaning.

Take any segment of \(r\) distinct inputs with positive multipliers,
or \(r=\infty\) on an escape with \(P_\infty=P\). For all
integers \(N\ge1\),
\[
 \frac1N\sum_{K=1}^N \left(J_r(K)-K/P_r\right)
              \asymp \sum_{i<r}\min(1,N/x_i).                \tag{8}
\]
In fact the largest discrepancy over this range is comparable to
the same quantity. For every \(0<s<1\),
\[
 \sum_{K\ge1}\frac{J_r(K)-K/P_r}{K^{1+s}}
                      \asymp_s \sum_{i<r} x_i^{-s}.            \tag{9}
\]
Unlike (6), this comparison has no time weights. It applies
uniformly whether or not a small state appeared late.

For (7), reverse the inequality \(J_r(K)\le v\) for integral
\(v\ge0\). One step replaces the bound by \(\lfloor v/q_i\rfloor\).
Thus the inequality holds precisely for \(K\le -G_r(-v)\).
The latter bounds start at zero and increase strictly in \(v\).
Their values are exactly the positions of unit jumps as \(K\)
goes to \(K+1\), proving (7). Take pointwise limits and use nesting.

To see (8), write \(\{u\}=u-\lfloor u\rfloor\), which is zero at
integers. The exact increment from rounding up is
\(\lceil q_i J_i\rceil-q_iJ_i=\{e_i J_i\}\), so
\[
        J_r(K)-K/P_r=\sum_{i<r}\frac{P_{i+1}}{P_r}
                                      \{e_i J_i(K)\}.        \tag{10}
\]
The product bound keeps every weight in \([1/B,1]\).
The right side is at most \(\sum_{i<r}\min(1,Ne_i)\)
for every \(K\le N\). On escape take the limit by summability
of \(e_i\) for fixed \(N\).

The reverse bound uses the lack of skipped values in the
*forward* rule. The function \(J_i(K)\) starts at zero and
increases by zero or one, with \(m=J_i(N)\ge N/P_i\ge N/B\).
Consequently the sum of the fractional parts at date \(i\) over
the \(N\) budgets is at least \(\sum_{v=1}^m\{e_i v\}\).
For \(0<e\le1/2\),
\[
                    \sum_{v=1}^m\{ev\}\gg m\min(1,me).
\]
If \(me<1\) sum directly. Otherwise for each integer
\(0\le j<\lfloor me\rfloor\) take the integers \(v\) with
\(j+1/4\le ev<j+1\). There are at least
\(3/(4e)-1\ge1/(4e)\) per interval. They all lie in \([1,m]\).
The positive Collatz multipliers in this argument satisfy
\(e_i\le1/2\) by the [odd and even loss formulas](COLLATZ_BALANCE.md)
for odd inputs at least 3 and even inputs at least 4.
Use \(e_i\asymp 1/x_i\) and sum over dates. The mean lower bound
also bounds the maximum from below. Finally multiply (8) by
\(N^{-1-s}\) and sum, just as in (6). The sum of
\(N^{-1-s}\min(1,N/x_i)\) is comparable to \(x_i^{-s}\).

In particular, on an escape the two roundings recover the same
linear coefficient,
\[
           \lim_{K\to\infty}J_\infty(K)/K
            =\lim_{K\to\infty}A_x(K)/K=1/P .
\]
Indeed the upper bound in (10) is \(o(K)\) by summability.
Thus the permanent integer remainders alone determine which
reciprocal powers of the orbit are summable. On entry into a
cycle avoiding 1 the remainders instead stay positive for \(K>0\)
and are uniformly bounded in \(K\). At any recurring state
a stabilized value \(v\) must satisfy \(e_i v<1\).

## Scope

The finite cost identities and estimates are deductions from the update itself and
elementary distinct-state packing. The analytic and finite-field
conclusions use the two named general theorems. The compact group
model and discrepancy comparisons need neither of them. No
numerical search is used. The automaton condition requires one
machine for all budgets at a fixed start. A separate bounded
calculation for each bit does not yield such a machine.
We have no proof that every start has a finite automaton, nor
that the infinite alternatives occur.
