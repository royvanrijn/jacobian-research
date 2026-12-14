# A decreasing rational balance for a Collatz path

Let \(x_0\ge1\) and use the shortcut \(T\), halving even inputs and
sending odd inputs to \((3x+1)/2\). Stop at 1. We want an amount
carried between steps, with no inspection of the future. Two different
kinds of loss matter. The additive one in the odd rule produces a
small loss relative to multiplication by three. We also charge for
crossing new size thresholds. The distinction is essential because the
first loss alone has a bounded total on paths without repetitions.

The construction below has a strictly decreasing, summable rational
balance. It hits zero exactly at 1. It would also tend to zero on
**either** kind of counterexample. Thus it does not prove termination.
The [peak heights](COLLATZ_PEAK_HEIGHTS.md) are functions of the
starting state. Here the balance stores history, so revisiting a
state need not restore the balance.

## Definition and exact arithmetic

Let \(k_t\) count odd inputs before time \(t\), and put
\[
 M_t=\max_{0\le i\le t}x_i,\quad m_t=\lfloor\log_5 M_t\rfloor,
 \quad B_t=30x_t+1,\quad
 H(B)=1-(31/B)^3 .
\]
Define two amounts
\[
 U_t=\frac{3^{k_t}}{2^t B_t}H(B_t),\qquad
 R_t=\frac{U_t}{5^{m_t}}.                                    \tag{1}
\]
Set both to zero after stopping. The choice of five is for arithmetic
separation. The modulus 30 makes \(B_t\) coprime to 2, 3 and 5.
The factor \(H\) is chosen to vanish at the desired endpoint, and
its exponent leaves enough room for strict descent on odd steps.

**Theorem (balance).** For \(x_t>1\), write \(\Delta_t=U_t-U_{t+1}\).
Then
\[
 \frac{U_t}{31x_t}\le\Delta_t\le\frac{3U_t}{x_t},
 \qquad 0\le R_{t+1}<R_t,\qquad
 \sum_{i\ge t}R_i\le155 U_t .                                \tag{2}
\]
The only zero of either amount is the stopped state. Given the single
rational \(R_t>0\), one can recover \(x_t,t,k_t,m_t\) and compute the
next balance without the starting value.

Write \(B=B_t,\ B'=B_{t+1}\). The exact update of \(U\) is
\[
 \frac{U_{t+1}}{U_t}=\frac{H(B')}{H(B)}
 \begin{cases}
 B/(B+1)&x_t\ \mathrm{even},\\
 3B/(3B+29)&x_t\ \mathrm{odd}.
 \end{cases}                                                \tag{3}
\]
For \(R\) include the extra factor \(5^{m_t-m_{t+1}}\).
Indeed \(2B'=B+1\) or \(3B+29\), respectively.
On an even step the relative loss is at least \(1/(30x_t+2)\)
and at most \(1/(30x_t+2)+(31/(15x_t+1))^3\le3/x_t\).
On an odd step \(x_t\ge3\), \(H(B')>H(B)\). The relative loss
is at most \(29/(90x_t+32)\), and at least
\[
 \frac{29}{90x_t+32}-\left(\frac{31}{30x_t+1}\right)^3
 >\frac{1}{4x_t}-\frac{1}{8x_t}.
\]
For the lower bound use \(H(B')\le1\) in (3) and
\((31/30)^3<9/8\). These inequalities give strict decrease even
when \(x_t\) grows. Since \(5^{m_t}>M_t/5\), we have
\(R_t\le5U_t/x_t\le155\Delta_t\). Summing proves (2) without
any convergence hypothesis or outside theorem. In particular
\(R_t\le155U_0/(t+1)\).

For recovery, reduce
\[
 R_t=\frac{3^{k_t}(B^3-31^3)}{2^t5^{m_t}B^4}
\]
to lowest terms. Remove all factors 2 and 5 from its denominator,
obtaining \(D\). The only possible common prime of \(B^4\) and
the numerator is 31. If \(31\mid B\), exactly three or four factors
of 31 cancel. Indeed the numerator has valuation three when
\(31^2\mid B\), and at least three otherwise, with cancellation
then capped at four. For instance \(x=218\) gives \(B=31\cdot211\)
and \(211^3\equiv1\bmod31\), so all four cancel.

Try the perfect fourth powers among \(D,31^3D,31^4D\), retaining
only roots \(B>31\) congruent to one modulo 30. For each, test
whether the reduced fraction
\[
                  R_t B^4/(B^3-31^3)=3^{k_t}/(2^t5^{m_t})
\]
has the indicated form. At least one passes. The only possible
ambiguity is between \(u\) and \(31u\), with \(u>31\) coprime to
31 (full cancellation requires this). For both to pass, the ratio
\[
                      \frac{u^3-1}{31(u^3-31^3)}
\]
could use only primes two, three and five. But
\(J=u^2+31u+31^2\) divides \(u^3-31^3\), is coprime to ten,
and has exactly one factor of three since \(u\equiv31\bmod3\).
Every other factor of \(J\) would have to divide \(u^3-1\), hence
also \(31^3-1=2\cdot3^2\cdot5\cdot331\). This forces
\(J\le3\cdot331\), impossible. Thus \(x_t=(B-1)/30\) and all
three exponents are unique. Update \(m_t\) by comparing the next
integer with \(5^{m_t+1}\). At most one threshold can be crossed.
The price for carrying all this in one rational is unbounded precision.

## What is actually being spent?

The odd correction product is the survival weight in
[Weaver, paper 176, §1](https://rstation.ai/problems/collatz/papers/176),
with even steps inserted. In our notation
\[
 f_t=\prod_{i<t:\ x_i\ {\rm odd}}\frac{3x_i}{3x_i+1}
     =\frac{3^{k_t}x_0}{2^t x_t},\qquad
 U_t=\frac{f_t}{30x_0}\,g(x_t),\qquad
 g(x)=\frac{30x}{30x+1}H(30x+1).                             \tag{4}
\]
The telescoping identity holds through the first hit of 1.
We use one external estimate for explicit constants. By
[Nikzad, Frinkle and Bagherzadeh, Corollary 2.21 and Theorem 2.22](https://hexagonmath.org/pdf/2611.00033v1),
the reciprocal of \(f_t\) is below \(4/3\) on every finite shortcut
path with pairwise distinct input states greater than 1. There is no
condition on the endpoint. Their argument first bounds a once-counted
product by splitting at a finite height and using a high-state
reciprocal sum bound, a finite height bound and a residue record.
We take this estimate, including its finite inputs, as external.
The qualitative positive lower bound also follows from the elementary
packing argument below.

**Proposition (reserve and comparison with step losses).** Suppose
\(x_0,\ldots,x_{t-1}\) are pairwise distinct and greater than 1,
and \(x_t>1\). Then
\[
 \frac58 <\frac{U_t}{U_0}\le1,\qquad
 \frac58\,5^{m_0-m_t}<\frac{R_t}{R_0}\le5^{m_0-m_t}.           \tag{5}
\]
Moreover, if \(S_t=\min_{0\le i\le t}\Delta_i\), then
\[
                   R_t/155\le S_t\le5R_t .                   \tag{6}
\]
Thus up to fixed factors \(R_t\) realizes the largest nonincreasing
amount that can be paid out of each individual loss \(\Delta_i\)
on this prefix.

Indeed \(g\) increases and \(1>g(x)\ge g(2)>5/6\) for \(x\ge2\).
Use (4) and \(f_t>3/4\) to obtain (5). By (2), \(R_t/155\)
is nonincreasing and bounded by the loss at each step. Conversely
choose \(i\le t\) with \(x_i=M_t\). Then
\[
 S_t\le\Delta_i\le3U_0/M_t <(24/5)U_t/M_t\le5R_t .
\]
Every nonincreasing sequence bounded above by the respective losses
is bounded above by their running minimum, proving the last assertion.

For example, starting from 7 the shortcut states are
\(7,11,17,26,13,20,10,5,8,4,2,1\).
The step \(17\to26\) crosses 25. This spends a factor five on top
of the small loss in (3). No threshold is restored on the way down.
Until the terminal step, (5) confines \(R_t/R_0\) to \((5/8,1]\)
before that crossing and to \((1/8,1/5]\) afterwards.

## Limits on local spending rules

There is a general obstruction to turning a small rational loss at
each step into exhaustion along a hypothetical escape. It applies
even if a separate rule uses the whole past to select the next
multiplier.

**Theorem (finite families of rational multipliers).** Take any finite
list of rational functions \(r_i(x)\) with real coefficients. On a
path with distinct inputs \(x_j>1\), at each step choose any member
whose value there is defined and in \((0,1]\). If every member tends
to 1 at positive infinity then there is a uniform \(c>0\), depending
only on the list, such that
\[
                          \prod_j r_{i_j}(x_j)\ge c.          \tag{7}
\]
More generally, on an escaping path the product can tend to zero
only if a multiplier with limit strictly below one is used infinitely
often, and this condition suffices. Members with no admissible
arbitrarily large integer arguments can be discarded after finitely
many steps.

To see the uniformity, consider any finite set of distinct consecutive
shortcut inputs. The sum of their reciprocals is bounded by an
absolute constant. Here is a proof independent of the four-thirds
estimate. Of the inputs at most \(X\ge2\), group them by the number
of odd steps in their next \(d=\lfloor\log_2 X\rfloor\) steps,
extending the orbit if necessary. Discard the last \(d\) inputs of
the original segment. The \(d\)-step images of the rest are distinct.
For odd counts at most \(3d/5\), all these images are below
\(3\cdot3^{3d/5}\), by the affine formula
\(T^d x\le 3^k(x/2^d+1)\) with odd count \(k\). For larger odd
counts there are at most \(2\sum_{k>3d/5}\binom dk\) inputs, since
each parity word specifies one residue modulo \(2^d\) by successive
odd slopes on the free suffix. Both counts are \(O(X^{1-\epsilon})\)
for some absolute \(\epsilon>0\), by the binomial tail bound and
\(3^{3/5}<2\). Adding the discarded inputs and summing over dyadic
ranges proves the assertion. This is the elementary orbit packing
argument also used in [the merger tree](COLLATZ_MERGER_TREE.md).

For a rational function tending to one,
\(-\log r_i(x)=O(1/x)\) as \(x\to\infty\). Finiteness of the list
makes the constant uniform. The remaining small admissible integer
arguments contribute bounded loss by distinctness and finiteness.
Summing and exponentiating proves (7). For the general statement,
any rational function admissible at arbitrarily large arguments
has a limit in \([0,1]\). If a member with limit below one is used
infinitely often, its factors are eventually uniformly below one
on those occurrences. Otherwise the tail uses only members tending
to one, so (7) applies.

This explains the role of the extra factor in (3). At a hypothetical
escape, new thresholds occur infinitely often. The charge at those
steps does not tend to zero. On a nontrivial cycle the states repeat,
and the strict loss of \(U_t\) accumulates on every lap. Either way
\(R_t\) would decrease to zero while remaining positive at every
finite date. No uniform positive minimum for the nonzero balances
is available. A decreasing rational balance therefore leaves the
finite termination question open.

## Reproduction

Run `python3 research/arithmetic/verify_collatz_balance.py` for the
exact finite checks or add `--start 7 --steps 11` to print the
balances. The checker uses rational arithmetic to verify the update,
the decoding, the bounds and the example on finite input ranges.
It does not establish the external residue estimate or universal
termination.
