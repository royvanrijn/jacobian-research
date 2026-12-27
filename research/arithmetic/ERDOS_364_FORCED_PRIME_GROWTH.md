# New primes forced by a partial order test

The order tests in [Erdős #364](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md)
build a squarefree index \(M_B\) by visiting primes through \(B\).
The [finite center and index argument](ERDOS_366_NAM_BOUND.md#consequences-for-the-sweeps)
forces at least one new prime by \(W_{M_B}\) whenever \(M_B>1\).
Two quantitative estimates give more information about growth.

* A simple prime of the current test value already forces a new
  factor of the index. This gives an explicit size estimate using
  rational \(abc\). Counting orders over divisors also gives almost
  the full number of ranks as the number of index primes grows.
* A weaker numerical threshold follows if we assume a weighted
  progression inequality. It is low enough to apply at the four
  recorded products. The resulting counts below are **conditional**.
  They describe primes that must occur, without locating them.

## The two tests

Use one row throughout. In the first row \(b\ge2\) is even. In the
second take the squarefree \(D\equiv7\bmod8\) and fundamental Pell
unit \(\epsilon=t+u\sqrt D\) with even \(t\) from the
[Pell criterion](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#prime-orders-for-the-pell-traces).
Write \(T_j=(\epsilon^j+\epsilon^{-j})/2\) and \(R=D/\gcd(D,u)\).

| Test | Starting product | \(W_j\) for odd \(j\) | Rank \(r_p\) at an odd prime dividing \(W_j\) |
|---|---:|---|---|
| Power | \(1\) | \(b^{2j}-1\) | \(\operatorname{ord}_p(b^2)\) |
| Pell | \(R\) | \(T_j\) | \(\operatorname{ord}_p(\epsilon)/4\) |

In each case \(p\mid W_j\) exactly when \(r_p\mid j\) for primes
having the indicated rank. For the Pell row the relevant orders are
four times an odd integer, in the quadratic ring modulo \(p\).
For \(r_p\mid j\), lifting gives
\[
 v_p(W_j)=v_p(W_{r_p})+v_p(j/r_p),\qquad r_p<p .
\]
In the power row \(r_p\mid(p-1)/2\) and in the Pell row
\(4r_p\mid p\pm1\). These are the
[power](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#power-of-two-centers-and-forced-non-wieferich-primes)
and Pell tests. In the Pell row \(4\mid t\) and \(v_2(T_j)=v_2(t)\)
for odd \(j\). In particular 2 is never simple in either \(W_j\).

**Lemma 1 (Forcing a simple prime).**
Write \(M=M_B\) and \(S(W)=\prod_{p\parallel W}p\). If \(p\parallel W_M\)
then \(p>B,\ p\nmid M\), and every product tested through \(p\) or
farther contains \(p\). Thus if \(S(W_M)>1\), then \(W_M>B\) and
\[
                    S(W_M)\mid M_{W_M}/M.                          \tag{1}
\]

*Proof.* Lifting shows \(p\nmid M\) and \(p\parallel W_{r_p}\).
All prime factors of \(r_p\) are smaller than \(p\), so if \(p\le B\)
the divisibility \(r_p\mid M\) was already present when \(p\) was
visited. This would have forced \(p\mid M\). For \(p>B\) the
divisibility persists until that visit. \(\square\)

## What rational abc gives

Use [the rational multiplier (1)](ERDOS_936_977_SIMPLE_DIVISORS.md#a-uniform-radical-estimate)
with \(K_i=T^{\rm tow}_3(12i+90)\), where
\(T^{\rm tow}_0(x)=x\), \(T^{\rm tow}_{j+1}(x)=2^{T^{\rm tow}_j(x)}\).
The superscript distinguishes the tower from a Pell trace.

**Theorem 2 (Explicit growth in the index).**
At \(M\ge T^{\rm tow}_2(103)\) for powers or
\(M\ge T^{\rm tow}_2(127)\) for Pell traces,
\[
 W_M>B,\qquad \log(M_{W_M}/M)\ge\tfrac16\log W_M .
\]
As \(M\to\infty\), uniformly in either row,
\[
 \log(M_{W_M}/M)\ge
       \bigl(1-O(1/\log\log M)\bigr)\log W_M .                     \tag{2}
\]
A stable base-two index must in fact satisfy
\(M<2T^{\rm tow}_2(102)+3\). A stable Pell index must satisfy
\(M\log\epsilon\le(8T^{\rm tow}_2(126)+1)\log 2\).

*Proof.* For \(W=W_M\) use the positive sum \(1+W=b^{2M}\) in
the power row. Its radical is at most \(b\sqrt{W S(W)}\).
Taking \(i=1\) yields
\[
 \log S(W)\ge(2M/3-2)\log b-\tfrac43\log K_1.
\]
Indeed \(\log W<2M\log b\). Here \(\log K_1\le\sqrt M\log2\)
at the stated threshold, giving the first estimate by (1).

In the Pell row \(R\mid M\), so \(D\mid U_M\) for
\(\epsilon^M=T_M+U_M\sqrt D\). Thus \(W^2-1=DU_M^2\) is powerful
and \(W-1,W+1\) are coprime. The radical of \(1+(W^2-1)=W^2\)
is at most \(W\sqrt{W S(W)}\). At \(i=3\) this gives
\[
             \log S(W)\ge\tfrac15\log W-\tfrac85\log K_3.
\]
Now \(\log K_3\le\sqrt M\log2\) and
\(\log W\ge M\log\epsilon-\log2\ge(M-1)\log2\). For \(M\ge10^4\)
one has \(48\sqrt M\le M-1\), so (1) applies again.

At a stable index \(S(W)=1\) by Lemma 1. In the first estimate
the inequality is strict since \(W<b^{2M}\), so setting \(b=2\)
gives the claimed upper bound. In the second, \(\log W\le8\log K_3\)
and the trace lower bound give the assertion.

Finally [Lemma 2, (2)](ERDOS_936_977_SIMPLE_DIVISORS.md#a-uniform-radical-estimate)
at parameter \(M\) makes the loss from the log height in either sum
\(O(\log W/\log\log M)\). In the power row
\(\log b=O(\log W/M)\). Substituting these estimates in the same
two radical bounds proves (2). \(\square\)

The [recorded products](#four-recorded-products) are far below these
tower thresholds. Theorem 2 makes the dependence on the index
explicit and does not by itself prove divergence in any of the four cases.

## Orders at a typical divisor

**Lemma 3 (Totients over squarefree divisors).**
Fix \(K>0\). There is \(\delta>0\) such that for every squarefree
integer \(M\) with \(w=\omega(M)\) sufficiently large, all but at most
\(2^w\exp(-w^\delta)\) of the divisors \(d\mid M\) satisfy
\[
 d\ge 2^{w/4},\qquad \frac{\varphi(d)}d\ge\frac K{\log w}.          \tag{3}
\]

*Proof.* Select each prime of \(M\) independently with probability
\(1/2\). For \(X\) the number selected,
\(\Pr(X<w/4)\le 2^{w/4}(3/4)^w\) by averaging \(2^{-X}\).
For the second assertion put \(c_p=-\log(1-1/p)\). The
[Mertens product](sources/rosser_schoenfeld_1962.pdf) gives
\[
 \sum_{p\le x}c_p=\log\log x+O(1).
\]
Also \(\sum_{p\mid M,\ p>w}c_p\le1\) since \(c_p\le1/(p-1)\).
Fix small \(0<\alpha<1\), put \(z=w^\alpha\), and charge all
primes through \(z\) regardless of selection. The resulting upper
bound on \(\log(d/\varphi(d))\) has expectation at most
\[
 \tfrac12\sum_{p\le z}c_p+\tfrac12\sum_{p\le w}c_p+\tfrac12
 \le\log\log w+\tfrac12\log\alpha+O(1).
\]
Choose \(\alpha\) so this is at most \(\log\log w-\log K-1\).
The random part after centering is a sum of independent signs times
\(c_p/2\) for \(p\mid M,\ p>z\). Its exponential moment at \(s>0\)
is at most \(\exp(s^2\sum_{p>z}c_p^2/8)\) by
\(\cosh u\le\exp(u^2/2)\). Since the sum of squares is \(O(1/z)\),
taking \(s\) a sufficiently small positive constant times \(z\)
bounds the probability of an excess of 1 by \(\exp(-c z)\) for
some \(c>0\). Combining the bounds gives any fixed
\(0<\delta<\alpha\) for large \(w\). \(\square\)

**Theorem 4 (Many different orders using rational abc).**
There is an absolute \(\delta>0\) such that, for \(M\) as in Lemma 3
and all but \(2^w\exp(-w^\delta)\) of its divisors \(d\), the following
hold simultaneously.

* For every coprime \(a>b\ge1\), the numbers \(a^d-b^d,a^d+b^d\)
  have simple primes of order \(d,2d\) respectively for \(a/b\).
* For every integral Pell unit \(\epsilon=t+u\sqrt D>1\) as in the
  [full-order theorem](ERDOS_977_FULL_ORDERS.md#order-and-size),
  \(T_d\) has a simple prime of order \(4d\) for \(\epsilon\).

In the two tests with \(M=M_B\), the numbers of distinct new primes
forced by \(W_M\) are therefore at least
\[
 2(1-O(e^{-w^\delta}))2^w \quad\text{and}\quad
 (1-O(e^{-w^\delta}))2^w                                         \tag{4}
\]
respectively. These primes exceed \(B\). The estimate is uniform as
\(w\to\infty\).

*Proof.* For a divisor satisfying (3), \(\log\log d\ge\log w-O(1)\).
For \(K\) sufficiently large the rational assertion follows from
[the common cofactor proof, (6)–(8)](ERDOS_936_977_SIMPLE_DIVISORS.md#simultaneous-orders-for-both-signs)
at \(r=1\). Only the argument before the prime-size cutoff is needed.

For the Pell assertion \(d\) need not be a multiple of \(R\).
The radical of \(1+(T_d^2-1)=T_d^2\) is at most
\[
 D U_d\sqrt{T_d S(T_d)}
 \le \epsilon\,T_d\sqrt{T_d S(T_d)} .
\]
Indeed \(D U_d<\sqrt D\,T_d\) and \(\sqrt D<\epsilon\).
The same logarithmic argument as for (2) gives
\[
 \log(T_d/S(T_d))\ll d\log\epsilon/\log\log d .
\]
The integer \(Z_{4d}=\epsilon^{-\varphi(4d)/2}\Phi_{4d}(\epsilon,1)\)
has log equal to
\(\varphi(4d)\log\epsilon/2+O(\sqrt d\log\epsilon)\), by reciprocity
and Möbius inversion as in the [cyclotomic calculation](ERDOS_977_FULL_ORDERS.md#proof-of-theorem-1).
It divides \(2T_d\), since \(\Phi_{4d}(\epsilon,1)\) divides
\(\epsilon^{2d}+1\) and a rational algebraic integer is integral.
Here \(\varphi(4d)\ge2\varphi(d)\).
Deleting repeated primes of \(T_d\) from this factor costs at most
\(\log(T_d/S(T_d))\) plus the extra copy of 2. Deleting primes
of \(2dD\) that remain simple costs \(O(\log d+\log\epsilon)\).
For sufficiently large fixed \(K\) the remaining mass is positive.
Separability of \(X^{4d}-1\) modulo a remaining prime gives exact
order \(4d\). This argument uses only the rational height estimate.

For (4) take the even integer base and denominator one in the first
assertion. Both orders give rank \(d\) since \(M\) is odd. All orders
in this count are distinct. In either row discard any selected prime
dividing \(M\), losing at most \(w\) primes in total. Lifting the
others from \(d\) to \(M\) preserves simplicity. Apply Lemma 1.
\(\square\)

The [varying-field result](ERDOS_977_FULL_ORDERS.md#forced-growth-in-the-two-order-tests)
also handles bounded \(w\) with the largest factor going to infinity,
and its selected primes exceed that factor. Here (4) counts orders
across the whole divisor set. The exceptional set in (3) still leaves
the [rational-only question for a specified index](ERDOS_936_977_SIMPLE_DIVISORS.md#consequences-and-the-remaining-order-question).

## Explicit conditional estimates at smaller indices

We use two alternative hypotheses. In both, \(N\ge4\) and \(4\mid N\).

* **(F)** Assume the even-center case of [OpenAI, Theorem 15.3,
  pp. 159–160](sources/openai-powerful-progressions-2026-12-14.pdf#page=159)
  with step one and interval endpoint \(\sqrt3\). Put
  \(A=2-19/(6\sqrt3),\ Y=2-2/\sqrt3,\ H=7/\sqrt3\).
  The last two columns for odd step have constants \(13.1952,13.3491\).
  Thus
  \[
   A\log W_*(N)<13.3491+Y\log S(N)+(H/2)\log S(N^2-1),            \tag{5}
  \]
  where the exponent in \(W_*\) at a prime of multiplicity \(m\)
  is \(m\) for \(m\le2\) and \(2.801m-2.313\) otherwise.
  We need the terms on the right even when one simple product exceeds 1.
* **(W)** Alternatively assume [An's weighted inequality](ERDOS_137_LARGE_SIMPLE_PRIMES.md#short-blocks-above-the-finite-range)
  on its stated domain, including the stability condition and small-prime
  constants.

No full analytic proof or external computation is replayed here.
Neither assumption is used in Theorems 2 and 4.

**Proposition 5 (Simple products at an odd index).**
For odd \(j\ge10^4\), the respective lower bounds are
\[
\begin{array}{c|cc}
 &\text{(F)}&\text{(W)}\\ \hline
 \log S(b^{2j}-1)& .235j\log b & .095j\log b\\
 \log S(T_j),\quad R\mid j & .201j\log\epsilon & .201j\log\epsilon .
\end{array}                                                       \tag{6}
\]

*Proof.* Take \(N=b^j\) or \(N=T_j\). Both are divisible by 4 and
exceed \(2^{44}\). In the first row \(S(N)=1\) and
\(\log W_*(N)\ge(2.801j-2.313)\log b\), since the cost \(2.313\)
is paid once per distinct prime of \(b\). In the second \(S(N^2-1)=1\)
as in Theorem 2 and \(W_*(N)\ge N\). Use
\(1.73205<\sqrt3<1.73206\) in (5). In the first row this gives more
than \((.237j-.21)\log b-7\), in the second more than
\(.203\log T_j-16\).

For (W), if \(\log S(N)>.3\log N\), only the second row is possible
and its conclusion follows. Otherwise the constant and the contributions
from 2 and 3 total less than
\(.4066+.21\log2+(70/79)\log3<2\). Dropping the nonnegative weight
and enlarging the simple products to include the small primes gives
\[
 .0429\log N<2+.21\log S(N)+(35/79)\log S(N^2-1).
\]
Use \(\log b>.69,\ \log\epsilon>1\) and
\(\log T_j\ge j\log\epsilon-\log2\) throughout. \(\square\)

## Four recorded products

**Theorem 6 (Primes beyond the recorded limits).**
Use the partial products at the indicated cutoffs from the
[power calculation](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#power-of-two-centers-and-forced-non-wieferich-primes)
and [Pell calculations](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#prime-square-and-prime-cube-consequences).
In each row the last two columns give lower bounds for the number
of distinct new primes exceeding \(B\) and dividing \(M_{W_M}/M\)
under the indicated hypothesis.

| Test | \(B\) | \(w\) | Largest prime \(Q\) of \(M\) | Under (F) | Under (W) |
|---|---:|---:|---:|---:|---:|
| Base two | \(10^9\) | 789 | 999375343 | \(2^{563}\) | \(2^{331}\) |
| \(D=7\) | \(10^8\) | 58 | 99893971 | \(2^{38}\) | \(2^{38}\) |
| \(D=4099215\) | \(10^8\) | 8 | 65753899 | \(2^3\) | \(2^3\) |
| \(D=39028039587479\) | \(10^8\) | 498 | 99680461 | \(2^{411}\) | \(2^{411}\) |

In each case there is a first new prime no larger than \(W_Q\) for
powers and \(T_{RQ}\) for Pell. Under either hypothesis each of these
four tests is unbounded. Here the base-two count starts with the 789
primes through \(10^9\). The six further certified primes are not
added to the input.

*Proof.* Let \(M\) have primes \(q_1<\cdots<q_w=Q\).
In the table \(R=7,1,1\) for the Pell rows. Set \(R=1\) in the power
row. Take a subset \(I\) of the indices below \(w\) with \(q_i\nmid R\).
Set
\[
 J=\{Q\}\cup\{q_i:i\in I\},\qquad j=R\prod_{q\in J}q .
\]
Thus \(j\mid M\). Retain the simple primes of \(W_j\) whose rank
is divisible by **every** \(q\in J\). A prime missed on account of
\(q\) divides \(W_{j/q}\), so the total log mass deleted is at most
\[
 \sum_{q\in J}\log W_{j/q}
 \le j\sum_{q\in J}\frac1q
 \begin{cases}2\log b&\text{for powers},\\
               \log\epsilon&\text{for Pell}.\end{cases}
\]
This needs no payment for the fixed primes of \(R\).
Compare the deletion of all smaller orders in
[Pineda Montoya, Proposition 8.4](https://hexagonmath.org/pdf/2612.06748v1#page=42).
Here only missing primes of \(J\) cause deletion.
By (6) at least one prime remains if the reciprocal sum is at most
\(.116\) in the power row under (F), \(.047\) there under (W), or
\(.200\) in the Pell rows. Every remaining prime exceeds \(Q\)
since its rank is at least \(Q\). Thus lifting from \(j\) to \(M\)
preserves simplicity and Lemma 1 applies. The rank determines \(I\)
by its prime divisors outside \(RQ\), so distinct subsets yield
distinct primes.

Choose the following intervals of indices for \(I\). Each interval
has \(m\) members. The reciprocal sum of the entire interval is
less than twice the budget after subtracting \(1/Q<10^{-7}\).
Consequently at least \(2^{m-1}\) subsets work by pairing each subset
with its complement.

| Test | Allowed indices | \(m\) | Upper bound on the reciprocal sum |
|---|---|---:|---|
| Base two (F) | \(225,\ldots,788\) | 564 | \(\log(788/224)/5.5<.230\) |
| Base two (W) | \(457,\ldots,788\) | 332 | \(\log(788/456)/6<.092\) |
| \(D=7\) | \(19,\ldots,57\) | 39 | \(\log(57/18)/3<.385\) |
| \(D=4099215\) | \(4,\ldots,7\) | 4 | \(1/9+1/11+1/13+1/15<.346\) |
| \(D=39028039587479\) | \(86,\ldots,497\) | 412 | \(\log(497/85)/4.5<.394\) |

Indeed [Rosser and Schoenfeld, Corollary 1, (3.6)](sources/rosser_schoenfeld_1962.pdf)
gives \(\pi(x)<1.25506x/\log x\) for \(x>1\).
For an interval \([l,u]\) with denominator \(c\) in the table,
\(\log(cl)>1.25506c\), so \(q_i>ci\) throughout. Now sum by integration.
The fourth row uses \(q_i\ge2i+1\). The logarithmic roundings
can for example be checked with
\(\log x=2\sum_{j=0}^{k-1}z^{2j+1}/(2j+1)+E_k\),
\(z=(x-1)/(x+1)\), \(0\le E_k\le 2z^{2k+1}/((2k+1)(1-z^2))\)
for \(1\le x\le2\), reducing by powers of two and taking \(k=12\).

The empty subset gives the asserted first-prime bounds. Taking that
subset again at any later cutoff works unchanged with the new largest
prime. Hence none of the four products can stabilize under either
hypothesis. \(\square\)

The [step-one exclusion](ERDOS_137_ODD_CENTERS.md#a-separate-lean-submission-for-step-one)
already implies conditional divergence in all eligible fields. It
does not quantify the number of primes forced in a single continuation.
The four products are now known to diverge by the
[center bound and index certificates](ERDOS_366_NAM_BOUND.md#consequences-for-the-sweeps).
[Direct certificates](ERDOS_366_NAM_BOUND.md#certified-primes-beyond-the-four-cutoffs)
give 6, 9, 21 and 89 new primes respectively, and the four first-prime
bounds, without (F) or (W). This exceeds eight at \(D=4099215\).
The other three exponential counts in Theorem 6 still require (F) or (W).
