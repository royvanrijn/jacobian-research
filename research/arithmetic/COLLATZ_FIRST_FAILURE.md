# How long a first Collatz deadline failure must stay separate

For the shortcut map \(T(x)=x/2\) on evens and \((3x+1)/2\) on
odds, let \(\tau\) be first arrival at 1, possibly infinite. A unit
is a positive integer prime to three. The [integer budget
criterion](COLLATZ_TERMINAL_EXCESS.md) reduces the absence of an
extra unit in the record-free calculation on every unit start to
the deadline
\[
           \tau(z)\le B(z)=\lfloor(90z+32)/29\rfloor
           \qquad(3\nmid z).
\]
Indeed units stay units, the first failure of the original loss
deadline and that of \(B\) coincide, and the budget criterion tests
every suffix. The clock here counts shortcut steps. A first failure
could be a slow *converging* start. It need not be a component
minimum.

Suppose \(b\) is the least failing unit. At the numerical threshold
\(b\ge 20\cdot2^{58}\) we show that **no smaller unit visits its
first 2,670,000,000 steps, even allowing unlimited visitor time**.
Before step 10,370,000,001 a meeting has only three possible pairs
of clock and odd-count differences, and a drop below \(b\) is
impossible. The size threshold follows if we import a reported
first-descent computation. The deductions at and above the threshold
are independent of that computation.

The [earlier finite integer test](COLLATZ_MERGER_TREE.md) compares
actual visitors with gain maximizers when a separation bound holds.
[Weaver, paper 178, Theorems 1–3](https://rstation.ai/problems/collatz/papers/178)
counts starts without any smaller visitor, and
[paper 207, Theorem 1](https://rstation.ai/problems/collatz/papers/207)
studies visitors at the original deadline on lifts. Here we start
with the weaker information that smaller units met their own
deadlines. The missing step is to bound the clock advantage any
such visitor would have to surrender.

## A lower floor on both paths

Write \(K=29/90\), \(q_i(x)\) for the odd count through \(i\)
steps and
\[
 E_i(x)=\sum_{t<i:\,T^t x\ {\rm odd}}\log(1+1/(3T^t x)).
\]
Logs are natural unless indicated. For integer \(H\ge1\) consider
\[
 T^i b=T^j u,\quad 1\le u<b,\quad 3\nmid u,\quad
 0\le i\le H\le B(b)-2,\quad j\ge0.
\]
Put \(L=b-KH\), \(d=i-j\), \(m=q_i(b)-q_j(u)\) and
\(\Lambda=d\log2-m\log3\). We use \(L>0\).

**Lemma (meeting bounds).** Such a meeting requires
\[
  0<b-u<Kd,\qquad
  \Lambda=\log(b/u)+E_i(b)-E_j(u),\qquad
  -\frac{j}{3L}\le\Lambda<\frac{Kd+i/3}{L}.                 \tag{1}
\]
Every state on both segments exceeds \(L\). The same floor holds
on the native segment even in the absence of a visitor.

Indeed the native endpoint is neither 1 nor 2. Hence \(j<\tau(u)\)
as the subsequent orbit from 1 alternates between 1 and 2. Thus
\(\tau(b)=i-j+\tau(u)\), so \(d\ge B(b)-B(u)+1>(b-u)/K\).
Apply this also to any state below \(b\) on either path, as
another unit source with the same endpoint. Its clock difference
is at most \(H\). On the native path alone use a smaller iterate
as its own visitor at time zero. Multiplying the step ratios
proves the identity, and \(\log(b/u)\le (b-u)/u\) gives the bound.
In particular \(d\ge4\). If \(H\le b\), then \(|\Lambda|<1\)
so \(1\le m\le d\), using \(d\ge4\).

**Corollary (two time ranges).** Put
\(\nu=4.054323765,\ \theta=H_2(\log_3 2)\), with \(H_2\) binary
entropy in bits. Use the [all-height estimate, Theorem 1.6](https://aixiv.online/pdf/2612.00003)
\[
           |d\log2-m\log3|\ge\log(4/3)m^{-\nu}
                     \quad(m\ge1,\ d\in\mathbb Z).
\]
There is no meeting through \(H\le b\) if
\(H^{1+\nu}\le b/4\). Further, even for \(H\) approaching the
deadline, as long as \(L\) is sufficiently large, every meeting
requires
\[
        d\gg L^{(1-\theta)/\nu}(1+\log L)^{3/(2\nu)}.         \tag{2}
\]
The latter assertion additionally uses the distinct-state bound
of [Weaver, paper 28 v3, (24)–(25)](https://rstation.ai/problems/collatz/papers/28).
In particular, for any fixed clock difference, meetings are
confined to a bounded number of dates before the deadline or later.

For the first assertion (1) gives \(|\Lambda|<H/b\), since
\((K+1/3)/(1-K)<1\), whereas \(\log(4/3)>1/4\).
For (2), a meeting implies convergence of both orbits and neither
segment repeats a state. Equation (25) bounds the reciprocal sum of
distinct states of any single orbit above \(L\) by
\(O(L^{\theta-1}(1+\log L)^{-3/2})\). Thus
\[
 |\Lambda|\le Kd/L+O(L^{\theta-1}(1+\log L)^{-3/2}).
\]
If \(d\ge\sqrt L\) we are done. Otherwise the first term is absorbed
by the second, so \(|\Lambda|<1\) for large \(L\). As before
\(1\le m\le d\) and the all-height estimate proves (2). In the
last assertion use \(H=i\) and \(L=K(B(b)-i)+O(1)\).
These asymptotic results are separate from all numerical bounds below.

## A finite bound on the accumulated correction

**Lemma (reciprocal sum).** For any \(s\) steps with all states,
including the endpoint, at least \(L\ge10^9\),
\[
                  E_s\le (Cs+265)/L,\qquad C=0.152 .          \tag{3}
\]
This holds with repetitions allowed.

Let \(S_o,S_e\) be the sums of \(1/x\) over odd and even inputs.
On an odd step \(1/x-1/T(x)\ge1/(3x)\), and on an even step
this difference is \(-1/x\). Thus
\(E_s\le S_o/3\le(S_o+S_e+1/L)/4\).
To control the sum over all dates use the phases of
\(\log(x/L)\) modulo \(a=\log3\). At each step the phase changes
by \(-\log2\) plus the odd correction if applicable.

In each block of \(n=1054\) inputs the phases therefore equal a
translated full grid of spacing \(a/n\), with each point advanced
by an amount between 0 and \(\epsilon=1/20000\). Indeed
\(\gcd(665,n)=1\) and
\[
             0<665a-n\log2<\epsilon-n/(3\cdot10^9).
\]
Here the grid step is \(-665a/n\). To handle wraparound, first
advance the whole grid by \(\epsilon\). The actual phase is this
new phase minus some \(v\in[0,\epsilon]\), modulo \(a\).
If \(r\in[0,a)\) is the new phase then \(L/x\le e^\epsilon e^{-r}\),
also when subtracting \(v\) wraps around. Sorting the grid bounds
the block sum of \(L/x\) by
\[
             e^\epsilon\frac{1-e^{-a}}{1-e^{-a/n}}<4Cn .
\]
An incomplete block costs at most \(n\), proving (3).
The [checker](verify_collatz_first_failure.py) verifies the
inequalities using rational enclosures for the logs,
\(e^\epsilon\le1/(1-\epsilon)\) and \(1-e^{-x}\ge x-x^2/2\).

## A single direction for all early meetings

**Theorem (restricted clock differences).** Assume \(b\ge M=20\cdot
2^{58}\). Set
\[
 H=10\,370\,000\,000,\quad U=2\,670\,000\,000,\qquad
 (Q,P)=(630\,138\,897,\ 397\,573\,379).
\]
Every meeting as in (1) through \(H\) satisfies
\[
                   (d,m)=t(Q,P),\qquad i>tU,\quad
                    t\in\{1,2,3\}.                           \tag{4}
\]
In particular there is no smaller unit visitor through \(U\).
Through \(H\) the native orbit stays at or above \(b\) without
any repetition. These statements require neither the all-height
estimate nor orbit sparsity.

Write \(\delta=Q\log2-P\log3,\ L_0=M-KH\).
The following strict inequalities are certified by the checker:
\[
\begin{split}
 \delta L_0 &>Q\max(K,C),\\
 H\delta+265Q/L_0 &<\log3,\qquad
 Q(CH+265)/L_0<\log3,\\
 \delta L_0-KQ &> CU+265 .
\end{split}                                                    \tag{5}
\]
By (1) and (3),
\[
 -(C(i-d)+265)/L_0\le \Lambda\le(Kd+Ci+265)/L_0.
\]
Use the **signed** determinant
\[
       (Qm-dP)\log3=d\delta-Q\Lambda.
\]
Its upper bound is \(H\delta+265Q/L_0\) since
\(d\le i\) and \(\delta>QC/L_0\). Its lower bound is
\(-Q(CH+265)/L_0\) since \(\delta>QK/L_0\).
Thus the integer determinant vanishes. Coprimality gives the
positive multiple \(t\), and then
\(t(\delta L_0-KQ)\le Ci+265\). This forces \(i>tU\).
Since \(H<4U\) this proves (4).

A drop would give a meeting with \(j=0\), hence \(i=tQ<tU\).
For a repetition take the segment from a state back to itself,
of length \(d>0\) and odd count \(m\). Then
\(0\le\Lambda=E_d\le(Cd+265)/L_0\) on this segment. The same
determinant bounds force \((d,m)=t(Q,P)\), contradicting
\(t\delta L_0\le CtQ+265\) by (5) and \(U>Q\).
Thus even if the failure is nonarrival, its first \(H+1\)
states are distinct.

## How the size threshold enters

**Proposition (first descents suffice).** Exact iteration excludes
\(b\le10^6\). If the first strict descent of every start
\(2\le z<M\) takes at most 1005 shortcut steps, then \(b\ge M\).

The small check builds \(\tau(z)\) in increasing order by adding
the first descent time to the stored time of the smaller iterate.
For \(10^6<b<M\), a descent through \(h=1005\) would give a
meeting with \(j=0,\ 1\le d\le h\). By (1),
\[
 |\Lambda|<(K+1/3)h/(10^6-Kh)<1/1000 .
\]
But \(1054m-665d\ne0\) by coprimality, so
\[
 |\Lambda|\ge\frac{\log3-h|1054\log2-665\log3|}{1054}
                  >1/1000 .
\]
A descent lands on a unit, as required. This argument would not
follow from a verification of eventual convergence alone.

The finite input here is the **first strict descent** record
table in [Oliveira e Silva's computation](https://sweet.ua.pt/tos/3x_plus_1.html),
under Computational results. The [linked table](https://sweet.ua.pt/tos/3x_plus_1/t1.txt.gz)
uses the same shortcut map and reports all records below \(M\).
The final row gives 1005 at 2602714556700227743. The checker
verifies this individual trajectory, not exhaustiveness of the
reported search. We take that as a separate computational input.
The compressed file inspected on 14 December 2026 has SHA-256
`b2ebd4f2118042ea47d0b4a417037ea4e7186620c73e87c7bf91ffa217e1b8bd`.

## A finite sieve and an obstruction to extending it

**Proposition (unit residue sieve).** For \(b\ge M\) the four
classes modulo 36 of the linear deadline theorem reduce to at most
41,292 residue classes modulo \(2^{12}3^6=2,985,984\).

Take the least \(x\ge M\) in each class and \(h=12\).
A drop by this date excludes the class when its affine slope is
at most one. For the direct screen the checker uses the low
representative \(r=x\bmod2^h\). If \(T^i r<r\) then the gain is
strictly below one, since the additive constant is nonnegative.
All positive lifts then drop by date \(i\).

For the remaining classes let \(k=q_h(x)\). Try inverses of
\(T^h x\) having \(j\le k+5\) odd inverses, total length \(d\)
and relative slope
\[
                          D=2^{d-h}3^{k-j}\le1 .
\]
A unit inverse source \(v<x\) excludes the class by (4).
Indeed increasing \(x\) by the period increases the endpoint by
\(3^{k+6}\) and this source by \(D\) times the period.
All intermediate inverse divisions stay legal and the source
stays a unit. Thus the strict comparison persists.

In reverse order try doublings and \(v\mapsto(2v-1)/3\).
For the latter require \(v\bmod9\in\{2,8\}\). A multiple of
three cannot lead back to a unit. With \(l\) odd inverses left
one can stop at \(D(2/3)^l>1\), since even the best remaining
slope is too large. Final doublings alone cannot win if the
current comparison fails. This gives a finite exact enumeration
for this test. Of 331,776 entering classes, 258,552 fail the
direct screen. The final counts for residues \(7,19,23,31\)
modulo 36 are respectively 12,960, 12,000, 12,012 and 4,320.
This is a count of classes passing the test, not a probability
that a failure exists.

**Proposition (protected progressions).** For every \(h\ge2,\ a\ge1\)
the entire progression
\[
                 b\equiv-1\bmod2^h,\qquad b\equiv1\bmod3^a
\]
survives a search at date \(h\) allowing up to \(a\) odd steps
beyond the native count. This even holds without requiring the
visitor to be a unit and without a clock or slope bound.

Here is the signed comparison from the [long delay
argument](COLLATZ_LONG_DELAYS.md) in this setting.
The first \(h\) letters are odd, so \(T^h b+1=(3/2)^h(b+1)\).
Any smaller source reaching \(T^h b\) must use more than \(h\)
odd steps by the upper growth bound in shifted coordinates.
Reverse up to and including the \(h\)-th odd inverse, with \(f\)
doublings. The same divisions are legal at \(-1\) since the
starting difference is divisible by \(3^h\). The reference value
ends at \(-R\), with \(R\) odd and \(1\le R\le2^f\), since odd
inverses never increase the magnitude of a negative integer.
The actual value there is
\[
           V=2^f(b+1)-R=V_0+2^f(b-1),\qquad V_0=2^{f+1}-R .
\]
Thus \(V_0\) is odd and lies in \([2^f,2^{f+1})\). If the
remaining \(w\) inverses contain \(i\le a\) odd inverses, they
are legal also at \(V_0\). Writing \(s\ge1\) for the resulting
reference source, the visitor is
\(s+2^{f+w}3^{-i}(b-1)<b\), so \(2^{f+w}<3^i\).
Forward growth gives \(s\le2^w V_0/3^i<2\). Hence \(s=1\).
Its only odd orbit value is 1, forcing \(V_0=1,\ f=0\).
A return to 1 has gain at most one, a contradiction.
Earlier witnesses with the same bound on excess odd steps would
extend to date \(h\). This leaves searches with unrestricted
odd count, or with depth depending on the actual input, open.

## Reproduction

Run `python3 research/arithmetic/verify_collatz_first_failure.py`
from the repository root with assertions enabled. On Python 3.12.3
the longest time through one million was 329. The bounds in (5)
give \((\delta L_0-KQ-265)/C>2,678,297,030\).
The checker uses 48 terms of the inverse hyperbolic tangent
series at \(1/3,1/2\) and a geometric tail for each logarithm.
It compares the pruned search to full inverse trees at unit
starts from 2 through 512 and dates 1 through 6 with two extra
odd steps, then checks 66 protected examples and the class counts.
The full-tree comparison needs only length \(h+3\), since
\(2^{d-h}\le3^2\). No orbit of billions of steps is being
simulated. The numerical separation is a consequence of the
rational bounds and the first-failure hypothesis.
