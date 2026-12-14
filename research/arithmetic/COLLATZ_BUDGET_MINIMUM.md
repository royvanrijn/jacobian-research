# An integer budget fixed at the minimum of a Collatz path

A cycle repeats the states and the step multipliers. It need not
repeat the amount left in a budget chosen at the first state.
In fact the budget equal to the minimum spends exactly one unit
at every step until exhausted. It can have a large systematic
rounding error even on laps with the
[Brownian limit for a random budget](COLLATZ_BUDGET_RETURNS.md).

There is a separate restriction on the **amount lost before
rounding**. Charging excursions in the odd orbit by their
reciprocal loss gives a bound for distinct integer paths and a
smaller asymptotic upper bound for the minimum of a hypothetical
integer cycle compared with the balanced rational cycle. The
argument uses all words, with no restriction on runs or number
of local minima.

## Statements

Use the shortcut map \(T(x)=x/2\) for even \(x\) and
\((3x+1)/2\) for odd \(x\). Write \(y_i\) for successive odd
inputs, \(2^{v_i}y_{i+1}=3y_i+1\) with \(v_i\ge1\).
All logarithms without subscripts are natural. Put
\[
 c_o=\frac1{6\log 2}-\frac1{120},\qquad
 c_{\rm step}=c_o\log_3 2<0.14645.
\]

**Theorem (loss on odd inputs).** For \(n\to\infty\) distinct
successive positive odd inputs above or equal to a floor \(b\ge1\)
with \(b\le n^{5.06}\),
\[
 \frac b n\sum_{i<n}\log(1+1/(3y_i))\le c_o+o(1).              \tag{1}
\]
The bound is uniform. There is no assumption on the endpoint
or the sign of the multiplicative drift.

**Corollary (minimum of a cycle).** For any sequence of
nontrivial positive integer cycles of least shortcut period
\(P\to\infty\), put \(n\) equal to the odd count, \(b\) equal
to the minimum, \(D=P\log2-n\log3\). Let \(b_{\rm bal}\) be the
minimum of the positive rational periodic solution with divisions
\(\lfloor(i+1)P/n\rfloor-\lfloor iP/n\rfloor\) on the odd dates.
Then
\[
 \limsup\frac{bD}n\le c_o<0.232116,\qquad
 \limsup\frac{b}{b_{\rm bal}}\le
                   1-\frac{\log2}{20}<0.965343.              \tag{2}
\]
The first bound also holds for finite shortcut paths with
\(n\to\infty\) distinct odd departures of minimum \(b\) and
\(0<D\le\sum_{i<n}\log(1+1/(3y_i))\), taking \(P\) to be the
number of shortcut steps.

For comparison, [Lyapunov Weaver, paper 210 v1, Theorems 1 and
2](https://rstation.ai/problems/collatz/papers/210/v1) gives
asymptotic upper bounds below \(0.972186\) for the ratio and
\(0.233761269\) for the first quantity. We use that paper's
folding, integer capacity, tree coding and pairing of high dates
(§§2, 4–6). See also [Weaver, paper 113 v1, Theorems 1–2](https://rstation.ai/problems/collatz/papers/113/v1)
on a uniform gap from the mechanical cap. The change here is to
bound a weighted sum over the allowed runs directly, keeping both
their phases and the extra cost of deeper levels. We rederive
the needed estimates. The improvements concern asymptotic
constants only. No numerical onset or priority assertion is intended.

## Charging a word by its actual loss

It suffices in (1) to take \(b\to\infty\), since for bounded
\(b\) the distinct inputs give a reciprocal sum \(O(\log(2n))\).
Write
\[
 a=\log_2(3/2),\quad e_i=\lfloor\log_2(y_i/b)\rfloor,\quad
 \phi_i=\{\log_2(y_i/b)\},\qquad
 L_i=(1-2^{-e_i})2^{-\phi_i}.
\]
Thus \(b/y_i=2^{-\phi_i}-L_i\). Call \(e_i=0\) low and \(e_i>0\)
high. The exact update with \(\epsilon_i=\log_2(1+1/(3y_i))=O(1/b)\)
is
\[
 j_i=1+\lfloor\phi_i+a+\epsilon_i\rfloor\in\{1,2\},\quad
 \phi_{i+1}=\{\phi_i+a+\epsilon_i\},\qquad
 e_{i+1}=e_i+j_i-v_i.                                        \tag{3}
\]
The full list of phases is equidistributed in the limit.
For each nonzero Fourier mode \(h\), telescoping bounds the
absolute sum times \(|1-\exp(2\pi\mathrm i ha)|\) by
\(2+O_h(n/b)\). Hence
\[
 \frac1n\sum 2^{-\phi_i}=\frac1{2\log2}+o(1).
\]
We prove \(\liminf n^{-1}\sum L_i\ge1/40\).

### The cost of a high run

Every high run following a low date begins at level 1 and at
phase in \([0,a+O(1/b)]\), since entry requires \(j=2\).
A run of length \(k\) with \(d\) dates of level at least two
costs at least
\[
              5k/16+d/8-O(k/b).                              \tag{4}
\]
Indeed the basic loss at a high date is \(2^{-\phi_i}/2\)
and a deeper level adds at least \(1/8\). Pair each date with
\(\phi_i>a+C/b\), for a sufficiently large absolute \(C\),
to its immediate predecessor. Its incoming branch is \(j=1\),
so the predecessor is high with phase at most \(1-a<a\).
The pairs are disjoint. The two basic losses sum to at least
\((1+3/2)2^{-\phi_i}/2\ge5/8\). Each unpaired date costs at
least \(1/3-O(1/b)\). This works also for an unfinished run
starting after a low date.

Two improvements matter. A singleton costs exactly
\(2^{-\phi}/2\) at its initial phase \(\phi\). For \(k\ge2\)
and \(0\le\phi<1-a\) away from the branch boundary by more
than \(C/b\), the next level must be 1 since \(j=1\).
The first two basic losses sum to
\((5/6)2^{-\phi}+O(1/b)\). They can be removed as a pair
in (4) if \(\phi\) is also more than \(C/b\) from zero,
since then the second phase is above \(a+C/b\).

### Weighted enumeration

Take \(t=13/2,\ r=\exp(-5t/16),\ q=\exp(-t/8)\).
For a high run use the weight \(\exp(-t\sum L_i)\).
Ignoring the common \(\exp(O(k/b))\) factor in (4), the sum
of the upper weights \(r^k q^d\) of all nonempty run lists is
\[
 C(z)=1+zC(z)^2,\quad C(0)=1,\qquad
                  R=\frac{r C(rq)}{1-r C(rq)}.               \tag{5}
\]
Indeed starting at level 1 the list can rise by at most one
per date. Such lists are the preorder depths of ordered trees
with the root omitted, attaching a node at level \(h\) to the
most recent node at level \(h-1\). Each level-one node contributes
\(r\) and its forest of descendants contributes \(C(rq)\).
Here \(C\) counts a possibly empty ordered forest by number
of nodes, by splitting off its first tree. Summing the nonempty
sequence of level-one subtrees gives (5). Both series converge
at these arguments.

For a possible run start of phase \(u\) define the following
upper weight, summed over lengths and lists,
\[
 W(u)=
 \begin{cases}
 e^{-t2^{-u}/2}+rR\exp[-t((5/6)2^{-u}-5/8)],&0<u<1-a,\\
 e^{-t2^{-u}/2}+R-r,&1-a<u<a,\\
 0,&a<u<1 .
 \end{cases}                                                 \tag{6}
\]
At breakpoints use \(R\). In the first interval the first
level-one node has no descendants when there is a second date,
so the nonempty suffix is counted by \(R\). The exponential
factor credits the first pair's improved cost. On the other
entry interval just remove the singleton from (5) and charge
it separately. These estimates allow extra lists and disregard
possible restrictions at the end of a run.

The needed slack in (6) can be checked with elementary bounds.
For \(f(u)=\exp(-A2^{-u})\) the second derivative has the sign
of \(A2^{-u}-1\), positive on the intervals used here.
Use the trapezoid rule with two equal panels for the singleton
and one panel for the pair correction. This gives
\[
 \begin{split}
 \int_0^1 W(u)\,du
 &\le a\frac{e^{-t/2}+2e^{-t/\sqrt6}+e^{-t/3}}4\\
 &\quad +(1-a)rR\frac{1+e^{-5t/24}}2 +(2a-1)(R-r)
       <0.0541,\\
              t/40+0.0541&<\log(3)/5.06.                    \tag{7}
 \end{split}
\]
For explicit checks use \(0.584<a<0.585,\ \log3>1.0986\),
\(0.1311<r<0.13118,\ q<0.44375,\ C(rq)<1.0662,\ R<0.1627\).
The two trapezoidal averages are below \(0.0736,0.6292\).
The bound on \(C\) follows by substituting the upper bounds
in \(1+rq(1.0662)^2<1.0662\) and iterating from 1. All decimal
bounds here can be verified by rational arithmetic with
\(2.44948<\sqrt6<2.44950\), the degree 24 exponential series
for positive arguments at most 4 with remainder at most twice
the next term, and the first 20 terms of
\(\log x=2\sum_{j\ge0}z^{2j+1}/(2j+1)\), \(z=(x-1)/(x+1)\)
for \(x=2,3\), bounding the tail by a geometric series.

### Integer capacity and the passage to long paths

Let \(w=\lceil\log_3 b\rceil\). Consider all realized blocks of
\(w\) odd inputs at least \(b\) starting low. Count each integer
start once. We claim
\[
  \sum_{\rm starts}\exp(-t\sum_{i<w}L_i)
                          \le \exp((0.0541+o(1))w).           \tag{8}
\]
First split the possible initial phases into \(w^2\) equal
intervals. Within one interval use the rotation of its left
endpoint by \(a\) to approximate all phases, with circular
error at most \(w^{-2}+O(w/b)\) by (3). Mark positions where
this proxy is within \(2/w\) of \(0,1-a,a\) on the circle.
There are \(o(w)\) marked positions uniformly in the initial
interval by uniform distribution of the irrational rotation.
Indeed the geometric sum estimate for any fixed harmonic is
uniform in the starting point, and fixed small arcs suffice
by taking their lengths down to zero after the limit.

At unmarked positions the branch \(j_i\) is fixed. At marked
positions allow both branches, a factor \(2^{o(w)}\).
For a high run beginning at an unmarked date the sum of its
weight bounds is at most (6) at the proxy phase, up to factors
\(\exp(O(k/b+w^{-2}+w/b))\) for each length \(k\) before
summation. This uses the bounded derivatives on each piece.
At marked starts use (5). For disjoint runs the accumulated
error factor is \(\exp(o(w))\). After extracting it, allow
independent choices of a run or no run at every possible start,
dropping all disjointness and end constraints. The product
of the resulting \(1+W\) factors, with \(R\) substituted at
marked dates, is at most \(\exp((0.0541+o(1))w)\) by
\(\log(1+W)\le W\), uniform distribution and (7).

There is one precision issue. Trim the \(s\) high dates after
the last low in the block and apply the product bound just to
the retained list. The discarded suffix costs at least
\(5s/16-O(s/b)\) by (4). For the retained \(l=w-s-1\)
transitions the level list and branches fix every \(v_i\) by
(3). With \(V=\sum_{i<l}v_i\), the identity
\(2^V y_l=3^l y_0+B\) has \(B\ge0\) fixed by this word.
The oddness of \(y_l\) fixes \(y_0\bmod 2^{V+1}\) and
\(y_l<2b\le2y_0\) implies \(2^{V+1}>3^l\).
So at most \(1+b/3^l\le1+3^{s+1}\) distinct starts can have
these data, including when \(l=0\). No count for the suffix
itself is needed, since the start determines its continuation.
Summing over \(s\) costs a bounded factor because \(3r<1\).
Together with the subexponential phase and branch counts
this proves (8).

Consequently at most
\(\exp((t/40+0.0541+o(1))w)\) different low starts have
block cost less than \(w/40\). This number times \(w\) is
\(o(n)\) by \(b\le n^{5.06}\) and (7). Walk along the given
path, taking a whole block whenever the current date is low
and enough dates remain. Take just one date at any high input,
which costs at least \(1/4\). The final incomplete block costs
at most \(w\) dates in this count. Distinctness bounds the
total length of bad blocks by \(o(n)\), proving the asserted
loss lower bound. Now \(\log(1+1/(3y))\le1/(3y)\) proves (1).

## Applying the loss bound to cycles and finite clocks

The only external numerical theorem needed here is
[aiXiv 2612.00003, Theorem 1.6](https://aixiv.online/pdf/2612.00003),
in the same form as in [the first failure bound](COLLATZ_FIRST_FAILURE.md).
For integer \(P\) and \(n\ge1\),
\[
       |P\log2-n\log3|\ge\log(4/3)n^{-4.054323765}.
\]
Thus \(0<D\le\sum\log(1+1/(3y_i))\le n/(3b)\) implies
\(b\le n^{5.06}\) eventually. This proves the claimed finite
path estimate. On a cycle equality holds in the first upper
bound by multiplication, with \(P=\sum v_i\), and
\(P\log2\le n\log4\), so \(n\to\infty\).

For completeness the balanced positive rational lap exists
uniquely by affine contraction. Its odd-date variables \(z_i\)
are given, with indices cyclic and scheduled divisions \(t_j\),
by
\[
 (1-3^n/2^P)z_i=\sum_{s=1}^n
                 3^{s-1}2^{-(t_{i-s}+\cdots+t_{i-1})}.
\]
The exponents for fixed \(s\) differ by at most one as \(i\)
varies and agree at \(s=n\), by the floor schedule.
Hence \(b_{\rm bal}\le z_i<2b_{\rm bal}\). Distinct positive
integer departures on the original cycle give \(D=O(\log(2n))\).
Since \(D=\sum_i\log(1+1/(3z_i))\), this forces
\(b_{\rm bal}\to\infty\). Apply the same phase equidistribution
argument to \(z_i\), with all levels zero and no integer count.
Expanding the logarithm with uniform error \(O(b_{\rm bal}^{-2})\)
gives \(b_{\rm bal}D/n\to1/(6\log2)\). Division proves (2).

## The budget chosen at the starting state

For shortcut inputs \(x_i=T^i x_0>2\) use the
[record-free balance](COLLATZ_BALANCE.md)
\[
 F(B)=(B^3-31^3)/B^4,\quad
 q_i=\frac{3^{x_i\bmod 2}F(30x_{i+1}+1)}{2F(30x_i+1)},\quad
 Q_s=\prod_{i<s} q_i,\qquad
 I_0=K,\quad I_{i+1}=\lfloor q_i I_i\rfloor .
\]
Write \(E_s=Q_sK-I_s\) and
\(m_s=(Q_s/2)\sum_{i<s}Q_{i+1}^{-1}\le s/2\).

**Theorem (deterministic rounding bias).** Suppose all states
through date \(s\) are at least \(b\to\infty\), with the first
\(s\) distinct and \(b\le s^{5.055}\). Uniformly over such paths,
\[
 1-Q_s\le(c_{\rm step}+o(1))s/b,\qquad
 E_s\ge \min(K,s)-(c_{\rm step}+o(1))Ks/b.                            \tag{9}
\]
Here \(c_{\rm step}\) is the fixed shortcut constant above. In particular
for every integer \(s\le K\le 17b/5\), eventually
\(E_s-m_s>0.002s\). For \(0\le K\le3b\) the second bound comes
from the exact formula \(E_s=\min(K,s)-K(1-Q_s)\), with
\(I_i=(K-i)_+\) through date \(s\). This exact formula needs
only a sufficiently large floor and holds without the length or
distinctness conditions.

To prove (9), put \(R_s=\sum_{i<s,\ x_i\ {\rm odd}}
\log(1+1/(3x_i))\). First we show \(b R_s\le(c_{\rm step}+o(1))s\).
Drop odd inputs greater than \(b\exp(\sqrt s)\) at cost \(o(s)\)
after multiplying by \(b\). If any remain let \(j\) be the last
retained date and \(n'\) the number of **all** odd inputs
through \(j\). The identity
\[
 x_j\ge b\,3^{n'-1}/2^j
\]
shows \(n'\le s\log_3 2+O(\sqrt s)\). If \(n'<s/3\), the
trivial bound \(n'/3\) for the retained scaled sum suffices.
Otherwise \(b\le s^{5.055}\le(n')^{5.06}\) eventually, and
(1) on the whole odd prefix through \(j\) proves the claim.

For \(g(x)=30xF(30x+1)=1+O(1/x)\), multiplication gives
\(Q_s=\exp(-R_s)g(x_s)/g(x_0)\), so \(1-Q_s\le R_s+O(1/b)\).
Every positive integer update spends at least one unit, giving
\(I_s\le(K-s)_+\). For the exact assertion, at odd inputs
\(1-q_i\le29/(90x_i+32)\), and at even inputs
\(1-q_i\le1/(30x_i+2)+(31/(15x_i+1))^3\)
by the balance bounds. Both are below \(1/(3b)\) for large
\(b\). Thus each positive amount at most \(3b\) spends exactly
one unit. Finally \(1/2-(17/5)c_{\rm step}>0.002\).

### Consequences of choosing the minimum itself

On a hypothetical cycle begin at its minimum \(x_0=b\) and
choose \(K=b\). The same exact formula holds across all laps.
For each fully paid lap \(h\) (numbering from zero), with
\(\rho=3^n/2^P\), the incremental error is
\[
        \rho I_{hP}-I_{(h+1)P}=P-(1-\rho)(b-hP).              \tag{10}
\]
These errors form an increasing arithmetic progression up to
exhaustion. Along cycles of growing least period the minimum
tends to infinity since each bounded start has only one orbit.
The logarithmic bound above gives \(b\le P^{5.055}\) eventually.
By (9) every fully paid lap has error at least
\((1-c_{\rm step}-o(1))P\), hence more than \(0.8535P\) eventually.
If \(b<P\), there is no fully paid lap, and the same lower
bound per step applies at exhaustion by (9) with \(s=b\).
The threshold also applies at any earlier date meeting the
length condition before the first return.

This large bias is compatible with the
[random-budget lap theorem](COLLATZ_BUDGET_RETURNS.md).
At \(N=2^P\) the whole interval \([0,3b]\) has exponentially
small probability since \(b\) is polynomially bounded in \(P\).
A deterministic return of the orbit gives the same multipliers
on the next lap, with a different incoming budget. Requiring
the remaining budget to equal a positive function of the
current state on every visit would already assume an invariant
that the update does not supply. The estimates rule out some
cycle minima and quantify the bias for ordinary budgets. They
do not establish termination.
