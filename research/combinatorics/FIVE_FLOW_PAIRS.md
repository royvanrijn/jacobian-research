# Five-flows from pairings of odd cycles

Let \(G\) be a connected bridgeless loopless cubic multigraph and
let \(F\) be a spanning 2-factor with \(2m\) odd cycles, \(m\ge2\).
A cyclic cut has a cycle on both sides. Write \(\lambda_c\) for the
minimum size of such a cut. Put \(K=5m-4\). All logarithms are natural.

**Theorem 1 (connectivity bound).** Any of the following conditions
suffices for a nowhere-zero five-flow.

* The cyclic connectivity satisfies
  \[
       \lambda_c>K-\frac{m-1}{2}+\sqrt{(m-1)\log m}.                 \tag{1}
  \]
* For a row of the table, \(m\) is at least the indicated minimum
  and \(\lambda_c\ge K-d\).

| Minimum \(m\) | \(d\) | Sufficient connectivity |
| ---: | ---: | ---: |
| 14 | 2 | \(5m-6\) |
| 17 | 3 | \(5m-7\) |
| 22 | 4 | \(5m-8\) |
| 25 | 5 | \(5m-9\) |
| 28 | 6 | \(5m-10\) |

In both statements one may replace \(\lambda_c\) by the minimum
size of a cut separating two whole odd cycles of \(F\).
Given \(F\), a flow under these hypotheses can be found in
polynomial time. The proof of (1) is analytic. The table uses an
exact finite calculation over integer partitions and an analytic tail.

For a factor with the fewest odd cycles the oddness is \(\omega=2m\). The right side
of (1) is \(9\omega/4-7/2+\sqrt{(\omega/2-1)\log(\omega/2)}\).
[Steffen, Theorems 1 and 2](https://arxiv.org/pdf/math/0607077v2#page=2)
gives \(5\omega/2-3\) for cyclic connectivity and for the best
odd-cycle separation bound among minimum factors. The
[four-cut argument](FIVE_FLOW_SIGNS.md#four-cuts-at-one-less-connectivity)
gives \(5m-5\) for cyclic connectivity when \(m\ge3\).
For example at oddness 200, (1) suffices at 468, compared with
497 and 495 respectively. The table first improves the four-cut
threshold at oddness 28.

We use the alternating paths of the flow partition method. See
[Mazzuoccolo and Steffen, Lemmas 2.3 and 2.4](https://arxiv.org/pdf/1412.5398#page=4).
There are exponentially many sign choices. The point of the proof
is to cover all failures by just \(m\) events. Each event concerns
how often a random sign choice separates the ends of a fixed
matching. This argument also treats failures below the range in
which all the marks on one side must have the same sign.

## A separated pair in each failed cut

Use the [sign construction and routing test](FIVE_FLOW_SIGNS.md#from-signs-to-flows).
Here is the notation. Mark one vertex on each odd cycle of \(F\).
Let \(M\) be the perfect matching outside \(F\), and take a matching
\(N\) in \(F\) covering all vertices except the marks. Put
\(R=E(F)\setminus N\). In \(H=M\cup N\) there are \(q\) even
cycles and \(m\) paths of odd length. The paths pair the marks by
a matching \(P\). Give vertices alternating signs \(b_v=\pm1\)
on each component. A choice \(x\) of path signs specifies which
end of each pair is positive. Write \(A_x\) for the positive marks.
There are \(2^m\) choices of \(x\) and \(2^q\) independent choices
on the cycles.

For a set \(S\), let \(\delta(S)\) be its edge cut.
A failure means
\[
                        5b(S)>3|\delta(S)|                           \tag{2}
\]
for some vertex set \(S\), where \(b(S)=\sum_{v\in S}b_v\).
In the absence of a failure, the integral routing proof at the
link above gives a nowhere-zero word modulo five, with distinct
words for distinct passing sign choices. Use
[rounding](FIVE_FLOW.md#counting-and-lifting) for an integer flow.

For each pair \(i\) of \(P\), write \(C_i,D_i\) for the two odd
cycles carrying its ends. Prepare two multigraphs on \(V(G)\)
by taking the following numbers of copies of each edge.

| Graph | \(M\) | \(N\) | \(R\) | \(p\) | \(B_p\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(J_5\) | 1 | 1 | 6 | 5 | \(5m-4\) |
| \(J_3\) | 1 | 0 | 3 | 3 | \(3m-2\) |

The odd-degree vertices of either graph are exactly the marks.
Indeed \(R\) has degree two at a mark and one elsewhere.

**Lemma 2 (separated pair).** For a failure (2) put
\(t=|A_x\mathbin{\triangle}(S\cap V(P))|\), where \(V(P)\)
is the set of marks. At least \(1+t\) pairs have both cycles
intact. For at least one index \(i\) the cycles \(C_i,D_i\) lie
intact on opposite sides of the cut, with the positive end in \(S\). In both graphs,
\[
                     |\delta_{J_p}(S)|\le B_p-pt.                   \tag{3}
\]

**Proof.** Write \(k=|\delta(S)|,\ b=b(S)\), and let \(l=m-t\)
be the signed sum on the marks in \(S\). Write \(r\) for the
number of crossing \(R\)-edges and \(u,v\) for the numbers of
crossing edges of \(M,N\), respectively, with negative end in
\(S\). Internal matching edges cancel, so
\[
 k_M=b+2u,\quad k_N=b-l+2v,\quad
 a:=2b-k=l-r-2u-2v .
\]
By (2), \(b<3a\), and cubicity gives \(b\equiv k\equiv a\bmod 2\).
Thus \(0<b\le3a-2\), and \(k\le5a-4\). Now
\[
 k+5r\le5l-4,\qquad
 k_M+3r\le3l-2-4u-6v\le3l-2,
\]
giving (3).

Each split cycle of \(F\) uses at least two cut edges outside
\(M\). Thus at most \((k-b)/2=(b-a)/2\le a-1\) cycles of \(F\)
are split, since \(k_M\ge b\). Each split odd cycle spoils at
most one pair, so at least \(m-a+1\ge1+t\) pairs have both
cycles intact. At most \(t\) pairs contain a mark whose membership
disagrees with its sign. Call any remaining intact pair good.
There is at least one and its marks have opposite signs. \(\square\)

## Removing fixed paths

For each \(i\) choose either graph \(J_{p_i}\). Identify the
vertices of \(C_i\) to a source and those of \(D_i\) to a sink,
discarding loops. This identification is of vertex sets even if
some factor edges have multiplicity zero. Choose \(L_i\) edge-disjoint
source-to-sink paths, independently of \(x\). The maximum available
\(L_i\) is the minimum cut separating the two whole cycles in
this multigraph. This follows by unit augmentation, just as
in the routing test. Use both directions of each edge with unit
capacity, cancel opposite uses, and decompose the integral flow
into paths after discarding cycles.

Delete the chosen paths. Interior visits change degrees by even
amounts. Both identified vertices started odd, since each cycle
contains one mark. Thus the remaining odd vertices correspond to
all marks if \(L_i\) is even and to the marks other than pair
\(i\) if \(L_i\) is odd. Pair these odd vertices by edge-disjoint
trails in the remainder. For instance, successively remove a path
between two odd vertices in one component. The number of odd
vertices in each component stays even. Denote the resulting
matching on marks by \(Q_i\), and put
\[
       n_i=m-(L_i\bmod 2),\qquad d_i=B_{p_i}-L_i,\qquad
       Z_i(x)=|\delta_{Q_i}(A_x)|.
\]
Crucially \(P\) restricts to a perfect matching of the same
\(2n_i\) marks. Fix all paths and pairings before choosing signs.
Different indices may reuse edges.

**Theorem 3 (pairing certificate).** Every failure satisfies
\[
                    Z_i(x)\le d_i-(p_i-1)t                          \tag{4}
\]
for at least one \(i\). In particular, if \(Z_i(x)>d_i\) for
all \(i\), the choice passes for every assignment on the even
cycles of \(H\).

**Proof.** Use a good pair from Lemma 2. Its cut survives the
identifications. All \(L_i\) paths cross, and each residual
trail whose ends are separated crosses again on unused edges.
Changing the membership of \(t\) marks can change a matching cut
by at most \(t\). Hence
\[
        L_i+Z_i(x)-t\le|\delta_{J_{p_i}}(S)|\le B_{p_i}-p_it .
\]
This is (4). \(\square\)

The same proof allows several choices of paths or either graph
at a given index. In that case a good index must satisfy (4)
for **all** its choices. One certificate per index suffices below.

## Counting the exceptional signs

Choose the path signs independently and uniformly. Let
\(\pi_i\) be the partition of \(n_i\) given by half the cycle
lengths of \(P\cup Q_i\) on their common marks, counting parallel
edges separately. Write
\[
 P_j(z)=\frac{(1+z)^j+(-1)^j(1-z)^j}{2^j},\quad
 U(\pi,d)=\sum_{0\le h\le d}[z^h]\prod_{j\in\pi}P_j(z).             \tag{5}
\]
Parts are counted with multiplicity. For negative \(d\) the sum
is zero.

**Theorem 4 (count and construction).** With one fixed certificate
per index and \(U_i=U(\pi_i,d_i)\),
\[
                F_G(5)\ge2^{m+q}\left(1-\sum_i U_i\right).          \tag{6}
\]
If the sum is below one, a passing choice can be found in
polynomial time. The right side divided by \(5^\beta\), with
\(\beta=|E|-|V|+1\), bounds the
[relative prime density](FIVE_FLOW.md#the-arithmetic-readings)
from below.

**Proof.** On an alternating cycle with \(j\) pairs of each kind
the signs change on every \(P\)-edge. Thus the number of changes
on the \(Q_i\)-edges has parity \(j\). Conversely any subset
of those edges with this parity specifies exactly two assignments,
by choosing the first sign and going round the cycle. This
includes \(j=1\). Distinct components use independent signs.
So (5) gives exactly \(\Pr(Z_i\le d_i)\). Apply the union bound
to Theorem 3 and count distinct passing words.

To construct the signs, keep the conditional expected number
of events \(Z_i\le d_i\) below one. At each step, fix the next
path sign to the value giving the smaller conditional expectation.
The two values average to the current expectation. For each
cycle, fix its first sign in turn to either value and walk round
the cycle, keeping counts by current sign and number of changes
on \(Q_i\). Force a change on \(P\), respect fixed vertex signs
and require the final sign to be the initial one. Multiply the
component counting polynomials, include a factor two for any
omitted unfixed path and divide by the number of completions.
All counts have \(O(m)\) bits per event. This uses polynomially
many integer operations. At the end an integer below one and
nonnegative is zero. Apply the integral routing test. \(\square\)

## Proof of the connectivity bound

Take \(J_5\) throughout. Let \(L\) be a common integer lower
bound on the connectivity between the specified pairs of cycles
in this multigraph. Either connectivity in Theorem 1 works,
since \(J_5\) contains \(G\). Use \(L_i=L,\ n=m-(L\bmod2)\),
and \(d=K-L\). Negative \(d\) is immediate. Otherwise take
\(0<z\le1\). For any \(j\ge2\), writing \(a=(1+z)/2\)
and \(b=(1-z)/2\), we have
\[
 P_j(z)\le a^j+b^j\le(a^2+b^2)^{j/2}.
\]
The second inequality follows by dividing by the right side
and using \(u^{j/2}\le u\) for \(0\le u\le1\). The single-pair
case has \(P_1(z)=z\le\sqrt{(1+z^2)/2}\).
Nonnegative coefficients give
\[
          U_i\le z^{-d}\left(\frac{1+z^2}{2}\right)^{n/2}.          \tag{7}
\]
Taking \(z=e^{-s}\) and using \(\cosh s\le e^{s^2/2}\), by the
power series, the right side is at most
\(\exp(s(d-n/2)+ns^2/4)\). When \(d<n/2\), choose
\(s=2(n/2-d)/n\). This gives
\[
                 U_i\le\exp\left(-\frac{(n/2-d)^2}{n}\right).
\]
For \(n>2d\) the exponent in absolute value increases with \(n\),
since its derivative is \(1/4-d^2/n^2\). Condition (1) with
\(L\) in place of \(\lambda_c\) makes the bound strictly below
\(1/m\) already at \(n=m-1\). This proves (1).

For the table take \(L=K-d\). At \(m\ge34\) use \(z=1/2\) in
(7). Then for all \(d\le6\),
\[
             \sum_i U_i\le64m(5/8)^{(m-1)/2}<1 .
\]
Squaring verifies the strict inequality at 34 and the ratio
between successive bounds is at most \((35/34)\sqrt{5/8}<1\).

For \(14\le m\le33\) take the largest applicable \(d\) in the
table. The following are the maxima of \(mU(\pi,d)\) over the
indicated range and **all** integer partitions of
\(n=m-((K-d)\bmod 2)\).

| \(m\) | \(d\) | Maximum | Attained at \(m\) |
| --- | ---: | ---: | ---: |
| 14–16 | 2 | \(15/16\) | 15 |
| 17–21 | 3 | \(225/256\) | 18 |
| 22–24 | 4 | \(1541/2048\) | 23 |
| 25–27 | 5 | \(2769/4096\) | 26 |
| 28–33 | 6 | \(6815/8192\) | 29 |

Here is the finite proof procedure, implemented in the
[checker](replay/check_five_flow_pairs.py). Starting with
remainder \(n\) and minimum part 1, append any part from the
minimum through the remainder, subtract it and use it as the
new minimum. Stop at remainder zero. Every partition occurs
once in sorted order. Multiply the integer polynomials
\(2^jP_j(z)\) discarding degrees above \(d\) after each step.
Their coefficients are \(2\binom{j}{h}\) for \(h\equiv j\bmod2\)
and zero otherwise. The sum of retained coefficients divided by
\(2^n\) gives (5) exactly. Each maximum is below one, completing
the proof of Theorem 1.

## Scope of the test

At \(m=3\) and \(L=9\) in \(J_5\), one has \(n=2,\ d=2\).
Every sign choice satisfies \(Z_i\le d\), regardless of the
residual pairing. This loss can happen for all three pairs
on an actual graph.

For \(i=0,1,2\), take two disjoint eleven-cycles \(C_i,D_i\)
with positions 0 through 10, marked at zero. Match corresponding
positions between the two cycles at all nine positions other
than 8 and 10. Match 8 to 10 on \(C_i\) and join
position 10 of \(D_i\) to position 8 of \(D_{i+1\bmod3}\).
These edges give \(M\). The graph is connected and bridgeless.
Each edge between paired cycles lies on a cycle using another
such edge, and the links between the three modules lie on a
cycle through them all. The cut around one module has size two.
The path pairs are the direct edges joining marks.

In either multigraph the nine direct edges and the cut around
\(C_i\) show that the maximum \(L_i\) is nine. In \(J_5\)
even taking fewer paths cannot exclude any sign, since
\(L_i\le8\) gives \(d_i\ge3\). In \(J_3\) taking nine gives
\(d_i=-2\), certifying every choice. Alternatively remove six
direct edges avoiding the marks. The three direct mark edges
can serve as \(Q_i=P\) after identification, and \(Z_i=3>1\).
The checker uses the [routing routine](replay/check_five_flow_signs.py)
on all eight path choices with one fixed choice on even components. This example concerns a specified factor.
No minimality of its odd cycle count is asserted.

Run the exact checks from the repository root with Python 3.12.3
and the standard library.

~~~sh
python3 research/combinatorics/replay/check_five_flow_pairs.py
~~~

The finite proof uses 48,714 partition cases. Additional controls
compare the cycle polynomial with every sign choice for every
partition through eight pairs and check conditional counts on
three relabelled matchings, including an omitted pair.

The example shows the insufficiency of the first matching test.
It does not settle the oddness-six case at cyclic connectivity
nine. Below the sufficient bounds one must still rule out
simultaneous failures or use a different way to construct the
flow. Universal positivity remains open.
