# One direct edge suffices at cyclic connectivity nine

**Theorem 1 (one direct edge at nine).**
Let \(G\) be a connected bridgeless loopless cubic
multigraph of cyclic edge-connectivity at least nine. Suppose a
spanning 2-factor \(F\) has exactly six odd cycles and some edge of
the complementary matching \(M\) joins different odd cycles of \(F\).
Then \(G\) has a nowhere-zero integer five-flow.

There may be arbitrarily many even cycles. The factor need not
minimize oddness. In particular this covers the nonempty stars and
triangles of direct adjacencies left by the
[two-edge theorem](FIVE_FLOW_ODD_SIX.md#two-edges-and-the-six-cut-exclusion).
At oddness six and connectivity nine, a counterexample must therefore
have **no** direct adjacency for **every** minimum factor.

For comparison, [Steffen, Theorem 2](https://arxiv.org/pdf/math/0607077v2#page=2)
uses cuts separating whole odd cycles of a minimum factor, with
threshold twelve at oddness six. We use changes of signs on paths
as in [Mazzuoccolo and Steffen, Lemma 2.4](https://arxiv.org/pdf/1412.5398#page=4).
Their Theorem 1.2 treats oddness at most four at connectivity six.

The [overlap argument](FIVE_FLOW_OVERLAPS.md) forces large
nine-cuts by taking differences of ten-cut shores. Here we retain
the four original failing cuts simultaneously. We need two more
bounds. A tip at the direct edge gives a lower bound of ten even
for comparisons involving that edge's own marks. When all four
ten-cut shores are large, a signed count on the other paths forces
four cell boundaries to sum to at least 26. The proof allows
arbitrary families of nine-cuts.

## The marking and the four tests

Suppose no five-flow exists. Write \(c(X)=|\delta(X)|\). A cyclic
cut has a cycle on each side. A nonempty induced forest on \(h\)
vertices has at least \(h+2\) exits. We use girth at least nine and
the [order bounds (1)](FIVE_FLOW_NINE.md#sizes-of-shores).

Choose a direct edge \(e\) and mark both its ends. Call the other
four odd cycles free. No two free cycles are joined by an edge,
by the two-edge theorem. Use a matching \(N\) in \(F\) missing one
mark per odd cycle. On even cycles use arbitrary alternating phases.
In \(H=M\cup N\) there are three paths of odd length and some even
cycles. The components of \(R=E(F)\setminus N\) are pairs and six
triples, each triple a mark with its two factor neighbors, called tips.

We specify the order of the [path construction](FIVE_FLOW_FOUR_PAIRS.md#marks-and-cuts).
Install \(N\) on the even cycles and the two cycles of \(e\) first.
The partial \(H\), apart from \(e\) and cycles, pairs the vertices
of the free cycles by paths. By parity some path \(P\) joins two
different free cycles. Mark its ends and install \(N\) on those
cycles. Choose a path \(Q\) between the last two cycles in the same
way and finish \(N\). The three paths persist. This gives two useful properties.

* **no internal vertex of \(P\) is on any free cycle**, and
* the tips at both ends of \(Q\) lie on cycles of \(H\).

Index four tests by the bits \(1,2,4,8\). A hexadecimal sign label
lists the tests in which a vertex is positive. Alternate complementary
sign labels along \(H\), with end labels
\[
              e:(3,C),\qquad P:(5,A),\qquad Q:(9,6).
\]
On every cycle of \(H\) alternate \(9,6\), choosing the phase so a
specified tip at mark 9 has sign label 6. Call the edges of \(Q\)
and of all these cycles the \(Q\)-edges. Thus all tips on the
free cycles have sign label 9 or 6.

Each test has a failing shore, by
[integral routing](FIVE_FLOW_SIGNS.md#from-signs-to-flows) and
[lifting](FIVE_FLOW.md#counting-and-lifting). Choose one per test.
By [the failure classification](FIVE_FLOW_ODD_SIX.md#the-four-kinds-of-failure)
each contains precisely the positive marks among marks, has seven
exits in \(M\) and four in \(N\), and is closed on \(R\).
Every exit has its positive end inside. At most two factor cycles
are split, since each costs at least two of the four factor exits.
Each side thus contains a whole odd cycle and two other triples,
so has at least 15 and hence at least 25 vertices by the order bounds.

Now give each vertex its **membership label** in these four shores.
This equals its sign label at marks and is constant on every pair
or triple of \(R\). Write \(i\) for the cell of label \(i\), a
string for the union of its cells, and \(d_i=c(i)\). The marked
labels are \(T=\{3,C,5,A,9,6\}\). The order of a cell union has the
parity of its number of marked labels. For a vertex of membership
\(i\) and sign label \(s\), a neighbor of membership \(j\) satisfies
\[
                       (i\mathbin{\oplus}j)
               \mathbin{\&}(i\mathbin{\oplus}s)=0,                 \tag{1}
\]
where the operations are bitwise XOR and AND. Indeed the sign
must agree with membership in every test the edge crosses.

Use the [four comparisons](FIVE_FLOW_NINE.md#four-comparisons)
and [size dichotomy](FIVE_FLOW_NINE.md#small-or-large) for
\[
              I=159D,\quad J=89AB,\quad K=4567,\quad L=26AE.
\]
Specifically, comparing bits 1 and 2 after reversing the second
test and complementing its shore changes signs only on \(e\).
The common inside and common outside give \(I,L\). Bits 4 and 8
give \(K,J\). Each set costs ten, with six exits in \(M\) and
four in \(N\). Each is either just its two triples or has at least
30 vertices on both sides. Call the latter sets large. The
specified tip at 9 has both \(H\)-neighbors in cell 9 by (1).
By girth they lie in distinct additional pairs. Thus cell 9
has at least seven vertices and \(I,J\) are large.

## Comparisons involving the ends of the direct edge

For \(t\in\{3,C\}\) and \(p\in\{5,A,9,6\}\), let \(B(t,p)\)
be the four labels obtained by varying the two bits in which
\(t,p\) differ, keeping the others fixed. Then
\[
                            c(B(t,p))\ge10.                         \tag{2}
\]
The only marked labels in this set are \(t,p\). Its complement
contains four triples. At order at least eight the claim follows
from parity, connectivity and the forest bound.

At order six we must exclude an edge between the two triples.
It would leave the triple at \(t\) from a tip, since the mark
uses \(e\). Its sign label is one of \(5,A,9,6\). To reach \(p\)
it must agree with \(t\) on their two differing bits. Since
each possible sign label agrees with \(t\) in exactly two bits,
(1) puts **both** \(H\)-neighbors of that tip in \(B(t,p)\).
Neither can be in its own triple by girth, and two edges to the
other triple would also violate girth. This proves (2).

## Four large shores

Only in this section assume all \(I,J,K,L\) are large. We show
\[
                        d_3+d_C+d_5+d_A\ge26.                       \tag{3}
\]

First fix \(p=5\) or \(A\). Let \(X,Y\) be the two large sets
containing \(p\), so their intersection is exactly cell \(p\).
Put \(U=X\setminus p,\ V=Y\setminus p\), where we remove the
whole cell. For \(p=5\) these are \(19D,467\), and for \(p=A\)
they are \(89B,26E\). By (1), at any vertex in cell \(p\)
of sign label 9 or 6, all neighbors outside that cell lie in
just one of \(U,V\), with opposite labels pointing to different
sets.

For example, at 5 the available external labels for sign 9
are \(4,6,7\) and for sign 6 they are \(1,9,D\).

A marked cell costs at least five. At cost five it is just a
triple, and at cost seven it is a five-vertex tree consisting
of the triple linked by one edge to an extra pair. This follows
from connectivity and the forest bound, since the complement
has at least five triples and a triple alone costs five.

Suppose \(d_p=5\) or \(7\). Each of \(U,V\) has at least 25
vertices, contains one mark and has boundary at least nine.
If \(a_U\) counts the edges from cell \(p\) to \(U\), then
\[
                c(U)=10-d_p+2a_U,\qquad
                a_U\ge(d_p-1)/2,                                   \tag{4}
\]
and likewise for \(V\). Equality in the lower bound makes the
corresponding nine-cut a matching. Moving a vertex with at least
two exits would give a smaller cut with both sides still cyclic
by their orders and the forest bound.

At cost five each tip sends two edges to one of \(U,V\). They
must point to different sets by (4), since the mark has only one
exit. At least one set receives just two edges and its nine-cut
has both at a single tip, impossible. Thus \(d_p\ge7\).

At cost seven the link to the extra pair must be in \(M\).
Indeed suppose it is in \(N\). Then the whole cell is on the
free cycle of the mark. All four vertices except the mark have
sign labels 9 or 6. The unlinked tip sends two edges to one
set, say \(U\), so \(a_U\ge4\) by the matching property.
Consequently \(a_U=4,\ a_V=3\). The pair vertex off the link
also sends two edges together and must send them to \(U\).
The two ends of the link have opposite sign labels, so their
remaining exits go to different sets. This gives at least five
edges to \(U\), a contradiction. Hence when \(d_p=7\) exactly
four exits are in \(N\), and three in \(M\).

### The signed count

If (3) fails, parity and these bounds force
\[
                    d_3=d_C=5,\qquad d_5=d_A=7 .
\]
Give a crossing edge between different cells one unit of charge
for each end in \(T\). The charge is at most the Hamming distance
of its labels, since distinct marked labels have distance at least
two. The distances sum to 44, the four test boundaries. The charge
is at least \(5+5+7+7+9+5=38\), using the order of cell 9.
The edge \(e\) uses two more units of distance beyond its charge.
Thus on all edges other than \(e\) the sum of distance minus
charge is at most four.

Use the function
\[
            g(i)=\operatorname{sgn}(2-\operatorname{dist}(i,9)),
            \qquad \operatorname{sgn}(0)=0.
\]
Orient every \(Q\)-edge from **sign label** 9 to sign label 6,
and write \(\epsilon=1\) on \(M\), \(-1\) on \(N\).
On an oriented edge \(u v\) of membership labels \(i,j\),
(1) gives
\[
      \operatorname{dist}(j,9)-\operatorname{dist}(i,9)
                  =\operatorname{dist}(i,j).
\]
In particular the drop \(g(i)-g(j)\) is nonnegative. Summing
\(\epsilon(g(i)-g(j))\) over \(Q\)-edges gives **two**.
Every internal vertex cancels between its \(M\)- and \(N\)-edges.
The ends of \(Q\) contribute \(g(9)-g(6)=2\).

Every \(Q\)-edge crossing out of a cell in \(3,C,5,A\) has
drop one, because that cell is at distance two from 9. No such
edge joins two different cells of this list. Cells 3 and C
contribute zero, since each tip on a \(Q\)-edge has both an
\(M\)- and an \(N\)-exit. In either cell \(p=5,A\) the
\(M\)-exit count minus the \(N\)-exit count is \(3-4=-1\).
The part on \(P\) is \(+1\). Indeed every exiting endpoint on
\(P\) inside the cell has sign label \(p\) by (1), since its
complement cannot exit. Sum \(+1\) on sign \(p\) and \(-1\)
on its complement over the path vertices in the cell. Internal
edges of each matching cancel and only the mark is missed by
\(N\). The signed sums over the exiting ends therefore differ
by one, and every such sign is positive in this convention.
Thus the \(Q\)-edges contribute \(-2\) per cell.

The remaining \(Q\)-edges must therefore contribute \(2+4=6\).
But their drops are at most distance minus charge. For distinct
labels outside \(3,C,5,A\), the only charged ends are at
9 and 6. Moving from distance zero to one or from three to four
uses a unit of distance without changing \(g\), paying exactly
for such an end. Equal labels have zero charge and drop.
The remaining contribution is at most four, proving (3).

## Eighteen cut inequalities

Let \(f\) be the number of large sets among \(I,J,K,L\).
If \(f=3\), take \(L\) small by reversing the four bit positions
if necessary. This swaps \(I,J\) and \(K,L\), preserves the
three pairs of path labels and fixes 9. Thus the large sets are
the first \(f\) in the displayed order.

Call a cell selected only if it has at least seven vertices.
Always select 9. The following choices suffice, and other large
cells can be ignored.

* For \(f=2\), cells \(2,4,7,E\) are empty and \(5,6,A\) are
  single triples. The test side with bit 4 set contains \(K\)
  and the side with bit 1 unset contains \(L\). Removing these
  small sets leaves at least 19 vertices in each of \(CDF,08C\).
  Select \(C\) if possible. Otherwise select one of \(D,F\)
  and one of \(0,8\).
* For \(f=3\), cells \(2,E\) are empty and \(6,A\) are single
  triples. Select one of \(4,5,7\) in \(K\), possible since
  \(K\) has at least 30 vertices.
* For \(f=4\), select 6 if possible. Otherwise select one of
  \(4,5,7\) in \(K\) and one of \(2,A,E\) in \(L\), again using
  the order bound.

In the table a case is the string of selected cells. Add the cut
sizes indicated in each column, counting repetitions. Use the
following conventions.

* On either side \(I,J,K,L\) cost ten. On the right a single
  bit \(1,2,4,8\) denotes its test, costing eleven, and \(6,A\)
  are single triples costing five in the rows where used.
* On the left \(W\) denotes the **sum** \(d_3+d_C+d_5+d_A\)
  bounded in (3). The four-digit strings are sets \(B(t,p)\)
  from (2). The union \(3C\) costs at least eight.
* The remaining left strings are cell unions of at most three
  labels. If they meet the selection they have at least seven
  vertices and their complements have at least three triples.
  Use nine for an odd number of marked labels and ten for an
  even number by the forest bound, parity and connectivity.
  The other entries are singleton marked cells costing at least
  five.

<!-- begin direct nine -->
| \(f\) | Cases | Left | Right | Extra |
| --- | --- | --- | --- | ---: |
| 2 | 9C | K L 5 9 9 C 6CF 23AB 2367 2367 | 1 2 2 4 4 8 8 I 6 | 2 |
| 2 | 09D 09F | L 06 9D 2367 | 1 2 8 6 | 2 |
| 2 | 89D | L 5D 08A 23AB | 1 2 4 A | 2 |
| 2 | 89F | L 19 6F 46CE | 1 2 4 6 | 2 |
| 3 | 49 | L 9D 046 2367 | 1 2 8 6 | 2 |
| 3 | 59 | L 5 9 23AB 2367 8ACE 46CE | 1 2 4 8 I A 6 | 0 |
| 3 | 79 | L 19 67F 46CE | 1 2 4 6 | 2 |
| 4 | 69 | 9 06F W | 1 2 4 8 | 2 |
| 4 | 249 | 2 4 9B 9D W | 1 8 I J K L | 0 |
| 4 | 259 279 | C 02 57 9B 26A | 1 4 8 L | 2 |
| 4 | 49A | 3 04 9D AE 456 | 1 2 8 K | 2 |
| 4 | 49E 59E | 3 45 89 EF 6AE | 2 4 8 L | 2 |
| 4 | 59A | 5 9 9 A 3C 2367 46CE | 1 2 4 8 I J | 2 |
| 4 | 79A | C 19 2A 7F 567 | 1 2 4 K | 2 |
| 4 | 79E | 7 9 E 189 W | 2 4 I J K L | 0 |
<!-- end direct nine -->

For each pair of distinct labels outside the forced empty cells,
the right column separates them at least as often as the left,
with at least the indicated extra for \(3,C\). Thus the left
sum plus the extra is at most the right sum, using \(e\).
But in every case the left lower bounds plus the extra exceed
the right sum. For instance in case 249 this gives
\(10+10+9+9+26>22+40\). Each inequality can be checked by
counting separations on at most \(\binom{16}{2}\) pairs.
This exhausts the possibilities and proves Theorem 1.
\(\square\)

## Verification and scope

Run `python3 research/combinatorics/replay/check_five_flow_direct_nine.py`
from the repository root with assertions enabled. It reads the
table, enumerates the 18 cases, checks all 1,803 coefficient
comparisons and the strict margins with integers, and checks
the bit, local attachment and potential calculations. The
reduction from graphs to these calculations is written. The
earlier [order checker](replay/check_five_flow_nine.py) covers
the substitutions in the shore bounds.

The proof needs the single-edge path for the four ten-cut
comparisons and their cost accounting. It leaves the case of
no direct adjacency at nine open. At seven and eight the
nine-cut matching argument and bounds on cell unions need
additional hypotheses. This does not settle the general
five-flow conjecture.
