# Moving two marks and forcing two nine-cuts

Let \(G\) be a connected bridgeless loopless cubic multigraph of
cyclic edge-connectivity at least nine. Fix a spanning 2-factor
\(F\) with exactly six odd cycles. Suppose some complementary
matching edge \(e\in M=E(G)\setminus E(F)\) joins different odd
cycles. Call the other four odd cycles free. This includes the
star and triangle cases of the [two-edge reduction](FIVE_FLOW_ODD_SIX.md#two-edges-and-the-six-cut-exclusion).

Use a matching \(N\) on the factor covering all vertices except
one mark per odd cycle, with the ends of \(e\) marked. Write
\(R=E(F)\setminus N\) and \(H=M\cup N\). The components of \(R\)
are pairs and the six triples consisting of each mark and its
two tips along \(F\). A set is closed on \(R\) if it is a union
of components. A cut is cyclic if there is a cycle on each side.

**Theorem 1 (two nine-cuts).** Suppose \(G\) has no nowhere-zero
five-flow. Fix any such \(e\) and any matching phase on each even
cycle. Prescribe arbitrary marks on **any two** free cycles.
There is a completion to all six marks for which at least two
distinct cuts have the following properties.

* The cut is closed on \(R\), has size nine and has at least 33
  vertices on each shore.
* The shore away from both ends of \(e\) has exactly one mark.

At least one such shore is \(X\setminus Y\) for two shores of
ten-cuts closed on \(R\), each with six exits of \(M\), four of
\(N\) and at least 30 vertices on both sides. Each contains
exactly two free marks and no others. They share exactly one
mark, and \(|Y\setminus X|\ge10\).

In fact these conclusions hold for every completion having at
least one tip of a free mark on a cycle component of \(H\).
Different cuts may isolate the same mark. We count unoriented
cuts, identifying complementary shores.

In particular, a five-flow exists under the standing assumptions
if at most one cyclic nine-cut has both sides of order at least 33. The
[previous difference theorem](FIVE_FLOW_NINE.md) forces one such
cut under a more restrictive marking condition.

For comparison, [Steffen, Theorem 2](https://arxiv.org/pdf/math/0607077v2#page=2)
uses separation of odd cycles in a minimum factor, with threshold
twelve at oddness six. We use [path sign changes as in Mazzuoccolo
and Steffen, Lemma 2.4](https://arxiv.org/pdf/1412.5398#page=4).
Changing the matching that defines the paths lets us prescribe
marks before using the sign changes.

## Completing prescribed marks

Install \(N\) on the even cycles and the four odd cycles with
marks already fixed. Leave the last two cycles \(C,D\) without
any edges of \(N\). Besides \(e\) and cycles, the partial \(H\)
pairs the two prescribed free marks and the vertices of \(C,D\)
by paths. All vertices of \(C,D\) are endpoints.

If the two prescribed marks are paired to each other, some path
joins \(C\) to \(D\) by parity. Mark its ends and complete \(N\).
Otherwise take a path from one prescribed mark to, say, \(C\).
Mark its endpoint on \(C\) and install \(N\) there. The second
prescribed mark now has a path to \(D\). Mark its endpoint on
\(D\) and complete \(N\). In both constructions the chosen paths
persist. No internal path vertex belongs to the last cycle \(D\),
so both tips there are on cycles of \(H\).

## The four ten-cuts

We detail the change in hypotheses needed for the
[proof with four tests](FIVE_FLOW_NINE.md#four-comparisons).
Let \(c(S)=|\delta(S)|\). Use any completion with a tip on a cycle
as in the theorem. With alternating signs on \(H\), every signing
has a failing shore by [routing](FIVE_FLOW_SIGNS.md#from-signs-to-flows)
and [lifting](FIVE_FLOW.md#counting-and-lifting). By
[the classification](FIVE_FLOW_ODD_SIX.md#the-four-kinds-of-failure)
every failure has boundary eleven, is closed on \(R\), contains
precisely the positive marks among marks and has its positive
end inside on every exit. Each side contains a whole odd cycle
and two other triples, hence has order at least 25 by
[the shore bounds (1)](FIVE_FLOW_NINE.md#sizes-of-shores).
We use those bounds throughout. In particular any cyclic nine-cut
with both shores larger than nine has at least 33 vertices per side.

Use four tests indexed by bits \(1,2,4,8\). A hexadecimal sign
label lists the tests with positive sign. Give the ends of \(e\)
labels \(3,C\) and the other two paths end labels \(5,A\) and
\(9,6\), with the specified tip at the mark labelled 9. On cycles
alternate \(9,6\) so the tip has label 6. Take a failing shore for
each test. A cell label gives the four **membership**
bits, agreeing with the sign label at each mark. A string of digits
means the union of the corresponding cells. In particular all
cell unions are closed on \(R\).

Use the four sets
\[
              I=159D,\qquad J=89AB,\qquad K=4567,\qquad L=26AE.
\]
We need the following parts of the earlier proof.

1. Reversing the second signing and complementing its shore in
   each of the comparisons \(1,2\) and \(4,8\) leaves signs fixed
   everywhere except the ends of \(e\). The common insides and
   common outsides are \(I,L\) and \(K,J\), respectively. The
   matching cancellation and cut identity of
   [Four comparisons](FIVE_FLOW_NINE.md#four-comparisons) give
   six matching exits and four factor exits at each.
2. Each of the four sets is either just its two triples or has
   at least 30 vertices on both sides. Call the latter sets
   candidates. The [exclusion of orders eight and ten](FIVE_FLOW_NINE.md#small-or-large)
   uses signs fixed on the triple in a single comparison, which
   holds for **all** the free triples here. Indeed the only
   changed vertices are the ends of \(e\). The absence of edges
   between different free odd cycles follows from the two-edge
   theorem. The specified tip and both its \(H\)-neighbors are
   in cell 9. The two neighbors lie in different additional
   pairs by girth, so cell 9 has at least seven vertices and
   \(I,J\) are candidates.
3. The [difference argument and table](FIVE_FLOW_NINE.md#differences-and-the-remaining-cells)
   now apply. They use the membership data, boundary and
   size bounds above, and the edge from 3 to C. In particular
   the two neighbors forced into cell 9 exclude a small set for
   either of \(I,J\). Thus some two
   candidates sharing a mark have both differences of size at
   least ten. This use only needs \(I,J\) as candidates in the
   chosen tests. We do not interchange which end has the specified
   tip to force all four pairs in other tests.

For any such candidates \(X,Y\), the difference boundaries are
odd, at least nine, and sum to at most twenty by the cut identity.
This proves the assertion about at least one difference. Suppose
for a contradiction that **only one** nine-cut satisfies the two
bullets. Denote its one-mark shore by \(U_*\). Each comparison
with both differences of order at least ten must have boundaries
nine and eleven, with the difference of cost nine equal
to \(U_*\). Indeed the differences have distinct marks, and their
complements each contain five triples.

## When all four sets are candidates

Permuting the bits preserving the unordered pair \(3,C\) permutes
the four free labels as the symmetries of a square, with opposite
pairs \(5,A\) and \(9,6\). For example swapping bits 4 and 8
exchanges \(J,K\), and reversing the bit order exchanges \(I,J\)
and \(K,L\). We can also interchange the two bits 1 and 2.
In this case relabel so the unique cut isolates mark 9. No
further condition on the specified tip is used here.

The differences of \(I,J\) have marks 5 and A. They cannot both
have at least ten vertices. Thus cell 9 has order at least
\(30-9=21\). Similarly \(K,L\) give cell 6 at least 21 vertices.
Both comparisons \(I,K\) and \(J,L\) now have large differences.
The differences containing 9 must coincide. Since
\[
                  I\setminus K=19D,\qquad J\setminus L=89B,
\]
this makes \(U_*\) exactly cell 9, with cells \(1,8,B,D\)
empty. Write \(d_i\) for the boundary of cell \(i\). We have
\(d_9=9,\ d_6\ge11\) by uniqueness, and every other marked
cell has at least five exits.

Sum the Hamming distances of the endpoint membership labels over all
edges. This gives 44, the sum of the four test boundaries.
Charge each edge one unit per end of even label weight if it
joins different labels. This costs at most its distance, since
distinct even-weight labels are at least two apart. The six
marked labels have even weight and total boundary at least
\(9+11+4\cdot5=40\). The edge \(e\) uses two more units beyond
its charge. Thus at most two units remain. Cells 0 and F are
empty since a nonempty unmarked cell has at least four exits.
Among \(3,C,5,A\) at most one boundary can exceed five, and
then only by two. An edge from 9 to 6 or to any remaining
odd-weight label costs at least two extra units.

The nine-cut is a matching. Two exits at one vertex would
allow moving that vertex to reduce the cut while keeping both
shores cyclic by the forest bound and their orders. For each
\(p\in\{5,A\}\), the set \(9\cup p\) costs ten since the other
cells of \(I,J\) are empty. Hence the number of edges between
9 and \(p\) is \((d_p-1)/2\).

A cell \(t\in\{3,C\}\) of boundary five consists of just its
triple. It sends **no** edge to 9. Its mark uses \(e\). If a
tip sends an edge to 9, its sign label must be 6. Indeed on
both bits where \(t\) differs from 9, its sign must equal its
membership, and its sign label is one of \(5,A,9,6\). With
sign label 6 both its \(H\)-neighbors can differ from \(t\)
only on those same two bits. The two intermediate cells are
among \(1,8,B,D\) and are empty, and girth forbids either neighbor in its own triple.
Thus both edges go to 9, contradicting the matching property.
If \(d_t=7\), the cell has at most five vertices by connectivity
and the forest bound, so it sends at most four edges to 9
since its mark uses \(e\).

If one of \(3,C\) has boundary seven, all extra units are
spent and 9 receives at most \(4+2+2=8\) edges. Otherwise
it receives at most five from \(5,A\) together and at most
one other edge. Both conclusions contradict \(d_9=9\).

## When two or three sets are candidates

Use the square symmetries to put the pair with both differences
of order at least ten at \(I,J\). If a third candidate occurs
put it at \(K\). Thus \(L\) is small. Put
\[
                        U=15D,\qquad V=8AB .
\]
These are the two differences. The following three groups suffice.
The first character gives the candidate count, the second is the
mark of \(U_*\).

| Group | \(c(U)\) | \(c(V)\) | Empty cells | Single triples forced |
| --- | ---: | ---: | --- | --- |
| 25 | 9 | 11 | 2, 4, 7, E | 5, 6, A |
| 35 | 9 | 11 | 2, E | 6, A |
| 3A | 11 | 9 | 2, E | 6, A |

With only two candidates they are the original \(I,J\), so
we can swap them to put the unique mark at 5 and retain the
seven-vertex lower bound on cell 9. With three candidates the
differences of \(I,K\) isolate 9 and 6, so one difference has
order at most nine. It follows that cell 5 has order at least
21 and cells 4 and 7 together have order at most six.

Select large cells by the following rules. Unmarked cells
qualify at order seven or more (thus at least eight). In group
25 use cell 9 at order at least seven. In the other groups
require at least ten vertices for cell 9. Other marked cells
qualify at order seven or more. Record an inclusion-minimal
selection meeting every required string in the next table and
every optional string that has a qualifying cell. A string is
met when one of its digits is selected.

| Group | Required | Optional |
| --- | --- | --- |
| 25 | 1D 89B 08C 3BF 013 CDF | |
| 35 | 5 89B | 08C 3BF |
| 3A | 5 8B | 08C 3BF |

Here are the size checks for these rules.

* In group 25, \(U\) has at least 33 vertices, with just three
  in cell 5. In group 3A the analogous statement holds for
  \(V\) and A. In all groups \(J\) has at least 30 vertices
  with just three in A. If neither 8 nor B qualifies, cell
  9 has at least 15 vertices.
* In group 25 each test side containing 6 contains either \(K\)
  or \(L\), both small. Removing its six vertices leaves at
  least 19 among at most three nonempty cells. The possible
  remainders after discarding empty labels are precisely the
  last four required strings.
* In the three-candidate groups the two sides containing \(L\)
  have remainders \(048C,37BF\). If an optional string is missed,
  its full remainder therefore has at least 19 vertices with
  every cell of order at most six. All four cells are occupied
  and their singleton boundaries sum to at least \(19+8=27\).
  The omitted digits 4 and 7 cannot qualify.

The following cut sums contradict every selection. On the right
the digits \(1,2,4,8\) denote tests of cost eleven. The letters
\(I,J,K,L,U,V\) on either side denote the sets above at their
known costs. Other strings denote cell unions. A plus prefix
sums the four separate singleton costs in a missed remainder.

* A listed cell union meeting the selection has at least seven
  vertices and at most three labels. Its boundary is at least
  nine for odd order and ten for even order by the forest
  bound and connectivity. Order parity is the parity of the
  number of marked labels.
* Raise the odd lower bound to eleven when the union has just
  one mark, a free mark different from that of \(U_*\), and has
  order at least ten. Its complement contains the other five
  triples, so a boundary of nine gives a second cut by the
  shore bounds. In group 25 we use this increase only with
  a selected unmarked label, which adds at least eight vertices
  to a triple. In the other groups any selected label suffices
  for the increase when the mark condition holds.
* A singleton marked label costs at least five, with equality
  for a forced single triple. In group 25 cell 9 costs at
  least nine even when unselected. The remaining unmarked
  singletons lie in occupied remainders and cost at least four.

<!-- start overlap inequalities -->
| Group | Cases | Left | Right | Extra |
| --- | --- | --- | --- | ---: |
| 25 | 0BD 09DF | 0 D ABF | 2 8 U | 1 |
| 25 | 18F 019F | 1 F 08A | 1 4 U | 1 |
| 25 | 1BC | 6 01 AB CD | 2 4 8 | 0 |
| 25 | 38D | 6 13 8A DF | 1 4 8 | 0 |
| 25 | 01BF | F 19 08A | 1 4 I | 1 |
| 25 | 039D | 0 3 A 9D | 1 2 8 | 0 |
| 25 | 08DF | 5D 6F 089 | 2 4 U | 1 |
| 25 | 138C 139C 39CD | K 9 036 6CF | 4 8 I 6 | 0 |
| 25 | 18BD | J 1 6 D | 4 8 U | 0 |
| 25 | 19CF | A C F 19 | 1 2 4 | 0 |
| 25 | 3BCD | L 9 06C 36F | 1 2 J 6 | 0 |
| 35 | 58 | 5 3 6 08A 89C F | 1 2 4 8 | 1 |
| 35 | 59 | 9 +048C +37BF | 1 2 4 8 K V | 1 |
| 35 | 5B | 5 6 C 39B ABF 0 | 1 2 4 8 | 1 |
| 35 | 059 05B | 0 C 57 9B | 1 4 8 | 0 |
| 35 | 358 | L 5D 08A 3AB | 1 2 4 A | 0 |
| 35 | 359 | L 5 3 C 9F | 1 2 4 8 | 1 |
| 35 | 58B | I 6 8 B | 1 2 V | 0 |
| 35 | 58F 59CF | 3 F 45 89 | 2 4 8 | 0 |
| 35 | 59C | L 5 3 9 0CF | 1 2 4 8 | 1 |
| 35 | 59F | 5D 089 67F | 2 4 U | 1 |
| 35 | 5BC | L 15 8AC ABF | 1 2 8 A | 0 |
| 35 | 0359 | A 04 37 9D | 1 2 8 | 0 |
| 35 | 059F | 04 9D ABF | 2 8 I | 1 |
| 35 | 359C | 5 9 03 CF | 4 8 I | 0 |
| 3A | 58 | 5 3 6 089 8AC F | 1 2 4 8 | 0 |
| 3A | 5B | 5 6 C 3AB 9BF 0 | 1 2 4 8 | 0 |
| 3A | 05B | 0 C 57 9B | 1 4 8 | 0 |
| 3A | 358 5BC | 5 6 08C 3BF | 1 2 K | 0 |
| 3A | 58B | I 6 8 B | 1 2 V | 0 |
| 3A | 58F | 3 F 45 89 | 2 4 8 | 0 |
<!-- end overlap inequalities -->

For each pair of distinct nonempty labels count the terms
separating them on the two sides. The right count always
dominates, with at least the indicated extra on \(3,C\).
Thus the left sum plus that extra is at most the right sum,
using the edge \(e\). Yet the lower bounds on the left plus
the extra exceed the right sum in each case. For example in
group 35, selection 59 gives \(11+27+27+1>44+10+11\).
This exhausts the possibilities and proves Theorem 1.
\(\square\)

## Moving the marks to discard cuts

Fix \(e\) and the phases on the even cycles. Start with all cuts
of size nine with at least 33 vertices on both sides missing
\(e\). Require every crossing factor edge on a cycle with
matching already fixed to belong to that matching. This includes
the two odd cycles meeting \(e\). We can also discard any cut
for which no choices of the four free marks would give closure
on \(R\) and exactly one mark on the shore away from \(e\).
Write \(\mathcal B\) for the resulting list.

For a free cycle \(C\) and \(B\in\mathcal B\), let \(W_C(B)\)
be the marks whose matching on \(C\) contains all its crossing
factor edges. If \(B\) does not split \(C\), every vertex belongs
to \(W_C(B)\). Otherwise fewer than half do. Indeed matchings
missing adjacent vertices of an odd cycle share no edge, so
\(W_C(B)\) is an independent set in \(C\).

For every two free cycles \(C,D\), the rectangles
\(W_C(B)\times W_D(B)\) must cover \(V(C)\times V(D)\) at
least twice under the counterexample assumption. This follows by
prescribing the two marks in Theorem 1. In particular
\[
          \sum_{B\in\mathcal B}
          \frac{|W_C(B)|}{|C|}\frac{|W_D(B)|}{|D|}\ge 2.             \tag{1}
\]
The pointwise condition can be stronger than this mean.

If the list has at most three members, **at least two must
leave every free cycle intact**. Otherwise choose two cuts that
split free cycles. If they split different cycles, prescribe on
each a mark that eliminates the corresponding cut. If they split
the same cycle, their allowed marks together cover less than the
cycle, so one prescription eliminates both. At most one cut
survives. The simultaneous elimination of any two cuts that split free
cycles works regardless of the list size.

If exactly four cuts remain and each splits a free cycle, each
must split just one free cycle, different for the four cuts.
Indeed if two split the same cycle, one mark eliminates both.
If either remaining cut splits another free cycle, use the
second prescription there to leave at most one survivor.
Otherwise all four split the first cycle, contradicting (1)
with that cycle and any other free cycle.

These tests apply separately for every even-cycle phase choice.
For an immediate consequence without any marks, at most one
cyclic nine-cut with at least 33 vertices on each side suffices
for a five-flow in the stated class. Even with up to three
such cuts a five-flow follows if fewer than two of them miss
\(e\) and leave all four free cycles intact. If there are exactly
two such cuts in the graph and no five-flow, both cuts must also
leave every even cycle intact. Otherwise choosing the other
matching phase on a split even cycle discards at least one cut.

## Scope of verification

Run `python3 research/combinatorics/replay/check_five_flow_overlaps.py`
from the repository root with assertions enabled. It reads the
inequality table, checks the bit permutations and the neighbor
calculation, enumerates the 38 selections and verifies 3,083
coefficient comparisons and their margins using integers.
The [earlier checker](replay/check_five_flow_nine.py) covers
the preceding finite reduction. The reductions from arbitrary
graphs to these finite calculations are written proofs.

The two-mark argument cannot by itself discard a cut which
leaves all free cycles intact and meets the fixed conditions.
It remains to exclude families surviving all the tests or find
a passing signing in their presence. No conclusion for the
case without a direct edge is drawn here.
