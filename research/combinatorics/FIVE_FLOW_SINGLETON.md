# A large nine-cut isolating one mark at oddness six

Let \(G\) be a connected bridgeless loopless cubic graph of cyclic
edge-connectivity at least nine. Fix a spanning 2-factor \(F\) with
exactly six odd cycles. The factor need not minimize oddness.

Write \(M=E(G)\setminus E(F)\). Choose a matching \(N\) along \(F\)
missing just one vertex on each odd cycle, called its mark.
The components of \(R=E(F)\setminus N\) are pairs and six triples,
one triple consisting of each mark and its two neighbors on its cycle,
called tips. A set is closed on \(R\) if it is a union of components.
Write \(H=M\cup N\). It has even cycles and three odd-length paths
with endpoint pairs \(P_1,P_2,P_3\).

**Theorem 1 (one mark).** Suppose \(G\) has no nowhere-zero integer
five-flow. For every choice as above satisfying both conditions

* all four tips at \(P_3\) lie on cycle components of \(H\),
* all four tips at \(P_2\) lie on cycles of \(H\) or on its third path,

there is a cyclic nine-cut closed on \(R\) with **at least 33 vertices
on each side and exactly one mark on one side**.

These choices exist for arbitrary alternating phases on the even
cycles of \(F\). Use the [successive path construction](FIVE_FLOW_FOUR_PAIRS.md#marks-and-cuts).
Install \(N\) on the even cycles first. The paths in the partial
union with \(M\) pair the vertices of the unprocessed odd cycles.
By parity one path joins different such cycles. Mark its ends,
install \(N\) on these two cycles and repeat. Chosen paths persist
and have no internal vertices on the cycles still unprocessed.
This gives both conditions.

Consequently at connectivity nine it suffices to exclude these
one-against-five cuts for one such choice. In particular **if every
cyclic nine-cut has a side of order nine, a five-flow exists**.
The [direct-edge theorem](FIVE_FLOW_DIRECT_NINE.md) already handles
a matching edge between distinct odd cycles. Here the two-mark
shores in the [four-pair argument](FIVE_FLOW_FOUR_PAIRS.md)
can overlap in a way that initially gives only three-against-three
cuts. The point of the proof is to rule out all such partitions
as the sole explanation for the overlaps.

For comparison, [Steffen, Theorem 2](https://arxiv.org/pdf/math/0607077v2#page=2)
uses separation of whole odd cycles in a minimum factor with
threshold twelve at oddness six. We use changes of path signs as in
[Mazzuoccolo and Steffen, Lemma 2.4](https://arxiv.org/pdf/1412.5398#page=4).
A cut isolating a mark may split its odd cycle.

## Large shores and the partition

Assume no five-flow exists. No edge joins distinct odd cycles of
\(F\), by the direct-edge theorem. Use \(c(X)=|\delta(X)|\).
We use the girth bound nine and the [shore bounds (1)](FIVE_FLOW_NINE.md#sizes-of-shores).
A forest of order \(h>0\) has at least \(h+2\) exits. A set closed
on \(R\) has order and boundary of the parity of its mark count.
Every such set with exactly two marks has cost at least ten.
Indeed at order six the two triples are nonadjacent, at higher
orders use the forest bound, connectivity and parity on the two
shores. With three marks the cost is at least nine. A side with
three marks and cost nine has order greater than nine since
three triples alone cost fifteen.

Call a two-mark shore closed on \(R\) **large** if it has cost ten
and at least 30 vertices on each side. Form a graph \(J\) on the
six marks, joining marks from different paths if they occur
together on a large shore. We will prove that \(J\) has at least
four edges.

Suppose for contradiction that there is no nine-cut as in the
theorem. In particular a one-mark shore closed on \(R\) of order
greater than nine costs at least eleven, by the shore bounds
and the five triples opposite.

Take large shores \(D,E\) whose pairs share just one mark. Then
\[
 c(D\setminus E)+c(E\setminus D)\le20,\qquad
 c(D\cap E)+c(D\cup E)\le20 .
\]
One of the differences must have order at most nine. Thus the
intersection has order at least 21, so costs at least eleven.
The union contains three marks, giving
\[
             c(D\cap E)=11,\qquad c(D\cup E)=9.                 \tag{1}
\]
Both sides of the latter cut have order at least 33. Its exits
form a matching. Moving a vertex incident with two or more exits
would give a smaller cut with both sides still cyclic by the
forest bound.

All three-against-three nine-cuts closed on \(R\) give the **same
unordered partition** of the marks. Otherwise orient two of their
shores to share two marks. The intersection and common outside
cost at least ten each, contradicting submodularity.

Once \(|E(J)|\ge4\), some incident edges give this partition by
(1). Every edge of \(J\) lies within one class. Indeed any edge
incident with another does, again by (1). A cross-class edge
would therefore be isolated, leaving two marks per class.
Those four marks can support at most two edges, since any
further cross-class edge must also be isolated.

## Four tests and their intersections

Use four positions indexed by bits \(1,2,4,8\), writing words in
hexadecimal. Assign the ends of the paths complementary sign words
\[
                   (3,C),\qquad (5,A),\qquad (9,6)
\]
respectively. We use lower-case letters for marks.
Alternate complementary words on every path. On cycles of \(H\)
alternate \(9,6\), choosing a tip of the mark with word \(9\)
to have sign word \(6\). Either end of the last path can be
chosen for word \(9\).

Each bit gives a signing with positive sign on set bits.
By [routing and the failure classification](FIVE_FLOW_ODD_SIX.md#the-four-kinds-of-failure)
each test has a failing shore of cost eleven, closed on \(R\),
containing exactly the positive marks among marks and with the
positive end inside on every exit. Its complement plays the same
role for the reversed signing. At most two factor cycles split
since there are only four factor exits. Each side contains a
whole odd cycle and two other triples, hence has order at least
15 and therefore at least 25 by the shore bounds.

Give each vertex its **membership word** in the four original
shores. A cell consists of all vertices of a word. At marks the
two words agree. Membership is constant on each triple and pair.
At an end of an edge the sign word agrees with membership at
every bit in which the ends differ.

Write \(d_t\) for the boundary of cell \(t\), and \(T\) for the
six marked words. Each marked cell costs at least five, with
equality only for a single triple. Cell \(9\) costs at least nine.
Indeed both \(H\)-neighbors of the specified tip must stay in
that cell. By girth they belong to two additional distinct pairs,
giving order at least seven. We also have
\[
                \sum_{t\in T}d_t+d_0+d_F\le44,                   \tag{2}
\]
where the subscript \(F\) denotes the hexadecimal digit fifteen.
All eight words have even weight. For each edge between cells the
number of ends of even weight is at most the Hamming distance.
All distances sum to the four test costs. A nonempty unmarked
cell costs at least four, with equality only for one pair.

For marks \(u,v\) on different paths let \(B(u,v)\) be the union
of the four cells agreeing with both on their two common bits.
Equivalently take the two test sides containing both marks and
intersect them. These sides have different marks on the third
path. The common outside is \(B(u',v')\) for the opposite ends.
Consequently
\[
    10\le c(B(u,v)),\qquad c(B(u,v))+c(B(u',v'))\le22.           \tag{3}
\]
Each boundary is even. When one mark belongs to \(P_3\), a shore
in (3) of cost ten is either large or **bare**, meaning just the
two triples.

Here are the details of this last dichotomy. The complement contains
four triples. By the shore bounds we need only exclude orders eight
and ten, as in the [small shore argument](FIVE_FLOW_NINE.md#small-or-large).
At eight the shore is a tree, with a pair joining the two triples.
At ten it is connected and unicyclic by girth. Its cycle visits
each of the two pairs and two triples since any three blocks have
at most eight vertices. On contracting the blocks they alternate
on the cycle since the triples are nonadjacent. In either case
every extra pair joins both triples by matching edges of \(M\).
An \(N\)-link would put the pair on that triple's odd cycle and
force an edge between different odd cycles. These links account
for all internal edges outside \(R\).

Orient the two tests with the shore as common inside. At the triple
of \(P_3\) every vertex has the same sign in both tests by the
choice of cycle labels. The end of a link there is positive,
since it is a mark or a tip whose \(N\)-edge leaves the shore.
At the other end the sign is negative in both tests. Its
\(N\)-edge cannot leave, a contradiction.

## Removing a triple

Suppose \(X,Y\) are two test sides whose intersection is bare.
For either common triple \(L\) let \(k_X\) count its five exits
that leave \(X\). Then
\[
                  c(X\setminus L)=16-2k_X\ge10 .
\]
Thus \(k_X,k_Y\le3\), and \(k_X+k_Y\ge5\) since the triples
are nonadjacent. Whenever \(k_X=3\), removing \(L\) leaves a
large shore by the order bounds, since at least 22 vertices
remain. Say \(X\) deletes this mark.

This proves the promised edge count for \(J\). For each \(i=1,2\)
consider either perfect matching between \(P_i\) and \(P_3\).
If all four matchings supply an edge of \(J\) we are done. If
one supplies none, choose either edge of that matching and give
its end in \(P_3\) word \(9\). Its shore cannot be bare, so
costs twelve. The opposite shore is then bare by (3). Each
of its marks has a neighbor in the remaining path pair in \(J\)
by deleting the other triple in one of the tests. Repeat with
the other end of \(P_3\) given word \(9\). This gives four
distinct edges, as required. All tests use the same \(R\).
Hence the three-against-three partition above exists.

Under our contradiction assumption \(X\) cannot delete both
common marks. Removing both triples would give a one-mark shore
of cost \(11+2(5-6)=9\) and order at least 19. Thus \(X,Y\)
each delete exactly one of the two, and these marks differ.
For each triple the exit counts are precisely three and two.
Every exit of either triple therefore ends in exactly one of
the two differences.

In what follows write \(q\) for mark \(9\) and \(r\) for mark
\(6\). We distinguish the three possible arrangements of the
path pairs in the partition.

### All three path pairs split

Write the classes as \(\{a,b,q\},\{a',b',r\}\) with primes
denoting opposite ends on paths. Orient three of the test sides
to have marks
\[
                X:abr,\qquad Y:ab'r,\qquad Z:a'br.
\]
Both \(X\cap Y\) and \(X\cap Z\) are bare. Indeed each of the
two pairs in either comparison crosses the partition, so neither
has a large shore. The one containing \(q\) cannot be bare.
Apply (3).

In these two comparisons \(X\) must delete \(r\). Otherwise
it would delete both \(a,b\), again giving a one-mark nine-cut
on removing their triples. Thus \(Y\) deletes \(a\) and \(Z\)
deletes \(b\). Denote a mark's triple by \(L\) with that subscript.
By (1),
\[
     U=(Y\setminus L_a)\cup(Z\setminus L_b)
                 \quad\text{costs nine},\qquad
     V=X\setminus L_r\quad\text{costs ten}.
\]
They are disjoint by the two bare intersections. There are at least
six edges between them. Two leave \(L_r\) into \(V\), two leave
\(L_a\) into \(Y\setminus L_a\), and two leave \(L_b\) into
\(Z\setminus L_b\). All are distinct by nonadjacency. The common
outside costs at most \(9+10-12=7\). But it has just mark \(q\)
and contains its whole cell of at least seven vertices, so costs
at least nine.

### The last path pair stays together

Write the classes as \(\{a,a',b\},\{b',q,r\}\). Orient all four
test sides to contain \(r\), writing
\[
       X:abr,\qquad Y:ab'r,\qquad Z:a'br,\qquad W:a'b'r.
\]
As before \(X\cap Y\) and \(Z\cap W\) are bare. The partition
forces \(X,Z\) to delete \(r\), since neither \(br\) nor \(ab'\)
nor \(a'b'\) is an edge of \(J\). The intersection of the large
shores \(X\setminus L_r,Z\setminus L_r\) is exactly cell \(b\).
Indeed \(X\cap Z\) contains \(L_r\) and every other vertex in it
is outside both \(Y,W\) by bareness. Hence \(d_b=11\) by (1).

The five exits from \(L_r\) each end in exactly one of \(X,Y\)
and exactly one of \(Z,W\). Their possible target words are
\(b,b',0,F\). To see this, among the oriented memberships the
two diagonal choices are \(X,W\) and \(Y,Z\). They correspond
to constant original words. Indeed the bitwise sum modulo two
of the words of \(a,b,r\) is \(0\) or \(F\) since
\(3\oplus5\oplus9=F\) and replacing an end complements its word.
In the oriented tests that sum belongs precisely to \(X,W\),
since complementing a test complements the sum of three bits.

Three exits leave \(X\), so they miss cell \(b\).
Their targets are \(b'\) and just one of the two constant words. If \(k\)
of these reach cell \(b'\), the union of cells \(r,b'\) costs
at least ten, giving \(d_{b'}\ge5+2k\). The six marked cells
already cost at least \(11+9+4\cdot5+2k\). Thus (2) gives
\[
                         2k+d_0+d_F\le4 .
\]
At least one exit must reach \(0\) or \(F\), forcing \(k=0\)
and only one nonempty such cell, a single pair. Three edges
from a triple to that pair contradict girth.

### Only the last path pair splits

Write the classes as \(\{a,a',q\},\{b,b',r\}\). No comparison
in (3) involving the last path can have a bare shore. Deleting
the last-path mark from one test would join the first two path
pairs in \(J\), which the partition forbids. Hence
\[
           B(q,a),\ B(q,a'),\ B(r,b),\ B(r,b')
\]
are all large. In each comparison the other pair crosses the
partition. The first two shores intersect exactly in cell \(q\),
and the last two in cell \(r\). By (1) these cells each have
order at least 21 and boundary eleven.

By (2) at most one of the four other marked cells costs more
than five. Choose a mark \(p\) on the **second path** whose cell
is its triple alone. Write \(s\) for the last-path mark in its
class and \(t\) for the other. The union \(U=B(s,p)\cup B(s,p')\)
has cost nine by (1) and its exits form a matching.
The three cells of \(B(t,p)\setminus L_p\) are outside \(U\).
This follows by fixing the two common bits for each comparison.
In particular \(B(s,p)\setminus L_p\) and \(B(t,p)\setminus L_p\)
are disjoint.

Let \(h_s,h_t\) count edges from \(L_p\) to these two differences.
Both differences have a single mark and order at least 21,
so each costs at least eleven. Removing \(L_p\) gives
\[
             10-5+2h_s\ge11,\qquad 12-5+2h_t\ge11 .
\]
Thus \(h_s=3,\ h_t=2\), accounting for all five exits.
At each tip of \(p\) the sign word is \(s\) or \(t\), by the
second tip condition. If it is \(s\), both exiting edges must
end in \(B(t,p)\), since the bits where \(p\) differs from \(s\)
cannot change across the edge. For sign \(t\) both end in
\(B(s,p)\). The two edges counted by \(h_t\) must therefore
share a tip, since the mark itself supplies only one edge.
Both cross \(U\), contradicting the matching property.
This exhausts the partitions and proves Theorem 1. \(\square\)

## A cut criterion at eight

**Theorem 2 (three possible cut sizes).** Lower the cyclic
edge-connectivity hypothesis to eight. Keep the six odd cycles.
If a matching edge joins distinct odd cycles, take any such edge
as the first path and continue by the successive path construction.
Otherwise use any choice satisfying the two tip conditions of
Theorem 1. In either case all even-cycle phases are arbitrary.

If there is no five-flow, at least one of the following cyclic
cuts exists for that choice.

| Cost | Mark and size conditions |
| ---: | --- |
| 8 | Both sides have at least ten vertices. The cut is closed on \(R\) and isolates two marks, or separates three marks from three and crosses just one edge of \(R\). |
| 9 | Closed on \(R\), with at least eleven vertices on each side and a single mark on one side. |
| 10 | Closed on \(R\), with exactly two marks on a shore of order \(12,14,16\) or \(18\). |

In particular a five-flow exists if every cyclic eight- or nine-cut
has a side of order equal to its cost and no cyclic ten-cut has
a side of order \(12,14,16,18\). This last sufficient condition
requires no choice of marks.

### Changes to the order bounds

Suppose all three alternatives are absent. The girth is at
least eight. A shorter cycle misses an odd cycle, since it uses
at least two vertices on each factor cycle visited, and would
give a smaller cyclic cut.
The odd factor cycles therefore have length at least nine.
Only the eleven-exit failures occur, with at least 15 vertices
on each side. In this proof call a two-mark shore closed on
\(R\) **large** if it costs ten and has order at least 20.
Its complement has at least twelve vertices by the four triples.
Any two-mark shore closed on \(R\) of order at least ten costs
at least ten, by the first exclusion. A one-mark shore of
order at least eleven costs at least eleven by the second.
The third exclusion makes every two-mark shore of cost ten and
order at least twelve large.

For the comparisons (3) involving the last path, consider pairs
with no edge between their triples. At order six their cost is
ten. At order eight a cycle would be a chordless eight-cycle
using both triples and the extra pair as blocks, forcing a link
between triples. Hence at order eight the forest bound applies.
At cost ten the proof of the bare or large dichotomy still works.
Indeed a ten-vertex shore with ten internal edges is connected
and unicyclic. Two cycles need at least eleven vertices by the
[three-path count at girth eight](FIVE_FLOW_TRANSVERSALS.md#how-the-eight-cuts-overlap).
A cycle cannot omit a triple. Omitting a pair would force an
eight-cycle with adjacent triples as just excluded. Thus the
joining-pair argument applies unchanged.

For two large shores sharing one mark, the smaller difference
has order at most nine. Their intersection has order at least
\(20-9=11\), enough for (1). In the union cut of cost nine,
**two exits cannot meet at a tip on the inside**. Moving that
tip out would give an eight-cut crossing just its one incident
edge of \(R\), still separating three marks from three. The new
sizes are at least nineteen and ten, giving the first alternative.
Only this part of the matching property is needed.

In a bare comparison deleting a triple leaves order at least
twelve, so the bound \(k_X\le3\) still holds. Equality leaves
a large shore. In particular a test side deleting a mark has
order at least 23. Deleting two common marks at once would
therefore leave a one-mark shore of cost nine and order at
least 17, impossible. Each of the two test sides thus deletes
one common mark and has order at least 23.

When no matching edge joins distinct odd cycles, all pairs of
triples are nonadjacent. These changes suffice throughout the
proof of Theorem 1. In the last partition case the two differences
containing the cells of the last path now have at least eleven
vertices. The two exits at a tip violate exactly the property of
the union cut proved above. This handles that case of Theorem 2.

### When the first path is one edge

Let the direct edge be \(e\), with end words \(3,C\). The other
four odd cycles are pairwise nonadjacent by the
[two-edge theorem](FIVE_FLOW_ODD_SIX.md#two-edges-and-the-six-cut-exclusion).
Use the same four tests with \(q=9\).
Here strings denote unions of cells. Put
\[
             I=159D,\qquad J=89AB,\qquad K=4567,\qquad L=26AE .
\]
These are the comparisons between the last two paths. The edge
\(e\) joins the two differences in each comparison. Thus the
upper bound in (3) drops to twenty for \(I,L\) and for \(J,K\).
All four cost ten, and each is bare or large. Both \(I,J\)
are large because they contain the covered cell \(9\).

Each comparison shore between the first path and either other
path also costs at least ten. Only orders six and eight need
attention. If there is a link between the two triples, its end
on the first triple is a tip, as its mark uses \(e\).
That tip's sign word is from the other two path pairs. To reach
the other triple it must agree with its membership word on both
bits differing between the two marks. These are the only two
bits of agreement between sign and membership. Thus both
\(H\)-neighbors of that tip are in the shore. At order six
girth forbids this. At order eight a cycle would need a link
but would be chordless, impossible with all three neighbors
of this tip inside. This gives the required bound, including
for the strings \(23AB,2367,8ACE,46CE\).

The intersections of two large members among \(I,J,K,L\)
sharing a mark consist of just the common marked cell.
Each such cell has cost eleven by (1). In particular \(d_9=11\).
The edge \(e\) leaves two extra units in the distance count
(2), so its right side can be reduced to 42.
Four large members are impossible, since they would give
four cells of cost eleven.

We use three rows of the earlier
[cut inequalities](FIVE_FLOW_DIRECT_NINE.md#eighteen-cut-inequalities).
A string on the left denotes its boundary. On the right
\(S_i\) is the cost of the original bit test. Add all terms
in a column, including repetitions. The extra is added to the
left for the edge \(e\).

| Case | Left | Right | Extra |
| --- | --- | --- | ---: |
| 59 | \(L,5,9,23AB,2367,8ACE,46CE\) | \(S_1,S_2,S_4,S_8,I,A,6\) | 0 |
| 9C | \(K,L,5,9,9,C,6CF,23AB,2367,2367\) | \(S_1,S_2,S_2,S_4,S_4,S_8,S_8,I,6\) | 2 |
| 89D | \(L,5D,08A,23AB\) | \(S_1,S_2,S_4,A\) | 2 |

In each row, for every pair of possible words the right separates
them at least as often as the left, with at least the indicated
surplus for \(3,C\). Thus the left plus the extra is at most the
right. The checker verifies this directly, omitting only the
empty cells specified below.

* With three large members, reverse the bit order if necessary
  to make \(L\) bare. This interchanges \(I,J\) and \(K,L\)
  while fixing \(9\). Then \(2,E\) are empty, \(A,6\) are
  triples and \(d_5=11\) from \(I,K\). Row 59 requires
  \(10+11+11+40\le44+10+5+5\), impossible.
* With two large members, \(K,L\) are bare. The cells
  \(2,4,7,E\) are empty and \(5,6,A\) are triples. If cell
  \(C\) has at least seven vertices, its boundary is at least
  nine and \(6CF\) has at least ten vertices with two marks.
  Row 9C requires \(20+5+22+9+10+30+2\le77+10+5\).
* Otherwise cell \(C\) has at most five vertices. The test
  side with bit 4 set contains \(K\), and that with bit 1
  unset contains \(L\). Both have order at least 23 by the
  bare comparison argument. Thus \(CDF,08C\) have order at
  least 17 each. Since \(d_9=11\), the improved (2) gives
  \(d_0+d_F\le6\), so each constant cell has at most four
  vertices. Cells \(D,8\) therefore have at least eight
  vertices each. Both \(5D,08A\) have one mark and cost
  at least eleven. Row 89D requires
  \(10+11+11+10+2\le33+5\).

All cases contradict the inequalities. This proves Theorem 2.
\(\square\)

## Checking the argument and its limits

Run from the repository root with assertions enabled.

    python3 research/combinatorics/replay/check_five_flow_singleton.py

The [internal checker](replay/check_five_flow_singleton.py)
checks 4,096 possible graphs on the mark pairs, eight orientations,
120 pairs of words, the integer bounds for deletion and attachment,
and the three cut inequalities at eight.
These checks passed internally with Python 3.12.3. The passage from graphs to these
conditions is a written proof.

At connectivity nine, for a test independent of the marking, list the cyclic nine-cuts
with both shores of order at least 33. Discard a cut if its factor
edges on some even cycle cannot all belong to one alternating
matching. If \(r(D)\) counts the even cycles split by cut \(D\),
a counterexample requires
\[
                           \sum_D 2^{-r(D)}\ge1 .
\]
Indeed each choice of phases on the even cycles extends to one
of the markings in the theorem. A listed cut survives independent
uniform choices with probability \(2^{-r(D)}\). At least one must
survive every outcome. This last test ignores the odd-cycle
constraints and can be weaker than using the theorem directly.

The remaining possibility at connectivity nine is a large one-mark
cut for every admissible choice, possibly a different cut each time.
Minimum oddness permits applying the theorem again after
[switches and remarking](FIVE_FLOW_TRANSVERSALS.md#minimum-oddness-under-switches).
There is no exclusion here of all these cuts. At eight
the additional eight- and ten-cut alternatives also remain.
Neither unrestricted connectivity case follows.
