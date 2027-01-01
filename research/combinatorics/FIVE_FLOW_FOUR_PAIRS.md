# Four pairs of marks in the six-odd-cycle problem

Let \(G\) be a connected bridgeless loopless cubic multigraph of
cyclic edge-connectivity at least seven. Let \(F\) be a spanning
2-factor containing exactly six odd cycles and put \(M=E(G)\setminus
E(F)\). A cyclic cut has a cycle on each side. The graph \(A_F\)
has the odd cycles as vertices and records adjacencies by edges
of \(M\), ignoring loops and repeated edges.

The [two-edge theorem](FIVE_FLOW_ODD_SIX.md#two-edges-and-the-six-cut-exclusion)
already gives a five-flow if \(A_F\) contains two disjoint edges.
Thus we consider a star, a triangle, or the empty graph, allowing
isolated vertices. We obtain a further necessary condition on **four
different pairs** in all three cases. With one direct edge the four
pairs must form a specified four-cycle. We also give a sufficient
condition in terms of repeated contacts along one factor cycle.

For context, [Steffen, Theorem 2](https://arxiv.org/pdf/math/0607077v2#page=2)
uses the best separation of whole odd cycles among minimum factors,
with threshold twelve for oddness six.
[Mazzuoccolo and Steffen, Theorem 1.2 and Lemma 2.4](https://arxiv.org/pdf/1412.5398#page=2)
prove the result at connectivity six for oddness at most four
and use [changes of path signs](https://arxiv.org/pdf/1412.5398#page=4).
In our comparison the two cuts may have eleven edges each. The
extra information comes from keeping a neighborhood of one mark
together and, in the empty case, deleting individual triples.

## Marks and cuts

Mark one vertex on each odd cycle. Take a matching \(N\) in
\(F\) missing exactly the six marks. The components of
\(R=E(F)\setminus N\) are pairs and six triples, each triple a
path centred at a mark. Call the two other vertices of a triple
its tips. Write \(H=M\cup N\). It consists of even cycles and
three paths of odd length. Call their endpoint sets \(P_1,P_2,P_3\).

Use choices for which **all four tips at the two marks of \(P_3\)
are on cycle components of \(H\)**. In the nonempty case first
choose any edge \(e\) of \(M\) joining different odd cycles and
require that the first path be this single edge.

These choices exist. Start with \(N\) on the even cycles. For the
prescribed edge mark its ends and install \(N\) on its two cycles.
Otherwise start with all odd cycles unmarked. In the partial
\(H\), apart from paths already chosen, the paths pair the
vertices on the remaining odd cycles. Some path must join two
different such cycles by parity. Mark its ends and install \(N\)
on those cycles. Repeat until all three paths are chosen. None
of these paths has an internal vertex on either of the last two
cycles. The condition on \(P_3\) follows. The results apply to
any choices satisfying the stated requirements.

Define \(J\) on the six marks. Include the pair \(u,v\) from
different \(P_i\) if a cyclic cut of size at most ten crosses
no edge of \(R\) and has a side with exactly the marks \(u,v\).
This does not require the two corresponding odd cycles to lie
entirely on that side. The shore has even order by its decomposition
into two triples and pairs. Thus the cut has size eight or ten.
Let \(J_{6,4}\) use just such cuts with six edges in \(M\) and
four in \(N\).

**Theorem 1 (four pairs).** Suppose that \(G\) has no nowhere-zero
five-flow. For every choice as above the following hold.

* If \(A_F\) has an edge, \(J_{6,4}\) contains all four edges
  between \(P_2\) and \(P_3\).
* If \(A_F\) is empty, \(J\) has at least four edges. More
  precisely, let \(\{i,j\}=\{1,2\}\). For each of the two perfect
  matchings between \(P_i\) and \(P_3\), either \(J\) contains
  an edge of that matching or every vertex of \(P_i\cup P_3\)
  has a neighbor in \(P_j\) in \(J\).

In particular, at cyclic connectivity nine the empty case requires
at least four different cyclic ten-cuts even when there are
arbitrarily many even cycles. Failure of the required pattern for
just one choice certifies a five-flow.

## Comparing two sign choices

Give alternating signs \(b_v=\pm1\) on the components of \(H\).
Write \(c(X)=|\delta(X)|\). A failure is a set \(X\) with
\(5\sum_{v\in X} b_v>3c(X)\). Use the
[classification and routing criterion](FIVE_FLOW_ODD_SIX.md#the-four-kinds-of-failure).
Under the counterexample assumption every signing has a failure.
Only the following two rows are possible.

| \(c(X)\) | Sign sum | Crossing \(M\) | Crossing \(N\) |
| ---: | ---: | ---: | ---: |
| 7 | 5 | 5 | 2 |
| 11 | 7 | 7 | 4 |

In both rows \(X\) is closed on \(R\), contains exactly the
positive marks, and has the positive end inside on every crossing
\(H\)-edge. Its complement is a failure for the reversed signs.
At most two factor cycles split, since each costs at least two
\(N\)-edges. Each side contains a whole odd cycle. Every odd cycle
has at least seven vertices by its cyclic boundary. Hence each
side has at least \(7+3+3=13\) vertices. A nonempty induced forest
on \(h\) vertices has at least \(h+2\) exits by cubicity.

Compare two signings differing only on one path other than the
third, with failures \(X,Y\). Set
\[
 I=X\cap Y,\qquad O=V(G)\setminus(X\cup Y).
\]
Each has exactly two marked triples, one from each unchanged
path. The cut identity gives
\[
 c(I)+c(O)=c(X)+c(Y)-2|E(X\setminus Y,Y\setminus X)|.             \tag{1}
\]

In the empty case all odd cycles are pairwise nonadjacent. In
the nonempty case we will flip the first path, and the four
other odd cycles are also pairwise nonadjacent by the two-edge
theorem. Thus there are no edges between the two triples of \(I\),
nor between those of \(O\).

Choose which endpoint \(q\) of \(P_3\) is positive. We can
give a tip \(x\) of \(q\) negative sign independently of all
path choices. Its \(M\)- and \(N\)-neighbors must both be in
\(I\), since a negative vertex inside cannot have a crossing
\(H\)-edge. Neither neighbor belongs to either triple of \(I\).
For its own triple this follows from girth at least seven, and
for the other from nonadjacency. The neighbors cannot be in
the same other \(R\)-component, again by girth. Indeed a cycle
of length below seven would have fewer than seven exits and
miss at least one of the six odd cycles, since every vertex on
it uses at least one factor edge and hence each visited factor
cycle contributes at least two vertices. We conclude that
\[
                      |I|\ge 3+3+2+2=10.                            \tag{2}
\]
Its complement contains four triples, so \(c(I)\le10\) would
make this cut cyclic. Either of the two equal-sign pairs can be
put in \(I\) by choosing the signs before the comparison.

### One direct edge

Flip the single edge \(e\) with ends \(P_1\). This edge joins
the two differences in (1), so \(c(I)+c(O)\le20\).
In \(G-e\) orient the other edges of \(H\) from positive to
negative. No oriented edge enters \(I\), since none enters either
failure there. No oriented edge leaves \(O\).

For \(I\), cancellation in the two matchings gives
\(k_M=s,\ k_N=s-2\), where \(s\) is the sign sum on \(I\).
Indeed the ends of \(e\) lie in neither \(I\) nor \(O\).
The \(N\)-count is even since it counts all crossing factor
edges. Thus \(c(I)=2k_N+2\equiv2\pmod4\), and the same holds
for \(O\) by sign reversal. Each has at least six vertices
and its complement at least twelve. By the forest count and
cyclic connectivity both costs are at least seven, hence at
least ten. Both must equal ten with counts \(6,4\).

Choose any one mark in each of \(P_2,P_3\) to be positive.
Apply (2) to ensure the intersection cut is cyclic. There are
four choices, each giving its prescribed edge of \(J_{6,4}\).
This proves the first assertion.

### No direct edge

Fix \(i,j\) and a perfect matching between \(P_i\) and \(P_3\)
having no edge of \(J\). Choose either of its edges as the two
positive marks of these paths, apply (2) and flip path \(j\).
Consequently \(c(I)\ge12\) by parity and the missing edge.
By (1), \(c(O)\le10\). The other edge of the matching is missing
as well, so \(O\) is a forest of order at most eight, since its
complement contains four triples.

In fact **\(O\) consists of just its two triples**. Otherwise it
contains one extra \(R\)-pair and must be a tree, because a
forest of order eight and boundary at most ten is connected.
The pair must join the two triples. Both joining edges must be
in \(M\). An \(N\)-edge to a triple would put the pair on that
odd cycle and the other joining edge would directly join two odd
cycles. Also the two \(M\)-edges meet different ends of the pair.

Consider the joining edge at the triple from \(P_3\), reversing
both signings and complementing \(X,Y\) so \(O\) is the common
inside. Its endpoint in that triple has a fixed sign across the
two tests. If it is the mark it is positive. If it is a tip its
\(N\)-edge leaves \(O\) by the tree structure, so it too is positive, as that edge
crosses at least one of the two complemented cuts. The endpoint
in the extra pair is then negative in both tests. Its \(N\)-edge
would have to stay in \(O\), impossible since the two joining
edges already connect the three \(R\)-components of the tree.

Write \(Z_1,Z_2\) for the two complemented failures, and \(T\)
for either triple in \(O\). Each has five exits, and there is no
edge to the other triple. Put \(a_l=|E(T,Z_l\setminus T)|\).
Since \(Z_1\cap Z_2=O\), we have \(a_1+a_2\le5\). For some
\(l\) we have \(a_l\le2\). Deleting the triple gives
\[
          c(Z_l\setminus T)=c(Z_l)-5+2a_l\le10.                    \tag{3}
\]
The remaining shore has at least ten vertices and its complement
at least thirteen. The cut is cyclic and closed on \(R\). Its
two marks are the surviving mark of \(O\) and one end of path
\(j\). Using both triples in (3) gives a neighbor in \(P_j\)
for each mark of \(O\). Interchanging which matching edge is
positive and choosing the tip sign afresh gives the same
conclusion for the other two marks.

If the second alternative occurs even once it gives four distinct
edges to \(P_j\). Otherwise, for each \(i=1,2\) the two disjoint
perfect matchings between \(P_i\) and \(P_3\) each supply an
edge. Again there are four distinct edges. This proves Theorem 1.
\(\square\)

## A test without chosen marks

There is a useful consequence that can be checked directly on
\(F\). Count cuts once, identifying complementary shores. Start
with the following list.

* If \(A_F\) is empty, take cyclic cuts of size eight or ten.
* Otherwise fix any one direct edge \(e\) as in Theorem 1.
  Take cyclic ten-cuts missing \(e\) with six edges in \(M\).
  On the two odd cycles meeting \(e\), require that every crossing
  factor edge belong to the unique factor matching missing the
  endpoint of \(e\) on that cycle.

In either list discard any cut whose crossing edges on some even
cycle cannot all be in one of its two alternating matchings. For
each remaining cut \(B\) let \(r(B)\) be the number of even cycles
it splits. A necessary condition for a counterexample is
\[
                            \sum_B 2^{-r(B)}\ge4.                   \tag{4}
\]
Indeed, choose the matchings independently and uniformly on all
even cycles, then complete the construction of the three paths.
Any particular listed cut survives the even choices with probability
\(2^{-r(B)}\). Every outcome needs at least four survivors by
Theorem 1, since two different two-mark sets cannot come from
the same unoriented cut. In the nonempty case the cuts in that
proof leave both ends of \(e\) outside. Taking the mean proves
(4). The condition holds separately for **every** direct edge.
For example if every candidate splits an even cycle, at least
eight distinct candidates are needed.

## Repeated contacts along one cycle

This test uses no mark choices. For a cycle \(C\) of \(F\), let
\(t\) count a collection of vertex-disjoint subpaths of \(C\)
such that each subpath has an \(M\)-edge to every odd factor
cycle other than \(C\) itself. Write \(d(D)=|\delta(V(D))|\)
for an odd factor cycle \(D\). Chords of \(D\) do not count.

**Theorem 2 (contacts).** Each row of the following table suffices
for a nowhere-zero five-flow. The last column applies to all odd
factor cycles other than \(C\).

| \(C\) | Minimum \(t\) | Additional condition |
| --- | ---: | --- |
| Even | 8 | none |
| Even | 7 | \(d(D)\le11\) |
| Odd | 10 | none |
| Odd | 9 | \(d(D)\le11\) |
| Odd | 8 | \(d(D)\le9\) |

In fact every alternating sign test passes. The odd rows apply,
for example, to a star with its centre at \(C\). In the even
rows there need be no direct adjacencies between odd cycles.

**Proof.** In a failure let \(j\) count edges of \(C\) in the
cut, so \(j=0,2,4\). At least \(t-j\) subpaths are wholly on
one side. Each such subpath accounts for at least one distinct
crossing matching edge per intact odd cycle on the opposite
side, excluding \(C\). The total budget is at most seven.

We will also use a bound for one intact odd cycle \(D\).
The sign sum on \(D\) is plus or minus one by cancellation in
\(N\). Chords in \(M\) cancel too. All crossing edges to \(C\)
from \(D\) have the same sign at \(D\), so there are at most
\((d(D)+1)/2\) of them.

For \(j=0\) the opposite shore has three marks. At most two of
their cycles split. Thus \(t\ge8\) is impossible. At \(t=7\)
there must be just one intact cycle opposite and it must supply
seven exits, violating the bound when \(d(D)\le11\).

For \(j=4\) all other cycles are intact. The smaller number of
other odd cycles on a side is three if \(C\) is even and two
if it is odd. This requires at least \(3(7-4)=9\) or
\(2(8-4)=8\) exits respectively.

For \(j=2\) at most one other cycle splits. If \(C\) is even
there are at least two intact odd cycles on each side, requiring
at least \(2(7-2)=10\) exits. For odd \(C\) the same argument
works unless the intact odd cycles other than \(C\) divide
one against three. In that case \(t\ge10\) already needs eight
exits. For \(t=8,9\), if any whole subpath faces three intact
cycles we need at least \(t-2+2\ge8\) exits. Otherwise one intact
cycle supplies at least \(t-2\) exits, exceeding the respective
bounds of five and six. This exhausts the table. \(\square\)

## Internal checks

Run `python3 research/combinatorics/replay/check_five_flow_four_pairs.py`
from the repository root. The script supplies four simple cubic
graphs with the following specified factors. Each has cyclic
edge-connectivity at least seven. No claim is made that any
of these factors minimizes oddness.

| Example | Factor | \(A_F\) | Pairs in \(J\) | Passing path choices out of eight |
| --- | --- | --- | ---: | ---: |
| Empty | six 7-cycles and a 42-cycle | empty | 0 | 7 |
| Triangle | six 7-cycles and a 36-cycle | triangle and isolates | 1 | 8 |
| Star | six 9-cycles | five-leaf star | 1 | 8 |
| Even | six 7-cycles and a 42-cycle | empty | 0 | 8 |

In the first graph the initial signs fail on the vertices
\(0,\ldots,20\), \(42,\ldots,51\) and \(62,\ldots,71\) taken
together. The sign sum is seven and the cut size eleven.
The condition on the four tips at the third path holds in the
first, second and fourth examples. The path indices can be
permuted to put this path last. In the triangle the first path
is the edge joining 0 and 7. The last two examples check
Theorem 2 with nine and seven disjoint subpaths respectively.
The routing code is [the integral sign test](replay/check_five_flow_signs.py).

To check small cuts the script constructs and verifies three
spanning trees in which each edge is used at most twice. A cut
of size at most six therefore crosses some tree at most four
times. For the cuts closed on \(R\) it contracts the pairs
and triples and verifies two edge-disjoint spanning trees. A
cut of size at most ten crosses one of those trees at most five
times. In each search it enumerates all nonempty subsets of
tree edges through the indicated size. The subset determines
the shore up to complement by parity on tree paths. The script
checks the other edges by symmetric differences of subtree
boundaries and tests for cycles on both original shores by
deleting leaves and isolated vertices. The proofs above are
independent of these computations.

## Remaining range

At oddness six and cyclic connectivity seven through nine,
a counterexample would have to meet Theorem 1 for every minimum
factor and every allowed marking, and avoid the contact conditions.
Neither the impossibility of these cut families nor a guarantee
of enough contacts has been established. In particular high cyclic
connectivity alone does not impose the distribution of contacts
used in Theorem 2 by any argument here.
