# Five-flows with six odd cycles in a factor

Let \(G\) be a connected bridgeless loopless cubic multigraph with
cyclic edge-connectivity \(\lambda_c\ge6\). A cyclic cut has a cycle
on each side. Fix a spanning 2-factor \(F\) with exactly six odd
cycles. Let \(M=E(G)\setminus E(F)\), and let \(A_F\) be the simple
graph on the six odd cycles with two adjacent when an edge of \(M\)
joins them. Even cycles of \(F\) are allowed. The factor need not
minimize oddness.

**Theorem 1 (two edges).** If \(\lambda_c\ge7\) and \(A_F\)
contains a matching of size two, \(G\) has a nowhere-zero five-flow.
Given the two edges and the factor, at most four integral routing
tests suffice. At \(\lambda_c=6\) the same conclusion holds under
the cut exclusion below. In particular it holds if no cyclic
six-cut has exactly four edges of \(M\).

If three matching edges pair all six odd cycles,
[Theorem 4](#three-matching-edges-at-connectivity-six) removes
the cut exclusion at six. A separate [directed path test](#a-directed-path-between-two-marks)
works even without two direct connections.

In Theorem 1 the two edges let us change the signs of four
vertices without changing any other sign. If every choice failed,
the four cuts would generate a family closed under unions and
intersections. Its cut sizes after deleting the two edges are
additive in the sense of inclusion-exclusion. This forces four
separate sets around the endpoints, three of them too small for
the available factor edges.

For comparison, [Mazzuoccolo and Steffen, Theorem 1.2](https://arxiv.org/pdf/1412.5398#page=2)
covers oddness at most four at cyclic connectivity six.
[Steffen, Theorems 1.2 and 1.3](https://arxiv.org/pdf/1306.5645#page=2)
uses the minimum number \(\mu_2\) of common edges of two perfect
matchings. At \(\mu_2=3\) the latter bound gives twelve. If the
oddness is six and \(\mu_2=3\), take the complement of the first
matching. Each of its odd cycles needs at least one endpoint of
a common edge by parity of the second matching. Thus there are
exactly six odd cycles, and the three common edges pair them.
Theorem 4 below then applies at six. At seven Theorem 1 needs
only two of the three connections. The [four-cut bound](FIVE_FLOW_SIGNS.md#four-cuts-at-one-less-connectivity)
works at ten without a condition on \(A_F\).

## The four kinds of failure

Mark one vertex on each odd cycle. Take a matching \(N\) in
\(F\) covering all vertices except the marks, and put
\(R=E(F)\setminus N\). The components of \(R\) are pairs and six
three-vertex paths centred at the marks, called triples. The
components of \(H=M\cup N\) are even cycles and three odd-length
paths pairing the marks. Use alternating vertex signs \(b_v=\pm1\)
on each component of \(H\). Write \(c(S)=|\delta(S)|\) and
\(b(S)=\sum_{v\in S} b_v\). By [integral routing](FIVE_FLOW_SIGNS.md#from-signs-to-flows)
and [lifting](FIVE_FLOW.md#counting-and-lifting), a five-flow
exists if no shore \(S\) satisfies
\[
                            5b(S)>3c(S).                             \tag{1}
\]
Call such a shore a failure. A mark disagrees if it is positive
outside \(S\) or negative inside \(S\).

**Lemma 2 (classification).** Every failure is cyclic, with one
of the following rows. Every crossing edge of \(H\) has its
positive end in \(S\). The three edge columns count cut edges.

| Row | \(c(S)\) | \(b(S)\) | \(M\) | \(N\) | \(R\) | Disagreeing marks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 6 | 4 | 4 | 2 | 0 | 1 |
| B | 6 | 4 | 4 | 1 | 1 | 0 |
| C | 7 | 5 | 5 | 2 | 0 | 0 |
| D | 11 | 7 | 7 | 4 | 0 | 0 |

**Proof.** By the [separated pair lemma](FIVE_FLOW_PAIRS.md#a-separated-pair-in-each-failed-cut)
both shores contain an entire odd cycle. For clarity write
\(d=b(S),\ k=c(S)\), let \(t\) count disagreements, \(r\)
crossing \(R\)-edges, and \(u,v\) crossing \(M,N\)-edges,
respectively, whose negative end is inside. Matching cancellation
gives
\[
 k_M=d+2u,\quad k_N=d-3+t+2v,\quad
 a=2d-k=3-t-r-2u-2v .
\]
Then \(d<3a\) by (1), and \(d\equiv k\equiv a\pmod2\) by
cubicity. Thus \(6\le k\le5a-4\), forcing \(a=2,3\) and
\(u=v=0\). For \(a=2\) only \(d=4\) is possible and \(t+r=1\).
For \(a=3\) we get \(d=5,7\) and \(t=r=0\). \(\square\)

A nonempty induced forest on \(h\) vertices has at least \(h+2\)
exits, by cubicity. We will repeatedly use this count on both
sides of a cut.

## Two edges and the six-cut exclusion

Take two edges \(D=\{e_1,e_2\}\) of \(M\) joining four distinct
odd cycles in pairs. Mark their four endpoints, denoted collectively
by \(W\). Choose \(N\) on those cycles and on all even cycles.
Temporarily put no \(N\)-edges on the two remaining cycles.
The paths of this partial \(H\), apart from the two isolated
edges of \(D\), pair all vertices of those two cycles. Since both
orders are odd, some path joins the two cycles. Mark its ends
\(p,q\) and complete \(N\) on the two cycles. The path persists.
All its internal vertices are outside the two cycles.

Give \(p\) sign \(+\) and \(q\) sign \(-\). The two neighbors of
\(q\) in \(F\) are on cycle components of \(H\), since all three
paths have already been specified. Fix the signs on these components
so that at least one of those neighbors is positive. Fix all other
cycle signs arbitrarily. On each of \(e_1,e_2\) choose either
endpoint to be positive, the other negative. These are the four
tests of Theorem 1.

The **cut exclusion** for this construction at connectivity six
is the absence of a cyclic six-cut with all of these properties.

* It has four \(M\)-edges and two \(N\)-edges.
* One shore contains exactly two marks, from different paths of \(H\).

Indeed in row A the shore containing fewer marks has two. They are
both positive or both negative, hence come from different paths.
Below we prove Theorem 1 whenever row A is impossible for the four
tests. The cut exclusion suffices. It may depend on the choices of
marks and \(N\).

### A family of oriented cuts

Suppose all four tests fail and row A is impossible. Delete the
two edges of \(D\) for the comparison, writing
\(M_0=M\setminus D\) and \(c_0(S)=|\delta_{G-D}(S)|\).
The signs outside \(W\) are fixed. Orient \(M_0\cup N\) from
positive to negative. Call \(S\) admissible when it contains
\(p\), excludes \(q\), and no oriented edge enters \(S\).
All four failing shores are admissible. Their traces \(S\cap W\)
are the four transversals, meaning choices of one end of each
edge of \(D\).

Admissible sets are closed under intersections and unions. Call
them closed on \(R\) if they have no crossing \(R\)-edges.
This condition is also preserved by intersections and unions.
For an admissible set closed on \(R\), put
\(s(S)=\sum_{v\in S\setminus W}b_v\). The boundary counts are
\[
          k_{M_0}=s(S),\qquad k_N=s(S)-1,\qquad
          c_0(S)=2s(S)-1\equiv1\pmod4.                              \tag{2}
\]
Indeed \(N\) misses \(p\) in addition to the vertices of \(W\),
and \(k_N\) is even since it counts all crossing factor edges.
In particular \(c_0\) is modular on these sets, meaning
\[
 c_0(X)+c_0(Y)=c_0(X\cap Y)+c_0(X\cup Y).                          \tag{3}
\]
For sets that can cut \(R\), the left side is at least the right
side by ordinary cut submodularity.

Consider a trace of size one or three. Exactly one deleted edge
crosses, so \(c=c_0+1\). On each side there are at least two
marked triples if the set is closed on \(R\). Thus \(c\ge6\).
If \(c_0=5\), (2) gives three crossing \(M_0\)-edges and two
\(N\)-edges. Orient the crossing deleted edge with positive end
inside. This gives row A, contrary to hypothesis. Thus \(c_0\ge9\).
If at most one \(R\)-edge crosses, each side still has at least
five vertices from the triples and \(c_0\ge5\).

Compare two failing shores with transversals differing in one
choice. Their intersection and union have traces of sizes one
and three. A row B shore has \(c_0=4\). Two such shores are
impossible together, since even allowing two cut \(R\)-edges
each side of either resulting cut contains at least four vertices
from the triples, so each \(c_0\ge5\). With one row B and one
other row, at most one resulting cut crosses \(R\), since there
was just one crossing of \(R\) in total. Submodularity would give
\(4+9\ge5+9\), impossible. Thus no test can have a row B failure.

All four shores are now closed on \(R\). Adjacent transversals
must satisfy \(c_0(X)+c_0(Y)\ge18\), so only row D can occur.
This reasoning applies to **any** failure of any of the four
tests, by choosing a failure of a neighboring test for comparison.

It follows that every admissible set closed on \(R\) with
nonempty trace has \(c_0\ge9\). To check the remaining cases,
a two-element transversal with \(c_0<9\) would give a failure
of size at most seven by (2) after assigning the indicated signs.
A two-element trace consisting of a full pair has \(c=c_0\)
and at least nine vertices on each side, so (2) gives the bound.
With trace \(W\) the only smaller possibility is \(c=c_0=5\)
with exterior equal to the triple at \(q\). Both neighbors of
\(q\) would be negative by the orientation condition, contrary
to their choice. With empty trace we still have \(c_0\ge5\)
by the triple at \(p\) and the forest count.

### Intersections of the four three-element traces

Each union of adjacent failing shores has cost \(c_0=9\) by
(3) and the two lower bounds of nine. Thus for each \(i\in W\)
there is an admissible set \(T_i\) closed on \(R\) with trace
\(W\setminus\{i\}\) and cost nine. Any intersection of two or
three distinct \(T_i\) also has cost nine. Apply (3) successively,
using the lower bound on both resulting sets as long as the
intersection has nonempty trace.

Let \(K=\bigcap_i T_i\). Its cost is at most nine by (3), so by
(2) it is five or nine. To rule out five, group vertices by
\[
                J(v)=\{i\in W:v\notin T_i\}.
\]
For \(U\subseteq W\), the union of cells with \(J(v)\subseteq U\)
is \(\bigcap_{i\notin U}T_i\). The cost of this union is nine
for \(1\le |U|\le2\). Compute costs with the affine expression
\(2s-1\) in (2), assigning the constant term to \(K\). If the
cost of \(K\) were five, each singleton cell would contribute
\(9-5=4\), and each two-element cell would contribute
\(9-5-2\cdot4=-4\). The union of the cells with \(|J(v)|\le2\)
is itself a union of admissible sets closed on \(R\). Its cost
would be
\[
                              5+4\cdot4-6\cdot4=-3 ,
\]
which is impossible. Hence \(c_0(K)=9\).

### The four separate regions

Put \(Z_i=\{v:J(v)=\{i\}\}\). Each contains the triple at \(i\).
Both \(K\) and \(K\cup Z_i\) are admissible, closed on \(R\),
and of cost nine. No edge of \(G-D\) joins distinct \(Z_i\):
an oriented edge would enter one of the corresponding sets and
an \(R\)-edge cannot cross either. Let \(h_i\) count the edges
from \(Z_i\) to \(K\) in \(G-D\). Equal costs give exactly
\(h_i\) edges from \(Z_i\) to the exterior of \(K\cup Z_i\) in
that graph. Thus
\[
                     \sum_i h_i\le9,\qquad c(Z_i)=2h_i+1.          \tag{4}
\]
The extra edge is the deleted edge incident to \(i\). Each
\(Z_i\) and its complement contain at least three vertices, so
\(h_i\ge2\). At least three of the \(h_i\) equal two.

When \(h_i=2\), the cut has size five, and the complement contains
the other five triples. Therefore \(Z_i\) is exactly its triple.
The two edges from \(K\) enter negative vertices there, and the
two edges going to the exterior leave positive vertices. All
four are incident to the two neighbors of \(i\) in the triple.
Each neighbor has one \(M_0\)-edge and one \(N\)-edge. Thus the
two edges from \(K\) reach the same negative neighbor, including
an \(N\)-edge. In particular \(K\) splits the factor cycle
containing \(i\).

These are at least three distinct split cycles. Yet (2) gives
exactly four crossing \(N\)-edges at \(K\), and no \(R\)-edge
crosses. This allows at most two split cycles, a contradiction.
This proves Theorem 1. \(\square\)

## A directed path between two marks

Here the marks and \(N\) can be arbitrary. Orient \(H\) from
positive to negative and allow travel on \(R\) in both directions.

**Theorem 3 (directed path).** Suppose that in one alternating
signing there is a directed simple path \(L\) from a negative
mark \(p\) to a positive mark \(q\), avoiding the four triples
centred at the other marks. At \(\lambda_c\ge7\) this signing
passes. At \(\lambda_c=6\) suppose two signings for the same
\(H\) have the same directed path, with the same endpoint signs,
and give **different unordered partitions** of the other four
marks into their two positive and two negative marks. At least
one signing passes. In either case \(G\) has a nowhere-zero
five-flow.

For instance, take an \(M\)-edge \(xy\) between two odd cycles
and mark factor neighbors \(p,q\) of \(x,y\), respectively.
Test the signs \(-,+,-,+\) on \(p,x,y,q\). They extend precisely
when all prescriptions in each component of \(H\) agree with
alternating signs there. The three edges then give \(L\).
For connectivity six, if there is an \(H\)-path component pairing
two of the other four marks disjoint from these four vertices,
reverse its signs. This changes the partition as required.

**Proof.** Along \(L\), membership in a failing shore cannot
increase on an \(H\)-edge by Lemma 2. If \(p,q\) agree with the
shore, membership has to increase from zero to one. This excludes
rows C and D, proving the first assertion. In row A there is no
crossing of \(R\), so the unique disagreement is at one endpoint
of \(L\). The two endpoints have equal membership, constant along
the path. In row B the unique crossing of \(R\) must occur on
\(L\), increasing membership once. Thus in either case the
membership is constant on every \(H\)-step of \(L\), and every
crossing of \(R\) is on \(L\).

Suppose both signings fail at connectivity six. Take one failing
shore per signing and label each vertex by its two membership
bits. Each of the four classes, or corners, contains exactly one
of the other four marks. This follows from the different partitions
and agreement of those marks with their signs. Their entire triples
stay in their respective corners since any crossing of \(R\) is
on \(L\). The comparison of two six-cuts is related to
[Mazzuoccolo and Steffen, Claims 3.6–3.8](https://arxiv.org/pdf/1412.5398#page=8).
Here the extra two marks need a parity calculation.

For a corner \(U\), the degrees in \(R\) are two at marks and one
elsewhere. Thus modulo two
\[
 |U|\equiv 1+{\bf1}_U(p)+{\bf1}_U(q)+|\delta_R(U)|.
\]
All crossings of \(R\) between corners lie on \(L\), and the
\(H\)-steps of \(L\) preserve the label. Summing changes of
\({\bf1}_U\) along \(L\) gives
\(|\delta_R(U)|\equiv{\bf1}_U(p)+{\bf1}_U(q)\pmod2\).
Consequently all four corner cuts are odd by cubicity.

Each corner cut has size at least five by the forest count and
cyclic connectivity. Equality forces the corner to consist of
just its triple, since the complement contains at least nine
vertices. Two adjacent corners cannot both have cut size five.
Their union would be one side of a failing cut splitting two
distinct odd factor cycles, requiring at least four factor edges.
Rows A and B have only two. Here every odd cycle has length at
least six since its boundary is cyclic.

The two cuts have total size twelve. Either opposite pair of
corner cuts has total size at most twelve by submodularity,
complementing one shore for the second pair. Thus each opposite
pair contains a cut of size five, since \(7+7>12\). This forces
two adjacent corners with five exits each, a contradiction.
Integral routing finishes the proof. \(\square\)

## Three matching edges at connectivity six

**Theorem 4 (three edges).** If \(A_F\) has a perfect matching,
then \(G\) has a nowhere-zero five-flow also at \(\lambda_c=6\),
without any cut exclusion. Give the six ends of the three
corresponding matching edges the marks. For any fixed signs on
the cycle components of \(H\), at least one of the eight choices
on its three paths passes.

In particular, at oddness six, \(\mu_2=3\) suffices throughout the
range of connectivities in this note, by the parity argument in
the introduction.

**Proof.** Write \(D_3\) for the three edges between marks and
\(M_*=M\setminus D_3\). Direct \(M_*\cup N\) from positive to
negative with the fixed signs. The only other vertices are the
six marks. Suppose all eight choices fail.

### Pairs from six-cuts

Collect the pairs of marks obtained on the two-mark side of any
six-cut closed on \(R\) with four crossing \(M\)-edges and two
crossing \(N\)-edges, restricting to pairs from different edges
of \(D_3\). These distinct pairs form a matching \(J\).
Indeed if two pairs share exactly one mark, the four corners
of the two cuts contain \(1,1,1,3\) marks in some order, with
their triples. Since each corner is closed on \(R\), all four
cuts are odd. As in Theorem 3, opposite costs sum to at most
twelve, hence two adjacent corners have just five exits each.
Both would consist of single triples, forcing one of the original
cuts to split two factor cycles. This is impossible.

Call a pair active with sign \(+\) if such a two-mark shore has
no entering directed edge of \(M_*\cup N\), and active with sign
\(-\) if such a shore has no leaving directed edge. In row A the
two marks on the two-mark side have the same sign, and the pair
is active with that sign. These definitions use only the fixed
signs. Take a choice of positive marks splitting every edge of
\(J\) and of \(D_3\). Such a choice and its complement exist by
alternating on the paths and even cycles of the union of the two
matchings. Call their failing shores \(T,T'\). Neither is in row A.
Their traces are exactly their respective positive marks.

For any shore \(X\) put
\[
 w(X)=|\delta_{G-D_3}(X)|+5|\delta_R(X)|.
\]
This is a submodular cut function. For a set closed on \(R\) with
no entering directed edge, \(w\) is a multiple of four. Indeed
the \(M_*\)- and \(N\)-counts both equal the sign sum off the
marks and the latter count is even. By the table,
\(w(T),w(T')\le8\), including in row B.

### Intersecting an active pair with a failed test

Take a positive active pair and a witnessing shore \(A\). Thus
\(w(A)=4\). For \(X=T\) or \(T'\) consider \(A\cap X\) and
\(A\cup X\). They have respectively one and four marks and no
entering directed edges. At most one \(R\)-edge crosses either
cut. We have
\[
              w(A\cap X)\ge4,\qquad w(A\cup X)\ge8.                 \tag{5}
\]
For the intersection one edge of \(D_3\) crosses. There are at
least two vertices of its marked triple inside. With a crossing
of \(R\), the forest count gives \(w\ge4-1+5=8\). Otherwise the
whole triple gives \(w\ge5-1=4\), with equality only if this
intersection consists of that triple.

For the union the exterior has two marks from different edges of
\(D_3\), both outside \(X\). Both shores have at least five vertices
from the marked triples, so at least six edges cross. A crossing
of \(R\) gives \(w\ge6-2+5=9\). Otherwise \(w\ge4\) is divisible by
four. Equality at four would give two crossing \(M_*\)-edges and
two crossing \(N\)-edges, putting the exterior pair in \(J\).
But the choice defining \(X\) splits all pairs of \(J\).

Submodularity gives equality throughout (5) since \(4+8=12\).
Thus \(A\cap X\) is just its triple. Both resulting sets are
closed on \(R\), so \(X\) itself is closed on \(R\) since \(A\)
is. In particular \(X\) is in row D and \(w(X)=8\).
All four edges leaving the triple in \(G-D_3\) point out,
so both factor neighbors of the mark are positive. Using both
\(T\) and \(T'\) shows this for both marks of the active pair.
Reversing the fixed signs and complementing all shores gives the
corresponding negative assertion. In particular a pair cannot
be active with both signs.

### Counting edges from the triples

We use two elementary consequences of cyclic connectivity six.
There is no cycle of length at most five. Such a cycle would have
at most five exits, while its complement contains a whole odd
factor cycle. Also on a cyclic six-cut no two crossing edges meet.
Otherwise moving their common endpoint to the other side preserves
cycles on both sides, since the vertex has internal degree at most
one, and decreases the cut.

For a positive active pair let \(U\) be the union of its two
triples. There is no edge of \(G-D_3\) between the triples since
their tips are positive and the marks have no remaining matching
edge. There are eight outgoing edges from \(U\) in \(G-D_3\).
Let \(k\) of these have their other endpoint in \(A\setminus U\).
Since \(w(A)=4\) and the sets are closed on \(R\),
\[
                         c(A\setminus U)=2k-4.                       \tag{6}
\]
We claim \(k\ge6\). The set \(A\setminus U\) is nonempty since
\(U\) alone has cost eight. If \(k\le4\), it has at most two
vertices by (6) and the forest count. It must consist of one
\(R\)-pair, so \(k=4\). Its two \(N\)-edges go to tips of
the same marked triple, since the two triples are on different
factor cycles. This makes a 5-cycle, impossible. If \(k=5\),
two of the five edges to \(A\setminus U\) come from the same
one of the four tips. This excludes a cyclic six-cut. Hence
\(A\setminus U\) is a forest of order at most four. Each of the
five edges arrives at a negative vertex with at most two such
incidences, so there are at least three vertices. Parity and
the forest count force a tree of order four. The repeated tip
and the path between its two neighbors then give a cycle of
length at most five. This proves the claim. Consequently at
most two of the eight edges from \(U\) leave \(A\).

Now suppose there are two distinct positive active pairs with
witnesses \(A_1,A_2\). For \(X=T\) or \(T'\) let \(V_X\) be the
union of the two triples \(A_i\cap X\). Again it has eight exits
in \(G-D_3\). Write \(h_X\) for the number going to \(X\setminus V_X\).
This time \(w(X)=8\) and the remaining mark contributes one
edge of \(D_3\), giving
\[
                         c(X\setminus V_X)=2h_X+1.                   \tag{7}
\]
The remaining triple implies \(h_X\ge2\). Equality would make
\(X\setminus V_X\) exactly that triple. Its two incoming edges
from \(V_X\) would both reach negative tips. Those tips have no
other incoming edges from outside \(X\) by the orientation
condition. Thus a negative tip receives both its \(M_*\)- and
\(N\)-edge from \(V_X\), impossible since the three triples are
on distinct factor cycles. Hence \(h_X\ge3\).

Every edge counted by \(h_X\) leaves its corresponding \(A_i\),
since \(A_i\cap X\) is just one triple. The two choices \(T,T'\)
use different triples of each pair. The bound following (6) gives
\[
                        6\le h_T+h_{T'}\le2+2,
\]
a contradiction. Thus at most one pair is active with each sign.

### Returning to four tests

If both signs occur, the two distinct pairs are disjoint and each
meets two of the three edges of \(D_3\). Choose an edge meeting
both pairs. With only one active pair, choose an edge meeting it.
On this edge give the endpoint in each active pair the sign
opposite to its active sign. These prescriptions agree because
the two active signs, if present, are opposite. Write \(p\) for
the resulting positive mark and \(q\) for the negative one. Row A
is now impossible in all four remaining tests. If there is a
positive active pair, \(q\) has positive factor neighbors as
proved above. With only a negative active pair, reverse all signs
and complement the failing shores to obtain the same situation.
If neither sign occurs, take any edge of \(D_3\) and choose \(q\)
with a positive factor neighbor, again reversing all signs first
if necessary.

The other two edges serve as \(D\) in Theorem 1. Its construction
can use the chosen edge \(pq\) as the third path. Its proof
needed just the positive neighbor at \(q\) and the impossibility
of row A for those four tests. Hence they cannot all fail. This
contradiction proves Theorem 4. \(\square\)

## Internal checks

Run `python3 research/combinatorics/replay/check_five_flow_odd_six.py`
from the repository root. The script checks the integer rows,
the cell and region counts and the six-cut corner calculation.
It uses the integral router from
[the sign tests](replay/check_five_flow_signs.py) on two simple
50-vertex cubic graphs. In each, \(F\) consists of six 7-cycles
and an 8-cycle.

* At connectivity seven take \(D=\{\{0,25\},\{7,32\}\}\) and
  \(p=14,q=39\). Neighbor 40 of \(q\) is positive.
  The set \(\{0,\ldots,24\}\) witnesses row D at mask zero.
  The other three masks give full words. The first 7-cycle
  supplies a cyclic seven-cut.
* At connectivity six, \(\{0,\ldots,13,42,43\}\) witnesses row A
  and supplies a cyclic six-cut. The path \(28,29,36,35\) meets
  Theorem 3. Reversing the signs on the isolated \(H\)-edge
  \(\{0,14\}\) gives a full word.
* On the second graph move the marks to the ends of
  \((0,14),(29,36),(23,12)\). Use bit \(j\) to make the second
  endpoint of edge \(j\) positive instead of the first, starting
  at bit zero. For the fixed signs in the script the failing masks
  are \(3,4,6\), with the same row A shore at \(4,6\).
  Reversing all fixed signs gives failing masks \(1,3,4\).
  Thus the eight tests in Theorem 4 include genuine failures in
  each run.

To check the lower bounds on connectivity, a spanning tree
determines each cut up to complementation from the subset of tree
edges it crosses. The script checks all 16,122,225 nonempty subsets
of size below seven in the first graph and all 2,138,409 below
six in the second. It adds the other cut edges by taking symmetric
differences of precomputed boundaries of rooted subtrees. For
each cut below the threshold it verifies that the smaller side
is a forest by deleting vertices of degree at most one. These
are checks of examples, with no assertion of minimum oddness or
dependence of the proofs on the computations.

## Remaining range

At oddness six and cyclic connectivity seven through nine, any
counterexample must have, **for every minimum factor**, all
edges of \(A_F\) incident with one common vertex or all contained
in a triangle, allowing isolated vertices. Indeed, edges must
intersect pairwise. If there are edges \(ab,ac\) and an edge
missing \(a\), that edge must be \(bc\), and no further edge can
meet all three. At six no perfect matching of \(A_F\) is possible. If
two disjoint edges are present, every construction of Theorem 1
must encounter the specified obstruction of row A. Thus throughout
this range a counterexample of oddness six requires \(\mu_2\ge4\).
In all four connectivities the applicable directed path test must
also be unavailable. No argument here forces
one of the tests to apply to every graph in the remaining range.
