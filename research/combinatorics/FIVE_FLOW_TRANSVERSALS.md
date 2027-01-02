# Three marks on different paths and switches of a minimum factor

Let \(G\) be a connected bridgeless loopless cubic graph of cyclic
edge-connectivity at least eight. Fix a spanning 2-factor \(F\) with
exactly six odd cycles. A **minimum factor** here minimizes the number
of odd cycles. The first two results apply to any such \(F\). The
third gives a restriction using minimality.

At cyclic connectivity nine it suffices to cover **one mark from
each of the three paths** in the [four sign tests](FIVE_FLOW_LABELS.md#four-marks-suffice-at-eight).
At eight, it suffices to do this for at least one choice out of
each complementary pair of transversals, with the same marking.
In particular, the three independent pairs behind the
[earlier obstruction](FIVE_FLOW_LABELS.md#a-fixed-factor-on-which-every-choice-falls-short)
always give a five-flow at eight. The earlier examples both have
oddness zero, as certified below.

For comparison, [Steffen, Theorem 2](https://arxiv.org/pdf/math/0607077v2#page=2)
uses the best separation of whole odd cycles among minimum
factors, with threshold twelve at oddness six.
[Mazzuoccolo and Steffen, Lemmas 2.3 and 2.4](https://arxiv.org/pdf/1412.5398#page=4)
change the signs along one path. We compare three intersections
of four failing shores and then vary the choices of signs on cycles.

## Transversals

Put \(M=E(G)\setminus E(F)\). Mark one vertex on each odd cycle.
Take a matching \(N\) along \(F\) missing exactly those six marks.
Write \(R=E(F)\setminus N\) and \(H=M\cup N\). The components of
\(R\) are pairs and six triples, each triple a mark and its two
factor neighbors, called tips. Call a set closed on \(R\) if it is
a union of these components. The components of \(H\) are three
odd-length paths pairing the marks and some even cycles.

Use four sign tests, giving the ends of the paths complementary
four-bit sign labels
\[
             (3,C),\qquad (5,A),\qquad (9,6)
\]
in hexadecimal, with a set bit denoting a positive sign. Use
complementary labels along every edge of \(H\). On each cycle
of \(H\) we may choose any of the six labels at a starting vertex.
A mark is **covered** if one of its tips has the complementary
label. A transversal chooses one end of each path. It is
attainable if we can cover all its marks simultaneously. Path
orientations and the order of the three pairs in the display do
not matter, since permuting the three complementary label pairs
and interchanging ends preserves the constraints. For one
transversal we can therefore give its three marks labels
\(6,A,C\), in any order. The other three then have labels \(3,5,9\).

To test attainability, first keep any chosen mark having a tip
at odd distance on its own path. For each of the others find a
tip on a cycle of \(H\), using distinct cycles for distinct marks.
This is necessary and sufficient. Tips on another path cannot
work. Two marks on different paths request different complementary
pairs, and separate cycles can always be assigned independently.

Write \(c(X)=|\delta(X)|\). A cut is cyclic if there is a cycle
on each side. The girth is at least eight, since a shorter cycle
would have at most seven exits and miss a whole odd cycle of \(F\).
Indeed each visited factor cycle supplies at least two vertices
as \(M\) is a matching.

**Theorem 1 (three different paths).** Suppose a transversal is
attainable. At cyclic connectivity at least nine, \(G\) admits
a nowhere-zero integer five-flow. At eight, if \(G\) has no such
flow, some cyclic eight-cut closed on \(R\) isolates two marks
of the opposite transversal from the other four. Its two-mark
shore has at least ten vertices.

### Three intersections in one shore

Fix a realization of the transversal as above. If all four
tests fail, the [cut classification](FIVE_FLOW_ODD_SIX.md#the-four-kinds-of-failure)
gives four shores \(S_1,S_2,S_4,S_8\), indexed by the four bits.
Each has eleven exits, is closed on \(R\), and contains precisely
the positive marks among marks. Every exit has its positive end
inside. If a test passes then [integral routing](FIVE_FLOW_LABELS.md#a-criterion-for-all-cut-sizes)
gives the claimed flow.

Give each vertex its membership word in the four shores. The
cell of word \(i\) consists of all vertices with that word and
has boundary \(d_i\). Words equal sign labels at marks. For an
edge whose ends have distinct words \(i,j\), the sign label at
the first end must agree with \(i\) on every differing bit.
Each covered cell costs at least nine. Indeed a tip opposite
the mark forces both its \(H\)-neighbors to stay in the same
cell. These lie in different additional pairs by girth and
closure, so the cell has at least seven vertices. Use odd
parity and cyclic connectivity, or the cubic forest bound
of at least \(h+2\) exits on \(h>0\) vertices. The same
bounds give five for any other marked cell.

Let \(T=\{3,5,9,6,A,C\}\). Charge an edge between distinct
cells one unit per end in \(T\). The charge is at most the
Hamming distance since distinct marked words differ in at
least two bits. The distances sum to 44. The total charge
is at least \(3\cdot9+3\cdot5=42\). Cell 0 is therefore empty.
Each exit of that cell uses at least one unit beyond the
charge. A nonempty cell 0 is closed on \(R\), has at least
two vertices, and has at least four exits by the same forest
or cyclic cut bound.

Put \(U=S_1\) and \(B_b=U\setminus S_b\) for \(b=2,4,8\).
These three sets contain the three pairs of marks from
\(3,5,9\), one pair each. We have
\[
       d_6+d_A+d_C+\sum_{b=2,4,8}c(B_b)
            \le c(U)+\sum_{b=1,2,4,8}c(S_b)=55.                 \tag{1}
\]
To see this, count one edge at a time. Inside \(U\) the
three set indicators are the complements of the last three
bits, and no covered cell occurs. Outside \(U\) only the
three covered cells are charged, as in the distance bound.
For an edge leaving \(U\), let \(r,s\) count set bits among
\(2,4,8\) at its inside and outside ends. The left charge
is \(3-r+\mathbf1_{\{s=2\}}\), and the right charge is at least
\(2+|r-s|\). The inequality follows since \(s\ge1\) by the
absence of cell 0.

### Small shores

Each \(B_b\) consists of two triples and possibly some pairs,
and has even boundary. Its complement contains at least four
triples. We show that its boundary is at least ten except
possibly for a cyclic eight-cut with at least ten vertices
in \(B_b\).

First consider any edge between its two triples. This must
be an \(M\)-edge. Write \(a,p\) for the membership words of
the two triples. They agree precisely in positions \(1,b\).
At least one endpoint has sign label different from its
membership word, since the sign labels are complementary
and \(a,p\) are not. That endpoint must be a tip. Its
sign label agrees with its word in the two positions where
\(a,p\) differ. Since all sign labels have weight two, the
other two positions must both disagree. Thus its \(N\)-neighbor
also belongs to \(B_b\), as the edge cannot cross in either
of those positions.

At order six this is impossible. The \(N\)-neighbor cannot
be in its own triple by girth, and is on a different factor
cycle from the other triple. Hence at order six the two
triples are disjoint with no joining edge and cost ten.
At order eight a cycle would be a chordless eight-cycle by
girth. It contains both triples and the extra pair as
consecutive blocks, so some edge joins the two triples. The
tip just identified would have all three neighbors inside,
a contradiction. An eight-vertex forest costs at least ten.
Larger shores give the asserted alternatives by parity and
connectivity.

By (1) the three boundaries sum to at most \(55-27=28\).
At least one must therefore be an eight-cut of the indicated
kind. This proves Theorem 1. \(\square\)

## How the eight-cuts overlap

**Theorem 2 (varying the transversal).** For fixed \(F,N\),
put an edge between two marks if some cyclic eight-cut closed
on \(R\) has a shore of order at least ten containing exactly
these marks. These edges form a matching \(J\). If the opposite
of some attainable transversal contains no edge of \(J\), a
nowhere-zero integer five-flow exists. In particular it suffices
that at least one transversal from each of the four complementary
pairs is attainable.

Suppose two different pairs share one mark, with witnessing
shores \(X,Y\). Write \(A=X\cap Y,\ B=X\setminus Y,\ D=Y\setminus X\)
and \(L=V(G)\setminus(X\cup Y)\). Their mark counts are
\(1,1,1,3\), respectively. All four cuts are odd by closure on
\(R\). Submodularity for \(X,Y\) and for \(X,V(G)\setminus Y\)
gives
\[
                c(A)+c(L)\le16,\qquad c(B)+c(D)\le16 .
\]
We have \(c(L)\ge9\) since both shores contain at least nine
vertices. Thus \(c(A)\le7\), and by exchanging \(X,Y\) assume
\(c(B)\le7\). Each of \(A,B\) is a forest of order at most five,
since its complement contains five triples. As \(|X|\ge10\),
both have order five, so \(G[X]\) has ten vertices and eleven
edges.

This is impossible at girth eight. Two disjoint cycles would
need at least sixteen vertices, and cycles meeting in just
one vertex require degree four there. Two distinct overlapping
cycles in a cubic graph contain three internally disjoint
paths with the same two ends. Indeed use a segment of the
second cycle off the first between successive visits, together
with the two arcs of the first cycle. Each pair of lengths sums
to at least eight, so the three paths together use at least
\(12-1=11\) vertices. This proves the matching assertion.

The first flow conclusion follows from Theorem 1. The union
of \(J\) and the pairing of the paths is bipartite since it is
a union of two matchings. The two color classes are opposite
transversals, neither containing an edge of \(J\). Attainability
of either suffices. \(\square\)

The proof also gives equality in (1) under failure with an
attainable transversal. Precisely one of the three pair cuts
costs eight, the other two cost ten each, and the three covered
cells cost nine each.

### Three pairs after suppressing paths

First install \(N\) only on the even factor cycles. Paths in
the resulting union with \(M\) pair all vertices of the six
odd cycles. Call this the virtual matching. The paths have odd
length, so replacing them by single edges preserves endpoint
sign relations.

Suppose the odd cycles can be partitioned into three pairs
with every virtual edge staying within a pair. This allows
edges returning to their own cycle. In each pair parity
gives a virtual edge between the two cycles. Mark its ends
and finish \(N\) on the odd cycles. The three selected paths
persist. All tips are on cycles of \(H\), and tips in different
pairs use disjoint families of cycles. Thus **every** transversal
is attainable, proving a five-flow at connectivity eight or
more. Neither the lengths of the paths nor minimality of the
factor enter this argument.

## Minimum oddness under switches

**Theorem 3 (switching and paths between marks).** Suppose
\(\omega(G)=6\). Exchange membership in \(M,N\) on any subset
of the cycle components of \(H\), leaving the paths unchanged.
For every such switch, the new factor has six odd cycles with
one mark each.

For a simple path \(P\) between two different marks, let
\[
  w(P)=|E(P)\cap M\cap E(H_{\rm paths})|
     +\sum_{Z}\min\bigl\{|E(P)\cap M\cap E(Z)|,\
                         |E(P)\cap N\cap E(Z)|\bigr\},            \tag{2}
\]
where \(H_{\rm paths}\) consists of the three path components
and \(Z\) ranges over the cycle components of \(H\). Then
\(w(P)\ge1\). If the cyclic edge-connectivity is at least nine
and \(G\) has no five-flow, \(w(P)\ge2\) for every such path.
At eight the same counterexample assumption excludes a
single switch in which two paths between four distinct marks
each use just one edge of the switched perfect matching.

Indeed, write \(M',N'\) for the switched matchings. The new
2-factor is \(R\cup N'\), since \(M'\) is perfect. It consists
of whole pairs and triples of \(R\), so the parity of each
cycle is the parity of the number of its marks. There are just
six marks, and minimum oddness requires at least six odd cycles.
Hence every mark is on a different odd cycle. In particular
this conclusion holds simultaneously for the whole family of
switches, including switches of several cycles at once.

For fixed \(P\), (2) is the minimum of \(|E(P)\cap M'|\)
over all switches by independent choices on each cycle.
Zero would put the two marks on one factor cycle. One would
join two different odd cycles by a matching edge, so the
[one-edge theorem](FIVE_FLOW_DIRECT_NINE.md#one-direct-edge-suffices-at-cyclic-connectivity-nine)
applies at nine. Two such paths with four different marks
in the same switch give the [two-edge theorem](FIVE_FLOW_ODD_SIX.md#two-edges-and-the-six-cut-exclusion)
at eight. The simultaneous switch is essential here.
\(\square\)

For example, after deleting the matching edges on the three
paths of \(H\), any remaining path between marks must use
edges of **both** matchings on some one cycle of \(H\). At
nine a counterexample requires two units of cost in (2), even
if all paths are considered separately. This tests the whole
switch family without requiring the same switch to minimize
costs on different paths.

Switching preserves \(H\), \(R\) and coverage for the old
marks. Its additional use is to change which marks can be
chosen together on the new odd cycles. Theorems 1 and 2 apply
again after remarking each switched factor.

## Testing the need for minimum oddness

Use the numbering of the [two earlier graphs](FIVE_FLOW_LABELS.md#a-phase-that-fails-on-a-graph-where-the-other-phase-works).
The factor has six 9-cycles on successive blocks of \(0,\ldots,53\)
and a 54-cycle on \(54,\ldots,107\), in order. On the long
cycle phase zero pairs positions \(0,1\), then \(2,3\) and so
on. Phase one starts at position 1 and wraps around.

**Theorem 4 (examples and limits).** Both earlier graphs have
oddness zero. There is also a simple cubic graph of girth and
cyclic edge-connectivity nine with the same factor lengths
for which the maximum number of covered marks for the displayed
factor is **two**, even over all markings and both phases. It
too has oddness zero.

For the third graph join \(54+j\) to entry \(j\) of this list
starting at zero.

~~~text
0 27  9 18 38 49  1 11 32 23 42 53  5 14 31 20 41 50
12  8 45 22 36 34 10  3 52 40 26 30 16  4 35 24 39 46
19 29 13  2 44 48  7 15 28 21 43 51  6 17 33 25 37 47
~~~

Here are even factors obtained by switching **all** cycle
components of \(H\) in phase zero. The [checker](replay/check_five_flow_transversals.py)
builds the factors, verifies degree two everywhere, and
traces all components.

| Graph | Marks | Resulting cycle lengths |
| --- | --- | --- |
| [First, connectivity eight](FIVE_FLOW_LABELS.md#a-phase-that-fails-on-a-graph-where-the-other-phase-works) | 0, 9, 18, 27, 37, 45 | 108 |
| [Second, connectivity nine](FIVE_FLOW_LABELS.md#a-fixed-factor-on-which-every-choice-falls-short) | 0, 9, 19, 27, 36, 45 | 40, 68 |
| Third, connectivity nine | 0, 9, 18, 32, 38, 49 | 28, 80 |

For the third graph the [connectivity bound](FIVE_FLOW_LABELS.md#connectivity-at-nine)
reduces the lower bound to routing nine units between every
pair of disjoint closed neighborhoods of three-vertex paths,
after verifying girth nine. All 37,260 tests pass. Each short
cycle has nine exits and a disjoint cycle outside it.

To verify coverage, replace the three-edge paths through
matched pairs on the long cycle by the virtual matching.
This preserves component and parity relations on the short
cycles and their tips. The two virtual matchings are isomorphic
with the short cycles retained. On short cycle \(i\) map position
\(j\) to position \(a+bj\bmod 9\) on cycle \(k\), with the
following triples \((k,a,b)\) in order of \(i=0,\ldots,5\).
\[
      (4,8,-1),\ (2,1,1),\ (5,1,1),\
      (0,2,-1),\ (3,8,-1),\ (1,3,-1).
\]
The checker verifies this permutation sends the phase-zero
edges to the phase-one edges. For each of the \(9^6\) phase-zero
markings, follow the three paths from unvisited marks and
record parity from their first ends. A tip on a path works
exactly when it is on its mark's path at odd distance. For a
tip on a cycle, parity determines the requested starting label
that would cover the mark. Group the requests by label for
each cycle. Take unions of the automatically covered marks
with one group per cycle carrying requests, maximizing the
cardinality. This is exhaustive since an unrequested label
adds no marks and can always be replaced by a requested one.
The frequencies are

| Maximum per marking | 0 | 1 | 2 | 3 or more |
| --- | ---: | ---: | ---: | ---: |
| Markings in each phase | 160,537 | 268,925 | 101,979 | 0 |

This proves the claims. \(\square\)

### Internal verification

Run from the repository root with assertions enabled.

    python3 research/combinatorics/replay/check_five_flow_transversals.py

The internal Python 3.12.3 run also checks all 120 word
pairs for (1), the exceptional pair \(0,1\), the tip constraint
and the numerical overlap bounds. The proofs of Theorems 1
through 3 are independent of this finite replay.

## Remaining implication

At oddness six a counterexample at nine must have no attainable
transversal for **any** marking of **any** minimum factor and
must satisfy the two-unit path bound for every such choice.
At eight each marking must miss both members of some
complementary pair of transversals, and every attainable
one forces the indicated eight-cut for the opposite choice.
The earlier four-mark criterion remains available when the
covered marks are concentrated on two paths.

The three graphs above do not give examples with minimum
oddness six. There is no proof here that the switch constraints
force an attainable transversal at nine, or sufficient
transversals at eight. Ruling out these remaining families,
or obtaining flows without such coverage, is still required.
