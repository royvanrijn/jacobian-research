# Prescribing every split of a Berge–Fulkerson cover

Ten independent binary choices can control exactly which triples
of a six-matching cover a five-cycle cover can retain. One graph
suffices for all \(2^{10}\) patterns. Even giving every vertex its
entire labelled neighbourhood can hide the choices if the matching
names are local. On a larger graph **any two matchings can be held
fixed** while retaining all 1,024 choices. Three cannot.

## From ten tests to twenty subspaces

Number the six perfect matchings of a Berge–Fulkerson cover.
Each edge belongs to two of them. Write \(m_i\) for the complementary
even subgraphs and \(L\) for their binary span. A split is a partition
of the slots into two triples. It **passes** if an even subgraph is
zero on edges labelled by pairs in one triple, one on pairs in the
other and arbitrary on crossing pairs. Reversing the shores gives
the same test. A three-space in \(L\) is **retained** if it is
contained in the span of five even subgraphs covering every edge
twice. The five subgraphs may depend on the three-space.

The [22-vertex separation](HECKE_BERGE_FULKERSON.md#a-22-vertex-separation)
already gives zero and ten successes on one graph, but no nine in
that census. The [four-split criterion](HECKE_PETERSEN_SPLITS.md#the-common-cycle)
limits which splits can use one common witness modulo \(L\).
Here each split can use its own witness.

**Theorem (Ten independent choices on one snark).**
For any integer \(h\ge1\) set \(s=\lceil 2h/3\rceil\).
There is a single simple cubic graph of order \(1700+144s\),
girth five and cyclic edge connectivity four, without a Petersen
colouring, with the following properties.

* For every set of splits there is an ordered Berge–Fulkerson cover
  for which exactly those splits pass. The ten choices are commuting
  transpositions of slots on disjoint regions, one per split.
* In each case the full-support three-dimensional subspaces of \(L\)
  are precisely the twenty distinct triple spans. A triple span is
  retained **if and only if** its split passes.
* The 1,024 covers are inequivalent under global slot permutation
  on the named graph. At every vertex they give identical induced
  radius-\(h\) balls up to a slot permutation for that ball. Even
  the positions of the vertices may be given.

In particular no nonconstant function of the ten outcomes, even
their disjunction, is determined by these observations. The graph
itself has five-cycle double covers, including ones obtained from
the all-passing labelling. The all-failing labelling obstructs a
particular type of overlap.

## One choice forbids exactly one split

Use the [open periods O, D and the spacer \(X\)](HECKE_SPLIT_SPECTRUM.md#gluing-the-pieces).
The period has two incoming and two outgoing ports. For a witness,
its **parity** is the sum of its two incoming bits. This is also
the sum of its outgoing bits, by adding the vertex equations.
In an uninterrupted chain of pieces this bit stays constant.

The three spacer labels partition the six slots into
\(P=\{13,45,26\}\), writing 13 for the pair of slots 1 and 3.
All joins have label 13. Call the four splits separating each pair
of \(P\) transverse. Here is the full transverse calculation on
the open periods. An asterisk allows either parity.

| Period | 124 | 234 | 125 | 235 |
|---|---|---|---|---|
| O | \(*\) | 1 | \(*\) | \(*\) |
| D | 0 | 1 | 0 | 0 |

For each other split, solutions exist with all four terminal
bits equal, zero if the chosen shore contains 13 and one otherwise.
The [checker](hecke-slice-profiles/replay/check_split_universal.py)
obtains these entries by elimination, with one independent variable
per crossing edge. It tests parity on one solution and on every
homogeneous direction. These data transport under slot permutations.
Reversing shores does not change parity since the joining edges
carry the same label.

Fix any partition \(P\) into pairs and any transverse split \(K\).
Apply one slot permutation to all pieces to send the original
partition and 234 to \(P,K\). Such a permutation exists by choosing
an orientation of each pair. A chain begins with D and continues
with copies of O, with at least one spacer between consecutive
periods. On transverse splits the D period fixes the required
parity to \([I=K]\). Assign an O period to each of any chosen
distinct transverse splits \(I\ne K\).

* In its initial state O agrees with D wherever it imposes a bit.
* To forbid \(I\), interchange the two slots in one pair of \(P\)
  inside that O period. Choose the pair taking \(K\) to \(I\).
  Indeed, up to reversing all three choices, distinct transverse
  splits differ at exactly one pair. This puts O's unique forced
  one at \(I\), where D requires zero.

The terminal labels are unchanged. Each such disagreement forbids
a witness, irrespective of how the ends of the chain are attached.
Conversely all remaining tests pass on closing the chain into a
ring with spacers. For a transverse split choose open solutions of
the required parity. Every spacer edge is free, so its vertex
equations are solvable for the indicated terminal values. Their
sum is zero and the spacer is connected. For other splits give
each spacer edge value zero if its pair lies in the chosen shore
and one otherwise. Each star has two ones. The prescribed terminal
values agree throughout, including after any switches.

## Four rings and their joins

Use the following star of rings, with the first row central.
Each row has one D followed by one O per assigned split.

| Spacer pairs | \(K\) | Assigned splits |
|---|---|---|
| 13,45,26 | 124 | 234,125,235 |
| 12,45,36 | 234 | 134,135 |
| 13,25,46 | 234 | 145,124,345 |
| 14,35,26 | 234 | 245,123 |

These assignments cover the ten splits once. The three leaves share
45, 13 and 26 respectively with the centre. Splice each leaf to the
centre using **two** edges in each ring of the common label, in
different spacers in the gap from the last O back to D. Remove
those two edges on each side and join corresponding ends across,
retaining their common label. This gives four edges between the
two graphs and leaves every star partitioned into pairs.

To see why no positive test is lost, solve separately on each ring.
Before splicing give each selected edge value zero if its label is
contained in the chosen shore and one otherwise. This already holds
on a nontransverse ring. On a transverse ring each selected edge
can be toggled on an internal cycle of its spacer, which is internally
bridgeless. Each spacer has at most one selected edge, so these changes
are independent. The resulting bits agree across every splice.
A negative test is still impossible, since every parity disagreement
lies between D and an O along an uninterrupted chain.

Use \(s\) spacers between successive periods within each chain.
In the closing gap with \(k\) selected edges put \(s\) spacers
at each end, and separate the \(k\) selected spacers by one unused
spacer between each two consecutive ones. This uses \(2s+2k-1\)
spacers there. Thus there are 14 periods, ten internal gaps and
four closing gaps with \(k=6,2,2,2\), giving
\[
  14\cdot110+8(18s+20)=1700+144s.
\]

### Why the graph remains a snark

The rings before splicing have the
[geometry of the spectrum construction](HECKE_SPLIT_SPECTRUM.md#the-full-interval-on-one-graph).
In each splice the deleted edges are disjoint and no end of one
is adjacent to an end of the other. The reserved spacers ensure
this remains true after the earlier splices. The four new edges
form a matching. A new cycle needs at least two of these edges
and paths of length at least two on both sides. A pentagon survives
in an untouched spacer.

Deleting the two edges on either side leaves a connected bridgeless
graph. Otherwise a cut of size at most three in the old graph
would be contained in the two deleted edges and at most one
additional edge. Every old cut of size at most three is a vertex
star, impossible with two disjoint edges. Thus a cut of size at most
three after splicing cannot split both sides. If it splits neither
it costs four. If it splits just one, restore the two edges on that
side. The cut around the vertices separated from the intact side
can only decrease. It must therefore isolate a vertex in the old
graph. It cannot isolate the complementary vertex there, since
a set containing all but one vertex has at least three new joining
edges and at least two internal cut edges. This proves the claim
inductively. The four joining edges at a leaf give a cyclic four-cut.
The obstruction to Petersen colouring in each untouched 110-vertex
period persists by the [restoration argument](HECKE_SPLIT_RANK.md#why-three-is-the-sharp-lower-bound).

### What is locally visible

Every path between distinct periods must cross at least \(s\)
intact spacers, even if it uses a splice. Crossing requires at least
\(3s+1>2h\) edges including the joins. A ball meeting a switched
period cannot reach a selected spacer either. Throughout such a ball
the slot permutation on the period fixes every surrounding spacer
and join label. Elsewhere the labels agree. This proves equality
of the observations. An untouched D contains all fifteen labels,
so a global permutation identifying two of the covers on named
edges must be the identity.

## Why the split tests are exhaustive here

All fifteen pairs occur. Thus the complement columns run through
all weight-four vectors in the even six-bit space. As in the
[annihilator argument](HECKE_SNARK_TRANSFER.md#why-arbitrary-changes-of-basis-do-not-evade-the-count),
they span that five-space and a full-support three-space must
annihilate a two-plane avoiding weight four. Its three nonzero
vectors must have weight two and be the three pairs on a triple.
This gives the twenty asserted spaces.

For a triple \(I\) let \(y(e)\) be the three complement bits on
an edge. They attain all seven nonzero values. The
[seven-direction test](HECKE_CYCLE_COVERS.md#what-one-eight-flow-can-and-cannot-give)
for retaining the triple asks whether for some nonzero linear
form \(c\) there is an even subgraph with
\[
  x(e)=[y(e)=v]\quad\text{when }c(y(e))=1,\qquad c(v)=1 .
\]
Changing \(v\) adds the restriction of a linear combination of
the three rows. Taking the sum of all bits and \(v=111\) is
exactly the split test. The other six forms already fail on a
single open D, allowing arbitrary terminal bits subject to the
vertex and fixed-bit equations. The checker verifies all
\(20\cdot6\) inconsistent systems, taking \(v\) to be the first
unit vector where \(c\) is one. Slot permutation preserves this
exhaustive test. A global witness would restrict to a local one.
This proves both directions, including after arbitrary changes
of basis.

## Which matchings have to move?

The controls can be chosen **after** specifying which transpositions
are allowed. This needs a larger graph, but just one initial labelling.

**Theorem (Exact control with restricted slot exchanges).**
For every \(h\ge1\) there is one cyclically four-edge-connected snark
with an all-passing cover and 90 disjoint regions. Given any graph
\(Q\) on the six slots, permit exchanges only of pairs in \(E(Q)\).
Write \(c_Q(I)\) for the number of these pairs separated by the
split \(I\). The attainable failure sets are exactly
\[
          F\subseteq\{I:c_Q(I)>0\}.
\]
Within the specified independent binary switches, exactly
\(\prod_{I\in F}(2^{c_Q(I)}-1)\) settings give \(F\). They are
distinct even up to global slot permutation on the named graph.
All have the same radius-\(h\) observations, and the same equivalence
between passing and retaining the two full-support triple spans
holds as before. Each switch can also be implemented by a sequence
of exchanges along alternating circuits of the two matchings. The
assertions concern the completed switches.

**Proof.**
If no allowed pair crosses \(I\), all exchanges preserve the three
types of edge labels relative to \(I\). Thus the split test cannot
change even under arbitrary sequences of allowed exchanges that
leave valid covers.

For sufficiency, take each of the ten splits in turn as anchor \(K\).
Partition the nine pairs crossing \(K\) into three perfect matchings
of the complete bipartite graph on its shores. For example, order
each triple cyclically and use the three shifts. For each of these
three pair partitions make one ring with anchor \(K\) and three O
periods, one per pair. Its switch at the period for \(p\) swaps \(p\)
and forbids exactly the split \(I\) obtained from \(K\) by that
transposition. Consequently each \((I,p)\) with \(p\) crossing \(I\)
occurs exactly once. Indeed swapping \(p\) back in \(I\) recovers
\(K\), and precisely one of the three matchings for \(K\) contains
\(p\).

To splice the 30 rings it suffices that the graph joining partitions
with a common pair is connected. Suppose otherwise and colour the
pairs in one component red, all others blue. Each pair appears, and
its colour is well defined since all occurrences are adjacent.
Across every split the red edges form a union of perfect matchings,
so their degrees across that cut are equal at all six vertices.
Fix two slots \(i,j\). Take them on the same shore. The differences
of their red adjacency indicators to the other four slots sum to
zero on **each** three-subset of those four. Subtracting these
integer equations makes the four differences equal, hence all zero.
Varying \(i,j\) makes the colouring constant, a contradiction.

Splice along a spanning tree, choosing any common pair on each tree
edge. A ring of tree degree \(d\) reserves \(2d\) distinct spacers
in the closing gap, spaced as before. The proof for four rings
applies at every splice, including the independent corrections on
the selected edges. There are 120 periods, 90 internal gaps and
30 closing gaps. The latter use \(2s+4d-1\) spacers apiece. Thus
the order is \(120\cdot110+8(150s+202)\).

For each \(I\) one has \(c_Q(I)\) allowed switches. Any nonempty
selection of these forbids \(I\), while all other tests are unaffected
by this selection. The choices use disjoint regions, giving the
product formula. Every O contains all fifteen labels, so each
switch changes some edge, and an untouched D fixes the naming.
On the boundary of the switched period the two exchanged slots
occur together or both are absent. Their symmetric difference there
has no dangling ends. Inside it is a union of even alternating
circuits, on each of which the exchange preserves the two perfect
matchings.

In particular, full control is possible exactly when no union of
components of \(Q\) has size three. One can choose **any two
matchings to leave fixed** and take the complete graph on the
other four slots. Fixing three makes full control impossible, even
without the switch restriction, since their incidences determine
the split with those three on one shore. Alternatively, just three
allowed pairs suffice if they partition the six slots. This keeps
the number of memberships in each pair fixed on every edge.
Two allowed pairs cannot suffice, since some union of components
then has size three.

## Marked Selmer interpretation

**Corollary (All transfer patterns on one marked twist).**
For each \(s\ge1\) there are infinitely many rank-zero twists of
the conductor-431 curve on which one fixed marked hyperplane of
the two-Selmer space supports all 1,024 transfer patterns. The
two-primary Tate–Shafarevich group is elementary. The edge primes
do not change between the different covers on a given twist.
On the larger construction the same conclusion holds with the
restrictions on slot exchanges just proved, including the option
of fixing any two of the six classes.

**Proof.**
The graph has cycle dimension \(851+72s\) and codimension
\(1699+144s\) in its edge coordinates. As in the
[marked spectrum construction](HECKE_SPLIT_SPECTRUM.md#the-same-marked-primes),
use one extra zero coordinate for the odd codimension, add one
free coordinate, and prescribe a nonsingular first pairing on
the even-dimensional space. Restrict to the hyperplane with the
free coordinate zero. Its marked cycles, addition and support
are exactly the data used in the proof. Only the six named
complements change. The larger graph has order
\(14816+1200s\), so again its cycle dimension and codimension
are both odd. The identical argument applies.

## Replay

Run from the repository root with Python 3.10 or later and
assertions enabled.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_split_universal.py
~~~

Besides the small linear systems used in the proof, the checker
constructs the 1,844-vertex graph for \(s=1\). It verifies all
stars and, for each of the 1,024 settings, tests all ten splits
on the assembled graph. It joins components on the free edges
and checks that every component receives an even number of
endpoints of the forced one-edges. This separate calculation
gives exactly the prescribed failure set in every case. The
proof for arbitrary lengths uses the parity and splicing arguments.
For the 16,016-vertex construction the replay checks all 90
single switches, the all-on and all-off choices and the 15 cases
using every switch avoiding a fixed pair of slots. The count for
arbitrary switch sets follows by the proof, without enumerating
\(2^{90}\) covers. There is no new arithmetic computation in this replay.
