# Three exterior pairings at a degree-five deletion

The [one-of-four conjecture](KEMPE_PARITY.md#what-would-finish-a-direct-proof)
is open here. We can settle which exterior connections can occur
simultaneously. For one boundary colouring the three noncrossing
pairings are completely independent. Even after specifying one
nonempty switch, the other two pairings before and after it are free.
For all switches **in the same exterior**, the stronger condition of a
[common second bit can fail](KEMPE_COMMON.md) even at order 42.

The third pairing also gives positive results. It certifies repairs
for eight of the thirteen possible triples remaining in the
[degree-sum 27 calculation](KEMPE_FIVE.md#the-degrees-of-the-five-neighbours).
All thirteen occur on a single internally six-connected sphere and
one full colouring there supplies repairs for all of them.

## Pairings and their boundary partitions

Use colours in \(\mathbb F_2^2\) and denote the three nonzero linear
forms by \(A,B,C=A+B\). The dual strands for \(A\) cross the edges
whose endpoint colours differ in \(A\). Every triangle has two such
edges. In a properly coloured triangulated disk the strands give
circles and a noncrossing perfect pairing of the boundary transitions.
We allow an empty pairing. Each edge carries exactly two of the three
strands, labelled by the changing forms, so the three edge types are
\(AB,AC,BC\). The dual vertex in a triangle meets one of each type.

This is the setting of [Dvořák and Lidický, §1.2, Observation 4 and
Theorem 5](https://arxiv.org/pdf/1907.04066#page=4). Identifying the
boundary ends at a single exceptional dual vertex gives their plane
near-cubic graph. For a fixed boundary word the signs of their Kempe
chain signature are determined by the paired edge types. They use
switches preserving a signature to obtain equalities of extension
counts and membership in a cone. We ask about simultaneous realization
in a single colouring, without making any assertion about the counts.

Recall the [region rule](KEMPE_FIVE.md#what-information-crosses-a-ring).
Draw just the arcs of one pairing in a disk. Two boundary vertices
are in the same block if no arc separates them. In a realization this
is exactly connectivity through vertices of the same bit. Closed
strands do not affect connections between boundary vertices. The
regions form a tree under adjacency across arcs. The partition
recovers the pairing by matching the two transitions between each
pair of adjacent regions.

Forcing connectivity within each block suffices. For two distinct
blocks of the same bit take the first three regions on the tree
path between them. The middle region has the opposite bit. Its
contacts occur between the two branches on both sides in cyclic
order. Indeed the two arcs leading into the branches occur in
the boundary of this region, separated on either side by at least
one boundary segment, possibly with further arcs in between.
Joining the original blocks would cross a forced opposite-bit
connection. Thus no extra merger is possible.

## Independent realization with short separators excluded

Call a triangulated disk suitable for gluing if its interior vertices
have degree at least five, all triangles are facial, there is no
induced four-cycle and every induced five-cycle has a common neighbour
in the disk. In particular a pentagon coned to its centre is suitable.
A simple sphere with these short-cycle properties and minimum degree
five is internally six-connected in the sense used
[here](KEMPE_FIVE.md). A chord of a short separating cycle would
give a smaller separation, and a common neighbour of an induced
pentagon occupies a whole side by faciality of the five triangles.

**Theorem (Independent pairings).**
For every \(n\ge5\) there is one triangulated disk with induced
boundary of length \(n\) and \(O(n^4)\) vertices with the following
property. For **every** proper boundary word and **any** three
noncrossing pairings of its respective transitions there is a proper
extension with precisely those pairings. Gluing this disk to any
suitable disk on the same boundary gives an internally six-connected
sphere. The other disk need not be coloured.

**Proof.**
We first give a filling used in the construction. It works for any
simple polygon of length \(k\ge5\), with any proper four-colouring of
its vertices. Add two concentric cycles \(R,S\) of length \(6k\),
indexed cyclically, and an apex joined to every \(S_j\). Join \(S_j\)
to \(R_j,R_{j+1}\). For polygon vertices \(u_i\) join \(u_i\) to
\(R_{6i},\ldots,R_{6i+6}\). Thus the triangle at \(u_{i-1}u_i\)
has third vertex \(R_{6i}\). These edges triangulate the polygon.

Give the apex colour 0. Write a column as the ordered pair of colours
\(R_j S_j\). At the shared columns \(6i\) choose among
\(12,31,23\) so the first entry avoids the two endpoint colours.
At a vertex of colour 0 choose its two shared columns equal, which
is possible by avoiding both neighbouring colours. Such choices are
disjoint since zeros are nonadjacent. Consecutive columns \(ab,cd\)
must have \(c\notin\{a,b\}\), \(d\ne b\), and each column must
have different entries with its second entry nonzero. Across a zero
use two rounds of the cycle \(12,31,23,12\) starting at the chosen
column. At a nonzero vertex rotate the names \(1,2,3\) cyclically
so its colour is 1. The four walks below join all possible endpoint
choices while avoiding 1 in the first entry.

~~~text
31 02 31 02 31 02 31
31 02 31 23 02 31 23
23 01 23 01 23 02 31
23 01 23 01 23 01 23
~~~

Every new vertex has degree at least five, and each polygon vertex
gains seven neighbours. Here are the details ensuring we can use
this filling even along a face of a larger graph.

1. An excursion between distinct polygon vertices with only new
   interior vertices and at most four edges must have adjacent ends
   on the polygon. Reaching the apex and returning takes at least
   six edges. Otherwise the \(R\)-indices at the ends differ by
   at most two cyclically, forcing the two fans to overlap at a
   shared column. Hence an induced cycle of length at most five
   meeting the filling and at least two polygon vertices must return
   along their common edge. A path between the fans along \(R\)
   passes the shared column. A detour through \(S\) of at most two
   steps between \(R\)'s can only join equal or consecutive positions.
   In either case a fan edge is a chord unless the excursion uses
   just the shared vertex, giving a face.
2. With just one polygon vertex \(u\), the remaining path joins
   two of its fan positions in at most three steps. A single step
   gives a face. An intermediate \(R\) in the fan is a chord to
   \(u\), and the complementary way round the cycle is too long.
   A path through just one \(S\) between two \(R\)'s gives a chord
   between them. The only longer induced possibility, up to reversal,
   is \(u,R_j,S_j,S_{j+1},R_{j+2},u\), with common neighbour
   \(R_{j+1}\).
3. Within \(R,S\) alone a short cycle lies in a linear strip of
   triangles, since indices change by at most one per step and the
   circumference is at least 30. This strip has only facial induced
   cycles, by successively removing its end triangles. With the apex,
   an induced cycle other than a face must use two nonadjacent
   \(S\)'s and just \(R\)'s between them. The only possibility
   through length five, up to reversal, uses
   \(S_j,R_{j+1},R_{j+2},S_{j+2}\) with common neighbour \(S_{j+1}\).

Now draw three copies of each diagonal of the boundary polygon,
one per form. Use straight chords slightly perturbed with endpoints fixed.
Separate the copies and avoid triple interior intersections.
Within each family two chords cross only for alternating ends.
Make every crossing a vertex. Replace each segment between successive
vertices along a diagonal by two internally disjoint paths of lengths
six and seven in a narrow strip. Leave the polygon sides unchanged.
The resulting plane graph has simple facial boundaries. Indeed
deleting any vertex leaves it connected, since every surviving piece
of each original diagonal can reach the boundary and the second paths
introduce no cut vertex. Every cycle using a new segment has length
at least six. Fill every inner face by the construction above. All
sizes and the graph were chosen before the word and pairings. There
are \(O(n^4)\) crossings and the fillings are linear in the sum of
face lengths. Before filling, a short cycle in the glued graph can
only use edges of the given disk. The three checks apply separately
to every filling and prove the gluing assertion.

For each form, in each prescribed block, join successive members in
linear boundary order. Use the existing side for adjacent vertices
and otherwise activate the corresponding diagonal for that form.
No two active diagonals of the same form cross. An interior crossing
therefore has at most two bit requirements. Any two distinct forms
are independent, so assign a colour satisfying all requirements
there. Boundary colours already satisfy theirs. On an active segment
use the path with the parity needed to alternate between the two
colours giving the specified bit, even for equal endpoint colours
and odd otherwise. All other paths have unrestricted interiors and
can be coloured properly with the given ends. Complete the face
fillings. All required connections now exist and no block can merge
by the region rule. \(\square\)

For later use the same construction realizes any triple on length
three or four as a disk alone. For length three there are no diagonals
and the face itself works. For length four every inner face of the
drawing with all the diagonals uses a new segment, so again has
length at least six.

## Before and after one chosen switch

**Theorem (One prescribed switch).**
Fix \(n\ge5\), a proper word, the three pairings, and a nonempty
subset \(P\) of the \(A\)-pairs. Let \(t\) change exactly at their
ends on the boundary. Prescribe arbitrary noncrossing pairings for
\(B'=B+t\) and \(C'=C+t\). There is a disk realizing all five
pairings, the last two after switching just the paths of \(P\) and
ignoring closed strands. The disk has induced boundary and the same
gluing guarantee as above.

For empty \(P\) the pairings must stay unchanged. For nonempty \(P\)
the realizing disk and colouring may depend on \(P\) and both desired
responses.

**Proof.**
We will use two auxiliary plane networks to design the triangles
that the selected paths traverse. In such a network the three forms
are called \(X,Y,Z=X+Y\). At each trivalent vertex there is one edge
of each type \(XY,XZ,YZ\). Boundary ends are called ports. We allow
parallel edges and arcs with just two ports and no internal vertex.
Any proper disk colouring gives such a connected network by duality.

First observe that if there is an \(X\)-path between ports, we can
remove all closed \(X\)-strands preserving all three pairings. Every
internal vertex lies on an \(X\)-strand. By connectedness, whenever
there is a closed strand some \(YZ\) edge joins a path to a closed
strand. In a small disk around that edge and its two trivalent ends
there are four outgoing legs, two \(XY\) and two \(XZ\). Change the
\(X\) routing to the other noncrossing pairing of the four. This
inserts the opened circle into the path. For like-type pairs just
join each pair. For unlike-type pairs put a vertex on each join and
connect the two by \(YZ\). Each of \(Y,Z\) has just two local ends,
hence its boundary pairing is unchanged. The joined path retains all
other attachments of the two strands, so connectedness persists.
This works also for a two-edge circle. Iterate.

Orient the remaining \(X\)-paths and record on each the word of
left and right sides on which the \(YZ\) legs leave it. Cutting along
all paths leaves only \(YZ\) edges within the regions. On any path
edge we can insert a string of vertices with any side word having
even counts of both letters. Join the new legs in consecutive pairs
separately on either side in a narrow neighbourhood of that edge.
The two end types of the replacement are the original type, and all
port pairings stay unchanged. Hence two words \(W,V\) with matching
letter parities admit the common expansion
\(W\,\mathrm{reverse}(W)\,V\) by appending to the first and
prepending to the second.

Construct a network for each of the following triples of boundary
bits using the independent pairings theorem.
\[
       (X,Y,Z)=(t,B,B'),\qquad (X,Y,Z)=(t,C,C').
\]
Use \(P\) for the \(X\)-paths in both. First contract boundary edges
on which all three effective bits are constant. These are precisely
the unselected \(AC\) edges in the first network and unselected
\(AB\) edges in the second. This removes no port of a requested
pairing. At least two edges remain. If just two remain, both have
the same type containing \(X\), so use a single arc of that type.
Otherwise take the dual of the constructed disk. Open all closed
\(X\)-strands as above.

The two systems of \(X\)-paths have the same endpoints and pairing.
Orient corresponding paths alike. For one such path, the number
of legs into either side is congruent modulo two to the number of
\(Y\)-ports strictly in the corresponding open boundary interval.
Indeed cut along this path alone and count the ends of the \(Y\)
strands left on that side. The two counts of ports differ modulo
two by the number of \(A\)-transitions in the interval. This is
even since the chosen pair belongs to the original noncrossing
\(A\)-pairing. Thus we can give corresponding paths identical side
words. Pad each word also by \((LR)^{12}\) at both ends. The two
networks have opposite choices of \(XY,XZ\) at the start of each
path, since exactly one of \(B,C\) changes there. They remain
opposite throughout by alternation.

Make a single strip of triangles for each common path. Begin at
the first selected rim edge with the vertices on its left and
right. At a letter \(L\) advance the left vertex by one edge, joining
the new vertex to the current right vertex to form a triangle.
Advance the right vertex at \(R\). End the strip at the other rim
edge of the pair. Every step along either side has type \(BC\).
The transverse edges alternate \(AB,AC\), following \(XY,XZ\) of
the first network. These colours agree with the given rim at both
ends. Along a side of the strip \(A\) is constant and both \(B,C\)
change at every step. The parity counts above give exactly the
differences of the two endpoint colours.

In each region between strips restore all omitted boundary edges.
For \(A\) use the unselected pairs of the original pairing, each
inside a single region. For \(B\) take the connections of the
\(YZ\) edges left in that region in the first network. For \(C\)
use those in the second. These are noncrossing separately and cover
exactly the required transitions, including every leg for both
\(B,C\). Fill the region by the independent pairings theorem.

Now \(A\) has all its prescribed pairs. The \(B,C\) routings
reproduce \(Y\) in the respective networks. Switching the selected
paths translates the colours by a constant in each region, leaving
its three internal routings unchanged. Every transverse edge
interchanges \(AB,AC\). Thus \(B,C\) now follow \(Z\) in their
respective networks, as \(Y\) and \(Z\) used the very same edges
in the cut regions of the auxiliary networks. This proves the
required pairing assertions.

For the geometry, draw the strips along disjoint arcs with their
ends widened to the specified rim edges. Consecutive ends meet
only at their shared rim vertex. All intermediate side vertices
are fresh. The region boundaries are simple polygons. Following
a region replaces each arc by its side path, with a single vertex
between consecutive ends if there is no intervening rim edge.
Each rim vertex belongs to just one such region. If a pair joins
adjacent rim edges one side path closes up at their common vertex,
bounding a region on its own. Each region has a long side by padding.

Before any identification of end vertices a strip is built by
attaching triangles with fresh vertices, so every induced cycle is
a triangle. The padding gives more than five vertex-disjoint
intermediate transverse edges separating its ends. Consequently
no path of length at most five through intermediate vertices can
pass from one end to the other. Any short excursion through a strip
between distinct rim vertices must return to the same end edge.
That edge is a chord unless it closes the excursion, in which case
the cycle lies in the strip. A short cycle meeting just one rim
vertex also lifts to the strip before identification by the distance
bound. Thus all new short induced cycles at this stage are faces.
There are no new rim chords. The local short-cycle checks of the first proof apply to each
regional filling even while others are unfilled. Each filling gives
its strip and rim vertices enough neighbours. \(\square\)

## Using the third pairing at degree sum 27

Use the [degree-five notation](KEMPE_FIVE.md), including the ordered
rim \(0,3,0,2,1\), the lengths \(s_i=\deg(r_i)-4\), and the starting
bit \(x\) extended by 1. The two marks are its equal-bit spokes.
For a first bit \(z\) of a proper target colouring put \(d=x+z\).
The [binary test](KEMPE_EXCHANGE.md#counting-cycles-with-the-cut-code)
requires both sides of \(d\) connected and a change of \(d\) across
at least one mark. At neighbour degree sum 27 the second ring has
seven vertices. Number its surviving rows as in the earlier table.

**Theorem (Further necessary conditions).**
For failure at degree sum 27 the exterior partition of the sum bit
must be the indicated one in the last column. Moreover each vertex
of the second ring must have at least two neighbours outside that
ring and the sum of its seven degrees must be at least 44.

| Row | Ordered \(s\) | Second ring | Low | High | Possible sum partitions | Required sum |
| --- | --- | --- | --- | --- | ---: | --- |
| 1 | 11122 | 3213132 | 0122221 | 0012100 | 5 | 0112131 |
| 2 | 12211 | 2121313 | 0102222 | 0102030 | 2 | 0000121 |
| 3 | 13111 | 2101213 | 0123211 | 0111020 | 2 | 0012221 |
| 4 | 13111 | 2120213 | 0122211 | 0121030 | 2 | 0001221 |
| 5 | 22111 | 2321213 | 0121311 | 0001210 | 2 | 0122221 |

**Proof.**
The low and high columns come from the earlier three-step test.
For the sum pairing we can switch **both** bits along any subset
of its paths. This changes either starting bit by exactly the
translation bit, whose exterior components are given by the selected
arcs. Next hold the new first bit fixed and allow a switch of the
other coordinate. For every possible pairing at this last step
require some subset and inner filling passing the binary test.
The [checker](replay/check_kempe_compatibility.py) tries this for
each actual choice of initial sum pairing. On eight of the thirteen
choices it works for each starting bit separately. The other five
are the last column. For example, in row 1 the sum word is
\(0110101\), with six transitions and five noncrossing pairings.
Each other word has four transitions.

Here is a separate test one layer farther out. The seven-cycle
has no exterior chord. A distance-two chord cuts off a facial ear
and leaves the middle vertex with at most four neighbours, since
it has at most two contacts on the first ring. A distance-three
chord gives an empty quadrilateral on that side and hence a
distance-two chord. The other side contains at least the centre
and the whole first ring in either argument.

Let \(k_j\) count the neighbours of second-ring vertex \(j\) in
the open exterior. We have \(k_j\ge1\). If \(k_j=1\) then \(j\)
has two first-ring contacts. Replace it on the seven-cycle by
its unique exterior neighbour. The two exposed triangles let us
transfer the test on the old ring to the new one. On the old
colouring try every possible colour at the new position. In testing
a target word try every proper target colour at the retired vertex.
Merge the exterior difference blocks across its three edges to the
new ring wherever the difference bits agree. If the component of
the new position misses the old ring discard that choice. Otherwise
restrict the partition to the old ring and test the original inner
filling. On the new ring use the full three-step exterior test of
[KEMPE_FIVE](KEMPE_FIVE.md#what-information-crosses-a-ring). At least
one starting bit passes in all 33 cases.

Suppose then that every \(k_j\ge2\). The consecutive exterior
neighbours at each position form a path of \(k_j-1\) edges, and
the paths concatenate to a simple third ring. To verify simplicity,
a common contact at consecutive positions must be their unique
exterior triangle tip. At distance two a common contact gives a
quadrilateral with no interior vertices on the short side. Its
diagonal must go to the intermediate position, leaving it just
one exterior neighbour. At distance three, after excluding that
case, the contact gives a chordless pentagon with at most one
vertex on the short side. There must be one, adjacent to all five
vertices. Each intermediate position again has just one exterior
neighbour. These arguments exclude every other identification.

Let \(L=\sum_j(k_j-1)\) be the length of the third ring. The sum
of the second-ring degrees is
\[
        14+12+\sum_j k_j=33+L.
\]
There are fourteen incidences on the ring and twelve edges to the
first ring. For \(7\le L\le10\) enumerate all positive compositions
of \(L\) into seven parts and all proper third-ring words avoiding
the incident old colours. At the inner filling step try each
proper new second-ring word avoiding the incident target colours.
Merge exterior difference blocks along the annulus and the second
ring on equal differences. Require every component to reach the
second ring before restricting to it and applying the previous
inner test. This is sufficient since the accepted partition then
accounts for every component in the part removed. Both starting
bits pass, separately, on all 25,340 inputs.

| Rows, counts per row | One exterior neighbour | \(L=7\) | \(L=8\) | \(L=9\) | \(L=10\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1, 2, 5 | 7 | 4 | 66 | 546 | 3540 |
| 3, 4 | 6 | 8 | 114 | 910 | 5404 |

Thus a failure needs \(L\ge11\), as claimed. \(\square\)

**Proposition (Thirteen triples on one sphere).**
There is one internally six-connected sphere on 24 vertices realizing
all thirteen triples of the table as the centre and deletion colouring
vary. Both starting bits fail the immediate test in each case.
A single proper colouring of this sphere supplies projections repairing
all 26 indexed cases, each through both marks.

**Verification.**
The [checker](replay/check_kempe_compatibility.py) gives the rotation
system, the centres, the two ordered rings and the thirteen deletion
colourings. It verifies the triangulated sphere, the short cycles
and degrees, and the complete first-ring neighbourhoods. It computes
all three exterior partitions from equal-bit components after removing
the centre and first ring. It checks the two marked neighbours are
connected in their bit away from the centre for each start. The
target word in vertex order is \(012123030303010212121230\).
For each indexed case one of its three projections passes the connected
difference test through both marks. The example verifies realizability
of the triples alone, without the additional degree requirements.

Conversely the extra degree conditions alone cannot make these
triples inconsistent. The inner disk of each row on the 24-vertex
sphere is suitable. A five-cycle in it has the eleven exterior
vertices on one side, so if induced it bounds a single star on the
other side. The other short-cycle conditions and interior degrees
are inherited. Replacing the exterior by the universal disk keeps
the triple and gives every vertex on the seven-cycle at least seven
new neighbours. This observation concerns the boundary data only.
It does not transport the repairs to a different graph.

## A condition involving the whole exterior

Here is one way of using compatibility that retains information
discarded by a list of three pairings. Let \(E\) be the subgraph
left after deleting \(v\) and its five neighbours. It includes the
second ring. Write \(F_a(E)\) for its spanning graph of edges whose
ends agree in the bit \(a\). For a candidate target first bit \(z\)
consider
\[
             F_x(E)\ \cup\ F_z(E) \quad\text{bipartite}.       \tag{1}
\]
This says exactly that there is a *single* second bit \(y\) on
\(E\) making both \((x,y)\) and \((z,y)\) proper. Every edge of the
union requires opposite values, and these are all requirements.

Equivalently, on \(E\) we may first change only the second bit of
the given colouring, then only the first, then only the second, to
reach the restricted target. Indeed each change with one bit held
fixed is an arbitrary choice of flips on components of its equal-bit
graph, by the [shared-cut argument](KEMPE_CUTS.md). The middle change
is possible exactly when \(x+z\) is constant on components of
\(F_y(E)\). This version allows flips on interior components and
requires all intermediate colourings only on \(E\). If the two
difference sides are connected and a mark is crossed, both sides
meet the omitted part and no closed difference strand can be trapped
in \(E\).

For a fixed \(x\) the exact search can thus be organized as follows.
Take any second bit for \(x\) on \(E\). Add every sum of indicators
of components of \(F_x(E)\) to obtain the possible \(y\)'s. For
each \(y\), try as differences all sums of indicators of components
of \(F_y(E)\). Complete each difference on the omitted vertices
and test the marks, the two connected sides and bipartiteness of
\(F_z(G)\). This exhausts precisely the repairs satisfying (1). The
[order 42 example](KEMPE_COMMON.md) fails this stronger test for
both starts while admitting ordinary repairs.

**Proposition (Shared exterior bit).**
On the [plantri sample through order 24](KEMPE_FIVE.md#finite-census),
all 8,061,532 failing inputs admit a repair through at least one mark
satisfying (1). On the eight [trapped classes](KEMPE_PARITY.md),
each of the 217 distinct starts admits a repair through **both** marks
sharing a second bit even on \(G-\{v,u\}\) for some marked neighbour
\(u\). But on an internally six-connected sphere of order 17, neither
starting bit admits a repair through even one mark sharing a second
bit on \(G-\{v,u\}\) for **any** one neighbour \(u\).

**Verification.**
The [census checker](replay/check_kempe_five.cpp) now also searches
the full-colouring projections for a connected difference through
at least one mark with a bipartite union on the exterior. It checks
this separately from the requirement of three repairs through both
marks. The [small checker](replay/check_kempe_shared.py) uses the
earlier eight inputs and enumerates component flips on the larger
domains. It checks properness of all three pairs, both marks and
both connected sides directly. Here the last two columns count
starts according to the number of choices of omitted marked neighbour.

| Order | Starts | One | Two |
| ---: | ---: | ---: | ---: |
| 67 | 20 | 12 | 8 |
| 81 | 20 | 10 | 10 |
| 87 | 20 | 11 | 9 |
| 99 | 77 | 37 | 40 |
| 137 | 20 | 15 | 5 |
| 142 | 20 | 10 | 10 |
| 237 | 20 | 10 | 10 |
| 307 | 20 | 10 | 10 |

Omitting only \(v\) cannot work in these trapped classes. The
three successive changes would stay in the same Kempe class of
\(G-v\), while the target extends over \(v\).

For the 17-vertex example take \(v=5\), with **a** denoting 0, and
the cyclic lists and initial word below. The centre entry gives
both starting bits value 1.

~~~text
bcdef,afghc,abhijd,acjkle,adlmf,aemgb,bfmnoh,bgoic,chopj,cipkd,djpql,dkqnme,elngf,gmlqo,gnqpih,ioqkj,kponl
20131332301201023
~~~

Both bits fail initially. Fix the centre and two consecutive
neighbours at three distinct colours. Enumerating all extensions
and projections gives 42 distinct target cuts. For the low and high
starts respectively, 21 and 23 pass the repair test. Of these, 5
and 8 pass (1). None pass the corresponding test with just one
neighbour removed along with the centre. This is a counterexample
only to the smaller deletion requirement.

## Replay and remaining question

Run from the repository root with CPython 3.12.3 and the standard library.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_compatibility.py
python3 -B research/combinatorics/replay/check_kempe_shared.py
~~~

For the finite census follow the [source pin and build commands](KEMPE_FIVE.md#replay-and-remaining-question)
for plantri 5.8 and the C++20 checker. Coverage of isomorphism classes
depends on the generator. The 24-vertex and 17-vertex certificates
can be replayed without the generator. These are internal checks.

The two realization theorems prevent excluding a triple, or a single
prescribed response to a nonempty switch, using only the word, the
individual noncrossing conditions and internal six-connectivity. They do not say that an
adversarial choice of responses to **all** switches can be realized
by one colouring. The [strand parity test and two examples](KEMPE_COMMON.md)
settle the common-second-coordinate question negatively. The
one-of-four conjecture still includes degree sums above 27 and
arbitrarily long rings.
