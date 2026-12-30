# Single-cycle repairs at degree five

The [restricted conjecture](KEMPE_PARITY.md#what-would-finish-a-direct-proof)
is open here. We prove it in two cases of unbounded order. The first
uses the degrees around the chosen vertex. The second uses the length
of the boundary while assembling the deletion. Both allow an arbitrary
starting colouring.

Let \(G\) be a simple sphere triangulation of minimum degree five
with no separating triangle or quadrilateral and no pentagon having
at least two vertices on each open side. Fix a degree-five vertex
\(v\). Write \(D=G-v\), a triangulated disk. We can assume the
given proper four-colouring of \(D\) uses four colours on its rim,
since otherwise it extends. In cyclic order name the rim
\[
        A_0,\ B,\ A_1,\ C,\ D_0
        \qquad\text{with colours}\qquad 0,\ 3,\ 0,\ 2,\ 1.
\]
Use high and low bits. Extend both bits to \(v\) by 1. The high bit
agrees with \(B,C\), the low bit with \(B,D_0\). These are the only
possibilities up to complement. The third partition has adjacent
vertices in both parts. For either bit \(x\), call the two equal-bit
spokes its marks.

By the [binary cut test](KEMPE_EXCHANGE.md#counting-cycles-with-the-cut-code),
a proper target colouring with first bit \(z\) repairs \(x\) by one
cycle through a mark precisely when
\[
 \text{both sides of }d=x+z\text{ are connected, and }
 d_v\ne d_i\text{ for at least one mark }vi.                 \tag{1}
\]
Here and below sums of bits are in \(\mathbb F_2\). We allow the target
to depend on the starting bit. The target need not agree with the
centre on two rim vertices. It can agree on just one. In that case
one cycle in the dual can leave two paths after removing the central
pentagon. Condition (1) treats both possibilities.

For an immediate test, \(x\) fails precisely when the two marked
neighbours are connected in their bit in \(D\). Their second bits
are opposite, hence such a path closes an odd cycle through \(v\).
In different components we can align their second bits independently.

[Righi, Theorem 1.1](https://hexagonmath.org/2612.02983v1)
gives an internally six-connected example with twenty deletion
colourings in a class from which Kempe changes cannot free the centre.
The [earlier certificates](KEMPE_PARITY.md#one-cycle-as-a-binary-code-test)
already repair that class. Our arguments keep control of a single
difference cut, allowing the final colouring to leave the class.

## What information crosses a ring

Consider a simple separating ring, with \(v\) inside, and a proper
colouring on the outer disk. The ring may have chords on that side.
Choose any nonzero binary pair \(h\) and the linear functional \(f\)
with kernel \(\{0,h\}\). Across the outer disk draw the dual of the
edges changing \(f\). Each triangle has two such edges. This gives
disjoint closed curves and paths pairing the changes on the ring
without crossings. Number a transition by the vertex immediately
following it.

For **any subset** of the paths, translate the colours by \(h\)
on the regions on alternate sides, ignoring all the closed curves.
An edge crossing a selected path still changes \(f\), and every
other edge has both colours translated equally. This proves properness.
On the boundary the translation bit is the sum of the intervals
\([i,j)\) for the selected pairs \(i<j\), up to a constant.
This is the [exterior interval argument](KEMPE_RINGS.md#the-boundary-operation)
with the following extra connectivity information.

Every component of the translation bit reaches the boundary. Its
partition of the boundary is given by the list of **individual**
interval memberships, before adding them. Indeed each arc splits a
disk into disks meeting the boundary. Two points are in the same
region exactly when they are on the same side of each arc. Paths
within a region give primal walks by crossing edges of the dual graph
transversely, away from dual vertices. Thus a region is connected also
on its primal vertices. The same description applies to an arbitrary
difference bit on a disk provided every component reaches the ring.
In this case there is no closed dual curve, since its interior would
trap a component.

Put the chosen starting bit in the high position, interchanging
coordinates when testing the low bit. Use the following sufficient
test for a ring with known inner disk and known old boundary colours.

1. For every noncrossing pairing of changes of the high bit, find a
   subset of its pairs to switch by \(h=1\). This preserves the high bit.
2. With the new word, choose \(h=2\) or \(3\). For every noncrossing
   pairing for its functional, find a subset to switch. This step
   alone changes the high bit. Its selected pairs therefore give
   the complete exterior partition for \(d\).
3. Optionally require, for every pairing for another \(h=1\) step,
   that some subset works. This leaves \(d\) fixed. At the end we
   require a proper inner filling glued to the boundary word for
   which the exterior partition and the inner equal-\(d\) edges
   together certify (1).

The universal quantifiers cover whatever pairing is present after
the previous switches. None of the paths has to be found in advance.
The empty subset is allowed. At step 3 the same filling can be used
without a last switch if it already works. Treating all noncrossing
pairings as possible makes this a one-way test. In particular its
failure gives no counterexample.

## The degrees of the five neighbours

**Theorem (A local degree condition).**
For either starting bit, a single cycle through at least one of its
two marks exists if the five neighbours have total degree at most 26
or their degrees in cyclic order are \(5,5,6,5,6\), up to rotation
and reflection. At total degree 27 the two-bit question reduces to
five rows in the table below, including necessary exterior component
partitions.

**Proof.**
Let \(r_i\) be the five rim vertices in the displayed order and set
\(s_i=\deg_G(r_i)-4\). The second ring has length \(\sum_i s_i\).
More explicitly, let \(t_i\) be the third vertex of the exterior triangle
at \(r_{i-1}r_i\), meaning the triangle on the side away from \(v\).
The outer neighbours of \(r_i\) run from \(t_i\) to \(t_{i+1}\) in
\(s_i\) edges. These paths make a simple ring. There is no chord
of the first rim by the triangle hypothesis. No exterior vertex
sees nonconsecutive rim vertices, since it would make a separating
quadrilateral with them and \(v\). A common exterior neighbour of
consecutive vertices is the unique third vertex just specified, by
the triangle hypothesis. These facts exclude all other identifications.

Index the second ring from \(t_0\) in order. The inner filling test
tries all proper colours on the five neighbours consistent with
their second-ring contacts, then every missing colour at \(v\).
The outer disk is handled by the three steps above. The
[checker](replay/check_kempe_five.py) enumerates positive compositions
of lengths 5 through 7 into five parts, every proper second-ring word
avoiding the known incident colours, and both starting bits. It
counts a word separately for each ordered composition and groups
the results by dihedral shape.

| Shape of \(s\) | Both bits certified | Just one | Neither |
| --- | ---: | ---: | ---: |
| 11111 | 6 | 0 | 0 |
| 11112 | 46 | 0 | 0 |
| 11113 | 100 | 4 | 2 |
| 11122 | 85 | 6 | 3 |
| 11212 | 86 | 0 | 0 |

For a failure of the conjecture the actual pairing at step 1 must
resist all the options in the subsequent steps, for each bit. In the
five remaining cases there is exactly one such pairing per bit.
The table reports their component partitions on the rim, labelling
blocks in order of first appearance. These are obtained by using
all the pairs at step 1. Closed curves do not affect connectivity
among the rim contacts since a rim-to-rim path in their outside region
can detour around them.

| Ordered \(s\) | Second ring | Low-bit partition | High-bit partition |
| --- | --- | --- | --- |
| 11122 | 3213132 | 0122221 | 0012100 |
| 12211 | 2121313 | 0102222 | 0102030 |
| 13111 | 2101213 | 0123211 | 0111020 |
| 13111 | 2120213 | 0122211 | 0121030 |
| 22111 | 2321213 | 0121311 | 0001210 |

This proves the stated reduction. The rows are necessary conditions
only. No restriction on neighbourhoods of larger total degree follows
from this enumeration. \(\square\)

There is a useful variant with **no degree bound on the other two
neighbours**. If \(B,A_1,C\) all have degree five, the high bit has
a repair through at least one mark. By reflection and exchanging bits,
if \(D_0,A_0,B\) all have degree five, the low bit does. This is the
Birkhoff diamond. [Cohen and Miller, pp. 33–34](https://www.mat.univie.ac.at/~slc/opapers/sc16cohmill1.pdf#page=29)
prove its classical reducibility by eliminating boundary patterns.
Here we control the difference cut for the indicated starting pattern.

Indeed the hexagon \(t_1,t_2,t_3,t_4,D_0,A_0\) encloses exactly
\(B,A_1,C,v\). The first three have the two consecutive contacts
\(t_i,t_{i+1}\) apiece. The four possible old hexagon words are
\(121010,121310,123010,213010\). Use the same exterior test, trying
every proper filling of these four interior vertices and testing
(1) with marks \(vB,vC\). The first and third words pass with the
first two steps. The other two pass with the third step included.

**Consequence for induction.** A least counterexample cannot have
a degree-five vertex with three consecutive degree-five neighbours.
Delete the centre and identify the chosen pair \(A_0,A_1\)
across the empty face, choosing the indexing so the three neighbours
are \(B,A_1,C\). The pair is nonadjacent by the triangle hypothesis.
Contraction of the added diagonal and removal of parallel copies
gives a smaller simple planar graph. Pull back a colouring by minimality.
It extends immediately if the rim uses at most three colours.
Otherwise the forced pair is the unique repetition, so the variant
applies. This argument also disposes of every neighbour degree sum
through 27. The only shape there without three consecutive degree-five
neighbours is \(11212\), already covered for arbitrary starts. This
freedom to choose a repetition does not eliminate the five rows for
a prescribed colouring. The [three-pairing analysis](KEMPE_COMPATIBILITY.md)
gives further necessary conditions and realizes all the triples.

## A proof with a bounded boundary

Build the deletion disk from one triangle. At each step attach a
triangle on one boundary edge with a new vertex, or on two consecutive
boundary edges so their common vertex becomes internal. Every boundary
is a simple cycle. Measure the greatest number of boundary edges in
such a construction, counting both ends.

**Theorem (Seven boundary edges).**
If \(D\) admits such a construction with at most seven boundary edges,
then **each** admissible starting bit has a single-cycle repair through
**both** its marks. The two targets may differ.

**Proof.**
The number of interior vertices of the growing disk increases by one
at each two-edge attachment. Starting with two interior vertices and
up to the last step, every boundary has length six or seven. Indeed
a shorter separating cycle cannot have at least two vertices on
each side. If only \(v\) remains outside, a pentagonal boundary
must be the final rim, since \(v\) has five neighbours. The first
time the interior count reaches two the length is six, as that
step decreased the length and \(|G|\ge12\) by Euler's formula.

Each of these hexagons is chordless **in the growing disk**. A chord
would split it into a triangle and a pentagon or two quadrilaterals.
The latter enclose no vertices and the former enclose at most one
between them, since even the pentagon has \(v\) and a hexagon
vertex outside. Hence the first hexagon with two interior vertices
has the following form. There are nine edges besides its rim.
The two interior vertices must be adjacent, or they would need at
least ten edges. Each has degree five and sees four rim vertices.
The two triangles on their common edge have their third vertices at
opposite rim positions, since each interior vertex covers three
consecutive rim edges. The three offsets of this disk are all possible
choices to test.

Each subsequent change from six to seven and back replaces a single
rim position. Indeed, the new vertex cannot be immediately retired
by restoring the very edge just covered. Retiring a vertex other
than one of the endpoints would leave that edge as an interior chord.
Thus the two triangles use an old vertex, its replacement and their
two common rim neighbours, one neighbour in each triangle. Call this
a move. The very last attachment goes from six to five.

Work backwards from \(v\). Label the initial hexagon \(0,\ldots,5\).
The central disk has the triangle \(012\) and the cone from \(v\)
on \(0,2,3,4,5\). Its boundary degrees **within that disk** are
\((4,2,4,3,3,3)\). In the outward direction a move at \(i\) is
possible only if the current degree there is at least four. The
retired vertex gains exactly one neighbour and its final degree must
be at least five. Each adjacent boundary degree increases by one,
and the replacement has degree three. This necessary condition suffices
for enumeration, which can include extra sequences.

Here is the finite induction used by the checker. For a known old
exterior boundary word, keep the set of acceptable records for the
still unexposed disk. A record gives a new proper boundary word and
the partition into exterior components of \(d\), requiring all such
components to touch the boundary. The possible partitions are obtained
by pairing the changes of \(d\) without crossings. At initialization
the new word must colour the chord \(02\) properly and allow a colour
for \(v\). Add the chord and spokes on equal differences to the
partition. Require exactly two components and a change of \(d\) on
both marks. This gives the acceptable records for the initial disk.

At a move enumerate every possible old colour at the new position,
avoiding its three neighbours. To test a record on the new boundary,
glue the two triangles back to the unexposed disk. Try every proper
target colour at the old position, and merge components across the
three added edges with equal differences. If a component misses the
preceding boundary, discard this choice. Otherwise project the partition
to that boundary and accept if the previous record was acceptable.
Every accepted record therefore glues to a repair by induction.
The colour words may independently be normalized by translating the
first colour to 0 and interchanging 2 and 3 to put 2 first among them.
This preserves the high partition up to complement and preserves
the partition by \(d\).

At each stage use the first two steps of the exterior test. If it
passes, any actual remaining disk supplies an acceptable record.
If it fails, also check every possible closure by the two-interior-vertex
disk, enumerating all old and new fillings. Each possible old closure
has a new filling giving an acceptable record. Continue every legal
move in case the construction does not close yet. The numbers count
histories with normalized old colours, stopping each on its first
successful exterior test.

| Moves outwards | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Visited | 20 | 56 | 112 | 328 | 960 | 2416 | 4256 | 3872 | 5632 | 5632 |
| Still requiring closure or another move | 20 | 40 | 80 | 192 | 496 | 992 | 800 | 1024 | 1024 | 0 |

In particular the calculation terminates independently of the size
of the graph. The same proof works when only the initial central disk
and nine outward moves are present and the rest of the exterior is
arbitrary. There need be no construction of that remainder. \(\square\)

We can also **move the centre to a mark**. Suppose a bit \(x\)
fails the immediate test and one marked neighbour \(u\) has degree
five. Give \(v\) the full colour of \(u\) and delete \(u\) instead.
The colouring is proper there. Since \(x\) has no constant triangle,
at most two neighbours of \(u\) have its bit, and they are nonadjacent.
The odd cycle through the two original marks gives two such neighbours,
one of them \(v\). The path left by removing \(u\) has odd length,
so these two have opposite second bits. The other three include an
adjacent pair, hence both second bits as well. This is a four-colour
rim at \(u\) and the very same \(x\) is admissible. If \(G-u\)
has the bounded construction, the theorem gives a repair through
both new marks, in particular through the original mark \(vu\).
Thus it suffices to have the construction at any degree-five endpoint
of the chosen mark.

For examples of unbounded order, start at the central disk and repeat
the six moves \(0,5,4,3,2,1\) for \(k\ge1\) rounds, then close with the
two interior vertices at offset 1, with common rim neighbours 1 and 4.
This gives \(6k+9\) vertices. The reverse moves can each be assembled
with two attachments. The starting two-vertex disk for the assembly
can be built by making the degree-five star of its first interior vertex
and then filling around the second, with maximum boundary seven.

For clarity, the internal connectivity check for these examples
reduces to \(1\le k\le5\). Assign each successive hexagon its own
level and the end interiors the preceding and following levels.
Edges change level by at most one. Every cycle of length at most
five spans at most three consecutive levels. Including all its
neighbours requires at most five consecutive levels. For larger \(k\)
each such window occurs at an end or in the repeated middle of the
example with five rounds. The checker verifies the sphere, minimum
degree, facial triangles, absence of induced squares and the presence
of a common neighbour on every induced pentagon for the five small
examples. A chord of a short separating cycle would give a smaller
separation. An induced pentagon with a common neighbour has one open
side occupied only by that vertex, since every triangle is facial.
This proves the required conditions for the whole family.

## Where the boundary argument stops

**Proposition (A missed repair).**
Internal six-connectivity does not force either sufficient condition
above. On 42 vertices there is a start for which even applying the
three-step test to the full second ring with the actual initial
pairings leaves both bits unresolved. A single projected target cut
nevertheless repairs each through both marks.

**Verification.**
Subdivide every edge of the icosahedron once, joining the three
midpoints in each triangle. To specify vertex numbers, use the
following old faces for \(i=0,\ldots,4\), with \(j=i+1\bmod 5\).
\[
 (10,i,j),\quad (11,i+5,j+5),\quad (i,j,i+5),\quad(j,i+5,j+5).
\]
Number midpoints from 12 on first encountering the edge while
reading each triple cyclically in the given order. The checker verifies
internal six-connectivity and the degrees. The twelve original vertices
have degree five, each with five neighbours of degree six. There is no
adjacent pair of degree-five vertices as required at the first hexagon
in the bounded construction. Nor can an outward move start from the
central disk at any of them, since the first retired position would
have degree five next to the centre.

Delete vertex 10 and use the first word below in vertex order,
ignoring its entry at 10 until restoring the centre bit. The second
word is a proper colouring of the whole graph.

~~~text
323003023231013012023103020121232310313210
103322210332021301103203002123101012030312
~~~

Take as rim the midpoints of \(10,i\) in order. Both bits fail the
immediate test. The second-ring word is \(2312131030\). Its exterior
low and high partitions are \(0110222320\) and \(0010203304\).
The partition identifies the initial pairing since each arc separates
one pair of neighbouring regions in the tree of regions. Its two ends
are the transitions between those regions. Each actual partition is
among the failures of the sufficient test. Now take \(z\) equal to
the sum of the two bits of the second word. The checker directly
verifies (1) through both marks for each start. A failing exterior test
can thus occur even when the desired repair exists.

## When both starts use one final colouring

**Proposition (Different targets).**
Consider the stronger request that both starts be repaired through
both marks by projections of a common proper colouring. On 14 vertices
there is an example where these projections must be different and on
17 vertices one where they must be the same, up to complement. Both
examples are internally six-connected and both initial bits fail.

**Verification.**
Here are cyclic neighbour lists in vertex order, with **a** standing
for 0. Take the masks in the table with vertex \(i\) at bit \(i\).

~~~text
bcdef,afghc,abhid,acije,adjkf,aeklgb,bflmh,bgmic,chmnjd,dinke,ejnlf,fknmg,glnih,imlkj
bcdef,afghc,abhid,acijke,adklf,aelmgb,bfmnh,bgnoic,chojd,diopk,djpqle,ekqmf,flqng,gmqpoh,hnpji,jonqk,kpnml
~~~

| Order | Centre | Masks | Only improper edge | Distinct projections | Same projection | Cuts per start |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| 14 | 0 | 8933, 5801 | 0–5 | 6 | 0 | 10 |
| 17 | 9 | 87717, 92718 | 9–14 | 0 | 8 | 12 |

The checker verifies internal six-connectivity as above and tests
the starts. Fix the centre and its first two neighbours at colours
\(3,0,1\) respectively. Enumerate every proper extension and all nine
ordered choices of binary projections up to complementation. The two
projection columns count successful joint choices with their full
colourings, including multiplicity across colourings. The last column
counts distinct successful cuts for each start separately.

## Finite census

**Proposition (Census through order 24).**
On the 7,690 internally six-connected triangulations in the enumeration
through order 24, every failing bit has at least three distinct
successful cuts differing by one cycle through both marks. Whenever
both bits fail, some common full colouring supplies two such repairs,
allowing reuse of a projection. Coverage
of isomorphism classes relies on the generator.

**Verification.**
Use [Brinkmann, McKay and Van den Camp, plantri 5.8](https://users.cecs.anu.edu.au/~bdm/plantri/)
with the [manual's](https://users.cecs.anu.edu.au/~bdm/plantri/plantri-guide.txt)
5-connected triangulation option and ASCII output. Among 5-connected
triangulations a separating pentagon is induced. A chord would split
one side into a triangle and a quadrilateral, leaving a smaller
separator. Conversely an induced pentagon must have vertices on both
sides. It has a single vertex on one side precisely when it bounds
a degree-five star. Each such star gives an induced pentagon and two
stars cannot share one at these orders. Thus keep the graph if the
number of induced pentagons equals the number of degree-five vertices.
The [census checker](replay/check_kempe_five.cpp) counts each pentagon
by its least vertex, its two neighbours in increasing order and the
edge joining the remaining two positions, excluding every chord.

At every degree-five vertex fix the rim colours at \(01023\) in
each of the five rotations. The repeated pair at distance two determines
one rotation and thereby fixes all colour names. Branch on every
available colour at each remaining vertex of the deletion. Test both
initial bits, deduplicating within each graph and centre. For targets
fix a facial triangle of the whole graph, enumerate every proper
colouring by the same recursion and take its three binary projections.
Normalize complements at vertex 0 and deduplicate. Check both marks
and both connected sides for each failing input, stopping after the
third distinct witness for that test. The additional [shared-bit test](KEMPE_COMPATIBILITY.md#a-condition-involving-the-whole-exterior) may require continuing the search. Also keep the three projections grouped by
full colouring. For each deletion colouring failing on both bits,
find one triple containing a witness for each bit.

| Orders | Generated | Retained | Deletion colourings | Both bits fail | Distinct inputs | Failing inputs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 12–24 | 9733 | 7690 | 27328772 | 5746714 | 27386875 | 8061532 |

## Replay and remaining question

The local results and the three examples use CPython 3.12.3 with
the standard library. The separate census uses GCC and G++ 13.3.0
and the file **plantri.c** from release 5.8 with SHA-256
~~~text
3f70de5a3cacc78b2ed25b6a257588da94a518d8ae1dae74bcd0bf259cea07e8
~~~
With PLANTRI_SRC pointing to that source, run from the repository root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_five.py
mkdir -p .scratch/five
gcc -O3 "$PLANTRI_SRC" -o .scratch/five/plantri
g++ -std=c++20 -O3 research/combinatorics/replay/check_kempe_five.cpp -o .scratch/five/check
set -o pipefail
for n in {12..24}; do .scratch/five/plantri -c5a "$n" || exit 1; done | .scratch/five/check
~~~

These are internal checks. No independent review or formal verification
is claimed. Neither proof uses an unavoidable set. There is no proof
that the neighbourhoods or bounded boundaries covered here suffice in
a least counterexample. The 42-vertex example shows exactly
why the current sufficient conditions alone do not follow from internal
six-connectivity. Proving the repair assertion in
general, or finding another way to choose the starting colouring after
the elementary reductions, remains necessary for this route.
