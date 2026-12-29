# Rigidity of the two Petersen counterexamples of order 52

An \(H\)-colouring of \(G\) maps edges of \(G\) to edges of \(H\),
carrying each vertex star bijectively to a vertex star. Adjacent vertices
may map to the **same** star. This freedom makes the following rigidity
question different from ordinary graph isomorphism.

**Theorem (The two graphs of order 52).**
Let \(G\) be either of the two graphs of order 52 in
[Goedgebeur, Jooken, Máčajová, Mattiolo, Mazzuoccolo and Ulyanov, §3](https://arxiv.org/pdf/2608.10028v4#page=8).
If a connected bridgeless cubic graph \(H\) colours \(G\), every such
colouring comes from an isomorphism \(G\to H\). In particular both graphs
belong to the unique inclusion-minimal family of connected bridgeless
cubic graphs colouring all connected bridgeless cubic graphs.

This answers the question in [§5.4](https://arxiv.org/pdf/2608.10028v4#page=14)
for bridgeless targets. That section also considers targets with a
bridge, where a universal target containing the specified four-vertex
subgraph is possible. The argument does not decide the least order
of a counterexample to Petersen colouring. A smaller one would have to
fail to colour either of these graphs.

The finite part searches for a connected set of at most 24 vertices
**in the source**. No list of candidate targets of orders 36 to 50
is needed. Just three partitions in each graph reach the last step,
where two labels would both have to use the same edge.

## Reduction to odd fibres

All graphs are finite and loopless. Targets may have parallel edges.
A connected cubic graph is a 3-graph in the terminology of
[Ma, Mattiolo, Steffen and Wolf](https://arxiv.org/pdf/2305.08619#page=12)
exactly when it is bridgeless, since odd vertex sets have odd cuts.
By their Theorems 3.4 and 3.7 and Corollary 3.8 it suffices to rule out
a smaller such target for a graph of chromatic index greater than three.
A disconnected target could be restricted to one component.

Suppose a smaller target exists and choose one of minimum order.
Colourings compose. By Theorem 6 and the switch following its proof in
[the construction paper](https://arxiv.org/pdf/2608.10028v4#page=10),
\(G\) has no Petersen colouring. Consequently neither does \(H\).
In particular neither graph is 3-edge-colourable, since the three colours
could be sent to a single Petersen star.

The minimum target is simple. Three parallel edges would give the
3-edge-colourable graph of order two. For a double edge \(xy\), the other
neighbours \(u,v\) of \(x,y\) are distinct, since a common neighbour
would give a bridge. Replace the piece by \(uv\). The result is connected
and bridgeless, as cycles using the piece shorten to cycles using the
replacement edge. It colours \(H\) by sending \(ux,yv\) to the new edge
and the double edge to the other two labels at \(u\), keeping all other
labels. This contradicts minimality.

We use the bound through **34** in
[Brinkmann, Goedgebeur, Hägglund and Markström, Observation 8.3](https://arxiv.org/pdf/1206.6690#page=25).
Thus \(36\le |V(H)|\le 50\). We do not use the narrower census at 36.
The bound through 34 is an external computational input.

Write \(h\) for the induced vertex map, well-defined because target
stars are distinct. Put \(F_x=h^{-1}(x)\), \(m_x=|F_x|\). For each
\(xy\in E(H)\), all edges between \(F_x\) and \(F_y\) have label \(xy\).
They form a matching of size \(c_{xy}\), and
\[
 m_x=c_{xy}+2\,\#\{\text{edges in }G[F_x]\text{ labelled }xy\}.
\]
Hence all \(m_x\) have the same parity. If even, at most 26 stars are
used. Contract all unused vertices and split off at the contracted
vertex by [Ma et al., Theorem 3.3 and the proof of Claim 1 of Theorem 3.4](https://arxiv.org/pdf/2305.08619#page=12).
This leaves a connected 3-graph with at most one vertex in addition
to the used stars. Each old label at a used star maps to the resulting
edge there, including when two labels are joined. The stars remain
bijective, giving a target of order at most 27, impossible.

Thus every fibre is odd, every target edge has a positive odd number
of crossings, and
\[
  1\le\sum_x (m_x-1)/2=(52-|V(H)|)/2\le 8.
\]

## A connected region in the source

Take one component \(D\) of the target subgraph induced by vertices
with \(m_x\ge3\). Write \(S=h^{-1}(D)\), \(d=|D|\), \(n=|S|\).
Each edge leaving \(D\) leads to a singleton fibre and has exactly
one crossing. In particular \(b=|\partial_G S|=|\partial_H D|\).

The induced graph \(G[S]\) is connected. Indeed in any one component
\(U\) of it, the numbers \(|U\cap F_x|\) for \(x\in D\) have common
parity by the same label count for edges of \(D\). Since \(S\) is
proper and \(G\) connected, \(U\) has an exit. Its label has just one
crossing, so the common parity is odd. Applying the count to every
exit label shows that \(U\) contains the inner end of **every** exit.
No other component is possible.

As \(D\) contains at least \(d-1\) edges we obtain
\[
  1\le d\le8,\qquad 3d\le n\le d+16,\qquad
  1\le b\le d+2,\qquad n\equiv b\equiv d\pmod 2.
\]
More generally, for order loss \(2a\) in an odd-fibre colouring
with a singleton fibre the same argument gives \(d\le a\),
\(n\le d+2a\le3a\).

## The inputs and the finite test

Number Petersen by an outer pentagon \(0,\ldots,4\), spokes \(i,i+5\)
and an inner star of step two. Delete vertices 0 and 1 and subtract two
from the surviving numbers to obtain \(W\). The ports
\((i_1,i_2,o_1,o_2)\) are at \((2,0,3,4)\), the two ports from each
deleted vertex being \(i_j,o_j\). Make three blocks at offsets
\(0,17,34\). In local coordinates each consists of two copies of \(W\)
at offsets 0 and 8, the edge \(4,10\), the path \(3,16,8\) and an edge
from 16 to the common vertex 51. Join the blue pair \((0,11)\) to the
red pair \((2,12)\) of the next block cyclically, straight or crossed.
These are the joins of the five-pole in the construction paper.

Exchanging the two copies of \(W\) in one block while permuting each
by \((0\,3)(1\,6)(2\,4)\) preserves the internal edges and interchanges
both pairs of ports. Thus only the parity of the number of crossed joins
matters. The checker can also run all eight choices directly.

For each eligible connected \(S\) and size \(d\), partition \(S\)
into \(d\) odd parts of size at least three. A part need not be connected.
Keep the partition only under the following necessary conditions.

1. For a part \(F\), each vertex outside \(F\) has at most one neighbour
   in \(F\). Between any two adjacent parts the edge count is odd.
2. The number of parts adjacent to \(F\) plus the number of edges from
   \(F\) to \(V(G)\setminus S\) equals three. Each such edge accounts
   for a separate label because its other fibre is a singleton.

For the last test take each part and each of its three labels.
Delete from the part all vertices covered by crossings of this label.
The remainder must have a perfect matching using edges internal to the
part. At this stage just reject a remainder with an isolated vertex.

| \(d\) | Regions, even switches | Regions, odd switches | Partitions per graph after 1–2 | After isolate test |
|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 | 0 |
| 2 | 6 | 6 | 24 | 0 |
| 3 | 27 | 27 | 36 | 3 |
| 4 | 48 | 48 | 144 | 0 |
| 5 | 291 | 279 | 0 | 0 |
| 6 | 930 | 744 | 0 | 0 |
| 7 | 3136 | 2298 | 0 | 0 |
| 8 | 7586 | 5712 | 0 | 0 |

The three survivors are exactly the three single blocks, each partitioned
in local coordinates as
\[
 A=\{0,1,2\},\quad B=\{11,12,14\},\quad
 C=\{3,4,5,6,7,8,9,10,13,15,16\}.
\]
In \(C\), the label going to the centre needs a matching after deleting
16. What remains is the pentagons \(3,5,7,4,6\) and \(8,9,10,15,13\)
joined only by \(4,10\). Oddness forces this joining edge. For the label
going to \(A\), delete \(5,6,7\) instead. Vertex 4 now has only neighbour
10, forcing the same edge again. An edge has only one label. This last
contradiction proves the theorem.

## Replaying the census

[The C++20 checker](replay/check_petersen_52.cpp)
builds the graphs directly and checks simplicity, degrees and connectivity
after deleting each edge. To reproduce all switch patterns run from the
repository root

~~~sh
g++ -std=c++20 -O3 research/combinatorics/replay/check_petersen_52.cpp -o /tmp/p52
/tmp/p52 --all
~~~

For completeness, `grow` fixes the least vertex of the region. At each
frontier vertex the inclusion branch extends the frontier and the
exclusion branch forbids that vertex for the rest of the branch. Each
connected set is visited once, since a proper connected prefix always
has a frontier edge to its remaining vertices. Only edges already meeting
a forbidden vertex count towards the permanent cut bound of ten.

For a proposed part of size \(m\), let \(t\) be three minus its number
of exits from the region. It must meet \(t\) other parts in between
\(t\) and \(tm\) distinct neighbours altogether, by the matching property.
The subset search tries every possible part respecting these bounds.
It never extends past size \(n-3(d-1)\). The partition search branches
on the unique part through a chosen uncovered vertex. With \(w\) parts
still to choose and \(z\) uncovered neighbours of a chosen part, that
part can gain between \(\mathbf1_{z>0}\) and \(\min(w,z)\) neighbours
in the quotient. At completion these bounds coincide. The checker
asserts both the counts and the exact list of surviving partitions.

### A second enumeration

The [second checker](replay/check_petersen_words.cpp) uses neither
the frontier search nor the candidate parts of the first program.
It assembles each half from a path, three spokes and a pentagon.
Run both programs with assertions enabled.

~~~sh
g++ -std=c++20 -O3 research/combinatorics/replay/check_petersen_words.cpp -o /tmp/p52words
/tmp/p52words
~~~

Decide vertex membership in numerical order, including disconnected
prefixes. Charge a cut edge when deciding its larger endpoint.
This count cannot decrease. If a selected component has no undecided
neighbour, no further vertex can join it. The only possible completion
then consists of just this component, provided it already contains
all the selected vertices.

Within each region use a fixed vertex order and number the parts by
first occurrence. This gives one word per partition. After each letter,
reserve enough unassigned vertices for each part to reach its next
admissible odd size, including three for each unopened part. Reject
excess labels or two neighbours in a different part. A common neighbour
of two members of a part must join that part if still undecided. At
the end test edge parities, the three labels and the isolated vertices
directly.

Both programs reproduced every column of the table and exactly the
three displayed partitions for all eight switch choices with GCC
13.3.0. These are internal checks by two algorithms sharing the
mathematical reduction.

## Identifying the published graphs

The [drawing and isomorphism checker](replay/check_petersen_figures.py)
compares three descriptions. First transcribe Figures 6–8 of the
construction paper. Read the arms clockwise from the top. Orient
each as the upper arm. Read the outer square counterclockwise from
the upper right, then the joint, then the inner square in the same
order. Join consecutive vertices around each perimeter and opposite
side midpoints across the square. The two crossbars cross without a
vertex. The vertex map to the local coordinates above is
\[
 (0,1,2,7,4,6,3,5,\ 16,\ 8,9,10,15,12,14,11,13).
\]
Add \(0,17,34\) in the three arms and send the centre to 51. The
second description comes from both C++ constructors. The third uses
the graph6 strings in the House of Graphs field entity.canonicalForm
for the entries linked in footnote 2. NetworkX 3.7 found permutations
from graph6 indices to checker vertices. The script stores both strings
and permutations and checks bijectivity and edge equality directly.

| Drawing | Second to third arm | Mask | House of Graphs | Diameter |
|---|---|---:|---|---:|
| Figure 6 | straight | 0 | [57278](https://houseofgraphs.org/graphs/57278) | 8 |
| Figure 8 | crossed | 2 | [57244](https://houseofgraphs.org/graphs/57244) | 7 |

With the v4 PDF argument the script additionally extracts the vector
strokes on page 9, merging the three centre dots. It splits segments at
marked vertices and pairs coloured arcs at their colour changes.
Figure 8 is schematic, so the script reads the changed pairing from
the lower arcs of Figures 7 and 8 and applies it to the full drawing.
Distances are in PDF points, with tolerances 1.25 for an endpoint
and 0.5 for matching arc halves. The permutation checks are exact.
All 78 edges agreed in each case. Transposing two entries in the
drawing map failed each comparison. The diameters distinguish the
two isomorphism classes.

~~~sh
mkdir -p .scratch/p52paper
curl -fsSL https://arxiv.org/pdf/2608.10028v4 -o .scratch/p52paper/G.pdf
.venv/bin/python research/combinatorics/replay/check_petersen_figures.py .scratch/p52paper/G.pdf
python3 research/combinatorics/replay/check_petersen_poles.py
~~~

Python 3.12.3, PyMuPDF 2.1 (MuPDF 1.28.6) and GCC 13.3.0
were used. The PDF digest is checked by the script. Omitting its
argument skips just the vector extraction. The remaining checks need
only standard Python and a C++20 compiler.

The [pole checker](replay/check_petersen_poles.py) independently
tests noncolourability. At a vertex it tries every permutation of
every Petersen star agreeing with the assigned incident edges. This
covers all ordered boundary tuples by induction on the vertices.
There are 315 distinct tuples on \(W\). Combine two tuples as in
Figure 4, requiring equal labels on the direct join and a star at
the joint. Forget order within each external pair. There are 630
distinct triples of red pair, blue pair and central label. No cyclic
triple matches the pairs and gives a star at the centre, even allowing
both pairings. Each of the four replacements in Figure 9 gave exactly
the same ordered set as \(W\), checking Lemma 7 separately.

## Census through order 34

[Brinkmann et al.](https://arxiv.org/pdf/1206.6690#page=25)
define weak snarks in §2, describe generation and tests in §§3–4,
tabulate the lists on p. 8 and state Observation 8.3 on p. 25.
A smallest simple counterexample cannot have a two-edge cut or a
nontrivial three-edge cut. Close both shores with an edge in the
first case or a new vertex in the second. The resulting smaller
cubic multigraphs are bridgeless by shortening cycles across the cut.
In the first case shared ends would give a bridge, so no loop arises.
A double edge is reducible as above. Petersen automorphisms match the
new labels on the two shores, since permutations of a five-set act
transitively on ordered stars of its disjointness graph on pairs.
Thus the colourings glue. A triangle gives a nontrivial three-edge
cut except in the colourable \(K_4\). It therefore suffices to check
weak snarks, including those of girth four.

The [replay driver](replay/replay_petersen_census.sh) pins the
decompressed graph6 streams from the [House of Graphs weak-snark
lists](https://houseofgraphs.org/meta-directory/snarks) by SHA-256
and record count. From the repository root run

~~~sh
bash research/combinatorics/replay/replay_petersen_census.sh
~~~

The [C++20 checker](replay/check_petersen_census.cpp) decodes each
graph, fixes one ordered star, and extends a partial labelling along
a connected vertex order. One known edge gives four ordered choices.
Two force the third or a conflict. The acceptance test recomputes all
vertex masks from the edge labels and compares each with the ten
Petersen stars. A second test corrupts one label on every graph and
requires rejection. The witness search and test use integer arithmetic
with no time or search cutoff.

| Order | 10 | 12, 14, 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 | 34 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Verified | 1 | 0 | 2 | 6 | 31 | 155 | 1,297 | 12,517 | 139,854 | 1,764,950 | 25,286,953 |

GCC 13.3.0 with ten OpenMP threads verified all 27,205,766 listed
graphs. The three zero counts are from Table 2, with no files to
process. This rechecks the colouring of the published lists. Their
generation, completeness and absence of isomorphic duplicates remain
external. Neither the order-36 snark result nor any newer bound is used.

## Odd fibres in the infinite construction

**Proposition (Nonrigid replacements).**
Starting from either order-52 graph, the construction in
[§4, Figure 9 and Theorem 8](https://arxiv.org/pdf/2608.10028v4#page=11)
admits choices at orders 64, 68, 72 and every even order at least 76
having an odd-fibre colouring by a smaller connected bridgeless cubic
graph. This disproves uniform rigidity. It does not classify the
other choices.

Orient \(W\) as in Figure 9 and number its perimeter clockwise from
upper left by \(0,\ldots,7\), so its ports \(i_1,i_2,o_1,o_2\)
are at \(6,0,2,4\). Use \(ij\) for the edge joining \(i,j\).
Keep the exterior and its four labels fixed.

* Replace \(W\) by \(M_1\) and its right square again by \(M_1\)
  in this orientation. The right ports are swapped twice, giving a
  row of three squares with the original external order. Map the
  outer copies identically and the middle one by left-right reflection.
  Each joining edge meets two copies of the same corner and takes
  its port label. All eight fibres over the original square have
  size three. Here \(d=a=8,\ n=24,\ b=4\), attaining both size
  bounds of the region argument.
* In \(M_3\) keep the left square fixed. Along the upper and lower
  paths to the right square use \((o_1,12,23)\) and \((o_2,45,34)\).
  The first intermediate vertices send their extra edges to the
  opposite right corners with labels \(23,34\), respectively.
  The second ones carry \(o_1,o_2\). Starting at the upper left
  of the right square use \(34,37,23,37,34,37,23,37\) clockwise
  on the rim, \(23\) on the vertical and \(34\) on the horizontal
  crossbar. Each star there maps to the star at 3. Only the fibres
  of 2, 4 and 3 grow, to sizes 3, 3 and 9 respectively.

The pole checker tests each edge assignment and every port and
star, including these size multisets. The first construction
adds 16 vertices to order 52 or to any of the authors' examples of
even order at least 60 containing \(W\). The second adds 12 to 52.
For 72 also replace a disjoint original square by \(M_1\) in both
graphs. The replacements commute, so the source is built by \(M_3\)
then \(M_1\), and the target has order 60. All targets are connected
and bridgeless by the cited construction. The parity and connected
region argument still applies, but its final exclusion at order 52
uses the actual source graph.

The [short paper and review record](../../unpublished/petersen-rigidity/)
give the standalone argument and its verification limits.
