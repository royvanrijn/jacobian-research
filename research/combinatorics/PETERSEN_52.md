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
mathematical reduction. Neither regenerates the external census through
34 or independently reviews the identification of the published graphs.
