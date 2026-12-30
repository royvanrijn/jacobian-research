# Choosing a class after two adjacent deletions

The [adjacent deletion argument](KEMPE_ADJACENT.md) leaves a choice
of exterior class. **Prescribing the transfer fails** at both edge
types in that argument, even after the elementary reductions.
On the same edge a second transfer can have all the same boundary
connections and succeed. A third example shows why choosing between
two neighbours can still require changing the starting class.

For an edge \(vw\) delete both vertices, leaving \(D\). A transfer
is a proper four-colouring of \(D\) in which some colour can be
assigned to either vertex separately. Giving it to both is a proper
colouring of \(G/vw\). A filling assigns distinct available colours.
An exterior class is an orbit under switches of single two-colour
components on \(D\), including arbitrary palette renaming. It is
bad if it contains no filling. All counts are modulo renaming.

Here internally six-connected means a simple sphere triangulation
of minimum degree five, without separating triangles or quadrilaterals
or a pentagon having two or more vertices on each open side.

## The same boundary data on the same edge

**Theorem (Two transfers with identical contacts).**
For each row there is an internally six-connected sphere and a
specified edge with two transfers having the indicated common rim
word. Every edge contraction is four-colourable. The first transfer
is in a bad class of the indicated size. The second
admits a filling after two switches. They agree on the rim and all
its neighbours in \(D\). For each of the six colour pairs the
multisets of intersections of components with the rim are identical,
including empty intersections.

| Order | Degrees | Rim | Bad class | Transfers in it |
|---:|---|---|---:|---:|
| 201 | 5, 5 | 012121 | 288 | 96 |
| 217 | 5, 6 | 0121021 | 576 | 96 |

**Proof.**
The [certificate](replay/check_kempe_choice.py) specifies all edges
and both assignments. Its graph and closure checks are justified
[below](#checking-the-certificates). Read the rim starting with the
four contacts of \(v\), then the remaining contacts of \(w\).
Both paths omit just 3. In the first class the named multiplicities
are 16 on fourteen words and 32 on two words for order 201, twice
as many words of each kind for order 217. No word allows distinct
representatives.

To obtain the second transfer change just seven vertices of the
first, with vertex numbers as in the certificate.

| Vertex | 74 | 76 | 169 | 172 | 173 | 176 | 177 |
|---|---|---|---|---|---|---|---|
| Before | 3 | 0 | 1 | 3 | 1 | 0 | 3 |
| After | 0 | 3 | 0 | 1 | 0 | 3 | 1 |

All seven are at distance at least two from the rim. For each
pair the checker sorts and compares the rim masks of its components.
In particular the three noncrossing path pairings agree by the
[boundary region rule](KEMPE_COMPATIBILITY.md#pairings-and-their-boundary-partitions).
The seven changes together give a new proper colouring. They cannot
be made by switches within the starting class. From the new colouring
switch the \(0,1\) component of vertex 0, of size 56, then the
\(0,3\) component of vertex 1, of size 40. Keep the names fixed.
The resulting lists are \(\{0\},\{3\}\). The checker verifies the
completed colouring on every edge. \(\square\)

Both transfers even pass the same one-round tests. For any one
direction the intersections determine exactly which sets of boundary
positions can be flipped together. After the first switch the
available connections can differ. This is a distinction between
two actual orbits on one disk, beyond the freedom to
[prescribe pairings on a constructed disk](KEMPE_COMPATIBILITY.md).

## Two choices of neighbour

Call a neighbour low if its degree is five or six. Some degree-five
vertex in any sphere triangulation of minimum degree five has at
least two low neighbours. Otherwise, writing \(f\) for the number
of fives, at least \(4f\) edges lead from fives to vertices of
degree \(d\ge7\). No three consecutive neighbours of such a vertex
can all have degree five, since the middle one would see two fives.
Counting triples cyclically gives at most
\(\lfloor2d/3\rfloor\le4(d-6)\) such neighbours. Euler bounds the
same edge count by \(4(f-12)\).

**Theorem (Simultaneous failure at both low neighbours).**
There is an internally six-connected sphere of order 315 with a
vertex \(v\) of degree five whose neighbour degrees in order are
\(15,5,21,5,14\). Every edge contraction is four-colourable.
A trapped class of size 320 on \(G-v\) restricts
to a bad exterior class at each of its two low neighbours. Each
exterior class has size 1,152 and contains 384 transfers. A single
member of the trapped class supplies transfers at both spokes.
A second colouring of \(G-v\), agreeing on both exterior rims,
supplies transfers permitting a filling after one exterior switch
at either choice.

**Proof.**
Use the function **two_spokes** with \(v=314\) and low neighbours
312 and 313. The two words agree on vertices \(0,\ldots,6,312,313\),
where they read \(323130102\). In particular the colours of 312
and 313 are singletons on the link of \(v\). The three closure
checks on the first colouring give the stated sizes and failures.
A switch on \(G-v\) restricts to a union of component switches after
deleting another vertex, so the two failures apply to the entire
starting class. In the second colouring erase one low neighbour,
switch the \(0,2\) component containing the other and restore
the erased colour. Give \(v\) the original colour of the switched
neighbour. Both completed colourings pass the edge test. \(\square\)

## Checking the certificates

The graph input uses copies of the 87-vertex example of
[Righi](https://hexagonmath.org/2612.02983v1), with vertex 0 removed,
in the [stored numbering](replay/check_kempe_cuts.py). Each copy
maps vertices 1 through 5 to a specified path list and translates
the remaining indices by an offset. Take the union of the edges.
For each specified hexagon remove the three edges among positions
0, 2 and 4, then insert the same 21-vertex disk, given by its
adjacency masks, with 15 fresh interior vertices. In the seven-sided
example the last operation also introduces a new boundary vertex.
Finally add the displayed spokes and closing edges in the checker.
Only the resulting graphs and words are used. No assumption on
which switches survive the replacements is needed.

For each graph the checker verifies simplicity, connectedness and
the degree bound. Each induced link is connected and 2-regular.
Taking all triangles as faces therefore gives a closed connected
surface. The edge count \(3n-6\) gives Euler characteristic two,
so the surface is a sphere with every triangle facial. Starting
at the smallest vertex, the walk search extends simple paths,
rejecting chords to intervening vertices and stopping on return
adjacency. Through length five it finds no induced quadrilateral
and every induced pentagon is a link. A chorded quadrilateral
bounds two triangles on one side. A chorded pentagon cuts off a
triangle and a quadrilateral, hence also has an empty side. For
the latter assertion the quadrilateral's side containing the
third vertex of the cut-off triangle cannot be empty.

For each claimed closed class start at the stored word. On every
visited state generate every component for every unordered pair,
exchange its two names and put the four colour classes in order of
their first vertices. This loses no continuations since renaming
permutes the generators. Check that the four sets partition the
required vertices into independent sets. For one deletion test
that every colour is present on the link. For two deletions reject
any pair of distinct available colours and count a transfer when
the two lists intersect. Closure proves the negative assertions
without a search-depth assumption.

Finally **contractions** starts with a checked full colouring and
tries giving one endpoint of each edge the colour of the other.
Recolour vertices in conflict, fixing each recoloured vertex and
adding its new conflicts to the queue. Try both orientations and
palette orders, limiting each trial to fewer than 5,000 recursive
calls. This is only a way to find witnesses. The checker requires
a witness at **every** edge and tests directly that the given
edge is the only one with equal endpoints. The three totals are
597, 645 and 939. No colouring theorem is used.

Run from the root with CPython 3.12.3 and the standard library.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_choice.py
~~~

## What remains possible

The examples disprove the every-transfer strengthening. They leave
open the [existential target](KEMPE_ADJACENT.md#what-would-finish-the-induction).
In fact the positive witnesses work at the very same edges. The
[parity restrictions](KEMPE_SIGNED.md) hold separately in each
bad class, including classes in colourable graphs. To use the
[rank-four incidence counts](PAIRING_PLANAR.md#vertex-cuts-in-the-row-space)
in a contradiction one must exploit what changes when **all**
contraction witnesses fail, or give a rule for choosing a successful
one. Even two prescribed bad projections at one vertex are consistent.
