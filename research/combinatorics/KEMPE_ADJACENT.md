# Moving the uncoloured vertex across an edge

The aim is to find two covering Selmer classes without an unavoidable
catalogue. The step still missing is [a choice of exterior class](#what-would-finish-the-induction).
This note gives a reduction, tests the move on the eight stored trapped
classes and proves a restriction on a hypothetical failure. At two
adjacent vertices of degree five an exterior Kempe class with no filling
has at least **72** members up to permutation. The proof uses the same
class on the two overlapping deletions. There is no upper bound of 71
in the argument.

## Which information to keep

For a simple sphere triangulation \(G\) use the
[marked cut space](SELMER_CUTS.md) at conductor 431. Two classes
covering the edge primes give two bits separating the ends of every
edge. The [star equations](PAIRING_COLOURS.md) identify proper
four-colourings up to permutation with rank-two solutions. Uniform
realisation of all alternating forms does not force any of these
solutions to have rank two. The [loop estimate](PAIRING_LOOPS.md)
still multiplies the unknown number of colourings, and the
[fixed-precision tests](PAIRING_DYADIC.md) can miss positive counts.

A useful rank-four witness comes from a colouring with just one
improper edge \(vw\). For \(n\ge9\) and a face avoiding \(v,w\), the
[vertex and edge formula](PAIRING_PLANAR.md#vertex-cuts-in-the-row-space)
identifies such colourings modulo permutation with rank-four solutions
whose row space contains the two singleton cuts \(s_v,s_w\). Adding
\(s_v\wedge s_w\) gives the rank-two form for the contracted colouring.
Keep the actual witness, including **both** of its restrictions, when
moving between deletions. The number \(S_{vw}=\chi_{G/vw}(4)/24\)
alone forgets where these restrictions land.

A switch exchanges two colours on a component of their induced graph.
A Kempe class is an orbit under switches, with global renaming free.
At a deletion \(G-v\) call the class trapped if each member uses all
four colours on \(N(v)\). [Righi's example](https://hexagonmath.org/2612.02983v1)
shows that a class can be trapped even after the small separators have
been excluded. In the [237- and 307-vertex examples](KEMPE_SPAN.md)
no sum in its entire binary span works. A
[common exterior bit](KEMPE_COMMON.md) or a
[prescribed output projection](KEMPE_THREE.md) can also lose every
repair of the indicated kind. The [one-cycle question](KEMPE_PARITY.md#what-would-finish-a-direct-proof)
after the separator reductions remains open.

## A switch that changes the deletion problem

Make a graph with nodes \((v,K)\) for deletion classes. For an edge
\(vw\), each colouring of \(G/vw\) supplies one edge between its two
nodes. Equivalently take a member of \(K\) in which \(w\) has a colour
\(p\) occurring just once on \(N(v)\). Give \(v\) colour \(p\) and
erase \(w\). This is reversible since \(v\) is now the only \(p\)
on \(N(w)\). At a trapped pentagon each of the five spokes carries
\(3|K|/5\) such edges by [equal apex counts](PAIRING_SWITCHES.md#the-parity-of-the-number-of-components).
In [Tilley's Property 2 and Theorem 1](https://www.mdpi.com/2227-7390/6/12/309)
the switches are on the graph with just the edge removed. Here the
next switches may use the absence of the entire vertex \(w\).

**Proposition (Leaving the singleton condition).**
Start at a trapped class of \(G-v\) and make such a move to \(G-w\).
A single round of switches holding one binary coordinate cannot free
\(w\). Nevertheless after switches avoiding colour \(p\) one can
always switch a \(p,q\) component missing \(v\) to create a second
\(p\) on \(N(w)\). Here \(G\) is a simple sphere triangulation with
cyclic links.

**Proof.**
While \(v\) is the only \(p\) on \(N(w)\), switches avoiding \(p\)
carry back unchanged to \(G-v\) with \(w\) restored as \(p\).
They cannot free a colour \(q\) at \(w\). Otherwise on \(G-v\)
switch the isolated \(w\) from \(p\) to \(q\) and fill \(v\) with \(p\).
Also for every \(q\ne p\), some \(q\)-neighbour of \(w\) lies in
the \(p,q\) component of \(v\) in \(G-w\). Otherwise in \(G-v\) the
\(p,q\) component of \(w\) misses every \(q\)-neighbour of \(v\).
Switching it frees \(p\) at \(v\). Thus each of the three pairs
containing \(p\) has a component meeting the rim in both colours.
One round permits arbitrary flips in two disjoint colour pairs.
Only the pair containing the proposed freed colour matters, proving
the first assertion.

Consider the path \(N(w)-v\) in link order. Its letters are the three
other colours. If some \(q\)-contact lies outside the \(p,q\) component
of \(v\), switch its component. Otherwise, for either two letters
\(r,s\) of the path, different maximal \(r,s\) runs belong to distinct
\(r,s\) components. Indeed between them is a \(q\) joined to \(v\)
in colours \(p,q\). Disjoint connections of alternating boundary
points in the disk are impossible. Thus each run can be switched
independently. Fix the first two letters and make the path alternate
them from left to right. At the first wrong letter switch the run of
that letter and the desired one. Its predecessor has the third colour,
so the correct prefix grows. Completion would free a colour without
using \(p\), already excluded. Hence the required component occurs
before completion. \(\square\)

After creating the second \(p\), a precise test for a finishing round
is that some pair \(r,s\) has no component meeting \(N(w)\) in both
colours. Switch all its components meeting the \(r\)-contacts and fill
with \(r\). Necessity follows since a mixed contact survives either
orientation. A successful first switch need not be the one obtained
by the prefix argument.

**Proposition (Distances on the eight examples).**
In each stored class and for **each** choice of \(w\), minimize the
number of individual switches on \(G-w\) to free \(w\), over the
eligible members of the starting class on \(G-0\). The distances
in the stored vertex numbering are as follows.

| Order | Class size | \(w=1\) | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| 67 | 20 | 2 | 2 | 2 | 2 | 2 |
| 81, 87 | 20 | 2 | 2 | 3 | 2 | 2 |
| 99 | 80 | 2 | 2 | 3 | 2 | 2 |
| 137, 142, 237, 307 | 20 | 2 | 2 | 2 | 2 | 2 |

The [checker](replay/check_kempe_adjacent.py) regenerates the
[six input classes](replay/check_kempe_cuts.py) and the
[two split examples](replay/check_kempe_span.py). For each spoke
it initializes breadth-first search with every eligible transfer.
It branches on every pair and component, identifying states only
by palette permutation. The first layer missing a rim colour gives
the stated minimum. It checks all edges of a resulting full colouring.
The table imposes no bound on distances for individual starts or
other graphs.

## Two overlapping deletions

Use an edge \(vw\) with \(\deg v=5\), \(\deg w=5\) or \(6\), in
a simple sphere triangulation with minimum degree five and all
triangles facial. The links meet away from \(v,w\) exactly at
the two incident face tips. Deleting both vertices leaves a
triangulated disk \(D\) with a simple boundary of length six or
seven, possibly with chords on the disk side. Number it from one
tip, with paths
\[
 P=(0,1,2,3),\qquad Q=(3,4,\ldots,\ell-1,0)
\]
seen by \(v,w\) respectively. For a proper word let \(L_v,L_w\)
be the colours omitted on these paths. A filling is a pair of
distinct representatives. A **bad class** is a whole Kempe class
of \(D\) with no member admitting a filling.

Call the sets of extensions of one bad class by just \(v\) and
just \(w\) its \(V\)- and \(W\)-lifts. Each is a union of trapped
classes on the resulting disk. Indeed restricting a switch back
to \(D\) gives a union of component switches. Where both lists are
nonempty they are the same singleton. These exterior colourings
index exactly the common transfers between the two lifts.
A path of transfers and switches involving only these two holes
stays within a single exterior class. We may also switch directly
on \(D\), including through words with both lists empty.

### Equations within one exterior class

Use colours \(0,1,2,3\) as binary pairs, with addition by xor.
For \(h=1,2,3\) hold the partition into cosets of \(\{0,h\}\).
At each triangle there are two changes of the held bit. The dual
paths pair the boundary changes without crossings. Switching by
\(h\) on one side of such a path translates the interval between
its ends. Arbitrary subsets work because each change is constant
on components of the two palettes. Closed curves need not be
switched. See the [interval argument](KEMPE_RINGS.md#the-boundary-operation)
and [Dvořák and Lidický, Observation 4 and Theorem 5](https://arxiv.org/pdf/1907.04066#page=5).

Normalize words in order of first appearance. Record \(w_h\), including
the direction after renaming. All surviving words use at least three
colours, hence have a unique normalizing permutation. With fixed
held bit and actual path pairing, record the support of all normalized
indices reached by interval translations. The support is unchanged
throughout this operation. For each of its indices the number of
extensions with this pairing and support in the class is the same.
Indeed align the held palettes, then use a fixed subset of intervals
and a global permutation to pass between the two named words.
The inverse uses the same paths. This bijection also preserves the
number of components of the two held palettes disjoint from the
boundary. The argument works with more than one pairing producing
the same support by summing their contributions.

Discard directly fillable words. Repeatedly discard a word if some
direction has no support left entirely among the survivors. No
discarded word occurs in a bad class. For each surviving word \(w\),
write \(F(w)\) for its count in the class with one fixed naming.
The equations are
\[
 F(w)=\sum_{S\ni w_h} z_S\qquad(h=1,2,3),
\]
with one variable per distinct surviving support. These are necessary
equations. In computing dimensions we allow rational variables of
either sign. The [checker](replay/check_kempe_adjacent.py) generates
all noncrossing pairings by pairing the first change in turn with
each possible partner and recursing on the two sides. It enumerates
all subsets, renames the direction as the difference of the renamed
first colour and its translate, and eliminates the \(z_S\) first.

| Boundary | Words | Initially unfillable | Survivors | Equations | Variables | Rank | Dimension on \(F\) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 6 | 31 | 18 | 16 | 48 | 45 | 43 | 1 |
| 7 | 91 | 65 | 65 | 195 | 205 | 172 | 6 |

## Adjacent pentagons

**Theorem (Size of a bad hexagon class).**
For \(\deg v=\deg w=5\) a bad class has size \(18k\), its lifts
each have size \(10k\), and \(6k\) members give common transfers.
Here \(k\) is even and \(k\ge4\). All sizes are modulo palette
permutation.

**Proof.**
The table gives the generator of the one-dimensional space above.
In the last columns \(ij\) records the apex \(i\) of the pentagon
(the vertex between the repeated pair) and the difference \(j\)
between the apex colour and the repeated one. Read its rim starting
at the newly inserted vertex at index zero, then \(Q\) for \(V\)
or \(P\) for \(W\). A dash means no lift.

| Name | Word | \(F/k\) | \(V\) | \(W\) |
|---|---|---:|---|---|
| A | 010201 | 1 | 31 | 21 |
| B | 010212 | 1 | 23 | 21 |
| C | 010213 | 1 | 43 | – |
| D | 010231 | 1 | 11 | – |
| E | 012012 | 1 | 03 | 03 |
| F | 012021 | 1 | 03 | 03 |
| G | 012102 | 1 | 32 | 33 |
| H | 012121 | 1 | 23 | 33 |
| I | 012123 | 1 | 43 | – |
| J | 012132 | 1 | 12 | – |
| K | 012301 | 1 | – | 41 |
| L | 012302 | 1 | – | 11 |
| M | 012313 | 1 | – | 41 |
| N | 012323 | 1 | – | 11 |
| X | 012312 | 2 | – | – |
| Y | 012321 | 2 | – | – |

Every available lift is unique. Summation gives the three counts,
and \(k>0\) is integral. By [divisibility by twenty](PAIRING_SWITCHES.md#the-parity-of-the-number-of-components),
\(k\) is even. Suppose \(k=2\). Each lift must then be a single
trapped class of size twenty.

**Parity in the two lifts.** Use the [structure at twenty](PAIRING_SWITCHES.md#what-equality-forces).
For the sum \(J\) of component counts over the six pairs, at each
apex two states have \(J=8\) and two have \(J=9\). Call them even
and odd. Even states have no interior two-colour component, odd
states have exactly one, in direction \(j\) in the table. Two
lifted states with the same held bit and different apices have
opposite parities. Indeed the partition pairing apex and repeated
colour has a contiguous majority triple and determines the apex.
Each other partition has exactly three components, since its pairs
have three rim components in total and no interior one. Alternating
the other bit gives just two states modulo permutation. These are
the two ends of the forward or backward apex switch, reversing
parity.

An interior component of \(D\) stays interior in either lift. Conversely,
if the filled path has distinct end colours, every interior component
of the lift is interior in \(D\). Up to reversal and naming the filled
path reads \(a b a c\). An extra interior component must touch the
middle two positions and avoid the endpoints and inserted vertex.
The internal \(a\) sees \(b,c\) and the inserted colour. The only
possibility is the component of \(b,c\) at the internal \(b\).
Switching it makes the filled path two-coloured, impossible by
the survivor table. Thus B and G are even in both lifts, since an
interior component would have to be in two different directions.

The following forced supports are read by the same pairing enumeration.
Each listed pair is the only support at its first index in that
direction.
\[
 \begin{array}{ll}
 V:&B_1 C_1,\quad B_2 E_2,\quad G_3 J_3,\\
 W:&G_2 L_2,\quad K_3 L_3 .
 \end{array}
\]
The two inserted colours in each comparison agree modulo the held
direction, so the bit agrees on the lift, and the apices differ.
Thus C, E, J are odd in \(V\), and L is odd and K even in \(W\).
At apex 4 in \(W\), K uses up both even places, so M is odd.
At apex 0 in \(V\), E uses up both odd places, so F is even.

The possible supports at \(E_3\) are \(E_3 F_3\) and \(E_3 X_3\).
The first is impossible. In \(V\) we can align the names with
the same held bit, inserted colour 3 and identical rim, using a
global interchange of 1 and 2 on one side if needed. The two
lifts would then differ only by interior switches, which preserve
parity at this apex by the cap argument. Also E's interior component
in \(V\) is interior in \(D\). The only extra possibility on the
filled path \(0120\) is the component containing the middle \(1,2\).
Flipping it would again give F with unchanged parity.

**The contradiction at X.** The only supports at \(X_1\) pair it
with \(L_1\) or \(M_1\). At \(X_2\) the partners are \(C_3\) or
\(J_2\). Each partner has an interior component in \(D\) of the
indicated direction, by the table and the odd states just proved.
The interval bijections preserve these components in the held
direction. Thus every extension of X has interior switches in
directions 1 and 2. Some also have one in direction 3 by \(E_3 X_3\).

Join the four extensions of the **named** X word by single interior
switches. This simple graph has minimum degree at least two and
a vertex of degree three. Hence it has a triangle. But two distinct
switches from a colouring cannot have adjacent outputs. For the
same pair their disjoint components cannot be switched together as
one component. For different pairs, any vertex switched by just one
would force the pair on the third edge to be that same pair. If
both supports have an exclusive vertex this is impossible, and if
only one does, a shared vertex changes between the two noncommon
colours, also impossible. Equal supports would consist entirely of
the common colour, hence of a single vertex. All its neighbours
would have the fourth colour, impossible at an interior vertex
incident to a triangle. This excludes \(k=2\). \(\square\)

## A pentagon next to a hexagon

**Proposition (Shared heptagon counts).**
Let \(\deg v=5,\deg w=6\). In a bad class let \(b,d,u,z\) count
the words \(0102012,0102021,0102101,0102121\), respectively.
The fourteen surviving transfer patterns have counts
\[
 4\text{ copies of }b,\quad 6\text{ of }d,\quad
 2\text{ of }u,\quad 2\text{ of }z,\qquad u+z=b .
\]
The \(W\)-lift has size \(10(b+d)\), so \(b+d\) is even.

**Proof.**
The checker restricts each of the six basis vectors to the words
with two nonempty lists and compares the fourteen columns as
six-vectors. It also checks the relation and sums with weight
\(|L_w|\) for the \(W\)-lift. This is a union of trapped pentagon
classes, giving evenness. Only classes with \(b+d>0\) are reached
from a transfer. The projection forgets sign restrictions on
support variables and does not establish realizability. \(\square\)

## What would finish the induction

Take a least planar counterexample completed to a sphere triangulation.
Use only the [low-degree and separator argument](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
before the structural theorem. There is an edge of type \(5,5\) or
\(5,6\). Indeed if every neighbour of a five-vertex had degree at
least seven, the \(f\) five-vertices would be independent. A vertex
of degree \(d\ge7\) would see at most \(\lfloor d/2\rfloor\le3(d-6)\)
of them around its link. Euler would give \(5f\le3(f-12)\).

**Open target.** On the remaining triangulations with such an edge
and four-colourable contraction, find an exterior class containing
a transfer and a filling, without the Four Colour Theorem or an
unavoidable catalogue. It suffices to do this for one such edge.
In the induction every contraction is colourable by minimality.
A filling yields the two covering cuts on \(G\). Restricting that
colouring to any degree-five deletion gives a class with a successful
single cut. This argument would close the direct three-cut goal
without requiring a marked alternating cycle. It uses no cyclic
implication from the known colouring theorem.

A sharper working conjecture asks this for the exterior class of
**every** transfer on the two edge types. First try to falsify that
strengthening. A negative certificate must close the entire exterior
class under all switches and reject both lists at every member in
the sense of distinct representatives. Failure of a fixed search
depth, of transfers alone, or of a starting class on \(G-v\) is
insufficient. If the strengthening fails, retain the choice of
class. For instance, different smaller planar caps in the hole
may force different supports. Their witnesses need not belong to
the same class.

The next proof steps have different tests.

1. **Hexagon.** At X retain the three numbers \(m_h\) of interior
   components in the two palettes for direction \(h\) together on
   each extension. For fixed \(h\) these extensions partition into
   cubes of size \(2^{m_h}\) by flipping arbitrary interior components.
   They preserve the pairing and \(m_h\). Refine each support variable
   by this integer and match the three distributions at the same
   word. At a lift with distinct path ends, \(J=8+\sum_h m_h\)
   by the argument above, valid at every size. Use the parity counts
   at each apex and the fixed-apex interior switches. Test \(k=4\)
   first. A feasible table is a warning that more information about
   individual switches is needed. A proof must rule out all scales
   or force an escape in some other class. The triangle argument
   alone does not extend to an arbitrary number of vertices.
2. **Heptagon.** Begin with the fourteen shared patterns and
   \(b+d=2\). Keep the pentagon parity on the \(W\)-side and impose
   [parity after exposing a triangle](PAIRING_DYADIC.md#parity-within-a-trapped-class)
   separately on each class on the six-sided \(V\)-side, under the
   short-separator hypotheses. The test is whether the same interior
   component data can support both lifts. Allow both choices of an
   inserted colour whenever a list has size two. An argument for all
   even \(b+d>0\) is required.
3. **Choice across edges.** If individual classes survive, count them
   at the actual rank-four witnesses. For fixed \(v\), a whole class
   on \(G-v\) restricts into one exterior class for each neighbour
   \(w\). Its five contributions to the incidence graph cannot be
   assigned independently. Look for an incompatibility of these
   restrictions around a common pentagon. A contradiction for every
   system arising under minimality suffices. Separate numerical
   solutions for the five spokes would leave this step open.

## Replay

From the repository root with CPython 3.12.3 and the standard library run

~~~sh
python3 -B research/combinatorics/replay/check_kempe_adjacent.py
~~~

The only routine imported from the ring computation apart from
normalization and word enumeration is the noncrossing matching
generator. No configuration list is read. The two finite eliminations
support the stated restrictions, and the eight searches concern
only the given classes. The proofs and replay are internal.
