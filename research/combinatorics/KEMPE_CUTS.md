# Three binary cuts escape a Kempe class

Michael Amor Righi constructed a triangulation with a vertex \(v\) of
degree five and a four-colouring of its deletion from which no sequence of
Kempe changes frees a colour at \(v\). His examples are four-colourable.
The question here is how much of a trapped class can be reused.

Take one binary coordinate from each of three colourings in the class,
add them over \(\mathbb F_2\), and solve a linear system for the other
coordinate. **Three is sharp on these examples.** Fewer never
suffice for a trapped class when every disk edge belongs to a triangle.
Three work on each of the six specified
examples below and on the whole family of order \(81+6k\). In this
family even the full linear span of the class cannot supply both
coordinates. The argument uses no Four Colour Theorem. The [ring argument](KEMPE_RINGS.md)
settles existence with a free choice of class using unavoidability.
A [prescribed class can fail even with unlimited sums](KEMPE_SPAN.md).

## Keeping one coordinate

Let \(G\) be a connected simple graph, \(D=G-v\) connected. Use the
binary cut space of a graph, identifying vertex bits modulo constant
translation with the cuts they define. Write \(\delta x(ij)=x_i+x_j\).
Identify the four colours with \(\mathbb F_2^2\). A proper colouring
\((x,y)\) gives three cuts \(x,y,x+y\) in vertex notation. In a graph
containing a triangle these are the three nonzero points of a plane.
Every permutation of the four colours is affine, since the affine group
has order \(4\cdot6=24\). Thus the plane determines the colouring up to
permutation. On a triangle each of the three cuts misses a different edge.

A Kempe change interchanges two colours on a component induced by those
colours. Let \(K\) be a Kempe class on \(D\), up to permutations. Let
\(L\) be the union of the three cuts over its members and \(W=\langle L\rangle\).
The length of \(x\) on \(G\) is the smallest number of elements of \(L\)
summing to its restriction to \(D\), or \(\infty\) outside \(W\). We allow
either value at \(v\). Call \(K\) trapped if every member uses all four
colours on the neighbours of \(v\).

For a first cut \(x\), let \(F_x\) be the spanning graph of edges
where \(\delta x=0\). The second coordinate solves
\[
                 \delta y(e)=1\qquad(e\in F_x).                 \tag{1}
\]
It exists precisely when \(F_x\) is bipartite. If so there are
\(2^{c(F_x)-1}\) solutions modulo constants, counting isolated vertices
in \(c\). Each component permits an independent interchange of its sides.
For a fixed cut on \(D\) one can equivalently test the two values at \(v\)
by asking that the neighbours with that bit have the same side within
each component they meet. An odd cycle certifies failure.

**Theorem (Two cuts cannot escape).**
Suppose every edge of \(D\) belongs to a triangle of \(D\), and \(D\)
has at least one edge. If \(K\) is trapped, every cut on \(G\) admitting
a solution of (1) has length at least three. In fact if \(a,b\in L\)
and \(a+b\) is a first coordinate of any proper four-colouring of \(D\),
then \(a+b\in L\).

**Proof.**
Two proper colourings of \(D\) with a common nonzero cut are Kempe
equivalent. Rename the colours to agree on the first bit. Solutions for the
second bit differ by a constant per component of the equal-bit edges.
Flipping one such component is precisely a Kempe change.

If \(a+b\) is a first coordinate, it is nonconstant on every triangle.
Hence \(a,b\) cannot miss the same edge of a triangle, since that would
give identical cuts there. Every edge is on a triangle, so \((a,b)\)
is itself proper. It shares \(a\) with a member of \(K\), hence belongs
to \(K\). This gives \(a+b\in L\). A zero cut cannot work on a triangle.
If a full colouring uses a first cut of length one or two, its restriction
shares a cut with \(K\), contradicting that \(K\) is trapped. In particular
a shortest successful triple must use three different colourings. \(\square\)

A local test removes many triples. For any triangle in \(D\) record the
edge missed by each of \(a,b,c\). The sum \(a+b+c\) is constant there
exactly when the three recorded edges are all different, since the
three nonzero binary cuts of a triangle sum to zero. Reject these
triples first. On the other triangles the edge missed by the sum is
the one with odd multiplicity among the three records. This constructs
the part of \(F_x\) inside \(D\) directly. Even after this test there
can be longer odd cycles, so (1) is still required.

## A certificate on 87 vertices

Use [Righi, Theorem 1.1 and Appendix B.2](https://hexagonmath.org/pdf/2612.02983v1#page=30),
with \(v=0\). Bit \(i\) stands for vertex \(i\), with bit 1 fixed to zero.
Write \(bc(t)\) for the vertices coloured \(b\) or \(c\) in \(t\), and
similarly for \(bd\). The following masks use his order and alphabet.

| Cut on the deletion | Hexadecimal vertex mask |
|---|---|
| \(a=bc(t_1)\) | `f3831ac71536c939d0f8c` |
| \(b=bc(t_{11})\) | `f3831ac71536c939d178c` |
| \(c=bd(t_4)\) | `aaca726d534596c6ab354` |

The first two cancel except at vertices 11 and 12. Toggle these adjacent
vertices in \(c\), set \(x_0=1\), and take the following pair on \(G\).

| Bit | Hexadecimal vertex mask |
|---|---|
| \(x\) | `aaca726d534596c6aab55` |
| \(y\) | `d387175654744e5b32eb4` |

Every edge sees a change in at least one bit. Before the toggle neither
choice at 0 works. After it \(F_x\) has three components and (1) gives
four second bits modulo constants. On vertices \(1,\ldots,5\) the pairs
are \(00,11,00,11,01\), leaving \(10\) for vertex 0. Only the first bit
was modified on two vertices of the deletion. Solving (1) can change the
other bit far away.

## The entire span

**Proposition (Cuts retained on six examples).**
Take the graphs and first seeds in the table from
[Righi's v2 data](https://github.com/righi/kempe-degree-five/tree/v2).
The last three sizes refer to Remarks F.1 and F.3. The 99-vertex graph
in this table differs from the 99-vertex member of the family below.
For each graph the minimum successful length is three. The following
table counts all proper colourings of the full graph up to permutation
which have **at least one** cut restricting into \(W\). A column \(j\)
counts those whose shortest cut has length \(j\). The last column
counts the subset whose whole plane restricts into \(W\).

| Vertices | Class size | Distinct cuts | \(\dim W\) | 3 | 4 | 5 | Total | Whole plane |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 67 | 20 | 35 | 14 | 19 | 7 | 18 | 44 | 2 |
| 81 | 20 | 35 | 14 | 20 | 0 | 20 | 40 | 0 |
| 87 | 20 | 35 | 14 | 20 | 0 | 20 | 40 | 0 |
| 99 | 80 | 134 | 18 | 80 | 0 | 80 | 160 | 0 |
| 137 | 20 | 35 | 14 | 50 | 0 | 50 | 100 | 0 |
| 142 | 20 | 35 | 14 | 20 | 0 | 20 | 40 | 0 |

**Proof by exhaustive finite certificates.**
The [checker](replay/check_kempe_cuts.py) stores
each edge set and first seed, with the original input paths and licence.
It checks connectedness, triangular links and the edge count \(3n-6\).
The triangle complex has a circle as each link and Euler characteristic
two, hence is a triangulated sphere. In particular every edge away from
0 is on a triangle away from 0. No high connectivity test is needed.

Starting at the supplied seed, interchange each colour pair on each of
its components, normalize by first occurrence and process newly found
colourings until closed. All meet the full palette at the neighbours of
0. Starting at zero, add every member of \(L\) to each successive layer
and retain unseen sums. This breadth-first search exhausts \(W\) in
order of minimum length, since a shortest sum has shortest prefixes.
The layer sizes starting at zero are
\[
  (1,35,485,3100,7525,4658,565,15)
\]
for the five classes of size 20, and
\[
  (1,134,5747,47599,122311,76916,9196,240)
\]
for the class of size 80. For each sum and each value at 0, search the
equal-bit graph by distance layers. An edge within a layer precludes a
solution. Otherwise alternate bits by layer and enumerate the component
flips except on the component of vertex 1.

Check all edges directly for every returned pair and deduplicate by
the unordered triple \(\{x,y,x+y\}\). For 67 vertices the two whole
planes have length triples \((3,3,4)\) and \((4,5,5)\). All remaining
planes in the table have exactly one cut of finite length, since two
would imply three. This proves completeness for the stated restriction.
\(\square\)

## Why the count persists

**Theorem (Forty colourings throughout the family).**
For the family \(H_k\) of order \(81+6k\) in
[Righi, Section 5 and Appendix C](https://hexagonmath.org/pdf/2612.02983v1#page=34),
including \(H_0=G_{81}\), the lifted class is trapped. Exactly 40
colourings up to permutation retain a cut from its span. Each retains
just one. Its length is three in 20 cases and five in the other 20.

**Proof.**
Here are the local details so that the passage from one finite
calculation to every \(k\) is explicit. Write the disk boundary as
\(u,p,I,w,m,n,q\), with \(I\) a path list of three vertices in the first
step and one thereafter. The old disk has chord \(pq\) and a centre
\(h\) joined to the whole boundary except \(u\). In the new disk remove
\(h,pq\). Add the path \(qABCDp\), edges from \(u\) to \(A,D\) and
from \(w\) to \(B,C\), and three centres
\[
 T\sim uABCD,\quad L'\sim qABwmn,\quad R'\sim pIwCD
\]
joined to the indicated lists. The old class has distinct colours
\(P,Q,V,Y\) at \(p,q,w,h\) respectively. Vertex \(u\) has colour
\(U\in\{V,Y\}\). The word from \(p\) through \(q\) is
\(P\,VQP\,V\,PV\,Q\) or \(P\,Q\,V\,PV\,Q\), respectively.
The lift uses \(PQPQ\) on \(ABCD\), \(Y\) on both \(L',R'\), and
the other of \(V,Y\) at \(T\). The next disk uses \(A,B,L'\) as
\(p,I,h\), so has the second pattern again. For the first disk the
checker verifies the old star and colours in the 81-vertex input and
matches the replacement and lifted class to the 87-vertex input.

For any pair of colours, the induced subgraphs for that pair have
the same boundary connections in both disks and every component
meets the boundary. This is the contact calculation of Righi's Lemma C.1.
It is also checked locally here by taking the two words, the two choices
of \(U\), and the six colour pairs. Therefore Kempe components on the
whole deletion correspond through the common exterior. Switching corresponding
components agrees on the exterior. To see agreement inside, take as first
bit membership in the switched pair. Every lifted first bit follows the
linear rule
\[
 x_A=x_C=x_p,\qquad x_B=x_D=x_q,\qquad
 x_{L'}=x_{R'}=x_h,\qquad x_T=x_u+x_p+x_q .                 \tag{2}
\]
Indeed \(x_p+x_q+x_w+x_h=0\). The switch fixes this first bit, and
the second bit is uniquely determined by the boundary and (1) since
every local component touches the boundary. Thus lifting commutes with
each switch. This proves by induction that the lifts give exactly one
Kempe class, with unchanged colours at the neighbours of 0.

The extra step is to treat **arbitrary sums** of the first bits.
Rule (2) is linear, respects complement, and recovers \(x_h\) at
\(L'\). It identifies the two spans and preserves length. For any
sum, bits are constant at the sites of each of the four fixed types
\(P,Q,V,Y\) in the old disk, with even sum across the types. The bit
at \(u\) is kept separately.

* If the four bits are equal, the triangle on \(h\) and two consecutive
  link vertices is constant, as is \(ABL'\) after replacement.
* If \(x_p=x_q=x_u\), triangle \(upq\) is constant and so is \(ABT\).
* Otherwise the four bits are balanced, and the bit at \(u\) agrees
  with one of \(x_w,x_h\). Indeed if the latter agree, both are opposite
  to \(x_p=x_q\). The bits therefore come locally from membership in
  a pair of the four colours with an allowed choice of \(U\).

In the last case the local colouring gives a reference solution of (1)
on each disk with identical boundary values. Every other local solution
is a flip on a collection of equal-bit components. The contact calculation
gives exactly the same allowed second bits on the boundary, each with a
unique interior extension. This works even if the global second bit has
no expression in the span. Thus for each fixed first bit, including
its value at 0, all second bits correspond bijectively through the
unchanged exterior.

If a second bit restricts into the old span, its linear image under
(2) is the corresponding second bit. To see this, on the four types
the two bits together must distinguish all four colours. Each pair of
types occurs on an edge in the old disk and also in the new disk
without using \(u,T\). Thus the type labels are the four distinct
binary pairs. The label at \(u\) differs from those of \(P,Q\) in
both disks. It is the label of \(V\) or \(Y\), and (2) at \(T\)
gives the other one. This proves the assertion in both directions
using the inverse on the spans. Consequently no whole plane can appear
if none existed before. Each retained plane has one first cut in the
span and two choices of complementary cut, differing by the first
cut. The base row at 81 vertices now proves the theorem. \(\square\)

## Ordered Selmer pairs

**Corollary (A positive contribution at 431).**
For \(G=H_k\), take a twist of the curve of conductor 431 realising
its cuts by [ramification](SELMER_CUTS.md#realising-the-required-support-spaces).
Exactly 80 ordered covering pairs of Selmer classes have the first
class restricting to \(W\) on the primes of \(D\). Of these, 40 have
first cut of length three. In particular the full inclusion-exclusion
count is at least 240. This conclusion for the family does not assume
the general four-colour covering assertion.

**Proof.**
The marking identifies the full Selmer group with the cuts of \(G\).
Its projection on the primes away from \(v\) realises restriction to
\(D\). There are two ordered bases starting with the unique retained
cut of each of the 40 planes. Taking all six ordered bases gives the
lower bound. Equivalently, if \(\rho_e\) is the edge reading, the
positive contribution with first bit restricted is obtained by solving
\(\rho_e(y)=1\) at the primes where \(\rho_e(x)=0\), exactly (1).

For the [single rank-zero construction](SELMER_CUTS.md#one-twist-for-all-graphs-on-a-fixed-vertex-set),
add \(s\) isolated vertices to reach the next order congruent to
one modulo four, allowing \(s=0\). Each cut lifts \(2^s\) times on
the complete marking, so the two restricted pair counts and the lower
bound are multiplied by \(4^s\). Here the classes are in
\(\mathrm{Sha}[2]\). These existence applications inherit the project's
arithmetic proof dependencies. No large twist was computed. \(\square\)

## The direct three-cut question

An independent proof of the following condition would suffice.
For **every** simple sphere triangulation with a degree-five vertex
whose deletion is four-colourable, find **some** Kempe class of the
deletion and a sum of at most three of its cuts for which (1) is
solvable on the full graph, with some choice of bit at the deleted
vertex. The [two-interval argument](KEMPE_RINGS.md) proves this
existence using Steinberger’s structural theorem. It selects a class
by restricting a full colouring. A direct argument at the given
deleted vertex without the catalogue remains open here. The stronger
demand that every trapped class supply such a triple is
[false even for sums of arbitrary length](KEMPE_SPAN.md).

Indeed, augment a simple plane graph on at least four vertices to a
triangulation and induct on the number of vertices. Euler's formula
gives a vertex of degree at most five. At degree at most three a
colour is free after deletion. At degree four with four different
neighbour colours, a path joining one opposite pair in their two
colours precludes such a path for the other pair by planarity. A
switch on a disconnected pair frees a colour. At degree five the
proposed condition would complete the induction. Every edge left after
deletion lies on a remaining triangle.

The examples here have other classes which already extend. They test
a method for leaving a specific trapped class. No argument here forces
a successful sum for an arbitrary disk. In particular the arithmetic
realisation supplies no extra restriction on the binary cut space.
A general approach must allow the choice of a different class.

## Reproduction and sources

Run from the root with CPython 3.12.3, standard library only.

    python3 -B research/combinatorics/replay/check_kempe_cuts.py

The printout gives the graph order, class size, span dimension, counts of
successful first cuts by length, and distinct planes by sorted length
triple. The sentinel 99 means outside the span. On 87 vertices the
successful first-cut counts are 10 at each of lengths three and five.
The controls reject \(K_5\) and count six normalized ordered pairs on
\(K_5\) minus an edge. This is an internal replay.

The graphs, seeds, original failure of Kempe changes, disk construction
and contact argument are due to M. A. Righi,
[A planar triangulation in which Kempe changes cannot always free a vertex of degree five](https://hexagonmath.org/2612.02983v1),
version 2, especially Theorems 1.1 and 5.1, Lemmas C.1 and C.2,
Appendix B and Remarks F.1–F.3. The code rechecks the local contacts
and the needed finite properties from the author's data. The question
examined here concerns sums of binary cuts across different colourings
and the remaining linear system. No priority claim is made.
