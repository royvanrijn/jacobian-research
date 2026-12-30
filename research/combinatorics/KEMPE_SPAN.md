# A trapped Kempe class can lose its entire span

A four-colouring gives two bits at every vertex. Can one choose the
first bit by adding coordinates from colourings in **any prescribed**
Kempe class after deleting a degree-five vertex? Even if we can solve
for the second bit from scratch, the answer is no.

**Theorem (Failure of the entire span).**
There are four-colourable simple sphere triangulations \(G\) on 237 and
307 vertices with a degree-five vertex \(v\) and a trapped Kempe class
\(K\) of \(G-v\) such that **no** first coordinate of **any** proper
four-colouring of \(G\) restricts into the binary span of the cuts of
\(K\). Neither graph has a separating triangle. The second has minimum
degree five. In both, \(K\) has twenty members up to colour permutation,
giving 35 distinct cuts of rank 14.

This rules out a universal three-cut escape and every relaxation
obtained just by increasing the number of summands. A successful class
can still be [chosen using unavoidability](KEMPE_RINGS.md). Finding one
directly without a catalogue remains a separate goal.

## What has to be blocked

Use [the cut conventions](KEMPE_CUTS.md). A Kempe change swaps two
colours on one connected component of their induced graph. A class
is trapped if every member uses all four colours on the neighbours
of \(v\). Write \(D=G-v\), and take colours in \(\mathbb F_2^2\).
Use vertex bits modulo constant translation to represent cuts. Each
member supplies its two coordinates and their sum, independent as a
set of the choice of palette. Write \(W\) for the span of their union.
Length is the fewest such summands needed on \(D\).

Test each \(x\in W\) with both values at \(v\). A lift succeeds if the
edges with equal endpoint bits form a bipartite graph. Indeed the only
conditions on the second bit are that it alternates on those edges.
A constant triangle already prevents this. The main idea is to turn
each previously successful choice into a constant triangle while
keeping the Kempe class unchanged up to a bijection.

## Two modifications inside the disk

Stacking on a face adds a vertex adjacent to its three corners, with
the fourth colour. For a split, take an interior vertex \(p\) of \(D\)
and two nonconsecutive neighbours \(u,y\) around it, **differently
coloured in every member** of \(K\). Give the two closed arcs of its
link from \(u\) to \(y\) to \(p\) and a new copy \(p'\), respectively.
The two copies have the same colour. Fill the quadrilateral
\(u,p,y,p'\) in either of two ways.

* Add a hub joined to all four corners, of the fourth colour.
* Use an icosahedron with one edge deleted. Number the poles 0 and 11,
  with respective rings \(1,\ldots,5\) and \(6,\ldots,10\). Join
  \(1+i\) to \(6+i\) and \(6+((i-1)\bmod 5)\) for \(0\le i<5\).
  Delete edge \(02\) and identify \(0,1,2,3\) with \(u,p,y,p'\).
  For colours \(U,P,Y\) on \(u,p,y\) and fourth colour \(A\), the
  types in local vertex order are
  \[
               U,P,Y,P,Y,A,A,U,A,U,Y,P .
  \]

**Lemma (Effect of a split).**
These lifts biject the old class with a whole Kempe class and preserve
trapping. They identify the two spans linearly, preserving lengths and
both choices at \(v\). Stacking preserves all successful first bits. A
split deletes precisely those successes satisfying \(x_u=x_p=x_y\).
For each surviving bit the old and new second bits correspond bijectively.

**Proof.**
In the intact icosahedron each pair of colour types induces a tree on
six vertices, as seen by tracing its five edges in the list above.
Deleting \(02\) splits the \(UY\) tree into two pieces touching \(u\)
and \(y\) separately. Every other pair still induces a connected graph
meeting the boundary. The hub gives exactly the same connections.
In particular the two copies are connected for **every** pair containing
\(P\). Thus the global two-colour components correspond to the old ones
after identifying the copies. All local components touch the boundary.
For stacking the new vertex is a leaf in each pair containing its colour.

To see that switches commute with lifting, choose membership in the
switched pair as first bit. It stays fixed under the switch, and the lift
of any coordinate obeys
\[
           x_{p'}=x_p,\qquad x_A=x_u+x_p+x_y.                 \tag{1}
\]
The three old colours are still distinct after the switch by the
hypothesis on the entire class. Hence (1) gives the same first bit in
the lift after switching. The second bit is forced by alternation on
each local two-colour component from its boundary values. The same
argument applies to stacking with the three corners in (1). This proves
closure and reachability in both directions. The rim is unchanged.

Rule (1) is linear, respects complements and has restriction as a left
inverse. It therefore applies to every sum and preserves minimum length.
If the three bits coincide, all patch vertices have that bit and some
triangle is constant. Otherwise each bit occurs on two of the four
types. For these two pairs the local connections are just those above.
In particular the copies are linked by an even path, forcing their
second bits to agree. Alternation on the patch is consistent and forced
from the old values, since each pair is bipartite by type and imposes
only the old contacts. Conversely a solution descends by identifying
the copies. A face used for stacking could never have been constant in
a successful bit. \(\square\)

## Proof of the theorem

Start with the 142-vertex graph and first seed from
[M. A. Righi, Remark F.3](https://hexagonmath.org/2612.02983v1),
using the [stored graph and seed](replay/check_kempe_cuts.py).
Here \(v=0\) and its neighbours are \(1,\ldots,5\). The twenty
successful first bits in this span split equally between lengths
three and five. The following recipe gives both counterexamples.

Let \(S(i,j,k)\) stack on the indicated face, returning the new vertex.
Let \(T(i,j,k)\) split **the middle vertex** with a hub, returning the
hub. Let \(B(i,j,k)\) split the middle vertex and return its **copy**,
using a hub throughout for order 237 and the icosahedron throughout
for order 307. The copy gets the arc from \(i\) to \(k\) starting with
the smaller of the two neighbours of \(i\) in the link of \(j\). Number
new vertices consecutively, copy first and then hub or local vertices
4 through 11 in order.

Run the first block for \(i=0,\ldots,4\), then the second block for
\(i=0,\ldots,4\). In each put \(j=(i+1)\bmod 5\). Read left to right.

    c = 47+i, q = 67+j
    p = S(c,37+i,52+i), s = T(c,q,q+20), t = S(c,q,s)
    b[i] = B(p,c,t)

    a = 37+i, b = b[i], c = 57+i, e = 72+i, f = 87+i, g = 112+j
    p = T(b,c,e), x = S(b,c,p), left = T(a,b,x)
    r = T(e,f,g), y = T(p,e,r), h = T(x,p,y)
    B(left,x,h)

Write \(X(t)\) for the bit at vertex \(t\). Applying (1) in the first
block gives \(X(p)=X(c)+X(37+i)+X(52+i)\) and \(X(t)=X(q+20)\).
In the second block \(X(b)=X(47+i)\), \(X(x)=X(e)\),
\(X(left)=X(a)+X(b)+X(e)\) and \(X(h)=X(r)=X(e)+X(f)+X(g)\).
Thus each final split excludes a simultaneous pair of equalities
on the **original** vertices.

| Block | First equality | Second equality |
| --- | --- | --- |
| First | \(x_{37+i}=x_{52+i}\) | \(x_{47+i}=x_{87+j}\) |
| Second | \(x_{37+i}=x_{47+i}\) | \(x_{87+i}=x_{112+j}\) |

Check these tests on the original twenty successes. Each of the first
five tests hits one of length three and two of length five. Their union
leaves five of each length. On those ten each of the next five tests
again hits one of length three and two of length five. Their union
leaves nothing. Intermediate operations cannot create successes by
the lemma, so these ten exclusions suffice.

The [checker](replay/check_kempe_span.py) verifies the finite inputs
to this argument, including all split hypotheses in the entire lifted
class. It also checks the conclusion directly on the finished graphs,
without using the exclusion argument. Each graph is connected, has
\(3n-6\) edges and every induced vertex link is a cycle. Its triangles
therefore form a closed connected surface of Euler characteristic two,
a sphere, with every triangle facial. Each edge occurs in exactly two
listed faces. The degrees and rim are checked directly. The two pairs
of bit masks in `FULL` are proper colourings checked on every edge.
Generating all component switches on the deletion from one lifted
member recovers precisely the twenty lifts, all trapped. Normalise
each cut to vanish at vertex 1 and take successive sums with all 35
generators until exhaustion. The layer sizes from length zero are

\[
           1,\ 35,\ 485,\ 3100,\ 7525,\ 4658,\ 565,\ 15.
\]

For each graph, among \(2\cdot 2^{14}=32768\) lifts, 32738 have a
constant triangle. The other thirty (twenty of length one and ten of
length three) all fail the alternation test. This proves the theorem.
\(\square\)

The obstruction persists for all orders at least 237 by repeatedly
stacking away from the rim. It also persists at orders \(307+9k\)
with minimum degree five. In the last icosahedral patch split local
vertex 6 between 7 and 10 using another such patch, and repeat in the
newest patch. These neighbours are nonconsecutive with distinct types
\(U,Y\). The interior vertices have degree five and each copy has at
least three old and three new neighbours. Other old degrees do not
decrease. A full colouring also extends after such a split. If the
two end colours coincide, first use a spare distinct colour at one
end in the local pattern, then interchange those two colours on just
that end's local component. The missing edge keeps the other end out
of it. Both copies still have the original middle colour.

## A parity check on the last thirty

**Lemma (Component parity).**
For a bit on a sphere triangulation with no constant triangle, the
equal-bit graph is bipartite exactly when **each of its components
contains an even number of vertices of odd ambient degree**.

**Proof.**
For a component \(Q\), the sum of its ambient degrees modulo
two counts faces meeting it in one vertex. Given an alternating second
bit, replace each such face's contribution by the sum of the second
bits at the other two vertices. A face meeting \(Q\) twice contributes
the same opposite bit twice. Every edge leaving \(Q\) contributes its
outside bit twice over the two incident faces, giving zero.

Conversely, bound a disk by a simple equal-bit cycle of bit zero,
exchanging bits if necessary. The number of faces inside with two
zeroes has the parity of the cycle length, by counting zero-zero edges.
It also has the parity of the sum of ambient degrees over the bit-one
components inside, since none crosses the cycle. Thus even component
sums exclude every odd cycle. \(\square\)

In both examples each of the last thirty lifts has two components
violating this condition.

## Why some starting classes resist this construction

For each disk vertex \(t\), let \(f(t)\) list its two-bit colours in
all members of the class. Put \(\Delta=\{f(a)+f(b):ab\in E(D)\}\).
Call two lists compatible when they differ at every entry.

**Proposition (Protection by triangles).**
If every compatible pair in \(\Delta\) occurs on two edges of some
triangle of \(D\), every successful first bit in the span survives
every finite sequence of the permitted splits and stacks. This applies
to the 137-vertex first seed in the same data.

**Proof.**
Every sum of coordinates acts on edge differences by a linear functional.
Two compatible lists cannot both evaluate to zero for a successful bit,
since their witnessing triangle would be constant. Their sum is the
third edge difference of that triangle and hence belongs to \(\Delta\).
A split uses two compatible differences on \(up,py\). Edges transferred to
the copy retain their differences. Inside the patch every difference
is one of these or their sum by (1). Stacking has the same property. Thus the set
of differences and the functional on it persist. No later split can meet the exclusion
test, even if an original witnessing triangle has disappeared.
For order 137 the checker finds 45 differences and 90 compatible
unordered pairs, all 90 witnessed. There are ten successes of length
three and ten of length five. \(\square\)

## Replay and scope

    python3 -B research/combinatorics/replay/check_kempe_span.py

This is an internal exact finite check in CPython 3.12.3 using the standard
library. The [original data](https://github.com/righi/kempe-degree-five/tree/v2)
and obstruction to Kempe changes are due to Righi. The argument here
concerns sums across the class and rechecks the needed properties from
the embedded data. It requires neither unavoidability nor the Four Colour
Theorem. No priority claim or external verification is implied.
