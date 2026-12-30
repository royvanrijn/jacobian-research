# Why one alternating cycle can fail

The [marked repair conjecture](KEMPE_PARITY.md#what-would-finish-a-direct-proof)
is false. The short obstruction uses 25 vertices. A second construction
works even without separating triangles and shows why a repeated exchange
can behave quite differently.

Let \(G\) be a simple sphere triangulation and \(H\) its cubic dual.
Call a perfect matching successful if all cycles of its complementary
2-factor are even. A start \(M,e\) has exactly two odd complementary
cycles and \(e\in M\) joins them. For two matchings let \(c(M,P)\)
denote the number of cycles of their symmetric difference. This counts
the disjoint exchanges from the original matching. In a sequence of
exchanges each cycle need only alternate for the **current** matching.
Edges may be reused. See also [Ito et al., §1 and Figure 1](https://arxiv.org/pdf/1907.01700#page=2)
for the distinction with two given matchings.

**Theorem (Cost of a marked repair).**
For every integer \(k\ge 1\) there is a simple sphere triangulation on
\(49k+2\) vertices with no separating triangle and a start \(M,e\) with
both odd cycles of length five. It has the following properties.

* The minimum of \(c(M,P)\) over **all** successful perfect matchings
  \(P\) is \(k+1\). A minimizer omits \(e\).
* Every first alternating exchange through \(e\) leaves at least
  \(2\lceil k/2\rceil\) odd complementary cycles.
* Two successive exchanges through \(e\) suffice. The first attains
  this lower bound, and the second returns \(e\) to the matching.

In particular, at \(k=1\) even a free choice of the edge to exchange
cannot give a one-cycle repair. For \(k\ge3\), starting through \(e\)
necessarily increases the number of odd cycles.

## A smaller example by direct enumeration

In the [checker](replay/check_kempe_exchange.py), take the 23 triangles
in the list in the function named **double**. This disk has vertices
0 through 13 and rim \(12,7,10\). Glue two copies along this rim with
12 and 7 interchanged. On each copy use the high bit of the colour word
\(10302132120320\) in vertex order. The only improperly coloured edge
is \(7\,12\). The dual equal-bit matching contains its dual \(e\), joining
the two triangles of a complementary factor with lengths \(3,3,40\).

Recursively match the least remaining dual vertex to each of its
available neighbours and delete the pair. Every matching occurs exactly
once by its choice at each such vertex. Of the 1,084 matchings, the
successful ones have the following counts.

| \(c(M,P)\) | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \(e\notin P\) | 0 | 40 | 10 | 10 | 0 | 0 |
| \(e\in P\) | 0 | 1 | 8 | 18 | 8 | 1 |

A proper colouring uses the word 12030312301203 on one disk and
interchanges colours 0 and 2 on the other. The colours then agree on
the identified rim. This example has a separating triangle. No minimality
is asserted. The rest of the proof uses a different disk.

## Counting cycles with the cut code

Use [sphere duality](KEMPE_PARITY.md#the-binary-codes-on-the-two-sides).
A bit \(x\) constant on no facial triangle gives the matching
\(M_x=E-\delta x\), and every perfect matching occurs this way.
A successful matching is \(M_z\) for the first bit of some proper
four-colouring \(Q\). Conversely every such bit succeeds. We use 0,1,2,3
for the colours and the high bit as first bit unless specified.

For \(d=x+z\) over \(\mathbb F_2\), write \(b(d)\) for the total
number of connected components on the two bit values, counting isolated
vertices and assigning zero components to an empty side. Then
\[
             c(M_x,M_z)=b(d)-1.                              \tag{1}
\]
Indeed \(M_x\triangle M_z=\delta d\) consists of vertex-disjoint dual
cycles. Each new circle cuts a region of the sphere in two. Two primal
vertices are in the same region exactly when they are joined on equal
bits. One direction follows by drawing the primal path. For the other,
a path in the region can be perturbed to cross dual edges transversely,
avoiding dual vertices, and gives a walk through the corresponding
dual faces. Thus a single exchange is exactly a minimal nonzero cut
word, with both sides connected.

## The disk constraint

Use the following triangles on vertices 0 through 14. They have rim
\((A,B,C,D)=(1,13,12,14)\) and bit word \(x=001001111010011\).
In particular the rim bits are \(0101\).

~~~text
(0,1,2)   (2,3,0)   (2,4,1)     (2,5,3)     (4,2,5)     (5,6,4)
(3,5,6)   (6,7,3)   (7,3,0)     (1,8,4)     (8,4,6)     (7,9,6)
(8,6,9)   (8,10,1)  (9,8,10)    (7,11,9)    (10,9,11)   (7,12,0)
(12,7,11) (10,11,12) (10,13,12) (12,14,0)   (13,10,1)   (1,0,14)
~~~

Coning the rim gives a connected closed triangulated surface with
16 vertices, 42 edges and 28 faces. Each edge occurs twice and each
link is connected, hence a circle. Euler characteristic two gives the
sphere. Every triangle is facial in the coned graph. Thus the disk
has no rim chord or extra triangle.

**Local test.** Let \(Q\) be a proper four-colouring of the disk
and \(z\) any partition of its palette into two pairs. If every
component of \(x+z\) meets the rim, then
\[
        Q_A\ne Q_C \quad\Longrightarrow\quad
        z_A\ne z_C\ \text{ and }\ z_B=z_C .                   \tag{2}
\]
To see this, when \(Q_A\ne Q_C\), name the three different colours
at \(A,B,C\) respectively \(0,1,2\). The table gives all extensions
and one component disjoint from the rim for each forbidden partner
of 0 in the bit partition.

| Colour word | Partner 1 | Partner 2 |
| --- | --- | --- |
| 102031231031213 | 4,5,8 | 11 |
| 103220301231213 | 6 | 5 |
| 103221301231213 | 6 | 0,7,11 |
| 103221031230213 | 3,4,5,6,8,9 | 0 |
| 103221031231213 | 3,4,5,6,8,9 | 0 |
| 301220301231211 | 6 | 5 |
| 301223011230211 | 5 | 0 |
| 301220311230211 | 6 | 0 |

For completeness, branch on an uncoloured vertex with the most
coloured neighbours, trying every colour missing at those neighbours.
Starting at the three fixed vertices gives the eight leaves above.
The [checker](replay/check_kempe_exchange.py) runs this recursion and
checks the components including isolated vertices. The only remaining
partner is 3, proving (2).

Now attach two disks by placing their first three rim vertices at
\((P,S,R)\) and \((R,S,P)\), respectively. Their fourth vertices can
be different. If neither has a component missing its rim then
**the full colours at \(P,R\) agree**. Indeed if they differed,
(2) would put \(z_S\) equal to both distinct bits. This is the
obstruction used below.

## A sphere with no separating triangle

Take vertices \(u,v,t,w\). Put \(a_0=b_0=t\) and \(a_k=b_k=w\).
For \(0<i<k\) take two distinct new vertices \(a_i,b_i\). For each
\(1\le i\le k\) take new vertices \(p_i,q_i,r_i\) and place four
copies of the disk on the following rims, in \(A,B,C,D\) order.
All interiors are disjoint.

| Disk | \(A\) | \(B\) | \(C\) | \(D\) |
| --- | --- | --- | --- | --- |
| First left | \(p_i\) | \(q_i\) | \(u\) | \(a_{i-1}\) |
| Second left | \(u\) | \(q_i\) | \(p_i\) | \(a_i\) |
| First right | \(p_i\) | \(r_i\) | \(v\) | \(b_i\) |
| Second right | \(v\) | \(r_i\) | \(p_i\) | \(b_{i-1}\) |

At every internal index \(j\) add faces \(p_j a_j b_j\) and
\(p_{j+1} a_j b_j\). Finish with \(uvt,uvw\). To see the embedding,
draw in order disjoint arcs from \(u\) to \(v\) through \(t\), through
each \(a_j,b_j\), then through \(w\). Put \(p_i\) between consecutive
arcs, joining it to their internal vertices. On the left this leaves a
quadrilateral with opposite corners \(u,p_i\), split by the path
through \(q_i\). On the right use \(v,p_i\) and \(r_i\) in the same
way. The edge \(uv\) closes the outside.

No rim has a chord. Among edges outside the interiors, deleting \(uv\)
and the edges \(a_j b_j\) leaves a bipartite graph with one part
\(u,v,p_1,\ldots,p_k\). Each deleted edge has just its two facial
common neighbours there. Hence the sphere is simple with no separating
triangle. There are \(4+2(k-1)+3k+44k=49k+2\) vertices.

The disk bits agree everywhere, with \(u,v,p_i\) zero and the other
rim vertices one. All faces are mixed. Set \(M=M_x\) and let \(e\)
be dual to \(uv\). Inside a disk the dual bit cut runs in two paths,
visiting 22 faces from \(AB\) to \(BC\) and two from \(CD\) to \(DA\).
These counts follow by tracing the two changing edges per triangle.
The long paths pair at each \(q_i,r_i\) to give \(2k\) cycles of
length 44. The four short paths at each internal gap and its two
extra faces give length ten. At each end two short paths and the
face on \(uv\) give length five. This accounts for all \(98k\) faces.
Thus \(e\) joins exactly the two odd cycles.

## Why the number of disjoint exchanges grows

Let \(Q\) be any proper colouring, \(z\) its high bit. In each group
of four disks at least one disk has a component of \(x+z\) disjoint
from the rim. Otherwise (2) used on both pairs gives
\(Q_u=Q_{p_i}=Q_v\), impossible on \(uv\). The \(k\) components
so obtained are distinct global components. If both bits occur on
the union of the rims, this gives \(b(x+z)\ge k+2\).

If \(x+z\) is constant on that union, then \(z_A=z_C\) on every
disk. In each group one pair has different full colours at its two
opposite corners, since \(Q_u\ne Q_v\). By (2) **both** disks
of this pair have a component missing the rim. Thus
\(b(x+z)\ge 2k+1\ge k+2\). Formula (1) gives the claimed lower
bound even if the successful matching retains \(e\).

## Why a first exchange can increase oddness

Let \(M_h\) be obtained by one alternating cycle through \(e\).
Then \(h_u\ne h_v\) and both sides of \(x+h\) are connected, each
meeting \(uv\). No disk has a component of \(x+h\) missing the rim.

In a disk where \(h\) cannot be completed to a proper colouring as
first bit, the equal-\(h\) graph contains a simple odd cycle. Take
the side of that cycle inside the disk, even if the cycle uses rim
edges. If it has length \(l\) and encloses \(f\) triangular faces,
then \(3f\equiv l\bmod 2\) by counting edges. No edge of the dual
cut \(\delta h\) crosses the cycle. Those \(f\) dual vertices
therefore contain a whole odd complementary cycle.

In each group of four disks at least one disk must fail this local
completion. Otherwise choose a completion **separately** in each disk.
Whenever \(h_A\ne h_C\), (2) forces \(h_B=h_C\), independently
of the second bit. Applying this to opposite orientations gives
\(h_u=h_{p_i}=h_v\), a contradiction. So at least \(k\) distinct
odd cycles survive. Their total number is even since the dual has
even order. This proves the rounded bound.

## Witnesses attaining both bounds

Read each word in the disk's vertex order. Use the first row for a
left disk whose \(D\) is \(t\) or \(w\), the second for the other
left disks.

| Disk | Direct colouring \(Q\) | Intermediate bit \(h\) | Final colouring \(R\) |
| --- | --- | --- | --- |
| Left at an end | 103012322031023 | 001001111010011 | 103012322031022 |
| Left at a gap | 103012322031022 | 001001111010011 | 103012322031023 |
| First right | 103220103213233 | 001110001101111 | 302110322130122 |
| Second right | 123001233012033 | 010101011001011 | 312001312032022 |

Both colourings are proper in each disk. On \(u,v,p_i,q_i,r_i\)
their values are respectively \(0,2,0,2,3\) and \(0,1,0,2,2\).
On \(a_j,b_j\) at an internal gap they are \(2,3\) and \(3,2\).
On \(t,w\) they are 3 and 2. Thus they agree across disks and are
proper on every added face. Write \(z,y\) for their high bits.

On the rims \(x+z\) is one just at \(v\). The rest of the rim graph
is connected after deleting \(v\). Inside the disks every component
reaches a rim except the singleton 5 in each second right disk.
This gives \(b(x+z)=k+2\) and \(z_u\ne z_v\), attaining the first bound.

The bit \(h\) agrees with \(x\) on the rims except at \(v\), and
every face is mixed. On the rims both \(x+h\) and \(h+y\) are one
just at \(v\). On left disks both differences are constant. On
each right disk each difference has two connected sides meeting its
rim. Thus (1) gives one cycle at each step from \(M_x\) to \(M_h\)
to \(M_y\). Both use \(e\).

In the first right disk the intermediate cut has one path of 24
faces between \(DA,AB\). In the second it has one path of 11 between
\(BC,CD\) and a cycle of 13. The paths join at \(p_i r_i\). Between
successive groups they continue through the two gap faces and the
two short left paths. The two end faces join the ends via \(e\)
and the two short left paths at the ends. This gives one cycle
of length \(35k+6(k-1)+6=41k\), together with \(k\) cycles of
length 13 and \(k\) left cycles of length 44. Exactly
\(2\lceil k/2\rceil\) are odd. This completes the proof. \(\square\)

## Changing the binary coordinate can still fail

**Corollary (Two choices from one contraction).**
For any \(m\ge1\) take the sphere above with \(k=2m+1\).
There is a single colouring of the contraction of \(uv\) with **two**
admissible binary coordinates. For either initial matching there
are exactly two odd complementary cycles joined by \(e\), and every
successful matching differs by at least \(m+1\) cycles.

**Proof.**
Colour \(u,v,p_i\) by 0, and \(t,w,b_j\) by 3. Use colour 2 at
\(a_j\) for \(1\le j\le m\) and 1 for \(m<j<k\). Give \(q_i,r_i\)
colour 2 through group \(m+1\) and 1 thereafter.

In the first \(m\) groups use the words \(103012322031022\) and
\(103012322031023\), with rims \(0202\) and \(0203\), as prescribed
by \(D\). In the last \(m\) groups interchange colour names 1 and 2
in those words. In the middle group also allow rim \(0201\) by
interchanging 1 and 3 in the word with rim \(0203\). All edges
except \(uv\) are proper. Both the high and low bits distinguish
0 from 3. The third partition puts them together, making the two
faces at \(uv\) constant.

For the high bit the first \(m\) groups have exactly the disk
bits of the theorem, and for the low bit the last \(m\) groups
do. The component lower bound used only those groups, the edge
\(uv\) and the distinction between one and two values on their
rims. Applied to these \(m\) groups it gives \(c\ge m+1\)
for each choice. Neither starting bit is successful. Hence the
[marked-edge reduction](KEMPE_PARITY.md#the-induction-needs-only-two-adjacent-odd-cycles)
puts the endpoints of \(e\) on distinct odd cycles, the only odd
ones. \(\square\)

## What the induction still needs

All these triangulations are four-colourable by the displayed words.
The obstruction concerns an initial matching, even with a choice
of projection from one fixed contraction. The graphs contain
separating quadrilaterals and vertices of degree four. They leave
room for a [degree-five argument](KEMPE_PARITY.md#what-would-finish-a-direct-proof)
on the smaller class left by elementary reductions. The two successive
exchanges proved here concern just the displayed family.

## Replay

    python3 -B research/combinatorics/replay/check_kempe_exchange.py

The checker contains the exact faces, input bits and colour words.
It verifies the small double independently of the disk proof by
enumerating all dual perfect matchings. For the larger family it
checks the disk, the eight local colourings, the path counts and
all local witnesses. As controls it assembles \(k=1,\ldots,5\)
and checks both starting projections for the corollary at \(k=3,5\).
The general statements use the gluing arguments above. The examples
were found by searching triangulated disks with a boundary record
of possible colourings and components. Replay requires only these
explicit inputs. Checks are internal, with CPython 3.12.3 and the
standard library. No claim of priority is made.
