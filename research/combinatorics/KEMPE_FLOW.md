# Moving charge along high edges

The [bound at isolated vertices and leaves](KEMPE_FRINGE.md) leaves
one way for a high vertex to contribute three units. It must be a
seven with two high neighbours. We show that one of those neighbours
can take a unit, even if several vertices choose it simultaneously.
We also move the remaining positive unit off every seven-leaf whose
high neighbour is a seven.

## A two-unit bound

Continue to work in a least counterexample completed to a simple sphere
triangulation. Let \(H\) be the subgraph induced by vertices of degree
at least seven, called high vertices. For \(h\in H\), let \(d\) be its
degree in the triangulation and \(q\) its degree in \(H\). Call an
edge mixed if it joins a seven to a vertex of degree at least eight.
Let \(B\) be the set of vertices of degree at least two in \(H\), and
\(F\) the set of leaves of \(H\) on mixed edges.

**Theorem (Transfers along high edges).**
There is an integer charge \(Q\) on \(H\) with sum at least 24 and
\[
  Q(h)\le\min(2,q,12-d).
\]
Every leaf outside \(F\) has nonpositive charge. In particular
\[
       24\le 2|B|+|F|\le 2|E(H)|.
\]
At least twelve high vertices have positive charge, all of degree at
most eleven. If every high vertex is a seven, at least twelve of them
have two or more high neighbours.

**Proof.**
Let \(k,j\) count the neighbours of degree five and six respectively.
Of the \(k\) fives, \(r\) are private, meaning that their only high
neighbour is \(h\). Let \(c\) count the five-neighbours flanked on the
link of \(h\) by two fives, with high tips opposite \(h\) on both of
those edges between fives. Start with
\[
  T(h)=k+r-2(d-6)-c=12-d-q-(j-r)-c .
\]
We have \(r\le j\) by the [matching argument](KEMPE_SINGLE.md), and
\(\sum_H T\ge24\). Write \(\ell(h)\) for the number of five-neighbours
flanked on this link by two **high** vertices and having at least
one low neighbour anywhere in the triangulation. Use
\[
                         U(h)=T(h)-\ell(h).
\]

To see why \(\sum_H U\ge24\), examine the link of a five \(f\).
With \(a\ge 2\) high neighbours its discarded charge in the
[initial rule](KEMPE_CHARGE.md#the-charge-and-the-comparison)
was \(2-a\). For \(f\) to count in \(\ell(h)\), the link of \(f\)
must have three consecutive high vertices with \(h\) in the middle.
This follows by reading the two triangles on \(fh\). We must have
\(a=3\) or \(4\), and the number of such middle positions is then
\(a-2\). The saving in \(c\) requires three high neighbours, one
flanked by two fives and the other two consecutive. These are
different orders. Thus no negative unit has been used twice.

Use the following two rules simultaneously, deciding all transfers
from the original \(U\).

1. If \(U(x)=3\), choose a high neighbour \(y\) such that the two
   positions on **each** side of \(y\) on the link of \(x\) are
   fives. Send one unit from \(x\) to \(y\).
2. If \(x\) is a leaf of \(H\) with \(U(x)>0\) and its high
   neighbour is a seven, send that neighbour one unit.

Define \(Q\) by subtracting outgoing and adding incoming units. We
prove the existence in rule 1 and the capacity bounds for both rules.
In particular no choice between equally eligible neighbours needs
coordination.

## Which sevens send

The bounds on \(T\) in the [preceding theorem](KEMPE_FRINGE.md#charge-on-the-high-subgraph)
give \(U\le3\), with equality only at \(d=7,q=2\). Equality forces
\(j=r\) and \(c=\ell=0\). Thus every six on this cyclic link can be
matched to a distinct adjacent private five. Such a five cannot
be next to a high vertex on the link. Throughout the proof, a
*mark* is a five selected by this matching.

We use the [interval game](KEMPE_RINGS.md#the-boundary-operation).
A complete ranking excludes a disk in the least counterexample,
since the smaller exterior can be coloured and then switched to a
filling. We may lengthen a positive-length path of exterior contacts
as in the [path argument](KEMPE_FRINGE.md#lengthening-an-exterior-path),
keeping both ends and all old edges. No path of length zero is
lengthened. The checks below use all noncrossing pairings and up
to two intervals at a time, except for the single contraction test.

For rule 1 generate the seven-letter words with two high letters
and all possible sets of marks as above. Only words with no eligible
\(y\) need testing. Delete the centre and all the low neighbours.
At a mark we can also delete the two outside tips of the marked
five, since they are low by privacy. Use the first mark if present,
including the next one if marked too. This gives a block of two or
three tips. Just as in the
[leaf test](KEMPE_FRINGE.md#one-high-neighbour), use exterior paths
of two edges at both ends of a block and test both zero and one edge
in the middle of a block of three. Having a second high letter on
the link does not change the tip contacts. Each tip meets just the
two incident low link vertices by the second ring argument.
Every test ranks completely. This proves the required existence.

For rule 2 the earlier theorem gives \(d(x)=7\) and \(U(x)=1\).
Write the six neighbours other than \(y\) in order, starting just
after \(y\). If \(k\ge3\), the
[initial charge theorem](KEMPE_CHARGE.md#the-charge-and-the-comparison)
gives \(555666\) or \(655566\) up to reversal. Otherwise \(k=2\)
and some five is private, since \(k+r\ge3\). A private five cannot
be at either end of the word. With the fives nonconsecutive, the
test deleting the two outer tips of one such private five always
ranks completely. The remaining possibilities for the six positions
are therefore
\[
        555666,\quad655566,\quad556666,\quad655666,\quad665566
\]
up to reversal. In particular both face tips of the sending edge are
low under either rule, and any five among them has a low neighbour
on the sender's side.

## Receiving at a seven

Write the link of the receiver \(y\) as
\[
                         x,b,L,M,N,R,a
\]
where \(x\) sends and \(a,b\) are the face tips of \(xy\). We claim
\[
  d(L),d(R)\ne5,\qquad
  d(M)=5\ \Longrightarrow\ d(L)\ge7,\qquad
  d(N)=5\ \Longrightarrow\ d(R)\ge7.                         \tag{1}
\]
Also a seven receiving by rule 1 has \(q\ge2\).

For the tests take the outer ten-cycle of the two stars. Its first
six positions \(s\) run from \(a\) to \(b\) on the link of \(x\),
and its remaining four positions \(t\) are \(L,M,N,R\). The cycle is
induced by the [two-star argument](KEMPE_FRINGE.md#a-component-consisting-of-two-sevens).
Delete both centres. On the cycle use symbols \(5,6\) for deleted
vertices of known degree and \(*\) for a retained vertex of any
degree. The latter is encoded as 7 in the checker. A deleted vertex
of degree \(D\) contributes \(D-4\) edges to the outer walk, or
\(D-5\) at \(a,b\). Each run of deleted positions contributes one
additional vertex beyond its path lengths. Allow repeated positions
on the resulting walk, as in the interval lemma.

For (1) test \(t=5***,65**\) and their reversals. In rule 1 use
\(s=55**55\), so reflection suffices for the reversals. The first
test ranks completely. In the second the rim has length eleven.
Among proper boundary words up to permutation, 5,797 have no
filling. Use the [support calculation](KEMPE_CHARGE.md#a-uniform-boundary-computation)
with **all** subsets of paired intervals. At each step discard
a word if in some direction every pairing has a discarded output.
At stability 729 words remain. None permits a filling with just
\(xb\) improper. This is impossible since the
[rank-four incidence](PAIRING_PLANAR.md#vertex-cuts-in-the-row-space)
\(S_{xb}=\chi_{G/xb}(4)/24\) is positive by minimality. Indeed a
colouring after contracting \(xb\) restricts to a proper exterior
colouring before that contraction, and its exterior word cannot have
been discarded. Finally \(t=6666\) ranks completely. By lengthening
noncommon paths this last test excludes all-low \(t\), proving
\(q\ge2\) for this receiver.

For rule 2 take all five displayed \(s\) and all four tests of (1).
All rank directly except \(s=556666,\ t=**56\), for which we use
one more deletion. Number positions from zero. The five \(s_1\) is
private, since \(s_0=a\) sees both centres. Its two outer neighbours
\(u,v\) on the edges \(as_1,s_1s_2\) are low. Vertex \(u\) sees
\(R,a,s_1\) because \(a\) has a path of zero edges. Vertex \(v\)
sees \(s_1,s_2\). These lists exhaust their contacts with the cycle.
For \(u\) apply the second ring argument at both centres. For \(v\)
it suffices to exclude a contact with a noncommon position \(z\)
on the \(y\) side. Then \(v,s_1,x,y,z\) would form an induced
pentagon. Its compulsory apex by the
[short separator reductions](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
would be a common neighbour of \(x,y\) adjacent to \(v\), contrary
to the second ring at \(x\). Thus on deleting \(u,v\) their path
lengths are \(d(u)-5,d(v)-4\). Both tests with lengths \(0,2\)
and \(1,2\) rank completely, proving (1).

Every five on the link of \(y\) now sees another high vertex,
so \(r=0\). On the side \(b,L,M\) there is at most one unit in
\(k-\ell\). Indeed if \(b,M\) are both fives then \(L\) is high,
so \(b\) is counted in \(\ell\) between \(x,L\), having a low
neighbour on the sender's side. The same holds for \(N,R,a\).
Hence \(U(y)\le0\).

There are at most three senders on this link, since their flanking
positions are low. One or two incoming units leave \(Q(y)\le2\).
With three senders the gaps have lengths two, two and three in
edges. In the length-three gap both intermediate vertices are at
distance two from a sender and are therefore not fives by (1).
Each five in either shorter gap is counted in \(\ell\). Thus
\(U(y)\le-2\) in this case. A receiving seven cannot be a leaf.
For rule 1 we tested this directly, and for rule 2 two adjacent
seven-leaves have nonpositive \(T\) by the preceding theorem.

## Receiving above degree seven

Let \(m\ge1\) count the incoming units at \(y\). All come from rule 1.
For \(q=1\) we have \(T\le0\) and \(m=1\). In general
\[
                U+m\le12-d-q+m\le12-d.
\]
Only \(d=8,9\) with \(q\ge2\) need the bound \(U+m\le2\).

On the cyclic link of \(y\) use the letters \(5,6,Y,X\), where
\(X\) is a sending seven and \(Y\) is any other high vertex. Every
\(X\) lies between two fives. Let \(e\) count the fives between
two high letters with at least one of them \(X\). Then \(e\le\ell\)
by the low neighbour on the sender's side. A violation requires
\[
               r-c\ \ge\ 3-m+2(d-6)-k+e.                         \tag{2}
\]
As in the [odd run argument](KEMPE_SINGLE.md#keeping-the-negative-charge-of-shared-fives),
remove a match from each odd run of at least three fives whose two
ends are matched. This costs at most \(c\) matches. Keep as many
of the remaining matches as the positive part of the right side
of (2). The checker generates all choices from distinct sixes to
distinct adjacent fives having no high letter beside them. It
rejects two marks bounding an odd string entirely of fives.
This covers every possible violation. The two degrees yield 16
and 7 marked cases respectively, or 15 and 6 words on forgetting
the marks. None has consecutive high letters.

Delete \(y\) and its low neighbours, giving a rim of length \(d+j+q\).
For a selected \(X=x\), the two positions next to \(x\) on that
rim are fives by rule 1. Delete the consecutive block of these three
vertices. The two end vertices previously met one deleted vertex
each, and \(x\) met three. Thus the new outer paths have lengths
\(2,1,2\) respectively. Use the first \(X\) in the least dihedral
word with \(5<6<Y<X\), except in \((55X)^3\) where we take the first
two. In that case the blocks are separated by retained rim positions.

The old contacts used here are forced. An end vertex is the outer
tip on an edge from \(x\) to a five on the link of \(y\). It sees
only those two link vertices by the second ring argument. The only
outer neighbours of \(x\) among the old rim positions are the two
end vertices. Indeed any other such contact at a low link vertex
would either make an extra triangle at a link edge or an induced
quadrilateral through \(y\). Extra edges between outer tips are
excluded by the [tip argument](KEMPE_FRINGE.md#one-high-neighbour),
using the induced links and the short separator reductions. Thus
there are no unrecorded edges between the deleted blocks. All 21
words rank completely.

This proves the bound for receiving vertices. All other vertices
satisfy it by the earlier bounds on \(T\) and the two outgoing
rules. The sum is unchanged from \(U\). Finally
\(2|B|+|F|\le\sum_H q=2|E(H)|\), proving the theorem. \(\square\)

## Replay and remaining charge

Run with CPython 3.12.3 and g++ 13.3.0 from the repository root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_flow.py
~~~

The [checker](replay/check_kempe_flow.py) builds the disks from the
degree and matching conditions. It reuses the [ranking kernel](replay/check_kempe_rings.cpp)
before its main routine, with the [fringe driver](replay/check_kempe_fringe.py).
The separate contraction test uses normalized words, interval
subsets and the [single-error enumeration](replay/check_kempe_charge.py).
No stored configuration data are read.

| Family | Complete rankings | Maximum rim | Maximum rounds |
|---|---:|---:|---:|
| Rule 1 eligibility | 13 | 12 | 6 |
| Rule 2 eligibility | 7 | 13 | 10 |
| Seven receiving by rule 1, apart from the contraction test | 2 | 13 | 8 |
| Seven receiving by rule 2 | 21 | 14 | 9 |
| Eight receiving by rule 1 | 15 | 13 | 12 |
| Nine receiving by rule 1 | 6 | 14 | 7 |

These are internal finite checks. The sum bound still allows a
long cycle of sevens in \(H\). Even in that setting the argument
has only moved one of the three units from an extremal seven.
A remaining question is whether the contraction weights shared
by both ends of successive high edges force enough negative
charge to offset the rest.

A [spacing argument](KEMPE_CHAIN.md) keeps additional negative
half units before the transfers. It separates positive sevens of
degree at most two in the high subgraph.

The [mixed-degree calculation](KEMPE_MIXED.md) extends rule 2
to every positive leaf. It removes the term for mixed edges
from the upper bound on the total charge.
