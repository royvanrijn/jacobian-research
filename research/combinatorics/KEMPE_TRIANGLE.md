# Charge on triangles of high vertices

The [component argument for paths and branches](KEMPE_BRIDGE.md)
removes components consisting of sevens with no high triangles.
Here we treat the opposite extreme. At a seven whose high edges
all lie on high triangles, the high neighbours occur in at most
two blocks. One block allows an assignment to the two edges at
its ends. Two blocks require a calculation on the three corners
of a triangle together.

## The reduced sum

Work in a least counterexample completed to a simple sphere
triangulation. Let \(H\) be induced by the vertices of degree at
least seven, called high vertices. Use \(d\) for full degree and
\(q\) for degree in \(H\). Call an edge of \(H\) triangular if it
belongs to a triangle of \(H\). All triangles are facial by the
[short separator reductions](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex).
Thus the two opposite vertices at an edge, called its tips,
include zero, one or two high vertices according as the edge
belongs to zero, one or two high triangles. Call an edge belonging
to exactly one high triangle a boundary edge.

Partition the sevens as follows.
* \(A\) consists of the sevens with \(q\le2\).
* \(J\) consists of the sevens with three independent high
  neighbours and no other high neighbour.
* \(C,D\) consist of the sevens with \(q\ge3\) whose incident
  high edges are all triangular. Put those with one block of high
  positions on the link in \(C\), including the all-high link.
  Put those with two blocks in \(D\).
* \(T\) consists of the sevens incident with both a triangular
  and a nontriangular high edge.

Indeed a triangular edge corresponds to a high position next to
another high position. Three high blocks of length at least two
would need at least nine positions. If there are no adjacent high
positions, there are at most three high neighbours. Also a vertex
meeting both kinds of edge necessarily has \(q\ge3\).

At \(y\in J\) the low gaps have lengths \(1,1,2\). Call the two
high neighbours bounding the two-position gap the sides of \(y\).
Write \(o(y)\) for the number of these sides outside \(A,J\), as
in the [branch bound](KEMPE_FORK.md#the-reduced-sum).
Let \(K\) be the union of components of \(H\) containing a vertex
of \(T\) or a vertex of full degree at least eight.

**Theorem (Removing sevens with only triangular high edges).**
With \(M(y)=\min\{5,12-d(y)+q(y),12-2q(y)\}\),
\[
 24 \le
 \sum_{y\in J\cap K}(1+o(y)/2)
 +\sum_{y\in T}\big(3-2{\bf1}_{q(y)=5}\big)
 +\sum_{d(y)\ge8,\ q(y)\ge2}M(y).
\]
In particular, if all high vertices are sevens then \(T\) is
nonempty. In components meeting \(T\) there must be at least
eight sevens with three or more high neighbours incident with
a nontriangular high edge.

**Proof.**
We first give the charge calculation on components containing
high triangles or higher degrees. We will explain how to combine
it with the other components before the finite verifications.

## Paying at fives

Use the [initial identity](KEMPE_PATHS.md#reduction-to-higher-degrees-and-branching-vertices)
with \(k\) counting five-neighbours and \(r\) private five-neighbours,
those having just one high neighbour. For \(a(f)\) the number of
high neighbours of a five \(f\), it gives
\[
 W=k+r-2(d-6),\qquad
 \sum_H W=24+\sum_{f:\ d(f)=5}\max(0,a(f)-2).
\]
At a five-tip of a high edge \(xy\), read its link as
\(x,y,i,j,k'\). Count it in \(\beta(xy)\) if \(i,k'\) are low
and \(j\) high, and in \(g(xy)\) if \(i,k'\) are high.

In the [debit at each five](KEMPE_FORK.md#paying-at-a-five)
use \(E=A\cup C\cup D\) in place of \(A\), keeping \(J\) and
writing \(O'=T\cup\{y:d(y)\ge8\}\) for the rest. The debit
check there concerns only the labels around the five. At a high
vertex debit \(\lambda\) for each five between high positions on
its link. Use a full unit if \(a(f)<5\). For \(a(f)=5\) use
one at \(E\), zero at \(O'\), and at \(J\) use one if either
neighbour on the five-cycle is in \(E\), half otherwise.
Put \(B=W-\lambda\).

Also subtract \(\beta\) on high edges and add back \(g/2\) on
\(EE,EJ\) edges. The branch proof subtracted \(\beta\) only
on \(EE,EJ,JJ\), but any other occurrence is available as well.
Such a five has exactly three high neighbours with just one
adjacent pair, so pays for no middle position and no other edge.
This joint debit stays within the sum after 24.

No vertex of \(J\) touches \(C,D\), since each edge incident with
\(J\) is nontriangular. The debits and the
[signed assignments](KEMPE_PATHS.md#the-division-at-a-seven)
\(p\) from \(A\) are therefore unchanged at \(J\). As in the
[path sum](KEMPE_PATHS.md#paying-once-at-each-five), discard the
negative terms of isolated sevens.

## From edges to corners

At a member of \(C\) with a nonempty low gap assign \(p=B/2\)
to each of its two boundary edges and zero to the others.
An all-high link has \(B=-2\), which we may discard. At a member
of \(A\) incident with a boundary edge the two high neighbours
are consecutive. Its original division is also \(B/2\) at each
edge since the exceptions require an edge with two five-tips.

We use two facts from the [boundary edge verification](#boundary-edge-verification).
At an end in \(A,C\) a boundary edge receives at most half a unit.
For a positive assignment any five-tip has a five immediately
beyond it on the sender's link. On a boundary edge with both ends
in \(A,C\),
\[
               p(x,y)+p(y,x)+g(xy)/2\le\beta(xy).                \tag{1}
\]
On a nontriangular edge within \(E\) both ends are in \(A\), so
the [path inequality](KEMPE_PATHS.md#the-division-at-a-seven)
already gives (1). Edges with two high tips cost nothing.

At a member of \(D\) put \(B\) on the incident high triangles.
Each triangle uses two consecutive high positions in the link.
* With four high neighbours the blocks have lengths two and two
  and the low gaps have lengths two and one. Put \(-j/2\) on
  each of the two triangles, where \(j\) counts the sixes in
  the two-position gap.
* With five high neighbours the blocks have lengths three and two
  and the low gaps are both singletons. Put \(-1/2\) on the
  triangle of each boundary edge, counting each boundary edge
  separately.

These are all possibilities. Every low position has another high
neighbour, and a singleton contributes zero after \(\lambda\).
Thus the amounts sum to \(B=-j\) and \(B=-2\), respectively.

On each high triangle internal to \(E\) with a vertex in \(D\),
group the three corner amounts. At \(A,C\) the corner amount
is the sum of the assignments to the triangle's boundary edges
at that vertex. At \(D\) use the amounts just specified. Include
\(g/2-\beta\) on the triangle's boundary edges. The
[triangle verification](#triangles-with-a-two-block-vertex)
proves that this sum is nonpositive. Each boundary edge has
a unique high triangle. On edges within \(A,C\) outside these
groups simply use (1).

Suppose now that a high triangle touching \(D\) also meets
\(O'\). Count assignments from \(A,C\) directly to \(O'\)
at their recipients as usual. Group the amounts of \(D\) and
the contributions on any boundary edge within \(E\). There is
at most one such edge. At most half a unit can remain. Indeed
on an edge from \(A,C\) to \(D\) a positive assignment is at
most half and excludes \(g\), since any five-tip then sees a
five on the sender's side. With a nonpositive assignment, or
between two vertices of \(D\), we have \(g/2\le1/2\).
Hence a positive balance requires two members of \(E\), exactly
one member of \(O'\), and a vertex \(z\in D\) with zero corner
amount. This means \(q(z)=4\) and a two-position gap of fives.
Send the balance to \(O'\) on the edge from \(z\). It is a
boundary edge since both high blocks at \(z\) have length two.
No such edge is used twice.

The edge carrying this balance has a five-tip with another five
immediately beyond it on the \(z\) side. If the internal edge
uses the singleton of \(z\), this follows at once. If it uses
the pair, there is no \(g\), and positivity requires a positive
assignment from \(A,C\). The five-tip then has a five beyond it
on both sides. The \(55\) against \(55\) test below gives
\(\beta=1\), contradicting positivity.

At \(J\) we may now use the [branch estimate](KEMPE_FORK.md#two-side-edges-and-the-middle-edge)
with the original \(o(y)\). At \(O'\) each new receipt is at
most half a unit on a boundary edge, the allowance in (3) of
the path proof for one low tip. All receipts above one are still
original assignments from \(A\) with four specified fives.
Thus the [upper bound \(M\)](KEMPE_PATHS.md#how-much-can-reach-a-vertex-in-d),
including the cases at eight and nine, applies. A higher leaf
cannot meet \(C,D\), so the [removal of isolated vertices and leaves](KEMPE_ARRIVAL.md#absorption-at-a-leaf)
still applies too.

## The remaining sevens

At a member of \(T\) there is one block of at least two high
positions and at least one isolated high position. Two such
blocks plus an isolated high would need at least eight positions
including the separating lows. The two boundary edges together
receive at most one. Each isolated high can assign at most two.

For this count first debit a full unit at each singleton five.
At \(T\) we must restore a unit for each such five surrounded by
high vertices. Call it exceptional. Its two flanking edges each
save at least half a unit from the allowances just given. Indeed
on a boundary edge any positive assignment or relayed amount
would give the tip a low neighbour. On an edge to an isolated high
any assignment above one would do the same, saving a unit even
if both tips are exceptional.

Here are all possibilities with \(q\ge4\). The base is the upper
bound on \(W\) after full singleton debits. Every low position has
another high neighbour. In the first row the pair contributes at
most two to \(k\). In the other rows all low positions are
singletons.

| \(q\) | High block lengths | Low gap lengths | Base | Boundary allowance | Isolated highs' allowance | Total |
|---|---|---|---:|---:|---:|---:|
| 4 | 3, 1 | 1, 2 | 0 | 1 | 2 | 3 |
| 4 | 2, 1, 1 | 1, 1, 1 | \(-2\) | 1 | 4 | 3 |
| 5 | 4, 1 | 1, 1 | \(-2\) | 1 | 2 | 1 |

For \(q=3\) the high block lengths are two and one. With low
gaps of lengths two and two there is no private five. If the
isolated high sends more than one, both positions at distance two
from it are nonfives by [(1) of the receiving argument](KEMPE_FLOW.md#receiving-at-a-seven).
Thus the base is at most zero. If it sends at most one, the bound
of three is immediate unless the base is two. Then both pairs
are fives. Each positive assignment on a boundary edge, including
a relayed amount, has a five beyond the tip on the sending side.
It is paid by \(\beta\) on that edge by the \(55\) against \(55\)
test.

With low gaps of lengths one and three, the triple contributes
at most three to \(k+r\). Only the middle can be private and then
at least one of its neighbours on the link is a six by the
[matching theorem](KEMPE_SINGLE.md#charge-bound). With a full
singleton debit the base is at most one. If the isolated high
sends at most one, the bound of three follows directly unless
the singleton is exceptional. In that case the boundary edge
at the singleton saves half as above, and the isolated high
sends at most half. Indeed only a member of \(A\) can send there.
The exceptional five has high positions beyond it on both links,
so the [marked side bound](KEMPE_FORK.md#verifying-the-local-statements)
\(p+g/2\le1\) gives the saving. This bound uses only the sending
side and the specified high flank at the receiver. If the
isolated high sends more than one, the singleton cannot be
exceptional. The first two positions beyond the triple's tip
are both sixes by the same receiving argument. This leaves base
at most \(-1\), as needed.

## Combining the components

A component outside \(K\) consists of sevens. If it contains a
high triangle then all its edges are triangular. Otherwise a path
from a triangular to a nontriangular edge gives a vertex incident
with both, hence a member of \(T\). The calculation above leaves
no terms in such a wholly triangular component. It has no members
of \(J,T\) and no higher vertices.

For the other components outside \(K\) apply the
[triangle-free component calculation](KEMPE_BRIDGE.md#combining-different-components).
It gives a nonpositive contribution. To see the compatibility
with the enlarged class \(E\), the only budgets shared between
components occur at fives. A five with fewer than five high
neighbours still pays for all middle positions and all \(\beta\)
debits together, even before reservations. A five with all
neighbours high has its entire link in one component. Thus the
full debits and cycle correction of the triangle-free calculation
can be used there and the \(E,J,O'\) rule elsewhere. All high
neighbours of a high vertex belong to its own component.
Contraction and colouring tests refer throughout to the original
least counterexample. The constant 24 enters only once.

This gives the displayed sum subject to the two finite verifications.
If all high vertices are sevens and \(T\) is empty, the sum is
empty. Otherwise with all highs seven its terms come only from
\(J\cap K\) and \(T\), each at most three. This proves both
stated consequences.

## Boundary edge verification

The [edge checker](replay/check_kempe_triangle.py) uses the
[single-star tests](KEMPE_PATHS.md#local-verification) with
consecutive high positions. These apply also with more retained
high neighbours. A private five has two low neighbours on the
link. Its two outside tips have the same contacts by the
[second ring argument](KEMPE_CHARGE.md#a-uniform-boundary-computation).
For two adjacent private marks check both middle lengths as
in the path proof.

On a one-block link read the low word starting at the low tip
of a boundary edge. Use \(4\) for a private five, \(5\) for an
unmarked five and \(6\) for a six. A private mark must be
internal and next to a six by matching. The length \(m\) of
the low gap is between one and five. At \(m=1\) the full
singleton debit gives \(B=-2\). At \(2\le m\le5\) put
\(c=\#5+2\#4\), so \(B=c-2\).

Generate these words and their reversals. The single-star tests
exclude \(c>3\). For \(c=3\), if the first letter is a five the
word starts \(555\) or \(546\). If the first letter is a six the
word contains a consecutive pair of fives after forgetting marks.
This proves the half-unit upper bound and the stated property
of a five-tip.

For (1), \(g>0\) requires a singleton at each end, each paying
minus one. Otherwise, since the amounts are half-integral, it
suffices to test a positive assignment against a nonnegative one.
If both gaps have length five use the path proof directly.

Use the [two-star disk](KEMPE_MIXED.md#tests-at-one-edge) and
the [full interval test](KEMPE_MIXED.md#checking-full-interval-support).
A complete ranking excludes the disk. Otherwise, for each edge
at either centre, some surviving state must admit a filling with
just this error by [contraction](KEMPE_CHAIN.md#testing-the-exterior).
A missing witness excludes the disk as well.

Orient both six-letter sides from the low tip to the high tip.
Retain every position after the last needed letter. Record
unneeded earlier low letters as sixes by
[lengthening positive paths](KEMPE_FRINGE.md#lengthening-an-exterior-path),
preserving both endpoints. Keep both common tips exact.
* At a five-tip keep the first pair of fives on the positive
  side. The other end must have another five. Keep one at
  position \(j=1,2,3,4\), numbering from zero. At \(j=2\) keep
  the full prefix \(555\) or \(546\) on the positive side.
  Keep position one exact on **both** sides, since deleting the
  outside neighbour of the common five can leave a zero-edge
  path at a flanking five.
* At a six-tip keep a pair on the positive side. On the other
  side keep two fives, or one private five and its two adjacent
  sixes.

Skip masks needing position four low on both arms. The checker
verifies coverage of every ordered pair requiring the test.
In a marked mask both neighbours of the mark keep their actual
degrees. If such a disk survives, delete the two outside tips
of the mark as in the [marked edge test](KEMPE_CHAIN.md#testing-the-exterior).
Their only contacts on the cycle are the mark and the flanking
low vertices, with the extra contact across a common five
accounted for by keeping position one exact on both sides.
With two earlier contacts use an outside path of two edges, and
with three contacts try both zero and one edge. The tests exclude
all these marked cases.

Every other surviving mask has a five-tip flanked by lows.
Test its remaining outside neighbour as low, with path length
two. Exclusion forces it high, so \(\beta=1\), enough for both
shares together. In particular this implication holds when the
two prefixes are \(55\) and \(55\), or \(55\) and \(5665\), on
a boundary edge of two sevens, irrespective of the degrees at
the retained positions. This proves (1).

## Triangles with a two-block vertex

Around the three centres write a five-letter word for each corner,
starting and ending at the two tips beyond the central triangle.
The words overlap at the tips. The three centres are sevens,
so this gives a cycle of length twelve. Its positions are distinct
and the cycle is induced. Indeed a coincidence would be a third
common neighbour for an adjacent pair of centres, or a common
neighbour of all three giving a separating triangle. An extra
edge joining positions seen by one centre contradicts its induced
link. With disjoint sets of centre contacts the edge would form an
induced quadrilateral through two adjacent centres.

The [triangle checker](replay/check_kempe_sectors.py) generates
corners in \(A,C\) from the low words in the boundary edge test,
now also allowing \(c<2\). The corner amount is \(B\) at \(A\)
and \(B/2\) at \(C\) with one low tip. A corner with two high
tips can be masked as five retained positions and contributes
zero. The corners in \(D\), up to reversal and with \(Y\) high
and the other letters low, have forms
\[
  uvYYf,\qquad uYYYv,\qquad uYYvY
\]
with respective amounts \(-\#6(uv)/2,-1,-1/2\). Generate all
ordered triples with a member of \(D\) first, matching the
two letters at each overlap. Include the \(g/2\) terms. Subtract
\(\beta\) when forced by (1) with positive sum of shares, or
by either of the two prefix tests. Apply (1) also to discard
a positive sum of shares at a six-tip. Test every still
positive triple.

For a positive \(C\) corner keep its first consecutive pair of
fives from the low tip, recording earlier low positions as sixes
and retaining all later positions. Forget other marks and identify
rotations by four positions and reflections preserving the common
tips as a set. Delete all three centres and the cycle positions
recorded as low.
Use the same interval and contraction tests as before, allowing
repetitions on the exposed walk. Include the three centre edges
and the five contacts of each centre. Every deleted letter of
degree \(d\) gives \(d-4\) edges, or \(d-5\) if common. Test
errors at the first two centres. All exclusions need only
those edges.

The three surviving masks, with an asterisk for retention, have
the form
\[
                     56**\,b\,***5,\qquad
                  b\in\{55**,655*,6655\}.
\]
Return to every underlying ordered triple, orienting its \(D\)
corner first as \(56YYf\). The checker verifies this form and that
the other two corners are positive members of \(C\). In the last
corner read backwards from position zero the positive prefix is
\(555\) or \(546\). Thus use \(**55\) or \(**64\) as the last four
letters. For \(555\) the disk ranks. For \(546\) the private mark
at position 11 has two low outside neighbours. The one beside
position zero meets positions \(11,0,1\), the other meets
\(10,11\). We justify these contacts before deleting them.

Write \(X,Y,Z\) for the centres spanning positions \(0,\ldots,4\),
\(4,\ldots,8\), \(8,\ldots,11,0\), respectively. The
[second rings](KEMPE_CHARGE.md#a-uniform-boundary-computation)
at \(X,Z\) give the first outside neighbour exactly the stated
contacts on their links. Adjacency to \(Y\) would make an induced
quadrilateral through \(0,X,Y\). An edge to an exclusive position
of \(Y\) would make an induced pentagon through that position and
\(0,X,Y\). By the [short separator reductions](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
its compulsory apex would have to be one of \(Z,4\). Neither is
adjacent to both the outside neighbour and position zero.

For the second outside neighbour, the second ring at \(Z\)
gives the two contacts \(10,11\). Adjacency to either \(X\) or
\(Y\) would give an induced quadrilateral through \(11,Z\)
and that centre. An edge to a position on that centre's link
outside the link of \(Z\) gives the analogous induced pentagon.
Its apex would be a common neighbour of that centre and \(Z\)
adjacent to the outside neighbour. The other centre is excluded
already and the other common tip, 0 or 8, is excluded by the
second ring at \(Z\).

The two outside neighbours are consecutive. With \(l\) earlier
deleted contacts the path at degree \(d\) has \(d-l-2\) edges.
For the first neighbour \(l=3\), so use both zero and one edge.
For the second \(l=2\), so lengthen to two edges where needed.
The positions 1 and 10 have their actual degree six, and the
earlier contacts are unchanged by any lengthening on the
other corner. All six disks rank. This proves the claimed
triangle bound and finishes the argument. \(\square\)

## Replay and remaining charge

Run from the repository root with CPython 3.12.3 and g++ 13.3.0.

~~~sh
OMP_NUM_THREADS=3 python3 -B research/combinatorics/replay/check_kempe_sectors.py
~~~

This runs the [edge checker](replay/check_kempe_triangle.py)
first. It uses the [path tests](replay/check_kempe_paths.py) at
a single centre, then the [all-subset solver](replay/check_kempe_subsets.cpp)
at two and three centres. Each missing error is checked to be
on an edge at a tested centre. The checker also enumerates the
five possible forms of the link at a member of \(T\).

| Test | Complete ranking | Missing required error | Inconclusive |
|---|---:|---:|---:|
| One centre | 11 | 12 | 11 |
| Added tips at one centre | 13 | 0 | 4 |
| Boundary edge | 10 | 7 | 8 |
| Private five at a boundary edge | 7 | 0 | 0 |
| Outside neighbour at a boundary edge | 0 | 2 | 0 |
| Three corners | 25 | 10 | 3 |
| Refined corners | 9 | 0 | 0 |

An inconclusive test removes nothing. The boundary edge generator
covers 308 ordered pairs by 28 masks, testing 25 degree disks after
symmetry. The triangle generator checks 18,474 ordered triples
from 129 corner types. The 298 still positive triples require
38 disk tests and the nine refinements. The maximum walk lengths
at two and three centres are fifteen and sixteen respectively.

These internal checks leave contributions at sevens in \(T\),
at independent branches in their components or components with
higher vertices, and at higher vertices with at least two high
neighbours. In particular the bound still permits a component
in which a triangle meets a path at one seven.
