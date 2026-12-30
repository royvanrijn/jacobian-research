# Where the positive charge can remain

A single extra boundary vertex lets a switch calculation for a six
apply also to a five. This makes it possible to test whole families of
links at once. The [matching theorem](KEMPE_SINGLE.md) tells us which
families to test, and when it is safe to expose two more neighbours
at a matched five.

The consequence is a reduction to edges between high vertices.
In particular, independent high vertices are impossible. If the high
vertices induce a matching together with isolated vertices, there have
to be at least 24 edges joining a seven to a vertex of higher degree.

## Charge on the high subgraph

Work in a least counterexample completed to a simple sphere
triangulation. Use the [initial charge](KEMPE_CHARGE.md#the-charge-and-the-comparison)
and let \(H\) be the subgraph induced by the vertices of degree at
least seven. At \(h\) of degree \(d\) let \(k,j,q\) count neighbours of
degree five, six and at least seven. In particular \(q=d_H(h)\) for
\(h\in H\). A five is private if it has exactly one high neighbour.

On \(H\) write \(r\) for the number of private neighbours and \(c\)
for the number of interior fives on the link with high tips opposite
\(h\) on both sides, as in the
[negative charge refinement](KEMPE_SINGLE.md#keeping-the-negative-charge-of-shared-fives).
Put
\[
  T(h)=k+r-2(d-6)-c=12-d-q-(j-r)-c.
\]
Let \(L\) consist of the sevens of degree one in \(H\), excluding
endpoints of components consisting of two adjacent sevens.

**Theorem (Isolated vertices and leaves).**
A vertex of degree six, seven or eight seeing a five has a high
neighbour. On \(H\) we have \(24\le\sum_h T(h)\). Each isolated
vertex has \(T\le0\), as does each endpoint of a component consisting
of two sevens. Every other leaf has \(T\le0\) unless it is a seven,
in which case \(T\le1\). Consequently
\[
  24\ \le\ |L|+\sum_{h\in H,\ q\ge2}(12-d-q).                   \tag{1}
\]
Only the following pairs can contribute positively.

| Degree in the triangulation | Degree in \(H\) | Upper bound on \(T\), respectively |
|---:|:---|:---|
| 7 | 1, 2, 3, 4 | 1, 3, 2, 1 |
| 8 | 2, 3 | 2, 1 |
| 9 | 2 | 1 |

In particular at least eight high vertices have positive \(T\).

**Proof.**
We use the [interval lemma and ring game](KEMPE_RINGS.md#the-boundary-operation)
on the face left by deleting vertices. A complete ranking means that
any exterior colouring can be switched until the deleted part fills.
An exterior colouring exists by minimality. The calculation uses at
most two intervals at a time and considers every noncrossing matching
in the chosen binary direction.

### Lengthening an exterior path

Suppose a deleted vertex touches a path of the exposed walk. On
one edge \(ab\) of this path draw a triangle in the empty face with
a fresh vertex \(z\), retaining \(ab\). Use \(a,z,b\) instead of \(a,b\)
in the path of required contacts with the deleted vertex. Any exterior
colouring extends to \(z\), which has only two neighbours in this
augmented exterior. A filling after switches meets every original
constraint, since the deleted vertex still avoids both \(a\) and \(b\).
Restricting to the original exterior preserves properness. This
operation is available independently on several edge occurrences.
It also works if a vertex occurs more than once in the walk, by
using the face side at the indicated occurrence.

In particular a prescribed six on a link can cover an actual five
when its path of one edge can be lengthened to two. The argument
requires that this edge is still on the exterior after **all**
deletions. We never lengthen a path of zero edges.

### No high neighbour

First take \(q=0\). Delete the centre and its whole link. The
[second ring argument](KEMPE_CHARGE.md#a-uniform-boundary-computation)
gives a simple rim of length \(d+j\), made of consecutive paths
of one or two edges according to the low degrees. For \(6\le d\le8\)
the test with one five and \(d-1\) sixes gives a complete ranking.
By lengthening paths this excludes every such link with even one
five.

In particular an isolated seven has no five-neighbour. Thus none
of the transfers out of isolated sevens in the
[earlier reduction](KEMPE_PRIVATE.md#removing-isolated-sevens-from-a-charge-bound)
can occur. The matched fives of the matching theorem are precisely
the private ones. Including the isolated sevens now gives
\(24\le\sum_h T(h)\) directly. Indeed move one unit from each
private five to its high neighbour. Of the discarded nonpositive
charges at the other fives, each unit counted in \(c\) comes from
a distinct five of charge \(-1\). Also \(r\le j\) everywhere in \(H\),
trivially at an isolated seven.

For an isolated vertex with positive \(T\) this leaves
\(9\le d\le11\). We have \(k>d-6\) since \(r\le k\), so \(j\le5\).
Write \(a\) for the number of fives next to at least one six on
the link, \(b\) for the number of sixes next to at least one five,
and \(t\) for the number of runs of exactly three fives. The matching
uses distinct sixes, and a run of three supplies at most one end.
Thus a necessary condition is
\[
                d+j-11\le r\le\min(a-t,b).                       \tag{2}
\]
The checker generates all cyclic binary words satisfying these
bounds up to reflection and rotation. It covers them by patterns
with \(2d-16\) fives and all remaining positions sixes, using the
lengthening argument. Every selected pattern has a complete ranking.

### One high neighbour

For a leaf \(q=1\), put its high neighbour last and write \(s\) for
the linear word of the other \(d-1\) degrees. It suffices to exclude
\(T\ge b_d\) for \(7\le d\le10\), with \(b_7=2\) and \(b_d=1\) for
the other three degrees. Indeed \(T\le11-d\) already. We need
\(k>d-6\), hence \(j\le4\). By the
[positive initial charge theorem](KEMPE_CHARGE.md#the-charge-and-the-comparison),
\(k\le2(d-6)\), with just the possible exception of three consecutive
fives at a seven.

Use the matching of private fives to sixes. An odd run of length
at least three with both ends matched costs a unit of \(c\), by
the odd run argument in the negative charge refinement. Delete
one match from each such run. From the remaining matches keep
exactly
\[
                 \max(0,j+d-11+b_d)                              \tag{3}
\]
since \(T=11-d-j+r-c\ge b_d\). The selected fives cannot be at the
ends of \(s\), where they would see the high neighbour. They also
cannot be internal to a run. Thus no two selected positions bound
an odd string consisting entirely of fives.

The checker generates the words up to reversal and chooses the
number (3) of sixes. For each, choose a distinct adjacent five,
applying the restrictions just proved. Keep the set of selected
fives, called marks. We test by deleting the centre and all the
low neighbours, retaining the high neighbour on the rim. The
paths of the low neighbours and the two edges to the high neighbour
give length \(d+1+j\). A test may additionally delete the two
outer tips of a marked five, at up to two marks. Both tips have
degree five or six by privacy.

Here are the geometric details of that last operation. Each tip
has exactly its two incident link vertices as neighbours in the
original closed star, by the second ring argument. Two tips
nonconsecutive on the rim cannot be adjacent. If they share a
link neighbour, use its induced link. Otherwise, joining tips with
adjacent link contacts would produce an induced quadrilateral.
With nonadjacent contacts the path through the centre would make
an induced pentagon with the proposed edge. By the
[short separator reductions](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
one side would have an apex adjacent to all five corners. It must
be a link neighbour of the centre adjacent to both tips, contrary
to the disjoint contacts. This rules out any extra edge between
the removed tips.

At one mark the two tips are consecutive. With two marks separated
by a six somewhere between them, the two pairs are separated by
at least one retained rim position. At adjacent marks the pairs
overlap in one tip, giving a block of three. Following the outside
links replaces a block by paths from the preceding rim vertex to
the following one. A removed tip of degree \(D\) with \(l\) neighbours
in the block contributes \(D-2-l-1\) edges, since it has two earlier
deleted neighbours. Consecutive paths meet at the outside common
tip. The end paths thus have one or two edges and can both be
lengthened to two. The middle path in a block of three has zero
or one edge. We require successful tests for **both** lengths.
With zero edges the two junctions are a single vertex. Any further
coincidences on the new face are allowed by the interval lemma,
using separate positions for all occurrences.

To apply a test to several words, allow lowering sixes to fives
only away from the chosen marks and their immediate neighbours.
This ensures that every original path being lengthened retains
both ends even after the tips are deleted. The tests cover all
choices from (3).

### A component consisting of two sevens

Let \(x,y\) be its vertices. The union of their closed stars has
an outer ten-cycle consisting of two common tips and four other
vertices on each side. All ten are low. The links are induced,
and there are exactly two common neighbours by faciality of
triangles. An edge between noncommon vertices of opposite sides
would give an induced quadrilateral through \(xy\). Thus there
are no extra edges among the deleted vertices when we delete the
whole union.

A noncommon vertex of degree \(D\) contributes a path of \(D-4\)
edges as before. A common tip contributes \(D-5\) since it sees
both centres. Keep the actual degrees of the common tips. Suppose
some centre has at least two five-neighbours. On its side, including
both tips, select two fives, including **all** tips of degree five.
Lengthen every remaining noncommon path of one edge to two. The
rim has length \(2\cdot10-2-2=16\), counting the two common tips
and the two selected fives as separate deductions even when they
overlap. The six positions on the chosen side give nine pairs up
to reversal. All nine tests rank completely. Thus each centre has
\(k\le1\), giving \(T\le2k-2\le0\).

This proves the local bounds. Discarding nonpositive terms at
isolated vertices and leaves gives (1). The table follows from
\(T\le12-d-q\) on the other vertices, so at least eight positive
terms are needed. \(\square\)

## Replay and remaining charge

Run with CPython 3.12.3 and g++ 13.3.0 from the repository root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_fringe.py
~~~

The [checker](replay/check_kempe_fringe.py) generates the tests
directly from degrees and matches. It uses only the solver before
the main routine of the [ring checker](replay/check_kempe_rings.cpp).
No configuration data or unavoidability theorem is used. It chooses
an available test covering the largest number of outstanding cases,
breaking ties in favour of fewer additional deletions and then
lexicographically. An unsuccessful test removes nothing. Only
complete rankings can remove cases, and the checker must cover
every case.

| \(d\) | \(q\) | Cases before covering | Disks tried | Certifying disks | Maximum rounds on these disks |
|---:|---:|---:|---:|---:|---:|
| 6 | 0 | 12 | 1 | 1 | 8 |
| 7 | 0 | 17 | 1 | 1 | 12 |
| 8 | 0 | 29 | 1 | 1 | 20 |
| 9 | 0 | 30 | 1 | 1 | 26 |
| 10 | 0 | 35 | 3 | 3 | 19 |
| 11 | 0 | 34 | 6 | 6 | 12 |
| 7 | 1 | 7 | 18 | 9 | 10 |
| 8 | 1 | 65 | 70 | 37 | 12 |
| 9 | 1 | 123 | 61 | 28 | 13 |
| 10 | 1 | 87 | 37 | 17 | 15 |

The last four rows count a word together with its set of marks.
The additional nine double wheels take at most ten rounds.
These are finite internal checks. To finish by this route it
would suffice to offset the positive terms in (1) against deficits
at other high vertices, possibly using the same contraction weight
on both sides of each high edge. In particular, (1) still permits
components having many sevens of degree two in \(H\).

The [transfers along high edges](KEMPE_FLOW.md) lower the maximum
contribution to two and remove positive leaves on edges between
sevens from the resulting bound.
