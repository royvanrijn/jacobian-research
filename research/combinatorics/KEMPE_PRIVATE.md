# Degree-five vertices with a unique high neighbour

Use the [charge and edge weights](KEMPE_CHARGE.md) in a least
counterexample completed to a simple sphere triangulation. A high
vertex has degree at least seven. Write \(H\) for the graph they
induce. Call a five **private** if it has exactly one high neighbour,
and **shared** if it has at least two. Every five has one of these
types by the positive-charge theorem.

We use the charge theorem in two ways.
The first compares rank-four counts using a smaller planar graph.
The second removes the isolated vertices of degree seven from a
global bound by examining short arcs on two links. Combining the charge
bound with a further comparison restricts the positive contributions
to degrees at most thirteen. No step uses unavoidability of a
published list.

## A comparison at every private five

**Theorem (Strict comparison at a unique high neighbour).**
Let \(x\) have positive charge and exactly one high neighbour \(y\).
Let \(a,b\) be the two face tips of \(xy\). Then
\[
  \Delta(x,y)=S_{ya}+S_{yb}-S_{xa}-S_{xb}>0,
  \qquad S_e=\chi_{G/e}(4)/24 .
\]
In particular at a private five, at least one of the two edges
from \(y\) to \(a,b\) has strictly greater weight than \(xy\).

**Proof.**
The [high-centre calculation](KEMPE_CHARGE.md#why-the-comparison-is-strict)
covers high \(x\), and sixes have zero charge. Take a private five
with \(s=S_{xy}\). All five spokes have weight \(s>0\) by
[reconstruction](PAIRING_PLANAR.md#the-equality-case).

Delete \(x\) and its four low neighbours, retaining \(y\). Use
[the path construction](KEMPE_CHARGE.md#a-uniform-boundary-computation)
with the cyclic order as displayed below. Number the exterior rim
from zero, starting at the outer tip between \(y\) and the first
listed neighbour. The last position is \(y\), denoted by \(Y\)
in the table. The other four outer tips are the junctions or ends
of the paths. The positive-charge theorem gives just these orders
up to reflection. For a normalized rim word \(w\) let \(F(w)\)
count extensions on the exterior with this fixed naming.

| Link | Rim | Survivors | Rows | Variables | Rank | Dimension on \(F\) |
|---|---:|---:|---:|---:|---:|---:|
| \(5566Y\) | 8 | 116 | 348 | 272 | 262 | 1 |
| \(6556Y\) | 8 | 112 | 336 | 267 | 258 | 1 |
| \(5666Y\) | 9 | 459 | 1377 | 1223 | 1061 | 2 |
| \(6566Y\) | 9 | 484 | 1452 | 1346 | 1138 | 3 |
| \(6666Y\) | 10 | 1804 | 5412 | 5884 | 4308 | 18 |

These are the [orbit equations](KEMPE_ADJACENT.md#equations-within-one-exterior-class)
summed over all exterior classes. The [first checker](replay/check_kempe_private.py)
generates the stable supports. Every survivor uses at least three
colours. It then evaluates each edge weight by summing \(F(w)\)
times the number of fillings with just that edge improper. Testing
on the rational basis of the projection to \(F\) gives the following
identities in the first four cases, in order.
\[
 \Delta=s,\quad s,\quad
 s+12F(010102013),\quad s+24F(010120123).
\]

In the last case let \(T\) be the sum of \(F\) over words equal at
all five even positions. Exactly three such words survive,
\(0101010102,0101020203,0102020102\). The identity checked on the
18 basis vectors is
\[
\begin{aligned}
 \Delta/24={}&T+F(0102102012)+F(0102320103)\\
 &+F(0120121323)+F(0121021012)\\
 &+F(0120231323)-F(0120232013)\\
 &+F(0121030231)-F(0123212013).
\end{aligned}
\]
Both differences are nonnegative. For the first take binary
direction 3, for the second take direction 2. In each case both
surviving orbit supports at the subtracted word in that direction
also contain the positive word in the same direction. The checker
verifies the inclusions. In the actual exterior the contributions
from individual supports are nonnegative counts, so the two
comparisons follow even though the rational basis can have
negative entries.

Finally \(T>0\). The five even positions are the five outer tips
of the original link edges. They form an independent set. Two
cyclically successive tips share a link vertex but are nonconsecutive
in its link, by its degree of at least six. An edge between them
would give a nonfacial triangle. For tips two steps apart, the
two intervening link vertices give a path of length three between
them. The two possible chords across this path are absent by
the second-ring argument. Joining the tips would make an induced
quadrilateral, impossible by the separator reductions.

Draw a star in the empty disk of the exterior and contract its
five edges to identify the tips. There is no loop, and parallel
edges may be suppressed. The result is a smaller planar graph.
A colouring of it gives an exterior colouring counted in \(T\)
after renaming. This proves \(\Delta\ge24T>0\) and completes the
comparison. \(\square\)

## Removing isolated sevens from a charge bound

Put \(A=\{h\in H:d(h)=7,\ d_H(h)=0\}\) and \(B=V(H)\setminus A\).
As before \(k(h)\) counts the five-neighbours of \(h\).

**Theorem (Charge outside the isolated sevens).**
In a least triangulated counterexample,
\[
                 12\ \le\ \sum_{h\in B}\big(k(h)-d(h)+6\big).       \tag{1}
\]
In particular if \(H\) is independent, a vertex has degree at
least eight. More precisely some \(h\in B\) has **degree at most
fifteen** and at most five neighbours of degree at least six.

**Proof.**
The charge theorem gives \(k(h)\le2\) for \(h\in A\).
We first prove a local implication. Suppose such an \(h\) has
two five-neighbours, one a private five \(v\). Then

1. the other five \(a\) is adjacent to \(v\) and shared,
2. \(a\) has just one other high neighbour \(h'\),
3. if \(h'\in A\), then \(k(h')=1\).

Write the cyclic link of \(v\) as \(h,a,b,c,d\), using \(a\)
temporarily for the neighbour on the side of the shorter arc to
the second five. Delete \(v\) and its whole link. The outer ring
is simple by the second-ring argument. Write its positions as
\(t_0,t_1,\ldots\), beginning at the outer tip on \(dh\) and
going towards the outer tip \(t_3\) on \(ha\). In the link of \(h\)
the short arc from \(v\) therefore begins \(v,a,t_3,t_2\).

The following are boundary tests. Each removes a further interval
of the exposed rim before applying the
[interval game](KEMPE_RINGS.md#a-finite-game-on-a-ring).
The construction and the zero-survivor calculation are given below.

* If the second five is at distance two or three from \(v\) in
  the link of \(h\), then \(a,d\) are sixes. Allow both five and
  six at each of \(b,c\). At distance two remove \(t_3\) of degree
  five. At distance three remove \(t_2,t_3\) of degrees five and
  six. All eight tests have no survivor.
* At distance one, \(a\) is the second five. Now \(c,d\) are
  sixes because two fives on the link of a private five must be
  consecutive. We have \(t_3=u\) of degree six since \(h\) is
  isolated in \(H\) and already sees two fives. The link of \(a\)
  is \(h,v,b,t_4,u\). If \(a\) is private, then \(t_4\) is a six
  since only \(b\) could be another five consecutive to \(v\)
  away from \(h\). Remove \(t_3,t_4\) of degrees six and six.
  Neither choice of \(d(b)\) survives. Thus \(t_4=h'\) is high
  and is the only high neighbour of \(a\) other than \(h\).
* Suppose \(h'\in A\). Write \(z=t_5\), a neighbour of \(b,h'\).
  Remove \(t_3,t_4,t_5\) of degrees \(6,7,d(z)\). Here \(u,z\)
  are nonadjacent by faciality of triangles at \(h'\). Both \(b,z\)
  have degree five or six. None of the three choices involving a
  five survives.
* When \(b,z\) are sixes the link of \(h'\) is \(a,b,z,w,i,j,u\).
  If \(w\) or \(j\) is a five, remove it too. Otherwise if \(i\)
  is a five, remove \(w,i\) of degrees six and five. These last
  three tests have no survivor, so only \(a\) is a five at \(h'\).

This proves the local implication subject to the boundary checks.
To deduce (1), move the one remaining unit at every private five
to its high neighbour. Discard nonpositive charges at shared fives.
At a high vertex with \(p\) private neighbours the resulting
charge is \(k+p-2(d-6)\). In \(A\) it can be positive only when
\(k=2\) and \(p\ge1\). The implication gives \(p=1\) and a shared
five \(a\) through which to send the single positive unit to \(h'\).
If \(h'\in A\), its only five is shared, so its charge was \(-1\)
and it receives at most once. If \(h'\in B\), each incoming unit
uses a distinct shared neighbour since \(a\) has just two high
neighbours. Thus \(B\) receives at most \(k-p\) units at each
vertex. All of \(A\) now has nonpositive charge and the total
of at least 24 is at most \(\sum_B(2k-2(d-6))\). This gives (1).

To get the degree bound, retain the actual number \(r(h)\) of
fives contributing a second unit at \(h\in B\). These are the
private neighbours and the shared neighbours through which an
isolated seven just sent its positive unit. Write \(m=d-k\) for
the number of non-fives on the link. The preceding argument gives
\[
        24\le\sum_{h\in B}\big(12-d(h)-m(h)+r(h)\big).             \tag{2}
\]
Consider three consecutive fives on a link in \(B\). The middle
one cannot be private, since the two flanking fives are separated
by \(h\) in its own link. Consequently at least one of the two
outer tips on its edges to those fives is high. Both ends of that
edge are shared by \(h\) and this high tip. Neither can contribute
a second unit to \(h\). Indeed if the tip were the sending isolated
seven, it would already see two shared fives and could have no
private five. Also a shared five receiving such a transfer has
exactly two high neighbours.

Thus only endpoints of runs of fives can contribute a second
unit, and a run of length three contributes at most one. For an
all-five link there are no such contributions. Hence
\(r\le\min(d-m,2m)\). A positive summand in (2) requires
\(m\le5\) and \(d<12+m\), giving \(d\le16\). Equality at sixteen
would force \(m=5\) and \(r=10\). Eleven fives in at most five
runs with ten contributing endpoints would require four runs of
length two and one of length three. The latter cannot supply both
endpoints. This proves the claimed bound.

### Checking the exposed walks

For a deleted interval of rim vertices, follow their links on
the outside. A removed vertex of degree \(D\) with \(m\) neighbours
already inside and \(l\) neighbours in the interval contributes
a path of \(D-m-l-1\) edges. The first and last ends attach to
the old rim just before and after the interval. Consecutive paths
share the exterior tip of the edge between their vertices. This
traces the new face after deletion. The neighbours inside the first
wheel are exact by the simple second ring. The only possible
extra edge within the first interval, \(uz\), has been excluded.

For the last tests one must also justify that \(w,i,j\) are new
positions with the expected edges to the deleted part. The link of
\(h'\) is induced, so adjacencies to \(a,b,z,u\) and one another
are prescribed. Nonadjacent vertices have at most two common
neighbours. Otherwise each two common neighbours must be adjacent
to avoid an induced quadrilateral, giving a \(K_4\), impossible
with all triangles facial and more than four vertices. Now \(v,h'\)
already share \(a,b\), and \(h,h'\) already share \(a,u\).
Thus no \(t\in\{w,i,j\}\) is adjacent to \(v\) or \(h\).
The vertices \(c,d\) are not adjacent to \(h'\), by the same
common-neighbour bound for \(v,h'\). An edge \(ct\) would form
the induced quadrilateral \(c,b,h',t\). An edge \(dt\) would give
the induced pentagon \(d,v,a,h',t\). An induced pentagon has a
vertex adjacent to all five corners on one side, since each side
is nonempty and the short-separator reductions force one side to
contain just one vertex. Here it could only be \(b\), a common
neighbour of \(v,h'\) off the pentagon. But \(bd\) is absent.
Consequently none of \(w,i,j\) meets the old wheel or appears on
its rim. They occupy positions \(4,5,6\) on the new walk, with
\(i\) in the middle. Each occurs just once. The induced link
of \(h'\) makes \(i\) adjacent to neither \(z\) nor \(u\), and
each of \(w,j\) to just one of these two. On the appropriate
outer path it occurs only as the endpoint shared with the path
for \(h'\), since the links of \(z,u\) are simple cycles.

Remaining positions on a facial walk may coincide. Give each
occurrence a separate position in the test. The
[interval lemma](KEMPE_RINGS.md#the-boundary-operation) holds on
facial walks even with repetitions. The actual exterior colouring
and every switch used in the descent agree on all occurrences
of each vertex. A filling therefore glues. This argument uses no
identification of vertices on the new walks.

### Checking the interval calculations

The [second checker](replay/check_kempe_seven.py) generates the
sixteen tests from the arc choices above. It uses only the ring
solver before the main routine of
[the C++ checker](replay/check_kempe_rings.cpp). It reads no
configuration data. It first enumerates fillings up to renaming
and then ranks the remaining states by synchronous rounds. For
each state a choice of one binary direction must work against
every noncrossing matching, with a choice of at most two interval
flips allowed to depend on the matching. Here are the totals.

| Length | Tests | Initially unfilled states | Maximum rounds | Survivors |
|---:|---:|---:|---:|---:|
| 9 | 1 | 550 | 5 | 0 |
| 10 | 5 | 8838 | 6 | 0 |
| 11 | 5 | 28827 | 9 | 0 |
| 12 | 2 | 36738 | 10 | 0 |
| 13 | 2 | 111799 | 7 | 0 |
| 14 | 1 | 172267 | 7 | 0 |

An exterior colouring exists by minimality. With no survivor,
some sequence of switches and a filling would colour the whole
graph. This finishes the local implication and (1). \(\square\)

## Matching the two counts at a separating six

**Theorem (Facing endpoints and the degree bound).**
In (2) any positive summand has \(d\le13\). If \(d=13\), every
non-five on that link is a six. Up to rotation and reflection, the
numbers of fives between consecutive sixes are
\[
                        (1,2,1,5)\quad\text{or}\quad(1,2,1,2,2).
\]

**Proof.**
Let \(h\in B\). Take an endpoint \(x\) of a run of at least two
fives on its link. Suppose \(x\) contributes a second unit at \(h\)
and write \(u\) for the adjacent non-five on the link. Then \(u\)
has degree six. Indeed a private \(x\) has no other high neighbour,
and for a shared \(x\) its only other high neighbour is an isolated
seven, which cannot be adjacent to \(h\).

Let \(w\) be the next vertex after \(u\) in the order \(x,u,w\)
around \(h\). Put \(s=S_{hx}=S_{ux}\) and \(e=S_{hu}\). We claim
\[
                      e\ge2s,\qquad 4 S_{uw}=2e+s.                \tag{3}
\]
In particular \(S_{uw}\ge5s/4\). If \(w\) is a five then
\(S_{hw}=S_{uw}\). Hence \(w\) cannot also be a contributing
endpoint of a run of length at least two. Applying the same rule
back would force \(S_{hx}\ge5S_{hw}/4\), contradicting positivity.

To prove (3) for a private \(x\), its link in the earlier order
has the form \(5b66Y\) with \(b=5,6\), \(Y=h\) and last six \(u\).
The tip at the penultimate position on the rim, index
\(n-2\) in a word of length \(n\), is \(w\). The first two relevant
projections in the [endpoint checker](replay/check_kempe_ends.py)
give the equality in (3) and respectively
\(e=2s\) and \(e=2s+12F(010102013)\).

For a shared \(x\), use the isolated seven sending its extra unit.
In the notation of the local implication, that seven is the old
\(h\), the current \(x\) is the old \(a\), and the current \(h\)
is the old \(h'=t_4\). On the current link the other five next to
\(x\) must be the old \(b\), since \(u=t_3\) is a six. Hence the
private five \(v\) at the sending seven has link degrees \(75566\).
Delete its wheel and \(u\). In place of \(t_3\) insert the two
internal vertices of the outside path from \(t_2\) to \(t_4\)
around \(u\). They occupy indices 3 and 4, with \(w\) at 4 and
the receiving vertex at 5.

This rim is simple. To see it, temporarily use the old names.
Any additional contact of \(u\) with an old rim vertex \(t\)
cannot be at a neighbour of \(h\) or \(a\), by their induced links.
If \(t\) is adjacent to \(b\) or \(d\), use respectively the
induced quadrilateral \(u,a,b,t\) or \(u,h,d,t\). If \(t\)
is adjacent to \(c\), the induced pentagon \(u,a,v,c,t\)
would require a common apex off it. The only possible apex is
\(h\), since \(u,v\) already share \(h,a\). But \(h,c\) are
nonadjacent. These exhaust the old rim. The inserted vertices
are distinct in the simple link of \(u\).

The ten-rim now gives 1046 survivors. Its support system has
3138 equations, 2284 variables, rank 2081 and dimension one on
\(F\). The checker verifies the equality in (3) and \(e=5s\)
on this projection. This proves the claim in both cases.

For the count suppose \(m>0\). Write \(l\) for the number of
singleton runs. Each contributing endpoint of a longer run uses
a different non-five by (3). There are at most \(m-l\) longer
runs, so
\[
          r\le l+\min(m,2(m-l))\le m+\lfloor m/2\rfloor.
\]
The bound holds also for \(m=0\) since then \(r=0\). A positive
summand requires \(m\le5\) and \(d<12+\lfloor m/2\rfloor\), proving
the degree bound.

At thirteen we need \(r\ge m+2\), so \(m=4\) or 5. For \(m=4\)
we need two singleton runs and two longer runs, each supplying
both ends. The longer lengths sum to seven, and three cannot
supply both ends. They are two and five and must alternate with
the singletons. For \(m=5\), three singletons would leave five
vertices for two longer runs both supplying two ends, again
impossible. Two singletons require five contributing endpoints
in the remaining six vertices, forcing three runs of length two.
The singletons cannot be consecutive in the list of runs, as
then the intervening non-five could not be used by a longer run.
In both cases every non-five is used and hence is a six.
\(\square\)

## Replay and remaining problem

Run from the root with CPython 3.12.3 and g++ 13.3.0.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_private.py
python3 -B research/combinatorics/replay/check_kempe_seven.py
python3 -B research/combinatorics/replay/check_kempe_ends.py
~~~

All calculations are finite. The second uses local reductions
and does not require the strict comparison proved in the first.
It would be useful to replace these arc tests with a single
inequality for arbitrary high links. In (2) it would suffice to
bound \(\sum_B r(h)\) by \(\sum_B(d(h)+m(h)-12)\). A positive
summand can only occur at a seven adjacent to a high vertex or
at a vertex of degree eight through thirteen. Formula (3) gives
an increase across a single six after a longer run. The same
argument does not apply when the contributing five is alone
between two non-fives. These singletons are necessary for positive
charge at degrees twelve and thirteen.
