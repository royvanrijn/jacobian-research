# Continuing charge through a pair of fives

When the high vertices form a triangle-free graph of sevens, the
[branching bound](KEMPE_FORK.md) requires at least 24 vertices with
three high neighbours. We can specify a further property of these
24 vertices. Charge can enter a branch along its middle edge
and leave along a uniquely determined side. The incoming edge
tells us which side was initially free.

## The branches that remain

Work in a least counterexample completed to a simple sphere
triangulation. Let \(H\) be induced by the vertices of degree at least
seven, called high vertices. Suppose **all high vertices are sevens
and \(H\) is triangle-free**. Then the high neighbours on a seven's
link are independent, so there are at most three. Let \(A\) consist
of vertices of degree at most two in \(H\), and \(J\) of those of
degree three in \(H\).

At \(y\in J\) write the link as
\[
                      Z,\ a,\ X,\ b,\ T,\ c,\ d .
\]
Here \(Z,X,T\) are high and the other positions have degree five or
six. The high neighbours leave gaps of lengths one, one and two.
Call \(X\) the middle neighbour, \(Z,T\) the sides, \(a,b\) the
singletons and \(c,d\) the pair. Thus \(a\) is the singleton on the
\(Z\) side. We write \(a=5\), for instance, to specify its degree.
An edge can be a side at one end and a middle edge at the other.

Let \(h(y)\) count the sixes in the pair, \(J_i=\{y\in J:h(y)=i\}\)
and \(J_+=J_1\cup J_2\).

**Theorem (Continuation through a pair of fives).** Under these
hypotheses,
\[
                              24\le |J_+|.
\]
Thus at least 24 branching sevens have a six in their two-position
gap. There is no restriction on the number of fives surrounded by
high vertices.

## Starting charge and local bounds

**Proof.** Start from the [sum over the branches](KEMPE_FORK.md#paying-at-a-five),
before the transfers between members of \(J\) in that proof. Use
the signed [path assignments](KEMPE_PATHS.md#the-division-at-a-seven)
\(p(x,y)\) from \(x\in A\) to a high neighbour \(y\).
For a high edge \(xy\), call the opposite vertices on its two faces
its tips. At a five-tip write the cyclic link as \(x,y,i,j,k\).
Let \(g(xy)\) count such tips with \(i,k\) high and \(\beta(xy)\)
those with \(i,k\) low and \(j\) high. Put
\[
 R(x,y)=
 \begin{cases}
 p(x,y)+g(xy)/2-\beta(xy)&x\in A,\\
 0&x\in J .
 \end{cases}
\]
Let \(\epsilon(y)\) count half a unit at each singleton which is a
five surrounded by high vertices and whose two flanking positions
on the link of \(y\) are in \(J\). In particular \(\epsilon(y)=0\)
when \(X\in A\). Equations (4) and (5) of the branching proof give
\[
 24 \le \sum_{y\in J}
  \big[-h(y)+\epsilon(y)+R(X,y)+R(Z,y)+R(T,y)\big]
       -\sum_{uv\in E(H[J])}\beta(uv).                            \tag{1}
\]
All the local letters in the first sum refer to the current \(y\).

Recall the [side and middle bounds](KEMPE_FORK.md#two-side-edges-and-the-middle-edge).
The middle edge is heavy if \(X\in A\) and \(p(X,y)>1\).

* At a nonheavy middle edge \(R(X,y)\le1\). Each side contributes
  at most \(h/2\), with the [ordinary exception](KEMPE_FORK.md#ordinary-side-bound)
  at \(h=1\). The exceptional side belongs to \(A\) and has word
  \(557645\), using 4 for a private five. It contributes at most
  one, and its opposite side contributes at most zero.
* At a heavy middle edge \(R(X,y)\le2\). Both singletons and the
  next positions beyond them on the link of \(X\) are fives.
  At \(h=1,2\), a side in \(A\) contributes at most \(0,1/2\)
  respectively.

We use four local facts. The finite verifications follow below.

1. At \(y\in J_0\) with \(Z\in A\), if \(a=5\) then
   \(R(Z,y)\le-1\). If \(a=6\), \(X\in A\) and \(p(X,y)>0\), then
   \(R(Z,y)\le-1/2\).
2. An edge which is a side at two \(J_0\) ends has a six at the
   corresponding singleton of each end and \(\beta\ge1\).
3. Suppose \(y\in J_0\), \(a=b=5\), and the next neighbour beyond
   \(a\) on the \(X\) side of \(Xy\) is a five. If \(Z\in J\) and
   \(y\) is a side at \(Z\), then \(\beta(yZ)\ge1\). This uses only
   the specified degrees, so \(X\) itself can be in \(J\).
4. At a vertex of \(J_1\) with a heavy middle edge, neither side
   edge can also be a side at a \(J_0\) end. At a vertex of \(J_1\)
   with the ordinary exception, the same prohibition holds for
   the side opposite the exception.

## Continuing the amounts

At \(y\in J_0\) use the two directed edges \((y,Z),(y,T)\).
Initially put amounts on them as follows, leaving every unused
edge at zero.

* If \(X\in A\) and \(p(X,y)>0\), put one unit on each for a
  heavy edge and half a unit on each otherwise.
* If \(X\in A\) and \(p(X,y)\le0\), put half a unit on the side
  of each singleton counted in \(g(Xy)\).
* If \(X\in J\), put each half-unit of \(\epsilon(y)\) on the
  side of its singleton.

Their sum at each vertex is at least \(\epsilon(y)+R(X,y)\).
The two side terms in (1) are nonpositive at \(J_0\) and remain
available.

Consider an amount on \((y,Z)\), reflecting the labels for the
other side. If \(Z\in J_0\) and \(y\) is its middle neighbour,
continue the amount at \(Z\) **on the side at \(d\)**. Indeed the
two singletons at \(Z\) are the common tips \(a,d\) of \(yZ\).
The five \(d\) sees the low vertex \(c\), so there was no initial
amount on this side at \(Z\). The middle neighbour \(y\) is in \(J\),
and \(d\) cannot contribute to \(\epsilon(Z)\).

This continuation is a partial map on the directed side edges.
Each edge has at most one predecessor, since its tail has only
one middle neighbour. No initially positive edge has a predecessor.
Consequently paths beginning with positive amounts are disjoint
as directed edges and terminate in this finite graph. They cannot
enter a cycle, as the entry edge would have two predecessors or
be an initially positive edge with a predecessor.

Two properties persist along these paths.

* An amount on the side of a six must be an initial half-unit
  with \(X\in A\) and \(p(X,y)>0\), since continuation always uses
  a five.
* A whole unit has both singletons five, with a five immediately
  beyond the sending singleton on the middle neighbour's link.
  This holds initially by heaviness. After continuation at \(Z\)
  the singletons are \(a,d\), and \(c\) is the required five beyond
  \(d\) on the link of \(y\).

Account for the amount at the end of each path.

* If \(Z\in A\), the negative term \(R(Z,y)\) covers it by fact 1.
* If \(Z\in J_0\), then \(y\) must be a side at \(Z\). By fact 2
  at most half a unit arrives from each direction, covered by the
  single term \(\beta(yZ)\) in (1).
* If \(Z\in J_+\) and \(y\) is a side at \(Z\), a whole unit
  is covered by \(\beta(yZ)\) by fact 3. Charge any half-unit
  to that side at \(Z\).
* If \(Z\in J_+\) and \(y\) is its middle neighbour, charge the
  amount to the middle edge at \(Z\).

In the last two cases no amount travels in reverse, since directed
paths only leave vertices of \(J_0\). Thus each side deficit and
each edge debit is used within its allowance.

## What can reach a branch in \(J_+\)

Return to the local letters at a vertex \(y\in J_+\). Add to each
of its three incident terms in (1) any amount charged there by the
paths. Write \(t\) for the addition at the middle edge.

If that edge is nonheavy then
\[
                      \epsilon(y)+R(X,y)+t\le1.
\]
For \(t=0\) this follows from the middle bound, since only one of
\(\epsilon,R(X,y)\) can be nonzero. Otherwise \(X\in J_0\), so
\(R(X,y)=0\). One singleton at \(y\) is from the pair at \(X\)
and sees its low companion. This gives \(\epsilon(y)\le1/2\).
If \(t=1\), the other singleton also sees a five by the whole-unit
property at \(X\), giving \(\epsilon(y)=0\).

Each side in \(J\) now contributes at most \(1/2\le h/2\).
A side in \(A\) receives nothing. Thus the sides together cost
at most \(h\) except possibly in the ordinary exception. There
the opposite side still contributes at most zero, since fact 4
prohibits a path ending there. This gives at most one after the
term \(-h\).

If the middle edge is heavy there is no middle receipt and
\(\epsilon(y)=0\). At \(h=1\), fact 4 rules out any side receipt
and each side contributes at most zero. At \(h=2\) each side
contributes at most half including receipts. Again the total is
at most one. This proves \(24\le |J_+|\) subject to the local facts.

## Verifying the local facts

Use the [two-star construction](KEMPE_CHAIN.md#testing-the-exterior)
at \(Z,y\). The outer ten-cycle, starting at \(d\), has word
\[
                  w=(s_0,s_1,s_2,s_3,s_4,s_5,X,b,T,c),
          \qquad s_0=d,\quad s_5=a .
\]
The six-letter word \(s\) is the side at \(Z\) read from \(d\)
to \(a\) around its link, omitting \(y\). Use 5 and 6 for low
degrees, 7 for a high vertex, and 4 for a private five, meaning
that its only high neighbour is the centre on whose link it is
marked. The [checker](replay/check_kempe_continuation.py) regenerates
the [256 oriented sides](KEMPE_PATHS.md#local-verification) at
members of \(A\) and applies the middle assignment checks from
the [fork checker](replay/check_kempe_fork.py). For the new tests
only sides with low tips are needed, since \(H\) is triangle-free.

Delete the two centres and all low positions on the cycle, using
actual degrees after reading the marks. A low position of degree
\(D\) gives a path of \(D-4\) edges, or \(D-5\) at a common tip.
Use [all subsets of paired intervals](KEMPE_MIXED.md#checking-full-interval-support)
on the resulting walk, allowing repeated vertices. A complete
ranking excludes the disk. Otherwise require a surviving state
with a filling having just one edge improper, for each edge incident
with \(Z\) or \(y\). This follows by
[contracting that edge](KEMPE_CHAIN.md#testing-the-exterior) in
the least counterexample. Every further disk below uses the same
two centres for these errors.

If \(d=5\) with both flanks \(s_1,c\) low, its remaining neighbour
has exactly these three contacts \(s_1,d,c\) on the ten-cycle by the
second rings at both centres. Test this neighbour as low by
deleting it with a path of two edges, allowing
[lengthening from one](KEMPE_FRINGE.md#lengthening-an-exterior-path).
A successful exclusion forces it high and gives one unit of
\(\beta(yZ)\). If \(s_1\) was marked private this is impossible.

### Two ends with a pair of fives

If \(Z\in J_0\) and \(y\) is a side at \(Z\), the possibilities for
\(s\) are
\[
                         557u7v,\qquad v7u755,
              \qquad u,v\in\{5,6\}.                              \tag{2}
\]
Indeed one end is in the pair of fives at \(Z\), the other is a
singleton. For fact 2 take \(y\in J_0\) as well, so \(s_0=c=5\),
and allow both values of \(b\). Every word surviving the two-star
test has \(a=6\), and the test at \(d\) forces \(\beta(yZ)\ge1\).
Exchange the two ends to get the same singleton condition at \(Z\).

For fact 1 take \(Z\in A\) and again \(s_0=c=5\). In doubled
units the amount still needed before the \(\beta\) deduction is
\[
     2p(Z,y)+{\bf1}_{a=5,\ s_4=7}
              +\begin{cases}2&a=5,\\1&a=6.\end{cases}
\]
Only \(a\) can count for \(g\), since \(c\) is low. Test each
positive amount, allowing both values of \(b\). The two-star
test and the test at \(d\) suffice whenever \(a=5\).
At \(a=6\) the only remaining marked sides are
\[
                         565676,\qquad565766,\qquad576646 .
\]

### Adding the middle neighbour

It remains to consider \(X\in A\) with \(p(X,y)>0\). For each
outstanding word use every compatible positive side at \(X\),
read in order \(a,t_1,t_2,t_3,t_4,b\). Only the two tips need agree.
Delete \(X\) from the exposed walk. It has degree seven and three
earlier deleted neighbours \(a,y,b\), so its new path is
\(t_1,t_2,t_3,t_4\).

Here the earlier contacts of these four positions, now including
\(X\), are precisely
\[
                         \{a,X\},\quad\{X\},\quad\{X\},\quad\{X,b\}.
\]
To see this, the [second ring at \(y\)](KEMPE_CHARGE.md#a-uniform-boundary-computation)
gives the contacts with its link. A coincidence with an exclusive
neighbour of \(Z\) would give an induced quadrilateral through
\(X,y,Z\). An edge from a \(t_i\) to such a neighbour would give
an induced pentagon through \(X,y,Z\). Its
[compulsory apex](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
would be a common tip of \(y,Z\) adjacent to \(X\), hence \(a\).
This forces the edge to join \(t_1\) and \(s_4\). But these are
nonconsecutive on the induced link of the six \(a\), a contradiction.

Delete the low positions among the four \(t_i\). Their only mutual
edges are consecutive, by the induced link of \(X\). A deleted
position of degree \(D\) with \(l\) earlier contacts and \(m\)
newly deleted neighbours gives a path of \(D-l-m-1\) edges.
The checker verifies these contacts and the resulting degrees.
All 102 pairs of degree words give exclusions, proving fact 1.

### The two consecutive deletions

For facts 3 and 4 use the corrected
[pair rule of the fork calculation](KEMPE_FORK.md#verifying-the-local-statements).
It deletes a known five and an adjacent seven together. For fact 3
take \(a=b=c=d=5\) and \(s\) with two nonconsecutive high letters
in its four internal positions, excluding the pair at indices 1
and 4. These are the eight cases with \(Z\in J\) and \(y\) a side
at \(Z\). The outside neighbour of \(a\) has the prescribed degree
five and meets precisely \(s_4,a,X\) on the ten-cycle. Delete it
and \(X\) as in the
[middle test](KEMPE_FORK.md#extra-information-from-the-middle-edge).
The path lengths are \(3-l\) and two, with \(l=1+{\bf1}_{s_4<7}\).
This part of the test uses only that \(X\) is a seven. In particular
it needs no private mark or assignment at \(X\). The test at \(d\)
forces \(\beta(yZ)\ge1\) in both cases left open.

For fact 4 take \(y\in J_1\) and generate (2), setting \(c\)
to the other low degree from \(d\). At a heavy middle edge
\(a=b=5\). All six cases are excluded by the same pair deletion.
For the ordinary exception let \(T\) have the exceptional word
from \(c\) to \(b\). Then \(c=b=5\) and \(d=6\), so (2) forces
\(a=5\). Delete \(T\) and the outside tip of \(Tc\), both with
path length two, as in the
[opposite-side test](KEMPE_FORK.md#ordinary-side-bound).
This excludes both cases, proving fact 4. \(\square\)

## Replay and remaining charge

Run with CPython 3.12.3 and g++ 13.3.0 from the repository root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_continuation.py
~~~

After regenerating the marked sides, the checker uses the
[all-subset solver](replay/check_kempe_subsets.cpp) with three
OpenMP threads. It checks every output index and the endpoints
of each reported missing edge. The first two-centre calculation
groups 146 marked cases at \(A\) and 12 cases at two \(J_0\)
ends into 124 degree words. An inconclusive disk excludes nothing.

| Test | Complete ranking | Missing required error | Inconclusive | Largest rim |
|---|---:|---:|---:|---:|
| Two centres for facts 1 and 2 | 32 | 60 | 32 | 15 |
| Low outside neighbour at \(d\) | 2 | 24 | 4 | 15 |
| Adding \(X\) for fact 1 | 82 | 20 | 0 | 17 |
| Pair deletion for fact 3 | 3 | 3 | 2 | 15 |
| Low outside neighbour for fact 3 | 0 | 2 | 0 | 14 |
| Heavy middle edge for fact 4 | 1 | 5 | 0 | 15 |
| Ordinary exception for fact 4 | 1 | 1 | 0 | 15 |

This internal calculation removes \(J_0\) from the bound in the
triangle-free case with all highs seven. Each vertex of \(J_1\)
or \(J_2\) can still contribute up to one. The argument also leaves
open high triangles and vertices of higher degree.

The [cycle count](KEMPE_CYCLE.md) and the
[transfer inequality](KEMPE_TRANSFER.md), together with the
[direct receipt bound](KEMPE_RECEIPT.md), allow the
[complete charge argument](KEMPE_BRIDGE.md) under the same
two restrictions on the high vertices.
