# Where charge can remain among sevens

At a seven, a high edge on no high triangle has two low tips.
When such an edge meets a high triangle at a vertex, the two
[triangle estimates](KEMPE_TRIANGLE.md#the-remaining-sevens) for that vertex allow
a receipt on the edge. We use this allowance to finish the
[directed paths](KEMPE_BRIDGE.md) even when the path enters
the part of the graph containing triangles.

## The remaining vertices

Consider a least counterexample completed to a simple sphere
triangulation, and let \(H\) be induced by the vertices of degree
at least seven, called high vertices. Let \(q\) denote degree in
\(H\). Call an edge of \(H\) triangular if it lies on a triangle
of \(H\).

**Theorem (Sevens incident with both kinds of high edge).**
Suppose all high vertices are sevens. Let \(M\) consist of those
incident with both a triangular and a nontriangular edge of \(H\).
Then
\[
                        24\le \sum_{v\in M}(6-q(v)).
\]
In particular at least eight such vertices are needed, regardless
of how many other high vertices and high triangles there are.

**Proof.** Partition the remaining sevens as follows.

* \(A\) consists of the sevens with \(q\le2\).
* \(J\) consists of the sevens with three high neighbours, all
  independent. Call these branches.
* \(C,D\) have \(q\ge3\) and only triangular high edges, with
  one or two blocks of high neighbours respectively.

These are the [triangle partition](KEMPE_TRIANGLE.md) with \(M\)
for its mixed vertices. Put \(E=A\cup C\cup D\). Each edge at
a branch is nontriangular, so the other end lies in \(A,J,M\).
On the link of an end in \(M\) this branch is an isolated high
position, meaning that the adjacent positions are low.

## Debits at fives

Use the [initial identity](KEMPE_PATHS.md#reduction-to-higher-degrees-and-branching-vertices)
for \(W\). At each high vertex debit a unit for each five between
two high neighbours on its link. The only omitted debits are
at members of \(M\) for fives surrounded entirely by high vertices.
For each such five \(f\) write \(C_f\) for its link cycle.
At \(f\) we debited \(5-|C_f\cap M|\) units for three available.
Thus we must supply
\[
                         \max(0,2-|C_f\cap M|)
                                                                    \tag{1}
\]
in savings. Use the usual \(\beta\) on high edges. This is
compatible with the remaining debits by the
[count at a five](KEMPE_PATHS.md#paying-once-at-each-five).
No \(\beta\) comes from an all-high five.

Absorb all charges of \(E\) as in the
[triangle argument](KEMPE_TRIANGLE.md#from-edges-to-corners). On nontriangular edges
inside \(E\) both ends are in \(A\), so use the path division.
On triangular edges use the boundary assignments and the groups
of three corners there. This includes any relayed half-unit to
a vertex of \(M\). Keep the original assignments on edges from
\(A\) to \(J,M\) with two low tips. In particular we have saved
at least \(g/2\) at each edge inside \(E\), in the sense that the
group inequalities include these reservations simultaneously.
Each incident cycle \(C_f\) accounts for one count in \(g\) at
that edge. On edges to \(M\) the assigned amounts are counted
at \(M\), with \(\beta\) there available against these amounts.

We show that the branches pay their own remaining costs and
the balance of (1) with the following additional receipts allowed
at each \(v\in M\).

* On a nontriangular edge from \(J\), allow at most one unit.
* If either tip is an all-high five, allow at most half.
  If both are all-high fives, allow zero.

No new receipt is allowed on a triangular edge.

## Branches next to triangles

At \(y\in J\) keep the
[branch notation](KEMPE_BRIDGE.md#the-charge-and-its-destinations)
\[
                          Z,\ a,\ X,\ b,\ T,\ c,\ d .
\]
Thus \(X\) is the middle neighbour, \(Z,T\) are the sides,
\(h\) counts the sixes in the pair \(c,d\), and \(m\) is the
middle assignment from \(X\in A\), zero otherwise. Here \(T\)
denotes a neighbour. For an end in \(M\) take its assignment
to \(y\) to be zero. After full debits the branch charge is
\(-h+m+r(Z,y)+r(T,y)\), where \(r=p-\beta\) on assignments
from \(A\) and zero otherwise.

We spell out the locality needed from the branch calculations.
There is no assertion that the graph obtained by removing \(M\)
is a triangulation or a least counterexample.

1. At a branch itself the three high neighbours are independent,
   and each is a seven. On an edge of a branch to \(A\) the two
   tips are low, and the same 202 oriented sides at \(A\) cover
   it. The [side bound](KEMPE_FORK.md#ordinary-side-bound),
   [transfer](KEMPE_TRANSFER.md#testing-the-two-assignments)
   and the [one-six exclusion](KEMPE_BRIDGE.md#a-receipt-at-one-six)
   use the corresponding branch and assignment words. Other
   high neighbours on the branch link need only have degree seven.
   In particular the ordinary exception is still impossible for
   two singleton fives or at a branch on a \(C_f\).
2. Keep the same starts and continuation at \(J_0\), the branches
   with \(h=0\). For a positive middle on a cycle with \(a=f\),
   use the rule for \(Z\in J\) also when \(Z\in M\). In particular
   send the half along \(T\) if \(b=6\) in that case. Stop a
   path reaching \(M\) and count a half at its endpoint. The
   [proof of termination](KEMPE_BRIDGE.md#sending-half-units-from-the-branches-in-j0)
   and the exclusions for two ends in \(J_0\) only use these
   branches. Each path avoids all \(C_f\), so neither tip of
   its last edge can be an all-high five.
3. At an end in \(J\) with \(h>0\), no receipt comes from \(M\).
   The [middle receipt tests](KEMPE_RECEIPT.md#neighbourhoods-and-tests)
   only use the words for the sender, its positive assignment
   and sides which could contribute positively. In particular a
   side in \(M\) costs zero. For an extension, meaning both
   singletons are five and there is a further five beyond the
   specified singleton on the link of \(X\), the
   [test beside a six](KEMPE_PENTAGON.md#a-six-at-c) only needs
   \(X\) to be a seven. The tests excluding a side receipt at
   an extension for [one](KEMPE_CONTINUATION.md#the-two-consecutive-deletions)
   and [two](KEMPE_BRIDGE.md#a-receipt-beside-an-extension)
   sixes still apply, since the sender is in \(J_0\) and at
   two sixes used a singleton six. These arguments preserve
   the bounds when a side is in \(M\).

### Paying for extensions

Consider an extension at \(b\) with \(c=5\). Put \(L=T\).
In the [wheel test](KEMPE_PENTAGON.md#a-five-at-c) the next
vertex after \(b\) on the link of \(L\) is forced high. If
\(L\notin M\), its edge to \(y\) is nontriangular, so it
belongs to \(A\) or \(J\). Its high neighbours are independent.
This is exactly what makes the next position after the forced
seven low. The remaining wheel tests therefore put \(L\) in
\(J\) with \(h(L)>0\) and force the same link as before.
The [assignment exclusions](KEMPE_BRIDGE.md#the-remaining-assignment-at-a-compulsory-branch)
are only needed for neighbours in \(A\). With no receipt from
\(M\), the [deficit calculation](KEMPE_BRIDGE.md#the-cost-of-receipts)
gives at least a half and, when \(h(y)=0\), at least a unit,
using the unused edge debit if necessary.

If \(L\in M\), charge the needed amount directly along \(yL\).
It is at most one, since a middle share above one has extensions
at both ends, and at \(h=1\) at most one more unit is needed.
Both tips have low neighbours, \(b\) from the extension and
\(c\) from the pair. This works also for an extension used to
pay for a cycle mark, which needs just half a unit.

There is one further use of a side in \(M\). At \(h=1,m=2\)
with \(c=5\), suppose \(L\in J\) supplied only a half. The
[test for a share of two](KEMPE_BRIDGE.md#a-middle-assignment-of-two)
excludes \(Z\in J\), using independence at \(Z\) in that case.
If \(Z\in A\), the negative transfer pays the remaining half.
If \(Z\in M\), charge it this half directly. Its tips are a six
and a five with a further five beside it.

These demands are disjoint from charges along the directed paths.
A branch with an extension used off the cycles for its own positive
middle has middle neighbour in \(A\) and starts no path. A cycle
demand at an extension has its middle edge on the cycle, and
its singleton on the outside side is a five. Thus it neither
continues a path nor starts one there. This pays the positive
middle terms off the cycles and preserves the spare halves used
at unmarked ends on the cycles.

## Paying on cycles that meet a mixed vertex

On every \(C_f\) mark at each branch its side edge on that cycle.
The [simultaneous count](KEMPE_BRIDGE.md#simultaneous-savings-on-the-cycles)
saves a half for each such mark and each \(AA\) edge. When the
marked neighbour is in \(M\), take the half from \(h/2\) if
\(h>0\). Otherwise charge the neighbour in \(M\) this half.
The other tip of that edge is in the pair, hence sees a low
neighbour. This is the only charge to \(M\) on cycle edges.

To verify the count, a doubly marked \(JJ\) edge uses the
outside-tip test, which only needs the surrounding sevens.
A singly marked \(JJ\) edge can still use the extension at
the unmarked end, as just shown. If a positive middle assignment
at a branch on a cycle needs payment in addition to the mark,
its middle neighbour belongs to \(A\). Use the same rule as
for a marked neighbour in \(J\) when the neighbour is in \(M\).
The outside side still saves half at \(h>0\) by transfer, the
one-six exclusion or its zero cost when in \(M\). At \(h=0\)
we used the path start or the extension. A branch on two cycles
has middle neighbour outside \(A\) and uses distinct marked
sides. An edge on two cycles cannot be marked. This verifies
simultaneously the receipt limits on each edge to \(M\).

A vertex of \(A\) on \(C_f\) has just its two cycle neighbours
as high neighbours. They are nonadjacent by the induced link
of \(f\). Thus both its edges on \(C_f\) are nontriangular.
Consequently any run on this cycle outside \(M\) lies entirely
in \(A\cup J\) or entirely in \(C\cup D\). In the latter case
each internal edge already saves a half from the triangle
calculation.

* With no vertex of \(M\), a cycle in \(C\cup D\) saves five
  halves. For a cycle in \(A\cup J\) use the full count,
  including the [isolated branch test](KEMPE_BRIDGE.md#the-outside-allowance-at-an-isolated-branch)
  for two runs of \(A\). Its two cycle neighbours lie in
  \(A\), and if the outside side is in \(M\) it costs zero.
  This saves at least four halves.
* With one vertex of \(M\), consider the path of four remaining
  vertices. If they lie in \(C\cup D\), its three edges save
  three halves. Otherwise the number of \(AA\) edges plus
  the number of branches on the path is four minus the number
  of runs of \(A\) on the path. There are at most two such
  runs, giving at least two halves.
* With two or more vertices of \(M\), (1) requires no savings.

Thus (1) is covered in all cases. All savings at marked sides,
all edge debits and the compulsory deficits were used within
their allowances.

## The bound at a mixed vertex

Each new receipt is on an isolated high position and is at most
one. The other receipts are unchanged. In the
[estimate for mixed vertices](KEMPE_TRIANGLE.md#the-remaining-sevens) an isolated
position had allowance two. This allowance can still be reduced
by a half for each incident all-high five, since on an edge from
a branch the cost is at most one even without any reduction.
Receipts above one are still of the old type.

For detail, let the base be \(W\) after full singleton debits.
At \(q=5\) all low positions are singletons and there is one
isolated high. Thus the base is \(-2\), the two boundary edges
cost at most one together and the isolated high costs at most
two. Each all-high singleton forfeits a debit of one but saves
two halves at its incident edges. This gives the bound one.

At \(q=4\) with two isolated positions, the base is again \(-2\).
The two isolated positions cannot both send more than one.
Indeed let the link be \(Z,a,X,b,T,c,D'\) with \(X,T\)
isolated and \(D',Z\) high. Two such assignments would require
\(X,T\in A\), all three singletons five and a further five
beyond \(b\) on each of the links of \(X,T\). In the
[first wheel test at a five](KEMPE_PENTAGON.md#a-five-at-c)
these latter two fives are \(z,D\). The test excludes \(D=5\)
using only the three sevens and the degrees of \(a,c,z\).
In particular it does not require the position \(D'\) to be low.

Give one isolated position allowance two, choosing the one with
assignment above one if present. Give the other allowance one.
The latter allowance still drops by half per incident all-high
five. This holds by the new receipt limits for a sender in \(J\)
and by \(p+g/2\le1\) for a sender in \(A\). Thus the omitted
debits are covered as before and the total is at most
\(-2+1+2+1=2\).

If \(q=4\) with one isolated position, the gaps have lengths
one and two. The base after full singleton debit is at most
zero, with no private five. An isolated receipt above one
requires the four flanking fives at its sender, so the
[receiver tests](KEMPE_FLOW.md#receiving-at-a-seven)
force the farther member of the pair to be six, giving base
at most \(-1\). The singleton then sees a low neighbour at
the sender. Otherwise the isolated receipt is at most one,
improving to at most half if the singleton is an all-high five.
Indeed in this last case a sender in \(A\) has \(g\ge1\)
so its share is at most a half by the
[middle bound](KEMPE_FORK.md#verifying-the-local-statements),
and a sender in \(J\) has the same limit by our receipt rule.
The adjacent boundary edge then costs at most zero. These
savings cover the omitted debit and the total is at most two.

For \(q=3\) the only additional check is at an isolated position
receiving from a branch. With gaps \(2,2\), the base is at most
two and there is no singleton. At base two, the
[two consecutive fives test](KEMPE_TRIANGLE.md#boundary-edge-verification) pays every
positive boundary receipt from \(\beta\), so the total is at
most three. Otherwise the two boundary edges and the isolated
position together cost at most two. With gaps \(1,3\) the base
after a full singleton debit is at most one. If the singleton
is an all-high five, the isolated position now costs at most
a half and the adjacent boundary receipt is nonpositive.
Thus the lost debit is recovered, again giving at most three.

Only the stated terms at \(M\) remain, proving the inequality.
\(\square\)

## Replay and remaining charge

This is a written combination of the
[transfer calculations](KEMPE_BRIDGE.md#replay-and-remaining-charge)
and [triangle calculations](KEMPE_TRIANGLE.md), with no new
disk exclusions. It applies component by component among the
components of \(H\) consisting entirely of sevens. In components
containing larger degrees retain the triangle bound unchanged.
The current charge rules still allow positive contributions at
the mixed vertices themselves and in components containing a
vertex of degree at least eight.
