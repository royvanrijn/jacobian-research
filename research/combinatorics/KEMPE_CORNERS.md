# One unit at a seven incident with both kinds of high edge

In a least counterexample completed to a simple sphere triangulation
let \(H\) be induced by the vertices of degree at least seven. These
are the high vertices. An edge of \(H\) is triangular if it lies on
a triangle of \(H\), and a boundary edge if it lies on exactly one.
Let \(q\) denote degree in \(H\), and \(M_i\) the vertices with \(q=i\)
incident with both a triangular and a nontriangular edge of \(H\).
Put \(M=\bigcup M_i\).

**Theorem (Twenty-four mixed sevens).** If every high vertex is
a seven, then
\[
                         24\le |M_3|+|M_4|.
\]
In particular no number of vertices of \(M_5\) can make up a
shortfall in these two classes.

**Proof.** We refine the [two-unit estimate](KEMPE_GAPS.md).
The three steps are to pay the receipts on isolated high positions,
reduce the debit correction on certain five-cycles and count the
three corners of a high triangle together. The last step matters
even at a vertex where the first two already leave just one unit.
A further half may arrive at a boundary edge.

## Accounting and the local bounds

Use the [partition and transfers](KEMPE_BOUNDARY.md) for all
high vertices of degree seven. Recall that \(A\) has \(q\le2\),
\(J\) has three independent high neighbours, and \(C,D\) have
\(q\ge3\) and only triangular edges with one or two high blocks
on the link respectively. Put \(E=A\cup C\cup D\).
The remaining vertices are exactly \(M_3,M_4,M_5\).
An isolated high position on a link is flanked by lows.
It corresponds to a nontriangular edge.

A five is private if it has just one high neighbour. At a seven
count adjacent fives with private ones counted twice, then subtract
two. These weights sum to
\[
                 24+\sum_{f:\ d(f)=5}\max(0,q_f-2),
\]
where \(q_f\) counts the high neighbours of \(f\), by the
[initial identity](KEMPE_PATHS.md#reduction-to-higher-degrees-and-branching-vertices).
Debit one at a seven for each singleton five, a five flanked by
two high positions on its link. At a five-tip of a high edge \(xy\)
with link \(x,y,i,j,k\), count a unit in \(\beta(xy)\) if \(i,k\)
are low and \(j\) high. Count a unit in \(g(xy)\) if \(i,k\) are
high. Singleton debits and \(\beta\) together are within the
available excess at each five except when its entire link is high.
At each such five we need two units back, by the
[count at a five](KEMPE_PENTAGON.md#the-remaining-assignments).

Keep the [branch payments](KEMPE_BOUNDARY.md#branches-next-to-triangles)
and the [signed assignments](KEMPE_PATHS.md#the-division-at-a-seven)
from \(A\). On edges within \(E\) with two low tips keep the
usual half-unit reservation per count in \(g\). On a high triangle
the [corner calculation](KEMPE_TRIANGLE.md#from-edges-to-corners)
reserves \(g/2\) on boundary edges internal to \(E\), even when
the triangle meets \(M\). On triangles meeting \(M\) it charges
the members of \(M\) the direct assignments from \(A,C\) and
possible relays from \(D\), using \(\beta\) against these costs.
Each boundary edge then costs at most a half, zero at an all-high
tip or with two fives starting from that tip on the receiving
link. This last assertion uses the
[two-prefix test](KEMPE_TRIANGLE.md#boundary-edge-verification).
Only at specified triangles below do we replace this calculation.

At a branch in \(J\) there is one pair of consecutive lows
and two singletons. The high neighbours bounding the pair are
the sides and the third is the middle neighbour. Write \(h\) for
the number of sixes in the pair, with \(J_0,J_+\) distinguishing
zero from positive \(h\). When both singletons are five, a further
five beyond one of them on the middle neighbour's link gives an
extension there. If the member of the pair on that side is five,
the [compulsory payment](KEMPE_BOUNDARY.md#paying-for-extensions)
can use a deficit at the side neighbour or charge that neighbour
if it is mixed. Below we account for one new use of this rule.

At \(Y\in M\) let \(K\) count the fives in nonsingleton gaps,
again with private fives counted twice. The base after full debits
is \(K-2\). Put \(L(Y)\) equal to the base plus the net cost at
the isolated high positions. This includes signed assignments,
receipts from branches and available edge debits, and the following
one additional transfer. The transfer and bounds are justified in
the [three-neighbour calculation](#three-high-neighbours) and the
[upper cases](#four-and-five-high-neighbours) below.

* At \(Y\in M_3\) the low gaps have lengths \(2,2\) or \(3,1\).
  Call these two pairs or a triple. Let \(I\) be the isolated
  high. For two pairs \(55,55\), if both tips at \(IY\) have
  high flanks on the \(I\) side, transfer one unit to \(I\).
  Here the flank is the next position beyond the tip away from
  \(Y\) on the link of \(I\). The transfer can reach \(M_4,M_5\)
  directly or use a branch and its compulsory payment.
* At \(M_3\) we have \(L\le0\) for \(K\le2\) and \(L\le1\)
  otherwise. For a triple with an all-high singleton and \(I\in A\)
  we have \(L\le-1/2\) for \(K\le2\) and \(L\le0\) for \(K=3\).
* At \(M_4,M_5\) we have \(L\le0\). Including the usual boundary
  payments and restoring a full unit at every all-high singleton
  gives at most one at \(M_4\) and zero at \(M_5\).

These statements use only one copy of each \(\beta\). In particular
on an edge between two members of \(M\) with two low tips we use
it only at an end with two pairs of fives.

## The debit correction on a five-cycle

At a five with all neighbours high write \(C_f\) for its link.
Cycles avoiding \(M\) are paid as in the
[branch and triangle combination](KEMPE_BOUNDARY.md#paying-on-cycles-that-meet-a-mixed-vertex).
On every other cycle retain the half-unit savings for each branch
on the cycle, each \(AA\) edge and each edge internal to \(C\cup D\).
Include the cost of a branch mark charged to \(M\) at its isolated
edge as before. We now specify the amounts to restore at vertices
in \(M\). These restorations count towards the two units needed
at \(f\) and must be included as costs at their vertices.

At a mixed vertex on \(C_f\) at most one incident cycle edge
is triangular. Two would require two high blocks of length at
least two separated by \(f\), as well as an isolated high position
and two more low gaps, impossible at a seven. At \(M_3\) exactly
one is triangular and the gaps have lengths three and one, with
\(f\) the singleton. The other cycle neighbour is \(I\).

Restore one unit at each mixed vertex except as follows.

1. At \(M_3\) with \(I\notin A\) restore a half. Among these
   vertices distinguish those with \(K=3\).
2. If a distinguished vertex has as its triangular cycle neighbour
   another mixed vertex which is not distinguished, restore zero
   at the distinguished vertex and one at its neighbour.

The pairs in step 2 are disjoint by the one-triangular-edge property.
For example, on a cycle with two consecutive mixed vertices of this
pair and three branches, the mixed pair supplies two halves and
the branches three.

Here is a direct count in half-units. Each mixed vertex provides
at least one on average. With four or more this suffices. With
three, at least one of them supplies two before step 2, since
the number of changes of edge type on a cycle is even and all
three cannot change type. If step 2 reduces this total to three,
one mixed vertex supplies zero and the remaining unpaired one
supplies one. The latter must change type too. If neither
nonmixed vertex supplies a saving, they must be isolated from
each other and neither is a branch. In that case the unpaired
mixed vertex has two nonmixed neighbours. Its nontriangular
neighbour would have to be a branch, a contradiction.

With just one mixed vertex it cannot change type and supplies
two. The remaining four positions give at least two by the
[path count](KEMPE_BOUNDARY.md#paying-on-cycles-that-meet-a-mixed-vertex).
With two adjacent mixed vertices the other three give at least
two unless they read \(A,J,A\). In that case neither mixed
vertex qualifies for the half restoration, since each has a
nontriangular neighbour in \(A\). With two separated mixed
vertices, the other positions contain a consecutive pair
supplying at least one. If both mixed vertices have the reduced
restoration, their nontriangular arc has a branch next to each.
If the arc has two internal vertices this gives two branches,
and if just one, the other arc gives an edge within \(C\cup D\).
This gives four halves in all cases. The checker also enumerates
these labelled cycles.

## Which triangles need a new calculation

Call a corner selected if it is in \(M_3\) with \(K=3\).
It lies on exactly one high triangle. Use the original corner
calculation on every triangle with no selected corner.
For \(M_3\) with \(K=4\), both boundary edges have two fives
and hence cost at most zero. With \(K\le2\) both boundary edges
together cost at most one. At an all-high singleton one boundary
edge costs zero. If \(I\in A\), the improved \(L\le-1/2\)
allows the full restoration. If \(I\notin A\), a half restoration
suffices except in step 2 above, which occurs only on a triangle
with a selected corner.

On a triangle with a selected corner replace the entire boundary
calculation for that triangle. Our target is to cover the following
amounts together.

* All original corner amounts at \(E\), including negative ones,
  plus \(g/2\) at every boundary edge within \(E\).
* At a selected triple with an all-high singleton, \(I\notin A\)
  and a half restoration, include that half. This is the only
  possible excess at a selected vertex, since \(L\le1\), and
  when \(I\in A\) a full restoration is covered by \(L\le0\)
  and the allowance of one.

Use \(\beta\) on all three edges. We will leave no new amounts
except a possible transfer to a vertex with four or five high
neighbours specified below. In particular any other \(M_3\)
on this triangle has just its \(L\) and restoration to pay.
Even the full restoration in step 2 fits then.

### A mixed corner with a high tip

Name the selected vertex \(P\), the mixed corner with a high
tip \(Y\), and the last vertex \(Q\). Both tips at \(P\)
are low, so \(YQ\) has two high tips. Thus \(Y\) has a block of
three or four highs and one isolated high \(I\). Use the labels
\[
  Y=[I,a,P,Q,R,d,c],\quad Y=[I,c,a,P,Q,R,d]\quad\hbox{or}\quad
  Y=[I,a,P,Q,R,S,b].
\]
The shared tip of \(YP\) is \(a\). Write \(k\) for the other
tip of \(PQ\) besides \(Y\). The corner at \(Q\) has a high tip
on \(QY\) and a low tip \(k\) on \(QP\).

If \(a\) is all-high, any distinguished \(P\) restores zero,
since its neighbour \(Y\) is mixed with \(q\ge4\). If \(k\) is
all-high and \(P\) requires a half, then \(Q\in C\cup D\).
Indeed if \(Q\) is mixed it too has \(q\ge4\). In \(C\)
a singleton gives a corner of minus one. In \(D\) a corner
with a high tip costs minus a half. Either pays the restoration.
There is no internal boundary edge of \(E\).

The only possible positive amount is now a half at \(Q\in C\).
This is an assignment on \(QP\) at \(k\). If \(P\) has two
fives starting at \(k\), use \(\beta\) there. If the word
from \(k\) starts \(645\), with 4 a private five, the
[far-boundary test](KEMPE_GAPS.md#a-singleton-and-a-triple)
excludes the positive assignment. The low part at a selected
vertex consists either of a pair of fives and a pair containing
one six, or of a singleton and a triple \(555,546,645\).
Thus if still needed, the half can be passed to \(Y\) at \(a\),
where the word at \(P\) starts with two fives or with \(645\).
In particular \(a\) is not all-high. The edge \(YP\) carries
no other payment and occurs in no other high triangle.

At \(q(Y)=4\) this new half fits the ordinary allowance on \(YP\).
The only place in the [block of three calculation](#one-isolated-position-and-a-block-of-three)
where a smaller allowance at a nonexceptional tip is needed is
the pair \(55\) with an all-high singleton on the other side.
Then \(a=5\), and the two fives on each side at \(a\) give
\(\beta=1\) on \(YP\) itself, enough to cancel the half.
At \(q(Y)=5\) the half fits unless \(I\) sends above one.
In the latter case the [three relay masks](#five-high-neighbours-and-the-last-boundary-cost)
exclude the positive \(Q\) regardless of the three positions
exclusive to \(P\). This verifies the transfer even if the
other boundary edge of \(Y\) is also used in this way.

### All mixed corners have low tips

Use the [triangle disk](KEMPE_TRIANGLE.md#triangles-with-a-two-block-vertex).
The three centres see five-letter words with consecutive words
overlapping at their tips. The twelve positions form an induced
cycle, with common tips at positions \(0,4,8\). Generate the
original corners in \(E\) with their original amounts. Add the
mixed words with two low tips, using \(u,v,w,t\) for lows,
\[
                 uv7wt,\qquad uvw7t,\qquad u7v7w
\]
and their reflections. Only the middle of the triple can be
private and it then has a six next to it. The first two forms
belong to \(M_3\) and the last to \(M_4\). Mark the selected
words of the first two forms by \(U,R\), respectively.
Use zero as the corner amount for all mixed words.

Consider every ordered triple with a selected word first and
matching letters at all three overlaps. In addition to the corner
amounts use the following upper bounds at edges.

* Within \(E\) use the [previous edge calculation](KEMPE_TRIANGLE.md#triangles-with-a-two-block-vertex)
  for \(g/2-\beta\). It accounts for any reservation on the edge.
* At a five-tip with both flanks high on an edge meeting \(M\),
  add half for each end of type \(R\) whose opposite end is
  in \(E\) or also selected. This covers the required restoration,
  even allowing some nonexceptional tips. Indeed at a required
  restoration the triangular neighbour is in \(E\) or is itself
  distinguished, by step 2.
* On remaining edges touching \(M\), use zero unless a known
  test applies. With prefixes \(55\) against \(55\) or \(5665\)
  use \(-1\) for the forced \(\beta\), reading private marks
  as fives. Exclude the case if the forced high vertex would
  touch a private flank. Also exclude a positive assignment
  from \(A,C\) facing \(645\) at a selected corner, by the
  same far-boundary test as above.

For an example, a selected triple read \(55575\) and an adjacent
corner \(57757\) in \(D\) meet at a singleton five. The latter
has a high tip on its other edge and contributes minus a half.
Thus the extra half allowed at this overlap is already paid.

The [checker](replay/check_kempe_corners.py) generates 197 corner
types and 31,264 ordered triples. The 1,528 still positive triples
give 530 degree words up to rotations by four and reflections
preserving the set of common tips. Fifteen masks suffice. Keep the
common tips exact and elsewhere either retain the position or
delete it at its degree, allowing a five to be tested at six.
Indeed the exposed path at a deleted noncommon five has one
edge, so [lengthening](KEMPE_FRINGE.md#lengthening-an-exterior-path)
is valid. Test the first two centres for required errors.
Each mask gives a complete ranking or a missing error. Therefore
the proposed sum on the triangle is nonpositive.

This pays all amounts at the selected triangles. The additional
transfers at the other mixed vertices respect their allowances.
The remaining total is at most one per member of \(M_3,M_4\)
and zero at \(M_5\), proving the inequality subject to the
following local calculations.

## Three high neighbours

At \(Y\in M\) with three high neighbours, let \(I\)
be the isolated high position on the link. Denote the other two by
\(P,Q\). The link is, up to reflection,
\[
  I,a,b,P,Q,d,c\quad\hbox{or}\quad I,a,b,g,P,Q,c .
\]
Call these two pairs and a triple respectively. Let \(K\) count
the fives in nonsingleton gaps, with private fives counted twice.
Then \(K\le4\) on two pairs and \(K\le3\) on a triple by the
matching argument in the [gap calculation](KEMPE_GAPS.md).

Use full singleton debits. Define \(L(Y)\) to be \(K-2\) plus the
charge received at \(IY\), less the available \(\beta(IY)\) on
that edge. This omits the two triangle edges and any cost of
restoring the debit at an all-high singleton. When both ends of
\(IY\) belong to \(M\) we use its \(\beta\) just at an end with
\(K=4\), as justified below. Allow a transfer out of \(Y\) on
\(IY\) only in the special case specified below. After that
transfer the upper bounds are
\[
\begin{array}{c|c|c|c}
       &K\le2&K=3&K=4\\\hline
 I\in A &0 &0\text{ on two pairs, }1/2\text{ on a triple}&0\\
 I\in J\cup M &0&1&1 .
\end{array}
\]
On a triple with an all-high singleton, the bound at \(I\in A\)
improves to \(-1/2\) when \(K\le2\) and zero when \(K=3\).
These improvements only require \(c=5\) and the position next
to \(c\) on the link of \(I\) away from \(Y\) to be high.

### An outward transfer at four fives

Suppose \(K=4\). Then \(a=b=c=d=5\). Any receipt from \(J\)
would require a terminating path. A cycle mark needs an all-high
tip, the opposite-side demand of a heavy branch needs a six-tip,
and a compulsory demand needs a singleton at the receiver. A path
needs a pair of fives at \(I\) with one of its members a tip.
The first mask of the [gap calculation](KEMPE_GAPS.md) excludes this.

For \(I\notin A\) write its link after \(Y\) as \(a,s_1,s_2,s_3,s_4,c\).
Neither \(s_1\) nor \(s_4\) can be five. A six at either position
gives \(\beta(IY)\ge1\) by the [gap calculation](KEMPE_GAPS.md), forcing a high outside neighbour
at the corresponding tip. We use this debit only at \(Y\).
Another end with four fives would have both flanks five, impossible.
On a branch side this debit has no other use, since there is no
receipt.

For the remaining case \(s_1=s_4=7\), transfer one unit from
\(Y\) to \(I\). If \(I\in M\), at least one of \(s_2,s_3\) is high.
Thus \(q(I)\ge4\), and the receipt uses the isolated position at
\(Y\) on the link of \(I\), previously costing nothing. Both tips
see low neighbours, so even the smaller isolated allowance of one
in the [branch accounting](KEMPE_BOUNDARY.md) suffices. Even two such
transfers would fit these allowances. In particular no member of \(M\)
with \(q=3\) gets this direct receipt.

If \(I\in J\), \(Y\) is its middle neighbour. Both its singletons
are fives with extensions along the link of \(Y\), and \(I\)
lies on no all-high five-cycle. It has no path arriving in the
middle or continuing there since \(Y\in M\). Nor can another
branch use \(I\) as a compulsory deficit. At \(h(I)=0\) this is
excluded by the compulsory link test of the [branch accounting](KEMPE_BOUNDARY.md). At
\(h(I)=1\) a compulsory receiver has a singleton six. At
\(h(I)=2\) the only edge with two five-tips is the middle edge
to \(Y\), which is outside \(J\).

When \(h(I)\ge1\), both sides at \(I\) cost at most zero. On
the side of a six, the six-at-an-extension bound of the [wheel calculation](KEMPE_PENTAGON.md)
gives this for a neighbour in \(A\), and the one- and two-six
exclusions in the [branch accounting](KEMPE_BOUNDARY.md) prevent a half from \(J_0\). On
the side of a five the same extension forces a compulsory receiver
in \(J_+\) or \(M\), neither of which sends on that side. Thus the
term \(-h(I)\) pays for the transferred unit.

When \(h(I)=0\), both sides have compulsory receivers. Use just
one of them to pay the whole unit, as in the [branch accounting](KEMPE_BOUNDARY.md). This
uses no prior demand at \(I\), which had zero middle term, no
cycle, and no path through its middle. If the receiver belongs
to \(J\), the compulsory calculation gives a whole unit, using
the unused edge debit if necessary. Only \(I\) can use that
receiver by uniqueness of the edge with two five-tips. If
the receiver belongs to \(M\), charge its isolated edge as an
ordinary compulsory demand. Such a demand at a mixed seven with
three high neighbours requires a triple with \(K\le2\). It is
fully included in the verification below. Thus even a transferred
demand does not re-enter the four-five case.

### The remaining receipts

For \(I\in A\) use the 202 marked sides
\(s=(a,s_1,s_2,s_3,s_4,c)\) with low tips as in the [gap calculation](KEMPE_GAPS.md).
Again use 4 for a private five. Use \(p(I,Y)\) including its
sign. If this exceeds one, the [receiver tests](KEMPE_FLOW.md)
give \(b=d=6\) on two pairs or \(b=g=6\) on a triple.

For \(I\in J\), zero receipts already give the required bound
at \(K\le3\). Allow the following positive receipts. These are
the possibilities of the [branch accounting](KEMPE_BOUNDARY.md).
* A path or cycle mark can cost one half. Use each side at
  \(J_0\) in the two orientations of the [continuation argument](KEMPE_CONTINUATION.md). If the
  singleton used is a six, this is necessarily a first step from
  a positive middle assignment.
* The opposite side of a heavy branch with middle assignment two
  can cost one half. The tips are a singleton five and a paired
  six. The other singleton and the mate of the six are fives.
  The side is \(575756\) or its reverse. The next neighbour beyond
  the singleton five on the middle neighbour's link is a five.
* A compulsory demand can cost one. The wheel argument of
  the [gap calculation](KEMPE_GAPS.md) forces a triple at \(Y\) with \(a=c=5,b=6\).
  Position \(c\) is the singleton five of the extension at \(I\).
  Thus the two words at \(I\) are \(5v7575\), \(v=5,6\).

For two pairs reflect to \((a,b)\le(c,d)\) lexicographically.
Generate both low degrees for each open position. Only \(b\)
in a triple can be private, and at least one of \(a,g\) is then
six by matching. On a triple in the first row of the table use the improved
bounds of \(-1/2\) at \(K\le2\) and zero at \(K=3\) when
\((s_4,c)=(7,5)\), a necessary condition for an all-high singleton. In each case test if the
base plus the proposed receipt exceeds the chosen bound.

### Verification at the isolated edge

Start at \(I,Y\) with the ten-cycle \(s,d,7,7,b\) on two pairs
or \(s,7,7,g,b\) on a triple. Use the [two-star and full interval tests](KEMPE_GAPS.md), with required errors at the two
original centres only. The [isolated-edge checker](replay/check_kempe_isolated.py)
generates 677 marked cases. First use the short masks from the
gap calculation and nine more direct and four more debit masks
in the checker. Allow reflection and exchange of centres. Keep
both common tips exact and for a debit also both flanks of
the tested five. Elsewhere allow retention or lengthening of
a noncommon five to six as before. Use a single forced debit
only if it covers the excess or contradicts a private flank.

For the other 91 cases try the exact degree word. For
each low-flanked five-tip try its remaining neighbour as low
as in the debit test there. An exclusion supplies one unit of
\(\beta\) or a contradiction if either flank was marked private.
Test both tips separately. Distinct five-tips give separate
debits, and these are used on this isolated edge only. Next
use the two outside neighbours of each private mark in turn, deleting both simultaneously
as in the [two-star calculation](KEMPE_CHAIN.md), requiring all choices of lengths at that mark
to be excluded. These last tests start from the original two-star disk.

This leaves six words, all from branches.

* On \(5757566775,5757565776,5757567765,5757567756\), the half
  is an opposite-side demand. Exchange centres by rotating the
  ten-cycle five steps. Use the pair deletion of the [branch tests](KEMPE_FORK.md) to
  delete the middle neighbour of \(I\) together with the outside
  five next to the first tip.
* On \(5575767756,5576767756\) the half uses a singleton six at
  \(I\). The middle neighbour at position four on the ten-cycle
  has a positive assignment to \(I\). Take every compatible
  positive side there, read from the six to the other singleton.
  Delete the middle neighbour, then the low exclusive positions
  in reverse word order on the exposed walk. The earlier contact
  counts are \(2,1,1,2\), by the three-centre observation of
  the [transfer calculation](KEMPE_TRANSFER.md). The only possible common apex between the two
  outer centres is the intervening singleton six, so there is no
  cross-edge. All 34 degree words are excluded.

This proves the table for the isolated edge.

## Four and five high neighbours

A receipt from \(A\) is the signed assignment \(p\), reduced by \(\beta\). Count the
permitted receipts from \(J\), also using the edge debit against
a receipt when available. Write \(B\) for the base after full
singleton debits, before restoring all-high singleton fives.

We show the following bounds. At \(Y\in M_4\cup M_5\) the sum of \(B\) and its
isolated receipts is at most zero. Including the two boundary
receipts and restoring a full unit for each all-high singleton
five, the total is at most one for \(M_4\) and zero for \(M_5\).

On \(M_5\) and on the \(M_4\) form with two isolated positions,
the same bounds allow an additional kind of isolated receipt. A
mixed neighbour with two gaps \(55,55\) at its isolated position
may send up to one on that edge. Thus both tips are five and the
next position beyond each on the sender's link is five. The
receipt replaces the usual zero from that neighbour. This is the
transfer at four fives above.

The [checker for the upper cases](replay/check_kempe_upper.py) uses
the 202 oriented sides and the single-star boundary words of
the [continuation argument](KEMPE_CONTINUATION.md) and the [triangle calculation](KEMPE_TRIANGLE.md). The common convention is
that 4 marks a private five and a 7 in a mask retains the position.
Use the full interval and spoke tests of the [wheel calculation](KEMPE_PENTAGON.md), with the
original centres of the two stars, the wheel and its five link
vertices or the first two centres of a triangle as appropriate.
All extra deletions have length \(D-l-m-1\) at degree \(D\) with
\(l\) earlier contacts and \(m\) neighbours in the new block.

### One isolated position and a block of three

Write \(Y=[I,c,d,R,Q,P,a]\). Put \(j\) equal to the number of sixes
among \(c,d\). There is no private five and \(B=-j\).

First suppose \(I\in A\). After \(Y\) on the link of \(I\) read
the side \(s\) from \(c\) to \(a\). A share above one forces \(d\)
to be a six by the [receiver calculation](KEMPE_FLOW.md).
Whenever \(2p(I,Y)>2j\), test
\(s,7,7,7,d\) with the direct and debit masks of the [gap calculation](KEMPE_GAPS.md).
Use a forced \(\beta\) only for excess at most two in half-units
or an impossible private flank. The remaining six words
\[
 5754667775,\ 5755567775,\ 5764567775, 5765467775,\ 5765557775,\ 5766457775
\]
all rank at actual degrees. Hence \(p-\beta\le j\).

Otherwise the isolated receipt is at most one, so only \(c=d=5\)
needs consideration. Use the four sources listed in the [gap calculation](KEMPE_GAPS.md).

* An extension would have the link of \(Y\) equal to
  \([I,f,D,U,V,W,e]\) in the notation there. The low tip \(c\)
  cannot be \(f\), since the next position \(d\) is five and
  \(D\) is high. The other orientation gives \(W=d=5\), excluded
  by the same wheel test, regardless of \(U\).
* A terminating path or cycle mark uses a side at \(I\) with
  two fives in the pair. If \(c\) is in this pair, both flanks
  at \(c\) are fives since \(d=5\). By the [gap calculation](KEMPE_GAPS.md) this is
  impossible for \(a=5\), and forces \(\beta=1\) for \(a=6\).
  Otherwise \(c\) is the singleton and \(a\) is in the pair.
  The two-star mask \(5767557775\) excludes this case. Its
  internal six at \(I\) can cover a five by positive lengthening.
* The remaining source is opposite an extension at a branch
  with middle assignment two. The singleton at \(I\) is \(c=5\)
  and \(a=6\). The position beyond \(c\) on the sending middle
  neighbour's side is a five, by the four flanking fives. In
  the two stars \(I,Y\) use the ten-cycle \(5757567775\).
  Delete the middle neighbour at index 1 together with that
  outside five at the common tip \(c\). Their lengths are two
  and one since their earlier contacts are \(I,c,s_2\) and
  \(c,d\), respectively, by the two second rings. The disk ranks.

Thus isolated receipts after debits are at most \(j\).
The two boundary edges cost at most one together. If \(a\)
is all-high the boundary at \(a\) costs at most zero and
the isolated receipt is at most a half. For \(j\ge1\) this
saves the full unit to restore the debit. For \(j=0\) the
other boundary edge also costs at most zero because it starts
with two fives, again allowing restoration. This proves both
claims for this form.

### Two isolated positions

Write \(Y=[P,a,I,b,K,c,Q]\). The base is \(-2\). Call an
assignment above one heavy. Without a heavy assignment each
isolated position costs at most one, falling by a half per
incident all-high five, by the [branch accounting](KEMPE_BOUNDARY.md). This holds also for
the additional receipt since neither tip can be all-high.
Each boundary edge costs at most a half, zero at an all-high tip.
The two units of isolated allowance and one of boundary allowance
thus give the required bounds including all restorations.

Suppose \(I\in A\) makes a heavy assignment. The tips \(a,b\)
and the two next neighbours beyond them at \(I\) are fives.
Write \(z\) for the latter next to \(b\).

**The other isolated receipt is nonpositive.** If \(c=5\) use
the wheel at \(b\) from the [wheel calculation](KEMPE_PENTAGON.md). With \(K\) in the role
of \(L\) this forces \(D\) high in
\[
                 K=[Y,b,D,U,V,W,c].
\]
This test uses \(a,c,z\) and no condition on \(Q\).
In particular \(K\) cannot be the additional sender, which
would have a five at \(D\). If \(K\notin M\), its high positions
are independent, so \(U\) is low. The same wheel tests force
\(U=6\) and one of \(V,W\) high with the other a six. Thus
\(K\in J\) with \(h(K)>0\), precluding a path or cycle mark.
When \(W\) is high, \(Y\) is middle. When \(V\) is high,
\(Y\) is a side but the singleton \(U=6\) precludes an
extension. An opposite-side receipt needs a six-tip. This
covers \(c=5\).

Let \(c=6\). If \(K\in A\) use every positive arm at \(K\)
from \(c\) to \(b\). In the stars at \(K,Y\) the ten-cycle
is this arm followed by \(I,a,P,Q\), of degrees \(7,5,7,7\).
The last position is retained since \(Q\) is high. Delete
\(z,I\) together, as in the paired deletion of the [branch tests](KEMPE_FORK.md).
The old contacts at \(z\) are \(b\) and the last internal
position of the arm if low. Those at \(I\) are \(Y,b,a\).
For \(667645\) and \(676645\) delete also the outside tip
of the edge of the six and the private five at positions
3 and 4. Exactly as in the [wheel calculation](KEMPE_PENTAGON.md) at a six, its only
old contacts are those two positions. It is low by privacy.
The three paths in order have lengths two, zero and two,
using two to cover one. These 22 tests exclude positive shares.

For \(K\in J\) no extension can require a receipt from an
edge with a six-tip. A cycle mark would need an all-high
tip, whereas \(b\) sees \(z\). Opposite a heavy middle
assignment of two the singleton would be \(b\). Its next
neighbour on the \(Y\) side would have to be low since
it touches a private five on the middle neighbour's side,
as in fact 5 of the [branch proof](KEMPE_BRIDGE.md). But this neighbour is \(I\).

A terminating path could use \(Y\) only on a side of
\(K\in J_0\) with singleton \(c=6\). It would be the first
step, so the middle neighbour \(U\in A\) sends positively to
\(K\). Use the extension tests for fact 4 of the [branch proof](KEMPE_BRIDGE.md)
with the final position retained. Specifically the ten-cycle
at \(K,Y\) is \(67t7557577\), where \(t\) is the other
tip at \(KU\). Delete \(z,I\) as above, and \(U\) as in
the bridge test. The four further positions at \(U\) have
earlier contact counts \(2,1,1,2\), including \(U\). The
three-centre argument across the six \(c\) and the exclusion
of an extra contact with \(z\) in the bridge test are unchanged
when \(Q\) is retained. Take all 34 positive degree words at
\(U\) starting from a six, deleting low internal positions at
actual degree. All are excluded.

This proves the assertion about the other isolated receipt.
Since \(I\) sends at most two, the isolated bound follows.
The two boundary edges cost at most one. Only \(c\) can
be all-high, in which case the edge at \(c\) costs zero.
We next show the edge at \(a\) also costs zero in this case.

### Five high neighbours and the last boundary cost

Write \(Y=[I,a,P,Q,R,S,b]\) at five high neighbours.
The base is \(-2\). With no heavy assignment the isolated
allowance one and two boundary halves suffice, including
the reductions of half per incident all-high tip as before.
Suppose \(I\) is heavy. Neither tip is all-high. It suffices
to exclude any positive cost on \(YP\), then reflect.

First consider a positive assignment directly from \(P\).
The same test applies to the previous two-isolated case.
At \(a\) read the link \(I,Y,P,v,w\). Here \(w\) is the five
beyond \(a\) at \(I\), and \(v=5\) by the boundary shape at \(P\).
Take the wheel on these degrees. Its second ring starts at
the outside tip of \(wI\), with \(b\) at 3 and the next five
at \(I\) beside \(b\) at 2. Delete both as fives.
The positive prefix at \(P\) is \(555\) or \(546\).
In the first case delete position 9, the outside tip of
\(Pv\), as a five. In the second, \(v\) is private and
positions 9,10 are low. Delete both as sixes. Indeed \(v\)
already sees two fives \(a,w\), so both remaining low
neighbours are six by the [initial charge bound](KEMPE_CHARGE.md). Both disks rank.

If a relay arrives from \(P\), it has two high blocks of
length two and the pair \(a,v\) of fives. In the triangle
\(Y,P,Q\) the internal edge \(PQ\) is a boundary edge.
For the previous two-isolated case with \(c\) all-high, no
such relay can occur. To contribute positively at \(PQ\),
an end \(Q\in A,C\) would have a single block with a gap of
length at least two. This would give \(c\) a low neighbour
on its link at \(Q\). A second zero corner in \(D\) would
require \(g(PQ)>0\) for a positive relay. Its singleton would
therefore be at \(PQ\), placing its pair of fives at \(QY\),
also impossible. A negative
corner cannot leave a positive relay since \(g/2\le1/2\).

At five high neighbours the edge \(YQ\) has two high tips.
Thus \(Q\) cannot have a zero corner in \(D\). A positive
relay requires a positive boundary assignment from \(Q\in C\)
on \(QP\). The low word after \(P\) at \(Q\) starts with
the common tip \(k\) of \(P,Q\) outside the triangle. It
has length at most four and contains a consecutive pair
of fives. Use the three prefixes \(55**,655*,6655\), keeping
\(k\) exact. The checker verifies coverage from the
single-star boundary words. If \(k=5\) the prefix begins
with two fives.

Use triangle centres \(Y,Q,P\), with the twelve positions
in the order
\[
         a,I,b,S,R,\ \ldots,k,\ u_2,u_1,v.
\]
Retain all three exclusive positions \(u_2,u_1,v\) of \(P\),
regardless of their degrees. Positions 5 through 8 are the
chosen prefix reversed. Delete \(I,w\) also. Their earlier
contacts are \(Y,a,b\) and \(a\) respectively, so both new
paths have length two. Indeed the two second rings at \(Y,P\)
give \(w\) exactly the contacts \(v,a,I\) there. An edge to \(Q\)
would give an induced quadrilateral through \(a,Y\). A contact
with an exclusive position at \(Q\) would give an induced pentagon
through \(a,Y,Q\), with compulsory apex \(P\) or \(R\). Neither
sees \(w,a\) together. No lengthened position is touched by
these deletions. The three tests exclude all positive relays.

In particular the same masks exclude a positive assignment on
\(QP\) from \(Q\in C\) when the intervening \(P\) is mixed, as
needed for the new transfer at a selected corner. This completes
the local calculations and the proof. \(\square\)

## Replay and remaining charge

Run the [combined checker](replay/check_kempe_corners.py)
from the root with CPython 3.12.3 and g++ 13.3.0.

~~~sh
OMP_NUM_THREADS=4 python3 -B research/combinatorics/replay/check_kempe_corners.py
~~~

This regenerates the 202 oriented sides and the single-block
corners. It checks the cycle count on 2,591 labelled orders meeting
\(M\). A bit on each edge records whether it is triangular.
A vertex between two triangular edges is in \(C,D\), one between
unlike edges is mixed, and one between two nontriangular edges
is in \(A,J\) or mixed. At a change of type allow the two reduced
restoration cases only when the neighbour across the nontriangular
edge is outside \(A\). The minimum saving is four halves.

The disk counts below include tests reused from the gap calculation.
A missing error is on a tested centre edge. Inconclusive disks by
themselves remove nothing.

| Calculation | Complete ranking | Missing error | Inconclusive | Largest walk |
|---|---:|---:|---:|---:|
| Short two-star masks | 5 | 10 | 0 | 14 |
| Short debit masks | 3 | 5 | 0 | 12 |
| Exact two-star words | 28 | 22 | 33 | 14 |
| Exact debit tests | 10 | 1 | 6 | 14 |
| Private flanks | 26 | 6 | 6 | 15 |
| Starts and opposite sides | 29 | 9 | 0 | 16 |
| Four or five high neighbours | 38 | 31 | 0 | 16 |
| Selected triangles | 2 | 13 | 0 | 16 |

This is an internal calculation. It bounds the contribution from
each component consisting entirely of sevens using only \(M_3,M_4\)
in that component, with Euler's constant 24 used once globally.
The excess at a five with some low neighbour covers all its debits
together, and each all-high cycle lies in a single component.
Hence one may retain the [earlier bound](KEMPE_TRIANGLE.md)
on components containing higher degrees. The calculation still
allows positive charge on both of the remaining mixed classes.
It does not prove that the required rank-four weights give a
filling in every triangulation.
