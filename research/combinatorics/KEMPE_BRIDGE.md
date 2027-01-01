# Excluding a triangle-free graph of high vertices of degree seven

In a least counterexample completed to a simple sphere triangulation,
let \(H\) be induced by the vertices of degree at least seven, called
high vertices.

**Theorem (High triangles or a larger degree).** Such a triangulation
has a vertex of degree at least eight or a triangle in \(H\)
with a vertex of degree at least three in \(H\). More generally,
in the [branch sum after removing higher leaves](KEMPE_ARRIVAL.md#absorption-at-a-leaf)
one may omit every component of \(H\) containing only sevens
and having no such triangle.

**Proof.** First suppose all high vertices are sevens and \(H\)
is triangle-free. We will transfer the charge through the branches
of \(H\). Paths of length greater than one can be paid at their
ends. For the direct transfers the key issue is whether an end
is also required to cover a deficit at another branch.

## The charge and its destinations

As in the [continuation argument](KEMPE_CONTINUATION.md), let
\(A\) consist of the vertices of degree at most two in \(H\) and
\(J\) of those of degree three in \(H\). There are no others by
independence on the link. At a branch \(y\in J\) write its link as
\[
                        Z,\ a,\ X,\ b,\ T,\ c,\ d .
\]
Here \(X\) is the middle high neighbour, \(Z,T\) are the sides,
\(a,b\) the low singletons and \(c,d\) the low pair. We write
\(a=5\), for instance, to specify the degree at \(a\).
Let \(h\) count the sixes in the pair, \(J_i=\{y:h(y)=i\}\)
and \(J_+=J_1\cup J_2\). Use the
[signed assignments](KEMPE_PATHS.md#the-division-at-a-seven)
\(p(x,y)\) from \(x\in A\). Write \(m(y)=p(X,y)\) if \(X\in A\),
zero otherwise. Call a branch heavy if \(m(y)>1\).

A five \(f\) with all neighbours high gives a cycle \(C_f\) on
its link. Let \(F\) count these cycles and \(F_0\) those entirely
in \(A\) or entirely in \(J\). In this argument references to
cycles concern this family only.

At a five-tip of a high edge \(xy\) read its link as
\(x,y,i,j,k\). Count the tip in \(\beta(xy)\) if \(i,k\) are low
and \(j\) high, in \(g(xy)\) if \(i,k\) are high. Put
\(r(x,y)=p(x,y)-\beta(xy)\) and \(R(x,y)=r(x,y)+g(xy)/2\)
for \(x\in A\), both zero for \(x\in J\). Use the
[full debits](KEMPE_PENTAGON.md#the-remaining-assignments)
\[
 \begin{split}
 24 &\le 2F-\sum_{AA}D +\sum_{y\in J} C(y)-\sum_{JJ}\beta ,\\
 D(xy)&=\beta(xy)-p(x,y)-p(y,x)\ \ge\ g(xy)/2 ,\\
 C(y)&=-h(y)+m(y)+r(Z,y)+r(T,y).
 \end{split}                                                     \tag{1}
\]
Indeed \(\beta(Xy)=0\) since the two singletons have high flanks
at \(y\). We allow \(h/2\) on each side. Savings from this allowance
will pay for positive middle terms and the \(2F\) in (1).

We use five local facts verified below.

1. Suppose \(y\in J_1\) has \(m(y)>0\), \(Z\in J_0\) and \(y\)
   is a side at \(Z\). Unless \(\beta(yZ)\ge1\), we have
   \(a=6,\ d=5,\ m(y)=1/2\), and \(y\) lies on no cycle.
2. At an isolated branch of a cycle, meaning \(a=f\) and \(Z,X\in A\),
   the saving \(h/2-r(Z,y)\) is at least one, or else \(h=2\)
   and the saving is at least a half with \(r(T,y)\le1/2\).
3. Suppose \(a=b=5\), the next vertex \(z\) beyond \(b\) on
   the link of \(X\) away from \(y\) is a five, and \(c=5\).
   The [compulsory branch](KEMPE_PENTAGON.md#a-five-at-c)
   \(L=T\) has \(h(L)\ge1\). Every assignment into \(L\) from
   \(A\) is nonpositive.
4. Suppose \(h=2\), \(a=b=5\) and there is a five beyond
   \(a\) on the link of \(X\). If \(Z\in J_0\) with \(m(Z)>0\)
   then \(y\) cannot be a side at \(Z\).
5. Under the conditions of fact 3, if \(h=1\) and \(m=2\)
   then \(Z\in A\).

Call the condition \(a=b=z=5\) an extension at \(b\), and likewise
at \(a\) by reflection. Among branches off the cycles with \(m>0\),
let \(E\) consist of those with at least one extension and \(S\)
of the others. All heavy branches belong to \(E\), have extensions
at both ends and satisfy \(m\le2\). On a cycle \(m>0\) implies
\(m=1/2\) and there is only one cycle at the branch, by the
[middle bound](KEMPE_PENTAGON.md#the-remaining-assignments).

## Sending half-units from the branches in J0

At \(u\in J_0\cap S\) send \(2m(u)\) half-units on distinct
sides, one per side used. On a cycle at \(u\in J_0\) with
\(m(u)>0\), orient so \(a=f\). Send one half-unit on the \(T\)
side exactly when \(Z\in J\) and \(b=6\). These are all the starts.
We account for all other positive middle terms separately below.

Use the [continuation rule](KEMPE_CONTINUATION.md#continuing-the-amounts).
For a half travelling from \(u\) to its side \(Z\), continue if
\(Z\in J_0\) and \(u\) is the middle neighbour at \(Z\). Exit
on the side at \(d\), the five from the pair at \(u\). No edge
used lies on a cycle. This holds at the start and persists
because the new singleton sees its low companion \(c\). Each
directed side has at most one predecessor and no starting edge
has a predecessor, since its tail has middle neighbour in \(A\).
Thus the paths are disjoint as directed edges and terminate.
Only the first step can use a singleton six.

* At an end in \(A\), the negative \(r\) on that side covers
  the half by [continuation fact 1](KEMPE_CONTINUATION.md#starting-charge-and-local-bounds).
  At a singleton six this uses \(m(u)>0\) at the sender.
* At an end in \(J_0\), the final edge is a side at both ends.
  Its \(\beta\ge1\) by continuation fact 2 covers both possible
  directions together.
* At an end in \(J_+\) first use \(\beta\) if positive. Otherwise
  add the half to that side or middle term of the receiver.

Every receipt in \(J_+\) is thus at most a half per edge, from
a neighbour in \(J_0\) using a side. There is no reverse use.

## The cost of receipts

The [ordinary bound](KEMPE_FORK.md#ordinary-side-bound) gives
\(r\le R\le h/2\) on each side in \(A\), with one exception at
\(h=1\). The exceptional side costs at most one and the opposite
side at most zero, even after receipts by continuation fact 4.
The exception is impossible on cycles or whenever \(a=b=5\).
Indeed the [private flank test](KEMPE_PENTAGON.md#counting-on-each-five-cycle)
there uses just both singleton degrees, the exceptional word
and the high positions. A side in \(J\) costs at most \(h/2\)
including receipts at \(J_+\).

**Middle receipts.** If the sender used a singleton six,
it was a first step and the sender has a positive middle
assignment. The [direct receipt bound](KEMPE_RECEIPT.md)
then leaves at least a half spare from the combined side
allowances, including side receipts. This covers the middle
receipt since \(X\in J_0\) and \(m=0\). We give separate
bounds below for a vertex also needed for a compulsory deficit.

Otherwise the sender used a singleton five. Thus the two
singletons at the receiver are fives, and the one from the sender's pair has an extension.
Neither is an all-high five, since the incoming edge lies on
no cycle. Orient the extension at \(b\). The middle term is
zero before receipt. If \(c=5\), fact 3 puts \(T\) in \(J_+\),
so that side costs zero. If \(c=6\), the
[six at the extension](KEMPE_PENTAGON.md#a-six-at-c) gives
\(r(T,y)\le0\). At \(h=1\) no receipt on that side is possible.
Indeed the [pair deletion for continuation fact 4](KEMPE_CONTINUATION.md#the-two-consecutive-deletions)
uses only the extension on that side and \(X\) a seven, with
no assignment condition on \(X\). At \(h=2\) a receipt still
leaves a half spare. The opposite side stays within \(h/2\).
This pays the middle receipt.

**Compulsory deficits.** At an extension with \(c=5\)
we will use at least a half-unit from \(L=T\), which is off
all cycles. Only \(y\) can use it, since \(y\) is the only
high neighbour of \(L\) with two five-tips. Demands come from
\(E\) or from a branch on a cycle using the extension to pay
for a marked edge or its own positive middle assignment.
Neither sends along this edge, even by continuation. For
the cycle demand the middle neighbour is either in \(A\)
or on a cycle edge at which a continuation cannot arrive.

To see what is available after receipts, use fact 3 and write
the link as
\[
                 L=[y,b,D,U,V,W,c],\quad D=7,\quad U=6 ,
                  \quad \{V,W\}=\{6,7\}
\]
in degree notation. When \(W=7\), \(h(L)=2\) and \(y\)
is middle. The two sides can receive at most one unit together.
Thus \(C(L)\) with receipts is at most \(-1\). When \(V=7\),
\(h(L)=1\) and \(D\) is middle. The \(V\) edge has two six-tips,
so cannot be used from \(J_0\). At most a half arrives at \(D\),
so \(C(L)\) with receipts is at most \(-1/2\).

If \(h(y)=0\), a full unit is available even in this last case.
Indeed \(y,L\) then have exactly the first form of the test
for fact 1 with a singleton five at \(L\) and a five from
the pair at \(y\) as the other tip. In the notation here
the side at \(y\) is \(c,d,Z,a,X,b\), of degrees \(557575\),
and the four other positions on the link of \(L\) are
\(D,U,V,W\), of degrees \(7676\). The test forces
\(\beta(yL)\ge1\) independently of the middle assignment.
This edge lies on no cycle and carries no half. Thus this
debit together with \(C(L)\) more than supplies the unit.
In all cases \(L\) has no positive middle assignment of its own.

**Positive middle terms off the cycles.** At \(J_0\cap S\)
we have sent the entire positive amount. At \(J_0\cap E\) use the
[deficits at extensions](KEMPE_PENTAGON.md#deficits-beside-a-selected-assignment),
one at each extended end, available as just proved. A branch
with both extensions can use both deficits. The sides cost at
most zero at \(J_0\).

At \(J_+\) with \(m>0\), the
[transfer inequality](KEMPE_TRANSFER.md#the-local-inequality)
gives \(R\le h/2-1/2\) on each side in \(A\), improving to
\(h/2-1\) when heavy. There is no middle receipt.

* For \(h=1\) the sides in \(A\) therefore cost at most zero.
  Fact 1 permits at most one side receipt, and only if \(m=1/2\).
  This pays the branch when \(m\le1\). If heavy, the extension
  beside the paired five gives at least a half from the
  compulsory deficit, enough for \(m=3/2\) together with \(h=1\).
  For \(m=2\), orient the paired five at \(c\).
  Fact 5 gives \(Z\in A\), so transfer gives \(r(Z,y)\le-1/2\),
  providing the last half.
* For \(h=2\) and \(m\le1\), both sides cost at most a half
  each, including receipts. When heavy, both sides cost at
  most zero before receipts. Both have extensions and fact 4
  precludes a receipt at either, so \(h=2\) covers \(m\).

All other branches off the cycles are covered by the ordinary
bound including its exception. In particular at a branch through
which a half continues we count neither a receipt nor a new
middle assignment.

## Simultaneous savings on the cycles

Use the [cycle count](KEMPE_CYCLE.md#counting-runs).
Save half a unit for each \(AA\) edge and half for each branch
on \(C_f\), marking its side edge on the cycle. We detail where
the receipts and positive middle terms can enter this count.

1. An \(AA\) edge uses \(D\ge g/2\). At a marked side in \(A\)
   use \(r=R-g/2\le h/2-1/2\). For a twice marked \(JJ\)
   edge use the two unused allowances or \(\beta\ge1\)
   as in the [two-end count](KEMPE_PENTAGON.md#counting-on-each-five-cycle).
   These edges have no receipts.
2. On a singly marked \(JJ\) edge the marking end supplies
   its half from \(h/2\) unless \(h=0\). Then at the unmarked
   end with \(a=f\) there is an extension at \(b\), since the
   pair at the marking end consists of fives. Use the
   [spare half](KEMPE_CYCLE.md#a-spare-half-at-the-unmarked-end).
   For \(c=5\) this comes from the compulsory deficit. For
   \(c=6\) the side at \(T\) costs at most zero before receipts,
   just as for middle receipts above. The same pair deletion
   excludes a receipt there if \(h=1\), and fact 4 excludes it
   if \(h=2\). The unmarked end has \(X\in J\), so no positive
   middle assignment, and its extension prevents a second cycle.
   Its middle edge is on the cycle.
3. At a mixed cycle with two runs of \(A\) there is an isolated
   branch, with \(Z,X\in A\) and \(a=f\). If \(m\le0\), use
   fact 2 to save a second half here. When that saving needs
   the \(T\) side we have \(h=2\), so a half is available even
   if \(T\in J\) gives a receipt. The middle edge has no claim
   from step 2. There is just one cycle here since \(X\in A\).

It remains to pay \(m=1/2\) when positive on a cycle, and at
an isolated such branch to save the extra half of step 3 as
well. Orient \(a=f\). Again \(X\in A\) and this occurrence is
unique. The middle edge has no receipt.

* At \(h\ge1\), if \(Z\in A\), transfer gives
  \(r(Z,y)\le h/2-1\) since \(g(Zy)\ge1\). This supplies the
  marked half and the middle half. In all cases a half is
  spare at \(T\), by transfer if \(T\in A\), or since a receipt
  there at \(h=1\) is excluded by fact 1. Use it for the extra
  half if \(Z\in A\), for the middle half if \(Z\in J\).
* At \(h=0\) and \(Z\in A\), continuation fact 1 gives
  \(R(Z,y)\le-1\), hence \(r(Z,y)\le-3/2\), enough for all
  three halves.
* At \(h=0\) and \(Z\in J\), if \(b=6\) the middle half has
  already been sent on the \(T\) side. If \(b=5\), on the
  link of \(X\) the next position beyond \(a\) is high.
  The positive sides with these tips all have a five beyond
  \(b\), as checked below. Use the compulsory deficit at \(T\).

A branch on two cycles has no positive middle assignment and
uses distinct marked sides. An edge on two cycles is middle
at both ends and is never marked. A half from an outside side
or a compulsory deficit in step 2 is thus disjoint from all
other uses. On a mixed cycle with \(k\) runs of \(A\) the number of \(AA\)
edges plus the number of branches is \(5-k\). For \(k=2\)
we supplied the extra half. On a cycle entirely in one class
the count is five. Thus all cycles together save at least
\(2F+F_0/2\).

All positive contributions have now been paid and no debit
was used twice. Substitution in (1) gives
\[
                        24\le 2F-(2F+F_0/2)\le0 .
\]
This proves the contradiction in the first case, subject to
the five local facts.

## Combining different components

For clarity take the [branch sum](KEMPE_ARRIVAL.md#absorption-at-a-leaf)
in the general graph, with \(q\) the degree in \(H\). Now \(J\)
denotes sevens with three independent high neighbours and no
others, \(O\) all vertices of degree at least eight and sevens
with \(q\ge3\) outside \(J\), and \(o(y)\) counts sides in \(O\).
Let \(K\) be the union of components of \(H\) meeting \(O\).
The resulting inequality is
\[
 24 \le
 \sum_{y\in J\cap K}(1+o(y)/2)
  +\sum_{y\in O,\ q(y)\ge2}\min\{5,12-\deg(y)+q(y),12-2q(y)\}.
\]
Indeed a component outside \(K\) containing a triangle consists
of just that triangle. It already gives no terms in the branch
sum. Every other component outside \(K\) is triangle-free and
consists of sevens. Use the right side of (1) on each such
component in place of its branch terms, counting only its own
cycles. The preceding argument bounds that right side by zero.

Two points justify combining the bounds. First, in the
[initial accounting](KEMPE_FORK.md#paying-at-a-five) the only
budgets shared between high vertices are those at fives. With
fewer than five high neighbours the middle positions and edge
debits together cost at most the available charge even before
the \(g/2\) reservations. A five with all neighbours high has
its entire link in one component. Thus the full debits and
\(2F\) correction in (1) can be used on the omitted components
while retaining the original branch sum on the rest. The
constant 24 is used just once, globally.

Second, every high neighbour of a vertex in an omitted
component is in that same component. The branch and path
words, cycle neighbours and high vertices added from links of
the centres, including \(D\) at the compulsory branch, are
therefore sevens there. The calculations require no restriction
on a more distant high vertex. A test forcing a neighbour of
a low tip to be high for \(\beta\) uses only that it is high.
The private marks and single-error tests still refer to the
entire least counterexample. In particular this argument never
applies a minimality assertion to the component itself.
If \(O\) is empty the displayed right side vanishes. This gives
the stated alternative.

## Verifying the local facts

The [checker](replay/check_kempe_bridge.py) regenerates the 202
oriented sides at members of \(A\) with both tips low, including
the middle tests used above. Use the
[two-star disks](KEMPE_PENTAGON.md#the-local-exclusions)
with [all subsets of paired intervals](KEMPE_MIXED.md#checking-full-interval-support).
A complete ranking excludes all exterior colourings. Otherwise
each edge at either original centre requires a surviving
state with that single error by edge contraction. A missing state for any such edge
suffices. Exterior walks can have repeated vertices. Extra
deletions of degree \(D\) with \(l\) earlier contacts and \(j\)
neighbours in the new block give paths of length \(D-l-j-1\).

In ten-cycle masks, 7 retains a position, 4 denotes a private
five, and 5 and 6 delete low positions at those degrees. At
specified positions we allow a five to be recorded as six by
[lengthening a positive path](KEMPE_FRINGE.md#lengthening-an-exterior-path).

### A receipt at one six

For fact 1 write the side at \(Z\) from \(d\) to \(a\) after
\(y\). It has one of the forms
\[
                      557u7a,\qquad d7u755 ,
                       \qquad u\in\{5,6\}.
\]
In the first form with \(a=5\), the two stars at \(Z,y\) give
mask \(5576757676\). The sixes at \(u,b\) allow true fives.
Delete the remaining neighbour of \(d\) as low. Its contacts
are positions \(9,0,1\) by the second rings, with path length
two covering one. This forces \(\beta\ge1\).

For the second form \(a=5\). Use centres \(X,y\) with ten-cycle
\(x,T,c,d,Z\), where \(x=(a,t_1,t_2,t_3,t_4,b)\) is a positive
side at \(X\). Both orders of \(c,d\) are used. The checker
covers the possibilities for \(x\) by
\[
 \begin{gathered}
 557775,\ 577756,\ 577755,\ 555776,\ 567775,\ 577566,\ 556666,\\
 546676,\ 546766 .
 \end{gathered}
\]
Keep the two tips exact. Only \(t_2,t_3,t_4\) may be lengthened.
Delete \(Z\) and the other five \(v\) of the pair at \(Z\)
by the [pair rule](KEMPE_FORK.md#extra-information-from-the-middle-edge).
Their contacts on the two stars are \(y,d,a\) and \(a,t_1\)
respectively, counting only deleted positions. Only \(t_1\)
among the four can lose an endpoint.

For the last two words also delete the outside tip of \(vt_1\)
other than \(a\). This vertex is low by privacy and a six
because it and the five \(a\) are nonconsecutive on the private
five's link, by the [charge comparison](KEMPE_CHARGE.md#the-charge-and-the-comparison).
The contacts are \(t_1,t_2\) and the new deletion \(v\).
Indeed the [three consecutive deletions](KEMPE_PENTAGON.md#a-six-at-c)
apply with \(X,y\) as the two centres. The second ring at \(X\)
gives \(t_1,t_2\). A contact with \(y\) would give an induced
quadrilateral, and one with an exclusive neighbour of \(y\)
would give a pentagon requiring a common tip adjacent to this
outside vertex. Neither \(a\) nor \(b\) qualifies. These tests
exclude the second form.

There remains \(a=6\) in the first form, with \(d=5,c=6\).
It suffices to exclude a share of at least one, or \(b=5\)
with \(t_4\) high since this is necessary for a cycle at \(b\).
Use the same centres \(X,y\), now with masks for \(x\)
\[
      665775,\ 657755,\ 677556,\ 675566,\ 666655,\ 657756,\ 655666 .
\]
Delete \(Z\) and the other five of its pair, which now touches
\(d\), by the [opposite-tip construction](KEMPE_CYCLE.md#two-sixes-in-the-pair).
The earlier contacts are \(y,d,a\) and \(d\) respectively.
All four internal positions of \(x\) now allow lengthening.
These exclusions finish fact 1.

### The outside allowance at an isolated branch

For fact 2 use the [isolated branch tests](KEMPE_CYCLE.md#an-isolated-branch-on-a-mixed-cycle).
They give the assertion except for \(h=2\) and the marked
side \(664575\) at \(Z\). Suppose \(T\in A\) contributes at
least one, and read its side from \(c\) to \(b\). As in those
tests there are 14 possible degree words. Take centres \(Z,y\)
on the ten-cycle \(6655757b76\), with the mark read as five.
Delete \(T\), whose earlier contacts are \(b,y,c\). Its four
positions from \(b\) to \(c\) have earlier contact counts
\(2,1,1,2\), including \(T\). Indeed the second ring at \(y\)
gives the contacts with its link. A coincidence or edge between
exclusive positions of \(Z,T\) would give an induced quadrilateral
or pentagon through \(Z,y,T\). No apex can be adjacent to all
three, since neither common tip of \(y,Z\) touches \(T\).
The four positions induce a path on the link of \(T\).
Delete the low positions at their actual degrees. Every test
gives a complete ranking, proving fact 2.

### The remaining assignment at a compulsory branch

For fact 3 the [test at a five](KEMPE_PENTAGON.md#a-five-at-c)
already gives the displayed link of \(L\) and the required
bounds at \(D,V\). It remains to exclude \(W\in A\) with a
positive share when \(W=7\). The tips are \(V=6,c=5\) and
\(c\) is shared, so \(W\) needs another five. Its four other
positions contain at most one seven. Use centres \(W,L\) and
mask \(6\,t\,57576\) with \(t\) any permutation of \(5,6,6,7\).
The final four positions are \(y,b,D,U\). Delete \(D,z\)
together. Their earlier contacts are \(L,b,U\) and \(b\)
respectively, by the same opposite-tip argument as in the
test at \(V\). Neither common tip \(V,c\) touches \(b\), so
the pentagon argument again excludes any extra contact of
\(z\) with an exclusive neighbour of \(W\). Both new paths
have length two. None of the four positions in \(t\) loses
an endpoint and any additional five may be recorded as six.
These exclusions prove fact 3.

### A receipt beside an extension

For fact 4 orient the extension at \(a\). The tips of \(yZ\)
are \(a=5,d=6\). At \(Z\in J_0\) the six must be the singleton.
Write the link of \(Z\) as
\[
                       y,d,U,k,V,e,a ,
\]
where \(U\in A\) sends a positive assignment to \(Z\),
\(k=5,6\) and \(e=5\). Use centres \(Z,y\) and ten-cycle
\(67k7557576\). The [pair deletion](KEMPE_CONTINUATION.md#the-two-consecutive-deletions)
at \(a\) removes \(X\) and the five \(t\) beyond \(a\)
on its link. Next delete \(U\), whose contacts are \(d,Z,k\).
As in the [three-centre tests](KEMPE_CONTINUATION.md#adding-the-middle-neighbour)
at a six, its four positions between \(d\) and \(k\) have earlier
contact counts \(2,1,1,2\), including \(U\). In particular there
is no edge across the six \(d\) to an exclusive neighbour of \(y\).

To check the extra deletion \(t\), its only contacts on the link
of \(Z\) are \(e,a\) by the second ring. An edge \(Ut\) gives
an induced quadrilateral through \(Z,a\). A contact of \(t\)
with one of the four new positions gives an induced pentagon
through \(U,Z,a,t\). Its apex must be a common tip of \(U,Z\)
adjacent to \(a\), impossible for \(d,k\). Thus the earlier
counts stand. Delete the low positions at actual degrees in all
34 positive degree words at \(U\) starting from a six. Every
case is excluded.

### A middle assignment of two

For fact 5 orient the extension at \(b\). As in fact 3,
\(z\) touches \(D\) and so cannot be private to \(X\).
The checker finds only \(546755\) on the link of \(X\)
from \(a\) to \(b\) for \(m=2\) with this restriction.
Thus the five immediately beyond \(a\) is private. The
next position beyond \(a\) on the \(Z\) side touches this
five since \(a\) is five. It must be low.

If \(Z\in J\), the two other highs on its link are therefore
in positions 1 and 3, numbering \(d\) as zero and \(a\) as
five. Use centres \(Z,y\) with the ten-cycle \(67k7t57575\)
for \(k,t\in\{5,6\}\). Apply the
[three-centre construction](KEMPE_TRANSFER.md#adding-the-middle-neighbour)
at \(X\) with degree word \(556755\), keeping the cross-edge
between the neighbours beyond the five \(a\). All four cases
give exclusions. This proves fact 5 and finishes the proof.
\(\square\)

## Replay and remaining charge

Run with CPython 3.12.3 and g++ 13.3.0 from the repository root.

~~~sh
OMP_NUM_THREADS=4 python3 -B research/combinatorics/replay/check_kempe_bridge.py
~~~

| Tests | Complete ranking | Missing required error | Maximum walk | Maximum ranking sweeps |
|---|---:|---:|---:|---:|
| Side at a singleton five | 7 | 11 | 15 | 5 |
| Side at a singleton six | 3 | 4 | 16 | 6 |
| Force the edge debit | 0 | 1 | 15 | — |
| Isolated branch | 14 | 0 | 17 | 4 |
| Compulsory branch | 4 | 8 | 16 | 7 |
| Extension | 25 | 9 | 17 | 5 |
| Assignment of two | 2 | 2 | 16 | 4 |

The internal calculation covers 35 positive degree words at a
singleton five and 17 relevant degree words at a singleton six
in fact 1. This proof excludes a particular form of a least
counterexample. It does not prove a colouring theorem for
arbitrary graphs with this degree restriction by induction,
since contractions need not preserve the restriction. High
triangles and degrees above seven remain open for the general
charge argument.
