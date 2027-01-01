# Middle assignments and five-cycles of sevens

Consider a least counterexample completed to a simple sphere
triangulation. Let \(H\) be induced by the vertices of degree at
least seven, called high vertices. Throughout this argument assume
**every high vertex has degree seven and \(H\) is triangle-free**.
The [branch bound](KEMPE_FORK.md) leaves up to two units for
each five surrounded by high vertices and up to \(3/2\) at a
positive middle assignment. The next bound uses a deficit at a
neighbouring branch and counts separately the two ends of each
edge around such a five.

## The remaining assignments

Write \(A\) for the vertices of \(H\) with at most two high
neighbours and \(J\) for those with three. These exhaust \(H\)
by independence on a seven-cycle. At \(y\in J\) write its link as
\[
                        Z,\ a,\ X,\ b,\ T,\ c,\ d ,
\]
where \(Z,X,T\) are high and \(h(y)\) counts the sixes among
\(c,d\). Call \(X\) the middle neighbour and \(Z,T\) the sides.
A positive middle assignment means \(X\in A\) and
\(p(X,y)>0\) under the [path division](KEMPE_PATHS.md#the-division-at-a-seven).

Let \(\mathcal F\) consist of fives with all five neighbours high.
Write \(F=|\mathcal F|\), let \(C_f\) be the link cycle of such a
five and put \(\alpha_f=|C_f\cap A|\). Partition the vertices of
\(J\) with a positive middle assignment as follows.

* Count by \(I\) those lying on at least one \(C_f\).
* Of the others, select those with \(a,b\) both fives and with
  another five immediately beyond at least one of them on the
  link of \(X\), going away from \(y\). Denote this set by \(E\).
* Let \(S\) consist of the rest and put \(P=\sum_{y\in S}p(X,y)\),
  using the middle neighbour of each \(y\).

**Theorem (Branch deficits and five-cycles).**
Every middle assignment above one goes to \(E\). Under the stated
hypotheses
\[
 \begin{split}
 24 &\le P+\frac I2+
       \sum_{f\in\mathcal F}\left(2-\max\{1,\alpha_f/2\}\right)\\
    &\le |S|+I/2+F, \\
 |V(H)| &\ge 36+F+\tfrac32|E|.
 \end{split}                                                     \tag{1}
\]
In particular when \(F=0\) there must be at least 24 positive
middle assignments outside \(E\), even if there are arbitrarily
many assignments above one.

**Proof.**
Use the [branch calculation](KEMPE_FORK.md#the-reduced-sum).
At a seven put \(W=k+r-2\), with \(k\) its number of five-neighbours
and \(r\) the number private to it, meaning it is their only high
neighbour. Debit a full unit in \(\lambda\) for each five flanked
by two highs on its link, even for a five in \(\mathcal F\).
Put \(B=W-\lambda\). This leaves \(B\) unchanged at \(A\), where
the assigned amounts \(p\) sum to \(B\) except at isolated
sevens, which have negative charge. At \(y\in J\), \(B(y)=-h(y)\).

For a high edge \(uv\), count a five-tip with link \(u,v,i,j,k'\)
in \(\beta(uv)\) if \(i,k'\) are low and \(j\) high, and in
\(g(uv)\) if \(i,k'\) are high. On \(AA\) write
\[
 D(uv)=\beta(uv)-p(u,v)-p(v,u)\ge g(uv)/2
\]
by the [two-link inequality](KEMPE_PATHS.md#the-division-at-a-seven).
At \(y\in J\) put
\[
 C(y)=-h(y)+\sum_{x\sim y,\ x\in A}\big(p(x,y)-\beta(xy)\big).
\]
The full debits and all \(\beta\)'s together use at most the
[available charge at each five](KEMPE_PATHS.md#paying-once-at-each-five)
except at \(f\in\mathcal F\), where they use five units for
three available. Thus
\[
 24 \le 2F-\sum_{AA}D+\sum_{y\in J} C(y)-\sum_{JJ}\beta .        \tag{2}
\]
For \(X\in A\), \(\beta(Xy)=0\) since the next position beyond
either tip on the \(y\) side is high. The two sides in \(C(y)\)
together contribute at most \(h(y)\) by the
[ordinary side bound](KEMPE_FORK.md#ordinary-side-bound).

By the path bound an assignment above one requires \(a,b\) and
both next neighbours on the \(X\) side to be fives. Neither
singleton can then be in \(\mathcal F\), and \(c,d\) already
see one another. This proves the assertion about \(E\). If \(y\)
is counted by \(I\), a singleton belongs to \(\mathcal F\), so
\(g(Xy)\ge1\). The [middle bound](KEMPE_FORK.md#verifying-the-local-statements)
\(p(X,y)+g(Xy)/2\le1\) for assignments at most one gives
\(p(X,y)\le1/2\).

## Deficits beside a selected assignment

Take \(y\in E\) and reflect if necessary so that the next
neighbour \(z\) beyond \(b\) on the link of \(X\) is a five.
The local tests below give three facts.

1. If \(c\) is a five, \(T\in J\) lies on no \(C_f\), has
   \(C(T)\le-1\), and its only high neighbour flanked by two
   fives on its link is \(y\).
2. If \(c\) is a six and \(T\in A\), then \(p(T,y)\le0\).
3. If \(c\) is a six, \(d\) a five and \(Z\in A\), then
   \(p(Z,y)\le0\).

Thus at the \(b\) end the side contributes at most zero and
one unit is available, either from \(C(T)\) or from the six
at \(c\). Apply both ends if both have the required next five.
This suffices since \(p(X,y)\le2\). Otherwise \(p(X,y)\le1\).
The other side is covered by the six at \(d\) when present,
since a share above one would need two five-tips. If \(d\) is
a five, use fact 3 when \(c\) is a six. When both are fives,
the individual ordinary side bound at \(h=0\) gives zero.

Only \(y\) can use the deficit at \(T\) in fact 1. Any demand
on \(T\) by this rule needs two five-tips on the demanding
edge. Moreover \(T\) cannot be selected since \(y\notin A\).
Consequently the selected vertices together with the vertices
whose deficits they use have total \(C\) at most zero. If any
of the latter belong to \(S\), retaining their positive shares
in \(P\) only weakens the bound.

## Counting on each five-cycle

At a branch \(y\) on a cycle \(C_f\) allow \(h(y)/2\) for
each side. Each side \(Z\in A\) satisfies
\[
          p(Z,y)-\beta(Zy)+g(Zy)/2\le h(y)/2 .
\]
Indeed the only exception in the ordinary side bound would be
\(557645\) read from \(d\) to \(a\) at \(Z\), where 4 marks a
private five. Then \(a\) touches that five, so \(b=f\). But
\(d,a,b\) are now fives and \(X\) is a seven. The
[private flank test](KEMPE_FORK.md#extra-information-from-the-middle-edge)
applies to the centres \(Z,y\) with mask \(5777557577\).
Its outside neighbour at \(a\) is low since it touches the
private five. The two tests exclude this. A side in \(J\)
contributes zero before any \(JJ\) debit.

Write \(C_f=(x_i)_{i\bmod 5}\). Around \(x_i\) the link is
\[
             x_{i-1}, f,x_{i+1},t_{i+1},v_i,u_i,t_i ,
\]
where \(t_i\) is the outside tip of \(x_{i-1}x_i\), necessarily
low. At \(x_i\in A\) mark both incident cycle edges. At
\(x_i\in J\) exactly one of \(u_i,v_i\) is high. Mark the
**side** edge, the one at the end with two consecutive lows.
The other edge is the middle edge. The following savings in
(2) are in addition to allowing up to \(I/2\) at the middle
edges.

* An edge marked at both ends saves at least half. For \(AA\)
  use \(D\ge g/2\), and for \(AJ\) use the side bound above.
  The tip \(f\) supplies a count in \(g\) in either case.
* On \(JJ\) each marking already saves the unused \(h/2\)
  of that side. With **two** marks the total saving is at
  least one. Indeed if the outside tip is a six, both ends
  have \(h\ge1\). For a five-tip its two outside flanks are
  low. If both are sixes we again have \(h\ge1\) at both
  ends. Otherwise the outer-tip tests below force a high
  neighbour between the flanks on the tip's link. Use one
  unit of \(\beta\) on this edge.

These savings use disjoint allowances. A side at \(y\) belongs
to at most one such cycle since its tip in the pair \(c,d\)
has a low neighbour. An edge on two cycles has both tips in
\(\mathcal F\), so both endpoints are branches and the edge
is middle at both ends. Neither end marks it.

With \(5+\alpha_f\) marks at least \(\alpha_f\) edges are
doubly marked. This saves at least \(\alpha_f/2\). To see a
saving of at least one even when \(\alpha_f\) is small, two
doubly marked edges or one doubly marked \(JJ\) edge suffice.
Only two possibilities remain.

* With no double mark all five vertices are branches marking
  in one direction. At least two of the \(t_i\) are sixes.
  Otherwise four are fives and some rotation gives fives at
  \(t_0,t_1,t_3\), excluded below. Each six contributes at
  least half at its marking end.
* With exactly one double mark on an edge meeting \(A\),
  \(\alpha_f=1\) and every edge is marked. The other four
  vertices are branches marking in the same direction.
  Choose \(x_3\in A\) and have each branch mark towards its
  predecessor. To avoid saving another half we need
  \(h(x_0)=h(x_1)=h(x_2)=0\). Then \(t_i,u_i\) are fives
  for \(i=0,1,2\), and \(t_3,u_3,v_3,t_4\) are low.
  The second five-cycle test excludes this.

This proves the first inequality of (1). The second follows
from the definition of \(S\).

Finally put \(\alpha=\sum_f\alpha_f\). A member of \(A\) on
a cycle has both its high neighbours on that cycle and can
lie on just one such cycle. Its two high neighbours have only
one intervening position on its seven-link. A branch lies on
at most two cycles, and on just one if counted by \(I\), since
both cycles would use its middle edge. Thus \(I\le2\alpha\)
and there are at least \((5F-\alpha+I)/2\) branches on cycles.
Senders to \(S\cup E\) lie off the cycles and number at least
\((|S|+|E|)/2\). Adding the disjoint counts gives
\[
 |V(H)|\ge \tfrac32(|E|+|S|)+\tfrac12(5F+\alpha+I)
 \ge \tfrac32|E|+F+\tfrac32(|S|+I/2+F).
\]
It remains to justify the local exclusions.

## The local exclusions

Use the [full interval ranking](KEMPE_MIXED.md#checking-full-interval-support)
on the exterior walk after deleting a connected patch. A complete
ranking excludes every exterior colouring. Otherwise for each
edge at an original centre some surviving state must admit a
filling with just that error, by the
[rank-four incidence](KEMPE_CHARGE.md#the-charge-and-the-comparison).
The [checker](replay/check_kempe_pentagon.py) uses the centre and
all five neighbours in a wheel, or both centres in a two-star
test. These are all interior vertices before any extra deletions.
One missing witness suffices. Repetitions on the final walk are
allowed by the [interval argument](KEMPE_CHAIN.md#testing-the-exterior).

A mask uses 5 and 6 for deletions at those degrees, and 7 for
a position retained unless specifically deleted later. For a
newly deleted vertex of degree \(D\) with \(l\) previously
deleted contacts and \(m\) neighbours deleted in its block,
the remaining contacts make a path of \(D-l-m-1\) edges.
The checker verifies the final degree of every new deletion.
We can use 6 for a five when the true path has at least one
edge, by [lengthening it](KEMPE_FRINGE.md#lengthening-an-exterior-path).
The added vertex avoids the old endpoints and their deleted
neighbour, preserving any required error at an original centre.

In a wheel delete a five and its entire link. Use its
[simple second ring](KEMPE_FIVE.md#the-degrees-of-the-five-neighbours).
This ring is induced as well. If the ends of a chord have a
shared link contact, the induced link of that contact makes
them consecutive. For disjoint contact sets, adjacent contacts
would give an induced quadrilateral with the chord. Otherwise
the chord, a contact at either end and the centre make an
induced pentagon. Its [compulsory apex](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
would be a shared link contact. This proves that the indicated
contacts suffice for block deletion on the second ring.

For adjacent seven centres use the
[ten-cycle of their two stars](KEMPE_MIXED.md#tests-at-one-edge),
with common tips at positions 0 and 5. We give details of the
additional contacts below.

### A five at c

For fact 1 put \(L=T\). The link of \(b\) is \(X,y,L,D,z\).
Use the wheel at \(b\), numbering from the outside tip of \(zX\).
Delete \(a,c\) at positions 3 and 6. This excludes both low
degrees for \(D\). With \(D\) a seven, write
\[
  L=[y,b,D,U,V,W,c],\qquad D=[L,b,z,P',Q',S',U].
\]
Positions 7 through 12 are \(W,V,U,S',Q',P'\). With the same
two deletions the following additional masks are excluded.
* \(U=5\), \(W=5\), \((V,U)=(5,6)\), or \(W=V=U=6\).
* \(U=6\) and any permutation of \(5,6,7\) on \(S',Q',P'\).

Here and below a degree equality uses a vertex as its label.
Since \(U\) is low by triangle-freeness, \(U=6\) and one of
\(V,W\) is high with the other a six. Thus \(L\in J\).
If \(D\in A\), at most one of \(S',Q',P'\) is high, so the
second tests exclude any five there. A five recorded as a six
has at most one prior contact and two newly deleted neighbours,
or at \(P'\) two prior contacts and at most one newly deleted
neighbour. Hence lengthening is valid. The only fives at \(D\)
are now \(b,z\), both also adjacent to \(X\). This gives
\(p(D,L)\le0\).

If \(W\) is high, \(B(L)=-2\). A share from \(W\in A\)
is at most one since \(V\) is a six. If \(V\) is high,
\(B(L)=-1\). A positive share from \(V\in A\) would require
at least two fives among its four positions away from \(L\)
and the two common sixes. One five, even private, gives
\(B(V)\le0\), and neither exceptional split gives a positive
share then.

To exclude two fives use the centres \(V,L\) and mask
\[
                          6\,t\,65757 ,
\]
where \(t\) runs through the permutations of \(5,5,6,7\).
The \(L\) side after the second six \(W\) is \(c,y,b,D\).
Delete \(z,D\) together with lengths two each. Indeed \(D\)
has earlier contacts \(L,b,U\), and \(z\) sees just \(b,D\)
on the link of \(L\) by the second ring. An edge to \(V\)
would give an induced quadrilateral through \(b,L\). An edge
to an exclusive neighbour of \(V\) gives an induced pentagon
through \(b,L,V\) whose apex must be a common tip adjacent
to \(b\). Neither \(U\) nor \(W\) qualifies. Thus \(z\)
has just one earlier contact \(b\). The block does not shorten
any path at \(t\), so any further five can be recorded as six.

This proves \(C(L)\le-1\) in both cases. Its only fives \(b,c\)
touch \(z,d\) respectively, and only \(y\) has both as tips.
This finishes fact 1.

### A six at c

For fact 2 suppose \(T\in A\) pays a positive share. Use
centres \(T,y\) with mask
\[
                          6\,t\,57576 .
\]
The tips are \(c,b\) and the last four positions are \(X,a,Z,d\).
The final 6 allows either low degree at \(d\). There must be a
five in the four positions \(t\), since \(b\) is shared. At most
one of the four is high. Delete \(z,X\) as in the
[branch test](KEMPE_FORK.md#extra-information-from-the-middle-edge).
The contacts of \(z\) on the ten-cycle are the last position
of \(t\), \(b\) and \(X\).

* If the last position of \(t\) is not a five, use every
  permutation of \(5,6,6,7\) ending in 6 or 7.
* If the last position is a five and there is another, end
  in 5 and use every permutation of \(5,6,7\) before it.

Only the last position of \(t\) can lose an endpoint to this
block, and a five there is kept exact. In the remaining case
the last position \(e\) is the only five in \(t\), so must be
private to give a positive share. The preceding position \(s\)
is then a six. Use \(t=6765\) or \(7665\), allowing a six to
be retained. Delete also the outside tip \(u\) of \(se\),
low since \(e\) is private. The three consecutive deletions
\(u,z,X\) have path lengths one or two, zero and two.
Use two at \(u\). Indeed \(u\) sees only \(s,e\) on the link
of \(T\). An edge \(uy\) would give an induced quadrilateral
through \(e,T\). A contact with an exclusive neighbour of \(y\)
would give an induced pentagon through \(e,T,y\) whose apex
would be a common tip adjacent to \(u\), impossible. Thus
these are all its earlier contacts. The tests exclude all
these possibilities.

For fact 3 use centres \(Z,y\), mask \(5\,t\,57576\) with
every permutation of \(5,6,6,7\) on \(t\). Now the tips are
\(d,a\) and the last four positions are \(X,b,T,c\).
A positive share needs another five since both tips are
shared. Delete \(X,z\) with lengths two each. The vertex
\(z\) sees \(X,b\) on the link of \(y\). It misses \(Z\)
by the induced quadrilateral test through \(b,y\). A contact
with an exclusive neighbour of \(Z\) would force a pentagon
apex adjacent to \(b,y,Z\), impossible since neither \(a\)
nor \(d\) sees \(b\). Thus \(z\) sees only \(b\) among
earlier deletions and \(X\) sees \(y,a,b\). No path in
\(t\) loses an endpoint. This proves facts 2 and 3.

### Tests on the five-cycle

For the doubly marked \(JJ\) edge with outside five-tip,
use the two endpoints as centres. Put the outside tip at 0
and \(f\) at 5. Use \(557675767v\) with \(v=5,6\), choosing
the orientation with a five at 1. Positions 3 and 7 are
the other low tips of cycle edges, recorded as sixes. Delete
the outside neighbour of position 0 as low. Its only contacts
on the ten-cycle are \(9,0,1\) by the two second rings.
Use path length two, covering one by lengthening. This forces
the high neighbour used for \(\beta\).

For the remaining tests take the wheel at \(f\), indexing
the second ring by the five triples \(t_i,u_i,v_i\). Use
\[
                   577577777577777,\qquad 557557777666677 .
\]
The first excludes the three specified five-tips. The second
uses just \(t_0,u_0,t_1,u_1\) and the four low positions at
\(x_3\). On that block the tips at the ends have two earlier
contacts and one newly deleted neighbour. The interior two
have one earlier contact and two newly deleted neighbours.
Thus every five there allows lengthening. These exclusions
complete the proof. \(\square\)

## Replay and remaining charge

Run from the root with CPython 3.12.3 and g++ 13.3.0.

~~~sh
OMP_NUM_THREADS=5 python3 -B research/combinatorics/replay/check_kempe_pentagon.py
~~~

| Tests | Complete ranking | Missing required error | Maximum walk |
|---|---:|---:|---:|
| Force \(D\) | 0 | 2 | 12 |
| Link of \(L\) | 1 | 3 | 15 |
| Link of \(D\) | 0 | 6 | 15 |
| Link of \(V\) | 12 | 0 | 15 |
| Side \(T\) | 0 | 17 | 16 |
| Side \(Z\) | 5 | 7 | 15 |
| Wheel at \(f\) | 1 | 1 | 18 |
| Outside tip | 0 | 2 | 15 |

All 57 tests use generated disks. The [interval solver](replay/check_kempe_subsets.cpp)
needs at most six sweeps for the complete rankings. The internal
calculation leaves the residual assignments in \(S\), the smaller
assignments on cycles and the remaining allowance at each cycle.
The argument assumes away high triangles and higher degrees.
