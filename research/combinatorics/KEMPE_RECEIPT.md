# A middle receipt through a six at the sender

Consider the [continuation of half-units](KEMPE_CONTINUATION.md#continuing-the-amounts)
between branching sevens. A path using a singleton six at its
sender must be on its first step. If it reaches the middle edge
at the next branch, the sender's other tip and its companion are
both fives. With one six in the receiving pair we use these fives
to restrict one side. With two sixes we test the two sides together.

## The local inequality

Work in a least counterexample completed to a simple sphere
triangulation. Let \(H\) be induced by the vertices of degree at
least seven, called high vertices. Suppose **all high vertices
are sevens and \(H\) is triangle-free**. Their high neighbours are
independent on their links. Thus every high vertex belongs to
\(A\), with at most two high neighbours, or to \(J\), with three.

At \(y\in J\) write the link as
\[
                          Z,\ a,\ X,\ b,\ T,\ c,\ d .
\]
Here \(X\) is the high neighbour in the middle and \(Z,T\) the
two high neighbours on the sides. The singletons \(a,b\) and
the pair \(c,d\) have degrees five or six. Write \(h(y)\) for
the number of sixes among \(c,d\) and \(J_i=\{v\in J:h(v)=i\}\).
We write \(a=5\), for instance, to specify the degree at \(a\).

Use the [signed assignments](KEMPE_PATHS.md#the-division-at-a-seven)
\(p(v,y)\) from \(v\in A\) to a high neighbour \(y\).
Count in \(\beta(vy)\) the degree-five tips of \(vy\) with cyclic
link \(v,y,i,j,k\) where \(i,k\) are low and \(j\) is high.
For a side \(v\) at \(y\), set
\[
 B(v,y)=
 \begin{cases}
 p(v,y)-\beta(vy)&v\in A,\\
 1/2&v\in J_0,\ y\text{ a side at }v,\ \beta(vy)=0,\\
 0&\text{otherwise}.
 \end{cases}
\]
This allows up to a half on each side from a branch in \(J_0\),
using a positive \(\beta\) on that edge to pay the half first.
There is no reverse use from \(y\) when \(h(y)\ge1\).

**Theorem (A middle receipt through a six).** Suppose \(h=h(y)\ge1\),
\(a=5,b=6\), and the link at \(X\) is
\[
                         y,\ b,\ U,\ k,\ V,\ e,\ a
\]
with \(U,V\) high, \(k\) low and \(e=5\). In particular \(X\in J_0\)
and \(y\) is a side at \(X\). Assume \(U\in A\) and \(p(U,X)>0\).
Then
\[
                     B(Z,y)+B(T,y)+1/2\le h.                      \tag{1}
\]
For \(h=1\) we have \(B(Z,y)\le0\). For \(h=2\) the conclusion
(1) holds without any assumption on the assignment from \(U\)
or its membership in \(A\).

**Proof.** By the [ordinary side bound](KEMPE_FORK.md#ordinary-side-bound),
each side costs at most \(h/2\) except possibly at \(h=1\) with
a five at its singleton. Thus \(B(T,y)\le h/2\) throughout since
\(b=6\). At \(h=1\) it suffices to show \(B(Z,y)\le0\). At
\(h=2\), since costs are half-integral, we need only exclude
\(B(Z,y)=B(T,y)=1\).

## Neighbourhoods and tests

Write \(s=(d,s_1,s_2,s_3,s_4,a)\) for the link of \(Z\) with \(y\)
omitted. In particular the five \(a\) has cyclic link
\[
                           y,\ Z,\ s_4,\ e,\ X .
\]
The [checker](replay/check_kempe_receipt.py) regenerates the
[marked sides](KEMPE_PATHS.md#local-verification) at members
of \(A\), using the 202 with low tips. Use 7 for a high vertex
and 4 for a private five, meaning one with its centre as its
only high neighbour. Read marks as fives for the geometry.

Start with [two stars](KEMPE_CHAIN.md#testing-the-exterior).
Delete their centres and the low letters of their ten-cycle.
Each deleted letter of degree \(D\) gives a path of \(D-4\) edges,
or \(D-5\) at a common tip. On further deletion a vertex of
degree \(D\) with \(l\) earlier deleted contacts and \(m\) neighbours
deleted in its block gives a path of \(D-l-m-1\) edges.
In each test use [all subsets of paired intervals](KEMPE_MIXED.md#checking-full-interval-support).
A complete ranking excludes the disk. Otherwise require, at
every edge incident with one of the original two centres, a
filling with just that error on some unranked state. This is
necessary by [contraction](KEMPE_CHAIN.md#testing-the-exterior).
The tests allow repeated vertices on the exposed walk.

We use the [three-centre observation](KEMPE_TRANSFER.md#adding-the-middle-neighbour)
in both cases. For high vertices \(P,Q,R\) in order on a
two-edge path, call the four neighbours of \(P\) outside the
closed star of \(Q\) its exclusive positions, and similarly for
\(R\). Exclusive positions at opposite ends cannot coincide,
since this gives an induced quadrilateral through \(P,Q,R\).
An edge between them gives an induced pentagon through these
centres. Its [compulsory apex](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
must be a common neighbour of all three. Such a neighbour must
lie between \(P,R\) on the induced link of \(Q\), and the edge can
occur only when that intervening position is a five.

## One six in the pair

### Excluding a five at \(s_4\)

Suppose \(s_4=5\). Read the link of \(U\), omitting \(X\), as
\(u=(b,u_1,u_2,u_3,u_4,k)\). Take every marked side with first
letter six and \(p(U,X)>0\), giving 34 degree words. For each
order of \(c,d\) start with centres \(X,y\) and ten-cycle
\[
                          b,U,k,V,e,a,Z,d,c,T .
\]
Delete \(s_4,Z\) together by the
[pair rule](KEMPE_FORK.md#extra-information-from-the-middle-edge).
Indeed \(s_4\) has contacts \(e,a,Z\) on this cycle, and
\(Z\) has earlier deleted neighbours \(a,y,d\).
Then delete \(U\) with earlier contacts \(b,X,k\), exposing the
four positions \(u_i\). Delete the low ones.

For detail, the exclusive positions of \(U\) cannot coincide
with or meet any exclusive position of \(y\) across \(X\), since
\(b=6\). This includes \(Z\). Also \(U\) misses \(s_4\), since
otherwise \(U,X,a,s_4\) form an induced quadrilateral.
An edge \(u_i s_4\) now gives the induced pentagon
\(U,X,a,s_4,u_i\). Its apex must be a common tip of \(U,X\)
adjacent to \(a\), and neither \(b\) nor \(k\) qualifies.
Thus the earlier contact counts on the four positions are
\(2,1,1,2\), with only consecutive edges among them. This
excludes all 68 cases. In particular it works for \(k=5\) with
an assignment of just a half.

### The remaining side words

If \(B(Z,y)>0\) with \(Z\in A\), take all marked sides \(s\) with
\(a=5\), \(s_4\ge6\) and \(p(Z,y)>0\). If \(Z\in J\), then
\(Z\in J_0\) and \(y\) is a side there. Of the
[two orientations](KEMPE_CONTINUATION.md#two-ends-with-a-pair-of-fives)
only \(s=557v75\) with \(v=5,6\) has \(a=5\) and \(s_4\ge6\).

Use centres \(Z,y\) and ten-cycle \(s,X,b,T,c\). Delete \(e,X\)
together by the same pair rule. Every case left has \(d=5\)
and \(s_1\) low. The remaining neighbour of \(d\) has precisely
the earlier contacts \(s_1,d,c\) by the second rings. Test it
as low on the initial two stars with a two-edge path, allowing
[lengthening from one](KEMPE_CHAIN.md#testing-the-exterior).
All these tests force the neighbour high, giving \(\beta(Zy)=1\).
This contradicts a private mark at \(s_1\) and pays any half
from \(J_0\). In the remaining marked cases at \(A\) the checker
verifies \(p(Z,y)\le1\). Hence \(B(Z,y)\le0\).

## Two sixes in the pair

For both sides to cost one we must have \(Z,T\in A\) with
\(p(Z,y),p(T,y)\ge1\). Read the link of \(T\), omitting \(y\),
as \(t=(c,t_1,t_2,t_3,t_4,b)\). The required shares with tips
\(6,5\) for \(s\) and \(6,6\) for \(t\) leave seven degree words
on each side.

Start with \(Z,y\) and ten-cycle \(s,X,b,T,c\). Delete \(T\), with
earlier contacts \(b,y,c\), then the low positions among
\(t_4,t_3,t_2,t_1\) in that order on the exposed walk. The
exclusive positions of \(Z,T\) have no coincidences or edges
between them, since \(Z,T\) have no common neighbour on the
link of \(y\). Thus the earlier contact counts are again
\(2,1,1,2\).

Finally delete \(X,e\) together. The contacts with earlier
deletions are \(a,y,b\) at \(X\) and \(a\), also \(s_4\) when
low, at \(e\). Indeed \(e\) is an exclusive position at \(X\)
across \(y\) from \(T\), and \(b=6\) excludes contacts with
the \(t_i\). This is the same pair deletion as above with its
paths unchanged by the extra star. All 49 pairs give complete
rankings. This proves (1). \(\square\)

## Replay and remaining charge

Run with CPython 3.12.3 and g++ 13.3.0 from the repository root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_receipt.py
~~~

After regenerating the sides the checker uses the
[transfer driver](replay/check_kempe_transfer.py) and the
[all-subset solver](replay/check_kempe_subsets.cpp) with four
OpenMP threads. It checks every output index and the endpoints
of each reported missing edge. The nine inconclusive pair
deletions all lead to successful tests at \(d\).

| Test | Complete ranking | Missing required error | Inconclusive | Largest rim |
|---|---:|---:|---:|---:|
| One six, five at \(s_4\) | 59 | 9 | 0 | 17 |
| One six, pair deletion | 5 | 2 | 9 | 16 |
| Low outside neighbour at \(d\) | 0 | 9 | 0 | 15 |
| Two sixes | 49 | 0 | 0 | 18 |

This internal calculation supplies a half-unit for the middle
receipt from the allowance \(h\) at the receiver. Any further
use of a deficit at that same branch needs separate accounting.
The argument assumes all high vertices are sevens and the high
graph is triangle-free.
