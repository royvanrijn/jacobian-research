# Three nonadjacent high neighbours at a seven

The [path argument](KEMPE_PATHS.md) leaves up to five units at
a seven with three high neighbours. If the three are pairwise
nonadjacent, two of the edges can be treated together. The
remaining edge can bring in two units. In that case the same
two flanking fives give information at **both** other edges.

## The reduced sum

Work in a least counterexample completed to a simple sphere
triangulation. Let \(H\) be induced by the vertices of degree at
least seven, called high vertices. Use \(d\) for full degree and
\(q\) for degree in \(H\). Partition \(H\) as follows.
* \(A\) consists of the sevens with \(q\le2\).
* \(J\) consists of the sevens with three pairwise nonadjacent
  high neighbours and no other high neighbour.
* \(O\) consists of the remaining high vertices.

The three gaps on the link of \(y\in J\) contain one, one and two
low vertices, since each gap is nonempty. Write the link as
\[
                        Z,\ a,\ X,\ b,\ T,\ c,\ d .
\]
Here \(d\) in the list denotes a vertex. The high neighbour \(X\)
between the two singletons is called the middle neighbour of \(y\).
The sides \(Z,T\) can be exchanged by reflection. Let \(o(y)\) count
how many of \(Z,T\) belong to \(O\).

**Theorem (Branching sevens with independent high neighbours).**
With this notation
\[
 24 \le
 \sum_{y\in J}\big(1+o(y)/2\big)
  +\sum_{y\in O}\min\{5,12-d(y)+q(y),12-2q(y)\}.                 \tag{1}
\]
In particular suppose all high vertices are sevens and \(H\) is
triangle-free. Then at least **24** vertices have three high
neighbours. In this case let \(F\) count fives whose neighbours are
all high, and let \(m\) count vertices of \(J\) whose middle neighbour
belongs to \(A\) and assigns a positive amount to them under the
[path division](KEMPE_PATHS.md#the-division-at-a-seven). Then
\[
                    24\le 2F+3m/2.                              \tag{2}
\]
If also \(F=0\), there must be at least sixteen such middle edges
and at least **32** high vertices in all.

**Proof.**
Use the path proof's \(k,r,W,p\). Thus \(k\) counts five-neighbours,
\(r\) counts those with a unique high neighbour, called private
fives, and \(W=k+r-2(d-6)\). With \(a(f)\) the number of high
neighbours of a five \(f\), we have
\[
      \sum_H W=24+\sum_{f:\ d(f)=5}\max(0,a(f)-2).                \tag{3}
\]
For a high edge \(uv\) and a five-tip \(f\), write its link as
\(u,v,i,j,k'\). Write \(\beta(uv)\) for the number of five-tips with
\(i,k'\) low and \(j\) high, and \(g(uv)\) for the number with
\(i,k'\) both high. These are \(b,g\) in the path proof.

## Paying at a five

Debit \(\lambda\) at a high vertex for each five between two high
vertices on its link. This means the high vertex is the middle of
three consecutive high positions in the five's link. Use one unit
for every such occurrence when \(a(f)<5\). For \(a(f)=5\) use the
following amounts on its five-cycle.
* Use one unit at each position in \(A\).
* At a position in \(J\) use one unit if either adjacent position
  belongs to \(A\), half a unit otherwise.
* Use zero at a position in \(O\).

In addition use \(\beta\) on edges of types \(AA,AJ,JJ\), reserving
\(g/2\) on edges of types \(AA,AJ\). In other words the combined
debit is
\[
       \sum_H\lambda+\sum_{AA,AJ,JJ}\beta-\sum_{AA,AJ}g/2 .
\]
It is at most the sum after 24 in (3). For \(a(f)<5\) this follows
from the [count on a five](KEMPE_PATHS.md#paying-once-at-each-five).
In particular a five used for \(\beta\) has just one adjacent
high pair and pays for no middle position.

For \(a(f)=5\), changing an \(O\) to a \(J\) cannot decrease the
net debit. It adds half a unit if there is no adjacent \(A\),
and otherwise adds one unit with at most two new half-unit
reservations. We may thus assume all five positions are in \(A,J\).
If all are of one type the net debit is \(5/2\). Otherwise let
\(t\) count positions in \(A\), \(r_0\) their runs and \(u\) the
positions in \(J\) next to \(A\). There are \(t+r_0\) edges
touching \(A\). The net debit is
\[
            (5+t+u-t-r_0)/2\le3,
\]
since one run gives \(u\le2\) and two runs give \(u\le3\).

This leaves the original \(\lambda\) unchanged at \(A,O\). Use
\(B=W-\lambda\) and the original signed shares \(p\) of \(B\)
at \(A\). As in the path proof an isolated seven has negative
charge, and on \(AA\) edges
\[
               p(u,v)+p(v,u)+g(uv)/2\le\beta(uv).
\]
Discard these nonpositive contributions. At \(O\) the remaining
charge \(B+\sum_{x\sim y,\ x\in A}p(x,y)\) has exactly the bound
used in (1), by the [upper bounds at the remaining vertices](KEMPE_PATHS.md#how-much-can-reach-a-vertex-in-d).
For \(y\in J\) put
\[
 R(x,y)=
 \begin{cases}
 p(x,y)+g(xy)/2-\beta(xy)&x\in A,\\
 0&x\notin A.
 \end{cases}
\]
We have to bound
\[
 \sum_{y\in J}\big(B(y)+R(X,y)+R(Z,y)+R(T,y)\big)
                 -\sum_{JJ}\beta.                               \tag{4}
\]

## Two side edges and the middle edge

Let \(h\) count the sixes among \(c,d\). Every low position on
the link of \(y\) has a second high neighbour, so \(r(y)=0\).
The only possible middle-position debits are at \(a,b\). Thus
\[
                  B(y)=-h+\epsilon(y),
       \qquad 0\le\epsilon(y)\le1.                               \tag{5}
\]
Here each five at \(a,b\) contributes its shortfall from one full
debit. In particular \(\epsilon=0\) if \(X\in A\), or if both
singletons have low neighbours.

We use the following local statements, proved below. Say the
middle edge is heavy if \(X\in A\) and \(p(X,y)>1\).

1. Always \(R(Z,y)+R(T,y)\le h\). Unless the middle edge is heavy,
   \(R(X,y)\le1\).
2. On a heavy middle edge the tips \(a,b\) and the next positions
   beyond them on the \(X\) side are fives. We have \(R(X,y)\le2\).
   Each side in \(A\) satisfies the following stronger bound.

   | \(h\) | 0 | 1 | 2 |
   |---|---:|---:|---:|
   | Upper bound on \(R\) | \(-1\) | 0 | \(1/2\) |

3. If the middle edge is heavy and \(h=0\), each side in \(J\),
   say \(Z\), either has \(y\) as its middle neighbour or satisfies
   \(\beta(yZ)\ge1\). If \(Z,T\) both have full degree seven and
   \(h=0\), the middle edge cannot assign two units.

For a nonheavy middle edge (5) and statement 1 give at most one
in (4). Indeed only one of \(\epsilon,R(X,y)\) can be nonzero.
For a heavy edge and \(h=1,2\), statement 2 gives at most one as
well, using zero at sides outside \(A\).

Suppose now that the middle edge is heavy and \(h=0\). Starting
from at most two, save half a unit for each side outside \(O\).
A side in \(A\) already saves a full unit. For a side \(Z\in J\)
with \(y\) not its middle neighbour use half from \(\beta(yZ)\).
Even if both endpoints use this edge, the single unit suffices.

If \(y\) is the middle neighbour of \(Z\), move half a unit from
\(y\) to \(Z\). Before this transfer \(Z\) contributes at most zero.
Its middle neighbour is outside \(A\) and its two singletons are
\(a,d\), both with low neighbours. Indeed \(a\) sees the next
five on the \(X\) side and \(d\) sees \(c\). Apply (5) and
statement 1 at \(Z\). Only its unique middle neighbour can make
this transfer to \(Z\), and \(Z\) cannot itself have a heavy
middle edge. Thus (4) is at most the first sum in (1).

When all high vertices are sevens and \(H\) is triangle-free, an
independent set on a seven-cycle has size at most three, so \(O\)
is empty. This gives \(|J|\ge24\). For (2) do a separate accounting.
Take the full unit for every middle position, including all five
around a five with all high neighbours. Omit the \(g/2\) reservations
and the \(JJ\) debits. The possible overuse in (3) is at most
\(2F\). The \(AA\) inequality still suffices and the terms on
\(AJ\) edges are now \(p-\beta\), at most \(R\). In (5) the
shortfall is zero. The two sides together pay at most \(h\), so
only a positive middle assignment can leave positive charge.
It leaves at most \(3/2\), by the heavy-edge bounds for \(h=1,2\)
and the exclusion of two units for \(h=0\). All shares are
half-integral. This proves (2). For \(F=0\), \(m\ge16\) requires
at least eight distinct members of \(A\), since each has at most
two high neighbours. This gives the stated total.

## Verifying the local statements

Use the [256 oriented sides](KEMPE_PATHS.md#replay-and-remaining-charge)
of a vertex in \(A\). A side lists its other six neighbours in
order after a specified high neighbour. A 4 marks a private five,
a 7 is high. We use degrees when constructing a disk. These sides
already include all possibilities by the path proof. The checker
recreates them and checks the middle bound in statement 1. In fact
for each common five the next vertex on the \(y\) side is high,
so \(g\) counts just the flanking highs on the \(X\) side. If
\(p>1\), the four specified positions are fives and \(g=0\).
If \(p=2\), at least one of the fives next to a tip is private.

For the side \(Z\in A\) write its word \(s\) starting at \(d\)
and ending at \(a\). The ten-cycle of the two stars at \(Z,y\)
has word
\[
             w=(s_0,s_1,s_2,s_3,s_4,s_5,X,b,T,c).
\]
Here \(s_0=d,\ s_5=a\), and these tips are low. Thus \(g(Zy)\)
counts just a five at \(a\) followed on the \(Z\) side by a high
vertex. Only \(d\) can contribute to \(\beta(Zy)\).

The [checker](replay/check_kempe_fork.py) uses the interval rankings,
single-edge errors and lengthening of positive paths from the
[two-star tests](KEMPE_CHAIN.md#testing-the-exterior). Every
exclusion is either a complete ranking using subsets of up to two
paired intervals, or a failure of a required contraction witness.
For the latter, the [rank-four incidence](KEMPE_CHARGE.md#the-charge-and-the-comparison)
on an edge at either centre is positive. Its colouring with just
this error must induce an unranked exterior word admitting such a
filling. Repeated exterior positions are allowed. A 7 in a test
mask means that the position is initially retained. A subsequent
deletion at such a position uses the degree supplied by the
hypotheses of that test.

When deleting two consecutive positions of this walk together,
let a vertex of degree \(D\) in the pair have \(l\) neighbours already
deleted. One more neighbour is its partner. Its remaining
\(D-l-1\) contacts therefore form a path of \(D-l-2\) edges. A
single deletion instead gives \(D-l-1\) edges. For the pairs
below the checker verifies adjacency on the old walk and checks
both degrees after constructing the new disk.

### Ordinary side bound

We claim \(R(Z,y)\le h/2\) except possibly for
\[
              h=1,\qquad s=557645 ,
\]
where the upper bound is one. Here \(d\) is a five and \(c\) a
six. In that case the other side contributes at most zero. This
gives statement 1 by reflection.

Generate every \(s\) with low tips and both choices of degree for
each of \(b,c\). Test when \(p+g/2\) exceeds the indicated bound.
Also test when \(d\) is a six, \(b,c\) are fives and \(p+g/2>0\),
to prove the zero bound if the opposite side has the exceptional
word. Use the same short masks and full words as in the
[path calculation](KEMPE_PATHS.md). If still needed when \(d\)
is a five and \(s_1\) low, test the outside neighbour opposite
the centres at \(d\) as low. Excluding this gives one unit of
\(\beta\), or an outright contradiction when \(s_1\) is private.
Use the two outer neighbours of a private five as in the path
proof when the original rim has length at most fifteen.

The only outstanding obligations concern the case where \(T\in A\)
has the exceptional word, read starting at \(c\) and ending at
\(b\). In particular \(T\) has degree seven. The outside tip \(v\)
of \(Tc\) is the second five of that word. Its only contacts on
the ten-cycle are \(T,c\). Indeed the second ring at \(y\) gives
just those contacts on its link. An edge from \(v\) to \(Z\) would
make an induced quadrilateral through \(T,y\). A contact with an exclusive
neighbour of \(Z\) would give an induced pentagon through
\(v,T,y,Z\) and this neighbour. Its compulsory apex by the
[short separator reductions](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
would have to be a common tip of \(Z,y\) adjacent to \(T\),
which neither \(a\) nor \(d\) is.

Delete \(v,T\) together. The pair is consecutive on the exposed walk
because \(v\) is the outside tip of \(Tc\). The only earlier deleted
contact of \(v\) is \(c\). Those of \(T\) are \(y,b,c\), since the
ten-cycle is induced. Their paths have \(5-1-2=2\) and \(7-3-2=2\)
edges respectively. The four tests give the required zero bound.

### Extra information from the middle edge

For statement 2 take \(a=b=5\) and test each side in \(A\)
exceeding the table before the \(\beta\) deduction. For statement
3 also take \(c=d=5\) and use as \(s\) every side in \(J\)
where \(y\) is not its middle neighbour. This means two
nonconsecutive highs among the four interior positions of \(s\),
excluding the pair at indices 1 and 4.

The outer neighbour \(v\) of the common five \(a\) is the next
vertex beyond \(a\) on the \(X\) side. It is a five by the heavy-edge
condition. Its contacts on the ten-cycle are exactly \(s_4,a,X\)
by the second rings at both centres. The edge \(vX\) is on the
exposed walk, since \(v\) is the outside tip of \(aX\). Delete
\(v,X\) together. At \(v\) the number of earlier deleted contacts
is \(l=1+{\bf1}_{s_4\text{ low}}\). At \(X\in A\) they are
\(y,a,b\), since the ten-cycle is induced. Hence the two paths
have \(3-l\) and \(7-3-2=2\) edges respectively.

All degree words are excluded except
\[
                5666757575,\qquad 5675757575,\qquad 5676757575 .
\]
In each word the common tip \(d\) is a five flanked by low
vertices \(s_1,c\). The test at \(d\) excludes a low outside
neighbour, forcing \(\beta(yZ)\ge1\). In the first word \(Z\in A\)
has \(p(Z,y)=-1\) by the exceptional division of negative charge
in the path proof, and \(g(yZ)=1\). Thus \(R(Z,y)\le-3/2\), enough
for statement 2 at \(h=0\). The other two words have \(Z\in J\),
so the unit of \(\beta\) gives statement 3.

Finally suppose \(h=0\), both \(Z,T\) have degree seven and
\(p(X,y)=2\). Reflect so the five next to \(b\) on the \(X\)
side is private. Use the ten-cycle for \(X,y\) starting at \(a\),
with the mask \(5777557577\). The five at
index 4 is private, index 5 is \(b\), index 6 is \(T\) of
degree seven and index 7 is \(c\) of degree five. The outside
neighbour of \(b\) is low since it touches the private five.
Its contacts with the cycle are exactly positions 4, 5 and 6.
Delete that neighbour and \(T\) together. The former has two
earlier deleted contacts and the latter three, namely \(y,b,c\).
They share one newly deleted edge. The respective path lengths
are therefore one or two, and two. Both disks fail the required
contraction test. This finishes statement 3 and the proof.
\(\square\)

## Replay and remaining charge

Run with CPython 3.12.3 and g++ 13.3.0 from the repository root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_fork.py
~~~

The earlier tests at the opposite exceptional side and at \(a\)
used the pair formula while deleting only \(v\). This gave \(v\)
degree four. The corrected tests delete its adjacent seven as
well and verify both degrees.

The calculation checks all \(3^5\) assignments around an all-high
five. It generates 167 ordinary degree words with 212 marked cases.
Shorter masks leave 59 words with 66 marked cases. In the heavy
case there are 85 words with 105 marked cases. The following
counts include the regeneration of the sides. There are no
skipped disks. All exposed walks have length at most sixteen.

| Test | Complete ranking | Missing required error | Inconclusive |
|---|---:|---:|---:|
| One centre | 11 | 16 | 63 |
| Added tips at one centre | 13 | 4 | 20 |
| Shorter masks | 5 | 13 | 277 |
| Full ten-cycle words | 2 | 0 | 57 |
| Outside neighbour at \(d\) | 19 | 29 | 0 |
| Private five | 3 | 2 | 4 |
| Opposite exceptional side, deleting \(v,T\) | 1 | 3 | 0 |
| Five forced at \(a\), deleting \(v,X\) | 62 | 20 | 3 |
| Other tip in the remaining words | 0 | 3 | 0 |
| Two-unit assignment | 0 | 2 | 0 |

An inconclusive test removes nothing. The calculation uses no
external configuration list. These internal checks leave a
positive allowance even for a triangle-free graph of sevens.
Equation (2) separates the two remaining sources in that case.
One needs to control positive middle assignments and fives
surrounded by high vertices. High triangles and higher degrees
also remain in (1).

The [five-cycle bound](KEMPE_PENTAGON.md) absorbs all middle
assignments above one in the triangle-free case of sevens and
reduces the allowance per all-high five to at most one.
Independently, [continuation through a pair of fives](KEMPE_CONTINUATION.md)
requires at least 24 branches with a six in the two-position gap
under the same hypotheses. In general the [higher leaf calculation](KEMPE_ARRIVAL.md)
drops all isolated vertices and leaves from the sum over \(O\).
