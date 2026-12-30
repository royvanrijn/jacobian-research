# Separating positive sevens on a path or cycle

The [edge transfers](KEMPE_FLOW.md) bound individual contributions by
two. Before making those transfers we can instead keep a further
part of the negative charge at shared fives. This gives a spacing
restriction, even on an arbitrarily long chain.

## The unused half units

As in the edge transfers work in a least triangulated counterexample.
Let \(H\) be induced by the vertices of degree at least seven. At
\(h\in H\) use the full degree \(d\), degree \(q\) in \(H\), number
\(k\) of five-neighbours and number \(r\) of private five-neighbours.
A private five has just one high neighbour. Use the same \(c,\ell\)
as in [the two-unit bound](KEMPE_FLOW.md#a-two-unit-bound), and put
\[
             U=k+r-2(d-6)-c-\ell .
\]

On the link of a five look for the cyclic pattern
\[
                       X,Y,6,Z,6
\]
where the three capital letters denote high vertices. Charge
\(-1/2\) to each of \(X,Y\). Let \(V\) be \(U\) with all these
corrections, **before** the two transfer rules. Such a five had
initial charge \(-1\). No vertex has already counted it in \(\ell\)
because its three high neighbours are not consecutive. Nor is it
counted in \(c\), since the isolated high neighbour has sixes on
both sides. The adjacent high pair is unique, so \(\sum_H V\ge24\).

**Theorem (Spacing on chains of sevens).**
Two adjacent sevens each of degree at most two in \(H\) cannot
both have positive \(V\). On any component \(C\) of \(H\) consisting
of sevens with maximum degree at most two,
\[
                     \sum_{h\in C} V(h)\le3\lfloor |C|/2\rfloor .
\]
Consequently if all high vertices are sevens and \(H\) has maximum
degree at most two, \(H\) has a matching of size at least eight and
at least sixteen vertices.

**Proof.**
If a seven-leaf has \(V>0\) then \(U>0\). Its neighbour, when a
seven, has \(U\le0\) by [the receiving argument](KEMPE_FLOW.md#receiving-at-a-seven)
for rule 2. Thus consider adjacent sevens \(x,y\) with \(q(x)=q(y)=2\).
Suppose both have \(U>0\).

## The two links

Use the induced ten-cycle of the two closed stars. Its vertices
\(w_0,\ldots,w_9\) are written in order with common tips \(w_0,w_5\).
The sides, including the tips, are
\[
       s=(w_0,\ldots,w_5),\qquad t=(w_5,\ldots,w_9,w_0).
\]
Each side has exactly one high letter. It can be a common tip,
in which case it is the high letter of both sides. Encode all
other positions by their exact degrees five or six.

At \(x\) let \(e\) count common fives for which the next vertex
on the \(x\) side is high and the next on the \(y\) side is low.
Each is counted in \(\ell(x)\), between \(y\) and the other high
neighbour of \(x\). Thus
\[
                    r(x)-c(x)\ge3-k(x)+e.
\]
Use the [matching on the link](KEMPE_SINGLE.md#charge-bound) and
drop a match from each odd run of at least three fives matched
at both ends, costing at most \(c(x)\) matches. Keep exactly
\(\max(0,3-k(x)+e)\) matches. The same applies at \(y\). A mark
denotes a selected private five. It is adjacent on its link to
the six used for the match and to no high vertex there. In
particular it is never a common tip.

The [checker](replay/check_kempe_chain.py) generates the two sides,
modulo reversal and exchange of centres, and all choices of marks
from distinct sixes as above. It uses the two tests below. They
leave just the word
\[
                         5657656576                              \tag{1}
\]
with no required marks. The symbol 7 here can be any high degree.

## Testing the exterior

Delete the two centres, and delete specified low vertices of the
ten-cycle. Retain the other positions, including all high vertices.
Use the [two-star construction](KEMPE_FLOW.md#receiving-at-a-seven),
with outside paths of \(D-5\) edges at deleted common tips of
degree \(D\) and \(D-4\) elsewhere. The interval lemma applies to
the resulting boundary walk even with repeated vertices.

1. Rank the boundary states by the [interval game](KEMPE_RINGS.md#a-finite-game-on-a-ring)
   using up to two intervals. A complete ranking rules out the disk.
2. If some states remain unranked, remove one edge incident with
   \(x\) or \(y\) from the filling constraints, keeping the boundary
   and all other constraints. At least one unranked state must now
   admit a filling. Indeed the [rank-four count](KEMPE_CHARGE.md#the-charge-and-the-comparison)
   on this edge is positive. Contracting the edge and pulling back
   a colouring gives an assignment with just the one error. It
   restricts to a proper colouring of the exterior, and any such
   colouring must be unranked. A single edge failing this test
   rules out the disk.

We can replace a noncommon deleted five by a six in these tests
when both original ends of its outside path remain. Insert a new
vertex on the face side of the edge between the ends, keeping that
edge, as in the [lengthening argument](KEMPE_FRINGE.md#lengthening-an-exterior-path).
The single-error assignment also extends. The new vertex can avoid
the colours of the two ends and of the deleted five, at most three
colours. The error under test is incident with a centre and is
unchanged. This is why the second test remains valid under lengthening.

To cover several words at once, keep the common tips exact and
allow every other low position to be retained or deleted, with
lengthening optional at deleted fives. Use these shorter tests
only with at least three specified fives and rim length at most
thirteen. Choose the test covering the most outstanding words,
breaking ties lexicographically with retained positions encoded
by 7. A failed test removes nothing. Once no remaining test covers
two words, test each outstanding word with its actual low degrees,
deleting all low positions.

For a marked case still open, delete also the two outside neighbours
of a mark. Both are low. If the original rim has length sixteen,
we first retain a six next to the common high, away from the mark,
reducing the length to fifteen. The checker verifies the availability
of this choice wherever it uses it. No original position is lengthened
in these marked tests.

For clarity, a tip outside an edge between the mark and a flanking
low vertex meets exactly those two vertices on that side by the
second ring argument. A further contact with a noncommon vertex on
the other side would make an induced pentagon through the mark,
the two centres, that vertex and the tip. Its compulsory apex by
the [short separator reductions](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
is a common neighbour of the centres. It must be the flanking
vertex just mentioned, and the extra contact must be next to that
common vertex on the other side. The two outside tips at this
common vertex then coincide, exactly the zero-edge path of a
common five. This accounts for every contact. A retained contact
is an end of the new path.

The two deleted tips are consecutive. With \(l\) previously
deleted contacts the new path has \(D-l-2\) edges at degree \(D\).
For \(l=2\) lengthen to two edges. For \(l=3\) check both zero and
one edge. No other lengths are needed. A mark excludes a case
only when all its tests succeed. This finishes the reduction to (1).

## Why the last pair pays for itself

In (1) each centre has three five-neighbours. Every one sees
another high vertex on the same link. Hence \(r=0\) and \(U\le1\)
at both centres.

At either common five \(f\), both neighbours beyond the centres
are sixes. Write \(z\) for the remaining neighbour of \(f\), the
unique outer position on its path of zero edges. It sees just
\(f\) and those two sixes on the ten-cycle by the second ring
argument at both centres. If \(z\) is low, delete it too. Its
new path has \(d(z)-4\) edges, so test two edges. Both choices
of \(f\) give complete rankings. Thus \(z\) is high in each case.
Both common fives have the required order \(x,y,6,z,6\) up to
reflection. Together they subtract one from each centre. This
proves the spacing claim.

Each positive term is at most three. On a cycle at most half the
positions, rounded down, can be positive. On a path of even order
the same holds. On a path of order \(2a+1\ge3\), the only way to
use \(a+1\) positions is to include both endpoints. These have
charge at most one each, giving at most \(3(a-1)+2\). An isolated
seven has nonpositive charge. This proves the component bound.
Each path or cycle has matching number \(\lfloor |C|/2\rfloor\),
so summing gives the last assertion. \(\square\)

## Replay and remaining charge

Run with CPython 3.12.3 and g++ 13.3.0 from the repository root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_chain.py
~~~

The checker generates 637 degree words, or 713 cases including
marks. The shorter tests leave 53 words. For the contraction test
the checker inserts a loop at the fixed point of the
[ranking kernel](replay/check_kempe_rings.cpp). It copies the rank
array separately for each spoke and reruns the filling enumeration
with that edge removed. A new filling is counted only if the
boundary state previously had negative rank.

| Tests | Complete ranking | Missing spoke | Inconclusive | Maximum rounds for complete rankings |
|---|---:|---:|---:|---:|
| Shorter masks | 10 | 29 | 358 | 12 |
| Full words | 20 | 11 | 22 | 13 |
| Additional deletion at a private five | 35 | 1 | 0 | 13 |
| Additional deletion beside a common five | 2 | 0 | 0 | 8 |

These are internal finite checks generated from the two degree
conditions. No stored configuration list is used. The result
still permits alternating positive and zero charges on a long
cycle. To offset the positive terms one needs control of the
size of the intervening deficits. The spacing result concerns
\(V\), and cannot simply be applied to the charge \(Q\) after
transfers.

[Dividing the charge over high edges](KEMPE_PATHS.md) gives a
different assignment that accounts for arbitrarily long paths
and cycles of sevens, including alternating sequences.
