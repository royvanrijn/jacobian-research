# Accounting for whole paths and cycles of sevens

[Spacing positive sevens](KEMPE_CHAIN.md) still allows positive and
zero charges to alternate. The next step is to divide the charge
at **both** ends of each high edge. Each seven of high degree two
usually assigns half its charge to either edge, even when its charge
is negative. There are two exceptions to this division. A shared
five can pay a further unit directly to an edge. In particular a
negative unit previously assigned to a third high vertex can be
more useful at the edge.

## Reduction to higher degrees and branching vertices

Work in a least counterexample completed to a simple sphere
triangulation. Let \(H\) be the subgraph induced by the vertices
of degree at least seven. These are the high vertices. Write \(d\)
for full degree and \(q\) for degree in \(H\). Partition its vertices
into
\[
  A=\{x:d(x)=7,\ q(x)\le2\},\qquad D=V(H)\setminus A.
\]

**Theorem (Accounting along high paths).**
In these circumstances
\[
    24\ \le\ \sum_{y\in D}\min\{5,\ 12-d(y)+q(y),\ 12-2q(y)\}.     \tag{1}
\]
In particular at least five vertices satisfy one of the following
conditions.
* They are sevens with three to five high neighbours.
* They have degree at least eight, at most five high neighbours
  and \(d\le 11+q\).

Thus the high vertices cannot consist entirely of paths and cycles
of sevens, regardless of their number or lengths. This includes
isolated vertices and triangles.

**Proof.**
Let \(k\) count five-neighbours and \(r\) private five-neighbours,
those with just one high neighbour. Begin with
\[
                    W=k+r-2(d-6).
\]
The [initial charge](KEMPE_CHARGE.md#the-charge-and-the-comparison)
sums to 24. Every five has at least one high neighbour. Move its
last positive unit, if any, to that neighbour. We have the identity
\[
   \sum_H W=24+\sum_{f:\ d(f)=5}\max(0,a(f)-2),                   \tag{2}
\]
where \(a(f)\) is the number of high neighbours of \(f\).
We use the negative units on the right afresh. In particular we
do not also subtract the earlier correction \(c\) for the middle
of a run of fives. By the [matching on high links](KEMPE_SINGLE.md#charge-bound)
and the [exclusion at isolated sevens](KEMPE_FRINGE.md#no-high-neighbour),
\(r\le d-q-k\), so \(W\le12-d-q\). An isolated seven has \(k=0\).

For every high vertex let \(\lambda\) count its five-neighbours
flanked on its link by two high vertices. At a vertex in \(D\)
count only those fives having at least one low neighbour. At a
vertex in \(A\) count even a five having five high neighbours.
Set
\[
                            B=W-\lambda .
\]
This distinction requires a correction below when \(a(f)=5\).

## The division at a seven

At \(x\in A\) with \(q=1\) assign \(p(x,y)=B(x)\) to the only high
edge \(xy\). With \(q=2\) normally assign \(B(x)/2\) to each edge.
The two faces incident with a high edge have two distinct opposite
vertices, called its tips. Make the following exceptions **only**
if one high edge has two five-tips and the other has one.

| Condition at \(x\) | Edge with two five-tips | Edge with one five-tip |
|---|---:|---:|
| \(B=3,\ r=1\) | \(2\) | \(1\) |
| \(B=-1,\ k=2,\ r=0\) | \(-1\) | \(0\) |

All assignments still sum to \(B(x)\). Write \(l(xy)\) for the
number of low tips on the edge. We will verify that
\[
    p(x,y)\le l(xy)/2+{\bf1}_{p(x,y)>1}.                        \tag{3}
\]
If \(p(x,y)>1\), the two positions on each side of \(y\) on the link
of \(x\) are fives. In particular both tips are fives with another
five beside them on the sender's side.

For an edge \(xy\) inside \(A\) and a five-tip \(f\), its link has
order \(x,y,v,z,u\). Let \(b(xy)\) count such tips for which
\(u,v\) are low and \(z\) is high. Let \(g(xy)\) count such tips
for which \(u,v\) are both high, with no restriction on \(z\).
The key local bound is
\[
             p(x,y)+p(y,x)+\tfrac12 g(xy)\le b(xy).               \tag{4}
\]
It is a joint condition on two links. Positivity on just one side
does not determine the amount needed from the other.

We give the finite proof of (3) and (4) below. First we show that
they suffice for all lengths of paths and cycles, even if a five
touches several components.

## Paying once at each five

In the link of \(f\), a contribution to \(\lambda\) means a
high vertex between two other high vertices. If \(a(f)<5\), such
middle positions number at most \(\max(0,a(f)-2)\). A contribution
to \(b\) has exactly three high positions with just two consecutive.
It uses the unique adjacent pair and is disjoint from all middle
positions. In particular this unit can be used even if \(u,v\) are
both fives, since we left out \(c\) in (2).

If \(a(f)=5\), write \(t\) for the number of its neighbours in
\(A\). It contributes \(t\) to the total of \(\lambda\) and nothing
to \(b\). Only three units are available. For \(t=4\) there are
three consecutive pairs in \(A\) around \(f\), and for \(t=5\)
there are five. Each such edge counts \(f\) in \(g\). The reserved
halves in (4) cover the excess \(t-3\) in both cases. This proves
\[
  \sum_H\lambda+\sum_{xy\in E(H[A])}\big(b(xy)-g(xy)/2\big)
           \ \le\ \sum_{f:\ d(f)=5}\max(0,a(f)-2).
\]
By (2) and (4), discarding the nonpositive terms at isolated sevens,
\[
   24\le\sum_{y\in D} Z(y),\qquad
   Z(y)= B(y)+\sum_{x\in A,\ x\sim y}p(x,y).                      \tag{5}
\]
Thus all edges within \(A\) have disappeared from the bound. There
is no requirement that the parts of \(H\) touching the same five
be connected to each other in \(H\).

## How much can reach a vertex in D

Fix \(y\in D\). Let \(m\) count edges from \(A\) assigning more
than one to \(y\). Each such edge has a five on either side in
the link of \(y\). By (3),
\[
                         Z\le12-d+m-\lambda\le12-d+q.            \tag{6}
\]
There is a second bound from counting gaps. In the cyclic link of
\(y\), between successive high positions consider a run of \(s\)
low vertices. The same high position may serve as both ends when
\(q=1\). Each nonempty run contributes at most one to the sum of
the \(l/2\) terms in (3). Split each extra unit for the \(m\)
edges into halves at the two incident runs. A run of length at
least two now accounts for at most two units. In a run of length
one with an extra half, the single vertex is a five between two
high vertices with another low neighbour on the sender's side.
It therefore counts in \(\lambda(y)\) and pays for all extra
halves of this run. Empty runs have no contribution. Thus
\[
  \sum_{x\in A,\ x\sim y}p(x,y)-\lambda(y)\le d-q,
                   \qquad Z\le12-2q.                             \tag{7}
\]
For \(q=0\) this also holds directly.

Only \((d,q)=(7,3),(8,2),(9,3)\) can have both upper bounds
above five, since \(y\in D\). We check them separately.

* At \(d=7,q=3\), (6) suffices for \(m=0\). Otherwise the
  [receiving argument](KEMPE_FLOW.md#receiving-at-a-seven) for a
  sender with two consecutive fives on either side of the edge
  gives \(r=0,\ k-\lambda\le2\), hence \(B\le0\). The argument
  uses only these four fives, not the original transfer amount.
  Three such senders are impossible. They would be separated by
  gaps of two, two and three edges. Both intermediate positions
  in the longest gap are five-tips and each is at distance two
  from a sender, contrary to (1) there. Thus \(Z\le q+m\le5\).
* At \(d=8,q=2\), (6) suffices unless \(m=2,\lambda=0\).
  The four flanking fives must then be distinct. To exceed five
  requires \(k+r=6\) since the two assignments total at most four.
  For \(k=4\) some private five must be beside a six. For \(k\ge5\)
  no further condition is needed. All these words are among the
  [eight tests by degree](KEMPE_FLOW.md#receiving-above-degree-seven)
  with two specified senders. Indeed the number of marks requested
  in that generator is \(\max(0,5-k)\), so a single match when
  \(k=4\) suffices. The resulting rankings exclude the entire
  words independently of the marks.
* At \(d=9,q=3\) only \(m=3,\lambda=0\) could exceed five.
  This requires three disjoint pairs of flanking fives, the word
  \((55X)^3\) with \(X\) a sending seven. The same calculation
  excluded it by exposing two of the senders.

This proves (1) subject to the local verifications. At most five
units are available at any vertex in \(D\), so at least five of
the displayed bounds must be positive.

## Local verification

The [checker](replay/check_kempe_paths.py) uses the interval game
and the [single-error test](KEMPE_CHAIN.md#testing-the-exterior).
A filling on any ranked exterior state can be reached by switching.
For each edge touching a deleted vertex there must be an unranked
exterior state admitting a filling with just this edge improper,
by positivity of the [rank-four contraction count](KEMPE_CHARGE.md#the-charge-and-the-comparison).
The checker tests edges incident with the first two deleted
vertices. On a two-centre disk these are the two centres. On a
single star these are the centre and one deleted neighbour. The
test is valid in both cases. Every additional vertex used for
path lengthening can avoid its two neighbours on the old walk
and the one interior vertex whose contact path is lengthened.
None of the tested errors is on an added edge.

Generate the marked cyclic links of a seven with one or two high
neighbours. Use 4 for a private five, 5 for any remaining five,
6 for a six and 7 for a high vertex of arbitrary degree. Each
private five has no high neighbour beside it on the link and
is next to a six by the matching theorem. At a leaf \(B\le1\)
and a positive \(B\) has one of the five orders in the
[sender calculation](KEMPE_FLOW.md#which-sevens-send). To see why
dropping \(c\) causes no problem here, the initial rule allows at
most three fives. With fewer than three, \(c=0\). With three they
are consecutive, and if \(c>0\) none can be private. Then \(B=1\)
and the order is already one of the two triple orders.

For \(q=2\) and at least two fives, delete the centre and its low
neighbours. Test also the two outside tips at a mark, and, for
two marks, both pairs together. These are the consecutive blocks
of the [fringe construction](KEMPE_FRINGE.md#one-high-neighbour).
With two adjacent marks the common tip has a path of zero or one
edge, and both tests must succeed. With separated marks the two
blocks are separated by a retained position. A mark can have only
low neighbours in the link, so a second retained high neighbour
does not alter any of these contacts. The checker verifies the
separation before using it. Read every remaining link from each
of its high neighbours in both directions. The checker verifies
(3), the four fives for \(p>1\), and the sum of the assignments.

For (4) the two six-letter sides must agree on their common tips
in reversed order. If both centres are leaves, the
[two-seven component calculation](KEMPE_FRINGE.md#a-component-consisting-of-two-sevens)
gives \(k\le1\) at each, so (4) follows directly. Otherwise form
the outer ten-cycle and keep only positive left sides in (4).
Rotation exchanging centres and reversal preserve the test.
As in the [spacing proof](KEMPE_CHAIN.md#the-two-links), first
try shorter tests forgetting marks, keeping the common tips
exact and retaining some positions or lengthening noncommon
paths. Only complete rankings or missing required errors exclude
cases. Then try the actual word, deleting both centres and all
low positions of the cycle.

For a common five \(f\) with \(u,v\) low, its outside neighbour
\(z\) has exactly the three contacts \(u,f,v\) on the ten-cycle by
the second ring argument at the two centres. If \(z\) is low, delete
it with an outside path of two edges, lengthening from one when
necessary. A successful exclusion proves \(z\) high. This proves
one unit of \(b\), or excludes the whole case if \(u\) or \(v\)
is marked private. If the required amount is still unpaid, test
the two outer tips of a mark as in the spacing proof. With a
sixteen-position walk this last test is used only when there is
a common high vertex. In this case first retain a six next to it,
away from the mark. Test both actual lengths when a tip has three
earlier contacts. The calculation requires every remaining case
to be paid or excluded, finishing the proof. \(\square\)

## Replay and remaining charge

Run with CPython 3.12.3 and g++ 13.3.0 from the repository root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_paths.py
~~~

The checker generates 256 oriented sides. There are 828 degree words
with positive left side in (4), or 1,562 cases with marks. The
shorter tests leave 160 words with 227 marked cases. The checker
reuses the [ranking kernel](replay/check_kempe_rings.cpp) and
[spoke test](replay/check_kempe_chain.py). Four processes handle
disjoint batches of the remaining words. No configuration list is
read. The calculation also checks inclusion of the required
degree-eight and degree-nine words in the preceding receiver tests.

| Test | Complete ranking | Missing required error | Inconclusive |
|---|---:|---:|---:|
| One centre | 11 | 16 | 63 |
| Added tips at one centre | 13 | 4 | 20 |
| Shorter masks | 19 | 27 | 514 |
| Full ten-cycle words | 50 | 8 | 102 |
| Outside neighbour of a common five | 58 | 21 | 5 |
| Added tips at two centres | 33 | 9 | 5 |

No disk exceeded the limits of sixteen rim positions or 29 vertices.
An inconclusive calculation never eliminates a case. These are
internal finite checks. Formula (5) leaves the charge at vertices
in \(D\) and on their incident edges to \(A\). For example, at a
seven with three high neighbours the upper bound in (1) is still
five. Controlling contributions between such vertices and at
vertices of higher degree remains open.
