# Absorbing every leaf of the high subgraph

The [edge transfers](KEMPE_FLOW.md) left an exception at leaves
on edges joining a seven to a vertex of higher degree. This can
be removed. The main new test concerns a leaf that could have zero
charge before a transfer. In two cases millions of boundary states
survive the switch test, yet none supplies a required contraction.

## Transfer bound

Work in a least counterexample completed to a simple sphere
triangulation. Let \(H\) be induced by the vertices of degree at
least seven, called high vertices. Write \(d\) for full degree
and \(q\) for degree in \(H\). A leaf has \(q=1\).

**Theorem (Transfers with no exceptional leaves).**
There is an integer charge \(Q\) on \(H\) with sum at least 24,
nonpositive at every vertex with \(q\le1\), satisfying
\[
             Q\le\min(2,q,12-d).
\]
In particular
\[
             24\le\sum_{y\in H,\ q(y)\ge2}\min(2,12-d(y)).         \tag{1}
\]
At least twelve vertices have degree seven through eleven and
at least two high neighbours.

For the separate [division on paths](KEMPE_PATHS.md), let \(y\)
be a leaf of degree at least eight whose neighbour \(x\) in \(H\)
is a seven with \(q(x)\le2\). If \(p(x,y)>0\) and
\(W(y)+p(x,y)>0\), then
\[
     d(y)\in\{9,10,11\},\qquad q(x)=2,\qquad
                  p(x,y)\in\{1/2,1\}.                            \tag{2}
\]
Here \(W=k+r-2(d-6)\), with \(k\) the number of five-neighbours
and \(r\) the number of private ones, having just one high neighbour.

**Proof.**
Use the [original transfer charge and eligibility rules](KEMPE_FLOW.md#a-two-unit-bound).
With \(j\) the number of six-neighbours, write
\[
       U=W-c-\ell=12-d-q-(j-r)-c-\ell,\qquad \sum_H U\ge24 .
\]
The term \(c\) counts fives flanked by fives on the link with
both opposite tips high. The term \(\ell\) counts fives between
two high positions on the link and having some low neighbour.
The [matching theorem](KEMPE_SINGLE.md#charge-bound) and the
[exclusion at isolated sevens](KEMPE_FRINGE.md#no-high-neighbour)
give \(r\le j\).

Make the two transfers simultaneously, using the original \(U\).
* A vertex with \(U=3\) is a seven. Send one unit to a high
  neighbour with two fives on each side of it on the seven's
  link, as in rule 1. Call this sender \(X\) at the receiving edge.
* A leaf with positive \(U\) is a seven with \(U=1\). Send one
  unit to its high neighbour **of any degree**. Call this sender
  \(L\) at the receiving edge.

Call the resulting charge \(Q\). Both types of sender have low
vertices on either side of the recipient on their own links.
A sender \(X\) has two five-tips at the edge, a sender \(L\)
at least one six-tip. The latter follows from the
[five possible orders](KEMPE_FLOW.md#which-sevens-send) on the
other six positions at \(L\), up to reversal,
\[
                 555666,\quad655566,\quad556666,\quad655666,\quad665566.
\]
These orders also cover seven-leaves with \(W>0\), and \(W\le1\)
there, by the [leaf argument without the correction](KEMPE_PATHS.md#local-verification).

The bound at sevens follows from the earlier transfer proof.
Incoming edges at sevens are unchanged, and the extension only
decreases the charge of a positive seven-leaf paired with a higher
vertex. Isolated vertices have nonpositive charge by the
[fringe theorem](KEMPE_FRINGE.md#charge-on-the-high-subgraph).
At \(d\ge8\), a vertex with \(m\) incoming units has
\(Q=U+m\le12-d\), since \(m\le q\). It suffices to check
leaves receiving one unit, and vertices of degrees eight and nine
with \(q\ge2\) receiving at least one unit from \(L\). The earlier
proof already handles \(q\ge2\) with only \(X\) senders.

## Tests at one edge

For adjacent vertices \(x,y\) with degrees \(7,d\), write \(a\)
for the six positions on the \(x\) side, starting and ending at
the two common tips. Write \(b\) for the other \(d-3\) positions
on the \(y\) side. Thus the link of \(y\) is
\((x,a_5,b,a_0)\), indexing from zero. The outer cycle \(ab\) is
induced by the [two-star argument](KEMPE_FRINGE.md#a-component-consisting-of-two-sevens).
The links are induced, the only common neighbours are the facial
tips and an edge between exclusive positions across the two links
would make an induced quadrilateral through \(xy\).

Use the [interval lemma](KEMPE_RINGS.md#the-boundary-operation)
with all subsets, followed by the
[single-edge test](KEMPE_CHAIN.md#testing-the-exterior). Delete
the centres and all positions labelled 5 or 6. Retain each
\(*\) on the exposed walk, encoded by 7 in the checker. A
deleted position of degree \(D\) contributes a path of \(D-4\)
edges, or \(D-5\) for a common tip. A noncommon five may be
recorded as six by [lengthening the path](KEMPE_FRINGE.md#lengthening-an-exterior-path)
while keeping both ends. Common tips are never lengthened.
A single error on a centre edge still extends to the added
vertices, each of which need only avoid the two ends of the old
edge and the deleted vertex. Thus every such edge must have a
witness on a surviving boundary state by positivity of the
[rank-four incidence](KEMPE_CHARGE.md#the-charge-and-the-comparison).
The construction permits repeated vertices of the exterior walk.

### A leaf receiving from L

Suppose \(y\) is a leaf of degree \(d\ge8\) and the side at \(x\)
has one of the five orders above. We prove \(W(y)\le-1\).
Since \(W\le11-d\) at a leaf, only \(8\le d\le11\) needs testing.

Keep a consecutive pair of fives at \(x\) including the five-tip
if there is one. Reflect to put its start at \(i=0,1,2\). In the
last case the remaining positions are sixes or may be lengthened
to sixes. In the first two cases retain all noncommon positions
after the pair. The respective masks are
\[
                        55***6,\quad655**6,\quad665566.
\]
The asterisks stand for retained vertices of any degree.
The word \(b\) uses only 5 and 6. If \(W(y)\ge0\), at least
\(\max(0,2(d-6)-k(y))\) distinct fives of \(b\) can be matched
to distinct adjacent sixes on the link of \(y\), allowing the
common tips as possible sixes. Indeed the private fives admit
such a matching, and none is a common tip.

Generate all \(b\) satisfying this necessary condition. Cover
them by words \(t\) of the same length with
\(\min(5,16-d-i)\) sixes and all other positions fives.
A word covers \(b\) if \(t\ge b\) coordinatewise, allowing
reflection of \(b\) for \(i=2\). This choice of the number of
sixes keeps the rim length \(d+3+i+\#6(t)\) at most nineteen.
Repeatedly take the word covering the most outstanding words,
breaking ties lexicographically. The [checker](replay/check_kempe_mixed.py)
requires coverage of every candidate. All selected tests give
exclusions. This proves the claimed bound on \(W(y)\).

### A leaf receiving from X

In fact whenever the side at \(x\) has pattern \(55**55\)
and \(y\) is a leaf of degree at least eight, we have
\(W(y)\le-2\). This is immediate from \(11-d\) for \(d\ge13\).
For \(d=8,9,10\), test \(b\) with all positions six. These three
tests exclude the entire pattern at those degrees.

For \(d=11,12\) suppose \(W(y)\ge-1\). Write \(p_0\) for the
number of fives in \(b\). Both tips are shared, so \(k=2+p_0\)
and \(r\le p_0\). At eleven we need \(p_0\ge4\). Partition the
eight positions into consecutive blocks of lengths \(3,2,3\).
Some block contains two fives. Keep that pair, treating the
other positions as sixes. Reflection reduces this to four tests.
At twelve we need \(r\ge9-p_0\). Generate the nine-letter words
meeting the corresponding matching condition. Use the same
covering procedure with five sixes, allowing reflection.
All tests exclude their patterns.

This proves that any higher leaf receiving either transfer has
\(Q\le0\). Without a transfer it already has \(U\le0\) by the
fringe theorem.

## Multiple high neighbours

Let \(y\) have \(d=8,9\), \(q\ge2\) and an incoming edge from
\(L=x\). First prove \(U(y)\le0\). A violation would require
\(q\le11-d\). On the \(x\) side keep the pair starting at
\(i=0,1,2\) as before, now treating all other positions as
sixes. Generate \(b\) on \(5,6,*\), where the stars are precisely
the other \(q-1\) high vertices. Use reflection for \(i=2\).
A private five must belong to \(b\), have only low neighbours
beside it on this link and have at least one adjacent six there.
If \(e\) positions satisfy these conditions, \(r\le\min(e,j)\).
For \(i=0\) with the last position of \(b\) high, the common five
at \(a_0\) contributes to \(\ell\), since \(a_1\) is low.
Let \(\delta=1\) then and zero otherwise. Test every word with
\[
             k+\min(e,j)-\delta>2(d-6).
\]
All are excluded. This suffices for \(m\le2\).

If \(m\ge3\), a violation of \(Q\le2\) requires
\[
                 (q-m)+(j-r)+c+\ell\le9-d.                        \tag{3}
\]
Every sender has low positions on both sides. A one-position
gap between consecutive high neighbours, at least one a sender,
costs a unit in (3). A five counts in \(\ell\) since the sender
has a low neighbour immediately beyond this tip. A six cannot
be matched to an adjacent private five. Distinct gaps give
distinct costs.

At nine, (3) forces \(q=m\). All gaps have length at least two,
hence there are three gaps of length two. No low position is
private, so \(j=r=0\). This contradicts the six-tip of \(L\).
At eight, \(m\le q\le m+1\) and at most one high neighbour is
not sending. Thus every gap is nonempty and has a sending end.
Four or more gaps would already cost too much. With three gaps
there can be just one singleton, giving gap lengths \(1,2,2\).
No low position is private. Both longer gaps must be entirely
fives because the singleton already spends the allowed unit.
The singleton must be a six to accommodate \(L\), and its two
ends must then both be of type \(L\). The link is \(55L6L55X\)
up to symmetry. Use the edge at \(X\) with \(a=55**55\) and
\(b=5*6*5\). A required contraction is missing.

This completes the proof of the bound on \(Q\), hence (1).

## Positive path assignments at a higher leaf

For (2), a seven-leaf with positive \(p\) assigns at most one
and has one of the five orders above. The first leaf calculation
therefore suffices. If \(p>1\) the side has pattern \(55**55\)
by the path proof and \(p\le2\), so the second calculation suffices.
If \(0<p\le1\) and \(d(y)\ge12\), use \(W(y)\le11-d(y)\).

It remains to check a seven with two high neighbours sending
positive \(p\) to a leaf of degree eight. Both common tips are
low. Use the path proof's marked link generator before any disk
exclusions. Keep the oriented sides assigning positive \(p\) with
low tips. Forget the marks and identify reversals. These forty
sides suffice even without the individual star tests in the path
proof. On the other side take five sixes, using lengthening.
A sender mask covers another if it keeps the tips exact and
dominates it coordinatewise up to reversal, with \(5<6<*\).
The last symbol retains the position on the original cycle.
Remove sides covered by the four masks already tested at degree
eight with this receiver, or by another side in the set. This
order up to reversal is transitive, and strict coverage increases
the sum of the mask digits. All remaining tests give exclusions.
In particular no positive path assignment at all is possible
to a leaf of degree eight. This proves (2). \(\square\)

## Checking full interval support

The [C++ solver](replay/check_kempe_subsets.cpp) works with rim
lengths from five to nineteen and at most 36 vertices. The
following explains the representation and the deletion rule.

Write a proper colouring by two bits per vertex. Let \(A,B\)
be the masks of transitions on the rim in the two coordinates.
Both have even size and their union is the full rim. Conversely
these conditions suffice, since each bit integrates around the
cycle up to complementation. Taking differences removes all
translations. Invertible linear maps permute the three nonzero
edge differences arbitrarily, accounting for the remaining
palette permutations. The solver sorts the three position masks
of the difference types and encodes the partition by ternary
digits, using 2 on the smallest mask and 1 on the second.
This gives a common index across all choices of first coordinate.

Enumerate interior and rim colourings modulo first use of colour
names. Initially a state is live if no such filling gives it.
Fix any nonempty even first mask \(A\), of size \(2m\). Outside
\(A\) the second mask \(B\) is forced to one. On \(A\) normalize
its last bit to zero by the palette change \(B\mapsto B+A\)
if needed. Parity fixes the penultimate bit. Thus a bit set with
\(2^{2m-2}\) positions suffices for all assignments in this group.
If a first mask is empty the second mask is forced everywhere and
the empty pairing imposes no condition.

A matched pair of transitions toggles the second differences at
its two ends. Omit the generator containing the last transition.
The product of all pair toggles is the palette change just used,
so the remaining generators cover the full orbit up to palette.
Each remaining generator acts by XOR with a mask \(g\) on the
free bits. The penultimate bit is recovered by parity.

Start with the live set \(S\) of the group. On adding a generator
to a partial matching replace the current set \(C\) by
\[
                C\cap\{v:v\mathbin{\mathrm{XOR}}g\in C\}.
\]
Inductively this keeps precisely the assignments whose entire
orbit under the selected generators lies in \(S\). At each
complete matching mark those assignments supported. A branch
can be skipped if its current set has no as yet unsupported
assignment. All descendants shrink that set. To generate the
tree pair the first unused transition with every possible
partner in turn, requiring even interior size among unused
positions and rejecting crossings with earlier pairs. The
solver checks the number of leaves against the Catalan numbers.

Remove unsupported states, including all their other representations,
then proceed to the next group. Each removal is justified by
the earlier ones, since the interval lemma supplies a supporting
matching for every actual exterior colouring. Repeat until no
state remains or a full sweep gives no deletion. If states remain,
test every edge incident to either centre by omitting it in a fresh
filling search on the surviving states. With a
nonempty residual set a missing witness is required for exclusion.

## Replay and remaining charge

From the repository root with CPython 3.12.3 and g++ 13.3.0 run

~~~sh
OMP_NUM_THREADS=9 python3 -B research/combinatorics/replay/check_kempe_mixed.py
~~~

The generator supplies all inputs and checks every output index.
The large groups share the same ring tables between workers.
A sweep uses deletions from earlier groups immediately.

| Family | Complete rankings | Missing required error | Largest rim | Most sweeps to rank |
|---|---:|---:|---:|---:|
| \(L\) to leaf of degree 8 | 3 | 0 | 18 | 8 |
| \(L\) to leaf of degree 9 | 8 | 0 | 19 | 10 |
| \(L\) to leaf of degree 10 | 13 | 1 | 19 | 11 |
| \(L\) to leaf of degree 11 | 12 | 1 | 19 | 10 |
| \(X\) to leaf of degree 8 through 11 | 7 | 0 | 19 | 10 |
| \(X\) to leaf of degree 12 | 11 | 0 | 19 | 6 |
| \(L\) to eight with \(q\ge2,\ U>0\) | 49 | 1 | 16 | 4 |
| \(L\) to nine with \(q\ge2,\ U>0\) | 25 | 0 | 17 | 5 |
| Three senders at an eight | 0 | 1 | 13 | — |
| Further positive assignments to an eight-leaf | 11 | 3 | 18 | 8 |

The first four rows cover 78, 117, 138 and 103 ordered candidates
respectively. The degree-twelve row covers 155. In the first
rim of length nineteen requiring a contraction, the mask
`655**6` followed by `5666665` leaves 2,344,592 of 46,873,715
initially unfilled states. None witnesses the edge between centres.
In the other such rim, `55***6` followed by `56566656` leaves
1,069,440 of 46,900,346. None witnesses the edge from \(x\) to
the first common tip.

As controls, the generator compares the initial and final counts
and the first missing witness against direct word and interval
enumeration on five small disks. These include the eleven-rim
with 5,797 initially unfilled states and 729 survivors.
There is also an exact control through length nineteen. On an odd
wheel of rim length \(n\ge5\) a word fails to fill exactly when
all four colours occur. For either bit as first coordinate, or
the sum of the bits, some value has a run of length at least two
by oddness. Pair the transitions bounding each run of that value.
The pairs are noncrossing. Under any subset of these flips the
long run still contains both colours for its first bit, and the
other first-bit value is untouched. Thus every unfilled word
survives. Each spoke has a witness by using its colour exactly
once and using all three other colours on the remaining path.
By inclusion-exclusion on proper cycle colourings the number of
survivors up to permutation is
\[
                    \frac{3^n-3-4(2^n-2)}{24}.
\]
It is 48,340,180 for \(n=19\).

These are internal finite checks. Bound (1) removes the leaf
exception from the transfer argument. It still allows positive
charge along paths. The [path division](KEMPE_PATHS.md) and
[branching bound](KEMPE_FORK.md) use different charges. One
cannot delete the leaves from those sums by appealing to (1).
The [calculation at a higher leaf](KEMPE_ARRIVAL.md) handles
the smaller positive assignments in (2) and removes every
higher leaf from the path sum.
