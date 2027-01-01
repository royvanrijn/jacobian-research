# Two low gaps at a seven on a high triangle

In a least counterexample completed to a simple sphere triangulation,
let \(H\) be induced by the vertices of degree at least seven. These
are the high vertices. Call an edge of \(H\) triangular if it lies
on a triangle in \(H\). Let \(M\) consist of high vertices incident
with both a triangular and a nontriangular edge of \(H\), and put
\(q(v)=\deg_H(v)\). We strengthen the
[bound on these vertices](KEMPE_BOUNDARY.md) by considering the
two low gaps left at a member with three high neighbours.

**Theorem (Two units at a mixed seven).** Suppose every high vertex
is a seven. In the combined charge bound each member of \(M\) with
\(q=3\) contributes at most two. Thus
\[
              24\le 2|M|-|\{v\in M:q(v)=5\}|.
\]
In particular at least twelve members of \(M\) are necessary.

**Proof.** By the [bound at a mixed vertex](KEMPE_BOUNDARY.md#the-bound-at-a-mixed-vertex)
we need only handle \(Y\in M\) with \(q=3\). On its link there
are two consecutive high vertices \(P,Q\), and one isolated high
position \(I\) between two low gaps. Use the same division and
transfers as there, applying \(\beta\) against a receipt when
available. The two edges to \(P,Q\) are boundary edges, each
on just one high triangle.

## Available amounts

The base at \(Y\) is the number of nonsingleton fives in the
gaps, with private fives counted twice, minus two. This includes
a full debit for any singleton five. Restore one unit when that
singleton is an all-high five, meaning all its neighbours are
high. A private five has just one high neighbour.

* Each boundary edge costs at most a half, improving to zero at
  an all-high tip or if the gap starts at that edge with two
  fives. Indeed any positive [boundary assignment or relay](KEMPE_TRIANGLE.md#from-edges-to-corners)
  would have another five beyond the tip on the sending side
  if the tip is five. This is impossible at an all-high tip,
  and in the second case the
  [two consecutive fives test](KEMPE_TRIANGLE.md#boundary-edge-verification)
  gives \(\beta=1\).
* At \(I\in A\), a seven with at most two high neighbours, use
  \(p(I,Y)-\beta(IY)\) from the [path division](KEMPE_PATHS.md#the-division-at-a-seven).
  A share above one requires both tips and the positions beyond
  them at \(I\) to be fives. Then neither tip is all-high.
  If a tip is all-high the share is at most a half by the
  [middle bound](KEMPE_FORK.md#verifying-the-local-statements).
* At \(I\in M\) there is no receipt. Otherwise \(I\) belongs
  to \(J\), the branches with three independent high neighbours.
  The [receipts from branches](KEMPE_BOUNDARY.md#branches-next-to-triangles)
  cost at most one. A receipt above a half is possible only
  when \(Y\) stands in for a compulsory deficit at an extension.
  A receipt on an edge with an all-high tip must be a half for
  a cycle mark, sent on a side of a branch with two fives in
  its pair.

For clarity, the possible sources of a half at \(I\in J\) are
a terminating path, a cycle mark, the extension just described,
or the opposite side of a heavy branch with middle assignment
two. The latter uses a singleton five and a six in its pair.
Terminating paths and cycle marks both use a side with a five
from the pair and a further five beyond it on the sending link.

In the extension case the [wheel test](KEMPE_PENTAGON.md#a-five-at-c)
gives the link
\[
                         Y=[I,f,D,U,V,W,e]
\]
with \(f,e\) fives, \(D\) high and \(W\) not five. Here
\(Y\) takes the role of \(L\) in that test. The exclusion of
\(W=5\) uses only the wheel with \(D\) a seven, before any
assumption about \(U\). Thus \(U\) must be the third high
vertex to put \(Y\) in \(M\). The low gaps are a singleton
and a triple with middle six. Neither tip \(f,e\) is all-high
and the base is at most zero.

## Local tests

For the edge \(IY\) write the six positions at \(I\) after
\(Y\) as \(s=(a,s_1,s_2,s_3,s_4,c)\), with \(a,c\) the common
tips. Append the other four positions at \(Y\) from \(c\)
back to \(a\). These ten letters form the
[two-star cycle](KEMPE_MIXED.md#tests-at-one-edge). Use 4 for
a private five, 5 for any other five, 6 for a six and 7 for a
high vertex. In a mask, 7 simply retains the position.

The [checker](replay/check_kempe_gaps.py) gives the following
two conclusions. Each digit specifies one position of the
ten-cycle.

| Consequence | Masks |
|---|---|
| Impossible | 5577757775, 5777565577, 6657765577, 6557767755, 5577765577, 5755665577 |
| The tip at position zero gives \(\beta=1\) | 5577767775, 5677757775, 5677567775, 5577557776 |

Read marks as fives. Keep both common tips exact and in the
second row also the flanks at positions 1 and 9. Elsewhere a
five may be recorded as six by
[lengthening a positive path](KEMPE_FRINGE.md#lengthening-an-exterior-path).
Indeed a noncommon low position of degree \(d\) has path
length \(d-4\), and only the two flanks can lose an endpoint
in the following extra deletion.

For the first row delete the two centres and the low letters
of the mask. For the second row also delete the remaining
neighbour of the five at zero as low. Its contacts are exactly
positions \(9,0,1\) by the [second rings](KEMPE_CONTINUATION.md#verifying-the-local-facts).
Use a path of length two covering one by lengthening. Use
[all subsets of paired intervals](KEMPE_MIXED.md#checking-full-interval-support)
on the exterior walk, allowing repeated vertices. A complete
ranking or a missing required error at an edge of either centre
excludes the disk by the [contraction test](KEMPE_CHAIN.md#testing-the-exterior).
Hence the remaining neighbour in the second row must be high.
If either flank is private this is impossible.

In particular, at a common five flanked by two fives the other
tip cannot be five, and if six we have \(\beta=1\).

## Two pairs

Write the link at \(Y\) as
\[
                        I,a,b,P,Q,d,c .
\]
There are no private fives. Let \(k\) count fives among the four
low positions. The base is \(k-2\). The boundary allowance is
a half for each pair which contains a six, and zero otherwise.

Suppose first \(I\notin A\). Any receipt at \(IY\) is at most
a half since the extension case requires a singleton. For \(k\le2\)
the base and both boundary edges cost at most one together.
For \(k=3\) they cost at most \(3/2\). For \(k=4\) there can
be no receipt. Both tips are five. A path from a branch with
a pair of fives would have two flanking fives at one of
these tips, excluded by the first mask. A cycle mark would
require an all-high tip and the opposite-side payment at an
assignment of two would require a six-tip.

For \(I\in A\) take the 202
[oriented sides with low tips](KEMPE_CONTINUATION.md#verifying-the-local-facts).
When \(p=p(I,Y)>1\), the
[receiver tests](KEMPE_FLOW.md#receiving-at-a-seven)
require \(b=d=6\) since these positions are at distance two
from the isolated high. Take both low degrees for each letter
with \((a,b)\le(c,d)\) lexicographically by reflection, and
match \(a,c\) to \(s\). The possible excess above two in
half-units before using \(\beta(IY)\) is
\[
 N=2p+2(k-2)+{\bf1}_{6\in\{a,b\}}+{\bf1}_{6\in\{c,d\}}-4 .
\]
The checker tests all 38 marked cases with \(N>0\) on the
word \(s,d,7,7,b\), allowing reflection that exchanges tips.

## A singleton and a triple

Now the link at \(Y\) is
\[
                       I,a,b,g,P,Q,c .
\]
The triple contributes at most three to the five count including
private marks. Only \(b\) can be private and then at least one
of \(a,g\) is six by the [matching theorem](KEMPE_SINGLE.md#charge-bound).
For \(I\in A\) and \(p>1\), the receiving tests give \(b=g=6\),
so the base is at most \(-1\) and there is no all-high singleton.
Even allowing one for the boundary and two at \(IY\) gives
at most two. We may thus take the isolated receipt to be at
most one. If \(c\) is all-high, the allowance at \(IY\) drops
to a half and the boundary edge \(YQ\) costs at most zero.
Together these savings pay for restoring the singleton debit.
This proves the bound for a nonpositive base.

The positive base is one. The triple \(a,b,g\) is then one of
\(555,546,645\), using 4 for a private five. In each case
**the boundary edge at \(g\) costs at most zero**. For the
first and last this follows from the two consecutive fives.
For \(546\) a positive relay would require \(g=5\). A positive
assignment from \(P\) at this six would require two consecutive
fives among its four positions between \(g,Q\), by the
[positive word shape](KEMPE_TRIANGLE.md#boundary-edge-verification).
Test the two stars at \(P,Y\), from \(g\) to the common high
tip \(Q\), with the three direct masks
\[
                       6557776755,\quad 6655776755,\quad 6665576755 .
\]
These keep the pair and retain the following positions to \(Q\).
The last four letters cover \(c,I,a,b\). Each lengthened position
is noncommon. All three masks give exclusions.

If \(I\notin A\), no extension can require a full unit since we
have a positive base. With \(c\) not all-high this leaves at most
a half at each of \(IY,YQ\), as needed. When \(c\) is all-high
the restored unit and the base use up two. A receipt at \(IY\)
would require a cycle mark from a branch with two fives in
its pair. Then \(a=5\) and the next position beyond it on
the link of \(I\) is a five. In both possible triples \(b\)
is also five. The first mask excludes this since \(c=5\).

For \(I\in A\), the singleton can be all-high only when
\((s_4,c)=(7,5)\). Thus the combined cost of restoring the debit
and paying the boundary edge at \(c\) is at most one when the
last two letters have this form, half otherwise. The possible
excess in half-units is
\[
                 N=2p+2+1+{\bf1}_{(s_4,c)=(7,5)}-4 .
\]
Test all 58 marked cases with \(N>0\) on \(s,7,7,g,b\).

For both types of gap, the checker verifies that each required
word or its reflection fits a direct mask or a debit mask.
It uses a debit only when \(N\le2\) or when a private flank
makes the forced debit impossible. In the first case subtracting
\(2\beta(IY)\) suffices. This debit is still available against
the assignment from \(A\). Thus every member of \(M\) with
\(q=3\) costs at most two. The previous bounds of two at
\(q=4\) and one at \(q=5\) give the theorem. \(\square\)

## Replay and remaining charge

Run the [checker](replay/check_kempe_gaps.py) from the repository
root with CPython 3.12.3 and g++ 13.3.0.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_gaps.py
~~~

After regenerating the sides the checker runs the
[interval solver](replay/check_kempe_subsets.cpp) with four threads.

| Test | Complete ranking | Missing required error | Largest walk |
|---|---:|---:|---:|
| Direct | 3 | 3 | 13 |
| Debit | 1 | 3 | 12 |
| Far boundary | 0 | 3 | 15 |

This internal calculation reduces the upper bound at three high
neighbours. It still permits positive contributions at all five
mixed link forms. Components with higher degrees remain a separate
obligation.
