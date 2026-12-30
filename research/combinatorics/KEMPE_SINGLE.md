# Matching extra units to sixes

On the link of a high vertex, two runs of fives can face across a
string of alternating sixes and single fives. There is a reason to
keep an eight-position boundary count along this string. Its vanishing
at one step forces its vanishing at the next, together with a linear
identity for three edge weights. This gives a strict increase through
a string of **arbitrary length**. The two ends cannot force increases
in opposite directions.

## Charge bound

Use the hypotheses and notation of
[the isolated-seven reduction](KEMPE_PRIVATE.md#removing-isolated-sevens-from-a-charge-bound).
In a least counterexample completed to a simple sphere triangulation
let \(H\) be the subgraph induced by vertices of degree at least seven.
Let \(B\) consist of all its vertices except isolated sevens. At \(h\in B\)
write \(d\) for the degree in the triangulation, \(k,j,q\) for the
numbers of neighbours of degrees five, six and at least seven,
respectively, and \(m=j+q\).

Say a five **contributes** at \(h\) if it supplies a second unit in
equation (2) of that reduction. It is either private, with \(h\) its
only high neighbour, or shared, with a second high neighbour that
sends its positive unit through this five to \(h\). The sender is
an isolated seven. Write \(r\) for the number contributing at \(h\).

**Theorem (Matching on a high link).**
The \(r\) contributing fives at each \(h\in B\) can be matched to
distinct sixes adjacent to them on the link of \(h\). Consequently
\[
 24 \ \le\ \sum_{h\in B} (12-d-m+r)
        \ \le\ \sum_{h\in B} (12-d-q).
\]
In particular a positive summand in the first sum requires
\(d+q\le11\). At degree eleven the centre must be isolated in \(H\)
and every neighbouring six must be matched.

**Proof.**
The first inequality is the previous charge bound. The second follows
from the matching, since \(r\le j\). We prove the matching claim.

A run is a maximal cyclic interval of fives. No interior five of
a run contributes, including on an all-five link, by the
[three consecutive fives argument](KEMPE_PRIVATE.md#removing-isolated-sevens-from-a-charge-bound).
Both neighbours on the link of a contributing singleton are sixes.
Indeed an adjacent high vertex would be a second high neighbour
which is adjacent to \(h\), so could not be an isolated seven.
For the same reason a contributing endpoint of a run of length
at least two has a six on its free side.

Make a graph on the sixes of the link. Each contributing singleton
joins its two adjacent sixes. Mark a six once for every contributing
endpoint of a longer run next to it. A vertex has at most two
incidences in all, counting edges and marks. A cycle component
has no marks and we can match its edges cyclically to its vertices.
A path, possibly a single vertex, works as long as it carries at
most one mark. Assign the mark its vertex and each edge the vertex
farther from that end. With no mark start at either end.

Two marks on a path would give an arc
\[
                x_0,u_1,x_1,\ldots,u_t,x_t
\]
with each \(x_i\) a contributing five, each \(u_i\) a six and
the two end fives endpoints of longer runs. All intermediate fives
are singletons. Write \(s_i=S_{h x_i}\) for the
[rank-four weights](KEMPE_CHARGE.md#the-charge-and-the-comparison).
At a five all incident edges have this same positive weight by
[reconstruction](PAIRING_PLANAR.md#the-equality-case).
The [endpoint comparison](KEMPE_PRIVATE.md#matching-the-two-counts-at-a-separating-six)
gives \(s_1\ge5s_0/4\). We show that
\[
                4s_{i+1}+s_{i-1}\ge5s_i
                        \qquad(0<i<t).                            \tag{1}
\]
Thus the successive differences stay strictly positive, each at
least a quarter of the preceding one. The other end would require
\(s_{t-1}\ge5s_t/4\). This contradiction also works when \(t=1\).

### The count carried along the arc

In proving (1) write the current five as \(w\), the preceding and
following fives as \(x,z\), and the intervening sixes as \(u,v\).
The order on the high link is \(x,u,w,v,z\). Write
\[
       p=S_{hx}=S_{ux},\quad e=S_{hw},\quad
       Q=S_{hz}=S_{vz},\quad a=S_{hu}.
\]
Suppose first that \(w\) is private with link \(u,b,c,v,h\)
where \(b,c\) are sixes. Remove \(w,u,b,c,v\). As in
[the private five calculation](KEMPE_PRIVATE.md#a-comparison-at-every-private-five),
the rim in order is
\[
             x,t_1,t_2,t_3,t_4,t_5,t_6,t_7,z,h.
\]
Here \(t_2,t_4,t_6\) are the opposite tips of \(ub,bc,cv\).
Let \(A(w)\) count colourings up to renaming of
\(G-\{u,w,b\}\) with word \(01230303\) on
\[
                        h,x,t_1,t_2,t_3,t_4,c,v.                \tag{2}
\]
The word uses all four colours. It is important that this is a
count on the smaller deletion. We can compute it either by putting
\(c,v\) back in the current disk or by putting vertices back in a
disk at the preceding five.

The current disk gives
\[
       41(4Q+p-5e)+2274 A(w)-15(2a+p-4e)\ \ge\ 0.              \tag{3}
\]
The calculation writes the left side as a sum of ten nonnegative
word counts with positive integer coefficients. The preceding
disk will give
\[
                         A(w)=0,\qquad 2a+p=4e .                \tag{4}
\]
Together they prove (1) at \(w\).

### Orienting the other singletons

Induct along the arc, so \(p<e\) on arrival. The possible private
links, apart from the four-sixes case, are \(6556Y\) and \(6566Y\)
up to reversal, with \(Y=h\). The first has the opposite tip weight
\(e\) on both sides, incompatible with \(p<e\).
For \(6566Y\) as written, the last six faces an opposite tip of
weight at least \(e\). Hence it must be \(v\), and the first six
must be \(u\). On the nine-rim numbered from zero in the same
convention as above, with \(F\) counting extensions of a fixed
named word, the identities are
\[
 Q=e+6F(012010103),\qquad 4Q+p-5e=48F(012323203).
\]

For a shared singleton use the sending seven \(g\) and its private
five \(P\). Its link at \(P\) is \(g,w,D,C,E\), with \(D,C,E\)
sixes. Indeed \(D\) is the other neighbour of \(w\) on the link of
\(h\), so it cannot be a five. Let \(U\) be the common tip of
\(g,w\) other than \(P\). Then \(w\) has link \(D,P,g,U,h\).
Delete the wheel at \(P\) and \(U\). As in the
[shared endpoint construction](KEMPE_PRIVATE.md#matching-the-two-counts-at-a-separating-six)
the outside path of \(U\) ends at \(h\). Writing \(Z\) for its
penultimate vertex, we get
\[
              S_{hU}=5e+48F(01010202013),\qquad
              4S_{UZ}=2S_{hU}+e .
\]
Thus \(S_{UZ}\ge11e/4\), so \(U=v\) and \(Z=z\).
Again (1) follows. The simplicity argument for this first growth
uses the same induced links and four- and five-cycle exclusions as
for a shared endpoint. It works for either degree five or six at
\(D\).

### Passing (4) to the next four-sixes case

Suppose the next five \(w\) has four six-neighbours and is private.
We now justify (4) in every possible case at \(x\). The information
required on arrival at \(x\) is only the orientation just proved
and, if \(x\) itself is private with four six-neighbours, \(A(x)=0\).
The start of the arc is always a longer endpoint.

For a private predecessor take its link ending with \(u,h\).
In the table, \(Y\) means \(h\).
Delete \(x\) and its numerically specified neighbours. At a longer
endpoint the two possibilities are \(5566Y,5666Y\). At an oriented
singleton with an extra five use \(6566Y\). At a private singleton
with four six-neighbours use \(6666Y\).

In the resulting rim of length \(M\), the last three positions
are \(b,w,h\). Delete \(b,w\) also. Each was adjacent to just
\(u\) among the vertices already removed, by the simple second
ring. The two new paths insert four positions in their place,
giving \(n=M+2\). Number all interior vertices from \(n\), starting
with \(x\), then the removed neighbours in link order ending with
\(u\), then \(b,w\). Filling back \(x\) and its deleted neighbours
except \(u\) gives precisely (2). Its indices are
\[
               n-1,\ x,\ u-1,\ n-6,\ n-5,\ n-4,\ n-3,\ n-2.
\]
Here \(u-1\) denotes the label immediately before \(u\).
Only for \(6666Y\), apply the incoming vanishing first. In that case
\(n=12\) and \(u=n+4\). Filling \(u-1,u,b,w\) exposes the incoming
eight positions \(h,0,1,2,3,4,u-1,u\). Exclude each input word
allowing even one such filling with word \(01230303\), since any
realization would contradict \(A(x)=0\).

For a shared predecessor, use the same wheel at the sending
seven's private five as above, with \(x\) in place of \(w\).
The degree of \(D\) is five for a longer endpoint and six for an
oriented singleton. Number the old rim from the tip of \(Eg\)
toward the tip of \(gx\). Delete \(U=u\) at position 3. The two
new interior positions of its outside path are \(b,w\), now at
3 and 4. They meet only \(u\) in the deleted part by the simplicity
argument. Delete them as before. Filling back the original wheel
leaves exactly (2), now at indices \(7,n+1,n,2,3,4,5,6\).

Here are the results of the [checker](replay/check_kempe_single.py).
Hits are surviving rim words that permit the partial filling for
(2). In every row every hit has **zero exterior count** throughout
the projected solution space. The checker also verifies \(2a+p=4e\)
on each basis vector.

| Predecessor | Rim | Surviving words | Dimension | Hits |
|---|---:|---:|---:|---:|
| \(5566Y\) | 10 | 1105 | 2 | 6 |
| \(5666Y\) | 11 | 4138 | 4 | 14 |
| Shared, \(D\) a five | 12 | 9736 | 2 | 42 |
| \(6566Y\) | 11 | 4329 | 6 | 15 |
| \(6666Y\) with incoming zero | 12 | 15014 | 23 | 34 |
| Shared, \(D\) a six | 13 | 35048 | 4 | 99 |

This proves (4) and closes the induction. In particular no check
depends on how many times the \(6666Y\) step occurs. \(\square\)

## Why the count calculation applies

The [orbit equations](KEMPE_ADJACENT.md#equations-within-one-exterior-class)
are used for all exterior colourings. For the last growth the
exterior face can be a walk. Keep each occurrence of a repeated
vertex as its own position. Inconsistent words have zero count.
To see that the equations still hold, choose the noncrossing
matching in the [interval lemma](KEMPE_RINGS.md#the-boundary-operation)
by a fixed rule on the partition of held-bit runs by their actual
components. For example always remove the available singleton
of least position. The matching is unchanged under a subset of
its flips and under a permutation of the colours transporting
the direction. The same subset and inverse renaming thus give
bijections for the named word counts on each support. This
justifies the equations even at repeated positions.

The test first removes fillable words and any incoming exclusions,
then deletes words lacking a surviving support in any direction.
It generates each support at its least word-direction index.
Indeed translating intervals and renaming preserve the transition
positions, and the same pairing at any index of a support gives
that support. During pruning, a two-colour alternating word has
just two direction indices. The interchange of its unused colours
exchanges directions 2 and 3, giving a single normalized index
for both. The checker verifies that all final words use at least
three colours, so normalization is unique. For a named rim word
the edge counts use
all fillings with just the indicated edge improper. The partial
fillings count up to naming by normalizing the output. Each
occurrence of a surviving vertex agrees in any actual exterior
colouring. All neighbours of each further deleted vertex have been
listed along its simple link. Consequently these tests glue and
count the actual assignments.

The checker eliminates support variables first in exact sparse
row operations. It then projects to the word counts by assigning
the free word coordinates in turn and solving backwards.
For (3) the helper named `singleton` gives all ten coefficients
and their words. This check uses nonnegativity only after the
identity is verified on the rational basis.

## Keeping the negative charge of shared fives

There is a further saving in the first sum of the theorem.
Let \(c(h)\) count interior fives on the link of \(h\) for which
both edges to the flanking fives have high tips opposite \(h\).
This definition includes all positions on an all-five link.
Then
\[
  24\le\sum_{h\in B}(12-d-q-(j-r)-c(h)).                         \tag{5}
\]
Indeed each such five has exactly three high neighbours and
initial charge \(-1\), discarded in the previous bound. Only
\(h\) can count this five, since on its own link the other two
high neighbours are consecutive and \(h\) is the only one
flanked by fives. None of the transfers from isolated sevens
uses a five with three high neighbours.

For example, consider an odd run of length at least three with
both ends contributing. Mark its edges between fives whenever the
tip opposite \(h\) is high. Each interior five meets at least
one marked edge by the three consecutive fives argument. Neither
endpoint meets one, since a high tip would make both incident
fives shared and could not send a positive unit through either.
An odd number of interior fives cannot be covered exactly once
by edges between them. Thus this run costs at least one unit in
\(c(h)\).

In particular a positive summand of (5) at degree eleven requires
\(q=c(h)=0\) and \(j=r\). There is at least one six by the
[positive charge theorem](KEMPE_CHARGE.md#the-charge-and-the-comparison),
since eleven fives would give positive initial charge at an
isolated high vertex. A single six would separate the two ends of
the same run. All edges from the centre to that run have equal
weight, since consecutive fives share an edge and every five has
equal spoke weights. One end must contribute, contradicting the
factor \(5/4\) across the six. With just two consecutive sixes,
the unique run has length nine and both ends must contribute,
contradicting \(c(h)=0\).

## Replay and remaining charge

Run with CPython 3.12.3 and the standard library from the root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_single.py
~~~

The matching gives the upper bound \(12-d-q\) at each vertex
in \(B\). Positive terms may still occur at sevens with one to
four high neighbours, eights with at most three, nines with at
most two, tens with at most one, and isolated elevens. Bounding
their sum remains open. The argument uses finite local projections
and no list of unavoidable configurations.
