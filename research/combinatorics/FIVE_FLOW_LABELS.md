# Orienting the matching and comparing the resulting cuts

Let \(G\) be a connected bridgeless loopless cubic graph, \(F\)
a spanning 2-factor, and \(M\) its complementary perfect matching.
One can certify a nowhere-zero integer five-flow using only cuts
on which the crossing edges of \(M\) all point the same way.
The factor edges can then be oriented cyclically, independently on
each cycle. This assertion concerns a chosen matching orientation.

For a factor with six odd cycles at cyclic edge-connectivity at
least eight, four choices of orientation suffice under the
following additional hypothesis. Mark one vertex on each odd
cycle. Pair the remaining vertices consecutively along the
factor, using a matching \(N\). On the paths and even cycles of
\(H=M\cup N\), use alternating signs. At **four distinct marks**
require a factor neighbor that can be kept opposite to that mark
while all three path signs vary independently. The cycle signs
may be functions of the three path signs. We give an exact test
for this hypothesis, including cases where one even cycle serves
two marks. No matching edge between odd cycles is required.

The four choices yield a short obstruction count. Under failure
the six marks would lie in six different cells of a common
partition. Four cells would have at least nine exits each and
the other two at least five each. The four tests pay for at most
44 exits in total, whereas \(4\cdot9+2\cdot5=46\).

## A criterion for all cut sizes

For a fixed orientation of \(M\), give each tail sign \(+1\)
and each head sign \(-1\), writing \(b(S)\) for the sign sum
on a vertex subset \(S\). Let \(i,o,f\) count the incoming
matching edges, outgoing matching edges and crossing factor
edges of \(S\), respectively. Write \(c(S)=i+o+f\). The number
\(f\) is even.

**Theorem 1 (matching orientation).** One has
\[
 \max_S\frac{5b(S)-3c(S)}2
       =\max_{S:\ i=0}\left(o-\frac32 f\right).                    \tag{1}
\]
The following are equivalent.

* This maximum is zero.
* For **any** cyclic orientation of the cycles of \(F\), there
  is an integer circulation with readings \(1,\ldots,4\) in
  the resulting orientation of \(G\).
* Such a circulation exists for **some** cyclic orientation.

Indeed the left objective is \(o-4i-3f/2\). If \(i>0\), remove
the head of one entering matching edge from \(S\). This removes
one incoming edge and increases \(f\) by at most two, hence
strictly increases the objective. This proves (1).

In a cyclic orientation, \(f/2\) factor edges enter and \(f/2\)
leave. Integral routing with lower bound one and upper bound
four is possible exactly when
\[
                         o+f/2\le4(i+f/2)
\]
for every \(S\). For completeness, put one unit on each arc,
then route the opposite of the resulting divergence using
three units of remaining capacity per arc. The demand on
every subset must be at most its outgoing capacity, which gives
the displayed inequalities by taking complements. Integer
augmentations give sufficiency as in
[the sign test](FIVE_FLOW_SIGNS.md#from-signs-to-flows).
The empty subset has value zero. This proves the equivalences.
\(\square\)

In fact the matching readings are at most three by conservation
at either endpoint. Subtracting \(5/2\) along every factor cycle
thus gives a circulation of magnitudes at most \(3/2\) on the
factor and between one and three on the matching. For comparison,
[Gáborik et al., Definition 21 and Corollary 24](https://arxiv.org/pdf/2510.22234#page=19)
use a \(1/2\)-flow-pair with the prescribed factor when the
second flow after division by two has magnitudes at most
\(3/2\) **also on the matching**, and at least one there.
Our test allows larger matching readings. We do not assume that
an arbitrary five-flow has a cyclically oriented spanning factor.

## Comparing several orientations

Suppose \(F\) has \(2m\) odd cycles, \(m\ge3\). Use \(N,H\)
as above and put \(R=F-N\) on the same vertex set. The components
of \(R\) are pairs and one triple centred at each mark. The two
neighbors of a mark in \(F\) are its tips. The graph \(H\)
has \(m\) paths of odd length with the marks as ends, and
some even cycles. These alternating signs are the elementary
version of the path switches in
[Mazzuoccolo and Steffen, Lemmas 2.3–2.4](https://arxiv.org/pdf/1412.5398#page=4).

Take \(q>0\) tests, with \(q\) divisible by four. A sign label is
a word in \(\{0,1\}^q\), with one denoting a positive sign.
On an edge of \(H\) the labels must be complementary. Use mark
labels at pairwise Hamming distance at least \(q/2\).
For instance, take \(q\) a power of two at least \(m\), index
the tests by \(x\in\mathbb F_2^{\log_2 q}\), and use a different
linear form \(a\cdot x\) for the first end of each path, including
the zero form if desired. The other end gets its complement.
Differences of distinct linear forms are balanced. The cycle
labels can be chosen freely subject to alternation.

For a mark \(z\) with label \(s_z\), form a set \(U_z\) by
starting at \(z\) and repeating two operations until stable.

1. Include the whole \(R\)-component of every included vertex.
2. At any included vertex with sign label complementary to
   \(s_z\), include both its neighbors in \(H\).

The second operation only uses vertices of degree two in \(H\)
unless a different mark has already been reached. Stop immediately
if another mark is reached.

**Theorem 2 (separating the labels).** Suppose every cyclic cut
has size at least \(\lambda\), where \(\lambda\ge 5m-8\).
Put \(\lambda_o\) equal to the smallest odd integer at least
\(\lambda\). If none of the \(q\) matching orientations passes
(1), the sets \(U_z\) are disjoint, each contains just its own
mark, and
\[
           \sum_z \min\{\lambda_o,\ |U_z|+2,\ 6m-1\}
                         \ \le\ 4(5m-4).                           \tag{2}
\]
An intersection or a strict violation therefore gives an integer
five-flow in one of the tested orientations.

### The cut of a failed test

Take a positive shore in (1), with \(i=0\). Denote its sign sum
by \(d\), its boundary by \(k\), the number of marks disagreeing
with membership by \(t\), and the number of crossing \(R\)-edges by
\(r\). Let \(v\) count crossing \(N\)-edges with negative end inside.
Cancellation on the two matchings gives \(d\) exits of \(M\) and
\(d-m+t+2v\) of \(N\). Thus
\[
        a=2d-k=m-t-r-2v,\qquad
        d<3a,\quad d\equiv a\pmod 2,\quad k\le5a-4 .
\]
Both sides contain a whole odd cycle. In fact each contains
at least \(m-t\) marks, and at most
\((k-d)/2=(d-a)/2\le a-1\) factor cycles split. This also proves
the cyclicity used in the
[separated pair argument](FIVE_FLOW_PAIRS.md#a-separated-pair-in-each-failed-cut).
Since \(k\ge5m-8\), we have \(a=m\). Hence \(t=r=v=0\).
Every crossing edge is in \(H\) with its positive end inside,
each mark belongs to the shore precisely when positive, and
\(k\le5m-4\).

### The simultaneous count

Choose one such shore per test and give each vertex its
membership word \(w(v)\) in the \(q\) shores. It is constant
on every component of \(R\). At each mark \(z\) it equals
\(s_z\). If \(w(v)=s_z\) and the sign label at \(v\) is its
complement, no incident edge can cross any test shore. Thus
every vertex reached in the construction of \(U_z\) has word
\(s_z\), proving the first two conclusions.

For integers \(j=0,\ldots,q/4-1\) let
\[
                B_{z,j}=\{v:\operatorname{dist}(w(v),s_z)\le j\}.
\]
Each ball is a union of components of \(R\), contains \(U_z\)
and has just one mark. Its order and cut size are odd. Its
complement contains at least \(3(2m-1)\) vertices. If both sides
have cycles, its cut costs at least \(\lambda_o\). Otherwise
use the cubic forest formula, which gives \(h+2l\) exits for
a forest of order \(h\) with \(l\) components. This proves
the individual lower bound in (2) for every ball.

An edge with endpoint words \(x,y\) pays for at most
\(\operatorname{dist}(x,y)\) ball boundaries, including all
centres and levels. Indeed put \(D=q/4\). A word is strictly
within \(D\) of at most one centre. If the ends are close
to the same centre or only one is close to any centre, the
claim follows by the triangle inequality. If they are close
to different centres at respective distances \(d_1,d_2\), the
number of crossings is \(2D-d_1-d_2\), at most the distance
between the words since the centres are at least \(2D\)
apart. The sum of word distances on all edges equals the
sum of the original \(q\) cut sizes. Thus \(q/4\) times the
left side of (2) is at most \(q(5m-4)\). \(\square\)

## Four marks suffice at eight

**Theorem 3 (six odd cycles).** Let \(m=3\) and \(\lambda\ge8\).
Say a mark is covered when one of its tips has sign label
opposite to the mark throughout the tests. If four distinct
marks can be covered in the four tests with path end labels
\[
           (0011,1100),\qquad (0101,1010),\qquad (1001,0110),
\]
then \(G\) has a nowhere-zero integer five-flow. This includes
the case where four marks have tips on four distinct cycle
components of \(H\).

The six labels have minimum distance two. The four tests and
their simultaneous reversals run through the eight choices of
path signs. The girth of \(G\) is at least eight. Indeed a shorter cycle
uses a factor edge
at each of its vertices since \(M\) is a matching. It meets at
most three factor cycles and misses a whole odd cycle, giving
a forbidden cyclic cut. A covered mark adds both neighbors
of its specified tip in \(H\) to its triple. Neither can lie
in the triple, and they cannot belong to the same pair of
\(R\), by girth. Meeting another triple would already contradict
Theorem 2 under failure. Thus each covered mark contributes
at least seven vertices and at least nine units to (2). Each
other mark contributes at least five. This proves the claimed
\(46>44\) contradiction. On four distinct cycles the required
phases can plainly be set independently. \(\square\)

With **three** covered marks the same argument leaves at
most two units of slack. More precisely, if all four tests
fail, at least two of the other three marks must have membership
cells consisting of their triples alone. A larger cell has
order at least five and costs at least seven instead of five,
by the same forest bound. Two such increases would exceed
44. Moreover, among edges with neither endpoint in a mark
cell, at most two can join different membership words. Each
uses at least one unit of the slack since it pays for no
mark boundary. These conclusions hold for every simultaneous
choice of failing shores as in Theorem 2.

More generally for \(m\ge3\), \(\lambda\ge\max(8,5m-8)\),
and girth at least eight, the same count gives sufficiency of
\(r\) covered marks whenever \(10m+4r>20m-16\), using the
linear-form tests above. A larger propagated set can improve
its term further in (2).

### Testing coverage for a fixed marking

Use the following rule on the **original** \(H\). On a path,
a tip works exactly if it lies on the path of its own mark
and is at odd distance from that mark. Other paths have
different pairs of labels. On an even cycle choose a starting
vertex. Each incident tip requests a unique label there, obtained
by transporting the complement of the mark label back along the
cycle, complementing at every step. The two directions agree.
A cycle can meet all requests of one label simultaneously.
In particular two opposite ends of one path may both use a
single cycle if their respective tips are at odd distance on it.

Keep the set of automatically covered marks from the paths.
For each cycle in turn, replace every current set by its unions
with each of that cycle's request groups, retaining all distinct
outcomes. A cycle with no requests does nothing. Omitting a
nonrequested phase on other cycles cannot reduce the maximum.
This computes the maximum by induction, with at most 64 sets
at any step for six marks.

### A phase that fails on a graph where the other phase works

Take six 9-cycles on the successive blocks of nine vertices
numbered \(0,\ldots,53\), and a 54-cycle with vertices
\(54,\ldots,107\), each cycle in the displayed order. Join
\(54+j\) to position \(j\) in the following list, starting at
position zero.

~~~text
24 35 11  1 32 23 41 50 19 29  6 17 25 33 44 48 40 52
12  8 47 37  4 16 21 28  2 13 42 53 20 31  9  0 22 34
36 45  5 14 18 27 46 39 30 26 51 43  3 10 49 38  7 15
~~~

There are no matching edges between odd cycles. The graph
has girth eight and cyclic edge-connectivity eight, as checked
below. No assertion about minimum oddness is needed.

In phase zero on the long cycle, take the pairs of consecutive
positions starting at even positions. Each path through such
a pair joins two vertices on the short cycles. Replacing it by
one edge preserves alternating signs at its ends since the
path length is three. This gives three identical components,
each joining two 9-cycles by the permutation
\[
                       (0,2,4,1,7,5,8,6,3).
\]
In each component the 81 mark pairs have maximum coverage zero
in eight cases and one in the other 73. Thus no marking in
phase zero can cover four marks.

In phase one start the pairs at odd positions, wrapping around.
Use marks \(0,9,18,28,36,47\). The path pairs are \(0,18\),
\(9,28\) and \(36,47\). Marks \(18,36\) have suitable tips
on their own paths. Marks \(9,28\) can use the same cycle
via tips \(10,27\) at odd distance. Thus
Theorem 3 applies.

### Checking the example

The checker verifies girth by shortest paths. For the lower
bound on cyclic connectivity it checks eight edge-disjoint
routes between every two disjoint sets consisting of the
endpoints of an edge and all their neighbors. It uses both
directions of each unit edge with cancellation allowed, so
integral routing suffices.

Here is why these tests suffice. A smallest cyclic cut of
size at most seven has minimum degree two on either shore,
since moving a vertex with at least two exits preserves cycles
and reduces the cut. In one shore write \(k\le7\) for the
number of degree-two vertices and \(d\) for the number of
degree-three vertices. We have \(d>0\) by girth and \(d\)
is even by parity. If the degree-three vertices are independent,
\(3d\le2k\), so the order is at most eleven. Growing three
levels from a degree-three vertex gives at least
\(1+3+3+3=10\) vertices by girth, so \(d\ge4\). Now \(d=4\)
and at most one edge joins degree-two vertices since
\(2k-3d\le2\). At least two of the three second-level vertices
therefore have degree three. The third level has at least five
vertices, a contradiction. Both shores thus contain a tested
set. An eight-cycle and the exhibited cycle in its complement
supply the upper bound.

Run from the root with assertions enabled.

    python3 research/combinatorics/replay/check_five_flow_labels.py

The internal run with Python 3.12.3 checked 10,773 disjoint
pairs. All four orientations in phase one with the indicated
signs gave integer five-flows. On the Petersen graph with the
spokes as matching, 20 of the 32 orientations passed (1) and
all cyclic orientation tests agreed. The checker also tests the
word-distance bound for four and eight tests. The uniform
results are written proofs.

## A fixed factor on which every choice falls short

**Theorem 4 (two unsuccessful phases).** There is a simple
cubic graph of girth and cyclic edge-connectivity nine, with a
specified factor of six 9-cycles and one 54-cycle, for which the
maximum number of covered marks over **both phases and all
markings** is three. The graph has a five-flow. The factor
has no matching edge joining distinct odd cycles.

Use the same vertex numbering and cycles as before. Write a
short-cycle vertex as \((i,x)\) with number \(9i+x\), with
\(i\) modulo six and \(x\) modulo nine. Use the permutation
\(p=(0,2,4,1,7,5,8,6,3)\) of the preceding example. Starting
at \((0,0)\), iterate
\[
           (i,x)\longmapsto
           (i+1,\ p(x)+5\,\mathbf1_{\{i=5\}}).
\]
Match the \(j\)-th vertex of this orbit, starting at \(j=0\),
to \(54+j\). The first coordinates return every six steps.
At these returns the successive second coordinates are
\(0,5,1,8,2,6,3,4,7,0\), so this is a single orbit of length 54.

After replacing each three-edge path through an alternating
pair on the long cycle by a single edge, phase zero pairs the
cycles \(01,23,45\), and phase one pairs \(12,34,50\). Here
the digits denote cycle indices. In each of the six pairings
the new edges follow \(p\), up to a rotation of the receiving
cycle. Thus the same 81-case computation proves the maximum
three for **each** phase. The choices in distinct components
are independent, and the achievable one per component uses
the assigned label of that component's path or its complement.
The four-test labels on different paths do not change this
calculation. This proves the claim without enumerating all
\(2\cdot9^6\) markings and phases.

For a five-flow use marks \(0,9,18,27,36,45\), and on each
path assign the smaller endpoint a positive sign. On each
cycle of \(H\) start positive at its least vertex. Alternate
along \(H\) and orient the matching from positive to negative.
Both phases pass integral routing with the displayed factor
directions, as verified by the checker.

### Connectivity at nine

The shortest-path check gives girth nine and one short cycle
has exactly nine exits with another cycle in its complement.
The routing check now uses the closed neighborhoods of
three-vertex paths. There are 37,260 disjoint pairs, and the
checker routes nine units between each pair.

Suppose a smallest cyclic cut had size \(k\le8\). In one
shore again use \(d\) vertices of degree three and \(k\)
of degree two. If there is no three-vertex path of degree-three
vertices, each degree-three vertex has at least two neighbors
of degree two. Thus \(d\le k\), so \(n=d+k\le16\). We have
\(d>0\) by girth. Growing four levels from one degree-three
vertex gives \(n\ge1+4\cdot3=13\).

For clarity we give the short walk bound needed to exclude
this interval. Start with a uniform directed edge of the
shore and continue uniformly without immediate reversals.
Each next directed edge is again uniform by summing the
probabilities of its predecessors. The chance to extend at
a vertex of degree three is \(\alpha=3(n-k)/(3n-k)\).
If \(J_j\) counts these extensions in \(j\) steps, each
resulting walk has probability \(2^{-J_j}/(3n-k)\).
The number of walks of length \(j+1\) is therefore
\((3n-k)\mathbb E[2^{J_j}]\). From each start, the walks
of lengths zero through four have distinct endpoints by girth.
Using \(2^a\ge 1+a\) for nonnegative integers gives
\[
 n\ge 1+(3-k/n)(4+6\alpha)
    \ge 1+(3-8/13)(4+6\cdot15/31)>16 .
\]
This is the first linear bound in the
[short walk argument](FIVE_FLOW_NINE.md#sizes-of-shores).
Both shores must therefore contain a tested neighborhood.
This proves the claimed connectivity and completes the proof.
\(\square\)

The second example rules out a universal assertion for an
arbitrary prescribed factor, even at nine. It makes no claim
about a minimum-oddness factor or the best choice of factor
in that graph.

## Remaining implication

The matching criterion covers cuts of arbitrary size for a
chosen orientation. A proof that some orientation always passes
on a suitable factor would settle the conjecture by the
[cubic reduction](FIVE_FLOW_LOCAL.md#the-small-cut-reduction).
Theorem 2 uses the connectivity hypothesis to ensure that no mark
disagrees and no edge of \(R\) crosses. Theorem 3 still requires
a favorable choice of the alternating edges and marks. Failure
of the coverage test on a fixed choice does not preclude a flow.
The first example requires varying the phase on the even cycle.
The second shows that all such variations can still fall short
for a prescribed factor.
