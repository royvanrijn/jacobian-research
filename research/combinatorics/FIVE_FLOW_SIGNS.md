# Five-flows from four path sign choices

Let \(G\) be a connected bridgeless loopless cubic multigraph.
Write \(c(S)=|\delta(S)|\). A cyclic cut has a cycle on each side.
Let \(F\) be a spanning 2-factor with \(2m\) odd cycles, \(m\ge2\).
Set
\[
                            K=5m-4 .
\]

**Main bound.** For \(m\ge3\), cyclic edge-connectivity
\(\lambda_c(G)\ge 5m-5\) suffices for a nowhere-zero five-flow.
Given the factor, [four integral routing tests](#four-cuts-at-one-less-connectivity)
suffice. Taking a factor with the fewest odd cycles gives
\[
              \lambda_c(G)\ge 5\omega(G)/2-5,\qquad \omega(G)\ge6
\]
as a sufficient condition in terms of oddness \(\omega\).
For oddness six this gives ten.
[Steffen, Theorem 1](https://arxiv.org/pdf/math/0607077v2#page=2)
gives \(5\omega/2-3\). His Theorem 2 has a different hypothesis
concerning cuts separating whole odd cycles of a minimum 2-factor.
We use cyclic connectivity in the comparison of cuts below.

**Theorem 1 (path signs).** If every cyclic cut has size at least
\(K\), then \(G\) admits a nowhere-zero five-flow. Given \(F\),
at most two prescribed sign tests suffice for even \(m\), and at
most three for odd \(m\). Each test is an integral routing problem.

The starting point is Steffen's alternating paths and the use of
two different sign choices by
[Mazzuoccolo and Steffen, Lemmas 2.3–2.4 and Section 3](https://arxiv.org/pdf/1412.5398#page=4).
Their Theorem 1.2 covers oddness at most four at cyclic
connectivity six. At the endpoint \(K\), every failure here
produces a minimum cyclic cut. For odd \(m\), the changes from
one failing choice to others of the same parity turn out to
be pairwise orthogonal binary vectors. The three tests are
chosen to violate exactly that constraint. At connectivity
\(K-1\) a difference of two shores can itself have a cyclic
cut of size \(K-1\), so the small-difference step (4) loses
its justification. Theorem 4 instead uses the parity of all
cells formed by four cuts.

## From signs to flows

Let \(M=E(G)\setminus E(F)\), a perfect matching. Mark one
vertex on each odd cycle of \(F\). Choose a matching \(N\) in
\(F\) covering all vertices except the marks, alternating on
each even cycle and matching the remaining path on each odd
cycle. In \(H=M\cup N\) there are \(m\) paths and some even
cycles. The paths join marks in pairs and have odd length
since both end edges belong to \(M\).

Give vertices alternating signs \(b_v=\pm1\) on each component
of \(H\), so \(\sum_v b_v=0\). Fix the signs on the even cycles
of \(H\) arbitrarily. Relative to any starting choice on the
paths, \(x\in\mathbb F_2^m\) negates every sign on each path
with \(x_i=1\).
Write \(b(S)=\sum_{v\in S}b_v\). The test passes if
\[
                         5b(S)\le 3c(S) \quad (S\subseteq V(G)).     \tag{1}
\]
Taking complements gives the other sign.

Here is a direct proof of the balanced valuation test used in
[Theorem 2.1 of Mazzuoccolo and Steffen](https://arxiv.org/pdf/1412.5398#page=3)
in the form needed here. Orient the edges arbitrarily and let
\(B\) take outward minus inward sums. Seek integral \(y\) with
\[
           0\le y_e\le3,\qquad By=(5b+3B\mathbf1)/2.
\]
The right hand side is integral by cubicity, has total zero,
and by (1) sums on each set to at most three times the number
of outgoing edges. Start with zero and send units from vertices
with positive remaining demand to those with negative remaining
demand along residual arcs, increasing a forward edge below
three or decreasing a backward edge above zero. If no such path
exists, the set reachable from positive remaining demands has
positive total remaining demand, all outgoing edges at capacity
and all incoming edges at zero. This contradicts the cut condition.
Each step decreases the sum of positive remaining demands.

Now \(2y-3\mathbf1\) has entries in \(\{-3,-1,1,3\}\)
and boundary \(5b\). Reducing modulo five gives a full word
and [lifting](FIVE_FLOW.md#counting-and-lifting) gives the
integer flow. Different passing choices yield distinct words,
since the four entries are distinct modulo five and the lift
to this four-element set recovers \(b\).

## The cut at equality

**Lemma 2 (shape and size).** Under the hypotheses of Theorem 1,
let \(X\) violate (1). Its cut is cyclic of size \(K\), with
\(3m-2\) edges of \(M\), \(2m-2\) of \(N\) and no others. The
marks in \(X\) are exactly the positive ones. Both shores have
at least \(3K-8\) vertices if \(m\ge3\), and at least nine if
\(m=2\).

**Proof.** Put \(d=b(X)\), \(k=c(X)\), and let \(l\) be the
sum of the signs on the marks in \(X\). Internal matching edges
cancel. There are at least \(d\) crossing edges of \(M\) and
at least \(d-l\) of \(N\). Put \(a=2d-k\). Then
\[
       a\le l\le m,\qquad d<3a,\qquad d\equiv a\pmod2 .
\]
The strict inequality is the failure of (1). The parity follows
from \(d\equiv |X|\equiv k\pmod2\). Hence \(a>0\),
\(d\le3a-2\) and \(k\le5a-4\).

Each side has at least \(l\) marks, and at most
\((k-d)/2=(d-a)/2\le a-1\) cycles of \(F\) are split by the cut.
Thus both sides contain a whole odd cycle. Cyclic connectivity gives
\[
                     K\le k\le5a-4\le5m-4=K .
\]
All bounds are tight, giving the asserted signs and edge counts.
In particular \(X\) is a union of components of \(F-N\), which
are pairs and the three-vertex paths centred at the marks.
This last observation will give parity for intersections of shores.

The girth of \(G\) is at least \(K\). Indeed, for a shortest
cycle of length \(g\) there are at least \((2m-1)g\) vertices
outside it, with at most \(g\) edges to the cycle. A nonempty
induced forest on \(h\) vertices in a cubic graph has at least
\(h+2\) outgoing edges. Thus the complement contains a cycle
and \(g\ge K\).

Let \(U\) be either shore, of order \(h\). It contains a whole
odd cycle and the triples of \(m-1\) further marks, so
\(h\ge K+3(m-1)\). This suffices for \(m=2\). For \(m\ge3\)
the induced graph has minimum degree at least two, since moving
a vertex of internal degree at most one preserves the two cycles
and decreases the cut. Its average degree is
\[
              \bar d=3-K/h\ge40/17 .
\]
We give the short walk count behind the
[irregular Moore bound of Alon, Hoory and Linial, Theorem 1](https://web.math.princeton.edu/~nalon/PDFS/ahl1.pdf#page=2).
Start a walk on a uniform directed edge of the induced graph
and choose subsequent edges uniformly without immediate reversal.
Each directed edge stays uniform, since the incoming transition
probabilities sum to one. The probability of being at a vertex
of degree three at each step is
\(\alpha=3(h-K)/(3h-K)\ge9/20\).
For a walk of length \(i\ge1\) its reciprocal probability is
\(h\bar d\,2^J\), where \(J\) counts the internal steps made
from a degree-three vertex. The expected reciprocal counts the
walks and is at least \(h\bar d\,2^{(i-1)\alpha}\) by convexity.

Up to length \(r=\lfloor(K-1)/2\rfloor\) all such walks from
a given vertex have distinct endpoints including the empty
walk, by girth. Divide the total count by \(h\). Since
\(2^{9/20}>27/20\),
\[
                  h\ge1+\frac{40}{17}\sum_{j=0}^{r-1}(27/20)^j .
\]
At \(m=3\) the right hand side is \(1660701/68000>24\),
giving \(h\ge25=3K-8\). Each increase of \(m\) adds at least
two terms worth together more than 15, the increase of
\(3K-8\). This proves the size bound. \(\square\)

## Comparing failures

**Lemma 3 (parity and orthogonality).** Under the hypotheses of
Theorem 1 fix all choices except the path signs.

* For even \(m\), all failing vectors have the same Hamming weight
  parity.
* For odd \(m\), within either parity class the failing vectors lie
  in a translate of a self-orthogonal binary subspace. There are at
  most \(2^{(m-1)/2}\) failures in that class.

**Proof.** A set and its complement both of size at least \(K-2\)
have cut size at least \(K\), by the forest count or cyclic
connectivity. We use repeatedly the direct cut identities
\[
 \begin{split}
 c(X\setminus Y)+c(Y\setminus X)&\le c(X)+c(Y),\\
 c(X\cap Y)+c(X\cup Y)&\le c(X)+c(Y).
 \end{split}                                                       \tag{2}
\]
The two slacks are respectively twice the number of edges from the
intersection to the outside of the union, and twice those
between the differences.

Choose one violating shore \(X_x\) for each failing vector \(x\).
Write \(X=X_x,\ Y=X_y\). Every component of \(F-N\) is intact
in both cuts. Each difference contains one mark per path on
which the two choices differ, and no other marks. Pairs have
even order, triples odd. Cubicity therefore gives
\[
 c(X\setminus Y)\equiv c(Y\setminus X)\equiv |x+y|\pmod2,           \tag{3}
\]
where the last bars denote Hamming weight.

Suppose this parity differs from that of \(K\). By (2) one
difference has cut size at most \(K-1\). Its complement contains
a whole cyclic shore, so the difference is a forest of order
at most \(K-3\), allowing also the empty set. In particular
if \(|X|\le|Y|\) we have
\[
                          |X\setminus Y|\le K-3                     \tag{4}
\]
regardless of which difference was a forest.

For \(|X|\le|Y|\), both \(X\cap Y\) and the complement of
\(X\cup Y\) are obtained by losing at most \(K-3\) vertices
from \(X\) and \(V(G)\setminus Y\), respectively. Lemma 2
leaves at least \(K-2\) in each. The second inequality of (2)
forces
\[
                       c(X\cap Y)=c(X\cup Y)=K .                   \tag{5}
\]
When \(m\) is even, \(K\) is even. If \(|x+y|\) is odd, the
intersection has \(m-|x+y|\) marks, hence odd order and odd
cut size, contradicting (5). This proves the first assertion.

Now let \(m\) be odd, so \(K\) is odd. Restrict to a nonempty
parity class of failures. Choose \(x\) giving a **smallest**
shore \(X\) in this class. For every other \(y\) in the class,
\(|x+y|\) is even, so (4) and (5) apply simultaneously with
this same \(X\).

For any two such choices \(y,z\), put \(Y=X_y,\ Z=X_z\).
The sets \(X\cap Y\) and \(X\cap Z\) each have cut size \(K\).
Their intersection contains at least
\[
                    (3K-8)-2(K-3)=K-2
\]
vertices and the complement of their union contains the
complement of \(X\). Apply (2) to these two intersections.
Both resulting cuts again have size \(K\). In particular
\(X\cap Y\cap Z\) has odd order, hence an odd number of marks.
Their number is
\[
    m-|\operatorname{supp}(x+y)\cup\operatorname{supp}(x+z)|.
\]
Both supports have even size, so their overlap is even. Thus
\((x+y)\cdot(x+z)=0\) over \(\mathbb F_2\). This also holds for
repeated choices and for a zero difference. Their span lies
in its orthogonal complement and has dimension at most
\(\lfloor m/2\rfloor\). This proves the second assertion. \(\square\)

## The prescribed tests

For even \(m\) try the zero vector and the first unit vector.
For odd \(m\ge3\) try
\[
                   0,\qquad e_1+e_2,\qquad e_1+e_3 .                \tag{6}
\]
In the first case the two parities differ. In the second,
the vectors are all even, but the two differences from zero
have dot product one. Differences between elements of any
translate of a self-orthogonal space belong to that space.
Consequently Lemma 3 rules out simultaneous failure in either
case. Routing as in (1) proves Theorem 1.

If \(H\) has \(q\) cycle components we can choose their signs in
\(2^q\) ways. Counting the distinct resulting words gives
\[
 F_G(5)\ \ge\ 2^q
 \begin{cases}
  2^{m-1},&m\text{ even},\\
  2^m-2^{(m+1)/2},&m\text{ odd}.
 \end{cases}                                                       \tag{7}
\]
For \(m=3\), at least four of the eight path choices work for
each fixed choice on the cycles. In this range the
[cubic remainder](FIVE_FLOW_CUBICS.md#the-exact-test) is nonzero
for the constant test, and dividing (7) by \(5^\beta\)
gives a positive lower bound for the
[relative prime density](FIVE_FLOW.md#the-arithmetic-readings).
Here the flow dimension \(\beta\) is \(|E(G)|-|V(G)|+1\).

## Four cuts at one less connectivity

**Theorem 4 (four tests).** Let \(m\ge3\) and suppose all cyclic cuts
have size at least \(L=5m-5=K-1\). With any fixed starting signs
the four choices
\[
              0,\quad e_1+e_2,\quad e_1+e_3,\quad e_2+e_3             \tag{8}
\]
cannot all fail. In particular
\[
                            F_G(5)\ge 2^{q+m-2}.                     \tag{9}
\]

The cosets of the four-element subspace in (8) partition the
path choices. Thus (9) follows from the assertion about (8) and
the distinct-word argument after (1). We prove that assertion
by comparing the total size of four cuts with the sum of four
cuts obtained by mapping their membership patterns to a tree.

### The shores and their cells

Suppose all four choices fail. Take one violating shore for each.
The first part of Lemma 2 through the existence of a whole odd
cycle on each side still applies. Now
\[
                5m-5\le k\le 5a-4\le5m-4,
\]
so \(a=m\), and \(k=2d-a\equiv m\pmod2\) excludes \(k=L\).
Hence all four cuts have size \(K\), with the same matching
counts, intact pairs and triples, and positive marks as in
Lemma 2. The girth argument gives girth at least \(L\).

Label a vertex by its four membership bits in the chosen shores.
A cell consists of all vertices with one label. Call it large
if it contains at least \(L-2\) vertices. Every cut separating two
large cells has size at least \(L\), since a forest on at least
\(L-2\) vertices has at least \(L\) exits.

We first show that **each side of each cut contains a large cell**.
For a shore of one cut, its whole odd cycle and the other triples
give at least \(L+3(m-1)\) vertices. If a vertex has internal
degree at most one, remove it. This keeps both cycles and decreases
the cut by at least one, so the new cut has size \(L\) and no
further removal is possible. The resulting induced graph, possibly
unchanged, has minimum degree two, order \(h\ge8m-9\) and boundary
\(k'\le K\).

Here is the edge version of the walk count in Lemma 2. Set
\[
 s=\lfloor L/2\rfloor-1,\qquad
 \alpha=\frac{3(h-k')}{3h-k'},\qquad
 T(t)=2^{\lfloor t\rfloor}(1+t-\lfloor t\rfloor).
\]
From both ends of a uniform edge count nonbacktracking extensions
away from the edge through length \(s\), including the two ends.
All endpoints are distinct since \(2s+1<L\). For a uniform
orientation of the initial edge the expected number of extensions
of length \(j\) equals \(\mathbb E 2^J\) by the same reciprocal
probability count, now conditional on the initial directed edge.
Stationarity gives \(\mathbb E J=j\alpha\) unconditionally. Since
\(T\) is convex and agrees with \(2^t\) on integers, we have
\[
                      h\ge 2\sum_{j=0}^s T(j\alpha).                \tag{10}
\]
For \(m=3\) take \(s=4,\ k'\le11\). Substituting each successive
lower bound on \(h\) into \(3(h-11)/(3h-11)\) and rounding (10)
up gives
\[
                     15\to18\to23\to30\to36\to40.
\]
For \(m\ge4\) start with \(h/K\ge23/16\). The following bounds
apply in succession, using \(k'\le K\).

| Assumed minimum \(h/K\) | Minimum \(\alpha\) | Right side of (10) at this \(\alpha\) and \(m=4\) | Implied minimum \(h/K\) |
| --- | --- | --- | --- |
| \(23/16\) | \(21/53\) | \(2036/53\) | 2 |
| 2 | \(3/5\) | 70 | 4 |
| 4 | \(9/11\) | \(1542/11\) | 8 |

Indeed \(K=16\) at \(m=4\), and each increment of \(m\) adds
at least the value of the two terms with indices 7 and 8 to the
initial sum or larger terms thereafter. Including the factor two,
these increments exceed 10, 20 and 40 in the respective rows.
Thus for \(m\ge4\) the original shore has at least \(8K\) vertices
spread over only eight possible cells, as desired.

For \(m=3\) each original shore has at least 40 vertices. If a
shore \(U\) has only cells of size at most seven, they are forests
by girth. There are at least six nonempty cells. The number of
edges inside \(U\) joining different cells is at least
\[
          (3|U|-11)/2-(|U|-6)=(|U|+1)/2>20 .
\]
Each such edge crosses at least one of the other three cuts.
Each of those cuts leaves at most \(4\cdot7=28\) vertices of
\(U\) on either side. Thus each splits the outside of \(U\)
into two sets of order at least \(40-28=12\). Both sets have
boundary at least ten, so at least \(\lceil(20-11)/2\rceil=5\)
edges between them cross that cut outside \(U\). The other three
cuts together would cost more than \(20+15>33\). This proves the
large cell assertion in all cases.

### Mapping the cells to a tree

Collapse each cell to its label, keeping parallel edges and
discarding loops. Replace an edge between labels by a shortest
path of the four-dimensional cube, identifying each intermediate
label with the corresponding cube vertex. Call the resulting
multigraph \(D\), including unused labels as isolated vertices.
Its number of edges is exactly
\[
             |E(D)|=\sum_{i=1}^4 c(X_i)=4K=4L+4.                  \tag{11}
\]
Every cut of labels in \(D\) costs at least the original cut of
cells, since an edge with separated endpoints still crosses.
Each degree retains the parity of the order of its original
cell, by cubicity and the two incidences per intermediate visit.

The intact pairs and triples make this parity the parity of
the number of marks. On the first three paths, (8) gives the
six distinct labels of weight two at their ends. The other
paths contribute \(m-3\) marks to each of the labels 0000
and 1111. Consequently there are six odd-degree labels for odd
\(m\), and eight for even \(m\). They all have the same weight
parity and are pairwise nonadjacent in the cube. Every such label
has degree at least five in \(D\). Its original cell contains a
triple, its complement contains a large cell, and either the
forest count or cyclic connectivity gives at least five exits.

Choose an inclusion-minimal set of large labels on which each
of the four bits takes both values. Call them terminals. There
are two, three or four. Indeed when there are at least three,
each terminal must be the unique representative of one bit
value in some coordinate, and these coordinates are distinct.
We may permute and complement coordinates. This preserves the
common parity property of the odd-degree labels.

In each case map the cube to a tree with four edges and the
terminals as its leaves. Each leaf has a singleton preimage.
Each cube edge maps to a single edge or to a point. At all but
at most one cube vertex, the neighbors whose images differ
from its own go in at most two tree directions.

* Two terminals are opposite. Take them as 0000 and 1111 and
  map by weight to a path of length four.
* For four terminals each coordinate isolates one. Take the
  terminals as the unit vectors and map every other label to
  the centre of a four-leaf star. Only 0000 sees more than two
  directions.
* With three terminals the four coordinates isolate them with
  multiplicities 1, 1, 2. Identify labels with subsets of
  \(\{1,2,3,4\}\), writing 34 for \(\{3,4\}\), for instance.
  The leaves are 1, 2 and 34. Join 1 and 2 directly to a centre
  and join 34 to it via an intermediate vertex. Map the four
  neighbors of 34 to that intermediate vertex and the remaining
  nonterminals to the centre. Among labels mapping to the centre,
  only the empty set neighbors both 1 and 2 while also seeing
  the intermediate vertex. Indeed the only other common neighbor
  is 12, which has no neighbor at distance one from 34.

### The extra five edges

For any map keeping the terminals fixed, sum tree distances over
the edges of \(D\). This cost is the sum of the four cuts obtained
by deleting each tree edge in turn and pulling the two parts
back to the labels. Each cut separates large cells. Hence the
cost is at least \(4L\).

Start with the map just given. Every collapsed edge contributes
one unit of slack between (11) and this cost. For each odd-degree
nonterminal other than the possible exceptional label we can
account for at least one unit as follows.

* If an incident edge collapses, charge that edge. No two such
  labels share an edge.
* Otherwise all incident edges go in at most two directions,
  with multiplicities summing to an odd number. Move this
  label one tree step in the strict majority direction. The
  cost drops by at least one.

All moves can be made together since the moved labels are
independent in \(D\). If \(L\) is even, each odd-degree terminal
also contributes one. Its leaf still has singleton preimage
after the moves, since entering it would require adjacency to
this odd-degree terminal. Its cut therefore has odd size and
costs at least \(L+1\). These leaf edges are distinct.

For odd \(m\), \(L\) is even. The six odd-degree labels give
at least five extra units after allowing one exception. For
even \(m\) there are eight such labels. In the three-terminal case
the labels 1, 2 and 34 have different weight parities, so at
most two are odd-degree labels. In the star all four leaves have the same
parity. Thus whenever fewer than four terminals are odd there
are in fact at most two, leaving at least five contributions
even after one exception. If all four are odd, every label of
weight three is odd and all its incident edges collapse under
the star map. One such label already gives at least five units.

We have obtained \(|E(D)|\ge4L+5\) in every case, contradicting
(11). This proves Theorem 4. In particular the density lower
bound at this connectivity is \(2^{q+m-2}/5^\beta\).

## A failing first choice

The [checker](replay/check_five_flow_signs.py) supplies a labelled
36-vertex example. Run it from the repository root with Python
3.12.3 and the standard library.

```sh
python3 research/combinatorics/replay/check_five_flow_signs.py
```

The specified factor has four seven-cycles and one eight-cycle.
The first 18 vertices have sign sum four and cut size six,
with four edges of \(M\) and two of \(N\). Thus (1) fails by
two. Reversing either path or both gives three different verified
full words. This tests the chosen factor without claiming that it
minimizes oddness.

For the cyclic connectivity check fix a spanning tree and specify
the tree edges crossing a cut. This determines the shore up to
complement by parity along tree paths. The checker inspects all
\(\sum_{i=1}^5\binom{35}{i}=384167\) subsets and verifies that the
smaller shore of each cut below six is a forest by leaf removal.
The six-cut displayed above is cyclic. Further controls check the sign
patterns for \(2\le m\le20\), the exact arithmetic of (10), and the
cube maps and parity counts for all minimal terminal sets.
The general proof uses no enumeration.

## Remaining range

In a smallest counterexample in the
[reduced cubic class](FIVE_FLOW_MOMENTS.md#columns-and-tangencies)
this gives
\[
           6\le\lambda_c(G)\le 5\omega(G)/2-6,\qquad \omega(G)\ge6 .
\]
In particular oddness six leaves cyclic connectivity six through
nine. At \(K-2\) four failed choices could have total size
\(4K=4(K-2)+8\). The five extra units proved here would no longer
force a contradiction even with large cells. For still lower
connectivity the exact cut size and intact cells also require
new arguments. Universal five-flow positivity remains open.
