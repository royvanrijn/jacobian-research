# How much of a six-matching cover can a five-cycle cover retain?

Take six perfect matchings using every edge twice. Their complements
are even subgraphs. Can three independent combinations of the
complements still see every edge and be retained in the span of
a five-cycle double cover?

On the Petersen graph the answer is always yes. Here we count
on cyclically four-edge-connected snarks where both covers exist
but the answer is usually no. On the rings of \(18r\) vertices
below the success probability is asymptotic to
\(10(0.83608658\ldots)^r\). Typically every attempted transfer
changes a positive fraction of the edge labels. This closes the
[question left by the three-edge cut construction](HECKE_BERGE_FULKERSON.md#arithmetic-scope-and-replay).

## The graphs and the count

Write \(P\) for the Petersen graph. Number its outer cycle \(0\) to \(4\),
join \(i\) to \(5+i\), and join \(5+i\) to \(5+((i+2)\bmod 5)\).
Make three pieces, each with a left and a right pair of dangling edges.
The table specifies their surviving endpoints in order.

| Piece | Deleted | Left | Right |
|---|---|---|---|
| \(X\) | vertices \(0,1\) | \(4,5\) | \(2,6\) |
| \(Y\) | edges \(01,23\) | \(0,1\) | \(2,3\) |
| \(Z\) | edges \(01,38\) | \(0,1\) | \(3,8\) |

Read a word \(W\) cyclically and join each right pair to the next
left pair in either order. The resulting graph has \(8a+10b\) vertices
where \(a=\#X\), \(b=\#Y+\#Z\). Assume \(1\le b\le a\).
These choices include the rings of \(N_1\) and \(N_2\) in
[Lukoťka, Máčajová, Mazák and Škoviera, §§5 and 7](https://arxiv.org/pdf/1212.3641#page=14).
Their construction uses the colouring conflict between \(X\) and \(Y\)
to force high oddness. We use the same pieces to count compatible covers.
In \(Z\) the removed edges are farther apart.

Count ordered Berge–Fulkerson covers on the fixed graph, without
dividing by automorphisms. A five-cover consists of five even
subgraphs using every edge twice. All spans are binary. Call a
six-matching cover **transferable** if the span of its complements
shares a three-space of full edge support with the span of some
five-cover. The five-cover and the common space may both depend on
the given six matchings.

**Theorem (Transfer on cyclically four-edge-connected snarks).**
Every graph above is simple, cubic, cyclically four-edge-connected,
of girth five and not three-edge-colourable. It has transferable covers.
Write \(B\) for the number of six-matching covers and \(T\) for the
number transferable. There is an absolute \(\theta<1\) such that,
uniformly in the word and the joins, with \(D=114^a48^b\),
\[
 B=D(1+O(\theta^a)),\qquad
 T=10\,\operatorname{tr}(Q_W)(1+O(\theta^a)).
\]
Here \(Q_W\) is the ordered product of the following matrices.
\[
 Q_X=\begin{pmatrix}
 0&8&36&32\\8&18&36&44\\8&26&36&44\\0&18&48&48
 \end{pmatrix},\qquad
 Q_Y=\begin{pmatrix}
 0&8&0&8\\8&8&0&16\\8&16&0&24\\12&24&0&12
 \end{pmatrix},\qquad
 Q_Z=\begin{pmatrix}
 0&0&0&16\\0&32&0&0\\0&32&0&16\\24&0&0&24
 \end{pmatrix}.
\]
Thus \(T/B=\exp(-\Theta(a))\). Conditional on transfer, except
with probability \(O(\theta^a)\), exactly one unordered split of
the six slots into triples passes the restriction test below.
In particular for \(W=(XY)^r\),
\[
 \frac TB\sim 10\left(\frac{\rho}{5472}\right)^r,\qquad
 \rho=\text{largest real root of }
 t^3-4592t^2+77056t+1916928.
\]
For \((XZ)^r\) replace the polynomial by
\(t^3-4416t^2-632832t-15335424\), giving base \(0.83253844\ldots\).

### Cuts and colourings

Within each piece every proper nonempty vertex subset has at least
two internal edges to its complement. Counting also dangling edges
on the subset gives at least four for every subset of size at least
two, including the whole piece. These two inequalities can be checked
on at most \(2^{10}-1\) subsets per piece. A cut of size at most three
can therefore split at most one piece. If it splits one, all others
lie on the same side, as a change along the remaining path costs two
more edges. So the smaller side has at most one vertex. A cut between
whole pieces costs at least four. Isolating one piece gives a cyclic
cut of size four.

Terminals within each side are nonadjacent. A cycle using both edges
of a single join and no other join has length at least six. A cycle
going around the ring uses at least one internal edge per piece,
and in \(X\) at least two. This gives girth at least five even with
two pieces. An intact pentagon in \(X\) gives equality.

In a three-edge-colouring use the three nonzero binary pairs as colours.
Their sum at a vertex is zero. In \(X\) the colours on each end must
coincide, since otherwise the common nonzero sum of the two ends
would colour the missing edge on restoring the vertices. In \(Y,Z\)
the colours on each end must differ, since otherwise restoring the two
edges would colour \(P\). Thus a colouring cannot cross a join from
\(X\) to either other piece. In \((XY)^r\) these conflicts occur in
\(r\) disjoint vertex sets. This also forces at least \(r\) odd circuits
in any spanning 2-factor. Deleting one vertex per odd circuit allows
the remaining paths and even circuits to be coloured alternately,
with the remaining matching in the third colour. Each untouched
\(XY\) would inherit an impossible colouring, filling any missing
external edges with the missing colours.

### What a join remembers

Label an edge by the pair of slots of the two matchings containing it.
The three labels at a vertex partition the six slots, which is the
entire local condition. The binary sum of the two labels at a join
is constant around the ring by summing at the even number of vertices
in a piece. Let \(w=0,2,4\) be its weight.

For a fixed ordered input pair of labels, the numbers of completions
through one piece are as follows. The output is unrestricted.

| Piece | \(w=0\) | \(w=2\) | \(w=4\) |
|---|---:|---:|---:|
| \(X\) | 114 | 12 | 8 |
| \(Y\) | 48 | 24 | 56 |
| \(Z\) | 48 | 24 | 44 |

Slot permutations act transitively for each weight. In the zero
case each join carries one repeated label, so the transition has
15 states. Counts around the ring are traces because the starting
join is fixed. Dividing each transition by its row sum gives a
doubly stochastic matrix by slot symmetry. The \(X\) matrix is
strictly positive. On subtracting a fixed positive multiple of
the all-\(1/15\) matrix, the remainder has row sum strictly below
one. Hence on the zero-sum subspace each \(X\) contracts the
supremum norm by a fixed factor. This proves the claimed main
term for \(B\). The other two cases together contribute at most
\[
 225D\left((12/114)^a(24/48)^b+(8/114)^a(56/48)^b\right).
 \tag{1}
\]

### Why arbitrary changes of basis do not evade the count

Work first at \(w=0\). Close a \(Y\) or \(Z\) by restoring its two
edges with their repeated labels. This gives a cover of Petersen,
so **all fifteen labels occur**. Here and below a restored label
occurs on the joining edges of the actual graph.

The [annihilator argument over Petersen](HECKE_BERGE_FULKERSON.md#when-the-ten-tests-are-exhaustive)
now applies without contracting any join. In the even six-bit space
the complement columns are all weight-four vectors. They span it.
A full-support three-space must annihilate a plane avoiding weight
four. Such a plane consists of zero and the three pairs on a triple
of slots. Thus the twenty possible spaces are precisely those
generated by three complementary rows. Each takes all seven
nonzero three-bit values.

Fix one triple \(I\) and denote its edge labels by \(h\), the three
bits of the complement column. By the
[seven-direction argument](HECKE_CYCLE_COVERS.md#what-one-eight-flow-can-and-cannot-give)
a transfer exists for this triple exactly when for some nonzero
linear form \(c\) on the three bits there is an even subgraph \(x\)
with
\[
 x(e)={\bf1}_{h(e)=v}\quad\text{wherever }c(h(e))=1,
 \qquad c(v)=1. \tag{2}
\]
Any one such \(v\) suffices. Changing it adds a linear combination
of the rows on that affine plane. When \(c\) sums all three bits
use \(v=111\). Then \(x\) is one on labels inside \(I^c\), zero
on labels inside \(I\), and free on crossing labels. This is the
[split test](HECKE_BERGE_FULKERSON.md#one-additional-class).
Exchanging the triples adds the even row \(c(h)\) to \(x\).

### Counting covers once, even when witnesses are not unique

The sum of the two bits of \(x\) on a join is constant by evenness.
Call it the parity. For a fixed local matching labelling and parity
record the possible pairs \((s,t)\) of the first bit on the left
and the first bit on the right, respecting (2) and all internal
vertex equations. The second bit at each end is its first bit plus
the parity. The following finite facts are verified below.

* In parity zero, a \(Y\) or \(Z\) admits only \(c\) of weight three.
  Indeed it closes to the Petersen test for both the labels and \(x\).
* For that \(c\) in parity zero every local relation is a nonempty
  rectangle \(S\times L\). On \(Y,Z\) it is a singleton.
* In parity one for any \(c\) and fixed incoming matching label,
  at most 36 choices through \(X\) and at most 32 through \(Y,Z\)
  have nonempty relation, even allowing both input bits.

Consequently the number of covers requiring parity one is bounded by
\(140\cdot15\cdot36^a32^b\). We have allowed twenty triples and
seven directions, and have ignored all bit compatibility.

In parity zero remember the repeated pair \(p\) and the set of possible
bits from the preceding piece. There are 33 states. Nine crossing
pairs allow \(\{0\},\{1\},\{0,1\}\) and six noncrossing pairs have one
forced state. For a local choice with input \(p\), output \(p'\) and
rectangle \(S\times L\), take one step
\[
             (p,H)\longrightarrow(p',L)
             \quad\text{if }H\cap S\ne\varnothing .
\]
Write \(M_U\) for the matrix of numbers of such choices on piece \(U\).
A choice of labels fixes every output set. Conversely, when the sets
match around the ring, take one bit in each intersection. Rectangularity
makes all these choices compatible. Hence \(\operatorname{tr}M_W\)
counts covers for one fixed split exactly once, including when there
are several witnesses. A crossed join has no effect in parity zero.

The four state orbits are crossing with the three sets in the order
above, then noncrossing. Permuting either triple preserves (2).
Exchanging the triples flips the forced bits and leaves crossing bits
unchanged. Thus the matrices commute with averaging \(P_0\) on the
orbits. Their row sums into orbits give exactly the displayed \(Q\)'s.

Here are the needed mixing estimates. Call a state available after
\(X\) if it is any of the 33 states, and after \(Y,Z\) if it is one
of the 24 singleton states. In each matrix the unavailable columns
vanish. Every available column is reached from a singleton state.
For any \(U=X,Y,Z\), \(M_XM_U\) is positive in every row of every
available column. Thus any word starting with \(XU\) has this
positivity at its end. Also, writing \(d_X=114,d_Y=d_Z=48\),
\[
 \max_i\sum_j (M_XM_U)_{ij}\le 0.99\,d_Xd_U.
\]
There are at least \(\lfloor a/2\rfloor\) disjoint such pairs, by
starting after a non-\(X\) and taking the first unused \(X\) and
its successor. Every single step has row sums at most \(d_U\).
For a lower bound rotate to start with \(XU\). The trace of its
matrix times the rest is at least the sum of any singleton row of
the remaining product, by positivity. Single-step row sums are
at least 76 and 16 respectively. In particular
\[
  76^a16^b/114^2\ \le\ \operatorname{tr} M_W
       \ \le\ 33D(0.99)^{\lfloor a/2\rfloor}.
\]
This proves existence and makes (1) and the parity-one bound
exponentially smaller than a single split. For parity one the
relative base is at most \((36/76)(32/16)=18/19\).

To replace the 33 states by four in the asymptotic, take a fixed
small \(\eta>0\). For all three pair matrices \(K=M_XM_U\),
\[
  0\le K-\eta P_0 K\le (1-\eta^2)K
\]
entrywise by the common positive columns. Make this replacement
on the disjoint pairs, obtaining a product \(R\).
Then \((1-P_0)R=(1-P_0)M_W\) and
\(0\le R\le(1-\eta^2)^{\lfloor a/2\rfloor}M_W\).
Thus the absolute difference of \(\operatorname{tr} M_W\) and
\(\operatorname{tr} Q_W=\operatorname{tr}(P_0 M_W)\) is at most
this same factor times their sum.

### Separating two splits

Distinct unordered splits are equivalent under slot permutations.
Use triples \(012\) and \(013\). For \(XU\), count local
matching labellings at \(w=0\) with free end labels, testing (2)
on the entire pair, including its four outer dangling edges.
The first three columns count impossibility **in both parities**
for triple \(012\), by the weight of \(c\). The last counts
success in parity zero for split \(012\) and impossibility in
parity zero for split \(013\).

| Pair | Weight 1 | Weight 2 | Weight 3 | First only |
|---|---:|---:|---:|---:|
| \(XX\) | 95,856 | 52,824 | 5,472 | 5,344 |
| \(XY\) | 82,080 | 81,408 | 7,776 | 6,656 |
| \(XZ\) | 82,080 | 81,312 | 7,776 | 6,656 |

Group the disjoint pairs in consecutive threes, including the
intervening pieces. At least \(a/12-O(1)\) of these disjoint
intervals have length at most 24, since the total length is at
most \(2a\). On each short interval forbid the last-column
choices at the middle pair. This decreases **every positive entry**
of the first-split matrix for the interval. Indeed the prefix
begins with a positive pair and reaches any singleton input for
a successful middle choice. The suffix begins with another such
pair and reaches every available final state from that choice.
There are only finitely many short intervals, so the decrease is
by a uniform positive fraction. Multiplying nonnegative matrices
and taking traces proves that any two simultaneous parity-zero
successes contribute exponentially less than one. This justifies
the factor ten and the conditional assertion. For a repeated pair
\(XY\) or \(XZ\), deleting the zero column and corresponding row
of the four-state product leaves a positive three-by-three matrix.
Its characteristic polynomial gives the stated rate by the simple
dominant eigenvalue. This proves the theorem.

## Distance from every five-cover

**Theorem (Linear distance on marked edges).**
There are absolute \(\epsilon,\gamma>0\) such that, except for a
fraction \(O(e^{-\gamma a})\) of ordered six-matching covers, the
following holds simultaneously. Take any ordered basis of any
full-support three-space of the complement span. Compare its
three-bit labels to any triple of elements of the span of any
five-cover. The labels differ on at least \(\epsilon |E|\) edges.

**Proof.**
By (1) we may work at \(w=0\). Start with a uniform repeated label
and at each piece choose a uniform completion. Conditioning on
return to the starting label gives the uniform closed cover, and
costs a bounded factor since the return probability tends to \(1/15\).

Use the short intervals in the proof above. For each of the 140
triple and direction tests, prescribe a blocking pair at the middle
of each interval by its column of the table. From any input, the
prefix can reach its required repeated label since the ordinary
15-state \(X\) transition is positive and subsequent transitions
are onto. Thus conditional on any past, a block occurs with probability
at least \(p=114^{-24}\). The same bound holds separately for
seeing any given pair label at the input of the middle pair.
For \(l\) trials and \(K\) occurrences,
\(\mathbb E 2^{-K}\le(1-p/2)^l\) by successive conditioning.
It follows that \(K\ge pl/4\) except with exponentially small
probability. Take a union bound over the 140 tests and 15 labels.
All the middle pairs, including their incident joins, are edge-disjoint.

Fix a coordinate triple. Changing fewer than \(pl/4\) edge labels
still leaves all seven nonzero three-bit values. Suppose the changed
triple belongs to some five-cover span. Its three rows are independent.
Write them as forms on the even five-bit space. Their common kernel
is a line. Its nonzero vector cannot have weight two, since projection
along a pair gives at most six distinct nonzero images of the ten
weight-two columns. Thus it has weight four. After permuting the five
slots write the five rows in the invertible coordinates
\[
             (y+c+x,\ y+z+c+x,\ z+c+x,\ c,\ x)
\]
with this kernel in the \(x\) direction. The changed triple is an
invertible recombination of \(y,z,c\). On edges where \(c=1\),
weight two forces \(x={\bf1}_{y=z=0}\). This is (2) for some
direction and fibre on every unchanged edge. A change of fibre
adds a linear form in the changed rows, still an even subgraph.
At least one blocking pair for that direction is completely
unchanged, a contradiction in either parity. Changing the basis
on both triples preserves the disagreement set. Finally
\(|E|=12a+15b\le27a\), giving the assertion.

## A failure at 36 vertices that survives arbitrary completion

**Proposition (First failure on the alternating rings).**
For the straight joins in \((XY)^r\) every ordered six-matching
cover transfers at \(r=1\). For each \(r\ge2\) there is one for which
every comparison in the distance theorem differs on at least
\(\lfloor r/2\rfloor\) edges. The threshold is for this family.

**Proof.**
At \(r=1\) fix the input to \(X\) up to slot permutations. The
three representatives of weights \(0,2,4\) give \(288,36,80\)
closed covers respectively. Each passes one of the ten splits,
testing both parities. The corresponding orbit sizes of the input
are \(15,120,90\), accounting for 15,840 covers.

For the other direction the four-piece certificate `BARRIER`
in the checker lists one labelling of \(XYXY\). The external
input and output are both \((6,9)\) in bit masks. The intervening
ordered pairs are \((5,10),(9,6),(3,12)\). Among the 52 internal
edges all fifteen labels occur. On these edges alone impose (2),
requiring evenness at all 36 vertices but leaving the four external
bits of \(x\) completely free. For each of the 140 choices the
linear system is inconsistent. This is checked by one boundary
reduction on the joined pieces per choice, allowing both parities.
Consequently in **any** extension of this labelling to a cover,
agreement throughout the interior is impossible. Indeed all seven
nonzero values occur there for every coordinate triple, so the
weight-four kernel argument in the distance proof applies just
on that interior.

Repeat this block \(\lfloor r/2\rfloor\) times. If \(r\) is odd,
one more \(XY\) returns the same input to itself, using the
first \(X\) of the certificate and a matching completion on \(Y\).
Closing the ring gives the claim since the interiors are disjoint.

## Marked Selmer spaces and verification

**Corollary (Distance in elementary primary groups).**
For every word the same count and distance statements hold in
the marked two-Selmer groups of infinitely many twists of the
curve \([1,-1,1,-9,-8]\) of conductor 431. For odd \(b\) one may
take infinitely many rank-zero twists on which the entire
two-primary Tate–Shafarevich group is binary of dimension \(4a+5b+1\).

**Proof.**
Take the incidence matrix of the graph with one vertex row removed.
Its kernel is the cycle space of dimension \(|E|-|V|+1=4a+5b+1\).
The [marked code construction](HECKE_SELMER_CUTS.md#realising-the-required-support-spaces)
realises it as the whole two-Selmer group with designated edge
primes, using one extra unmarked zero coordinate since \(|V|-1\)
is odd. Thus distance counts edge primes where the ordered triples
of ramification readings differ. For odd \(b\) the kernel has even
dimension. Keeping the same marks, vary one further admissible
prime by the [rank-zero pairing result](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero).
This last argument does not apply to the odd-dimensional kernels.

## Finite certificate

Run the [checker](hecke-slice-profiles/replay/check_snark_transfer.py)
from the root with Python 3.10 or later.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_snark_transfer.py

For the three row counts fix the first pair to \(01\) and use
\(01,02,23\) for the other. Recursively give each unfilled edge
every two-subset disjoint from the labels already used at either
end. For equal input repeat for all fifteen labels. In (2) it
suffices by symmetry to take \(I=012\), and masks \(1,3,7\) for
\(c\) with fibres \(7,1,7\) respectively, numbering bits from zero.
For each of four assignments to the first bits of the two ends,
check any forced values, then reduce the boundary of the prescribed
ones modulo the internal free edge boundaries. Zero remainder
is equivalent to extension. Join two relations by matching their
internal bits, complementing one for an odd-parity crossed join.
The checker verifies both orders, all rectangle, positivity and
row claims and the two cubic polynomials. As a separate check
it solves the simultaneous vertex equations on both closed
18-vertex rings directly. For \(XY\) there are 4,320 covers
at \(w=0\), of which 3,744 pass a fixed split in parity zero.
For \(XZ\) these counts are 7,200 and 5,472.

The finite checks concern graphs only. The arithmetic assertion
uses the existing twist existence theorems. Neither the general
six-matching conjecture nor the five-cycle double cover conjecture
follows. In particular a rare successful transfer can still exist
on every graph. The [flower snark calculation](HECKE_FLOWER_TRANSFER.md)
gives exponential rarity even at cyclic connectivity six and
classifies the lower-dimensional overlaps.
