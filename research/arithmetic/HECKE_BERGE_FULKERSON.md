# Six perfect matchings and five even subgraphs at 431

Six Selmer classes can encode a Berge–Fulkerson cover using just
one constraint at each designated edge prime. On the Petersen
twist this gives 720 ordered covers. Every one has a three-dimensional
subspace seeing every edge that can be retained in a five-cycle
double cover.

This transfer has a sharp limitation. On one simple 3-connected
cubic graph on 22 vertices some covers permit every split into
triples, while others permit **no** full-support three-dimensional
overlap with any five-cover. On an explicit family the fraction
permitting such overlap is asymptotic to \(4(23/24)^r\), where
the graph has \(10+12r\) vertices. Every graph in the family
has both kinds of cover.

We count ordered tuples, allowing repetitions. In the transfer
argument a six-cover always means a Berge–Fulkerson cover,
represented by the six complements. A cycle means an
even subgraph, possibly empty. Write \(C\subseteq\mathbb F_2^E\)
for the cycle space of a finite loopless cubic graph \(G\). Addition
of sets means symmetric difference. Ordinary union, intersection
and multiplicity will be indicated explicitly. Full support means
that the union of supports is \(E\).

## The same Selmer data count three covers

**Theorem (Weight four and the two six-slot counts).**
Take \(E_0=[1,-1,1,-9,-8]\) of conductor \(431\). On a suitable
twist, identify its two-Selmer group with \(C\) in the marked
ramification coordinates. The number \(B(G)\) of ordered
Berge–Fulkerson covers equals the number of six-tuples of
classes having weight four at every marked prime.

Let \(N_6(G)\) count ordered six-cycle double covers, and set
\[
 f(S)=\#\{(a,b)\in C^2:E\setminus(a\cup b)=S\}.
\]
Thus \(f(S)\) counts nowhere-zero two-bit flows on \(G-S\).
With \(1\) denoting the full edge vector,
\[
 \begin{aligned}
 B(G)&=\sum_{S\cap T=\varnothing,\ S+T\in C} f(S)f(T),\\
 N_6(G)&=\sum_{S\cap T=\varnothing,\ S+T\in 1+C} f(S)f(T).
 \end{aligned}
\]
The same indexed Selmer dimensions that count ordered five-cycle
double covers \(N_5(G)\) determine both sums.

**Proof.**
The [binary realisation theorem](HECKE_SELMER_CUTS.md#realising-the-required-support-spaces)
applied to the vertex checks gives the marked twist. At a cubic
vertex each class has degree at most two. The six degrees sum to
\(3\cdot4=12\), so all six degrees equal two. Complementing each
support gives a perfect matching, and each edge occurs in exactly
two matchings. Complementing back is the inverse. The complement
is taken among the graph edges alone. This is a count in a
marked Selmer group, with no assertion that a matching is a class.

For either weight two or weight four the sum of the six rows is
zero. Let \(t\in C\) be the sum of the first three rows, also the
sum of the last three. Add \(t\) to each row to obtain uniquely
\[
                    (a,b,a+b,c,d,c+d).
\]
Call the zero sets of the first and second triples \(S,T\)
respectively. They must be disjoint, since otherwise the original
weight there would be zero or six. Where just one triple is zero,
the displayed weight is two. Elsewhere it is four. Thus weight
four throughout requires \(t=S+T\), and weight two throughout
requires \(t=1+S+T\). These conditions are sufficient and the
construction is reversible.

For the weight-four sum, \(S,T\) are the edges labelled twice
within the second and first triple of **matchings**, respectively.
They are disjoint matchings with the same endpoints. Conversely
these properties also follow from the summation conditions.
Where \(f(S)>0\) the degree in \(S\) is 0, 1 or 3, since a
degree-one vertex in \(G-S\) precludes the flow. Equal degree
parity and disjointness force the two degrees to be 0,0 or 1,1.
This gives a counted version of the two-matching criterion of
[Hao, Niu, Wang, Zhang and Zhang, Lemma 3.1](https://math.wvu.edu/~cqzhang/Publication-files/my-paper/DM-2009-Fulkerson.pdf#page=2).

For the rank formula let \(s_I\) be the dimensions in the
[paired-prime construction](HECKE_CYCLE_COVERS.md#arithmetic-at-431).
For any cycle generator matrix \(V\) with \(b_0=\dim C\) rows,
\(s_I=2(b_0-\operatorname{rank} V_I V_I^{\mathsf T})\).
The largest such matrix rank over \(I\subseteq J\) is the
column rank of \(V_J\). Take a column basis for equality.
Consequently
\[
 \boxed{
 f(S)=\sum_{J\supseteq S}(-1)^{|J|-|S|}\,
                        2^{\min_{I\subseteq J}s_I}.}
\]
Indeed the power of two counts pairs of cycles both zero on \(J\),
and inclusion-exclusion prescribes the exact common zero set.
The [basis exchange argument](HECKE_CYCLE_COVERS.md#how-much-information-the-selmer-dimensions-retain)
recovers \(C\) as well. This uses indexed dimensions. A histogram
alone discards the inclusions used in the minimum.

## One additional class

Label each edge by the pair of slots of the two matchings
containing it. At a vertex the three pairs partition the six slots.
For a split \(I\mid I^c\) into triples put \(S,T\) as above, with
\(I\) first. Put \(D=S+T\) and \(R=G-D\), retaining every vertex.
The edges of \(R\) carry pairs straddling the split.
A vertex of \(R\) is either trivalent or a leaf. The leaves
are precisely the common endpoints of \(S,T\).

**Proposition (A restriction test for a marked split).**
The following are equivalent.

1. There is a class \(x\in C\) equal to one on \(S\) and zero on \(T\).
2. Every component of \(R\) has an even number of leaves.
3. For the fixed three-bit flow \((a,b,D)\) from this split,
   there is a fourth row \(x\) giving a five-cover in the coordinates
   below.

The number of possible fourth rows is then \(2^{\dim C(R)}\).
The test is unchanged by exchanging the two triples. A successful
split retains the span of the three original classes indexed by
\(I\) inside the span of a five-cover.

**Proof.**
Write \(x=S+P\) with \(P\subseteq E(R)\). Its required boundary
in \(R\) consists of the leaves. Pair leaves within each component
and sum paths, with the cycle space of \(R\) giving all differences.
On reversing the split replace \(x\) by \(x+D\).
For \(a,b\) from the first triple the five rows are
\[
          (a+D+x,\ a+b+D+x,\ b+D+x,\ D,\ x).
\]
By the [affine count](HECKE_CYCLE_COVERS.md#a-positive-count-and-a-cut-obstruction)
they work precisely when \(D\cap x=E\setminus(a\cup b)=S\).
Their span contains \(a,b,D\), which span the first three
original classes. This is the component condition of
[Hušek and Šámal, Theorem 3.16](https://arxiv.org/pdf/2607.24724#page=12)
applied to the three-bit flow supplied by the six matchings.

## When the ten tests are exhaustive

Call a six-cover **transferable** if its six even rows and the rows
of some five-cover span spaces whose intersection contains a
full-support three-space. This condition is invariant under
permutations of both tuples. It permits arbitrary changes of
basis inside the common space.

Fix the Petersen graph with vertices \(0,\ldots,9\), listing first
\((i,i+1)\), then \((i,5+i)\), then \((5+i,5+(i+2))\), in each
case \(0\le i<5\) with indices within a pentagon reduced modulo
five. Take all six perfect matchings, ordered lexicographically
by their lists of edge indices. In this order their complementary
cycle masks, bit zero first, are
\[
       29178,\quad8054,\quad26581,\quad15085,\quad20395,\quad31775.
\]
There are only six perfect matchings, as one can check by choosing
five of the fifteen edges. Each pair of slots occurs on one edge.
If the multiplicities of these matchings in any cover are \(m_i\),
then \(m_i+m_j=2\) for every \(i\ne j\). Hence all multiplicities
are one. In particular there are \(6!=720\) ordered covers.
No two of the perfect matchings are disjoint, so the graph is
not three-edge-colourable.

On the [Petersen twist at 431](HECKE_CYCLE_COVERS.md#explicit-checks)
the above masks are actual Selmer classes. For the first three
slots \(D=2393\) and the unique additional mask is \(25462\).
The five masks produced are \(4748,1187,31744,2393,25462\).

We use vertex replacement by a cubic graph with a vertex removed.
Delete the two indicated vertices and join the two triples of
neighbours by a fixed bijection. This gives a three-edge
cut. A perfect matching crosses it oddly since the side has odd
order. In a six-cover there are six crossings counted with
multiplicity. Thus each matching crosses exactly once. Contracting
either side recovers a six-cover of the other graph. Conversely,
covers agreeing on the three pairs glue uniquely. Even subgraphs
restrict to even subgraphs after contraction by summing degrees.

**Lemma (Exhaustion over Petersen).**
Start at Petersen and perform any sequence of the vertex
replacements above. In any six-cover the six even rows span a
five-space. Its full-support three-spaces are precisely the
twenty spans indexed by triples of the rows. A six-cover is
transferable exactly when at least one of the ten splits passes.

**Proof.**
Every pair label persists, since the labels on the deleted star
persist on the three joining edges. In the space \(H\) of
even six-bit vectors, all fifteen weight-four vectors therefore
occur. They span \(H\), since their pairwise sums include all
weight-two vectors. The six-row span is the image of \(H^*\)
under the injective map evaluating linear functionals on these
columns.

A full-support three-space has a two-dimensional annihilator in
\(H\) avoiding weight four. This plane cannot contain the all-ones
vector, since adding a weight-two vector would give weight four.
Its three nonzero vectors are weight two, hence the three pairs
on one triple of indices. Conversely each such plane works.
The corresponding three-space is spanned by the three coordinate
functions on the complementary triple. The resulting triple takes all seven
nonzero three-bit labels since every nonempty subset of
a triple occurs as the intersection with some four-set.

Fix such a three-space \(U\). The
[seven-direction test](HECKE_CYCLE_COVERS.md#what-one-eight-flow-can-and-cannot-give)
shows that a five-cover containing it must use some nonzero
\(c\in U\) as distinguished row. For any basis \(y,z,c\) this
requires that \(E\setminus(y\cup z)\) be the restriction of a cycle
to \(c\). Only the choice of \(c\) matters. A successful test
restricts to one on the original Petersen graph. Retain the old
edges, identifying an old incident edge with the
corresponding joining edge at each step. Evenness survives contraction
and the identity is coordinatewise. The triple remains independent.

On Petersen the seven tests for each of the twenty triples give
only the sum of the three rows as a successful direction. This
finite check uses the six masks above. For each of the seven
nonzero combinations complete to a basis \(y,z,c\), then test
membership of \(E\setminus(y\cup z)\) in the row space of the
cycle matrix restricted to \(c\), filled with zeros off \(c\).
The replay also checks that all ten splits pass. Thus the
only possible distinguished row upstairs is \(D\). The preceding
proposition proves both directions.

## A 22-vertex separation

**Proposition (Zero and ten on the same graph).**
Replace Petersen vertices 0 and 2, which are nonadjacent, by
cubes with vertex 0 removed. Number the cube vertices by their
three-bit words. Connect the old neighbours in increasing order
to \(1,2,4\), respectively. Among six-covers up to permutation
of slots the numbers with exactly \(k\) successful splits are

| \(k\) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Number | 4 | 19 | 119 | 193 | 125 | 448 | 336 | 228 | 576 | 0 | 256 |

In particular four covers admit no full-support three-dimensional
overlap with any five-cover, although the graph admits five-covers.

**Proof and certificate.**
Fix the Petersen order. This removes exactly the permutation
freedom, since restriction distinguishes all six slots.
At cube vertex 0 prescribe the pairs on the three edges as
required by the corresponding Petersen star. For each of the
six slots there are three choices of perfect matching containing
its prescribed edge. Filter the \(3^6\) tuples for double coverage.
Exactly 48 remain. The two cubes are independent, so the replay
tests all \(48^2\) choices by the leaf parity rule.

For direct witnesses, encode each pair by its six-bit mask
and list cube edges by increasing initial vertex \(i\), then
increasing \(j=0,1,2\), retaining \(i\) to \(i+2^j\) when bit
\(j\) of \(i\) is zero. The first three entries go on the joining
edges. Use the fixed Petersen labels elsewhere.

| Passing splits | Cube at 0 | Cube at 2 |
|---|---|---|
| 0 | 3,24,36,20,40,34,5,9,17,10,6,48 | 12,17,34,33,18,10,36,20,5,24,40,3 |
| 10 | 3,24,36,24,36,36,3,3,3,24,24,36 | 12,17,34,48,3,12,34,3,20,9,40,20 |

The replay additionally checks all \(20\cdot7\) directions on
each witness. The exhaustion lemma shows why the zero column
rules out every full-support three-space.

## An exact transfer law

**Theorem (Exponential rarity of three-dimensional transfer).**
For every integer \(r\ge0\) there is a simple 3-vertex-connected
cubic graph \(G_r\) on \(10+12r\) vertices without a three-edge-colouring
and with \(720\cdot48^r\) ordered Berge–Fulkerson covers.
Every \(G_r\) has a five-cycle double cover. For a uniformly
chosen ordered Berge–Fulkerson cover the probability of transfer is
\[
 \boxed{
 \frac{4\cdot46^r-24\cdot43^r+40\cdot42^r-24\cdot41^r+5\cdot40^r}
 {48^r}
 =4(23/24)^r+O((43/48)^r).}
\]
Uniform sampling up to slot permutation gives the same answer.
The parameter counts prescribed cube replacements, with a fixed
graph for each \(r\). There is no sampling of graphs or of primes. The first graph with
one cube has 22 vertices and is a different construction from the
two-cube graph in the preceding proposition.

**Construction.**
Expand a vertex to a triangle by attaching its three former
edges to different triangle vertices. Starting at one Petersen
vertex, make \(r\) successive triangle expansions within the
region replacing that vertex. There are now \(2r+1\) vertices
in the region. Choose \(r\) of them. At each chosen vertex
perform two more triangle expansions as follows.

* First form \(x,y,z\). Replace \(x\) by \(x_0,x_1,x_2\)
  with \(x_0\) carrying the old external edge, \(x_1\) joined
  to \(y\) and \(x_2\) joined to \(z\).
* Mark \(x_1\). Deleting this marked vertex still connects
  all three external attachments along \(x_0,x_2,z,y\).

Do this at all chosen vertices before replacing the marked
vertices by cubes minus a vertex. The marked vertices are
pairwise nonadjacent. The choices of vertices and of attachment
bijections are fixed before counting. Each triangle enlargement
adds two vertices and each cube adds six.

These replacements preserve simplicity and 3-vertex-connectivity.
For the latter, after deletion of at most one vertex on each
side both sides stay connected and at least one joining edge
survives. If two deletions are on one side, each remaining
component there has a surviving joining edge by connectivity
in the original graph with its deleted star centre restored.
The other side stays connected. The starting graphs Petersen,
the cube and \(K_4\) are 3-vertex-connected. A three-edge-colouring
would descend through each cut since its three perfect matchings
each cross once, contradicting the Petersen case.

**Counting the six-covers.**
A triangle lift is unique. The internal edge opposite an
external edge gets the same pair, by the three matching
conditions. Throughout the initial region every vertex therefore
has the same partition of six slots into pairs, up to ordering
the incident edges. With the Petersen order fixed each cube
independently has 48 choices. Permuting slots acts freely by
restriction to Petersen. This proves the total count.

**Why each split is decided separately in the cubes.**
For any one split the original crossing subgraph \(R\) on Petersen
is connected with six leaves, as one checks from the masks.
During a triangle expansion a trivalent crossing vertex is
replaced by a crossing triangle. A leaf is replaced by a leaf
and a separate single edge. Both operations preserve the parity
condition.

If the marked vertices are leaves for this split, each cube is
attached in \(R\) at a single edge. Joining at leaves adds the
two leaf counts and subtracts two, leaving other components
untouched. If they are trivalent, the entire initial region
is crossing. Deleting all marked vertices leaves the remainder
of \(R\) connected by the attachment paths in the construction.
Every piece of a cube that met its deleted trivalent vertex is
therefore reconnected through this remainder. These pieces together
contribute exactly the leaves of their old component, since the
deleted vertex was trivalent. Components of a cube away from the
deleted vertex keep their leaves. Thus if every cube passes,
the assembled graph passes.

Conversely, an odd-leaf component in a cubic piece forces
failure even after gluing. The total leaf count is even, so
some odd component avoids the removed vertex. It persists.
Equivalently, a successful extra cycle \(x\) would restrict
to a successful extra cycle on every piece. Consequently the
set of successful splits is **exactly the intersection** of the
successful sets of the \(r\) independently decorated cubes.
Using the same slot permutation at every marked vertex normalises
the common partition to \(01,23,45\). Reordering the three cube
arms is a cube automorphism.

**The finite local calculation.**
Take splits in the order of triples containing slot zero,
lexicographically. Write the failed splits as bits of an integer,
first split in bit zero. For prescribed cube pairs \(01,23,45\),
40 decorations have mask zero. The other eight masks occur
once each and are
\[
                  54,\ 90,\ 149,\ 281,\ 553,\ 581,\ 650,\ 774 .
\]
This table follows by the same \(3^6\) check as above. Write
\(n(B)\) for the number of decorations passing all the splits
in a nonempty set \(B\). Inclusion-exclusion counts the decorations
admitting at least one common split by
\[
         \sum_{\varnothing\ne B\subseteq[10]}
                      (-1)^{|B|+1} n(B)^r.
\]
Grouping the 1,023 terms by \(n(B)\) gives the coefficients
\(5,-24,40,-24,0,4\) at \(40,41,42,43,44,46\), respectively.
The exhaustion lemma now gives the claimed probability. In
particular choosing zero masks always supplies transferable
covers, so existence holds throughout this family.

## Arithmetic scope and replay

For \(G_r\), the cycle dimension is \(6+6r\). Its incidence
matrix has odd rank, so the standard construction adds one
unmarked prime with zero bit. By
[graph kernels at rank zero](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero),
varying one further admissible prime gives infinitely many rank-zero twists
for each \(r\) on which all these classes identify with the
entire elementary two-primary Tate–Shafarevich group. The transfer
law then counts ordered sextuples in one fixed such group at a
time. This use of the first Cassels–Tate theorem is separate from
the combinatorial proof. No semistability is asserted.

Run the [checker](hecke-slice-profiles/replay/check_berge_fulkerson.py)
from the repository root with Python 3 and PARI/GP.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_berge_fulkerson.py

The checker compares direct counts in triples of cycles, enumeration
by perfect matchings and the formula from dimensions. It checks
the Petersen directions, the two 22-vertex witnesses, the entire
histogram and the local table and coefficients for the infinite
family. It compares the intersection of local split sets with the
global test on all 48 and 2,304 choices for two concrete assemblies
at \(r=1,2\) respectively. The arithmetic replay reconstructs the Petersen ramification
matrix and checks the dimension by PARI on the existing twist.
The larger graphs use the existence theorem. No primes were
searched for them. The option --graphs-only skips the arithmetic
replay.

| Graph | \(B(G)\) | \(N_6(G)\) |
|---|---:|---:|
| \(K_4\) | 90 | 480 |
| \(K_{3,3}\) | 900 | 2,400 |
| Cube | 4,320 | 13,440 |
| Petersen | 720 | 37,440 |

[Magalhães Júnior and Silva, Conjecture 1.1](https://arxiv.org/pdf/2607.29511#page=1)
state the six-matching conjecture.
[Garijo, Goodall and Nešetřil, §3.3](https://iti.mff.cuni.cz/series/2011/547.pdf#page=9)
credit the weight-four flow equivalence to Jaeger and study
the flow count. The vertex argument above makes its marked
Selmer interpretation explicit. The split test concerns the
possibility of retaining specified classes when passing between
covers. Neither the conjecture for all bridgeless cubic graphs
nor a general implication between the two existence problems
is established here. The constructed graphs have nontrivial
three-edge cuts. On [cyclically four-edge-connected snarks](HECKE_SNARK_TRANSFER.md)
the fraction also decays exponentially. There a typical cover
requires changing a positive fraction of the edge labels.
