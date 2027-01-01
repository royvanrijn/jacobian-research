# A quadratic moment test for a cographic blocking set

A cyclically 6-edge-connected minimum cubic counterexample to
Tutte’s conjecture would force a rank defect on **every** smoothed
edge deletion. The defect must persist after quotienting out the
quadrics that vanish on all full-support words of the deletion.
This tests the whole set of witnesses at once and forces exponentially
many witnesses at each edge. Throughout, a five-flow means a nowhere-zero flow, using
[the modular equivalence](FIVE_FLOW.md#counting-and-lifting).

We prove the test and give a family where the ranks can be controlled
under composition. The graphs are cyclically 6-edge-connected cubic
graphs of unbounded oddness. They even admit flows avoiding arbitrary
prescribed edge values. The general [positivity problem](FIVE_FLOW.md)
remains open.

## Columns and tangencies

Work over \(k=\mathbb F_5\). For an oriented graph \(G\) write
\(V(G)\) for its space of flows, \(r=|E|-|V|+c(G)\) for its dimension
and \(\ell_e\in V(G)^*\) for the value on edge \(e\). Write \(W(G)\)
for its full-support words. For \(A\subseteq E\) the common kernel is
\(V(G-A)\), so
\[
  \operatorname{rank}\{\ell_e:e\in A\}=|A|-c(G-A)+c(G).
\]
These columns represent the cographic matroid. In a bridgeless graph
each is nonzero. A nonzero flow \(x\) defines the hyperplane of forms
annihilating it in \(\mathrm{PG}(r-1,5)\). This hyperplane misses the
columns exactly when \(x\in W(G)\). In ranks zero and one a bridgeless
graph already has a full-support word.

If a counterexample minimizes the edge count among bridgeless
counterexamples, each edge \(e\) has a tangent hyperplane. Loops are
removable, and contracting a nonloop preserves bridgelessness. Each
full-support word on \(G/e\) extends uniquely by giving \(e\) the value that balances
its ends. That value must be zero, so
\(F_{G-e}(5)=F_{G/e}(5)>0\). Thus there are no repeated projective
points and the blocking set is inclusion-minimal. Ordinary blocking
only asks that every hyperplane meet the set. The stronger condition
from minimal linear codes asks that each intersection span the
hyperplane.

For a connected cubic graph there are \(2r-2\) vertices and \(3r-3\)
columns. The relevant reductions are [Kochol, Theorem 1.13](https://www.avcr.cz/export/sites/avcr.cz/cs/veda-a-vyzkum/.content/dsc/dsc-teze/kochol_teze_dsc.pdf#page=13)
on a smallest counterexample and
[Mazzuoccolo and Steffen, Theorem 1.2](https://doi.org/10.1002/jgt.22065)
on cyclically 6-edge-connected cubic graphs of oddness at most four.
Here a cyclic cut separates two shores both containing cycles, and
oddness is the minimum number of odd cycles in a spanning 2-factor.
It is even for cubic graphs. Thus cyclic connectivity at least six and
oddness at least six are the case of interest.
[Steffen, Theorem 2](https://arxiv.org/pdf/math/0607077v2#page=2)
gives a sufficient cut condition depending on oddness.
These results motivate the hypotheses. The moment argument below
does not require importing a minimal-counterexample reduction.

## The weighted pairing

Let \(V=k^b\) and let \(P=\prod_{j=1}^m L_j\) be a product of linear
forms. Put \(D=4b-m\ge0\), \(W=\{x:P(x)\ne0\}\) and
\[
 R=k[X_1,\ldots,X_b]/(X_1^5,\ldots,X_b^5).
\]
The ideal is independent of basis by Frobenius. Write \([P]\) for
the class in this graded ring. Evaluation will always use ordinary
polynomials **before** passage to \(R\). For \(0\le i\le D\) form the
matrix on monomials of degrees \(i,D-i\)
\[
 M_i(A,B)=\sum_{x\in W}P(x) A(x) B(x)\in k,\qquad
 h_i=\operatorname{rank}_k M_i.                                    \tag{1}
\]
The weight is the product of the identity multiplicative characters
of the nonzero readings, valued in \(k\). The sum can be taken on
projective representatives and multiplied by four, since the total
degree is \(4b\).

**Lemma 1 (moment ranks).** We have
\[
 h_i=h_{D-i}=\operatorname{rank}\big([P]\cdot:R_i\to R_{m+i}\big).
\]
For every choice of \(a_j\in k\), at least \(\sum_{i=0}^D h_i\)
vectors satisfy \(L_j(x)\ne a_j\) for all \(j\).

Indeed the sum over \(k\) of the \(s\)-th powers is zero for \(s=0\)
and for \(4\nmid s\), and is \(-1\) for positive multiples of four.
Hence the sum of any polynomial of degree below \(4b\) vanishes on
\(V\). In degree \(4b\) it gives \((-1)^b\) times the coefficient of
\(\prod X_j^4\). The coefficient pairing in complementary degrees in
\(R\) is perfect by complementary monomials. This proves the rank
formula, including zero rows or columns for exponents at least five.

For the bound replace \(P\) by \(\prod(L_j-a_j)\) and sum over \(V\)
with row and column degrees from 0 to \(D\). Blocks below total degree
\(D\) vanish. At total degree \(D\) the blocks are exactly (1).
Choose a nonsingular minor of size \(h_i\) in each of these blocks.
Ordering rows by increasing degree and columns by decreasing degree
gives a block triangular minor of size \(\sum h_i\). Evaluation factors
this matrix through one coordinate per surviving vector, proving the
bound.

If multiplication is injective in degree two, it is injective in
degrees zero and one as well. Multiply a prospective kernel element
by any monomial bringing it to degree two. Thus one may impose **two
more** arbitrary nonconstant affine nonvanishing tests. Their linear
parts have nonzero product in \(R_2\), so the augmented product has
nonzero class and Lemma 1 applies with its new \(D\). This permits
repeated linear parts. The two-basis setting of
[Wang and Yang, Theorem 1](https://hexagonmath.org/pdf/2612.08926v1#page=2)
concerns \(2b\) affine tests. Cubic graphs have \(3b-3>2b\) edges
when \(b>3\).

## The deletion obstruction

Delete an edge \(e=uv\) of a connected simple cubic graph \(G\)
and suppress \(u,v\), joining the two remaining edges at each.
Assume the result \(K\) is connected. Let \(a,c\) denote the two
marked edges produced by suppression. Orient each subdivided path
consistently. Then \(b=\dim V(K)=r-1\), and \(V(K)\) identifies with
the subspace \(\ell_e=0\) in \(V(G)\). In (1) use the product
\(P_K=\prod_{f\in E(K)}\ell_f\), so \(D=b+3\). Let \(E_2\) be
evaluation of homogeneous quadrics on \(W(K)\).

**Theorem 2 (tangent moments).** Suppose \(W(K)\ne\varnothing\).
If \(W(G)=\varnothing\), the quadratic \(Q=\ell_a\ell_c\) belongs
to the left kernel of \(M_2\) and is nonzero at every point of
\(W(K)\). In particular
\[
                   h_2 < \operatorname{rank} E_2.                   \tag{2}
\]
For every polynomial \(B\) of degree at most \(b+4\),
\[
             \sum_{x\in W(K)} P_K(x) Q(x) B(x)=0.                    \tag{3}
\]
There are \(F_K(5)/4\) projective witnesses at \(e\), and
\[
 \frac{F_K(5)}4\ \ge\
  3^{\lfloor(b+2)/2\rfloor}\big(1+((b+2)\bmod 2)\big).              \tag{4}
\]

To prove this choose coordinates \((x,t)\) on \(V(G)\) with
\(t=\ell_e\) and \(x\) as above at \(t=0\). A cycle through \(e\)
supplies a splitting. If \(P_G\) is identically zero as a function,
then \([P_G]=0\) by Lemma 1 in degree zero. In the truncated ring
the coefficient of \(t\) is \([P_K Q]\), up to a unit. Each marked
edge occurs twice upon restriction. Hence \([P_K Q]=0\).
The kernel of \(E_2\) always lies in the left kernel of \(M_2\).
The product \(Q\) witnesses strict containment. Equation
(3) in homogeneous degree \(b+1=D-2\) follows from (1). Lower
degrees vanish by the power sums. The next three degrees vanish by
scaling through \(k^\times\).

For (4) normalize one edge coordinate \(X_1=1\) on the projective
words. Any polynomial in the remaining coordinates of degree at most
\(b+1\) homogenizes to degree \(b+1\) with \(X_1\). Thus the nonzero
weights \(P_K Q\) annihilate every such evaluation on the normalized
set. These polynomials cannot interpolate all functions on that set.

Here cubicity improves the interpolation bound. Grow an ordered
basis of edge coordinates from \(X_1\) by visiting adjacent edges in
a connected order, retaining the linearly independent ones. Each
new \(X_j\) has an incident earlier edge whose form \(Y\) is in the
span of the preceding coordinates. Choose its sign so the third
edge has form \(\pm(X_j+Y)\). All three readings are nonzero.
Consequently
\[
                   X_j^3-X_j^2Y+X_jY^2-Y^3=0
\]
on the set, by dividing \(X_j^4-Y^4\) by \(X_j+Y\).

In graded lexicographic order with later variables first, retain a
monomial if its evaluation is independent of earlier evaluations.
These monomials span all functions, since point indicators are
polynomials. They are closed under divisors, since multiplying a
dependence on earlier monomials preserves the order. The displayed
relations, with \(X_1=1\), bound each exponent by two. Some retained
monomial has degree at least \(b+2\). Take a divisor of degree \(b+2\).
Its number of divisors is minimized by taking as many exponents two
as possible, since two ones give four choices and a two gives three.
Counting these independent evaluations proves (4).

Take a counterexample of minimum order among bridgeless cubic
counterexamples. If it is simple, connected and cyclically
6-edge-connected, these hypotheses apply at every edge.
A cut of size one or two would separate cycles, since
a nonempty forest on \(s\) vertices has at least \(s+2\) outgoing
edges in a cubic graph. Thus deletion leaves a connected bridgeless
graph. Suppression preserves this and gives a smaller cubic graph,
so \(W(K)\ne\varnothing\). Any cyclic cut of \(K\) lifts to one of
\(G\) costing at most one more edge, by putting each subdivision
vertex on the side of an endpoint. Thus \(K\) is cyclically
5-edge-connected. We need no assumption on its oddness.

Conversely, if \(W(K)\ne\varnothing\) and equality holds between the
two ranks in (2), **all pairs of marked edges** work. For each pair,
\([P_KQ]\ne0\) by the kernel equality. Even after fixing any
value \(t\) on the new edge, all remaining edge readings are affine
forms in \(x\) with top product \(P_K Q\) up to sign. Lemma 1 allows
arbitrary forbidden values on those edges.

On Petersen the two ranks are both 20, while
the space of quadrics has dimension 21. Its 60 projective words
also fall short of the 81 required by (4).

## A family with high oddness

Use the following version of the superposition construction
[described by Kochol in §1.2](https://www.avcr.cz/export/sites/avcr.cz/cs/veda-a-vyzkum/.content/dsc/dsc-teze/kochol_teze_dsc.pdf#page=8).
Define the flower graph \(J_7\) on \(0,\ldots,27\) by joining each
\(0\le i<7\) to \(i+7,i+14,i+21\), with two further cycles in
consecutive order on \(7,\ldots,13\) and \(14,\ldots,27\). Delete
7 and 17 to obtain \(H\), with respective triples of degree-two
vertices (ports)
\[
                     (0,8,13),\qquad (3,16,18).
\]
Take any connected loopless bridgeless cubic multigraph \(B\) on
\(n\) vertices. Replace each vertex by three independent clones
and each edge by a separate copy of \(H\). Join each triple to
the three clones of the corresponding end by any bijection.
Call the resulting graph \(S\).

**Theorem 3 (superpositions).** The graph \(S\) is simple, cubic
and cyclically 6-edge-connected, with \(42n\) vertices. Multiplication
by \([P_S]\) is injective through degree two. For every choice of
one forbidden value per edge, at least
\[
                        5^{\beta(B)}58^n1324^{3n/2}                \tag{5}
\]
flows avoid all forbidden values. In particular the [relative prime
density on 17a1](FIVE_FLOW.md#the-arithmetic-readings) is at least
\[
                 (58/5^4)^n(1324/5^{11})^{3n/2}.
\]
For each even \(N\ge4\) there are choices with \(n=9N\) and oddness
at least \(N/2\).

### The two rank calculations

The [finite checks](#finite-checks) give the following first half
of the symmetric rank sequences, including the middle term for
even \(D\).

| Graph | \(b\) | \(m\) | \(D\) | \(\#W/4\) | \(h_0,\ldots,h_{\lfloor D/2\rfloor}\) | \(\sum h_i\) |
|---|---:|---:|---:|---:|---|---:|
| \(K_{3,3}\) | 4 | 9 | 7 | 15 | 1, 4, 10, 14 | 58 |
| \(H\) | 11 | 36 | 8 | 4116 | 1, 11, 66, 260, 648 | 1324 |

Contract the copies of \(H\) to single vertices to obtain \(T\),
retaining just the attachment edges. Orient those edges from the
clones. Flows on \(T\) are \(3\times3\) arrays at the vertices of
\(B\), indexed by clone and incident edge. Row sums vanish, and
column totals at the two ends of each edge are opposites. These
totals define a flow on \(B\). Any such flow lifts by placing the
totals in the first row. The remaining freedom is an independent
array with zero row and column sums at each vertex, a flow on
\(K_{3,3}\). Similarly every flow on \(T\) lifts to \(S\). Within
each connected \(H\) the required boundary sums to zero, so solve
on a tree, with all further choices given by \(V(H)\).

Now fix a flow on \(B\), including the zero flow if desired. Lemma 1
gives at least 58 choices per array avoiding all forbidden attachment
values and then at least 1324 choices per copy avoiding the internal
ones. The splittings are unique after fixing the particular lifts.
This proves (5). The ranks add to
\(\beta(S)=\beta(B)+4n+11(3n/2)=21n+1\), giving the density bound.

To see the extra degree-two assertion, use the direct sum coordinates
just described. In the truncated ring take the terms of highest
total degree in the internal \(H\) variables, then of highest degree
in the zero-sum array variables. The resulting product is
\[
                \prod_{E(B)} [P_H]\ \prod_{V(B)}[P_{K_{3,3}}],
\]
in disjoint variable sets. Indeed each internal edge gets its linear
part from its own flow space at the first step, and each attachment
edge from its array at the second step. This product survives and
acts injectively through degree two. On each multidegree of the
input it acts as the tensor product of injections by the table,
with identity on base variables. Distinct multidegrees remain
distinct. Thus the highest component of any nonzero input of degree
at most two survives multiplication, and lower components cannot
cancel it. This proves injectivity for \(S\).

### Cuts

Simplicity and the order follow directly from the construction.
Connectedness follows from connectedness of \(B,H\) and the links
from each clone to every incident piece. For a shore inside \(H\)
let \(z\) count internal edges leaving it and \(p\) count its ports.
The finite checks give
\[
 z\ge \min(p,6-p),\qquad
 z+p<6\ \Longrightarrow\ \text{the shore induces a forest}.       \tag{6}
\]
Given a cut of size below six in \(S\), put each entire piece on
the side of the majority of its ports, breaking ties arbitrarily.
The first inequality pays for every changed port, so the cut cannot
grow. If the piece labels on the edges of \(B\) are nonconstant,
at least two base vertices see both labels. Indeed \(B-v\) is
connected for every \(v\), since otherwise some component has just
one link to \(v\), a bridge. A sole mixed vertex would therefore
force all labels equal. Each mixed vertex costs at least three cut
edges, one per clone. Hence all pieces rounded to the same side.

Consider the **original** opposite shore. In each piece \(p\le3\)
and \(z\ge p\). If it contains \(d\) clones and \(j\) links from
them to selected ports, its cut has size
\[
                  \sum_H(z+p)+3d-2j\ge 3d.
\]
Thus \(d\le1\). A single clone meets each piece at most once and
cannot create a cycle joining pieces. A cycle inside a piece would
cost \(z+p\ge6\) there. That piece contributes at most \(d\) to
\(j\), and every other piece pays at least twice its contribution
to \(j\). This contradicts the cut size. The graph therefore has
no cyclic cut below six and in particular no bridge. The six links
of a single piece give a cyclic cut, since that piece and every
other piece contain cycles.

### Oddness

Start with the cycle of even length \(N\ge4\) and double alternate
edges. Replace each vertex by Petersen minus vertex 0, attaching
the three incident edges to its three ports bijectively. This gives
\(B\) with \(n=9N\). Each block is connected and internally
bridgeless by the finite checks. Each external edge lies on a cycle
by lifting a cycle of the initial multigraph through the blocks.

There are wirings with a 2-factor in \(S\). Match each \(i<7\)
in \(J_7\) to \(i+7\) and match consecutive pairs starting with
\(14,15\) on the long cycle. Removing 7 and 17 leaves 0 and 16
unmatched. At each base vertex assign its incident pieces bijectively
to its clones, wiring the unmatched port at that end to the assigned
clone. Use these links and the internal matchings. The complement
is a 2-factor.

Take **any** 2-factor. Label its complementary matching by one
nonzero element of \(\mathbb F_2^2\), and alternate the other two
around each cycle. Conservation fails exactly once per odd cycle.
When all vertices of a piece obey conservation, its triple sums
agree and are nonzero. A common zero would restore a nowhere-zero
four-flow on \(J_7\) by putting the port labels on the restored
edges, excluded by the finite checks.

If all clones of a Petersen block and all vertices in the pieces
incident to that block obey conservation, the nonzero triple sums
give a flow on the block with three external labels. Conservation
at each base vertex follows by summing over its clones. The three
external labels sum to zero by summing over the block. Restoring
the missing vertex would give a nowhere-zero four-flow on Petersen,
also excluded. Each failed vertex can affect at most two blocks.
Thus every 2-factor has at least \(N/2\) odd cycles. Taking \(N\ge12\)
gives the claimed range.

## Finite checks

Run the [checker](replay/check_five_flow_moments.py) from the root.

    python3 research/combinatorics/replay/check_five_flow_moments.py

The internal run used Python 3.12.3 and NumPy 1.26.4. All graph
inputs are constructed in the file. Petersen has two layers labelled
\(0,\ldots,4\) and \(5,\ldots,9\), with steps one and two modulo
five within layers and the corresponding pairs joined.

* A depth-first tree gives a fundamental cycle basis with entries
  zero and one. The checker verifies conservation and the identity
  on chords. It fixes the first chord to one and enumerates nonzero
  choices on the rest, discarding a branch exactly when a completed
  reading vanishes. Scaling justifies this normalization at five.
  At four any nonzero label can be sent to one by a linear
  automorphism of the Klein group. The latter search gives the
  empty set on both Petersen and \(J_7\). Deleting each edge of
  Petersen minus vertex 0 separately verifies connectivity.
* At five it computes (1) on the representatives, dropping the
  common factor four. It uses all monomials of the indicated degrees
  with repetition, stopping early only at the full possible rank.
  All products and elimination are integral with modular reductions.
  The largest monomial before reduction is at most \(4^7\), and
  each unreduced matrix entry is bounded by \(4116\cdot4^3\)
  in signed 32-bit arithmetic. Elimination uses residues modulo
  five. The displayed ranks through degree one for the two pieces
  follow from injectivity in degree two. For Petersen the degree-two
  evaluation rank is computed separately.
* For (6) only cuts with \(z\le5\) need checking. A choice of the
  root side and the tree edges crossing determines a unique shore.
  The checker takes both sides for all choices of at most five
  tree edges, \(2\sum_{j=0}^5\binom{25}j=136812\) cases. Whenever
  \(z+p<6\) the shore has at most three vertices and, if nonempty,
  fewer edges than vertices. Simplicity then implies acyclicity.

## What remains

**Open question.** Can a cubic blocking set in the reduced class
satisfy (2)–(4) simultaneously at every edge? A sufficient step
would be to find one deletion for which the kernel of (1) on
quadrics consists only of quadrics vanishing on its full-support
words. Even excluding the specific product of its two marked
columns from the kernel suffices. A rank defect alone would give
no converse, since vanishing in the truncated ring can lose
lower-degree information about polynomial functions.

The family in Theorem 3 uses pieces with strong
extension properties. The cyclic connectivity and oddness bounds
alone give no such decomposition here. Universal existence and
universal positive prime density both remain unresolved.
