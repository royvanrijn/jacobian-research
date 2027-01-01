# Local cut tests for the general five-flow conjecture

A local test may ignore global balance, every large cut, and even
all but one ball of the graph. The radius must be arbitrary. The
reason is that a counterexample would give a **fixed** obstruction
which can be repeated around a ring at cyclic connectivity exactly
six. There is also a local matching formulation. It suggests looking
for a colouring with no small Hall obstruction, allowing uncovered
vertices and global imbalance.

Write \(c(S)=|\delta(S)|\), \(b(S)=\sum_{v\in S} b_v\), and set
\[
             F_b(S)=\frac{5b(S)-3c(S)}{2}.
\]
On a cubic graph this is integral for \(b_v\in\{-1,1\}\).
Call \(S\) bad if \(5|b(S)|>3c(S)\). All radii are in graph
distance. A cyclic cut has a cycle on both sides. A passing signing on a
set means signs on that set for which no subset is bad.

**Theorem 1 (local tests).** The following statements are equivalent.

1. Every finite bridgeless multigraph has a nowhere-zero integer
   five-flow.
2. For every fixed \(r\ge1\), every sufficiently large connected
   simple cubic graph of cyclic edge-connectivity **exactly six**
   has **one** radius-\(r\) ball on which signs can be assigned
   so that no subset of the ball is bad. Count the cut in the
   original graph.
3. For every fixed \(r\ge1\), every sufficiently large graph in
   the same class has a two-colouring with monochromatic components
   trees of order at most three. Give a component \(C\) weight
   \(w(C)=3-|C|\). For every collection \(A\) of at most \(r\)
   components of either one colour, require
   \[
                         w(A)\le w(N(A)),                           \tag{1}
   \]
   summing weights and counting each neighboring component once.
4. In that class the worst-case value of
   \(\min_{b_v=\pm1}\max_S(5|b(S)|-3c(S))\) is sublinear in
   the order. That is, for each \(\epsilon>0\) it is at most
   \(\epsilon |V|\) on every sufficiently large graph in the class.

Neither the signs nor the two colours in the local tests have
prescribed class sizes. The choices can depend on \(r\). No fixed
radius result is asserted to suffice.

Compare [Kochol, Theorems 1.13 and 2.8](https://www.avcr.cz/export/sites/avcr.cz/cs/veda-a-vyzkum/.content/dsc/dsc-teze/kochol_teze_dsc.pdf#page=15)
on the minimum counterexample and on 5-reluctance at cyclic
connectivity at least five. Reluctance counts vertices allowed
to violate conservation. His sublinearity convention uses a lower
limit. We use a uniform bound, a different defect and the
[three-clone construction](FIVE_FLOW_MOMENTS.md#cuts). We include
the small-cut reduction and amplification below.

## Signs and Hall's condition

Here is the [routing argument](FIVE_FLOW_SIGNS.md#from-signs-to-flows)
in the form needed locally. Fix arbitrary edge directions and use
\(B\) for outward minus inward incidence. If \(S\) ranges over
all subsets of a specified vertex set \(Z\), then
\[
    5|b(S)|\le 3c(S)\quad(S\subseteq Z)
    \quad\Longrightarrow\quad
    By=5b\text{ on }Z,\qquad y_e\in\{-3,-1,1,3\}.                 \tag{2}
\]
Contract the outside to a single vertex of demand \(-5b(Z)\)
when nonempty, discarding loops there. The cut inequalities hold
also for sets containing the contracted vertex by complementation.
For \(Z=V\) the total demand is zero by the test. Write \(y=2x-3\)
and use capacities \(0\le x\le3\). The demands on \(x\) are
integral by parity at every cubic vertex and by summation at the
possible contracted vertex. The cut inequalities say exactly that
the demand of each set is at most its outgoing capacity, so
integral routing gives \(x\). This gives a nonzero mod-five
assignment conserving throughout \(Z\).

Conversely, from a nowhere-zero mod-five flow on a cubic graph choose
the unique odd representatives in \(\{-3,-1,1,3\}\). At a
vertex the outward sum is an odd multiple of five of absolute
value at most nine, hence \(5\) or \(-5\). These signs pass all
cuts. We use the [integer lifting argument](FIVE_FLOW.md#counting-and-lifting).

For a passing signing each monochromatic component is a tree of
order at most three. A connected component on \(s\) vertices has
at most \(s+2\) exits, hence \(5s\le3(s+2)\). A cycle would give at
most \(s\) exits. For any colouring with this tree property the
exact positive defect is
\[
       \max_S F_b(S)=
       \max_{A\text{ negative}}\bigl(w(A)-w(N(A))\bigr).           \tag{3}
\]
Indeed add any outside positive vertex with a neighbor inside,
and remove any inside negative vertex with a neighbor outside.
The first operation increases \(F_b\) by \(3d-2\), with \(d\)
neighbors inside before the addition. The second increases it by
\(7-3d\) with \(d\le2\) neighbors inside before removal. At the end
there are whole monochromatic components, with all neighbors of
the included negatives included. For negative components \(A\)
and included positives \(D\) the value is \(w(A)-w(D)\), by
counting the \(s+2\) exits of each tree. We can retain just the
positives in \(N(A)\). Conversely \(A\cup N(A)\) always gives
this value for \(D=N(A)\). Include the empty choice throughout.

In particular, from a positive bad shore \(S\) one gets a violation
of (1) with \(|A|\le |S|\), since negative vertices are only
removed. Reverse the colours for a negative bad shore. With no
size restriction, (1) on both sides is ordinary perfect matching
after replacing each component by \(w(C)\) copies with complete
adjacency between copies of neighbors. This follows by Hall's
theorem, as a subset of copies has the same neighborhood as
the union of the groups it meets. Equations (2) and (3) prove
that statement 1 implies each of the other statements.

## The small-cut reduction

For completeness suppose statement 1 fails. We give the
small-cut argument underlying [Kochol's reduction](https://doi.org/10.1016/S0095-8956(03)00080-7)
with the [partition formula](FIVE_FLOW_CYCLE.md#exterior-counts).
We may take a smallest connected loopless bridgeless cubic
counterexample \(G\) by vertex count. Indeed remove loops,
suppress degree-two vertices and expand higher-degree vertices
to cycles with one old edge per vertex. These operations preserve
bridgelessness, and a flow on the result would give one on the
original by summing at expanded vertices and undoing suppression.
Components consisting only of a cycle are immediate.

Suppose a smallest cyclic cut has \(d\le5\) edges. Then
\(2\le d\le5\). Both shores are connected since a component
containing a cycle needs at least \(d\) exits. No vertex has
two exits, since moving a leaf would give a smaller cyclic cut.
For \(d\ge3\) each shore is internally bridgeless. Otherwise take a side of
an internal bridge with \(p\le\lfloor d/2\rfloor\) terminals.
A tree there on \(h\) vertices would give \(h+2=p+1\) despite
\(p\le h\). A cycle would require \(p+1\ge d\), impossible for
\(d\ge3\). For \(d=2\) we will only use the single pairing
closure, which is bridgeless even in the presence of such a
bridge, since the two terminals must be separated by it.

For each shore let its table count nonzero assignments conserving
internally with specified outward nonzero readings summing to
zero. The tables must have disjoint supports by negating one
assignment. Closing a shore by a forest of cubic trees with the
terminals as leaves adds at most \(d-2\) vertices, fewer than the
other shore contains. The closure is bridgeless, since each new
edge lies on a cycle through the connected shore. Hence each
table meets every such forest by minimality.

By inclusion-exclusion on zero edges each table is a linear
combination of indicators that each block of a partition has
sum zero. For \(d=2,3\) the tables are constant, impossible.
For \(d=4\) the table is a constant plus one coefficient per
pairing. There are words satisfying no pairing, any specified
single pairing, and any specified two. At \(d=5\) it is a
constant plus one coefficient per pair of positions, counted
when the two readings are opposite. The active pairs can be
empty or any two or three edges of a star on the five positions.
For example permute \(11111,11224,11134\). These are all the
possibilities up to permutation and common scaling, also checked
by the [finite check](#replay).

One table has zero constant. At four its coefficients are then
nonnegative, with at least one positive. The other table
vanishes on the single pairing with this coefficient and on
both doubles containing it, contradicting the closure by that
pairing. At five some pair \(ij\) has positive coefficient.
At vertex \(i\) at most one incident coefficient is negative,
by nonnegativity on two-edge stars. Thus at least two of the
other three edges at \(i\) form a positive two-edge star with
\(ij\). The opposite table vanishes there and on all their
three-edge extensions. Subtracting these equations forces all
its coefficients at \(i\) other than \(ij\) to be zero and
the coefficient at \(ij\) to be the negative of its constant.
Likewise at \(j\). It vanishes whenever \(ij\) is active,
contradicting closure by that pair and a three-leaf star.

Thus \(G\) has cyclic connectivity at least six. A parallel pair
would be a short cycle with a cyclic complement by the forest
bound, except on two vertices, where a flow exists. The girth
is at least six. Indeed a shortest cycle of length \(g\le5\)
would have a forest on the other side, so \(|V(G)|\le2g-2\).
At girth five there are already ten vertices within distance two,
and at girth three or four the only possibilities are \(K_4\)
and \(K_{3,3}\), both three-edge-colourable. Two differently
weighted circulations on the two-colour cycles give a five-flow,
using weights 1 and 2 for colour pairs 12 and 23.

## A repeating obstruction at exactly six

Take vertices \(u,v\) of \(G\) at distance at least three, for
example two vertices three steps apart on a shortest cycle. Put \(H=G-\{u,v\}\). The two triples
of neighbors are six distinct ports. Any nonzero assignment
conserving on \(H\), including its six external links, has
**nonzero total** on either triple. The totals are opposite,
and zero would restore \(u,v\) and give a flow on \(G\).

For any subset of \(H\) let \(z\) count its internal exits and
\(p\) its ports. Then
\[
   z\ge \min(p,6-p),\qquad
   z+p<6\ \Longrightarrow\ \text{the subset induces a forest}.    \tag{4}
\]
For the second assertion, if the subset contained a cycle its
complement in \(G\) would have to be a forest. It includes
\(u,v\), so has at least six exits, whether they are in different
trees or in a tree of order at least four. For the first assertion
complement within \(H\) to take \(p\le3\). If \(z<p\), the
second assertion gives a forest, which would need at least
\(p+2\) exits. Here for \(p\le3\) we have \(z+p\le2p-1\le p+2\)
with possible equality only at \(p=3,z=2\). In that case the
forest would be a three-vertex tree consisting entirely of
ports. Two have a common deleted neighbor and are at distance
at most two in the tree, contradicting girth. This proves (4)
and also connectivity, since a component with no ports is
impossible. The piece contains a cycle by the forest count.

Choose an edge \(a b\) of \(G\). Make a base graph from \(m\ge3\)
copies of \(G-a b\) by joining \(b\) of each to \(a\) of the
next cyclically. The base is connected and bridgeless, since
each copy has an \(a\)-to-\(b\) path and the rest of the ring
can substitute for the deleted edge. Replace every base vertex
by three independent clones, and every base edge by a fresh copy
of \(H\). Join one triple bijectively to the three clones of
each corresponding end. The resulting graph is simple cubic.

Here are the connectivity details. For a cut of size below six,
round each piece to the majority side of its ports, breaking
ties arbitrarily. By (4) the cut cannot grow. If the rounded
piece labels differ, at least two base vertices see both labels,
since deleting one vertex cannot disconnect a bridgeless cubic
base. Otherwise some component attaches by only one edge.
Each mixed vertex costs at
least three links, impossible. Take the original shore opposite
the common label. In each piece \(p\le3\) and \(z\ge p\).
With \(d\) clones in the shore and \(j\) links internal to the
shore its boundary is
\(\sum_H(z+p)+3d-2j\ge3d\). Thus \(d\le1\). That clone meets
each piece at most once. A cycle must therefore be inside one
piece, costing \(z+p\ge6\) there. This piece contributes at most
\(d\) to \(j\), and the others pay twice their contribution, a
contradiction. The six links of one piece give a cyclic cut.

Partition the ring into \(m\) connected blocks, taking the
clones of a copy, the pieces on its internal edges, and the
piece on its outgoing ring edge. Each block has fixed order
\[
               L=3n+(3n/2)(n-2)=3n^2/2,\qquad n=|V(G)|.
\]
No assignment of nonzero mod-five values can conserve at every
vertex of **one block**, even with the outside unconstrained.
Sum the three equations at each clone triple. Each internal
base edge acquires a nonzero value by the property of \(H\).
The outgoing ring value is nonzero for the same reason. The
incoming sum must be its negative by conservation. Reinsert
\(a b\) with that value in the base copy to obtain a flow on
\(G\), impossible.

For every signing, (2) now gives a bad subset in every block.
Each radius-\(L\) ball contains its centre's block, so statement
2 fails. By (3), a colouring as in statement 3 violates (1)
on at most \(L\) components of some colour. At least half the
blocks have violations of the same sign. Taking the union of
these bad subsets can only decrease the cut relative to the
sum, and each contributes at least two units of violation by
parity. The defect in statement 4 is at least \(m=|V|/L\).
This proves Theorem 1. \(\square\)


## How much can be rounded?

For a cut of size \(c\) put \(r_c=(-c\bmod 5)\in\{0,1,2,3,4\}\).
In the box \([-1,1]^V\) impose the rounded inequalities
\[
                         5|b(S)|\le 3c-2r_c .                     \tag{5}
\]
For full signs these are equivalent to the original cuts, since
\((3c\pm5b(S))/2\) is then integral and congruent to \(-c\)
modulo five. Give an undecided vertex value zero and call it a
hole. For a partial signing (5) has a useful exact form. Both
slacks \(3c\pm5b(S)\) must be nonnegative, and **at least five**
if \(S\) has an odd number of holes. Indeed the slacks are
congruent to \(2r_c\) modulo five, with parity that of the number
of holes. The smallest allowed values are \(2r_c\) or \(2r_c+5\).

**Theorem 2 (four holes).** Two holes in a partial signing
satisfying (5) on a cubic graph can always be filled. For every
\(k\ge3\) there are arbitrarily large simple connected cubic
graphs with girth and cyclic edge-connectivity at least \(k\)
and a proper three-edge-colouring for which (5) has a vertex
with four holes and all other entries signs. Every passing full
signing changes at least two of those already fixed signs.

With two holes assign opposite signs. The only sets with changed
sum have slack at least five in both directions. The whole-set
inequality forces balance, so the number of holes is even.
The following construction proves the remaining assertion.

### Four terminals and a supply of three-vertex paths

Leave the four vertices of \(K_4\) undecided. Orient a four-cycle
cyclically and orient the two diagonals arbitrarily. Replace
each edge by a path. In order along the path take as internal
vertices \(h\) repetitions of \(+,-\) for the four-cycle, and
\(h\) repetitions of \(+,-,-,+\) for the diagonals, with
\(h\ge k\). Call these internal vertices connectors. Give
\(K_4\) a proper edge-colouring with three colours and colour
each path alternately with its old colour and another one,
starting and ending with the old colour. All connectors on a
path lack the same colour. Pair the positive and negative
connectors on that path bijectively. Write \(M\) for the total
number of pairs.

For the third edges use an auxiliary cubic graph \(R\).
Take \(N\) positive and \(N\) negative three-vertex paths.
Colour the internal edges 1 and 2, and use the five unused
incidences as ports, with multiplicities \((1,1,3)\) by colour.
Join positive to negative ports by a bijection for each colour.

Fix \(g>k+M+2\). We can take \(R\) connected, simple, with
girth and cyclic connectivity at least \(g\), for arbitrarily
large \(N\). Here are details of the specialization of the
[pairing proof](FIVE_FLOW.md#choosing-the-pairings). Use three
independent uniform bijections. After contracting the paths, a
cut of size at most \(6g\) with \(s\le N/2\) positive vertices
on one side has \(s+O_g(1)\) negative ones there. For each
colour with multiplicity \(a\), the \(as\) partners of those
positive ports must differ from the selected negative ports by
at most \(6g\) places. This costs a factor of at most
\(N^{O_g(1)}/\binom Ns^a\) in probability, since
\(\binom{aN}{as}\ge\binom Ns^a\). Including the choices of
vertices gives at most \(N^{O_g(1)}\binom Ns^{-3}\) for each
\(s\), summable to \(o(1)\) above a sufficiently large constant.
Rounding at most \(g\) split paths therefore gives a fixed bound
\(B\) on the smaller shore in \(R\) of every cut below \(g\),
with probability tending to one. The factorial moment calculation
in the pairing proof applies with one type on each side and
port totals \(N,N,3N\). For any fixed length bound the probability
of no contracted cycles up to that length stays bounded away
from zero, including parallel pairs. Take length bound \(B+g\).
Cycles in \(R\) contract to nonempty closed trails. Thus small
shores are forests and \(R\) has the claimed properties.

For each connector pair remove one joining edge of \(R\) of
the missing colour. Choose distinct removed edges at pairwise
distance greater than \(g\), possible greedily for large \(N\).
Join the positive connector to the freed negative end and
vice versa. Call these new edges arms. This preserves the
proper edge-colouring. In the remaining part of \(R\) all
exposed ends are mutually at distance greater than \(k+M\),
also for ends of the same removed edge by girth.

Every cycle crossing into this part has length at least \(k\)
by the distance bound. Cycles entirely in either part have
length at least \(k\) as well. A cut below \(k\) restricts to
one below \(k+M\) in the original \(R\), so on one shore its
vertices in \(R\) form a forest of order at most \(k+M\) by
cubicity. After removal each tree there meets at most one arm.
A cycle on that shore must lie entirely in the subdivision and
contain at least \(k\) connectors. Each costs a separate exit,
either along the arm or from its attached tree, impossible.
This gives cyclic connectivity at least \(k\), and connectivity
since each cubic component contains a cycle.

### Currents and six witnesses

On all arms and surviving joining edges send three units from
positive to negative. On each positive three-vertex path send
one unit from each end to the middle, and reverse this on a
negative path. Outward minus inward current is five times the
sign. On each oriented subdivided edge start with current
\(-1\) on the four-cycle or \(0\) on a diagonal. Add twice the
connector sign at each step. The final value equals the first,
and the resulting current \(y\) has divergence \(5b\) even at
the four terminals. Its magnitudes are at most three. For every
set \(S\),
\[
                3c(S)-5b(S)=\sum_{\delta(S)}(3-y_{\rm out}).
\]
Each subdivided edge whose ends are separated contributes at
least two on the four-cycle, or one on a diagonal, since the
values stay in \([-1,1]\) or \([-2,2]\), respectively. The same
holds for the opposite slack. These weights give five around
a single terminal, proving (5) for any odd number of holes in
\(S\). Even sets only require nonnegativity.

For each terminal pair choose a set containing just that pair
of terminals. Include whole paths between selected terminals,
nothing on paths between unselected terminals, and a prefix from
the selected end on each separated path, ending just before
the first edge attaining the largest outward current (one or
two respectively). Include the entire positive three-vertex
path attached to each included negative connector. These paths
are distinct and have no other arms by separation. Every exit
outside the subdivision now carries three units outward. Thus
the positive slack is exactly the weighted cut of the pair,
six or eight. In particular no pair may both become positive
with the fixed signs unchanged.

More generally if we vary only the holes in (5), the sum of
the two entries at every pair is at most zero. Indeed six and
eight equal the corresponding \(2r_c\), since the witness sets
have two holes. Total sum zero forces equality for every pair
and hence all four values zero. This proves extremality in the
box with (5), since the fixed signs are at box bounds.

If just one old positive sign changes, three terminals must
become positive. That changed vertex would have to belong to
all three pair witnesses among these three terminals. They
have empty common intersection. On a path with both ends in
the triple the two prefixes from opposite ends are disjoint,
since each extremum occurs in each period and \(h\ge3\). On
every other path some witness uses neither end. The attached
paths inherit the same property. Reversing all signs and currents
gives the argument for one old negative sign, using the other
extrema and the opposite three-vertex paths. A passing signing
exists by the proper edge-colouring. This proves Theorem 2.
\(\square\)

## A necessary density for a failed ball

**Theorem 3 (boundary separation).** In Theorem 1 we may
add girth at least twelve to the test class. In this class
fix \(r\), take a graph of order greater than
\(2(3\cdot 2^r-2)\), and let \(U\) be an inclusion-minimal
subset of a radius-\(r\) ball admitting no signing passing all
its subset tests. Then \(U\) is connected and cyclic. The
\(c=c(U)\) boundary edges have distinct endpoints in \(U\),
pairwise at distance at least ten **within** \(U\), and
\[
                     c\ge6,\qquad
                     |U|\ge \left\lceil125c/3\right\rceil\ge250 .
                                                                    \tag{7}
\]
In particular every ball of radius six passes under this order
hypothesis. At larger radii a sufficient condition for a passing
ball is that all its nonempty connected subsets have more than
\(3/125\) exits per vertex.

For the restriction on the test class use the
[short-cycle inequality, Theorem 3](FIVE_FLOW_CYCLE.md#a-sharp-cutoff-for-the-partition-test).
A smallest cubic counterexample \(G\) as above has girth at
least twelve. Otherwise contract a shortest cycle of length
\(j\le11\). It has no chord, and the rest of the graph is
nonempty. The contraction is bridgeless. Some two edges at the
contracted vertex can be joined through the remaining graph,
since none is a bridge. Expand the vertex into a cubic tree
with \(j\) ports and \(j-2\) internal vertices along a path,
putting those edges at opposite ends. Every new edge is on a
cycle and old edges remain on cycles. Minimality gives a flow
on this smaller cubic graph, hence on the contraction. The
short-cycle inequality lifts existence to \(G\), impossible.
Here we already know \(j\ge6\).

Now choose \(u,v\) six steps apart on a shortest cycle.
Their distance is six. Distinct ports within one triple in
\(H\) are at distance at least ten, and across triples at
least four. A cycle using links in the amplified graph has
at least two passages through pieces, since a clone has just
one link to any one piece. Each passage with its two links
costs at least six edges. Thus the same amplification proves
the restricted equivalences.

For the local assertion, identify all vertices outside \(U\)
to a hub and discard loops at the hub. By (2) and the odd
representatives, a passing signing on \(U\) is equivalent to
a nowhere-zero mod-five flow on this graph. Conservation at
the hub follows by summation. The set \(U\) is connected by
minimality, since separate components could be signed
independently. Any cycle through the hub of length at most
eleven contracts to the graph for a proper subset of \(U\),
up to loops at the hub which can be assigned freely. This
contraction has a flow by minimality, and the same short-cycle
inequality gives a contradiction. This excludes parallel
boundary edges at a vertex and proves the distance assertion.
Thus minimum degree inside \(U\) is at least two. A radius-\(r\)
ball has order at most \(3\cdot 2^r-2\), so the complement of
\(U\) has more vertices than \(U\). It cannot be a forest,
since that would require more than \(|U|\) exits while \(c\le |U|\).

The internal radius-four neighborhoods of the \(c\) endpoints
are disjoint binary trees of order 31 by girth, degree and
separation. None has an edge to another, since that would
give distance at most nine. Each tree sends 32 edges from
its last level to the remaining vertices of \(U\), each of
which receives at most three. This gives
\(31c+32c/3=125c/3\). A radius-six ball has at most 190 vertices.
This proves Theorem 3. \(\square\)

## A quadratic test at one vertex

The separation gives a version in which the graph being tested
already has a flow. For a graph \(K\) let \(V_5(K)\) be its
mod-five cycle space, \(W(K)\) the subset with full support.
Orient the edges incident with a distinguished vertex outwards.

**Theorem 4 (two pairs).** The general five-flow conjecture is
equivalent to the following assertion.

* Take a finite connected simple graph \(K\) with one vertex
  \(o\) of degree at least eight and all others cubic, with girth
  at least ten and no cyclic cut below six. At \(o\) choose
  four distinct incident edges in two pairs. Let \(P,Q\) be
  the two sums of paired readings. Require that splitting off
  both pairs as described below gives a graph of girth at least
  twelve.
* Suppose \(P,Q\) are independent on \(V_5(K)\), and \(W(K)\)
  contains a word with \(P\ne0,Q=0\) and a word with
  \(P=0,Q\ne0\). Then \(W(K)\) contains a word with
  \(PQ\ne0\).

Here splitting off a pair means moving its two incidences to
a fresh vertex and adding an edge from the fresh vertex to
\(o\). The two new vertices are distinct. Their new edges
carry \(P,Q\) up to sign. Conservation at the old vertex
then holds automatically. This gives a linear bijection of
cycle spaces by restriction to the old edge labels. No old
edge is a bridge by the assumed full-support words, and each
new edge carries a nonzero value in some lifted flow. Thus the
split graph is bridgeless. The general conjecture on it gives
the desired simultaneous word.

Conversely, suppose the conjecture fails. By Theorems 1 and 3
there is a ball failing the test in the girth-twelve class,
with the required order bound. Take \(U\) as in Theorem 3 and
let \(D\) be its graph with the exterior identified to \(o\).
It has girth at least twelve, using the boundary separation
for cycles through \(o\). Its \(c\) neighbors at \(o\) are
the boundary vertices of \(U\).

First contract **all** the \(c\) edges at \(o\) and keep the
other edge labels. The resulting graph is the graph for the
patch with all boundary vertices removed. Every pair of edges
that used to enter one boundary vertex now has a sum \(L_i\)
at the hub. On the full cycle space the possible vectors of
sums are precisely the hyperplane \(\sum_i L_i=0\).
Indeed arbitrary demands of total zero can be routed on the
connected graph induced by \(U\) along a spanning tree when
zeros are allowed. On full-support words some \(L_i\) must
vanish, since reversing the contractions would otherwise give
a full-support word on \(D\). For each \(i\) there is a word
with just \(L_i=0\). To see this, contract only edge \(i\)
of the star in \(D\). This is the graph for a proper subset
of \(U\) and has a full-support word by minimality. It must
give zero on the edge when lifted back. Now forget the other
star readings too. This proves the claimed covering by
hyperplanes, with a separate witness for each hyperplane.

Finally choose **any two** of these edges \(i,j\) and contract
just those two in \(D\) to obtain \(K\). All vertices except
\(o\) are cubic and its degree is \(c+2\ge8\). Every cycle
lifts through the contracted tree by adding at most two edges,
so girth is at least ten, ruling out loops and parallel edges.
Any cyclic cut below six would have a cycle away from the hub.
That same shore has the same cut in the original cubic graph,
where its complement contains a cycle outside \(U\) by Theorem 3.
Thus the cut is impossible. The two pairs have independent
sums \(P,Q\), since the projection of the sum-zero hyperplane
onto these two coordinates is surjective. The two single-zero
witnesses give both required words by retaining the other
\(c-2\) nonzero readings. Yet \(PQ\) vanishes everywhere on
\(W(K)\), since the split graph is \(D\). This proves Theorem 4.
\(\square\)

In particular the remaining assertion asks only to exclude a
specific **reducible** quadratic in the kernel of evaluation on
\(W(K)\). The two individual witnesses exclude a single factor
vanishing everywhere. The
[quadratic moment test](FIVE_FLOW_MOMENTS.md#the-weighted-pairing)
motivates working directly with evaluation. Demanding injectivity
on all quadratics would impose an additional condition. There
is also a concrete restriction on mixing the two witnesses
\(x,y\). The four ratios \(-x_e/y_e\) must all occur among the
edge labels, since any missing \(t\ne0\) would give \(x+ty\)
of full support with both sums nonzero. This last necessary
condition alone gives no contradiction.

## A target for the general case

A smallest counterexample from the proof of Theorem 1 has
minimum possible worst violation exactly **two**, in the units
of statement 4. In fact delete any edge \(xy\). There is no
cut of size two, so the result is bridgeless. Suppress the two
degree-two vertices and use minimality. Take odd representatives
as in (2) after undoing suppression. The sums at \(x,y\) are
zero, being even multiples of five of magnitude at most six.
Give the deleted edge current five from \(x\) to \(y\). This
gives a balanced signing with
\(5b(S)\le3c(S)+2\) and equality at the upper excess only for
sets containing \(x\) and omitting \(y\). Some such set exists
by (2), complementation and parity. With \(F_b\) in half units
the maximum is one. The amplification explains why a proof of
uniform sublinear defect must handle graphs beyond the minimum
counterexample.

Here is a starting point for the ball test. Take a locally
maximal cut under single vertex flips. Monochromatic edges form
a matching. For a connected nonempty induced shore of cycle
rank \(q\), let \(a\) count its positive vertices without a
positive neighbor inside, \(t\) the exits at negatives and \(d\)
its internal negative-negative edges. Then
\[
                         F_b(S)=q-1-a-2(t+d).                      \tag{6}
\]
Indeed with \(p\) positives and \(m\) negatives the internal
edge count is \((p-a)/2+3m-t-d=p+m-1+q\) and the boundary is
\(p+m+2-2q\). Thus every forest and every connected unicyclic
shore already passes in both directions. At rank two a positive
violation requires all positives paired internally and every
negative surrounded by positives inside. Higher ranks permit a
budget of \(q-2\) for the penalties in (6).

The open step is to choose signs jointly on one ball of each
fixed radius so that all connected shores pass. Disconnected
shores then pass by addition. A sufficient approach would be
to enforce the penalties in (6) at every rank there, in both
directions, while keeping monochromatic edges a matching. This
extra restriction may be too strong. Theorem 1 permits triples
as well. Theorem 2 rules out extending arbitrary rounded partial
signings while keeping all but one of the decided signs. It does
not rule out a selection rule that maintains additional conditions.

Theorem 3 gives another precise target. For every fixed radius
it suffices to find one ball in each sufficiently large graph
in the restricted class where every connected patch with the
boundary separation and size in (7) admits a mod-five flow
after identifying the outside. These flows may be chosen
**independently** for the different patches. The difficult
case is a ball containing dense regions with widely spaced
exits. The hypotheses do not supply a uniform expansion bound.

## Replay

From the repository root run

    python3 research/combinatorics/replay/check_five_flow_local.py

The checker enumerates the words at lengths two through five,
compares (3) and (6) to direct cut counts on three small graphs,
and checks the terminal current and prefix calculations for
\(3\le h\le12\) in both directions. The unrestricted arguments
are written proofs. Theorem 3 also uses the
[short-cycle certificate](FIVE_FLOW_CYCLE.md#replaying-the-certificate).
