# Linear relations forced by a cyclic six-edge cut

Suppose a smallest bridgeless cubic multigraph failing Tutte's
five-flow conjecture is simple and has minimum cyclic cut size six. Reconnect one shore by
three edges. For some choice of shore and matching, two or three of
those edge readings must satisfy a signed linear equation on **every**
nowhere-zero five-flow. The equation fails on the full cycle space.
Allowing two new vertices instead of just a matching forces a
two-edge equation.

The argument uses both boundary tables. It needs only positivity
for the smaller graphs obtained by closing either shore with a forest.
The finite step uses exact linear real arithmetic. There is also a
general way to test the resulting span obstruction. From one full
word we construct a bipartite graph whose cycle space retains
**exactly** the missing dimensions. This second argument is entirely
algebraic and also applies to the
[two crossed reconnections](FIVE_FLOW_CYCLE.md#two-linear-tests)
when there is no cyclic cut of size six.

Throughout, \(k=\mathbb F_5\), \(V(H)\) is the cycle space of an
oriented graph over \(k\), and \(W(H)\) consists of the words with
every coordinate nonzero. Readings are taken in fixed directions.
We use [the counting and lifting equivalence](FIVE_FLOW.md#counting-and-lifting).

## The two shores

Let \(G\) be a connected simple cubic graph with no cut of size
below six separating two subgraphs containing cycles. Suppose
\(\delta(A)\) consists of six edges and each shore contains a cycle.
Call the ends of the six edges on either shore its terminals.

Each shore is connected. A component containing a cycle needs at
least six exits and leaves none for another component. The six
terminals on a shore are distinct. A vertex with two exits would
be a leaf there and moving it to the other shore would give a
smaller cyclic cut. A vertex with three exits would be isolated.
In particular each shore has at least six vertices. There is no
bridge within a shore. On the side of such a bridge with \(p\le3\)
terminals, a cycle would give a cyclic cut of size \(p+1\) in
\(G\). A tree on \(n\) vertices would give \(n+2=p+1\) by cubicity,
impossible since \(p\le n\).

A closure joins the six ends by a forest with those six labelled
leaves and all internal vertices of degree three. Identify the
leaves with the six terminal vertices. Each new edge is on a cycle,
since a tree edge separates nonempty leaf sets which can reconnect
through the shore. Thus the closure is bridgeless, cubic and loopless,
possibly with parallel edges. A forest with \(j\) components adds
\(6-2j\le4\) vertices. Every closure has fewer vertices than \(G\).

**Theorem 1 (six-edge cut).** In the setting above suppose
\(W(G)=\varnothing\) and every forest closure on both shores has a
full word. Both conclusions follow.

1. For some shore closed by a matching, a signed sum of **two or
   three** distinct new edge readings vanishes on every full word.
2. For some shore there is either a matching with a two-edge
   relation as above, or a closure by two disjoint three-leaf stars
   with two equal readings on every full word. These are edges at
   different stars, read from the shore towards their centres.

The choices of closure may differ. In each conclusion the
indicated readings are independent on the entire flow space.
In particular, for a graph of minimum order failing the conjecture
among bridgeless cubic multigraphs, the closure hypothesis is automatic.

For independence, assign the three matching values arbitrarily.
In the star case assign one reading at each star arbitrarily and
complete each triple to sum zero. The terminal contributions have
total zero, so a spanning tree of the connected shore routes them
when internal zeros are allowed. It remains to prove the assertions
on full words.

## The finite implication

Number the six edges across the cut identically on the two shores.
For \(s\in(k^\times)^6\) of sum zero, let \(f(s),g(s)\) count the
full internal words of the two shores with prescribed **outward**
contributions \(s\). Both functions are invariant under common
nonzero scaling. On the 205 words with \(s_1=1\) we have
\[
                     F_G(5)=4\sum_s f(s)g(s),                       \tag{1}
\]
since the second shore takes \(-s\). The functions are nonnegative
and have disjoint supports when the left side vanishes.

By the [partition formula](FIVE_FLOW_CYCLE.md#exterior-counts)
both functions are in the real span of the indicators \(\chi_\pi\)
of zero sum on each block of \(\pi\). This is the boundary method
described by [Hušek et al., Lemma 5](https://bgw.labri.fr/2016/bgw2016-booklet.pdf#page=168).
Here singleton blocks contribute zero. There are 15 partitions of
type \(2+2+2\), 15 of type \(2+4\), 10 of type \(3+3\), and one
whole block. A forest accepts a word if each tree has total zero
and every internal edge separates leaves with nonzero subtotal.
These are precisely the conditions for the unique flow on the
forest to work. A closure has a full word exactly when its table
is positive somewhere on that forest's accepted set.

| Forest | Number | Normalized words per forest |
|---|---:|---:|
| Three edges | 15 | 16 |
| Two stars | 10 | 36 |
| An edge and a four-leaf tree | 45 | 36 |
| Three pairs on branches at a central vertex | 15 | 81 |
| Four internal vertices on a path | 90 | 81 |

The component sizes give the first three rows directly, with three
splits of the four remaining leaves in the third row. A connected
tree has four internal vertices forming a star or a path. In the
last row choose two unordered disjoint end pairs in 45 ways and
place the two single leaves in either order. The counts in the last
column also follow by choosing one nonzero starting value per tree
and making three choices at each internal vertex, then dividing by
four for scaling.

**Lemma 2 (two tables, computer-assisted).** Let \(f,g\) be any
nonnegative real tables in the partition span with disjoint supports,
each meeting all 175 forest sets. For a matching, use one end of
each pair for its reading. Consider three families of equations.

* \(P\) uses two matching readings and either sign, giving
  \(15\cdot3\cdot2=90\) tests.
* \(T\) uses all three matching readings with coefficients
  \((1,\pm1,\pm1)\), giving \(15\cdot4=60\) tests.
* \(S\) equates a reading from one star with one from the other,
  giving \(10\cdot9=90\) tests.

An equation holds if all positive entries of the table on the
corresponding forest satisfy it. Some equation in \(P\cup T\) holds
on one of the tables. Also some equation in \(P\cup S\) holds on
one of them. The family \(P\) alone does not suffice.

This proves Theorem 1 by (1) and the forest interpretation. We give
the finite decision problems and their controls next.

### Exact decision problems

Form the \(205\times41\) matrix \(X=(\chi_\pi(s))\). Substitute
\(f=Xu,\ g=Xv\) with real variables. Set the last coefficient of
each to zero, using the following identity checked on every row,
with sums over partition types.
\[
    24\,{\bf1}=-5\sum_{222}\chi_\pi+6\sum_{24}\chi_\pi+
                  4\sum_{33}\chi_\pi .
\]
Impose nonnegativity and the disjunction \(f_i=0\) or \(g_i=0\)
in every row. On each table impose a positive entry on every
forest set. To negate a conclusion impose, for each test in its
two families on **each** table, a positive entry among the
accepted words violating the equation. For \(P,T,S\) there are
respectively 12, 13 and 27 such rows per test. All field
calculations end at the choice of these rows. The remaining
constraints are Boolean combinations of linear equalities and
inequalities over the reals.

Fix the first matching \(12|34|56\). Its 16 normalized words have
two orbits under permutations of pairs and reversals within pairs.
Up to sign the three readings either have one magnitude (4 words)
or two (12 words). In the latter case scale the repeated magnitude
to 1, permute the singleton into place and adjust signs. All test
families are invariant under relabelling. The first table meets
the matching. If it hits the first orbit we put a positive entry
at its representative. Otherwise we put one at the second
representative and may impose zeros from the first orbit.
The checker sorts by the partition rows and takes the last index
of each orbit, 204 and 202 counting from zero. It imposes zeros
only on later matching indices, a permissible weakening. It checks
the orbits by all 48 permutations. The two families of decision
problems each return unsatisfiable in both cases.

For a control, the two integer coefficient lists in `CONTROL`
give disjoint tables of support sizes 106 and 99 meeting every
forest and escaping every test in \(P\). The second table on
\(15|23|46\), read at \(1,2,4\), gives precisely
\[
                       (1,3,1),\ (1,2,2),\ (1,1,3).
\]
Their sum of coordinates is always zero, with no fixed signed
pair. This is the only test in \(T\) holding on either table.
Exactly three tests in \(S\) hold on each. These are formal
integer tables. No graph realization is asserted.

## The span from two directed graphs

Let \(H\) be any connected loopless multigraph with \(w\in W(H)\).
For \(t=1,2\), make a directed graph \(D_t\) on the same vertices.
An edge traversed with reading \(a\) in \(tw\) allows that direction
if \(a+1\ne0\). Thus a reading 1 allows only the forward arc,
4 only the reverse, and 2 or 3 both. Let \(B_t\) consist of edges
between distinct strongly connected components of \(D_t\).
The sets \(B_1,B_2\) are disjoint, since doubling exchanges
\(\{\pm1\}\) and \(\{\pm2\}\). The components of \(H-B_t\) are
precisely the strong components.

Make a bipartite multigraph \(J_w\) with these two partitions of
the vertices as its two classes. Each component \(C\) of
\(H-(B_1\cup B_2)\) gives an edge between the two parts containing
it, directed from class 1 to class 2. This graph is connected.
Indeed adjacent vertices of \(H\) are in the same part in at least
one partition. Define the reading on that edge by
\[
  (Q_w x)_C=\sum_{e\in B_1\cap\delta(C)} x_e
                    \quad\text{read outwards from } C.              \tag{2}
\]
It is also the negative of the outward sum over \(B_2\), by
conservation. For a class 1 part use the latter expression and
for class 2 use the first. Internal edges cancel, proving that
\(Q_wx\) is a flow on \(J_w\).

**Theorem 3 (exact span reduction).** For every such \(H,w\),
\[
 \begin{split}
 \ker Q_w &= V(H-B_1)+V(H-B_2)\ \subseteq\ \langle W(H)\rangle,\\
 V(H)/\langle W(H)\rangle
    &\ \simeq\ V(J_w)/\langle Q_w W(H)\rangle .                     \tag{3}
 \end{split}
\]
In particular the codimension of the span of full words is at most
\[
 d_w-\mathbf1_{\{Q_w w\ne0\}},\qquad
 d_w=c(H-(B_1\cup B_2))-c(H-B_1)-c(H-B_2)+1 .
\]
When \(J_w\) is a tree, or has cycle rank one with \(Q_w w\ne0\),
one full word certifies spanning.

To prove surjectivity, prescribe any flow \(z\) on \(J_w\).
On \(B_1\) route the demands \(z_C\) between the contracted
components \(C\). The connected parts of this routing graph are
the class 2 parts, on each of which the demands sum to zero.
Use a spanning tree in each. On \(B_2\) route \(-z_C\) within
the class 1 parts. The remaining imbalance sums to zero within
each \(C\), so route it there. This yields \(x\) with \(Q_wx=z\).

If \(Q_wx=0\), the restriction to \(B_1\) alone can be balanced
inside each \(C\). Subtract this flow on \(H-B_2\) from \(x\)
to get a flow on \(H-B_1\). Both spaces lie in the kernel by
(2). This proves the kernel equality.

For the inclusion, each directed circuit of \(D_t\) contributes
its signed vector as the difference between two full words, by
adding it to \(tw\). A digon using the two arcs of one edge
contributes zero. Within a strong component these vectors span
the whole underlying cycle space. Indeed lift an undirected
signed circuit to an integral circulation on available arcs,
allowing negative coefficients. Each negative arc lies on a
directed circuit. Add enough such circuits to remove the negatives,
decompose the nonnegative integral circulation into directed
circuits and subtract those added. Reduction modulo five proves
the inclusion. Surjectivity now gives (3) and the displayed bound
by the cycle rank of \(J_w\).

### A two-dimensional check on Petersen

Orient the spokes \(i\to i+5\), the outer cycle \(i\to i+1\),
and the inner cycle \(5+i\to 5+(i+2)\), with indices inside each
pentagon taken modulo five. In these three groups in increasing
order of \(i=0,\ldots,4\), take
\[
 w=(21142,\ 43231,\ 32411),\qquad v=(32334,\ 42412,\ 43211)
\]
where each digit is one reading. Both conserve at all ten vertices.
For \(w\) the two strong partitions have respectively
\(\{0,5,7\}\) and \(\{3,5,8\}\) as one part and the complement
as the other. In each case all five crossing arcs go in one
direction. The small part is joined by bidirectional edges.
In the first complement the bidirectional components
\(\{1,2,3,4,9\}\) and \(\{6,8\}\) have arcs both ways between
them. The second complement is connected by bidirectional edges.

After deleting both cuts the parts are
\(\{0\},\{5\},\{7\},\{3,8\},\{1,2,4,6,9\}\). Thus \(d_w=2\).
At the first two parts (2) reads \((3,4)\) on \(w\) and
\((2,4)\) on \(v\). The determinant is 4 in \(k\). Hence the
full words span all six dimensions, even though neither directed
graph is strongly connected.

## Consequences for a counterexample

**Corollary 4 (constraints on each forced closure).** For each
closure \(H\) and relation \(L\) supplied by Theorem 1 the
following hold.

* Writing \(b=\dim V(H)\), the degree-one weighted moment rank
  satisfies \(h_1<b\). In the ring modulo fifth powers the edge
  product is divisible by \(L^4\).
* The circular flow number of \(H\) is exactly five.
* For **every** \(w\in W(H)\), \(L\) factors through \(Q_w\) as
  a nonzero functional killing all projected full words. In
  particular \(J_w\) has a cycle, and if \(Q_w w\ne0\) it has
  cycle rank at least two. There are two edge-disjoint nonempty
  cuts of sizes divisible by five, one with all readings 1
  outwards in \(w\), the other with all readings 1 outwards in
  \(2w\).

Indeed \(L\ne0\) and \(L(W(H))=0\). For the cubic closure the
number of forms is \(3b-3\), so the
[weighted pairing](FIVE_FLOW_MOMENTS.md#the-weighted-pairing)
applies in degree one. Its row for \(L\) vanishes. Equivalently
multiplication by the edge product kills \(L\) in the truncated
ring. Take \(L\) as first variable. Every surviving monomial of
the product must have exponent four in that variable.

The integral lift gives an orientation with a circulation in
\([1,4]\). A circular flow of parameter \(r<5\), with readings
in \([1,r-1]\) in a suitable orientation, could be scaled to lie
strictly inside \([1,4]\). By the
[orientation span formula (2a)](FIVE_FLOW_CYCLE.md#reading-the-linear-obstruction-from-a-real-circulation)
the differences of the integral words would span \(V(H)\), contrary
to \(L\).

Finally (3) gives the claimed factorization and ranks. Neither
\(B_t\) is empty. In each \(D_t\) choose a source strong component.
Every edge in its cut points out and has outward reading 1 in
\(tw\). Conservation gives divisibility by five, and the two
cuts lie in disjoint sets \(B_t\).

### What is left

To exclude a cyclic six-edge cut in a smallest counterexample it
would suffice to prove spanning for the 15 matching closures on
each shore. By (3) it suffices to span their projected spaces,
choosing one reference word per graph. Alternatively one can test
only the listed signed equations. Neither escape is proved for
general shores. A minimum counterexample could also have higher
cyclic connectivity. In that case the same span reduction applies
to a crossed reconnection admitting a full word, but finding
enough projected words remains open. The
[one-cycle obstruction from length twelve](FIVE_FLOW_CYCLE.md#a-sharp-cutoff-for-the-partition-test)
also remains a formal table with no realization established here.

## Replaying the finite step

Run the [checker](replay/check_five_flow_six.py) from the repository
root with Python 3.12.3 and `z3-solver==5.5.0.0` (Z3 5.5.0).

```sh
python3 research/combinatorics/replay/check_five_flow_six.py
```

The checker constructs all inputs, verifies the forest counts,
orbits, row identity, test sizes and control tables, and rejects
overlapping or empty controls. Each decision problem runs in a
fresh process. The internal replay gave `unsat` on matching 204,
matching 202, stars 204 and stars 202. Only these four refutations
are accepted. The computation trusts Z3's exact linear arithmetic
and Boolean search. There is no separately checked proof trace,
independent replay or formal verification.
