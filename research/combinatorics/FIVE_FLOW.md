# Five-flows from one moving prime

For a fixed finite bridgeless multigraph \(G\), write
\(\beta=|E|-|V|+c(G)\), counting isolated vertices in \(c(G)\).
If \(G\) has an edge, at most **\(2\beta-1\) fixed primes** suffice
to read a uniform flow over \(\mathbb F_5\) on 17a1. The relative
natural density of simultaneous nonvanishing is
\[
                         F_G(5)/5^\beta .
\]
Even a single **scalar** Kurihara number per edge suffices for this
event. Signed localizations give the values of the flow as well.

The [integer five-flow challenge](https://conjectures.io/problems/fulloldproblemscatalog-tuttefiveflow-conjecture)
asks for positivity for **every** such graph. That remains open.
A possible induction starts with a flow having just one zero edge.
We characterize exactly when adding a multiple of one circuit repairs
it. Even on simple cubic graphs of arbitrarily high girth and cyclic
edge connectivity, every such attempt can create arbitrarily many
new zeros. The examples themselves admit nowhere-zero flows.

## Counting and lifting

Orient edges once, allowing parallel edges and loops. A flow has
equal incoming and outgoing sums at each vertex. A loop contributes
to both. For any abelian group of order \(Q\), prescribing values
on the chords of a spanning forest gives one flow, by solving for
each parent edge from the leaves upwards. The last equation in
each component holds by summation. Thus the number of flows with
no zero coordinate is the value at \(Q\) of
\[
 F_G(z)=\sum_{J\subseteq E}(-1)^{|J|} z^{\beta(G-J)} .             \tag{1}
\]
Indeed, setting coordinates in \(J\) to zero leaves precisely the
flows of the spanning deletion. A bridge forces a zero by summing
on one side. The empty edge set gives probability one.

For clarity, the equivalence with integer flows needs only rounding.
Lift the nonzero residues of a mod-five flow to \(a_e\in\{1,2,3,4\}\)
and write \(B\) for the signed incidence matrix. The vector \(a/5\)
in the unit cube has integral boundary \(Ba/5\). Round it to a
zero-one vector \(b\) with this same boundary. Indeed the fractional
edges have no vertex of degree one, so while any remain they contain
a circuit, possibly a loop or digon. Add its signed incidence vector
times a positive real up to the first coordinate hitting zero or one.
This preserves boundary and strictly reduces the fractional support.
Now \(a-5b\) is an integer circulation of absolute values one through
four. Conversely reduction modulo five preserves full support.
This is an existence equivalence. Formula (1) counts modular words.

## The arithmetic readings

Use [the curve and determinant identity](ODD_PRIME_CODES.md#a-determinant-identity-for-one-weight-two-form)
at \(\ell=5\), with Cremona 17a1, coefficients \([1,-1,1,-1,-14]\).
In particular \(\delta_\varnothing=1/4\bmod 5\), the local torsion
multiplier is one, and the rank-zero system is the one supplied by
Kurihara and Sakamoto, Theorem 3.1, as specified there.
Take the good primes away from 5 with nonidentity unipotent Frobenius
on \(E[5]\). Equivalently \(p\equiv1\bmod5\) and
\(\dim E(\mathbb F_p)/5=1\). Densities below are relative to these
primes, omitting the fixed pool and the auxiliary labelling modulus.
We may also work throughout in the single positive-density subclass
of the [cyclic twist graph](ODD_PRIME_CODES.md#uniformity-and-the-scalar-choice).

Here are the exact inputs used from that graph. After the fixed
residue labelling, any finite alternating matrix \(A\) occurs on a
pool of primes, and for that pool the column \(X_j=A_{jr}\) at one
moving prime \(r\) is uniform in natural density. For the full set
of primes just specified, apply the same evaluation proof with
\(D=\mathbb Q(E[5])\). The nonidentity unipotents form one conjugacy
class. The central \(-I\) argument, independence on restriction and
the residue label are unchanged. The extra radicals in the twist
construction serve local character conditions which are unused here.
The determinant identity applies on the full set. For invariant
events such as the zero pattern, the projective law already suffices.
The full set has natural density \(1/20\) among primes. Indeed
there are six choices of fixed line and four nonzero maps from
the quotient to that line giving the nilpotent part. Apply Chebotarev
to these 24 elements in the group \(\mathrm{GL}_2(\mathbb F_5)\) of order
480, using the full image for 17a1. Thus the absolute density on
this choice of domain is \(F_G(5)/(20\cdot5^\beta)\).

On an odd fixed set \(S\) of nullity one, take a kernel vector \(w\)
and a mark \(i\) with \(w_i\ne0\). The [signed localization formula (2)](ODD_PRIME_ORIENTATION.md#one-localization)
reads
\[
 \frac{H_{S,i}(r)}{\delta_{S-\{i\}}}
   =\frac{w^{\mathsf T}X_S}{w_i},\qquad
 H_{S,i}(r)=-[\operatorname{loc}_r K_{S,i}]_{e_r}.                 \tag{2}
\]
The denominator is a fixed unit. By the square identity there,
the reading is nonzero exactly when \(\delta_{S\cup\{r\}}\ne0\).
No moving square root is needed. The scalar alone need not recover
the sign.

## A forest on the chords

**Theorem 1 (A common pool for the edges).**
For any nonempty bridgeless \(G\) the bound \(2\beta-1\) above holds
with one reading (2) per edge up to a fixed sign, using one system
and one moving prime. Each flow has mass \(5^{-\beta}\).
For edges with the same chord set the same reading can be reused.

**Proof.** Run undirected depth-first search in each component,
distinguishing edge labels. Every nonloop chord joins a descendant
to an ancestor, since a search finishes all unvisited neighbours
before returning. Orient tree edges down and chords up. Each chord
and its return path now form a directed circuit. Let \(T_e\) be
the chords whose circuits contain \(e\), so a chord itself has a
singleton set. Loops are singleton circuits. Every set is nonempty
by bridgelessness. For free chord values \(x_j\), the edge value is
\[
                             \sum_{j\in T_e} x_j.                  \tag{3}
\]
Changing an edge orientation just negates its reading.

We need a forest on the \(\beta\) chords in which every \(T_e\)
induces a tree. Order chords by increasing depth of their **upper**
endpoint, breaking ties once. Process tree edges from the bottom
up. At a vertex gather the chord sets passed from its children and
the singletons of chords starting there, ignoring loops. Drop the
chords ending there. In each remaining nonempty group keep its
first chord as head. Join the earliest head to all other heads
and pass the merged group up the parent edge.

To verify this procedure, direct links from the earlier to the later
head. Each group passed upwards induces a rooted tree with order
increasing down every link. Within a child group, chords ending
at the current vertex form a suffix since all upper endpoints lie
on the same ancestor chain. Removing a suffix leaves an initial
rooted subtree or nothing. Distinct groups come from disjoint
branches or fresh chords, so the new links join separate components
without cycles. Dropped vertices stay in the forest but never
re-enter a group. The merged group is exactly \(T_e\) for the
parent edge. Subsequent links cannot create extra internal edges
in any previously connected set. This proves the assertion.

Take one prime per chord and one per link. Prescribe the alternating
matrix
\[
                    A=\begin{pmatrix}0&D\\-D^{\mathsf T}&0\end{pmatrix}
\]
with \(D\) the oriented incidence matrix of the link forest, rows
indexed by chords. For \(T_e\) of size \(s\) take \(S_e\) to consist
of those chords and the \(s-1\) internal links. The restricted
incidence matrix has independent columns by leaf removal, and the
kernel of its transpose consists of constants. Hence \(A[S_e]\)
has kernel generated by \((\mathbf1,0)\). Mark any chord. Formula
(2) is exactly (3) on \(x_j=X_j\). The pool has at most
\(\beta+(\beta-1)\) vertices and each scalar test uses \(2s\)
prime factors including \(r\). Uniformity of the chord coordinates
and the forest parametrization give the claim. \(\square\)

For one edge \(e\) nonvanishing has density \(4/5\). For any
\(J\subseteq E\) simultaneous **vanishing** has density
\(5^{\beta(G-J)-\beta}\). Inclusion-exclusion gives the displayed
full-support density. If positive, it is at least \(4/5^\beta\)
for nonempty \(G\), by free scalar multiplication. This bound
already assumes positivity.

The same forest gives the four-flow analogue. Use two disjoint
copies of the incidence construction modulo two in the
[431 graph](THETA_GRAPH.md#reading-the-full-graph), with fixed primes
in \(\mathcal P_1\) and one moving prime \(r\in\mathcal P_3\) for both.
The bit \(c(r\prod_{p\in S_e}p)/2^s\bmod2\) is (3) modulo two,
since in a matching the moving prime must pair with a chord, and
each deleted-row minor of the tree incidence block is one modulo two.
The joint column law realizes two independent uniform binary flows.
At most \(4\beta-2\) fixed primes suffice. Avoiding the pair \((0,0)\)
on every edge has mass \(F_G(4)/4^\beta\) by (1). For a connected
plane graph these are the differences of four face colours, up to
translation. Indeed differences telescope around vertices, the dual
is connected and Euler's formula gives \(\beta+1\) faces. For general
graphs the condition concerns flows, with no planarity assumption.

## A prime passing all three tests

Orient three parallel edges alike. For
\(a,b,c,r=251,421,431,1061\) respectively, take residue generators
\(6,2,7,2\). The six Kurihara numbers in pair order
\(ab,ac,ar,bc,br,cr\) are
\[
                              (0,1,2,2,1,3).
\]
Thus \(A_{ab}=0\). With \(a,b,c\) fixed, read the three coordinates
\[
         A_{bc} X_a,\quad -A_{ac} X_b,\quad
                       -\operatorname{Pf} A[a,b,c,r].
\]
The first two use singleton sets. The third uses (2) with mark
\(a\) and fixed multiplier \(-A_{bc}\). The sum is zero for every
moving prime. At \(1061\) the two Pfaffian terms cannot cancel,
since \(\delta_{bc}\delta_{ar}=4\) and
\(\delta_{ac}\delta_{br}=1\) have the same unit factor times
the respective squared terms. Thus the four-prime scalar is nonzero
without summing it. This example uses the full unipotent set. Its
relative density is \(12/25\), since after choosing a first value
\(x\ne0\) only \(0\) and \(-x\) are forbidden for the second.

On the Petersen graph the forest uses eleven fixed primes. The
counts are \(F_G(4)=0\), \(F_G(5)=240\), with \(\beta=6\). The
respective densities are zero and \(48/3125\).

## Repairing one zero

Fix a nonloop \(e=vu\) of a connected bridgeless graph, put
\(H=G-e\), and let \(f\) be a nowhere-zero mod-five flow on \(H\).
Extend it by zero on \(e\). On traversing an edge against its
orientation, read the negative of its value. A circuit here is a
simple cycle, with loops and digons allowed. A repair adds a nonzero
constant around one circuit through \(e\), aiming for full support.

**Proposition 2 (The exact number of new zeros).**
For \(t\in\mathbb F_5^\times\), the minimum number \(d_t\) of new
zeros upon adding \(t\) along \(e\) and a return path is the largest
number of pairwise edge-disjoint cuts of \(H\) separating \(u,v\)
on each of which **every** edge reads \(-t\) out of the side
containing \(u\). These cuts can be chosen nested and each has
size divisible by five.

**Proof.** Give each traversal cost one when its value is \(-t\)
and zero otherwise. The directed distance from \(u\) to \(v\) is
\(d_t\), since a shortest walk can be made simple. Every return
path pays at least once on each of the stated cuts. Conversely,
for \(0\le i<d_t\) take the vertices at distance at most \(i\) from
\(u\). All outgoing traversals across this cut have cost one and
go from distance \(i\) to \(i+1\). These boundaries are disjoint.
Summing the flow equations over the side gives \(-t\) times the
cut size equal to zero modulo five. \(\square\)

In particular, failure for all \(t\) needs **four distinct** cuts
at this same flow, with the respective constant values. Their
edges may overlap for opposite values. The test only needs four
reachability searches for zero-cost paths.

For example, repair is possible from some \(f\) if \(H\) has an
orientation with a real circulation strictly between one and four
on every edge. Round within the adjacent integers by the circuit
procedure above, keeping zero boundary, and reduce modulo five.
A blocking cut for \(t=1\) would have every outgoing edge at four
and every incoming edge at one in the rounded circulation. Equality
of the two totals would then be impossible for the original strict
circulation on that cut. So \(d_1=0\). This only requires a strict
circulation on the deletion.

There is also a counting test. For a fixed simple \(u\)-\(v\)
path \(P\) in \(H\), let \(R_P(f)\) be its set of signed readings.
Then
\[
 F_G(5)\ \ge\ \sum_{f\ {\rm nowhere\text{-}zero\ on}\ H}
                                  (4-|R_P(f)|).                    \tag{4}
\]
Indeed, \(t\) may avoid \(-R_P(f)\) in exactly this many ways and
one recovers \(t\) on \(e\), then \(f\) by subtraction. Permitting
a different path for every \(f\) loses this injection. In the
arithmetic model, conditioning on a zero reading at \(e\)
gives the uniform law on all flows of \(H\).
If \(d_t=0\) for any such \(f\), the shifted word alone has
relative prime density \(5^{-\beta}\). There is no operation on rational primes asserted
to implement addition.

The distinction between finding a good flow and changing a given
one also occurs in [Esperet, Hendrey, Lagoutte, Marseloo, Norin and
Steiner, Theorem 3.4 and Lemma 3.5](https://arxiv.org/pdf/2512.17342v4#page=9).
Their frozen flow is already nowhere-zero. After orienting values
as 1 and 2, the two colour forests and acyclic contractions in their
criterion obstruct every single-circuit change preserving full
support. Here only circuits through the missing edge matter, and
we can force a quantitative loss on **each** of them.

## Many new zeros on every repair attempt

**Theorem 3 (Unbounded loss).**
Given integers \(d\ge1,\ k\ge3\), there are arbitrarily large
connected simple cubic graphs of girth at least \(k\), with no
edge cut of size less than \(k\) separating two cycles, and a
mod-five flow having just one zero edge \(e\), for which
\[
                         \min_{t\ne0} d_t\ge d .
\]
They admit proper three-edge-colourings, so they also admit
nowhere-zero five-flows.

**Proof.** The idea is to merge equal incoming values in pairs.
Doubling runs through \(1,2,4,3\) modulo five. Every path from one
end of the missing edge to the other must cross each successive
layer in the forward direction at least once.

Use a tree consisting of a three-vertex path with two free half-edges
at each end and one in the middle. Call these five half-edges ports.
A common nonzero value \(a\) directed out of all ports balances
modulo five, with the middle vertex sending \(2a\) to each end.
All internal edges are nonzero. We may also reverse every arrow.

Put \(L=4d-1,\ q=2^L\), and take \(qn\) such trees on the left,
sending 1 out of each port. On the right take \(n\) trees receiving
\(2^L\) at each port. Grow a complete binary tree of \(L\) merging
levels on each right port, so every right tree now has \(5q\)
exposed ports. Pair left ports to right ports by a bijection.
The joining edges carry 1 left to right. At each merger two equal
inputs give their sum. The successive sets of edges carrying
\(2^j\), \(0\le j\le L\), run from the joining edges through
the merger outputs to the original right ports.

Insert \(u\) on a left port before pairing and \(v\) on an original
right port between the last merger and its three-vertex core.
Join \(v\) to \(u\) by \(e\) of value zero. Subdivision preserves
the other values. In \(G-e\) the joining edges are a cut between
the two sides. After including the first \(j\) levels of mergers
on the left of the cut, its edges are the level \(j\) outputs,
ending at \(v\) on the subdivided right port when \(j=L\).
All \(L+1\) cuts separate \(u,v\), are disjoint and have the
claimed outward values. This proves the loss bound by Proposition 2.

### Keeping a proper edge colouring

Use colours \(1,2,3\), independently of the flow values. The basic
tree has a proper colouring with port counts \((3,1,1)\) or any
permutation. Use different colours on the two internal edges.
The remaining colour occurs at all three vertices on ports.
On a right tree start with \((3,1,1)\). Each expansion of a port
into two uses the two other colours. If the count of one colour
was \(a_i\), the exposed count after \(L\) expansions is
\[
                  m_i=5(q+1)/3-a_i ,
\]
since a count at one step becomes the previous total minus that
count, and \(L\) is odd. On the left, per \(q\) trees give colours
\(1,2,3\) the triple occurrence on respectively
\((q-2)/3,(q+1)/3,(q+1)/3\) trees. These integers sum to \(q\)
and give the same counts \(m_i\).

At \(u\) take an original colour-1 port and change the exposed
colour to 2. At \(v\) take an original colour-2 port and change
the colour on the merger side to 1 before expanding. Since \(L\)
is odd, the net change in exposed counts on **both** sides is
\((-1,1,0)\). Give \(e\) colour 3. Pair only equal colours.
The unions of colours 1 and 2, and of 2 and 3, are spanning
collections of cycles. Orient each collection cyclically and add
their signed integer circulations with weights 1 and 2. On their
overlap neither possible relative sign gives zero. This also shows
that every edge lies on a cycle.

### Choosing the pairings

Here is a proof for these particular colour and degree constraints.
Keep \(d,k\) fixed and let \(n\) grow. Choose the three colour
bijections uniformly and independently. Contract each left and
each expanded right tree, including its subdivision if present,
to a vertex, leaving \(e\) aside for now. The resulting bipartite
multigraph has degrees 5 and \(5q\). Only one vertex on each
side is exceptional in its port counts.

First, with probability tending to one, every cut in this contracted
graph of size at most \(K=(5q+1)k\) has a bounded number of vertices
on at least one side. To see this, take the cut side with \(s\le n/2\)
right vertices, and let \(a\) be its number of left vertices. Then
\(|5a-5qs|\le K\). For any fixed choice of these vertex sets,
the partners of the selected right ports of colour \(i\) are a
uniform subset of \(m_i n+O(1)\) left ports, of size \(m_i s+O(1)\).
This subset must differ from the selected left ports of that
colour in at most \(K\) places. There are only \(n^{O(1)}\) such
possibilities, whereas the total number of subsets is at least
\(\binom ns^{m_i}/n^{O(1)}\). For the latter bound choose \(s\)
from each of \(m_i\) groups of \(n\), then allow a polynomial
factor for bounded changes in the binomial arguments.

There are at most \(n^{O(1)}\binom ns^{q+1}\) choices of the two
vertex sets. Indeed \(\binom{qn}{qs}\le(n+1)^q\binom ns^q\)
by partition into \(q\) equal groups, since balancing the chosen
counts maximizes the product of binomials. Again bounded offsets
cost at most a polynomial. Since \(\sum m_i=5q\), the union bound
for each \(s\) is
\[
                       n^{O(1)}\binom ns^{1-4q}.
\]
All exponents hidden here depend only on \(q,K\). Summing from a
sufficiently large fixed \(s_0\) to \(n/2\) gives \(o(1)\) by
\(\binom ns\ge\binom n{s_0}\). This proves the bounded-side claim.

In the expanded graph a cut of size below \(k\) splits at most
\(k-1\) of the original left or expanded right trees, by connectivity
inside each tree. Move each split tree entirely to one side. At
most \(5q\) joining edges per split tree change crossing status.
Ignoring \(e\), the contracted cut has size at most \(K\).
The bounded-side claim and the fixed tree sizes now imply that
some original cut side has at most a constant \(B=B(q,k)\) vertices.

Finally, for every fixed \(g>\max(B,k)\) the contracted graph has
probability bounded away from zero of having no cycles of length
at most \(g\), counting parallel pairs as cycles. Here are details
so that no random regular graph assumption is needed. Let \(Z\)
count such cycles, specified by their actual pairs of ports,
counted once up to rotation and reversal. A compatible prescription
of \(b_i\) pairs of colour \(i\) has probability
\[
                  \prod_i 1/(N_i)_{b_i},
 \qquad N_i=m_i n+O(1)
\]
where the denominator uses falling factorials. Incompatible
prescriptions have probability zero. For a cycle of length \(h\)
there are finitely many ordered patterns of vertex types and
ports. The count of placements for each pattern is a product of
falling factorials of type counts, divided by its fixed symmetry
factor. The type counts are linear in \(n\) up to bounded changes.
Consequently \(\mathbb E Z\) has a finite limit \(\lambda\).
For any fixed \(j\), disjoint cycles contribute \(\lambda^j+o(1)\)
to \(\mathbb E (Z)_j\), by the same count with disjoint vertex
choices and combined pair prescriptions. Overlapping distinct
cycles have more edges than vertices in their union, hence contribute
\(O(1/n)\) by counting placements and required pairs. The alternating
inclusion-exclusion bounds at successive fixed orders therefore
give \(\Pr(Z=0)\to\exp(-\lambda)>0\).

A path of length \(h\le g\) between the two prescribed exceptional
vertices has at most \(O(n^{h-1})\) placements and each needs \(h\)
pairs, so with probability tending to one adding \(e\) creates no
short cycle either. A cycle after expansion would contract to a
nonempty closed trail of no greater length because the pieces are
trees. Choose a pairing satisfying both conclusions. The expanded
graph is simple and has the required girth. Its small cut side
of order at most \(B\) cannot contain a cycle. This also forces
connectivity, since any component of a cubic graph contains a cycle.
This proves Theorem 3. \(\square\)

## What remains

**Open question (Tutte).** Does the simultaneous nonvanishing event
have positive relative density for every finite bridgeless graph?

In a hypothetical counterexample with the fewest edges, discard
isolated vertices. It is connected by multiplication of counts,
and has no loop since a loop can be assigned any nonzero value.
For **each** edge \(e=vu\), the contraction \(G/e\) is bridgeless
because contraction preserves alternate routes. It therefore
has a nowhere-zero flow by minimality. Every such flow must
already balance at \(u\) and \(v\) separately when split back.
Otherwise the two opposite imbalances determine a nonzero value
on \(e\). Hence for every edge one would have
\[
           F_{G/e}(5)=F_{G-e}(5)>0,
\]
and **every** nowhere-zero flow of the deletion would exhibit all
four constant cuts of Proposition 2. In particular at least four
different cuts through \(e\) in \(G\) would have size \(1\bmod5\).

A sufficient step is to show that under this minimality setup
some deletion has a flow missing one of the four cut obstructions.
Theorem 3 excludes choosing an arbitrary deletion flow on the
strength of large girth and cyclic connectivity alone. It leaves
open choosing among flows, changing the edge or using several
circuits. Equidistribution supplies all words of the flow space
with their correct masses, including the obstructed words.

## Finite checks

Run the [checker](replay/check_five_flow.py) from the repository root
with assertions enabled.

    python3 research/combinatorics/replay/check_five_flow.py
    sage -python research/combinatorics/replay/check_five_flow.py --symbols

The Python 3.12.3 run checks induced link trees and the integer
circuit columns on all 1,024 simple labelled graphs on five vertices
in lexicographic edge order. On the empty graph, a disconnected
loop and parallel-edge example, a bridge example, three parallel
edges and Petersen it compares (1) with enumeration of nonzero
chord assignments, using XOR at four. The pairs of counts are
\((1,1),(27,64),(0,0),(6,12),(0,240)\).
SageMath 10.9 additionally checks the curve, the prime and generator
conditions and the six pair residues above. It sums the rational
plus modular symbols with both discrete logarithm weights before
reduction, omitting zero weights. These are internal checks. They
do not evaluate signed cohomology classes, sample limiting prime
densities or prove the unrestricted positivity claim.
