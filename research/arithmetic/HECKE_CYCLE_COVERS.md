# Five-cycle double covers from Selmer groups at 431

For a finite loopless multigraph \(G\), let \(N_5(G)\) count **ordered**
five-tuples of even edge sets in which every edge occurs twice. Empty
sets and repetitions are allowed. A cycle below means any even edge
set. Write \(C\subseteq\mathbb F_2^E\) for the cycle space, \(m=|E|\)
and \(b=\dim C\). A cut is the edge boundary of a vertex set, possibly
empty. The cut space is \(C^\perp\), by the incidence matrix.

There are two arithmetic constructions. One twist realises \(C\)
itself. A second construction realises the terms in a signed count
on a cube of twists. The latter can even be made simultaneously of
rank zero with elementary two-primary Tate–Shafarevich groups.

The main combinatorial issue can be stated without signs. Given
cycles \(a,c\), one binary linear system decides whether they work.
The five-cycle conjecture asks whether at least one pair works in
every bridgeless graph. Even allowing every change of basis of a
given nowhere-zero three-bit flow can fail, already on the cube.

## The signed evaluation

Let \(V\) have a basis of \(C\) as rows, with columns \(v_e\). Put
\(M_J=V_J V_J^{\mathsf T}\), \(r_J=\operatorname{rank} M_J\)
over \(\mathbb F_2\). Regard coordinatewise intersection with \(J\)
as a vector on all edges, filling with zeros outside \(J\). Use
the binary matroid convention for the Penrose polynomial
\[
 P_G(t)=\sum_{J\subseteq E}(-1)^{|J|}t^{\dim B_J},\qquad
 B_J=\{x\in C:x\cap J\in C^\perp\}.
\]
This is the Aigner–Mielke definition for the **cycle matroid**,
reproduced in [Chun, Moffatt, Noble and Rueckriemen, (5.1)](https://arxiv.org/pdf/1602.01306#page=18).
No embedding or extra face factor is used.

**Theorem (Five covers and the Penrose polynomial).**
One has
\[
 \boxed{N_5(G)=2^{-m}(-4)^b P_G(-4)
 =2^{4b-m}\sum_{J\subseteq E}(-1)^{|J|}(-1/4)^{r_J}.}
\]
More generally, for a nonsingular binary quadratic form \(Q\)
of dimension \(2t\) with character sum \(\epsilon 2^t\),
the number of \(2t\) cycles with \(Q=1\) on each edge is
\(2^{-m}(\epsilon 2^t)^b P_G(\epsilon 2^t)\).

**Proof.**
Writing \(x=V^{\mathsf T}z\) identifies \(B_J\) with \(\ker M_J\).
For \(2t\) cycles write their edge labels as \(L v_e\), with
\(L:\mathbb F_2^b\to\mathbb F_2^{2t}\) linear. Expand the product
of \((1-(-1)^{Q(Lv_e)})/2\) and average over uniform \(L\).
The \(J\)-phase \(\sum_{e\in J}Q(Lv_e)\) depends linearly on \(M_J\).
Its diagonal entries multiply \(Q\) of each column of \(L\), and
the upper off-diagonal entries multiply polar products of pairs
of columns. Congruence on \(M_J\) amounts to a change of variables
in \(L\).

Split off unit diagonal entries one by one, then alternating
hyperbolic planes and the zero block. A unit contributes
\(\epsilon 2^{-t}\) to the average. A plane contributes \(2^{-2t}\)
by averaging the polar character over the second vector, leaving
only the first vector zero. Thus the average is
\((\epsilon 2^{-t})^{r_J}\). Multiply by \(2^{2tb-m}\) and sum.
The Gauss sum has the stated magnitude by squaring it and applying
the same polar orthogonality.

For five covers the last cycle is the sum of the first four.
The four bits must have weight one or two. Their indicator is
\(Q(x)=1\) for
\(Q=\sum x_i+\sum_{i<j}x_ix_j\).
Its polar matrix has ones off the diagonal and squares to the
identity. There are ten ones and six zeros, giving sum \(-4\).
This also handles \(m=0\). A bridge has \(v_e=0\), so subsets
paired by toggling it cancel.

## A positive count and a cut obstruction

**Theorem (A sum of affine solution counts).**
Write \(1\) for the all-ones vector and juxtaposition for
coordinatewise product. Let
\[
 L_{a,c}:C\oplus C\longrightarrow\mathbb F_2^E,\qquad
 (y,d)\longmapsto (1+a)y+cd .
\]
Then
\[
 \boxed{N_5(G)=\sum_{a,c\in C}
  {\bf1}_{1+a\in\operatorname{im} L_{a,c}}\,
                  2^{2b-\operatorname{rank} L_{a,c}}.}
\]
A term is zero precisely when some edge set \(Y\) satisfies
\[
  Y\setminus a\text{ is an odd cut},\qquad Y\cap c\text{ is a cut}.
\]
Here odd refers to the number of edges. Empty cuts are allowed
in the second condition.

**Proof.**
Make the invertible change on the even five-bit space
\[
 (a,y,c,d)\longmapsto
 (a+c+d,\ a+y+c+d,\ y+c+d,\ c,\ d).
\]
The last two bits recover \(c,d\), and the first and third then
give \(a,y\). If \(c=d=1\) the first three bits must all vanish.
Otherwise \((a,y)\) must be nonzero. Thus
\[
      cd=(1+a)(1+y),\qquad
      c\cap d=E\setminus(a\cup y).
\]
Fixing \(a,c\) gives the displayed affine count. A functional
killing the image and evaluating to one on the target is exactly
the indicated \(Y\). Each of the \(4^b\) tests uses an \(m\)-by-\(2b\)
matrix, against \(16^b\) possibilities for four cycles.

The same change of variables gives another positive count. For
each \(S\subseteq E\) take the number of nowhere-zero two-bit flows
on \(G-S\) times the number of ordered pairs of disjoint edge sets
in \(G-S\) with odd-degree vertex set \(\partial S\) each. Sum
these products. Indeed \(S=c\cap d\), the flow is \((a,y)\), and
the disjoint sets are \(c-S,d-S\). Equivalently, for the latter
factor to be positive there must be an even subgraph of \(G-S\)
whose components, counting isolated vertices, each meet \(\partial S\)
evenly. Take the union in one direction. In the other, join up
pairs of prescribed vertices along paths in each component and
take their symmetric difference and its complement in the subgraph.

## What one eight-flow can and cannot give

Take a nowhere-zero three-bit flow \((a,y,c)\). For fixed coordinates
the fourth row \(d\) must restrict on \(c\) to the edges labelled
\((0,0,1)\). Such a restriction extends to a cycle precisely when
it meets evenly every cut supported in \(c\), by duality. It suffices
to test boundaries of components of \(G-c\). When it extends it has
\(2^{\dim C(G-c)}\) extensions.

Suppose the three rows span a three-space \(U\). For a nonzero
\(c\in U\) the complementing basis \(a,y\) does not matter.
On \(c\) the four possible labels form an affine plane. The sum
of the indicators of any two of its points is affine linear, so
changing the chosen point adds the restriction of a member of
\(U\). Only seven choices of \(c\) need be tested.

**Proposition (A prescribed eight-flow can fail all seven tests).**
On the cube and on the flower graph \(J_5\) there are nowhere-zero
three-bit flows for which no ordered five-cover has a row span
containing the given three-space. On the Petersen
graph every full-support three-space extends. There are precisely
50 distinct four-spaces of five-covers on Petersen.

**Proof.**
First check why testing the seven choices suffices even for
containment. Let \(H\) be the space of even five-bit vectors and
\(f:H^*\to C\) the row map of a cover. If \(U\subseteq\operatorname{im}f\),
lift a basis to a hyperplane of \(H^*\). Its annihilator in \(H\)
is a nonzero vector absent from the edge labels since \(U\)
has full support. If the vector has weight four, permute the
five coordinates to make it \(11101\), the direction of \(d\)
in the displayed change of variables. This gives exactly the
tested situation. If it has weight two, permute it to \(11000\).
On quotienting by this direction, the nine other weight-two labels
give three pairs with identical images and three singletons,
hence at most six different images.
This excludes it for the two examples and for any graph without
a nowhere-zero two-bit flow. In the latter case a missing nonzero
three-bit label would permit projection along it to a two-bit flow.

Here are short certificates, with bit zero indexing the first
edge or vertex. For the cube, list \((i,i\mathbin{\rm xor}2^j)\)
in order of \(0\le i<8,\ 0\le j<3\) whenever bit \(j\) of \(i\)
is zero. For \(J_5\), list \((i,i+5t)\) in order of \(0\le i<5\),
\(1\le t\le3\), then the circuits on \(5,\ldots,9\) and on
\(10,\ldots,19\) in cyclic order including the closing edges.

| Graph | Three cycle masks | Vertex masks giving the seven cuts |
|---|---|---|
| Cube | 318, 1781, 2701 | 3, 5, 12, 77, 68, 119, 80 |
| \(J_5\) | 425912157, 248855262, 1005453683 | 384, 264, 192, 33, 66, 96, 3072 |

In each case the three masks are even subgraphs and all seven
labels occur. In increasing order of the seven nonzero masks \(c\)
in their span, each cut lies in \(c\) and meets each of its four
label fibres oddly. Thus no basis change works.

For Petersen enumerate triples of distinct nonzero cycles among
the 63, retaining those covering every edge and merging equal
spans. No two cycles cover all edges. Hence the retained triples
are independent. For each space, summing the extension counts
over its seven choices gives 1, 2, 3 respectively for 100, 60, 10
spaces. For each choice of \(c\) there are \(6\cdot4\) ordered
complements \(a,y\). This gives \(24(100+120+30)=6000\).

In fact **on any graph without a nowhere-zero two-bit flow**
a cover uses all ten weight-two labels. Otherwise project along
an unused weight-two label as above and then along a missing
three-bit label. Thus its span has dimension four. Two covers
with the same span differ by a linear automorphism of \(H\)
preserving all ten labels, hence permuting the five remaining
nonzero vectors. These weight-four vectors span, and coordinate
permutations induce every permutation of them. There are exactly
\(5!\) covers per span. This proves the claimed \(6000/120=50\).
The missing labels also give precisely five full-support
three-spaces within each such four-space.

## Arithmetic at 431

**Theorem (One marked twist and a cube of twists).**
Set \(E_0=[1,-1,1,-9,-8]\) of conductor \(431\).
One quadratic twist of \(E_0\) realises \(C\) as its entire
two-Selmer group via ramification at \(m\) designated primes.
Thus \(N_5\) counts five ordered classes ramifying exactly twice
at each designated prime. In a separate family one can choose
\(2b\) base primes and \(m\) disjoint pairs of primes. Let
\(\Delta_J\) be the product of the base primes and the pairs in
\(J\), signed to be one modulo four. With
\(S_J=\operatorname{Sel}_2(E_0^{(\Delta_J)}/\mathbb Q)\),
\[
 S_J\simeq B_J\oplus B_J,\quad s_J=\dim S_J=2(b-r_J),\qquad
 \boxed{N_5=2^{2b-m}\sum_{J\subseteq E}
       (-1)^{|J|+b-s_J/2}|S_J|.}
\]

**Proof.**
Apply [binary ramification realisation](HECKE_SELMER_CUTS.md#realising-the-required-support-spaces)
to \(C\), using independent rows of the vertex incidence matrix
as checks. Odd codimension adds one coordinate that vanishes on
the kernel. The affine count then takes place entirely in copies
of this one Selmer group.

For the second assertion take the bipartite graph with off-diagonal
block \(D_E\), where
\[
 D_J=\begin{pmatrix}0&V_J\\ V_J^{\mathsf T}&I_{|J|}\end{pmatrix}.
\]
It is a simple graph even though \(D_J\) has diagonal ones, since
the two vertex parts are disjoint. Retaining both base sets and
both vertices for each \(e\in J\) gives the block \(D_J\).
The kernel vectors in either part have form
\((z,V_J^{\mathsf T}z)\) with \(M_Jz=0\). The
[graph theorem](HECKE_PRIME_DEPTH.md#graphs-from-selmer-ranks)
chooses the primes once. The
[elliptic twist calculation](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero)
identifies the whole Selmer space of each twist with that kernel.
Substitute in the signed evaluation. For bridgeless \(G\) this
uses the fewest vertices possible for a fixed base and disjoint
added blocks of an induced-graph realisation of these nullities.
The empty set requires \(2b\) vertices. Each singleton drops
nullity by two since \(v_e\ne0\), and adding one vertex can drop
nullity by at most one.

## One prime for all the rank-zero specialisations

The spaces for different \(J\) can have dependent exterior squares.
Making the pairing perfect on each space separately would not
justify doing so simultaneously. The following construction keeps
the same nullities and the same base projections.

**Theorem (Independent pairings on the enlarged twist family).**
Partition the \(m\) edges into sets of sizes \(h\) and \(m-h\).
Enlarge the added blocks by a total of
\(4b(2^h+2^{m-h}-2)\) transvection primes. With the new signed
products \(\Delta'_J\), there is a positive relative density of
common admissible primes \(\ell\) for which **all** the twists
\(E_0^{(\ell\Delta'_J)}\) have rank zero and
\[
 \Sha(E_0^{(\ell\Delta'_J)}/\mathbb Q)[2^\infty]\simeq
   B_J\oplus B_J .
\]
Thus the same signed count holds with the order of this primary
group in place of \(|S_J|\). The relative density among admissible
primes is
\[
       \prod_{J\subseteq E}\prod_{i=1}^{b-r_J}(1-2^{1-2i}).
\]
Here admissibility means a good three-cycle prime for the common
two-torsion, locally square at two and every bad prime of the
finite family. This uses the project's simultaneous first pairing
theorem. The construction makes no semistability claim.

**Proof.**
Let \(R=\mathbb F_2^{2b}\) be the base coordinate space.
Projection to \(R\) is injective on each kernel above. For each
base coordinate \(i\) and each nonempty subset \(T\) of either
part add two vertices \(p_{i,T},q_{i,T}\) to the block of
\(e=\min T\) in a fixed ordering. Join \(q_{i,T}\) to \(p_{i,T}\)
and to \(p_{i,T-\{e\}}\), interpreting \(p_{i,\varnothing}\) as
base vertex \(i\). There are no other new edges. In an induced
graph write missing coordinates as zero.

Eliminate in decreasing order of \(|T|\). The equation at each
present \(p\) forces its partner \(q\) to zero since all child
\(q\)'s already vanish. Thus the original equations are unchanged.
In increasing order of \(|T|\) the equation at each present \(q\)
now gives the unique extension of the base vector \(x\),
\[
                 p_{i,T}={\bf1}_{T\subseteq J}\,x_i.
\]
This includes the case of absent vertices by zero extension.
Use the graph theorem on the enlarged graph. Its vertex classes
in the common cohomology space are independent, as each has a
distinguishing inertia coordinate.

Write \(K_J\) for the new kernel in these common coordinates.
In any relation \(\sum_J w_J=0\) with \(w_J\in\bigwedge^2 K_J\),
take a maximal \(J\) with \(w_J\ne0\). Write \(J=L\sqcup R'\)
according to the partition. Read the coefficients at
\(p_{i,L}\wedge p_{j,R'}\) for \(i<j\). On a term indexed by \(I\)
these read the \(i,j\) base coefficient multiplied by
\({\bf1}_{J\subseteq I}\). This holds also when one or both parts
are empty. Hence all base coefficients of \(w_J\) vanish,
contradicting injectivity on exterior squares. The sum is direct.

By [simultaneous Cassels–Tate pairings](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings)
the first pairings are therefore independently uniform alternating
forms, regardless of their initial values. In dimension \(2t\)
the first row off the diagonal is nonzero with probability
\(1-2^{1-2t}\). In this case split off a hyperbolic plane, leaving
a uniform alternating form of dimension \(2t-2\). This gives the
product. A perfect first pairing kills the image from four-Selmer.
There is no rational two-torsion, so the rank is zero and no
order-four class survives. Conversely the rank-zero elementary
case has perfect first pairing by the same lifting rule.

## How much information the Selmer dimensions retain

**Proposition (Recovering the code and a sharp failure outside cycle spaces).**
For any binary code with \(b\) independent generator rows on
\(m\) coordinates the same construction gives an indexed Selmer
family. At most \(1+m+b(m-b)\) adaptively chosen dimensions
recover the code with its coordinate labels. Yet the signed sum
can vanish even with every coordinate active, an eight-cover,
linearly independent matrices \(v_ev_e^{\mathsf T}\), and
simultaneously elementary primary groups at rank zero.

**Proof.**
The graph of primes only uses the generator matrix. In all
the preceding algebra replace \(C^\perp\) by the dual code.
The empty selection gives \(b=s_\varnothing/2\). Moreover,
\[
   s_J=s_\varnothing-2|J|
   \quad\Longleftrightarrow\quad
   \{v_e:e\in J\}\text{ is independent as an indexed family}.
\]
Indeed \(V_J V_J^{\mathsf T}\) has rank at most that of \(V_J\).
For independent columns \(V_J^{\mathsf T}\) is surjective, so the
rank is \(|J|\). Greedily choose a column basis with at most
\(m\) tests. Use it as the identity block. For each remaining
column and each basis position, exchange the two. The resulting
test succeeds exactly when the corresponding entry is one.
This recovers the generator matrix up to row operations and hence
every other term. The order of the indices matters.

For the failure take the **cut space** of \(K_6\), generated by
the first five vertex stars. Its columns are the five unit vectors
and their ten pairwise sums. The off-diagonal entries first isolate
the ten pair matrices and the diagonal then isolates the five
others. Thus even prescribing arbitrary binary quadratic values
at these columns is consistent. The six vertex stars give a
six-cover, which can be padded to eight.

Five cuts would label six vertices by five-bit words at pairwise
distance two. Translate one word to zero. The remaining five
would be distinct two-subsets of a five-set meeting pairwise.
There are at most four. If two meet at \(i\) and a third omits
\(i\), it joins their other endpoints and only the three sides of
that triangle are possible. Otherwise all sets share one point.
Deleting any designated edge already restores a five-cover:
identify its endpoints and assign the five singleton words.

This code cannot be a graph cycle space. Nonzero distinct columns
would exclude bridges and degree-two vertices, since the incident
pair at a degree-two vertex would have equal columns. After removing
isolated vertices a loopless graph with 15 edges would have at
most ten vertices and cycle dimension at least six. The example
therefore shows why the graph hypothesis matters, while the
indexed Selmer dimensions retain enough information to detect it.

The independence property really does hold for graph cycle spaces
with nonzero pairwise distinct columns. For \(e=uv\), in \(G-e\)
no single edge separates \(u,v\). Such an edge would give a two-edge
cut in \(G\), hence equal columns. Take a \(u,v\)-path in \(G-e\)
and allow its edges only backwards, leaving other edges usable
both ways. If \(v\) is unreachable from \(u\), the original path
leaves the reachable set exactly once and only this edge crosses
the boundary, a contradiction. Adding the new path to the old,
cancelling opposite traversals and deleting circuits, gives two
edge-disjoint paths. With \(e\) added to each, the resulting two
cycles meet only at \(e\). Evaluating a linear combination of the
column matrices on the two row coefficient vectors therefore
extracts the coefficient of \(e\).

## Explicit checks

**Proposition (Twists for the triangle, tetrahedron and Petersen graph).**
For the triangle the paired construction has dimensions
\(2,0,0,2,0,2,2,0\) in subset-mask order. For \(K_4\) the
multiplicities of dimensions \(0,2,4,6\) are \(28,28,7,1\).
The single Petersen twist below has dimension six and exactly
6,000 ordered covers in the designated supports.

**Certificate.**
For the paired graphs take edges in lexicographic order and
the free-column basis of the incidence kernel in increasing order.
Interleave the two vertex parts, base pairs first. For the triangle
the primes are
\[
 (73,239),\ (419,1061),\ (1097,2017),\ (2389,18233).
\]
The base twist is \(-17447\). The signed count is
\((4\cdot4+4\cdot1)/2=10\). For \(K_4\) use the ordered pairs
\[
\begin{gathered}
 (73,239),\ (641,683),\ (1109,1361),\ (2797,9311),\
 (21491,69073),\\
 (143197,352007),\ (392851,515969),\
 (901529,2948573),\ (15322337,42147557).
\end{gathered}
\]
The first three are the base. The signed sum uses the individual
masks, giving 180. Before enlargement the ranks of the joint
exterior-square maps are 4 out of 4 and 21 out of 85. After a
balanced split they are 4 out of 4 and 85 out of 85 on 24 and
186 vertices respectively. These last two checks are linear
algebra. No enlarged prime search is needed for the theorem.

For Petersen, take the negative product of the following primes.
Mark the outer pentagon, then the spokes, then the edges of the
inner star, each indexed by \(0\le i<5\), with star step \(+2\).
The last prime is the unmarked parity coordinate.
\[
\begin{gathered}
73,79,239,419,2017,\quad
2843,3797,63241,89989,192173,\\
251677,463319,2314673,3802961,4345769,\quad5147369 .
\end{gathered}
\]
One ordered cover has ramification masks
\((11458,19208,21601,31,13236)\).
For the incidence checks take the first nine vertex rows, with
outer vertices first. Pair consecutive checks as in the
binary ramification construction.

Run [the replay](hecke-slice-profiles/replay/check_cycle_covers.py)
with Python 3 and PARI/GP. The command from the repository root is

    python3 research/arithmetic/hecke-slice-profiles/replay/check_cycle_covers.py --deep

It reconstructs the prime matrices in the cubic field
\(y^3-y-8=0\), checks the fixed-root derivative for the stated
elliptic curve and tests both residue fields after removing the
specified valuations. The resulting kernels give the marked
spaces. For an additional dimension check it uses PARI's
[ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
on all \(8+64+1\) twists. With no rational two-torsion the upper
rank bound plus the third entry gives the two-Selmer dimension.
This does not require the two rank bounds to agree. Omitting
the flag skips the 64 extra calls for \(K_4\).

The direct count, affine count and Penrose evaluation also agree
on the empty graph (1), three parallel edges (60), \(K_5\)
(172,720), \(K_{3,3}\) (840), the cube (3,960) and a triangle with
a bridge (0). These six additional checks are combinatorial. The checker also recovers
the cut code of \(K_6\) using dimension queries and checks its zero count.

## Relation to the literature and remaining question

[Garijo, Goodall and Nešetřil, §§3.2 and 3.2.4](https://iti.mff.cuni.cz/series/2011/547.pdf#page=7)
use weight-two flow labels and Fourier analysis, including a
recurrence in the five-colour case. The signed evaluation here
uses a quadratic character and the binary matroid polynomial.
No priority claim is intended.

For cubic graphs [Hoffmann-Ostenhof, Theorem 0.4](https://arxiv.org/pdf/1209.0096#page=3)
already uses the intersection of two cycles and a four-flow on
its complement, with a containment condition for a prescribed
cycle. In our notation the intersection is \(S\). It is a matching
in the cubic case since a nowhere-zero flow on \(G-S\) excludes a
vertex of degree one and \(S\subseteq c\).

The component parity test for **fixed** \((c,a,y)\) on a cubic
graph, including its number of extensions, is exactly
[Hušek and Šámal, Theorem 3.16](https://arxiv.org/pdf/2607.24724#page=12).
In their notation \(F=c\), \(M=E\setminus(a\cup y)\) is a matching,
and \(Z=\partial M\). A component meets \(Z\) evenly precisely when
its cut meets \(M\) evenly. Their Conjecture 3.19 asks for some
flow passing this test. Here the two-cycle count leaves \(y\)
free, and the seven tests handle every change of basis within a
prescribed three-space.

The [OpenAI verification record](https://github.com/openai/cdc-lean/blob/main/VERIFICATION.md)
concerns ordinary cycle double covers.
[Geelen, §§2–3](https://arxiv.org/pdf/2607.15399) explains the
linear system with eight available colours starting from a
nowhere-zero three-bit flow on a cubic graph.
[Zhou and Wang, Conjecture 1.4](https://arxiv.org/pdf/2610.01137#page=2)
state the five-even-subgraph question. The cut test isolates the
extra requirement for retaining a prescribed three-space.
It leaves open whether every bridgeless graph admits **some**
pair \(a,c\) avoiding the odd-cut obstruction. Passing to
simultaneously rank-zero twists does not establish strict positivity.
