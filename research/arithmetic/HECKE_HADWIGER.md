# Six colours and complete minors on the same twist of 431

There is a single multiplication test for the two sides of the
seven-vertex case of Hadwiger's question. It acts on six-dimensional
subspaces of a marked two-Selmer group. The product records simultaneous
ramification at each designated prime. A relation between the products
records two blocks of vertices that can be merged without introducing
a new monochromatic edge.

* Excluding a \(K_7\) minor requires such a relation on **every**
  partition into seven connected blocks.
* Six-colourability requires such a relation on **some**
  partition into seven independent blocks.

The two tests can be run on the same curve using just linear
restrictions and coordinatewise products. The implication between
them remains open here. A pair of graphs below shows exactly why
retaining the labels of the restrictions matters.

## The minor from the dimensions

Take a finite connected simple graph \(G=(V,E)\), with \(n=|V|\).
On a suitable quadratic twist of \([1,-1,1,-9,-8]\) use the
[marked cut construction](HECKE_SELMER_CUTS.md#realising-the-required-support-spaces).
Thus \(S\) is the space of binary vertex functions modulo constants,
identified with the two-Selmer group by its ramification readings
\(\rho_{ij}(x)=x_i+x_j\) at the designated edge primes. If the
marking has an invisible kernel, take its image first. For
\(F\subseteq E\) write
\[
 S_F=\bigcap_{e\in F}\ker\rho_e,\qquad d_F=\dim S_F=c(V,F)-1.
\]
Indeed, the functions are constant on the components, including
isolated vertices. Inclusion-exclusion over equal endpoint colours
gives the polynomial identity
\[
 P_G(q)=q\sum_{F\subseteq E}(-1)^{|F|}q^{d_F}.
\]
It holds at every positive integer and hence identically. For a
disconnected graph in its own cut space replace the prefactor by
\(q^{c(G)}\) and subtract \(c(G)\) in the dimension formula. This
is the chromatic specialization of the subset expansion in
[Sokal, (2.1) and §2.2](https://arxiv.org/pdf/math/0503607#page=3).
No field of order six is needed.

For \(U\subseteq S\), define
\[
 \mu_U:\operatorname{Sym}^2 U\longrightarrow\mathbb F_2^E,\qquad
 xy\longmapsto(\rho_e(x)\rho_e(y))_{e\in E}.
\]
Its image is the Schur square of the restricted binary code. This
uses only the marks. There is no internal multiplication on the
Selmer group assumed here, and this map is distinct from a cup
product or the Cassels–Tate pairing.

**Theorem (Complete minors from unramified subspaces).**
For \(2\le t\le n\), the graph contains a \(K_t\) minor if and only
if some \(F\subseteq E\) has \(d_F=t-1\) and
\(\operatorname{rank}\mu_{S_F}=\binom t2\).
At that dimension the product rank equals the number of distinct
nonzero restricted edge readings. A rank of at least \(\binom t2-1\)
detects a \(K_t\) minus one edge minor for \(t\ge3\), with the same
existential quantifier on \(F\).

**Proof.**
More generally, let \(U\) consist of functions constant on each of
\(t\) nonempty blocks of a partition, modulo constants. Write \(x_i\)
for the indicator of block \(i\) in \(U\). Their only relation is
\(\sum_i x_i=0\). The \(\binom t2\) products \(x_ix_j\) with \(i<j\)
are a basis of \(\operatorname{Sym}^2U\), since they span even the
squares by multiplication of this relation. Their images are the
disjoint indicators of edges joining the respective pairs. Hence the
missing pairs index a basis of the kernel. The nonzero forms on
\(U\) are distinct for distinct adjacent pairs, as seen by testing
the \(x_i\).

For \(U=S_F\) the blocks are the connected components of \((V,F)\).
Contract them. Conversely any model of the indicated minor consists
of disjoint connected branch sets. Absorb remaining vertices along
incident edges until the sets partition the connected graph. Take
\(F\) to be the union of spanning trees of these blocks. The required
adjacencies survive. This also proves that one need only test
forests of size \(n-t\). The connected complete partition description
of the Hadwiger number is classical, see
[Rubio-Montiel, p. 2](https://arxiv.org/pdf/1701.08417#page=2).

In particular, the product rank is computable from **indexed
dimensions alone**. Discard \(e\) if \(d_{F\cup\{e\}}=d_F\).
Among the remaining edges identify \(e,f\) exactly when
\(d_{F\cup\{e,f\}}=d_F-1\). Nonzero binary linear forms are then
equal. Count the resulting classes.

## The two tests at dimension six

Suppose \(n\ge7\). Complete the marking to all pairs by summing
edge readings along paths. This is path independent since all
cycle sums vanish. Alternatively start with all pair primes on
[one rank-zero twist](HECKE_SELMER_CUTS.md#one-twist-for-all-graphs-on-a-fixed-vertex-set).
With padding, project to the pairs on \(V\) and discard the common
kernel. Products \(\mu_U\) are still evaluated on \(E\) alone.

Let \(\mathcal P\) consist of the **distinct** six-dimensional
intersections of kernels of completed pair readings. They are exactly
the spaces of functions constant on seven blocks. Each partition is
recovered by asking which completed readings vanish identically.
For \(U\in\mathcal P\) put
\[
 Z(U)=\{e\in E:\rho_e|_U=0\},\qquad
 \eta(U)=21-\operatorname{rank}\mu_U .
\]
Then \(U=S_{Z(U)}\) means all seven blocks induce connected graphs.
At the other extreme \(Z(U)=\varnothing\) means all are independent.

**Theorem (A nonnegative count for six-colourability).**
Write \(\Pi_j\) for the unordered partitions of \(V\) into \(j\)
nonempty independent blocks. Then
\[
 \boxed{
 \sum_{\substack{U\in\mathcal P\\Z(U)=\varnothing}}\eta(U)
 =\sum_{\pi\in\Pi_6}\sum_{B\in\pi}(2^{|B|-1}-1).
 }
\]
This integer is positive precisely when \(P_G(6)>0\).
The \(K_7\)-minor exclusion is precisely
\(\eta(U)>0\) for every \(U\in\mathcal P\) with \(U=S_{Z(U)}\).

**Proof.**
On the left, mark one missing pair of blocks and merge it. On the
right, choose one block and split it into two nonempty unordered
parts. The operations are inverse because there is no edge between
the two parts. For \(n\ge7\) every six-block partition has a block
that splits. Any colouring using fewer colours can be refined to
six nonempty classes. For the last assertion apply the minor test.

For the exact polynomial value one can also count the distinct
full-support intersections of dimension \(j-1\) in the completed
marking. Their number is \(|\Pi_j|\), giving
\(P_G(6)=\sum_{j=1}^6 (6)_j|\Pi_j|\) with falling factorials.
These are the graphical Stirling numbers of
[Duncan and Peele](https://cs.uwaterloo.ca/journals/JIS/VOL12/Peele/peele5.pdf#page=1).
The boxed identity tests positivity without cancellation and
keeps the calculation entirely at dimension six.

**Where the preprints leave the problem.** Put
\(M=\max_{d_F=6}\operatorname{rank}\mu_{S_F}\). Taking
[Dvořák, Norin and Turcotte, Theorem 1.1](https://arxiv.org/pdf/2612.22338v1#page=1)
as input, \(M\le20\) ensures there is at least one full-support
partition space in the sum. Taking
[Erginsoy, Theorem 1.1](https://arxiv.org/pdf/2612.04223v2#page=1)
as input, \(M\le19\) ensures that the sum is positive. Both
statements concern finite simple graphs. The two inputs are used
only for this comparison. The first paper also distinguishes the
large-parameter counterexamples from the seven-vertex question.

Thus the remaining case is \(M=20\). On a maximizing connected
partition space the kernel is a **single line**, generated by
the product of the indicators of the missing pair. A counterexample
would have all full-support partition spaces injective under
\(\mu\), even though all connected partition spaces have a
relation. Simply merging the missing pair of a connected partition
preserves every existing monochromatic edge. The problem is to
obtain a relation with none of those edges left.

## An explicit test on a twist at 431

**Proposition (One prime detecting a complete contraction).**
Let \(D\) be minus the product of the following 37 primes, in
the order displayed. Only the first 22 are edge marks.

    79 557 3323 2017 3469 1201 4649 3491 2999 1097 3623
    331 5309 683 1429 1759 2027 3541 3163 941 421 121067
    5113 239 727 5119 3203 3797 2389 73 1327 4159 4211
    293 3511 2143 3659

The two-Selmer group of the twist by \(D\) has dimension seven.
Take \(U=S_{\{121067\}}\). Its six-dimensional product map has
rank 21. Discarding just the mark \(2017\) lowers this rank and
the maximum \(M\) to 20. The curve and its Selmer group stay fixed.

**Proof and replay.** For the first 21 marks list the pairs of
\(0,\ldots,6\) in lexicographic order, splitting vertex 4 into
4 and 7. Use 4 at neighbours \(0,1\) and 7 at \(2,3,5,6\).
The last mark \(121067\) joins 4 and 7. The graph has no
seven-clique, but contraction of that edge gives \(K_7\).
The omitted mark \(2017\) joins 0 to 4. Without it, contraction
gives \(K_7\) minus one edge. No contraction then gives \(K_7\)
since at most 20 of the 21 edges can survive.

The [replay](hecke-slice-profiles/replay/check_hadwiger.py)
checks the signed product modulo four and applies the
[elliptic vertex-kernel calculation](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero).
In \(y^3-y-8=0\) it certifies class number one and takes
\(z_q=q w_q(13-6y)^{e_q}\) for a generator of norm \(q\) at
the degree-one prime, choosing the exponent to kill the strict
dyadic bits. It verifies the local derivative condition at
\((3y^2+7y)/8\), the two valuations and the unit condition.
Each residue matrix entry is checked at both places, stripping
\(q^2,q\) respectively on the diagonal. The resulting alternating
matrix has rank 30. All 128 kernel words project bijectively
onto the cuts of the displayed graph. The last 15 coordinates
may be nonzero. A separate [PARI ell2cover](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)
calculation gives seven basis covers. No Mordell–Weil rank or
Tate–Shafarevich group is claimed for this particular twist.

| Edge marks | Maximum \(M\) | Number of maximizers | Signed sum at 6 | \(P_G(6)\) |
|---|---:|---:|---:|---:|
| All 22 | 21 | 1 | 960 | 5,760 |
| Omit 2017 | 20 | 2 | 1,080 | 6,480 |

Every dimension-six intersection here is a single-edge kernel.
As a direct count, fix the colours of the six-clique outside
\(4,7\) in \(6!\) ways. Vertex 7 has the colour of 0 or 1.
Vertex 4 then has four choices in the full graph. After the
omission it has respectively four or five. In particular a
complete minor is compatible with six-colourability.

## What disappears when prime labels are forgotten

**Theorem (Identical subset counts on opposite sides of the minor test).**
For every \(t\ge6\) there are two simple \((t-2)\)-vertex-connected
graphs on \(t+6\) vertices with chromatic number \(t-1\), differing
by a single edge exchange. For every \(i,j\) the numbers of edge
sets satisfying \((|F|,d_F)=(i,j)\) coincide. One graph contains
a \(K_t\) minor. The other contains \(K_t\) minus one edge as a
minor and has no \(K_t\) minor. At \(t=7\) the two 45-prime tests
on a single rank-zero twist of 431 can share 44 primes.

**Construction.** On vertices \(0,\ldots,11\) take the cycle
\(3,4,5,6\) in that order. Join each \(7+i\) to \(3+i\) and
\(3+((i-1)\bmod4)\) for \(0\le i<4\). Join 11 to every vertex
from 3 to 10. Add the edges of the following three stars.

| Centre | Neighbours |
|---|---|
| 0 | 4, 5, 9, 10 |
| 1 | 3, 5, 6, 7 |
| 2 | 3, 4, 6, 8 |

Call this graph \(H\). Add edge \(01\) for \(A\), edge \(02\)
for \(B\). Finally join each graph to \(K_{t-6}\), adding every
edge between the two vertex sets.

**Proof of equality for all subset sizes.** Deleting the exchanged
edge gives the same graph. Contracting it gives isomorphic
**multigraphs**. From the contraction of \(02\) to that of \(01\),
match the merged vertices, send 1 to 2, apply
\((3\,4\,5\,6)(7\,8\,9\,10)\), and fix 11 and the joined clique.
The star lists verify the multiplicities, including both copies
of any doubled edge. For subsets containing the exchanged edge,
remove it and use this isomorphism on the remaining edges, keeping
parallel copies distinct. Restore the other exchanged edge.
Component counts and sizes are preserved. For subsets avoiding
the exchanged edge use the identity. This proves equality of
the full two-variable Tutte data and hence of the chromatic
polynomials. The two bijections need not come from one permutation
of the marks.

**Finite certificate and extension.** For the 12-vertex graphs
the following counts use unordered partitions.

| Test | \(A\) | \(B\) |
|---|---:|---:|
| Connected six-block partitions with 15 adjacent pairs | 198 | 0 |
| Connected six-block partitions with 14 adjacent pairs | 5,288 | 5,243 |
| Independent four-block partitions | 0 | 0 |
| Independent five-block partitions | 160 | 160 |
| Independent six-block partitions with 0 missing pairs | 788 | 786 |
| With 1 missing pair | 819 | 823 |
| With 2 missing pairs | 364 | 362 |

The checker chooses the next block containing the least unused
vertex, trying all subsets of the rest with the required connectivity
or independence. It stops when too few vertices remain and checks
the last block directly. Every qualifying partition has a unique
such order. Testing vertex deletions gives connectivity four in
each case. For a short positive witness in \(A\), the six branch
sets are \(\{0\},\{1\},\{2,3,4\},\{5\},\{6,10\},\{7,8,9,11\}\).
In \(B\) replace the third and fourth sets by \(\{2,3\},\{4,5\}\)
to see 14 adjacent pairs.

Joining a clique of order \(s\) adds \(s\) to connectivity,
chromatic number and maximum complete minor order. For connectivity
a surviving universal vertex connects everything, and deleting the
clique leaves the old deletion problem. For minors at most \(s\)
branch sets meet the clique, and conversely each new vertex may
be added separately. The same extension gives the claimed
near-complete minor.

At \(t=7\), the universal vertex is a singleton in each independent
partition. Both graphs have \(160\cdot6!=115200\) proper
six-colourings. The nonnegative sum is 1547 in both, even though
the distributions of its summands differ. The connected maxima are
21 and 20 respectively. Apply the single-twist theorem with
\(k=13\) to mark all 78 pairs on one rank-zero twist with elementary
two-primary group of dimension 12. All 45-edge markings here are
connected, hence injective. This is an existence application of the
earlier first-pairing theorem. The 37-prime calculation concerns a
different, explicitly supplied curve.

## Reproduction

Run the following command at the repository root with Python 3.12.3
and PARI/GP 2.15.4. The arithmetic check allows a 4 GB PARI stack.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_hadwiger.py

The replay checks the finite partition certificate, contraction
multiplicities, local matrix, Selmer dimension and signed sums.
It makes no general inference from a finite range of graph orders.
