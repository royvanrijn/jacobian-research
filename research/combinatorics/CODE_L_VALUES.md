# Binary codes from central values of twists of one elliptic curve

Fix \(E_0=[1,-1,1,-9,-8]\) of conductor \(431\). For any binary
linear code the labels of its coordinates can be kept in the indices
of a family of quadratic twists. The decoder sees only the length
and indexed readings. It need not know a generator, a basis of
coordinates, the prime factorisations or even the dimension.

For a code of dimension \(b\), a distinguished vertex marks a basis.
Two rounds of pair readings then recover the generator in
\(m+b(m-b)\) calls. The subset constructions below also prescribe
Gram nullities on a Penrose cube or a path through it.

The prime counts depend on the guarantee.

| Required simultaneously | Primes in the union of the twist supports |
|---|---|
| [Every pair, rank zero and elementary Sha at two](#a-marked-graph-on-the-coordinates) | At most \(m+2\) |
| Exhaustive unit tests, allowing vanishing | \(2b+2m\) |
| Adaptive subset queries, including rejected tests | At most \(2b+3m+1\) |
| The whole cube, with disjoint coordinate blocks | Polynomial in \(m+1\) |
| Independent arbitrary first pairings on the whole cube | Exponential in the worst case in the graph model |

These statements concern existence. They give no bound on prime
sizes, conductor, work to find primes or work to evaluate an exact
central value. The arithmetic constructions below use the internal
431 graph and joint pairing theorems. The pair readings follow
from the ordinary comparison at 431 or from rank-zero BSD. The
subset results below state their BSD inputs separately. The polynomial
construction needs independent review of the local cochain argument.

## A marked graph on the coordinates

Choose an information set \(B\) for \(C\leq\mathbb F_2^m\) and put
\(N=[m]\setminus B\), \(b=|B|\). For example take the pivot columns
in label order. Projection onto \(B\) is an isomorphism, so there is
a unique generator \(G\) with rows indexed by \(B\) and
\(G_{B,B}=I_b\). Write \(A=G_{B,N}\). The notation \([I_b\mid A]\)
groups the columns for display only. Each column keeps its label.

On \(\{*\}\cup[m]\) use the adjacency matrix in order \(*,B,N\)
\[
 \Gamma=\begin{pmatrix}
  0&\mathbf1^{\mathsf T}&0\\
  \mathbf1&0&A\\
  0&A^{\mathsf T}&0
 \end{pmatrix}.
\]
The graph on the coordinates alone is the standard bipartite graph
of [Danielsen and Parker, Definition 5](https://arxiv.org/pdf/0710.2243#page=5).
Their Theorem 1 relates an edge operation to a coordinate swap.
Here the distinguished label \(*\) tells the reader which side
provides the identity columns, even for isolated vertices. Without
this information every coordinate subspace would give the same
edgeless graph on \([m]\).

**Theorem (All pairs on at most m+2 primes).**
For \(m\ge1\) there are distinct odd primes \(p_u\) for the vertices
and one further prime \(\ell\), all away from \(431\), fixed before any
queries. Put \(p^*=(-1)^{(p-1)/2}p\). For all distinct \(u,v\) let
\[
 T_{uv}=E_0^{(\ell p_u^*p_v^*)},\qquad s_{uv}=2(1-\Gamma_{uv}).
\]
Simultaneously on every unordered pair,
\[
 \operatorname{rank}T_{uv}(\mathbb Q)=0,\qquad
 \Sha(T_{uv}/\mathbb Q)[2^\infty]\simeq(\mathbb Z/2)^{s_{uv}} .
\]
One may even require all twisting parameters positive. The dimensions
\(s_{uv}\) recover the labelled code in \(m+b(m-b)\) readings
by the two rounds below, with no BSD assumption.

**Proof.** For \(m=0\) the list is empty and no primes are needed.
Otherwise realise \(\Gamma\) by the
[graph theorem at 431](../arithmetic/HECKE_PRIME_DEPTH.md#graphs-from-selmer-ranks).
The [simultaneous pair corollary](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/kernels.tex)
applies directly. For the positive version use instead the
[Selmer graph on all transposition primes](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work),
choosing each successive vertex in \(13\bmod1724\). This progression
is compatible since \((13/431)=-1\), and gives \(p_u^*=p_u\).

Here is the common argument. Before multiplication by \(\ell\),
the marked two-Selmer space on a pair is the kernel of its principal
matrix
\(\left(\begin{smallmatrix}0&\Gamma_{uv}\\\Gamma_{uv}&0\end{smallmatrix}\right)\).
The kernel vanishes on an edge. On a nonedge it is the plane of
the two vertex classes. Separate ramification makes the vertex
classes independent. Hence the exterior squares of the
nonedge planes are distinct coordinate lines in an exterior basis,
even for pairs sharing a vertex.

All twists have the same marked two-torsion of image \(S_3\).
Apply [the simultaneous pairing theorem](../arithmetic/HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings)
to this nonempty list. Use a fresh three-cycle prime \(\ell\)
locally square at two, infinity, \(431\) and all the vertex primes.
It preserves the spaces. For each nonedge prescribe the change
taking its initial pairing bit to one. The independent wedges allow
all prescriptions at once, with relative density \(2^{-h}\) among
admissible primes for these fixed vertices, where
\(h=\binom{m+1}{2}-b-\operatorname{wt}(A)\) counts nonedges.
The zero spaces already have perfect pairing. Thus every first
pairing has zero radical. The image of four-Selmer in two-Selmer
vanishes, so Kummer gives rank zero and no element of order four in Sha.
There is no rational two-torsion, hence the whole two-primary
group is the displayed kernel. The union of twist supports consists of the
\(m+1\) vertex primes and \(\ell\) for \(m\ge1\).

**Corollary (Two rounds of binary readings).**
For the pair twists, using the full real period and all finite factors,
\[
 a_{uv}=v_2\left(\frac{L(T_{uv},1)\,\#T_{uv}(\mathbb Q)_{\rm tors}^{\,2}}
                        {\Omega_{T_{uv}}\prod_p c_p(T_{uv})}\right)
          =s_{uv}\in\{0,2\}.
\]
A **zero valuation** signals an edge. Every central value is nonzero.
The same decoder works unconditionally with two-Selmer dimensions
or the dimensions of the two-primary groups.

**Proof.** At rank zero Kummer identifies the full two-power
Selmer group with the two-primary Sha, of length \(s_{uv}\).
The [ordinary comparison at 431, (6)](../arithmetic/HECKE_431_ORDINARY.md)
applies to \(D=\ell p_u^*p_v^*\). Indeed the three primes are
distinct, odd and away from \(431\), the two signed primes are
one modulo four and \(\ell\equiv1\bmod8\) by local squareness.
Thus \(D\) is an odd fundamental discriminant prime to \(431\).
The comparison allows a three-cycle factor. It equates the valuation
with this finite length and gives trivial rational torsion. This
also rules out vanishing. This route uses the internal ordinary
comparison with its own proof and review limits.

Alternatively assume [rank-zero BSD](#the-reading-and-the-code)
on the pair twists. The regulator is one and the two-primary
order is \(2^{s_{uv}}\), giving the same conclusion. The finite
Selmer group also meets the low-corank hypothesis below.

Given \(m\) and the indexed readings alone, ask
first for all \(m\) pairs through \(*\). Then
\[
 B=\{i:a_{*i}=0\},\qquad b=|B|.
\]
Ask next for all \(b(m-b)\) pairs in \(B\times N\). For \(i\in B\)
output the row
\[
                  e_i+\sum_{j\in N:\ a_{ij}=0} e_j .
\]
These are exactly the rows of \(G\) in the original coordinates.
The rule preserves zero columns and repetitions. For \(b=0\) or
\(b=m\) the first round suffices, and for \(m=0\) it is empty.
There is no dimension query. The recovered code determines every
Gram nullity below by linear algebra. The twists here are indexed
by pairs and supply no disjoint-block realisation of those subset
nullities.

**Sharpness for this encoding.** Fix the first independent columns
as the encoder's rule. A deterministic decoder must work in every
dimension and sees only pair valuations. At the coordinate subspace
on \([b]\), changing membership of any one label gives another
coordinate subspace differing in just that marker answer. Also,
for each \(i\le b<j\), replacing \(e_i\) by \(e_i+e_j\) keeps the
same pivots and changes just answer \(ij\). Omitting any of these
pairs leaves an identical transcript on two different codes.
Thus the worst case at each dimension requires \(m+b(m-b)\)
queries, even adaptively. A fixed nonadaptive list needs every
pair, by varying \(b\). This gives no lower bound for other encodings
or for the number of primes.

### Six exact values on five primes

**Proposition (A labelled three-coordinate example).**
Take \((p_*,p_1,p_2,p_3)=(47,113,31,43)\) and \(\ell=97\).
The following are exact readings without a general BSD assumption.
Write \(B(T)\) for the rational quotient inside the valuation.

| Pair | Signed twist | \(B(T)\) | \(v_2(B(T))\) |
|---|---:|---:|---:|
| \(*1\) | \(-515167\) | 1 | 0 |
| \(*2\) | \(141329\) | 196 | 2 |
| \(*3\) | \(196037\) | 81 | 0 |
| \(12\) | \(-339791\) | 49 | 0 |
| \(13\) | \(-471323\) | 324 | 2 |
| \(23\) | \(129301\) | 900 | 2 |

All six twists have rank zero and elementary two-primary Sha
of dimension given by the last column. The first three answers
give \(B=\{1,3\}\). Pairs \(12,23\) give column 2 equal to
\((1,0)^{\mathsf T}\), so the rows are
\(110,001\). Pair \(13\) is unused.

**Certificate.** The [replay](replay/check_code_pairs.py) checks
the four transposition primes, admissibility of \(97\), and the
[descent criterion](#eight-explicit-twists) on every pair. The
first three entries of PARI's ellrank are \(0,0,s_{uv}\) throughout.
Independently it computes the rational modular symbol sums of
[the calibrated formula (5)](../arithmetic/HECKE_RADO_VALUES.md#exact-examples-without-the-general-bsd-assumption).
That formula uses a fundamental discriminant prime to \(431\).
Each signed product here is squarefree and one modulo four, so
the same character sum and period scaling apply with the extra
prime. In each sign the \(T_2=-1,T_3=3\) eigenspace at level
\(431\) is one-dimensional. Divide the sum by the nonzero sum
on the same line at \(1\) for positive twists and \(-3\) for
negative twists. Both reference ratios \(L/\Omega\) are one by
the small-conductor calibration there. The checked torsion order
is one and the Tamagawa product is four on each new twist. Thus
one divides the symbol ratio by four to obtain the table.

## The reading and the code

Let \(V\) have a basis of the labelled code \(C\leq\mathbb F_2^m\) as
its \(b\) rows. For \(J\subseteq[m]\) put
\[
 M_J=V_J V_J^{\mathsf T},\quad K_J=\ker M_J,\quad
 d_J=\dim K_J=b-\operatorname{rank} M_J .
\]
The word map identifies \(K_J\) with
\(B_J=\{c\in C:c|_J\text{ extended by zero belongs to }C^\perp\}\).
All ranks here are binary.

**Theorem (Central values with labelled coordinates).**
Assume [OpenAI, 25 December 2026, Theorem 1.1 and (1.1)](../arithmetic/sources/openai-strong-elliptic-bsd-2026-12-25.pdf#page=1).
For every \(C\) there are pairwise coprime squarefree blocks
\(D_0,D_1,\ldots,D_m\), with nontrivial coordinate blocks, such that
for every \(J\), writing \(T_J=E_0^{(D_0\prod_{e\in J}D_e)}\),
\[
 \operatorname{rank}T_J(\mathbb Q)=0,\qquad
 \Sha(T_J/\mathbb Q)[2^\infty]\simeq K_J\oplus K_J,\qquad
 \boxed{a_J=v_2\left(
 \frac{L(T_J,1)\,\#T_J(\mathbb Q)_{\rm tors}^{\,2}}
      {\Omega_{T_J}\prod_p c_p(T_J)}\right)=2d_J.}
\]
The blocks may be positive and use polynomially many primes in
total. Alternatively, with signed blocks and at most \(2b+3m+1\)
primes, all three conclusions hold on the path of the deterministic
decoder below. In either version at most \(1+m+b(m-b)\) calls recover
\(C\), and hence all the numbers \(2d_J\). The second version makes
no assertion about the central values off that path.

**Proof of the translation.** Even without the prime improvements,
the [enlarged cube and reconstruction](CYCLE_COVERS.md#one-prime-for-all-the-rank-zero-specialisations)
give the arithmetic conclusions for every \(J\). The graph uses only
\(V\), and signing an odd product to be one modulo four is multiplicative.
The two constructions below give the indicated costs.

Use the uncompleted \(L\)-function with every finite Euler factor,
the integral of the absolute minimal Néron differential over **all**
real components of each twist, and \(c_p=[T_J(\mathbb Q_p):T_J^0(\mathbb Q_p)]\).
Rank zero makes the regulator the empty determinant, one. The
cited formula gives nonvanishing and identifies the rational number
inside the valuation with \(\#\Sha(T_J/\mathbb Q)\). Its odd part
disappears. Elementarity is what makes the valuation the dimension
of the two-torsion. An order-four factor would contribute two.

There is an earlier sufficient input. Rank zero and the finite
two-primary group imply \(\operatorname{Sel}_{2^\infty}\) is finite
by Kummer. Thus \(s_2=0\) in
[OpenAI, 7 October 2026, Theorem 1.1, p. 3](../arithmetic/sources/openai-exact-bsd-low-selmer-corank-2026-10-07.pdf#page=3).
In fact just the converse and the two-primary equality stated there
as Theorems 2.1 and 2.2, p. 7, suffice. The relevant hypothesis is
full two-power corank zero even when the first Selmer dimension is
large. These external proof chains have not been independently checked here.

Read \(b=a_\varnothing/2\). Starting with no columns, scan in label
order, retaining a column exactly when the candidate set \(J\) gives
\(a_J=2(b-|J|)\). Stop upon reaching \(b\) columns. This is independence,
since \(V_J^{\mathsf T}\) is onto for independent columns and
\(\operatorname{rank}M_J\leq\operatorname{rank}V_J\) always. Write
the resulting basis as \(B=(f_1,\ldots,f_b)\). With these columns
normalised to the identity, entry \(i\) of each other column \(e\)
is one exactly when \(a_{B-\{f_i\}+\{e\}}=0\). This proves the bound.
For \(b=0\) the first answer suffices, including \(m=0\).
For \(b=m\) there are no exchanges. Labels, including those of
zero and repeated columns, are retained.

For example, take columns \(10,10,01,00\) in order. The empty
reading is 4. The tests on \(1,12,13\) give \(2,4,0\).
The exchanges for column 2 give \(0,4\), and for column 4 give
\(2,2\). Thus the decoder recovers rows \(1100,0010\).
These are forced valuations in the existence theorem.

For a cycle code, in the [binary cycle matroid convention](CYCLE_COVERS.md#the-signed-evaluation),
\[
 P_G(t)=\sum_J(-1)^{|J|}t^{a_J/2},\qquad
 N_5(G)=2^{-m}(-4)^bP_G(-4).
\]
Here the displayed readings use the whole cube. With the shorter
construction recompute \(d_J\) from the recovered matrix instead.
For cubic graphs six ordered codewords of weight four down every
column count [Berge–Fulkerson covers](BERGE_FULKERSON.md#the-same-selmer-data-count-three-covers)
by complementing the rows. Weight two counts six-cycle double covers.
For the cut code, obtained also by dualising the cycle code, two
words with union of supports all edges are exactly the bit cuts of
a [proper four-colouring](SELMER_CUTS.md#realising-the-required-support-spaces).
Each pair gives \(4^c\) named colourings for \(c\) connected components.
The tests decide properties of the supplied code. They imply no new
universal existence result for covers or colourings.

## Recovery with no pairing adjustment

**Proposition (Detecting bases by units).**
Assume the December theorem. On the original graph cube with
\(2b+2m\) primes and **no** auxiliary prime, the minimum-cardinality
subsets whose normalised values are 2-adic units are precisely the
column bases. Allow zero central values and count them as nonunits.
This gives a second recovery procedure even if some ranks are positive.

**Proof.** For any of these twists a unit forces analytic and
algebraic rank zero and odd Sha order. Conversely if two-Selmer
vanishes, Kummer gives rank zero and no two-torsion in Sha, hence
a unit. Since the common module has no rational invariants, the
forward implication also gives zero two-Selmer. Thus the unit test
is exactly \(\operatorname{rank}M_J=b\). It requires at least \(b\)
columns, and at size \(b\) is the determinant test for a basis.
Take any minimum set and use the exchanges above. The search for
a first basis here may be exponential.

If one allows \(b\) additional labelled coordinates, append an
identity matrix to \(V\). Then \(bm\) **nonadaptive** unit tests
suffice with \(4b+2m\) graph primes. Replace the \(i\)-th identity
column by original column \(e\) to read entry \(i,e\) directly.
Here the auxiliary labels disclose \(b\), and the code is the row
space on the original labels. Neither unit test gives simultaneous
rank zero on the negative answers.

## How to change the pairings

Use the [graph of transvection primes](../arithmetic/HECKE_PRIME_DEPTH.md#graphs-from-selmer-ranks)
and the [whole Selmer kernel](../arithmetic/HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero)
at \(431\). The two parts of the graph have off-diagonal block
\[
 D=\begin{pmatrix}0&V\\ V^{\mathsf T}&I_m\end{pmatrix}.
\]
Keep the first \(b\) vertices on each side and the two vertices
of every selected coordinate. In each part the kernel is the image
of \(z\in K_J\) under \(u_J(z)=(z,{\bf1}_J V^{\mathsf T}z)\), with
the indicator acting diagonally. Vertex classes are independent by
inertia and all twists have the same marked two-torsion of image
\(S_3\). Write \(t_e={\bf1}_{e\in J}\).

We will add **any affine family of alternating forms**
\[
                   A_0+\sum_e t_e A_e                         \tag{1}
\]
on the common vertex space, restricted to each actual Selmer space.
This costs one common three-cycle prime and one three-cycle prime per
coordinate. Indeed, apply the
[joint first pairing theorem](../arithmetic/HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings)
to the finite list, prescribing the restriction of \(A_0\) to its
sum of exterior squares. For coordinate \(e\) apply it to the
current list, prescribe \(A_e\), and multiply only the twists
containing \(e\) by this new prime. Each step preserves the marked
spaces and avoids earlier factors. One can perform the common step
last. Each prescribed restriction has positive relative density at
its step. A perfect first pairing kills the image of four-Selmer.
Kummer and absence of rational two-torsion then give exactly the
rank and primary group asserted above. This step uses no BSD input.

## A linear cost for the decoder

**Theorem (One extra prime per coordinate and one common prime).**
On the original \(2b+2m\) graph vertices, (1) can make every
first pairing queried by the decoder perfect simultaneously,
whatever the initial alternating forms. All blocks are fixed before
decoding.

**Proof.** The encoder knows \(C\). Compute the intended path by
binary linear algebra and use its systematic generator in the graph.
For the empty set and each successive accepted prefix
\(F_k=\{f_1,\ldots,f_k\}\), choose arbitrary shifts making the
pairings perfect. Each form on a subspace extends to the ambient
space by extending a basis. Successive differences give \(A_{f_k}\)
and the initial shift gives \(A_0\).

Each remaining column occurs alone outside the basis in all its
queries. We may therefore choose its shift \(A_e\) separately.
Absorb the already fixed shifts into the initial forms. Write
\(w\) for the column and \(P_i\) for the plane of the two base
coordinates at position \(i\). Define \(R=0\) for even weight \(w\).
For odd weight take the plane with one copy on each side of the
vector with base \(w\), basis-block entries \(w\), entry one at
\(e\), and all other entries zero.

If the greedy scan rejected \(e\) after \(k\) acceptances,
\(\operatorname{supp}w\subseteq[k]\). Its test space and the
nontrivial exchange spaces respectively are
\[
             R\oplus\bigoplus_{i>k}P_i,\qquad
             R\oplus P_i\quad(w_i=0).                         \tag{2}
\]
For \(w_i=1\) the exchange has zero kernel. Indeed on a selected
basis support containing \(w\) the matrix is \(I+ww^{\mathsf T}\),
with kernel spanned by \(w\) precisely in the odd case. Outside
that support the coordinates are free. The embedding \(u_J\)
gives the *same* plane \(R\) throughout (2). The indicated \(P_i\)
and \(R\) are in direct sum. There is no greedy constraint for an
unscanned column.

Choose the shift on \(R\) so the greedy restriction there is
perfect if present. For each exchange choose the mixed block with
\(P_i\) and its internal bit independently. If the resulting
restriction on \(R\) is perfect, set the resulting mixed block
to zero and make \(P_i\) perfect. If the restriction on a
two-dimensional \(R\) is zero, an invertible mixed block suffices.
This settles every exchange. A one-plane tail in the greedy test
just repeats the very same exchange.

For a tail of at least two planes, split off the now perfect \(R\)
in the greedy form by the Schur complement. Its diagonal plane
bits are fixed but all cross-plane entries are still free.
Any such bits admit a perfect completion. Pair up the planes
with zero bit using identity cross blocks and leave unit planes
alone. If one zero plane is left and a unit plane exists, pair
these by an identity block as well. If all bits vanish and the
number is odd, reserve three planes first and match their six
basis vectors in three pairs, one between each two planes.
Undo the Schur correction on the free entries. This completes
(2) without changing an exchange. Induction on the decoder's
calls now shows it takes exactly the planned path.

## A polynomial cost for all subsets

**Theorem (Perfect pairings on the full cube).**
There is an absolute polynomial bound in \(m+1\) on the total
number of distinct primes in disjoint positive blocks realising
the rank-zero elementary groups for **all** \(J\). The construction
is nonuniform. It does not prescribe arbitrary independent pairings.

It suffices to make the right half isotropic and to pair it perfectly
with the left half. In a block matrix
\(\left(\begin{smallmatrix} *&H\\H^{\mathsf T}&0\end{smallmatrix}\right)\)
invertibility of \(H\) suffices. We first describe how to put
functions of \(J\) on the left. The delicate point is that adding
vertices changes the initial arithmetic pairings. We show exactly
which terms must be anticipated before choosing any graph primes.

### Computing coordinates inside a kernel

Use directed acyclic graphs over \(\mathbb F_2\) with one input
one and path sums of products of edge labels \(1,t_e\). Sums and
products are realised by parallel and serial composition with fresh
copies. A linear combination of labels can be expanded into parallel
paths. Size counts edges and vertices.

We need a projection \(\Pi_J:\mathbb F_2^b\to K_J\) fixing \(K_J\)
and a coordinate set \(I_J\) restricting isomorphically on \(K_J\).
All entries of the projection and indicators of the set have
polynomial size in this model. Here are details to avoid assuming
a general conversion from Boolean circuits.

* Determinants of \(n\)-row square matrices \(A\) of linear entries
  have polynomial size. Compute the coefficient of \(s^n\) in
  \(\det(I+sA)\). Splitting off the first row and column of \(A\)
  with corner \(a\), row \(r\), column \(c\), remainder \(B\), the
  factor multiplying \(\det(I+sB)\) is
  \(1+sa+s^2r\sum_{j=0}^n s^jB^jc\) modulo \(s^{n+1}\) by the
  Schur complement. Multiply these factors for successive trailing
  matrices. Matrix powers are layered path sums. Keeping a degree
  counter \(0,\ldots,n\) on the vertices extracts the coefficient.
* For a rectangular matrix \(A\), test rank at least \(r>0\) by
  the OR of tests \(\det(SAT)=1\) using constant binary compressions
  to \(r\) rows and columns. For fixed rank at least \(r\), a random
  \(T\) gives \(r\) independent images with probability at least
  \(\prod_{j=1}^r(1-2^{-j})\geq1/4\) by successive exposure and
  the union bound after the first factor. Conditional on this, an
  independent random \(S\) succeeds with at least the same probability.
  Lower rank never succeeds. For each test fix \(16(m+1)\) trials
  working on all \(2^m\) inputs, possible since
  \(2^m(15/16)^{16(m+1)}<1\). OR is one plus the product of the
  complemented bits. Rank zero and impossible thresholds use constants.
* Scan the rows of \([M_J;I_b]\) in order, selecting each rank
  increase using the ranks of **all preceding rows**, without
  feeding previous decisions back into the tests.
  Put in row \(k\) of \(A_J\) the row at which the rank first
  reaches \(k\), using the differences of successive threshold bits.
  Let \(D_J^*\) be diagonal with a one for rows selected from the
  identity. Their original indices form \(I_J\). Then
  \[
                 \Pi_J=A_J^{-1}D_J^* A_J .
  \]
  The first selected rows span the row space of \(M_J\), proving
  both assertions. Use cofactors for the inverse since the determinant
  is one. Substituting the entry programs for edges in the determinant
  construction costs only a polynomial factor. There are a fixed
  number of such substitution stages.

In the bipartite graph add pairs \(p,q\), left and right respectively.
Join \(q\) to \(p\) and to an arbitrary sum of earlier left coordinates
(one edge for each coefficient one). Put both vertices in the base
or both in block \(e\). Reverse elimination at the \(p\)'s forces
all \(q\)'s to zero. Forward elimination at the \(q\)'s sets \(p\)
to the prescribed sum, optionally multiplied by \(t_e\), using
zero for absent coordinates. Thus any path sum times any left base
coordinate can be stored in a left vertex, using polynomial overhead
by computing one contribution per edge and adding at its head.
No old kernel equation changes. Write the new halves as
\[
             x=(x^o,x^p)=(u_J(z),x^p_J(z)),\qquad
             y=u_J(w),\qquad z,w\in K_J .
\]
The right coordinates at added \(q\)'s are suppressed. These
constructions also work with no added pairs. For \(b=0\) the
original graph already has zero kernels everywhere.

### Keeping the local twists separate

Choose graph primes for this entire graph, provisionally allowing
any list of added pairs of the preceding type. Include one further
isolated vertex for a reference curve if \(b+m\) is odd. Call the
original vertices *old*. For each graph prime \(v\), including the
optional isolated one, choose a distinct good three-cycle prime
\(r_v\) so that
\[
 h_v=v r_v\equiv1\bmod8,\qquad
 h_v\text{ is a square at all other graph primes}.
\]
Indeed prescribe \(r_v\) modulo eight and each other graph prime
by the Chinese remainder theorem, and make it a nonzero square
modulo \(431\). The unique quadratic subfield of the two-division
field is \(\mathbb Q(\sqrt{-431})\) by the discriminant \(-431\) of \(E_0\).
The chosen cyclotomic condition fixes it by quadratic reciprocity,
so is compatible with a three-cycle. The intersection is exactly
that quadratic field since the abelianisation of \(S_3\) has order
two. [Chebotarev](../arithmetic/sources/milne-ant308.pdf#page=149)
gives infinitely many choices in this finite Galois compositum. Each \(h_v\) is a
nonsquare unit at \(431\) since Frobenius at \(v\) acts as a transposition
on \(E_0[2]\).

Use products of the \(h_v\) for the selected vertices. Each block
has even size in vertices, hence the products are locally square
at \(431,2,\infty\). At a graph prime the local twist is trivial
or that by \(h_v\) according only to that vertex's presence.
The [local graph calculation](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/kernels.tex)
still applies. At an active graph prime either ramified twist
gives the same isotropic line transverse to the unramified one.
At an inactive prime use the unramified line. At each \(r_v\) local
\(H^1\) of the common module \(W=E_0[2]\) is zero by the three-cycle
action and local duality. Elsewhere the old conditions persist.
The reference curve uses all old right vertices and the isolated
vertex if needed, hence also an even set. Its Selmer space contains
the entire old right coordinate space \(Y\).

We use the following localisation facts about the vertex classes.
At its own graph prime a vertex has the split ramified class.
At every other graph prime its unramified bit is adjacency, by
the [symmetric matrix construction](../arithmetic/HECKE_PRIME_DEPTH.md#how-to-choose-the-next-prime).
Consequently every class of \(Y\) is locally zero in cohomology
at all added vertices, and every added left class is locally zero
at the old vertices. Moreover when a graph prime changes between
the reference and \(J\), the actual right classes \(y\) vanish
locally there. At an omitted right vertex their coordinate is zero.
At an active left vertex the unramified bit is zero by its kernel
equation. The isolated vertex has no neighbours.

### What the initial forms can contribute

In the coordinates above the restriction of the initial first
pairing to the right half is the restriction of an **affine
alternating** family on \(Y\). Its mixed entry, right argument
first, is of the form
\[
    L_J(y,x)+\sum_{i,j,k}\lambda_{ijk}(t)\,y_i y_j x^o_k,        \tag{3}
\]
where \(L_J\) is affine in \(t\) and bilinear on all displayed
right and left coordinates, and each \(\lambda_{ijk}\) is affine
in \(t\). Crucially the quadratic terms involve **only old coordinates**.
The coefficients may depend on all the primes.

Here is a cochain proof. Use additive binary notation for \(\mu_2\),
the Weil pairing in cups, and the binary local invariant on
two-torsion. By [Morgan–Smith, Definition 3.2, Proposition 3.3 and
Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=11), for the
sequence \(W\to E^{(\chi)}[4]\to W\) with Kummer conditions the
local summand for cocycles \(a,b'\) is
\[
 \operatorname{inv}_v\big((F-F_{v,\chi})\cup b'-\epsilon_\chi\big),
 \qquad d\epsilon_\chi=d_\chi F\cup b'.                        \tag{4}
\]
Here \(F\) is a cochain lifting \(a\), \(F_{v,\chi}\) a local
Kummer cocycle lifting exactly the same representative, and
differences or differentials in the kernel are identified with
\(W\). Lifts exist locally by lifting a Kummer point and adjusting
a coboundary. Identify the underlying four-torsion groups by
twisting. With \(\chi\) the binary character relative to a fixed
curve, \(d_\chi F=d_0 F+\chi\cup a\), since negation changes a
lift by its double. Thus one may take
\[
         \epsilon_\chi=\epsilon_0+\chi\cup\gamma,\qquad
                     d\gamma=a\cup b'.                         \tag{5}
\]
The cup is globally exact for pairs occurring together by local
Kummer isotropy and Brauer reciprocity (injectivity of localisation).
The character is affine in the bits \(t_e\) as a cochain.

For the right restriction take the reference curve as origin.
Choose cocycles linearly on \(Y\), and \(\gamma\) bilinearly there
with diagonal \(\gamma_{aa}(g)=Q(a(g))\), where \(Q\) is one on
the nonzero elements of \(W\) and zero at zero. It is invariant
and polarises to the Weil pairing. The cocycle law verifies the
diagonal primitive. Choose primitives on ordered basis pairs in
one direction and use the polarisation of the diagonal to define
the reverse direction. They can be taken unramified outside the
finite set of graph and correction primes, \(2,431,\infty\).
Remove any extraneous inertia character at an odd prime \(p\)
by adding the character of \(\sqrt p\) before defining the reverse
direction, as in the [joint pairing proof](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex).

At places where the relative character is trivial the difference
of (4) vanishes. At a changing place the two classes vanish locally.
Write \(a=dP\) there with \(P\) chosen linearly on the subspace
of locally trivial classes. For both curves lift by the coboundary
of the same half of \(P\). Subtracting (4) gives
\[
              \operatorname{inv}_v\big(\chi_v\cup
                              (\gamma+P\cup b')\big).          \tag{6}
\]
The inner cochain is closed and bilinear. It vanishes on the
diagonal since \(Q(gP-P)=e(P,gP-P)\). Thus for each local
character this is alternating on that fixed subspace. Extend
from a basis of the subspace to \(Y\), linearly in the character.
If the character is zero this extension gives zero even outside
the subspace. Outside the finite set use unramified local lifts.
Their difference and the correction in (5) are unramified, so
the difference of the local summands is zero by cohomological
dimension one of the residue field. Adding the fixed reference
pairing proves the right assertion. This argument derives (6)
also for changing transvection primes with locally trivial classes.
The three-cycle hypothesis of [Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
alone would not cover these places.

For the mixed term set \(a=y,\ b'=x\), using linear cocycle
representatives. Take the untwisted curve as origin. Choose
four-torsion cochain lifts \(F_i\) of a basis of \(Y\) and use
\(F(y)=\sum_i y_i F_i\) with bits lifted to integers. Then
\(d_0 F(y)\) is binary linear. We may choose \(\epsilon_0\)
bilinearly with values in \(\mu_2\). Indeed the degree-three
obstruction for each basis pair vanishes at the real place:
complex conjugation is a transvection on \(W\), so
\(H^1(\mathbb R,W)=0\) by the kernel and image of \(1+\mathrm{conj}\).
Apply [Milne, Arithmetic Duality Theorems, I.4.10(c)](../arithmetic/sources/milne-arithmetic-duality-2006.pdf#page=65)
to \(\mu_2\) over \(\mathbb Q\) with all places allowed. For
\(\gamma\) choose a linear primitive on the span of the tensors
\(y\otimes x\) that occur together. The cup cochains are exact
on that span. Extend the cochain assignment linearly to the full
tensor space without requiring the primitive equation off the span.
Thus (5) contributes only affine bilinear terms.

One can apply the invariant to these separate terms
by extending it from binary two-cocycles to a linear functional
on two-cochains at each relevant place. Only the sum in (4) must
be closed. Finitely many places suffice, since we have finitely
many continuous cochains, and away from their ramification and
bad places unramified lifts give zero local invariant.

* Wherever all of \(Y\) satisfies the local condition, lift its
  basis locally and take the same integer sum as for \(F\).
  The difference is linear over \(\mathbb F_2\). This works at
  the added vertices and correction primes, where \(Y\) is locally
  zero, at \(2,431,\infty\) by the reference construction, and
  at other good places off the graph. The local choice at a
  varying prime has only two cases, distinguished by one bit.
* At an old graph prime and for each of its two possible local
  twists, take a basis \(u_l\) of the subspace of \(Y\) satisfying
  that local condition. For \(y=\sum_l s_l u_l\) take the integer
  sum of local lifts for these basis elements. The global lift
  differs from \(\sum_l s_l F(u_l)\) by the binary cocycle
  \[
             \sum_{l<h}s_ls_h\sum_i (u_l)_i(u_h)_i\,a_i,
  \]
  where \(a_i=2F_i\) under the identification with \(W\).
  Indeed parity of bits modulo four equals their integer sum
  minus twice the sum of their pairwise products. The rest of
  the lift difference is linear. Extend the \(s_l\) as linear
  coordinates on \(Y\). After cupping the quadratic correction
  with \(x\), its invariant against every added left coordinate
  vanishes, since that coordinate is locally a coboundary and
  the correction is a cocycle. This vanishing concerns actual
  two-cocycles and is independent of the extension of the invariant.

Selecting between the two local expressions by the presence bit
gives (3). In particular one cannot simply assume linearity of
integer lifts of binary sums.

### Choosing the graph before the primes

First include left coordinates for
\({\bf1}_{i\in I_J}z_i\). Their pairing with the right base
coordinates gives the desired perfect mixed form
\(\sum_{i\in I_J} z_i w_i\). Next write
\(U_J=u_J\Pi_J\), a matrix of path sums with only old indices.
Include on the left, for **every** old \(i,j,k\) and \(1\le l\le b\),
a coordinate
\[
                     (U_J)_{il}(U_J)_{jl}\,u_J(z)_k .           \tag{7}
\]
There are polynomially many requests and each has polynomial
size by the path construction. No arithmetic coefficient is
needed at this stage.

Now choose the primes and apply (3). After subtracting \(L_J\)
the residual expression is linear in \(w\in K_J\) for each fixed
\(z\), since the actual pairing and \(L_J\) are bilinear on the
two embedded halves. Expand \(w=\sum_l w_l\Pi_J e_l\) **before**
evaluating this linear functional. The result is the sum of (7)
times \(w_l\lambda_{ijk}(t)\). Hence it too can be cancelled by
an affine mixed block. This uses linearity of the entire residual
on the kernel, never linearity of an individual quadratic monomial.

Use (1) with zero left diagonal block, cancelling the right
restriction and replacing the mixed block by the desired form.
The transpose supplies the other block, so the shift is alternating.
All pairings are perfect. Each graph vertex costs two primes
including its correction, and (1) costs \(m+1\) further primes.
The reference-only vertex need not enter any output block.
This proves the polynomial bound.

### Why independent prescriptions cost more

Take the dimension-one code with every column one, \(m\geq1\).
Every even subset gives a plane. Independent first pairings on
those planes alone need \(2^{m-1}\) freely prescribable bits.
For a common admissible prime and \(n\) graph vertices the joint
theorem gives at most \(\binom n2\) bits. Even allowing (1) gives
at most \((m+1)\binom n2\) bits. This is an exponential lower
bound on \(n\) for independence in these models. Perfection only
asks for one successful tuple. The polynomial construction
does not give the product density of the independent construction.

## Eight explicit twists

**Proposition (A common prime for the triangle).**
Take the [triangle prime pairs](CYCLE_COVERS.md#explicit-checks)
and multiply the base by \(417649\). In the notation above the
four signed blocks are
\[
  -73\cdot239\cdot417649,\quad -419\cdot1061,\quad
  1097\cdot2017,\quad 2389\cdot18233 .
\]
All eight twists have rank zero and elementary two-primary group.
In increasing subset-mask order, with the first coordinate in the
low bit, the dimensions are
\[
                     2,\ 0,\ 0,\ 2,\ 0,\ 2,\ 2,\ 0 .
\]
Under either stated BSD input these are the eight readings \(a_J\).
The empty value gives dimension one and each singleton is a basis,
so the recovered code is \(\{000,111\}\). The Penrose polynomial is
\(4t-4\), giving ten ordered five-covers.

**Certificate.** The checker below verifies primality and the square
conditions at two, \(431\) and the eight old primes, and irreducibility
of the two-division cubic modulo the new prime. For each signed
product it checks conductor \(431D^2\), absence of rational two-torsion
and the first three outputs of
[PARI ellrank](../arithmetic/sources/pari-ellrank-rank-bounds.html).
The first two are both zero. Write \(G=\Sha[2^\infty]\). The third
is \(s=\dim G[2]/2G[4]\), given by the list above. The upper bound
is the two-Selmer dimension minus rational two-torsion dimension
minus \(s\). Thus by Kummer \(\dim G[2]=s\), so \(2G[4]=0\).
Any element of order at least four would supply one of order four.
As a negative control the third output at mask 3 drops from two
to zero on replacing the common prime by \(29761\). Only the
successful prime is needed for the eight assertions.

## Finite controls

Run `python3 research/combinatorics/replay/check_code_pairs.py`
from the root for the marked graph. The internal run with CPython
3.12.3 tested all 3,290 codes of lengths zero through six, starting
from a changed spanning list, computing pair kernels and recovering
the labelled rows in 45,118 calls in total. It checked the single
answer changes in the lower bound. PARI/GP 2.15.4 with a 768M stack,
seed 1 and default descent effort verified the six twists above.

For a bounded search append `--rows 110,001 --limit 1000000`.
Rows are binary strings in coordinate order. The
[graph search](../arithmetic/hecke-slice-profiles/replay/check_selmer_line.py)
uses the original vertex tests. This run returned a second example,
\((73,79,239,727)\) with common prime \(3593\), checked by descent
on every pair. The limit applies separately to the vertex and
common prime searches. Exhaustion gives no impossibility result.

From the repository root run
`python3 research/combinatorics/replay/check_code_l_values.py`.
With CPython 3.12.3, the internal run enumerated all 3,290 reduced
row echelon codes in lengths zero through six. It checked the
minimum unit sets against independent column tests, reconstruction
in 42,033 queries including repeats, the actual induced half-kernels
on the paths, and projection and coordinate pairing on every
subset. It also checked all 508 possible plane diagonal patterns
for two through eight planes, including the three-zero exception
to pairing the zero planes two at a time. The triangle calculation uses PARI/GP
2.15.4, a 768M stack, seed 1 and default effort zero, with the
fixed inputs above. Neither test checks the general cochain proof,
evaluates central values directly or establishes the general bounds.

## Comparison and review boundary

[Chinburg and Zhang, Theorem 1.3](https://arxiv.org/pdf/1204.3115#page=2)
realise every binary **self-dual** code of length at least four up
to equivalence by local Hilbert symbols over the rationals. Their
arithmetic realisation uses restriction of cohomology classes.
Here the code can be arbitrary, and the measurements are indexed
scalars retaining the coordinate labels.

[Morgan, Theorem 5.8](https://arxiv.org/pdf/2309.02374#page=17)
prescribes an admissible pairing on one Selmer group under a
condition on the classes inflated from the two-division group.
[Tong, Theorem 1.1](https://hexagonmath.org/pdf/2612.04853v1)
classifies relations in a family with a rational point of order
two and quadratic two-division field. Here the image is \(S_3\)
and the kernel varies with the subset. The simultaneous prime
input is the project's [Volume IV, Theorem G](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex).
The valuation translation is a direct consequence of rank-zero
BSD. These comparisons do not settle priority.

Independent review should reconstruct the local lift comparison,
especially (6), the parity correction in (3) and its vanishing
against the new coordinates. It should also check that the list
(7) is fixed before the graph is realised. The pair encoding, the linear
subset decoder and the original exponential construction are
independent of that calculation. Whether linear cost suffices on
the full cube with disjoint blocks remains a separate question.
