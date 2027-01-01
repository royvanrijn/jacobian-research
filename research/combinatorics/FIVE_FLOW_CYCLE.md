# Five-flows across a cut and the limit of one cycle

The [quadratic moment obstruction](FIVE_FLOW_MOMENTS.md) has a
linear counterpart. Cut out the ends of one edge and reconnect
the four loose ends in the two crossed ways. Failure of a five-flow
is **equivalent** to a specified linear equation holding on every
full-support word in both reconnections.

For an entire cycle we prove a sharp cutoff for a different test.
The usual zero-sum partition identities and nonnegativity force
extension through cycles of length at most eleven, with an explicit
count. For every length from twelve on, there is an integer table
satisfying those same identities and positive on **every** pattern
that blocks extension, zero elsewhere. Whether an actual exterior
graph can supply such an obstruction remains open.

[Hušek et al., Theorem 4, Lemma 5 and Table 1](https://bgw.labri.fr/2016/bgw2016-booklet.pdf#page=168)
describe Kochol’s partition method, give the girth bound twelve
for a minimum counterexample, and report a failure of rank equality
at length twelve for several replacements. The sharpness question
here allows all nonnegative tables in the partition span, and all
replacements with a specified support. We give the arguments from
scratch, including the two finite certificates.

## Exterior counts

Work over \(k=\mathbb F_5\). For a piece with \(d\) terminals, let
\(f(s)\) count flows on its internal edges with no zero and with
prescribed contributions \(s_i\) at the terminals, conserving at
every internal vertex. Take all signs towards the piece being
filled. We may prescribe a net contribution at a vertex instead of a
single edge there, and in that setting zero contributions are allowed.
Write \(\Omega_d\) for the words with all \(s_i\ne0\) and
\(\sum_i s_i=0\). For a set partition \(\pi\) of the positions put
\[
  \chi_\pi(s)=\prod_{B\in\pi} {\bf1}\left\{\sum_{i\in B}s_i=0\right\}.
\]
Write \(\mathcal U_d\) for their real span on \(\Omega_d\).
Empty pieces and empty sums have their usual conventions.

**Lemma 1 (partition span).** The exterior count on \(\Omega_d\)
is a nonnegative function in \(\mathcal U_d\) with an integer
partition expansion. The same holds after fixing some contributions
to zero and deleting their positions.

Indeed, use inclusion-exclusion on vanishing internal edges. On
the remaining graph feasibility is exactly zero total in each
component. A spanning forest then gives \(5^{\beta}\) choices for
that term, with the cycle rank of this remaining graph. A component
without terminals has no test. Deleting a fixed zero from any test
just shortens its block. If a pair of terminals are the ends of one
free edge, its condition is the corresponding two-element block.

## Two linear tests

Let \(uv\) be an edge in a simple cubic graph \(G\). Cut out its
two vertices. Number the remaining four ends so 1 and 2 met \(u\)
and 3 and 4 met \(v\). Denote the three pairings by
\[
 A=12|34,\qquad B=13|24,\qquad C=14|23.
\]
Write \(K_D\) for the graph rejoined by \(D\), counting the two new
edges as marked. Read \(s_i\) out of the exterior at end \(i\).
The full-support words of \(K_D\) are the exterior assignments
satisfying \(\chi_D=1\). On \(K_B,K_C\) let \(R_D\) count those
words with \(s_1+s_2\ne0\). This is a linear test on two distinct
marked edges.

**Theorem 2 (crossed pairings).** With \(F_G(5)\) counting
nowhere-zero mod-five flows,
\[
 \tfrac34(R_B+R_C)\le F_G(5)\le3(R_B+R_C).                         \tag{1}
\]
Thus \(G\) has no five-flow exactly when **both** crossed word sets
lie in \(s_1+s_2=0\). In this case the entire exterior table equals
\(d_A\chi_A\) for an integer \(d_A\ge0\), and
\[
              F_{K_A}(5)=4F_{K_B}(5)=4F_{K_C}(5)=16d_A.           \tag{2}
\]
In particular every ordered pair of nonzero marked readings occurs
equally often among the tangent witnesses at \(uv\).

By Lemma 1 the count has form
\(f=d_0+d_A\chi_A+d_B\chi_B+d_C\chi_C\).
There are 52 words in \(\Omega_4\), since of \(4^3\) initial triples
exactly \(4\cdot3\) sum to zero. Each pairing holds on sixteen
words. Any two hold on four, and all three never hold together.
Thus sixteen words satisfy no pairing, eight satisfy each pairing
alone, and four satisfy each specified pair of pairings. In particular
\(d_0\ge0\) and \(h=d_0+d_B+d_C\ge0\).

A full-support completion through \(uv\) exists uniquely just when
\(\chi_A=0\). Summing the four classes (none, \(B\) only, \(C\)
only, and the intersection of \(B,C\) counted once for the graph and
twice for the two tests) gives
\[
            F_G(5)=24d_0+12h,\qquad R_B+R_C=8d_0+16h .
\]
This gives (1). In the zero case \(d_0=h=0\), and nonnegativity on
the two single-pairing classes forces \(d_B=d_C=0\). This proves (2).

The linear test can use any spanning subset of the full-support
words. If the two marked coordinate forms are independent and the
words span the flow space in even one crossed graph, positivity
follows. In a connected cyclically 6-edge-connected simple cubic graph
one can route both marked values freely through a tree in the
exterior, giving independence. Indeed the exterior is connected.
Each component has at least three edges to
\(\{u,v\}\), since a cut of size at most two in a cubic graph
separates cycles, and only four edges are available.

### Reading the linear obstruction from a real circulation

There is a way to compute the directions spanned by the words of
one orientation without listing those words. In a graph \(H\) fix
an orientation admitting a real circulation in the box \([1,4]^E\).
Let \(I\) consist of the edges attaining an interior value in at
least one such circulation. The witnessing circulation may depend
on the edge. Let \(X\) be the reductions modulo five of all integral
circulations in this box. Then
\[
             \operatorname{span}_k(X-X)=V_k(H[I]),                \tag{2a}
\]
where the right side is the cycle space of the spanning subgraph
on \(I\), extended by zeros.

Indeed \(X\) is nonempty. Starting from a real circulation, the
edges with fractional values, when present, have no vertex of
degree one. Push along a circuit of them until some value reaches
a neighbouring integer, then iterate. Outside \(I\) each coordinate
is fixed at one endpoint by convexity, giving the forward inclusion.

Take an integral circulation \(x\) in the box. Give an edge a forward
arc if \(x_e<4\) and a reverse arc if \(x_e>1\). Each directed
circuit of these arcs gives a difference of two integral points
by a unit push. Opposite arcs of the same edge taken together
give zero. Every available arc on \(I\) is on a directed circuit
of arcs on \(I\). This is immediate when both directions are
available. Otherwise subtract \(x\) from a real circulation
interior at that edge. The difference is a nonnegative circulation
in the permitted directions, supported on \(I\), positive on the
given arc. Such a circulation decomposes into directed circuits
by successive subtraction of the minimum value on a circuit.

Now lift any signed circuit of \(H[I]\) to an integral vector on
these arcs, choosing one available direction per edge and allowing
negative coefficients. It has zero boundary. Adding enough copies
of directed circuits removes every negative coefficient. The
resulting integral nonnegative circulation decomposes into directed
circuits with integer multiplicities. Subtract the added circuits
again, then reduce modulo five. As signed circuits span the cycle
space, this proves (2a).

In either crossed graph of a counterexample, every circuit of
\(H[I]\) therefore uses both marked edges or neither. Otherwise
its signed vector violates the linear constraint in (1). When a
circuit uses both, they form a two-edge cut in their component of
\(H[I]\), since deleting just the first makes the second a bridge.
In particular, with connected exterior it suffices to find a
single feasible orientation in either crossed graph with \(I=E\).
More generally, any circuit in \(H[I]\) separating the marks
suffices. This uses the span of all feasible words of the chosen
orientation and does not prescribe a starting tangent witness.

## A sharp cutoff for the partition test

For \(s\in\Omega_d\), put \(p_0=0\) and
\(p_j=s_1+\cdots+s_j\). Call the word good if the partial sums
miss a residue, bad if all five occur. A cyclically oriented circuit
with these exterior increments has edge values \(t+p_j\), so the
number of full-support completions is \(5-\#\{p_j\}\).
The two classes are preserved by rotation, reversal and common
nonzero scaling.

**Theorem 3 (cycle boundary tables).** For \(2\le d\le11\), every
nonnegative \(f\in\mathcal U_d\) satisfies
\[
        \sum_{s\ {\rm good}} f(s)\ \ge\ 10^{-4}\sum_{s} f(s).       \tag{3}
\]
For every \(d\ge12\) there is a nonnegative function in
\(\mathcal U_d\) with an integer partition expansion, strictly
positive on every bad word and zero on every good word.

Consequently, if \(C\) is any circuit of length at most eleven,
including loops and digons, and \(G/C\) identifies its vertices
and removes precisely its own edges, then
\[
           F_G(5)\ \ge\ 10^{-4} F_{G/C}(5).                       \tag{4}
\]
Indeed, the flows counted on the right disaggregate according to
the net increments at the circuit vertices. Fix the zero positions
and apply Lemma 1 and (3) after dropping them. They do not affect
the partial-sum set. One nonzero position is impossible, and an
all-zero word gives four completions. Thus (4) holds for arbitrary
finite multigraphs, without a cubic hypothesis. Each contraction
reduces the cycle rank by one. For a bridgeless graph the
[relative prime density](FIVE_FLOW.md#the-arithmetic-readings)
is therefore at least \(1/50000\) times that for the contraction.
The bound iterates along sequences of such contractions. In
particular contraction preserves bridgelessness, so (4) recovers
the girth restriction for a minimum counterexample.

For \(d\ge12\), take any nonnegative replacement table \(g\) on
\(\Omega_d\). For **all** nonnegative \(f\in\mathcal U_d\), the
implication
\[
       \sum_s f(s)g(s)>0\quad\Longrightarrow\quad
       \sum_{s\ {\rm good}} f(s)>0                                \tag{5}
\]
holds exactly when \(g\) is supported on good words. Sufficiency
is immediate and the second assertion of Theorem 3 gives necessity.
The same formal obstruction works against any number of replacement
tables each meeting the bad set. This statement concerns the
partition constraints alone. Realizability by a graph imposes
additional requirements that this argument does not test.

### Simultaneous tests around the cycle

In fact the **same table** for \(d\ge12\) gives a positive count of
tangencies at every cycle edge while both of its crossed tests vanish.
Here the table supplies the weights on the \(d\) exterior spokes of
a cubic cycle. To see the claim, fix an edge and put zero there.
Along the remaining path assign values \(1,2,3,4,1,2,3,4,\ldots\)
in cyclic order. The consecutive differences are all nonzero and
their partial sums visit all five residues. This has positive
weight, while no assignment with all edge values nonzero does.

To apply (2) to this formal example, leave out the two ends of the
chosen edge and sum over all nonzero values on the rest of the
path. The resulting four-terminal table still lies in the partition
span. Indeed each partition term on the spokes is realized by one
conservation vertex per block, joining the corresponding spokes to
that vertex. After attaching the path this is an ordinary exterior,
so Lemma 1 applies term by term. The resulting four-terminal
counts are nonnegative by the starting table. The proof of (1)–(2)
therefore applies, with \(d_A>0\) by the displayed tangency. Both
crossed reconnections have positive mass but zero mass outside
their specified hyperplanes. This works at all \(d\) cycle edges.
The construction supplies no graph realizing the initial table.

### Reduction to two lengths

Splitting a step \(s_i\) into two adjacent nonzero steps with that
sum gives three choices. Lift a table by reading the sum of those
steps, assigning zero if it vanishes. Each partition term lifts by
putting both steps in the old block, then subtracting the partition
with the two in their own block and removed from the old block.
Drop any empty block. The lift preserves nonnegativity and triples
total weight. Good split words merge to good words when the merged
step is nonzero. Thus (3) at eleven implies (3) down to two.

Conversely, from a table positive precisely on the bad words,
sum the lifts for all cyclic positions. Their support is still bad,
since splitting only inserts a partial sum. Every cyclic string of
more than five partial sums visiting all five residues, with
consecutive values unequal, has a repeated value at an occurrence
whose two neighbours differ. Otherwise the equal neighbours of
any repeated occurrence would themselves be repeated, propagating
round the string and forcing alternation between two values. Delete
such an occurrence to get a shorter bad string. Translating the
starting value to zero does not change the steps. This proves
strict positivity on every bad word at the next length. Hence it
remains to certify the assertions at eleven and twelve.

## The Fourier projection

Use the Euclidean scalar product on individual words. Extend
functions by zero off \(\Omega_d\) in the space of arrays on
\((k^\times)^d\). Let \(W\) be the space of complex functions on
five letters with sum zero, with the orthonormal basis
\[
        e_s(x)=5^{-1/2}\exp(2\pi i sx/5),\qquad s\in k^\times .
\]
Identify an array with its coefficients in the tensor basis of
\(W^{\otimes d}\). The invariant tensors for simultaneous permutations
of the five letters have as coefficient space exactly the
complexification of \(\mathcal U_d\). Indeed, on all five letters
the invariant functions of \(d\) arguments are constant on equality
patterns. Their span is generated by imposing equality within blocks
of partitions, by inclusion-exclusion on coincident blocks. Project
each factor to \(W\). This commutes with permutations, and recovers
every invariant already in the tensor power of \(W\). The coefficient
on a nonzero frequency word for a block-equality function is
\(5^{\#\pi-d/2}\chi_\pi(s)\), by summing a character over each block.

On arrays constant under common scaling and supported on zero sums,
the affine permutations \(x\mapsto ax+b\) already act trivially.
They form a subgroup of order 20. The transposition interchanging
\(1,-1\) has Fourier matrix
\[
 T=I-\tfrac45 vv^t,\qquad v_s=\sin(2\pi s/5).
\]
This follows by subtracting the transposed pair's difference
vector times its transpose from the identity. Its conjugate
interchanging \(2,-2\) differs from it by multiplication by \(-1\)
on the letters. The five translates of the first transposition
represent five distinct nonidentity cosets modulo the affine group.
Indeed two translated pairs of the same difference up to sign are
distinct for distinct translations. Their product either cycles
three letters or swaps two disjoint pairs. An affine three-cycle
is impossible. An affine double transposition has the two pairs
centred at the same letter, which distinct translates do not.

Averaging over the six cosets therefore gives the orthogonal
projection \(P\) onto the invariant space, on these arrays, by
\[
      (Pz)(s)=\big(z(s)+5(T^{\otimes d}z)(s)\big)/6
                  \qquad(s\in\Omega_d).                           \tag{6}
\]
Indeed translated transpositions act identically at zero total
frequency. The result is zero off that total. The matrix is real
and commutes with permutations of positions. For rational inputs
as above the result is rational, also clear from projection onto
the span of the integer partition vectors.

### Eleven steps

The [integer data](replay/five_flow_cycle.txt) give a word array
\(w\) supported on the good words, constant on orbits of rotation,
reversal and common scaling. The [checker](replay/check_five_flow_cycle.cpp)
verifies directly
\[
                  w\le9\,000\,000,\qquad Pw\ge900
                      \quad\text{on }\Omega_{11}.
\]
The lower bound holds on all words, including the bad ones. For
\(0\le f\in\mathcal U_{11}\), self-adjointness gives
\[
 900\sum_s f(s)\le \langle Pw,f\rangle
       =\langle w,f\rangle\le 9\,000\,000\sum_{s\ {\rm good}} f(s).
\]
This proves (3). There is no symmetry assumption on \(f\).

### Twelve steps

Work in the subspace constant on the same word orbits. For
each good orbit \(i\), let \(u_i\) be its unnormalized indicator.
Define the Gram matrix
\[
          A_{ij}=\langle Pu_i,Pu_j\rangle
                = |i|(Pu_j)(s_i),                                \tag{7}
\]
where \(s_i\) represents orbit \(i\). There are 5697 good and
29825 bad orbits. The exact checks establish the following facts.

* A specified principal submatrix on 5550 indices \(J\) satisfies
  \(A_{JJ}\succeq 10^{-5} I\). There are 147 independent null
  vectors of \(A\). Thus the \(Pu_j\), \(j\in J\), form a basis
  of the span of **all** the good projected indicators.
* An integer array \(z\) vanishes on the good words, is at least
  \(300\,000\,000\) on each bad word, and
  \(\|z-Pz\|_2\le 50000\) in the individual-word norm.

Here is the exact passage from these inequalities to the table.
Let \(S\) have columns \(Pu_j\) for \(j\in J\), and set
\[
       y=Pz-S A_{JJ}^{-1} S^t Pz .
\]
This invariant array is orthogonal to every projected good
indicator, hence to every good indicator. Orbit constancy implies
pointwise vanishing there. Since \(z\) vanishes there too,
\[
  \|S^tPz\|^2
    =\sum_{j\in J}|\langle u_j,Pz-z\rangle|^2
    \le96\,\|Pz-z\|^2 ,
\]
using disjoint supports and orbit sizes at most \(4\cdot24\).
The two projections give orthogonal errors, so
\[
 \|z-y\|^2
     \le (1+96\cdot10^5)\,50000^2 < (300\,000\,000)^2.
\]
Every bad entry remains strictly positive. All projections are
rational, so \(y\) has a rational expansion in the partition
vectors by ordinary elimination. Clearing denominators supplies
the integer expansion in Theorem 3. This finishes the proof.

## Replaying the certificate

From the repository root, use a C++20 compiler with 128-bit
integers. The internal run used GCC 13.3.0 on x86-64 Ubuntu 24.04.

    mkdir -p .scratch
    g++ -std=c++20 -O3 -march=native -fopenmp \
        research/combinatorics/replay/check_five_flow_cycle.cpp \
        -o .scratch/check_five_flow_cycle
    OMP_NUM_THREADS=8 .scratch/check_five_flow_cycle \
        research/combinatorics/replay/five_flow_cycle.txt

**Indexing.** Encode \(s\) by \(\sum_{j=1}^d(s_j-1)4^{j-1}\).
Enumerate orbits in increasing order of their least encoding,
filtering good and bad separately. At eleven there are 1972 good
and 7663 bad orbits. The data sections in order are the good
coordinates of \(w\), the bad coordinates of \(z\), the 147
omitted good indices at twelve (zero-based), and the proposed
null vectors restricted to those indices as a square matrix with
vectors in columns. All omitted array entries of \(w,z\) are zero.

**Projection.** The checker writes \(2\sqrt5\,T=U+\sqrt5 V\).
In frequency order \(1,2,3,4\), the rows of \(U\) are
\((-1,-2,2,1),(-2,1,-1,2),(2,-1,1,-2),(1,2,-2,-1)\)
and \(V_{ij}=1\) for \(i=\pm j\bmod5\), zero elsewhere. These
follow from \(\sin^2(2\pi/5)=(5+\sqrt5)/8\) and
\(\sin(2\pi/5)\sin(4\pi/5)=\sqrt5/4\). It applies one tensor
factor at a time in integer pairs, checking the irrational part
vanishes on the zero-sum words after normalization. The denominator
for \(T^{\otimes d}\) there is \(2^d5^{\lfloor d/2\rfloor}\).
The largest intermediate pair norm \(|a|+\sqrt5|b|\) for the
vector tests is bounded by \(24\cdot10^9\cdot9^{12}\), since
each row has sum of entry norms below nine. Before summing the
squared residuals each numerator is bounded by \(50000\) times
\(6\cdot2^{12}5^6\). Even summing over \(4^{12}\) positions
fits signed 128-bit integers.

**Rank.** The checker forms \(6\cdot5^6 A\) independently by
tabulating four tensor factors at a time. It checks divisibility,
symmetry and entry bounds. Numerical Cholesky solves only propose
the missing entries of the null vectors. The rounded vectors have
entries bounded by 500, and all 5697 equations for each vector
are checked over the integers. Independence on the omitted rows
is verified modulo 1009.

For the lower bound a second Cholesky calculation proposes an
integer triangular matrix \(F\) by scaling a factor of
\(A_{JJ}-0.00008 I\) by \(2^{28}\) and rounding. The checker
verifies that \(A_{JJ}-2^{-56}FF^t-10^{-5}I\) has strictly
positive diagonal dominance in every row, using integer arithmetic
after clearing denominators. This suffices by \(2|xy|\le x^2+y^2\).
Every row of \(F\) has squared norm at most \(96\cdot2^{56}<2^{63}\),
checked in 128 bits. Thus signed dot products recovered from
unsigned 64-bit arithmetic are exact by Cauchy–Schwarz. The final
scaled margin calculations fit 128 bits. Neither the accuracy of
the numerical solves nor eigenvalue estimates enter acceptance.

**Data origin.** A least-squares solve on the good orbits at
eleven suggested \(w\). At twelve we numerically projected onto
the invariant space orthogonal to the projected good indicators
and iteratively raised small bad coordinates before projecting
again. Rounding after rescaling gave \(z\). Pivoted elimination
and lattice reduction on approximate dependencies supplied the
147 rows of integer seeds. Only the retained inputs and the exact
tests above are needed for replay.

## Remaining implication

For the reduced cubic case it suffices to find one edge of a
hypothetical minimum counterexample where the two linear constraints
in Theorem 2 cannot hold together. In particular a nonzero
degree-one moment against \(s_1+s_2\) in either crossed graph
would do. Namely, pair this linear form with a complementary
monomial using [the weighted pairing](FIVE_FLOW_MOMENTS.md#the-weighted-pairing).
Its value must vanish if the form vanishes on all full-support
words. Conversely cancellation in such a sum alone cannot imply
pointwise vanishing. Theorem 3 limits an argument based solely on
one cycle's partition identities. It leaves the global graph
question, including simultaneous nonvanishing on 17a1, open.
