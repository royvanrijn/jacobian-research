# One prime for a table of Tate–Shafarevich groups

For the curve \(E=[1,-1,1,-9,-8]\) write
\(X(D)=\operatorname{Sha}(E^{(D)}/\mathbb Q)[2^\infty]\) and
\(G_r=(\mathbb Z/2^r)^2\), with \(G_0=0\). There are three different
ways to vary a word of twists.

* In [Theorem 7.9](../../unpublished/universal-binary-codes/main.tex)
  the original affine conditions alone give
  \(\dim\operatorname{Sel}_2=2(1-b)\) for each bit of the
  Nordstrom–Robinson word. If a common admissible product of
  three-cycle primes is then varied, the group is trivial at a one
  and has the independent geometric law on \(G_r,\ r\ge1\) at a zero.
* Here one **transposition prime** varies. We prepare all words
  together. One prime can prescribe a separate exponent at every
  zero in the entire table while each one gives the trivial group.
  The density conclusion is weaker at higher steps.
* At the end we use a separate quotient hypothesis for a finite
  calculation that also excludes the odd part.

## Finite tables

Fix \(H\ge1\), inputs \(x\in\mathbb F_2^k\) and finitely many output
coordinates \(i\). Give coordinate \(i\) a fixed positive number
\(d_i\) of slots. Select an arbitrary subset \(A_i(x)\) of active
slots at each input. A zero group is represented by no active slots.

**Theorem (Simultaneous tables).** Choose the active sets first.
There is one finite pool of old primes and a set \(I_i(x)\) of exactly
\(2d_i\) old primes for each entry. There are also \(2H-1\) further
fixed primes with product \(P\). All these primes are \(1\bmod4\).
For **every** assignment \(1\le r_{i,x,j}\le H\) to the active
slots, a set of primes \(q\equiv3\bmod4\) of positive upper density
among all primes gives, simultaneously at all inputs and outputs,
\[
 D_i(x,q)=-Pq\prod_{p\in I_i(x)}p,\qquad
 \operatorname{rank}E^{(D_i(x,q))}(\mathbb Q)=0,\qquad
 X(D_i(x,q))\simeq\bigoplus_{j\in A_i(x)}G_{r_{i,x,j}} .
\]
Every prime used has Legendre symbol \(-1\) modulo 431. With fixed
slot counts the old pool can have size \(O(2^{k/2})\).

The active sets specify the dimensions before choosing the prime.
Only the exponents on the surviving spaces are freely assigned
after preparation. The assertion includes repeated words, constant
coordinates and mixed groups in the same word.

**Proof.** We apply [the simultaneous history theorem](HECKE_SHA_PROGRAMMING.md#3-prescribing-every-finite-height)
(Theorem 4.1 of [the one-prime paper](../../unpublished/prescribing-sha/main.tex)).
It takes a finite graph on old primes in \(\mathcal P_1\) and a
list of even vertex sets. With \(S_{i,x}\) the marked adjacency
kernels, extended by zero to the old pool, its hypothesis is
\[
  \bigoplus_{i,x}\bigwedge^2 S_{i,x}
       \longrightarrow \bigwedge^2\Big(\sum_{i,x} S_{i,x}\Big)
       \quad\text{injective}.                                      \tag{1}
\]
The graph may be specified in advance by Theorem 2.1 of the
[coefficient paper](../../unpublished/universal-binary-codes/main.tex).
We now give the required graph.

Let \(Q\) be the smallest power of two at least
\(\max(2,2^{k/2},2\max_i d_i-1)\). Embed the inputs in
\(\mathbb F_Q^2\) by padding their binary digits and using a binary
basis. Give each of the \(2d_i\) positions in coordinate \(i\)
a disjoint set of \(Q\) vertices. Within a coordinate use distinct
linear forms from
\[
                v,\qquad u+\lambda v\quad(\lambda\in\mathbb F_Q).
\]
Choose the vertex at each position by its form on the embedded input
\((u,v)\). **Any two positions recover the input.** Thus no unordered
pair of selected vertices occurs at two entries, even though a
vertex may occur many times.

Pair the positions by slots. Make the pair an edge just when the
slot is inactive. All other pairs are nonedges. There are no
conflicting edge assignments. The kernel consists of the coordinate
vectors at the active positions. Every basis pair in its exterior
square occurs in just that entry, proving (1). The pool size is
\(2Q\sum_i d_i\).

On each active coordinate plane choose zero forms until its
prescribed step, then the nonzero alternating form. At each step
take the orthogonal sum on the surviving planes. This prescribes
the cross terms too. The history theorem realizes these forms and
adjoins \(H\) isolated edges including the last prime. The successive
radicals vanish by step \(H+1\), so the lifting rule gives exactly
the stated groups and rank zero. For \(H=1\) one may take the
entire row in which \(q\) meets just the new fixed vertex and use
[Theorem 3.1](../../unpublished/prescribing-sha/main.tex) for the
exact first-form law. At higher steps the common-cutoff approximation
in Theorem 4.1 suffices for positive upper density. No natural
density on a single prime progression at arbitrary height is implied.

## Pool bounds

For \(v\) old vertices, (1) requires
\[
          \binom v2\ge\sum_{i,x}\binom{2|A_i(x)|}{2}.
\]
This gives a matching lower bound in order of growth when a positive
fraction of inputs have a nontrivial group. It is a bound for the
independence hypothesis, with no optimality claim for arbitrary
methods of prescribing groups. The dependence of the fixed primes
on \(H\) is essential to the quantifiers.

## The Nordstrom–Robinson example

For this code the old graph can retain the affine entries of
Proposition 7.7. All 256 words together use **104 old primes**.
The rule for the old edges uses only the input and the entries
of the matrix. Each reading uses two or four old primes and the
same \(2H\) new ones.

Use the notation of [Section 7.6](../../unpublished/universal-binary-codes/paper.pdf#page=19).
Keep its five by three block. Place the eight systematic bits in
row order in rows 2 through 5, columns 4 and 5, appending zeros
in the two unused entries of row one. Thus each reading has its
own cell in the lower right four by four square. For a parity bit
the other three cells lie in row one or column one. In particular
the complementary minor at the specified cell is one.

Take 24 disjoint blocks of four vertices, labelled by the eight
binary triples with three copies of each. We assign a different
unordered pair of blocks to each input. The first block in our
orientation gives rows 2 through 5 and the second gives columns
2 through 5. For each of the three nonzero values of \((U,V)\)
reserve a distinct bit of the block label. An input of this colour
may use any pair with different labels in its reserved bit, oriented
from zero to one. For colour 00 allow every pair, in either orientation.

Each colour has 64 inputs. For any one, two or three nonzero
colours the union of eligible pairs has size respectively
\(144,216,252\), by subtracting pairs agreeing in all those bits
from \(\binom{24}2=276\). Including colour 00 gives all 276 pairs.
Hall's marriage theorem supplies the assignment. Prescribe each
pair's four by four cross entries as above. Leave every block
internally independent.

Add four row vertices indexed by \((U,V)\) and four column vertices
indexed by \((D,E)\), joining every row vertex to every column
vertex. The 00 row vertex meets no block. A nonzero row vertex
has adjacency vector \((U,V,0,0)\) into each block whose reserved
bit is one, and zero otherwise. Each column vertex has vector
\((D,D,E,E)\) into every block. Use the indexed vertices as the
pivot row and pivot column. This constructs all the requested
five by five cross matrices. Within a selected row side there
are no edges. Within a column side edges are allowed.

For every zero bit the resulting plane has exterior coordinate
one at its specified pair of block vertices, by the kernel
calculation of Theorem 7.9. No other reading uses that pair,
since it belongs to a unique unordered block pair and then
to just one cell. This proves (1) with \(24\cdot4+8=104\) old
vertices. There are 2,048 zero bits, since each Gray coordinate
has a nonzero high-digit linear part. Hence a single \(q\)
realizes any assignment of 2,048 exponents through \(H\).
The model mass for a specified assignment is \(2^{-\sum r}\).
At height one the relative natural density in the isolated-edge
row is exactly \(2^{-2048}\).

One can read an input from the same prime. Take eight different
pairs within the independent four-vertex blocks as extra nonedges.
The new wedges are independent from each other and from the
original ones by projection first to the specified cross pairs.
Use the eight first pairing bits on these extra twists as the
message. At height one they remain uniform conditional on the
entire table event. At larger fixed height their conditional law
can be made arbitrarily close to uniform along common cutoffs.
Indeed, in the independent model their law is uniform and independent
of the table. For a table event of model mass \(p>0\), total
variation error \(\delta<p\) before conditioning gives error at most
\(2\delta/(p-\delta)\) afterwards by comparing the two numerators
and denominators. The preparation may depend on the tolerance.
This selects a row of an already simultaneous table. It changes
the chosen supports with the input.

## Whole groups under the elliptic quotient formula

**Corollary (Whole groups, conditional).**
Assume the elliptic quotient identity
in [Theorem 1.8, p. 7](sources/openai-strong-elliptic-bsd-2026-12-25.pdf#page=7).
The *whole* Tate–Shafarevich group at \(D=-77\,797\,239\)
is \(G_3\). A finite array of two fixed and eight possible
moving primes also reads every Nordstrom–Robinson word in
whole groups \(G_0,G_1\), allowing reuse of the same twist.

For the proof use [the full-order formula](HECKE_PRIME_SPIN.md#absolute-central-values-and-full-group-orders).
All our indices \(n\) have \(2s\) transposition primes and at most
the additional three-cycle prime 3. For nonzero \(c(n)\) the
formula gives
\[
        \#\operatorname{Sha}(E^{(-n)}/\mathbb Q)=c(n)^2/2^{2s}.
\]
Here the completed two-division cubic has exactly one root at each
transposition and none at 3. For the eleventh reading in Section 7.8
the right hand side is \(32^2/16=64\). Its two-primary group
\(G_3\) already accounts for this order.

For the array use fixed primes \(89,13\), with \(c(3\cdot89\cdot13)=0\).
For an affine bit \(b\) take the index \(89q_b\) with
\((q_0,q_1)=(211,43)\), giving coefficients \(4,2\).
For a bit \(xy+z\) with affine \(x,y,z\), use
\[
 (p_0,p_1)=(7,67),\qquad (t_{00},t_{01},t_{10},t_{11})=(271,311,47,31),
 \qquad n=3\cdot89\cdot13\cdot p_y t_{xz}.
\]
The cross matrix is \(\left(\begin{smallmatrix}1&x\\y&z\end{smallmatrix}\right)\).
The signed values of \(c(n)\), in this row and column order, are
\[
                       \begin{pmatrix}8&-4&8&-4\\-8&4&4&-8\end{pmatrix}.
\]
Thus the full orders are one for a one and four for a zero.
Theorem 7.9 already gives \(G_{1-b}\) on the two-primary part.
The eight systematic entries are affine and each of the other
eight bits has the displayed product form. The choices of \(p_y\)
and \(t_{xz}\) use separate affine inputs. They require no test
of the determinant. This is a finite collection of indexed readings,
with possible repetitions. It gives no prime density statement.
The quotient identity is an additional hypothesis for the odd part
only. It gives no general prescription of odd-primary groups.

## Verification

Run the [finite graph checker](hecke-slice-profiles/replay/check_sha_tables.py)
with Python 3.10 or later. It checks the projection construction on
small tables, finds the block matching, builds a single graph, and
tests all 4,096 marked kernels including the exterior coordinates
and the eight extra pairs. It does not choose the old primes or
replay the one-prime history theorem. The [lattice replay](../../unpublished/universal-binary-codes/REPRODUCE.md#groups-of-twists)
checks the signed coefficients in the finite array and the example
at \(77\,797\,239\). The graph and valuation arguments have internal
review only.
