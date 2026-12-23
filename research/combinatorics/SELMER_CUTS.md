# Four colours from two Selmer classes

Take \(E=[1,-1,1,-9,-8]\) of conductor \(431\). On a suitable
quadratic twist a two-Selmer class assigns a bit to each country,
up to reversing all bits on any connected component. It ramifies
at a border prime exactly when the two bits differ. Two classes
give each country a pair of bits, hence one of four colours.

There is also a formulation in which the input consists entirely
of local ramification maps. It is equivalent to the Four Colour
Theorem. This gives a translation, with no independent proof of
the colouring theorem. One explicit rank-zero twist below encodes
all 1,024 graphs on five labelled vertices.

## An arithmetic statement with no map as input

For a squarefree signed integer \(D\) put \(S=\operatorname{Sel}_2
(E^{(D)}/\mathbb Q)\). Identify the two-torsion with \(V=E[2]\).
Choose a finite set \(Q\) of primes away from \(2,431\) acting
on \(V\) by transvections. Define
\[
  \rho_q:S\longrightarrow\mathbb F_2,\qquad
  \rho_q(x)=1\ \Longleftrightarrow\ x|_{I_q}\ne0 .
\]
This is linear. Inertia acts trivially on \(V\), so the restriction
is a homomorphism, unchanged by coboundaries. It factors through
the order-two quotient of tame inertia. Frobenius acts trivially
on that quotient, forcing the value into the fixed line in \(V\).
Its unique nonzero element specifies the bit. All supports refer
only to \(Q\).

Consider the following assertion for every such \(D,Q\).

* The \(\rho_q\) are nonzero and pairwise distinct.
* There is a basis of \(C=\operatorname{im}(\rho_q)_{q\in Q}
  \subseteq\mathbb F_2^Q\) in which each prime occurs in at most
  two supports.
* There is also such a basis of the relation space
  \(R=\{z:\sum_q z_q\rho_q=0\}=C^\perp\).

**Covering assertion.** Under those three hypotheses there exist
\(\alpha,\beta\in S\) such that
\[
 \operatorname{supp}_Q(\alpha)\cup
 \operatorname{supp}_Q(\beta)=Q.                              \tag{1}
\]
The two classes need not be distinct or independent. One can
equivalently ask whether the following integer is positive:
\[
 \sum_{U\subseteq Q}(-1)^{|U|}
       4^{\dim\,\bigcap_{q\in U}\ker\rho_q}.                    \tag{2}
\]
Use \(S\) for the empty intersection. Inclusion-exclusion counts
ordered pairs by excluding joint unramifiedness at each prime.

## Realising the required support spaces

The graph used to **choose primes** has one vertex per coordinate.
It is different from the graph of countries, whose **edges** index
the designated primes. No prescribed Cassels–Tate pairing is needed
for the basic construction.

**Theorem (Realising any binary space of ramification vectors).**
Given \(C_0\subseteq\mathbb F_2^m\) of codimension \(b\), there is
a twist of \(E\) with \(m\) designated primes for which ramification
identifies the whole two-Selmer space with \(C_0\). The signed
twisting product uses \(m+(b\bmod 2)\) transvection primes. In
odd codimension every class is unramified at the extra prime.
One extra coordinate is then necessary within the alternating
kernel construction with an injective marking.

**Proof.**
Let \(P\) be a full row rank \(b\)-by-\(m\) binary matrix with
kernel \(C_0\). For even \(b\) take \(L=P\). For odd \(b\) take
\[
                 L=\begin{pmatrix}P&0\\0&1\end{pmatrix}.
\]
On its row index set take the invertible alternating matrix \(J\)
pairing consecutive indices in blocks
\(\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\).
The empty case gives the zero matrix below. Put
\[
                    \Gamma=L^{\mathsf T}JL .
\]
This matrix is symmetric with zero diagonal and
\(\ker\Gamma=\ker L\) by injectivity of \(L^{\mathsf T}J\).
Thus the kernel is the required space with at most a final zero
coordinate. Without that coordinate an alternating matrix would
have odd rank in the odd-codimension case.

By [Graphs from Selmer ranks](../arithmetic/HECKE_PRIME_DEPTH.md#graphs-from-selmer-ranks)
we can prescribe \(\Gamma\) by taking successive vertex primes.
Let \(D\) be their product with the sign giving \(D\equiv1\bmod4\).
The [elliptic twist calculation](../arithmetic/HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero)
identifies its entire two-Selmer group with
\[
            \left\{\sum_i x_i a_i:\Gamma x=0\right\}.
\]
In this calculation the base strict dimension is zero and the
connected line at two differs from the global line. The singleton
classes \(a_i\) in global cohomology ramify at their own primes and
are unramified at the other designated primes. They need not
individually belong to this twist's Selmer group. Thus restriction
reads \(x_i\) on the combinations that do belong. Only the first
\(m\) coordinates are designated. The empty product gives \(E\).
For a nonempty list of primes one may vary the last prime in a set
of positive relative density.

## Counting colourings

Let \(G=(V_G,E_G)\) be a finite simple graph, with \(c\) connected
components including isolated vertices. Let
\[
 \delta:\mathbb F_2^{V_G}\longrightarrow\mathbb F_2^{E_G},
 \qquad (\delta f)_{ij}=f(i)+f(j).
\]
Its image \(C_G\) is the binary cut space. Its kernel consists
of componentwise constants. The dual space \(C_G^\perp\) consists
of edge sets of even degree at every vertex, the cycle space.
Thus one may take as rows of \(P\) the fundamental cycles for a
spanning forest, one for each nonforest edge. Each such row is
the only one containing its own nonforest edge. Their number is
\(b=|E_G|-|V_G|+c\).

**Corollary (A chromatic polynomial from ramification).**
Use the preceding theorem with \(C_0=C_G\), and write \(P_G(X)\)
for the number of proper colourings by \(X\) named colours.
For every \(t\ge1\) the number \(N_t\) of ordered \(t\)-tuples
of Selmer classes covering all designated primes satisfies
\[
                   N_t=\frac{P_G(2^t)}{2^{tc}}.                \tag{3}
\]
In particular (1) holds exactly when \(G\) is four-colourable.
For \(E_G\ne\varnothing\) the least number of classes needed
is \(\lceil\log_2\chi(G)\rceil\).

**Proof.**
Lift each support vector to a vertex function \(f_j\).
Label vertex \(v\) by \((f_1(v),\ldots,f_t(v))\).
A pair of neighbours have unequal labels precisely when some
class ramifies at their edge prime. Conversely take the bits
of any proper colouring. Each resulting tuple has exactly
\(2^{tc}\) preimages, by independent translations on the components.
This proves (3). Equivalently, (2) at \(t=2\) uses the fact that
classes unramified throughout \(U\) come from functions constant
on every component of \((V_G,U)\). Their dimension is
\(c(V_G,U)-c\). Formula (3) is the graphic instance of the
[Crapo–Rota critical theorem, as stated by Shiromoto, Lemma 1](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1889-02.pdf#page=2).
The arithmetic input is the realisation of those vectors in
ramification coordinates.

## One twist for all graphs on a fixed vertex set

**Corollary (A single rank-zero twist tests all edge subsets).**
For any \(k\equiv1\bmod4,\ k\ge5\), there are infinitely many
twists \(A\) of \(E\) with rank zero,
\[
   \operatorname{Sel}_2(A/\mathbb Q)\simeq
   \mathrm{Sha}(A/\mathbb Q)[2^\infty]\simeq\mathbb F_2^{k-1},
\]
and \(\binom k2\) distinct designated primes, one per pair of
vertices. For every spanning subgraph \(G\) of \(K_k\), testing
only the primes for its edges gives
\[
 \#\{\text{ordered covering }t\text{-tuples}\}
                   = P_G(2^t)/2^t .                           \tag{4}
\]
In particular a single twist for this \(k\) tests every graph on
at most \(k\) vertices by allowing isolated vertices.

**Proof.**
The cut space of \(K_k\) has even dimension \(k-1\) and even
codimension \((k-1)(k-2)/2\). Use it in the first theorem.
Apply the [graph kernels at rank zero corollary](../arithmetic/HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero)
to that very vertex kernel. One further positive prime twist
on a three-cycle, locally square at two and all original bad
primes, preserves the marked Selmer group. A relative proportion
\(\prod_{j=1}^{(k-1)/2}(1-2^{1-2j})\) among those primes makes
the first pairing perfect. The first pairing suffices here. The lifting
rule gives rank zero and elementary primary group, and Kummer
identifies the Selmer space with its two-torsion since \(E[2]\)
has no rational fixed vector. This is a quadratic twist construction,
with new primes entering the conductor squared.

Each class still comes from a function on **all** \(k\) vertices
modulo a single constant. Testing fewer edges imposes fewer
inequalities but does not identify any more classes. Thus the
divisor in (4) stays \(2^t\) even if \(G\) is disconnected.
The projected image is exactly \(C_G\) since projecting a cut
just omits its values on the discarded edges.

## Equivalence and the rank-zero version

**Theorem (An arithmetic equivalent of the Four Colour Theorem).**
The assertion (1) under the three support hypotheses is equivalent
to the Four Colour Theorem. Equivalence still holds if the assertion
is restricted to twists of rank zero with elementary two-primary
Tate–Shafarevich group. In that restriction the classes can equally
be taken in \(\mathrm{Sha}[2]\), via their unique Selmer lifts.

**Proof.**
Suppose first that every finite simple planar graph admits four
colours. Put the specified basis of \(C\) in the rows of a matrix.
Every column has one or two ones, and the columns are distinct.
Make a vertex for each row and one extra vertex. A column with
two ones joins those rows. A singleton column joins its row to
the extra vertex. The resulting graph is simple. Its cut space
is \(C\), since the extra incidence row is the sum of the others.

Its cycle space is \(R\). Each vector of the specified basis of
\(R\) decomposes into edge-disjoint simple cycles. Replacing it by
these cycles and selecting a basis from the resulting spanning
list keeps the bound of two occurrences per edge. By
[Mac Lane's criterion, Kelmans §1.3](https://arxiv.org/pdf/math/0607172#page=1)
the graph is planar. A four-colouring gives two covering vectors
in \(C\). Lift them to \(S\), which need not map injectively here.

Conversely start with a finite simple planar graph. Its cut space
has a basis of vertex stars after omitting one vertex per component.
Each edge occurs at most twice. Its coordinate maps are nonzero
and distinct, as already seen by testing all vertex stars.
Its cycle space admits the required basis by the same planarity
criterion. Realise its cut space by the arithmetic construction.
Assertion (1) and the colouring argument now supply the four
colours. Parallel edges, if present in a map, may be merged before
this step. Countries meeting only at a point impose no edge.

For the rank-zero restriction, pad the planar graph with isolated
vertices to a size \(k\equiv1\bmod4,\ k\ge5\). Use the single twist
above and keep just the primes of the original edges. Projection
gives \(C_G\), and (4) supplies the same existence test.
This proves a logical equivalence using the graph realisation
and planarity criterion. The [Four Colour Theorem of Robertson,
Sanders, Seymour and Thomas](https://thomas.math.gatech.edu/PAP/fc.pdf)
therefore gives the asserted covering property. We do not derive
positivity of (2) by a new arithmetic argument.

## A ten-prime example

For \(k=5\) no further twist is needed. Take
\[
     D=-359879347169017745078927247342203,
     \qquad A=E^{(D)} .
\]
The following labels are in lexicographic edge order. The absolute
value of \(D\) is their product.

| Edge | 01 | 02 | 03 | 04 | 12 | 13 | 14 | 23 | 24 | 34 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Prime | 73 | 239 | 641 | 683 | 2017 | 3163 | 3511 | 8807 | 10531 | 22679 |

**Proposition (A sharp obstruction on one curve).**
Here \(A\) has rank zero and full two-primary group
\((\mathbb Z/2)^4\). No two classes cover all ten primes.
Omitting **any** one prime leaves exactly six ordered covering
pairs. In particular with \(22679\) omitted one such pair has
supports
\[
 \{73,641,683,2017,8807,10531\},\qquad
 \{239,641,683,2017,3163,3511\}.
\]

**Proof and certificate.**
Use the star at \(0\) as spanning tree. The six checks are
the triangles \(0ij\) for \(1\le i<j\le4\) in lexicographic
order. Pair consecutive checks in \(J\). Encoding the first
edge as the low bit, the rows of \(\Gamma\) are the integers
\[
                 176,608,336,896,37,19,134,73,524,266.
\]
The [checker](replay/check_selmer_cuts.py)
uses the [prime search](../arithmetic/hecke-slice-profiles/replay/check_selmer_line.py)
to verify these entries in both directions. In \(y^3-y-8=0\)
it recovers the singleton representatives \(z_q=q w_q(13-6y)^{e_q}\)
of the [431 construction](../arithmetic/HECKE_PRIME_DEPTH.md#the-cycle-at-431).
The class number is certified to be one. Each column has norm
\(q^4\), valuations \(2,1\) at the degree-one and degree-two
places of \(q\), and zero strict dyadic bits. The odd valuation
reads exactly the required ramification bit.

As a second check, use the actual division root
\(a=(3y^2+7y)/8\) of \(E\) in the completed-square equation
\(Y^2=F(X)=X^3-3X^2/4-17X/2-31/4\). The derivative \(F'(a)\)
is square at the degree-one place of every selected prime.
For each product of columns the checker removes the indicated
powers of \(q\) and tests the residual units at **both** places.
These are the split-line tests of the graph construction.
Indeed the fixed nonzero two-torsion vector in the even-sum
model has a zero at the fixed letter and ones at the other two.
Thus the ramified generator has square classes \((1,q)\), and a
rational unit becomes a square in the unramified quadratic field.
The identification of this line with the ramified Kummer line
uses the [local argument](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/kernels.tex)
of the graph kernel theorem. All \(2^{10}\) products give precisely
the sixteen allowable supports, the cuts of \(K_5\).

Independently, [PARI's ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
returns first three entries \(0,0,4\). With no rational two-torsion
these give rank zero, two-Selmer dimension four and dimension four
for \(\mathrm{Sha}[2]/2\mathrm{Sha}[4]\). There can therefore be
no element of order four or higher two-power order.

Five vertices cannot have distinct colours from a palette of
four. Deleting any one edge forces its endpoints to share a
colour and gives \(4!=24\) colourings, hence six ordered pairs
after dividing by four. For the displayed pair take the colours
\(00,01,10,11,11\) in vertex order.

One can see the exact failing hypothesis directly on the primes.
The relation space on ten coordinates has dimension six and minimum
nonzero weight three. If a basis used each prime at most twice,
adjoining its sum would keep all occurrence counts at most two.
The seven nonzero words would then have total weight at most twenty
but at least twenty-one. After omitting \(34\), use any five of the
triangles with two vertices from \(0,1,2\) and one from \(3,4\).
They form a basis with at most two occurrences per edge. Relabelling
works for every omission. This example tests sharpness without
invoking the Four Colour Theorem.

## Replay

From the repository root with Python 3.12.3 and PARI/GP 2.15.4 run

~~~sh
r=research/combinatorics/replay
python3 "$r/check_selmer_cuts.py"
python3 "$r/check_selmer_cuts.py" --vertices 4 --edges 0-1,0-2,0-3,1-2,1-3,2-3
~~~

The first command compares the actual kernels with all cuts for
the 1,100 simple labelled graphs on zero through five vertices.
It replays the arithmetic at \(K_3,K_4,K_5\), with the first two
using the extra zero coordinate. It compares all 256 ordered pairs
on the last curve with direct four-colour counts for all 1,024
edge subsets. This finite check is separate from the proof for
general \(k\). The second command constructs a twist for a supplied
simple graph. Its support basis lists zero-based edge indices.
The returned prime list may have one extra entry after the designated
edge primes. The search bound is a computational limit.
