# Counting polar planes by stabilizer orbits

**Theorem.** There are **17,393,579** multisets of ten binary planes
in seven dimensions, up to invertible linear change of coordinates,
whose joint span has dimension seven and whose basis wedges sum to
zero. Of these, 17,391,368 are indecomposable across the ten positions.

| Number of distinct planes of odd multiplicity | 0 | 2 | 4 | 6 | 8 | 10 |
|---|---:|---:|---:|---:|---:|---:|
| Orbits | 109 | 0 | 1,676 | 25,329 | 783,435 | 16,583,030 |

These are the polar data before imposing affine slopes or classical
distance constraints. The 109 cases in the first column agree with
the separate [five-pair calculation](POLAR_SCREEN.md#five-doubled-planes).
The [four-position argument](AFFINE_SLICES.md#fixing-four-positions)
rules out all ten-plane cases at the target classical parameters
without an orbit search.

## What the stabilizer equivalence counts

Stack the ten bases as paired columns of a binary \(7\times20\)
matrix. On the ambient space take the orthogonal sum of ten standard
symplectic planes. Isotropy of the row space is exactly
\(\sum_i u_i\wedge v_i=0\). This is the polar part of even parity.
Full span is necessary for a trivial translation kernel, since a
nonzero direction killing the span would give a constant derivative
and injectivity would make that derivative a nonzero period. The
converse is not needed.

Identifying each coordinate pair with \(\mathbb F_4\), the symplectic
form becomes the trace Hermitian form. Each change of basis within a
pair permutes its three nonzero labels and preserves the form. It
preserves the product up to an affine term, since its determinant is
one. Thus the relevant stabilizers are precisely binary \([[10,3]]\)
stabilizer spaces projecting onto every coordinate pair, modulo local
Clifford operations and coordinate permutations. Indeed the single-qubit
Hadamard and phase actions exchange and shear the two labels, generating
the full binary group on that pair. Stabilizer signs are immaterial
since any linear change of signs is realized by pairing with an
ambient vector, hence by Pauli conjugation.

The commuting Pauli generators for an isotropic row basis have
a joint positive eigenspace of dimension \(2^{10-7}\). Indeed in
the product of their seven positive eigenprojectors only the identity
term has nonzero trace. Full projection at every site excludes any
weight-one Pauli label in the symplectic orthogonal, so the quantum
distance is at least two.
If projections need not be onto, the same count gives
**29,545,493** classes, of which 28,999,009 are indecomposable.

## Returning to the binary coordinates

For any such list the sum of the products \(u_i v_i\) is linear,
since it vanishes at zero and has zero polar. One free linear term
can therefore enforce parity, including the sum of the other linear
terms. Each resulting bit has the determinant representation
\[
             u_i v_i+L_i=\det\begin{pmatrix}1&u_i\\v_i&L_i\end{pmatrix}.
\]
An affine position uses \(u_i=v_i=0\). The
[mixed prime classes](FIVE_FACTOR_CODES.md#direct-construction)
give \(c(n)/4\bmod 2\) on four-prime indices. Take two nonadjacent
fixed vertices in classes 3 and 1 modulo four respectively, and
two fresh moving vertices in class 3 per position. Prescribe the
cross entries by the displayed affine matrix. Each index is already
3 modulo four. Moving edges do not affect the matching parity
because both fixed vertices must match across.

Alternatively the [exact group construction](SEVEN_BIT_CODES.md#exact-groups-with-four-factors)
uses finite lists of column primes. For a bit \(b\) it gives rank
zero and two-primary Tate–Shafarevich group \(0\) for \(b=1\) or
\((\mathbb Z/2)^2\) for \(b=0\), again with four factors. Its ten
primes allow repeated twists. Thus distances of the **completed
classical words** pass to distances between lists of group types.
The isotropic space alone determines neither those distances nor
the affine terms. Quantum distance supplies no classical guarantee.

## Counting extensions versus counting spaces

For any such isotropic space \(S\), the quotient \(S^\perp/S\) is
symplectic of dimension six. Its Lagrangians correspond to all
self-dual extensions of \(S\). There are
\((2+1)(4+1)(8+1)=135\) by symplectic basis counting.
[Danielsen and Parker, Theorems 6, 11, 12 and Tables 1–2](https://arxiv.org/pdf/math/0504522#page=11)
give 3,990 length-ten self-dual classes, including 3,132 indecomposable.
Each has \({10\brack7}_2=6,347,715\) binary seven-subspaces, giving
25,327,382,850 presentations before any tests. Here \({a\brack b}_2\)
counts \(b\)-subspaces in dimension \(a\), obtained by counting
ordered bases. A graph with an isolated vertex has a deficient
coordinate projection already on the extension. Removing one such
vertex gives exactly the 675 classes of length nine, since isolated
vertices are unchanged by local complementation. This leaves 3,315
extension classes and 21,042,675,225 presentations, still requiring
the projection test on the restrictions.

The extension automorphism group acts on its restrictions. Taking
those orbits classifies flags \(S\subset L\), and different flags
can have equivalent \(S\). Even in a single extension, an equivalence
of two restrictions need not fix the extension. The factor 135
counts extensions of a **labelled** space and cannot simply divide a
count of flag orbits.

## Direct orbit count

Work in \(V=\mathbb F_2^d\), allowing the column spans to generate
a proper subspace. At each position the local group remembers exactly
the span of its two columns. For the unrestricted count the choices
are zero, a point or a plane. Each contributes zero wedge except a
plane, which contributes its unique nonzero basis wedge. Quotienting
by position permutations leaves a multiset. The orbits under
\(\mathrm{GL}(V)\) at each exact rank \(r\le d\) are independent
of \(d\), since every span isomorphism extends to the whole space.
Subtracting the results at \(d=6\) from those at \(d=7\) therefore
imposes full rank.

For \(g\in\mathrm{GL}(V)\) form the cycles \(C\) on planes. Write
\(j_C=|C|\), \(w_C\) for the sum of their wedges, and \(W\) for the
span of these sums, keeping only cycles of size at most ten.
A fixed multiset uses the same multiplicity throughout each cycle.
With \(t\) marking length and \(z\) marking the number of planes
of odd multiplicity, the fixed count is given through degree ten by
\[
  2^{-\dim W}\sum_{\chi\in W^*}
    \prod_C\frac{1+(-1)^{\chi(w_C)}(zt)^{j_C}}{1-t^{2j_C}}.
\]
Indeed the numerator selects the parity of each multiplicity, the
denominator supplies the remaining pairs, and averaging the sign
selects exactly zero wedge sum. For unrestricted projections multiply
also by \((1-t^j)^{-1}\) for each length-\(j\) cycle on the vectors
of \(V\), including zero. The checker uses a Walsh transform of the
list of cycle-sum frequencies separately for each length. At a given
character the signed sum and the number of cycles give the two
multiplicities of signs. Grouping identical profiles permits integer
polynomial arithmetic throughout.

Average the fixed counts over the group. Each orbit contributes one
by orbit-stabilizer. For length ten the intermediate counts are

| Ambient dimension | All projections onto | Arbitrary projections |
|---:|---:|---:|
| 6 | 7,088,206 | 20,614,389 |
| 7 | 24,481,785 | 50,159,882 |

### Checking the conjugacy classes

The checker generates direct sums of multiplication by \(T\) on
\(\mathbb F_2[T]/(f^e)\) with \(f\) monic irreducible other than
\(T\), using trial division. Distinct lists give nonconjugate
matrices. For each \(f\) the successive increases of
\(\dim\ker f(g)^i\), divided by \(\deg f\), count the \(f\)-blocks
of size at least \(i\). For completeness the checker sums the
calculated class sizes and requires the full group order.

For one \(f\) put \(q=2^{\deg f}\) and write \(m_e\) for the number
of blocks of exponent \(e\). The module endomorphism ring has size
\(q^a\), \(a=\sum_{e,b}m_e m_b\min(e,b)\), by counting possible
images of cyclic generators. Different primary parts admit no
nonzero maps between them. Reduction modulo \(f\) on the module
gives a block triangular map, since a shorter block maps into a
longer one by a multiple of \(f\). Its diagonal blocks are independent
uniform \(m_e\)-square matrices over the residue field. Invertibility
modulo \(f\) suffices for surjectivity on the module by successive
lifting until a power of \(f\) vanishes. Thus this primary part
contributes
\[
 q^{a-\sum_e m_e^2}\prod_e\prod_{i=0}^{m_e-1}(q^{m_e}-q^i)
\]
to the centralizer order. The group order divided by the product of
these orders is the required class size.

### Indecomposables

A split into complementary spans on disjoint positions is equivalent
to invariance of the row space under coordinate projection onto either
part. Such projections commute and are closed under intersections and
complements. The finest decomposition is therefore unique. Each factor
is isotropic and the projection condition, if imposed, is inherited.
In increasing length, remove all multisets of previously obtained
indecomposable orbits with the given length and rank. If \(c\) types
share length and rank, \(j\) copies have
\(\binom{c+j-1}{j}\) choices. This gives the indecomposable counts.
For unrestricted projections the counts at lengths seven, eight and
nine are \(59,2371,181039\) in rank seven, of which \(26,1767,167595\)
are indecomposable. These agree with [Cross and Vandeth, §8.1,
Tables 2–3](https://arxiv.org/pdf/2501.17447#page=12), whose
classification covers \(n<10\).

## Eleven and twelve planes, with and without marked slopes

**Theorem.** For full-span plane multisets of wedge sum zero in
dimension seven the unmarked orbit counts are **3,779,276,954** at
length eleven and **817,155,160,860** at length twelve. At length
twelve mark the [eleven affine slopes](AFFINE_SLICES.md)
\[
 A=\{1,2,4,8,16,32,64,15,51,85,106\}.
\]
The count up to linear changes preserving \(A\) as a set is then
**2,752,150,248,888,865,689,763,203**. These counts precede the
slice tests and the assignment of linear terms to the products.

The unmarked calculation simply keeps degrees through twelve in
the cycle product. Fixing the slopes changes the acting group from
\(\mathrm{GL}(7,2)\) to its subgroup preserving \(A\). Since the
seven basis vectors occur in \(A\), the checker enumerates their
ordered independent images in \(A\), requiring each additional
slope to land in \(A\) as soon as its image is determined. This
gives exactly 48 maps. To identify their conjugacy types, the checker
uses the successive nullities described above.

One cannot now remove all proper spans by subtracting a single
six-dimensional orbit count. Instead remove them **before**
averaging. For each conjugacy type \(\lambda\) in all dimensions
through seven let \(R_\lambda\) count all fixed twelve-plane
multisets with zero wedge sum, and \(F_\lambda\) those that span.
The cycle product gives \(R_\lambda\). The span is invariant, so
\[
 F_\lambda=R_\lambda-
 \sum_{\dim\mu<\dim\lambda} n_{\mu,\lambda} F_\mu ,
\]
where \(n_{\mu,\lambda}\) counts invariant subspaces of type \(\mu\).
The wedge sum computed in a subspace vanishes exactly when its
image in the ambient space vanishes.

To obtain \(n_{\mu,\lambda}\), divide the number of injective module
maps from type \(\mu\) to type \(\lambda\) by the automorphism order
of the source. Work independently on each primary part \(f\) and
write \(q=2^{\deg f}\). List source block exponents \(e_i\) in
decreasing order with \(i\) starting at zero. Write \(a_j\) for the
target exponents and \(b_i=\#\{j:a_j\ge e_i\}\). The number of
injections on this primary part is zero if any \(b_i\le i\), and
otherwise is
\[
 q^{\sum_{i,j}\min(e_i,a_j)}
 \prod_i(1-q^{i-b_i}).
\]
Indeed a nonzero kernel meets the subspace killed by \(f\), by taking
a last nonzero multiple by a power of \(f\). Under a uniform module
map, the generator of this subspace in block \(i\) maps uniformly
into the corresponding subspace on target blocks of length at
least \(e_i\). This follows by multiplying the random image of the
cyclic generator by \(f^{e_i-1}\). The choices for different source
blocks are independent. The allowed image spaces are nested and
increasing, so the first \(i\) independent images exclude exactly
\(q^i\) of the \(q^{b_i}\) choices. The same formula with identical
source and target gives the denominator.

Put \(u=T+1,\ v=T^2+T+1\), writing each module as the list of its
cyclic block moduli. The table shows the inputs to the final average.

| Moduli | Maps | Fixed full-span multisets per map |
|---|---:|---:|
| \(u,u,u,u,u,u,u\) | 1 | 132103211823823417172066176 |
| \(u,u,u,u^2,u^2\) | 6 | 19895244521104896 |
| \(u,u,u,v,v\) | 8 | 539947867 |
| \(u,u^2,u^2,u^2\) | 13 | 266974176722624 |
| \(u,u^2,v^2\) | 8 | 66695 |
| \(u^3,u^4\) | 12 | 16035632 |

Averaging with the full general linear group class sizes instead
recovers the unmarked twelve-plane result, checked independently of
the rank subtraction in that count.

## Labelled mass and replay

The number of labelled isotropic rank-seven spaces projecting onto
all ten coordinate pairs is \(3\,188\,141\,836\,028\,358\,249\,600\).
Dividing by \(6^{10}10!\) gives the mass
\(\sum 1/|\operatorname{Aut}(S)|=2410333122271/165888\) for the
binary local permutation action. The labelled flag count is 135 times
the labelled space count.

For the first calculation, the number of isotropic \(k\)-spaces in
a symplectic \(2n\)-space is
\[
 I(n,k)=\prod_{i=0}^{k-1}\frac{2^{2n-i}-2^i}{2^k-2^i}
\]
for \(0\le k\le n\), zero otherwise. Extend ordered isotropic bases
by a new vector orthogonal to the preceding ones and outside their span.
The indicator of surjectivity on a pair is one minus the sum of the
three line-containment indicators plus twice the zero indicator.
Restricting \(a\) specified positions to prescribed lines and \(b\)
others to zero gives an ambient radical of dimension \(a\). The count
there is
\[
 \sum_j {a\brack j}_2\,2^{(a-j)(k-j)} I(n-a-b,k-j)
\]
by choosing the intersection with the radical, the projected subspace
and its lift modulo the intersection. Sum with weights
\(\binom na\binom{n-a}b(-3)^a2^b\) for \(n=10,k=7\).

The checker also counts ordered plane lists by averaging the tenth
power of the signed sum of the individual wedges over all characters.
To require full span, subtract for every smaller rank \(i\) its
full-span count multiplied by \({d\brack i}_2\). Multiplying by
\(6^{10}\) supplies ordered local bases and dividing by
\(|\mathrm{GL}(7,2)|\) forgets the row basis. The counts agree.

Run the [integer checker](replay/check_stabilizer_orbits.py) from the
repository root with assertions enabled.

~~~sh
python3 research/combinatorics/replay/check_stabilizer_orbits.py
~~~

The internal run used Python 3.12.3 with its standard library. The
orbit calculation needs no downloaded representatives. The two
self-dual table entries used to compare extension counts are imported.
The computation counts geometries, without constructing representatives
or testing any distance bound on the affine completions.
