# Signed readings from the rank-zero system

Over \(\mathbb F_3\) a nonzero determinant of an alternating matrix
is always one. Its Pfaffian could be \(1\) or \(-1\). There is a place
in the [modular-symbol construction](ODD_PRIME_CODES.md) where the
sign is still available. Keep a cohomology class at a fixed odd set
of primes and localize it at the moving prime. The singular coordinate
at the distinguished fixed prime gives a squared cofactor up to units.

* [One localization](#one-localization) gives the uniform law on
  every labelled linear code over every odd prime field. The class
  and a scalar per coordinate are fixed before the prime moves.
* [Pairs and quadruples](#recovering-the-orientation) determine how
  much freedom a signed comparison can have on the entire prime set.
  Over a prime field even the vanishing data suffice up to a global
  scalar and one factor per vertex.
* [Two theta tests](#two-weight-three-halves-tests) separate a failure
  of support from a failure of sign. The [Fourier coefficient
  criterion](#a-single-coefficient-criterion) remains a sufficient
  condition. No form meeting it in odd characteristic is proved here.

## One localization

Use (1) of [Odd-prime codes](ODD_PRIME_CODES.md#a-determinant-identity-for-one-weight-two-form)
with all its hypotheses and choices. Thus \(k=\mathbb F_\ell\),
\(\ell>2\), \(E/\mathbb Q\) has good reduction at \(\ell\), full
\(\ell\)-adic image, no local \(\ell\)-torsion there and unit real
period ratio \(\delta_\varnothing\) after reduction. Write
\[
 \delta_U=\delta_\varnothing d_U\det A[U],\qquad
 d_U=\prod_{j\in U}d_j,\qquad
 \operatorname{loc}_i c_j=A_{ij}e_i+[i=j]f_i .
\]
Here \(A\) is alternating, \(e_i,f_i\) are dual generators of the
finite and transverse lines, and \(d_i=-\phi_i(e_i)\) in the singular
coordinate \(\bar f_i\). Keep the residue generators for the weights
fixed. We use [Kurihara–Sakamoto, §2.1, pp. 9–10](https://arxiv.org/pdf/2612.45776v1#page=9)
and [Theorem 3.1](https://arxiv.org/pdf/2612.45776v1#page=15) with
exponent one, including the normalization of the associated system.
Their local torsion multiplier is one here.

All vertices are the good nonidentity unipotent primes of the
determinant theorem, or a specified subset. Let
\(S=(s_1,\ldots,s_{2a+1})\) be fixed and increasing. Append \(r\notin S\)
last, put \(X_j=A_{jr}\), and set
\[
 w_{s_j}=(-1)^{j+1}\operatorname{Pf} A[S-\{s_j\}],\qquad
 b_S(r)=\operatorname{Pf} A[S,r]=w^{\mathsf T}X_S .
\]
The empty Pfaffian is one. For a distinguished \(i\in S\), evaluate
the \(C_i^*\) factor of \(\kappa_{S-\{i\},i}\) on \(\bar f_i\), where
\(C_i=H^1(\mathbb Q_i,E[\ell])/L_i\). Call the resulting class \(K_{S,i}\).
For \(r\notin S\) its localization is finite. Define
\[
                 H_{S,i}(r)=-[\operatorname{loc}_r K_{S,i}]_{e_r}.
\]
The minus sign uses a column at \(r\), whereas localization gives a row.

**Theorem (Signed localization).** For every such set and mark,
\[
 \begin{split}
 K_{S,i}&=\delta_\varnothing d_{S-\{i\}}w_i\sum_{j\in S}w_j c_j,\\
 H_{S,i}(r)&=\delta_\varnothing d_{S-\{i\}}w_i b_S(r),\\
 d_i d_r H_{S,i}(r)^2&=\delta_{S-\{i\}}\delta_{S\cup\{r\}} .
 \end{split}                                                        \tag{1}
\]
If \(w_i\ne0\), then
\[
             H_{S,i}(r)/\delta_{S-\{i\}}=b_S(r)/w_i .               \tag{2}
\]
In particular the denominator is a fixed unit. When \(w_i=0\) the
class itself vanishes, even if a different mark works.

**Proof.** In the basis of relaxed classes \(c_j\) the column of
singular coordinates is
\(\delta_\varnothing\operatorname{adj}(\operatorname{diag}(d_j)A[S])
\mathbf e_i\), by the [three recurrences and bordered determinant
argument](ODD_PRIME_CODES.md#a-determinant-identity-for-one-weight-two-form).
Here \(\mathbf e_i\) denotes a standard coordinate vector.
For an odd alternating matrix \(M=A[S]\) one has
\(\operatorname{adj}(M)=ww^{\mathsf T}\).
Indeed if its nullity exceeds one, all cofactors and all the \(w_j\)
vanish. Otherwise \(w\) spans its kernel by Pfaffian expansion.
Both the columns and transposed rows of the adjugate are in that
line, and a nonzero diagonal cofactor equals \(w_j^2\), fixing the
scalar. This includes \(M=(0)\). Row scaling multiplies column \(i\)
of the adjugate by \(d_{S-\{i\}}\), as is seen by deleting row \(i\).
This gives the first identity. Since \(A_{rj}=-X_j\), localization
gives the second. Apply the determinant formula at the two even sets
to get the third identity and (2). \(\square\)

For example, on \(S=(1,2,3)\), \(w=(A_{23},-A_{13},A_{12})\).
If \(A_{23}=1,\ A_{13}=-1,\ A_{12}=0\), marking 1 in (2) reads
\(X_1+X_2\). At three the inputs \((1,0)\) and \((-1,0)\) give
opposite readings with identical squares. Marking 3 kills the class.

**Corollary (Codes from a single class per coordinate).** For each
odd \(\ell\) take the [one curve specified for that alphabet](ODD_PRIME_CODES.md#curves-for-every-odd-prime)
and a single system of Theorem 3.1. Use the fixed residue labelling
of the [cyclic twist graph](ODD_PRIME_CODES.md#uniformity-and-the-scalar-choice).
One pool realizes all labelled linear codes through dimension \(h\)
by one \(H_{S,i}\) times a fixed unit per coordinate, with no
restriction on the moving column. A dimension-\(b\) code gives
each word relative natural density \(\ell^{-b}\) in the prime set
after omitting the fixed pool. Require even an identically zero
coordinate to be a reading. For \(h\ge2\) the minimum pool is
\(m(h,\ell)\), the size of a smallest strong blocking set in
\(\mathrm{PG}(h-1,\ell)\), and \(|S|+1\le 2h\) suffices there.
For \(h=1\) the minimum is three.

**Proof.** Every nonzero cofactor row has a mark with \(w_i\ne0\).
Use (1) to rescale it once. The [scalar-cost construction](ODD_PRIME_CODES.md#one-moving-vertex-and-the-price-of-a-scalar)
supplies representatives of every required nonzero line for
\(h\ge2\). For zero take two of its nonadjacent basis vertices
and any third vertex, marking the third. The complementary
two-Pfaffian vanishes. This works even for \(h=2,\ell=3\),
where the four projective points give a pool of four. The extra
vertex in the unmarked model was needed only for zero. Uniformity
follows by counting the fibres of the linear map on the uniform
column. Conversely a nonzero localization row is a multiple of
the corresponding cofactor row. The strong blocking set lower
bound uses only the required nonzero lines, so killing a row by
the mark cannot reduce it. For \(h=1\) a singleton gives any
nonzero multiple of one input. Fewer than three vertices allow
only singletons, none identically zero, and three nonadjacent
vertices suffice. \(\square\)

This is one unramified evaluation in cohomology. The construction
does not compute it by one Fourier coefficient or by one scalar
Kurihara number. In particular evaluating the class requires more
data than the associated scalar at its index.

### Basis changes and the comparison at 27

Under \(e_j\mapsto t_j e_j,\ f_j\mapsto t_j^{-1}f_j\), set
\(T=\operatorname{diag}(t_j)\). The new classes are \(t_j^{-1}c_j\).
Hence
\[
 A\mapsto T^{-1}AT^{-1},\quad d_j\mapsto t_j^2d_j,\quad
 b_S(r)\mapsto b_S(r)/(t_r\prod_{j\in S}t_j),\quad
 H_{S,i}(r)\mapsto H_{S,i}(r)/(t_i t_r).
\]
The last formula also follows by evaluating the dual factor on
\(t_i^{-1}\bar f_i\) and changing the output coordinate. Permuting
\(S\) multiplies \(w_i\) and \(b_S\) by the same permutation sign
with labels retained. In (2) their orientation cancels. No square
root of an individual \(d_i\) is required. Dividing by the period
and the \(d_j\) in the determinant formula gives only a square.

In the [conductor-27 comparison, (4) and (18)–(20)](../arithmetic/HECKE_THETA_HIGHER_RANK.md#a-pfaffian-at-arbitrary-mixed-nullity),
the factor \((-1)^{\binom{\rho}{2}}\) for class rank \(\rho\)
puts the cross-block Pfaffian in determinant order. The unit
\(u=\det(P_{\rm cl})\det(B_{\rm cl})/(2^{\rho+1}(h_K/3^{v_3(h_K)}))\)
changes by the same two basis determinants as the polynomial
Pfaffian. That cancellation is the transferable principle.
There the proposed digit is a coefficient of a polynomial Pfaffian
after subtracting a Cohen-series term and dividing by \(3^{\rho+1}\).
Both the bases and the class rank belong to a single quadratic field.
Here the orientation must agree on overlapping subsets of primes.
The dual line at the mark and the finite line at the moving prime
supply the two remaining factors in (1). Neither the conjecture
at 27 nor the order formula there identifies these lines.

## Recovering the orientation

How much of \(A\) could be recovered even without the classes?
For a finite dense skew matrix in characteristic different from
two, [Boussaïri–Chergui, Theorem 7](https://arxiv.org/pdf/1403.0095#page=4)
uses HL-indecomposability and equality of principal minors through
order four to obtain diagonal sign conjugacy up to transpose.
Their example immediately afterwards shows the problem with zeros.
Our matrix has many zeros, but on the *whole prime set* it has this
extension property. For every finite list of vertices any prescribed
new column on the list occurs up to a common unit at infinitely many
other vertices. This follows from the projective law including zero.

**Theorem (Orientation from vanishing).** Suppose \(A\) is alternating
over \(k=\mathbb F_\ell\) for an odd prime \(\ell\), with the extension
property. Let \(B\) be alternating on the same vertices. The following
tests are necessary and sufficient for
\[
                 B_{ij}=c\,t_i t_j A_{ij},\qquad c,t_i\in k^\times . \tag{3}
\]

1. The zero entries agree.
2. On any four distinct vertices where the Pfaffian of \(A\) vanishes,
   the Pfaffian of \(B\) vanishes.

At three, test 2 can be confined to quadruples with a missing edge.
If in addition all squared entries agree, (3) can be written
\(B=\epsilon DAD\) with \(\epsilon=\pm1\) and \(D\) diagonal in
signs.

**Proof.** Necessity follows by scaling the matching expansion.
For sufficiency, take distinct \(i,j\) with \(A_{ij}=0\).
For a common neighbour \(x\) the ratio \(B_{ix}/B_{jx}\) depends
only on \(s=A_{ix}/A_{jx}\). Indeed two such columns with the same
ratio give a vanishing four-Pfaffian on \(i,j,x,y\), and the same
holds for \(B\). Call this function \(F_{ij}(s)\) on \(k^\times\).
Every ratio occurs. For three pairwise nonadjacent rows \(i,j,l\),
prescribe a column with successive ratios \(s,t\). Then
\[
                F_{ij}(s)F_{jl}(t)=F_{il}(st).
\]
Dividing by the identity at \(s=t=1\) and setting one argument
at a time to one shows that \(F_{ij}/F_{ij}(1)\) is a common
multiplicative function \(f\) on this triple. It is the same on
all ordered nonedges. Given two nonedges, add two fresh vertices
nonadjacent to each other and all their endpoints. Independent
triples connect each nonedge to the fresh pair, in either order.

Write \(R_{ix}=B_{ix}/f(A_{ix})\) on directed edges.
For nonadjacent rows \(i,j\) the quotient \(R_{ix}/R_{jx}\)
is constant over common neighbours. For arbitrary distinct rows
and two common neighbours \(x,y\), add a fresh row nonadjacent to
both rows and adjacent to \(x,y\). Comparing through that row gives
the same constancy. The constants multiply transitively by taking
a common neighbour of any three rows. Thus \(R_{ix}=t_i m_x\)
on every edge, by fixing one reference row and then one incident
row per column. Skew symmetry gives
\(m_i/t_i=-f(-1)m_x/t_x\). A triangle forces \(f(-1)=-1\)
and connectivity makes \(m_x/t_x\) a single constant \(c\).

At three this already gives \(f=\mathrm{id}\). In general extend
\(f\) by \(f(0)=0\). Four vertices can realize the three unsigned
matching products \(a,a+b,b\) up to one common factor. Prescribe
successive columns of a matrix with upper entries
\((a,a+b,b,1,1,1)\) in lexicographic order, rescaling each new
vertex as needed, and accounting for earlier scalings in the next
prescription. The Pfaffian vanishes. Test 2 and multiplicativity now
give \(f(a+b)=f(a)+f(b)\). Since \(f(1)=1\) and the field is prime,
\(f\) is the identity. Finally, equality of squares gives
\((ct_it_x)^2=1\) on every edge. A common neighbour shows that
all \(t_i/t_j\) are signs. Absorb the square of a reference
\(t_j\) into \(c\) to obtain the last assertion. \(\square\)

Consequently vanishing of the two- and four-prime sums determines
the simultaneous Pfaffians up to \(c^{|U|/2}\prod_{i\in U}t_i\).
With the pair squares normalized, the remaining sign choices are
exact. Specifying signs on a spanning tree fixes the vertex signs
up to simultaneous reversal once the global sign is known.
A triangle product in prescribed directions fixes that last sign,
since the vertex signs cancel. All those changes preserve every
principal determinant. A finite pool in isolation need not have this
rigidity. The proof uses extra vertices, and an individual determinant
still gives no preferred root.

## Two weight-three-halves tests

Take \(E=11\mathrm a1\) and \(\ell=3\). Compare signed coefficients
\(a(n)\) and \(b(n)\) of the following two forms.

* For conductor 11 take [Conrey–Farmer–Keating–Rubinstein–Snaith,
  (5.3.15)–(5.3.18)](https://arxiv.org/pdf/math/0206018v3#page=62),
  with the convention there for the form of Rodríguez Villegas. Count half the
  representations by \(x^2+11y^2+11z^2\) with \(x\equiv y\bmod2\),
  less half those by \((x^2+11y^2+33z^2)/3\) with
  \(x\equiv y\bmod3,\ y\equiv z\bmod2\). Thus \(a(3)=-1\).
* For conductor 27 take \(b(n)=\mathfrak c_n\) in the
  [arithmetic note](../arithmetic/HECKE_THETA_TATE.md), the half
  difference for [Pacetti–Tornaría, §2.1 and Table 1](../arithmetic/sources/pacetti-tornaria-composite-levels.pdf#page=3).
  Thus \(b(7)=-1\).

For clarity both are holomorphic of weight \(3/2\) with the same
theta multiplier on the common level. Substituting \(x=2u+y\) in
the first count and \(x=3u+y,\ y=2v+z\) in the second gives the
first two matrices below. The last two are for conductor 27.
For \(Q(v)=v^{\mathsf T}Mv\) these are
\[
 \begin{pmatrix}4&2&0\\2&12&0\\0&0&11\end{pmatrix},
 \quad\begin{pmatrix}3&2&1\\2&16&8\\1&8&15\end{pmatrix},
 \quad\begin{pmatrix}4&0&-2\\0&27&0\\-2&0&28\end{pmatrix},
 \quad\begin{pmatrix}7&2&1\\2&16&8\\1&8&31\end{pmatrix}.
\]
For \(N=44,44,108,108\) respectively, each is positive definite
with determinant \((N/2)^2\) and \((N/2)M^{-1}\) even integral.
Adjoining one square gives even Gram matrix \(2M\oplus(2)\)
of square determinant and level dividing \(N\). By [Gangl,
Remark 7.10 and Theorem 7.17](../arithmetic/sources/gangl-modular-forms-lecture7.pdf),
multiplication by the usual unary theta gives weight two with
trivial character. Cancelling gives the cube of the theta
multiplier. At cusps the ternary sums are \(O(y^{-3/2})\)
as \(y\downarrow0\) by comparison with a product of Gaussian sums,
so slashing gives bounded expansions. No central-value comparison
is needed for the following obstructions. All cross indices \(n=pr\)
are squarefree, \(n\equiv7\bmod12\), with \((-n/11)=-1\).

### Failure of support in one Frobenius class

**Proposition (Pencil obstruction).** No fixed combination
\(\alpha a(n)+\beta b(n)\) can have the support of the two-prime
[Kurihara numbers](ODD_PRIME_CODES.md#a-determinant-identity-for-one-weight-two-form) on the following rectangle.
Here support means nonvanishing after reduction at three. Allow
coefficients and arbitrary nonzero row and column factors in any
finite extension of \(\mathbb Q_3\) provided the scaled entries
are integral. All five primes can belong to one conjugacy class
in the cyclic twist construction.

With rows \(67,103\) and columns \(757,1321,1609\) the
[exact computation](#replay) gives
\[
 (\delta_{pr})=\begin{pmatrix}2&2&1\\0&1&2\end{pmatrix},\qquad
 (a(pr))=\begin{pmatrix}0&21&2\\12&-2&8\end{pmatrix},\qquad
 (b(pr))=\begin{pmatrix}7&13&3\\-13&-1&-1\end{pmatrix}.           \tag{4}
\]

**Proof.** Discard the zero combination. Absorb a common scalar
into the row factors to make \(\alpha,\beta\) integral with at
least one unit. Let \(v_1,v_2\) be the row valuations. If \(\beta\)
is a unit, both entries of column one are units before scaling,
so \(v_2>v_1\). In column two the top is a unit and the bottom
integral, making two nonzero reductions impossible. If \(\beta\)
is a nonunit, column three consists of units and forces \(v_1=v_2\).
In column two the top reduces to zero and the bottom is a unit,
again impossible.

To check the prime class let \(K=\mathbb Q(E[3])\). It contains
\(\mu_3\) and \(\sqrt[3]{11}\). Indeed, for the four roots of
\(3x^4-4x^3-60x^2-237x-21\), the three-division polynomial, the
three values \(Y=x_1x_2+x_3x_4\) over pair partitions satisfy
\((3Y+20)^3=11^5\) by expansion. Hence \((3Y+20)^2/11^3\)
is a cube root of 11. Thus \(D=K(\sqrt[3]3)\).
At each prime in (4), 3 is a cube and the action on \(E[3]\)
is nonidentity unipotent. Each Frobenius fixes all cube roots of 3.
The projections to \(\mathrm{GL}_2(\mathbb F_3)\) are conjugate.
Lift a conjugator to \(D\). After conjugation the two actions agree
on \(K\) and fix all cube roots of 3, hence agree on \(D\).
This gives one positive-density class containing the five primes.
\(\square\)

### A sign failure with four nonzero entries

**Proposition (Rectangle obstruction).** On all nonidentity
unipotent primes the conductor-11 form fails a signed comparison
even on a rectangle where all four cross entries have the correct
support. No fixed row factors and common column factors repair it.

**Proof.** Take fixed rows \(i,j=103,643\) and moving primes
\(r,s=97,709\). The [replay](#replay) gives
\[
 (\delta_{\rm cross})=\begin{pmatrix}1&2\\1&2\end{pmatrix},
 \quad (a_{\rm cross})=\begin{pmatrix}4&-16\\-19&-13\end{pmatrix},
 \qquad \delta_{ij}=0,\quad\delta_{ijrs}=0 .
\]
Thus \(A_{ij}=0\). The four-Pfaffian is the negative of the
determinant of the cross matrix in the order \(i,j,r,s\).
It vanishes, forcing rank one. The theta determinant is
\(-356\not\equiv0\bmod3\). All entries are units. Even allowing
nonunit scalings as in (4), survival of every entry forces each
row-column product to be a unit, so the determinant remains a unit.
Equivalently the two products along the diagonals must agree and
here are opposite. For the increasing pair convention the change
to rows first reverses one whole column, preserving the obstruction.
\(\square\)

This second test uses the wider domain of the simultaneous
determinant theorem. It does not assert a common cyclic twist
subclass for its four primes. Both examples concern a specified
comparison on a specified domain. They leave open other forms,
other prime sets, discarding finitely many primes, different fixed
multipliers and constructions independent of this graph. They do
not test the conjectural corrected digit at 27.

### Replay

Run from the root with SageMath 10.9 (PARI 2.17.3), GCC 13.3.0
and assertions enabled.

    OMP_NUM_THREADS=5 sage -python research/combinatorics/replay/check_odd_orientation.py

The [driver](replay/check_odd_orientation.py) verifies the prime
and group conditions and the generators
\(2,5,5,11,2,2,13,7\) for \(67,97,103,643,709,757,1321,1609\)
respectively. It checks the Gram data, counts positive norms by
PARI qfrep (opposite vectors once), and checks the initial signs.
It sums the weighted symbols by the [continued fraction method](ODD_PRIME_CODES.md#a-ternary-computation),
comparing every unit fraction for \(67\cdot757\) against Sage.
For the quadruple it compiles the [integer loop](replay/odd_four.cpp)
in a temporary directory, passing in the same edge and weight tables.
The modulus is \(4554767017\), larger than \(2^{32}\).
Evenness allows doubling the sum over \(1\le a\le(n-1)/2\).
There are \(439586816=\tfrac12\prod_{p\mid n}2(p-1)/3\)
nonzero-weight terms. Each contributes at most 32 with residues in
\(\{0,1,2\}\), so unsigned 64-bit accumulation is exact.
The half sum is \(2306082789\), zero modulo three. This is an
internal finite replay.

## A single-coefficient criterion

Let a proposed half-integral-weight form give \(C_U\in k\) at
each nonempty even subset of one ordered prime set with the
extension and projective density laws above. For example take
\[
 C_U=\overline{\nu_U\,a_g(\tau\prod_{j\in U}j)}
\]
at a specified place, with fixed squarefree \(\tau\) coprime to
the primes. Require integrality before reduction. Specify all
normalizations in advance, with no use of output values. For a
fixed odd \(S\) and moving \(r>\max S\) require
\(\nu_{S\cup\{r\}}=\alpha_S\beta_r\) with one common moving factor.
One can also take \(\beta_r=1\). Put \(C_\varnothing=1\) by
convention. Define \(B_{ij}=C_{\{i,j\}}\) for \(i<j\) and extend
by alternation.

**Proposition (Coefficient comparison and uniformity).** The following
two conditions are equivalent to \(C_U=c^{|U|/2}(\prod_{i\in U}t_i)
\operatorname{Pf} A[U]\) for all even \(U\), with fixed nonzero
\(c,t_i\).

* Check the two orientation tests on \(B\) above. This uses
  \(\delta_{ij}\) and \(\delta_{ijkl}\) only for their zeros.
* For every \(u_1<\cdots<u_{2m}\) with \(m\ge2\) require
  \[
    C_U=\sum_{j=1}^{2m-1}(-1)^{j+1}B_{u_j,u_{2m}}
                      C_{U-\{u_j,u_{2m}\}} .                       \tag{5}
  \]

For uniformity on every fixed finite pool it then suffices that
on each nonzero projective column event the first nonzero pair
reading in the pool be equidistributed on \(k^\times\). This
balance is also necessary for the uniform law on the whole column
of pair readings. Under these hypotheses one coefficient per
coordinate, with fixed coordinate units, realizes all labelled
linear codes with their uniform laws.

**Proof.** The first test gives (3). The second is exactly expansion
at the last index, hence inductively \(C_U=\operatorname{Pf} B[U]\)
including singular sets. Conversely (3) and matching expansion give
both conditions. For a fixed pool \(F\), the moving column of \(B\)
is \(c t_r\operatorname{diag}(t_i)_{i\in F}X_F\).
The diagonal permutes projective points, each still of mass
\((\ell-1)\ell^{-|F|}\), with zero of mass \(\ell^{-|F|}\).
On each line the first nonzero entry distinguishes the \(\ell-1\)
vectors, proving the balance assertion. Now
\(C_{S\cup\{r\}}=c^{(|S|+1)/2}(\prod_{i\in S}t_i)t_r b_S(r)\).
The fixed factors can be absorbed in coordinate units. The column
\(t_r X_F\) is uniform by the same invertible linear change.
Use the scalar-cost construction on \(A\). Excluding primes up
to the largest fixed prime changes no density. \(\square\)

The balance condition has content. Rescale each new vertex in
increasing order so its first nonzero entry against earlier
vertices is always one, if it has such an entry. This preserves
(3) and (5) with the induced Pfaffians. On the first singleton
pool a nonzero entry is now constant. In contrast, the independent
residue label used for (1) ensures balance for every initial
segment and hence uniformity on every finite pool.

A weaker target for one chosen pool is to compare only its required
rows to (2) up to fixed units, with the same moving normalization
and the labelled \(e_r\), and to realize one zero coordinate.
For a nonzero row the quotient of the proposed reading by (2)
must be constant wherever (2) is nonzero and the zero sets must
coincide. With arbitrary row and column units allowed, there is
an equivalent test before fixing the moving normalization. On the
bipartite support graph put the quotient on each edge. The products
on alternate edges of every finite cycle must agree. Necessity
follows by cancellation. For sufficiency propagate factors along
a spanning tree of each component, starting with factor one at
one vertex. The cycle condition gives every remaining edge. A
factor thus inferred from the readings still needs an independent
prescription or a proof of balance to yield a single-coefficient
law. In particular squaring these comparisons removes precisely
the sign test on a nonzero rectangle at three.

### If a common moving unit is free

There is a distinction between an intrinsic sign law and existence
with a freely chosen common moving factor. In the latter model
**the orientation tests and (5) alone suffice**. Fix the candidate
and its normalized coefficients first. Choose a generator \(g_0\)
of \(k^\times\). For Lebesgue-almost every fixed pair
\((u,v)\in[0,1)^2\), multiply each moving reading by
\[
           \eta_r=g_0^{\lfloor(\ell-1)\{ru+v\}\rfloor},
\]
where braces denote fractional part. The same choice works
simultaneously for all pools and codes. It uses no information
about the coefficient being read. It can even be incorporated
in a consistent system on even sets by multiplying \(C_U\) by
\(\prod_{j\in U}\eta_j\), since the extra fixed factors can be
absorbed in coordinate units.

Indeed, the \(\eta_r\) are pairwise independent uniform units in
the parameter space. For \(r\ne s\), the variable \(\{ru+v\}\)
is uniform independently of \(u\) by translation in \(v\).
The difference modulo one is \(\{(s-r)u\}\), also uniform, so
the two fractional parts are independent. Fix a pool and a
nonzero projective event before introducing the multiplier.
Enumerate its primes in increasing order. For any prescribed
unit, the count among the first \(N\) for which the rescaled
first nonzero entry equals that unit has expectation
\(N/(\ell-1)\) and variance at most \(N\), whatever the original
entries. The measure of a frequency error greater than
\(\varepsilon\) at \(N=j^2\) is at most \(1/(\varepsilon^2j^2)\).
Summing the tail gives convergence almost everywhere along
squares for all positive rational tolerances, and the intervening
gaps are \(o(j^2)\). Intersect the countably many full-measure
sets for pools, events and units. This proves balance in relative
natural density with a single fixed multiplier rule.

This existence argument selects no particular computable pair
and supplies no equidistribution for the original coefficients.
It cannot fix a wrong zero or an inconsistent cycle product.
