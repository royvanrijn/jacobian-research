# Sharing vectors between scaled E8 lattices

A shell vector belongs to \(p\) blocks of a four-parameter cover, counting
multiplicity. Sometimes a second vector belongs to **exactly those same
blocks**. Then no choice of block weights can give the two vectors
different multiplicities. We use these coincidences in several covers
to force equality on the entire shell.

* J1 uses at most **four** small covers. Even independent choices of
  block weights must recover the uniform shell if their vector
  multiplicities agree across the covers and total mass is fixed.
* J2 counts all coincidences on Gaussian lines, including the ones
  beyond the four unit multiples. J3 gives a degree-fourteen pair
  measurement with both angles and the branch type specified.
  J5 determines exactly which types can occur on repeated balanced
  pairs in the full Gaussian family. At inner product \(+p\) only
  type one occurs, even though both types have equally many eligible
  first vectors.
* J4 extends the weighted compatibility theorem to almost every
  basis adapted to a fixed splitting. It does not impose agreement
  of vector multiplicities across bases.

Use the [covers, blocks and normalizations of P1–P6](LEHMER_E8_PAIRS.md)
and the [splittings and labels of E1–E3](LEHMER_E8_INCIDENCES.md).
Write \(L=E_8,\ Q(x)=(x,x)/2,\ X_p=\{x\in L:Q(x)=p\}\).
The main case is \(p\equiv-1\bmod12\), necessary for a prime zero
on the remaining progression by P1–P3. The starting point is
[Davidson, Proposition 8 and Proposition 9, (7.3)](https://hexagonmath.org/pdf/2612.10147v1).
His equalities sum one mark on vectors. Here we compare the **individual
rows** of the vector versus block incidence matrices. On a given
nonsingular class modulo two the projective reductions are the binary
ovoids described by [Moorhouse, §2](https://ericmoorhouse.org/pub/deinze.pdf#page=2).
Indeed in each generator there is exactly one antipodal pair of that
class by [the root labelling in P4](LEHMER_E8_PAIRS.md#which-moments-can-move-independently). Comparisons between classes are crucial below.

## A bounded collection of small covers

**Theorem J1 (Rigidity of common multiplicities).**
Let \(p\equiv-1\bmod12\) be prime. There exist at most four unshifted
four-parameter covers \(\mathcal F_0\) with \(C=J\), each adapted
to a splitting in E3, with the following property. Put arbitrary
real weights on their block occurrences, separately in each cover.
If the functions
\[
             v_{\mathcal F}(x)=\frac1p
               \sum_{W\in\mathcal F:\ \bar x\in W}w_{\mathcal F,W}
             \qquad(x\in X_p)
\]
agree, their common value is constant. Preserving the total block
mass \(p^4+p\) in each cover makes it one. Hence a common weighted spherical
8-design with this mass exists exactly when \(\tau(p)=0\).

In fact form a graph on \(X_p\) joining vectors whose rows agree
in **at least one** of these covers. We prove that it is connected.
Every edge is inside a scaled root system, so this also proves
connectivity using only pairs whose inner product is divisible by
\(p\). Even the real orthogonality graph is connected. In a block
two nonorthogonal roots have a common orthogonal root since each
has 126 orthogonal partners among 240 by P1.

### Making two vectors occur together every time

Let \(K\) be skew-adjoint on each four-dimensional summand modulo \(p\),
with \(K^2=-d\) where \(d=1\) or \(3\). Then \(-d\) is nonsquare
by the absence of elements of order four or three, respectively.
A square root of \(-3\) would split \(t^2+t+1\).
Write \(d=\lambda^2\) over the field, possible since \(-1\) is
nonsquare. In each summand choose two different \(K\)-stable
singular planes that complement one another. Indeed any nonzero
singular vector spans such a plane with its \(K\)-image. Two
different planes are disjoint off zero by irreducibility, and a
split four-space has singular vectors outside a given plane.
On the first plane give \(K\) the matrix \(\lambda J\) by choosing
a cyclic basis with the appropriate scale and sign. On the dual
plane the negative transpose is again \(\lambda J\).

In these adapted coordinates every graph in \(\mathcal F_0\) for
\(C=J\) is stable under \(K\), since all four matrix blocks commute
with \(J\). The vertical is stable too. Thus if \(x,y\in X_p\)
and \(\bar y=(a+bK)\bar x\) for scalars \(a,b\) not both zero,
the rows agree. The operator is invertible, with inverse in the
same field. It need only be defined on the reduction. This will
allow rational rotations acting on the two summands separately.

### Four covers and their moves

Identify each standard summand with the quaternions on \(1,i,j,k\).
Write \(D=D_4,\ h=(1+i+j+k)/2\). Left multiplication by \(h\) is
orthogonal, preserves \(D\) by integrality and the coordinate sum,
and cycles the nonzero classes of \(D^*/D\) via
\(1\mapsto h\mapsto h-1\mapsto-1\).
The first two covers use the moves
\[
                      (h,h),\qquad (h,\bar h).
\]
Indeed \(2h-1=i+j+k\) acts by a skew operator of square \(-3\),
and the conjugate gives its negative. Use \(d=3\) with the two
choices of signs across the summands. The first move preserves
all of \(L\) by diagonal glue. For the second we only need inputs
in \(D\oplus D\). On that sublattice the two successive moves act
by \((h^2,1)\). Their inverses use the same covers. Thus we can
apply either \((h^2,1)\) or \((h^{-2},1)\) to any shell vector in
\(D\oplus D\). These maps realize both three-cycles of the first
glue group. All intermediate vectors stay in the shell.

For the other two covers put \(I\) equal to left multiplication by
\(i\) on both sides. This is a skew signed permutation preserving
\(L\), with \(d=1\). Denote reflection in a root \(r\) by \(s_r\).
Use the moves \(A^{-1}IA,B^{-1}IB\), where
\[
\begin{aligned}
 A&=s_a,& 2a&=(-1,1,-1,1,-1,1,1,-1),\\
 B&=s_c s_b,& 2b&=(0,0,0,0,0,-2,-2,0),\\
 &&2c&=(-1,1,1,-1,-1,-1,-1,-1).
\end{aligned}
\]
Transport the \(I\)-adapted coordinates and splitting by \(A^{-1}\)
or \(B^{-1}\). In particular all four choices are fixed before
assigning weights. The hyperbolic planes chosen for each skew
operator may be arbitrary as above.

The three global moves \((h,h),A^{-1}IA,B^{-1}IB\) generate a
group containing the even Weyl group. Here is a short finite
certificate of the inclusion. Use the eight roots
\[
 r_1=(1,-1,-1,-1,-1,-1,-1,1)/2,\qquad
 r_2=e_1+e_2,\qquad r_j=e_{j-1}-e_{j-2}\quad(3\le j\le8).
\]
Their reflections generate the Weyl group. Indeed the last seven
give permutations and even sign changes of the first seven
coordinates. These carry \(r_1\) and its negative to all half-integral
roots. Reflecting two half-integral roots differing in two signs
gives their difference, supplying every integral root. Even words
are generated by the seven products \(s_{r_j}s_{r_1}\) for
\(2\le j\le8\) by insertion of \(s_{r_1}^2\).

The [checker](check_lehmer_e8_sharing.py) works with permutations
of the 240 roots, a faithful action since the roots span. Starting
with the three global moves and base \(r_1\), enumerate the orbit
and store a transport \(t_x\) from the base to each point \(x\).
For each target product \(g\) replace it by \(t_{g r_1}^{-1}g\).
For the next base \(r_2\) take as moves at most the first 79 distinct
nonidentity elements \(t_{u x}^{-1}u t_x\) for current moves \(u\)
and orbit points \(x\). These fix the previous base and belong
to the generated group. Repeat with successive roots. The orbit
sizes are \(240,126,32,6,5,4,3\) before the move list empties.
All seven targets reduce to the identity permutation on every
root. Thus they are products of the original moves and inverses.
Discarding extra stabilizer elements is harmless for this positive
membership check.

Consequently every component is invariant under the even Weyl
group. This group can carry any splitting to the standard one by
E3, since a root reflection preserving the standard splitting can
correct the parity.

### Reaching a pure vector

Here is the arithmetic needed to show that those moves suffice.
Choose \(y\in X_p\) supported on the first summand by the four-square
count in E3. For any \(x\in X_p\) there is a rational isometry \(g\)
taking \(x\) to \(y\) and preserving \(L[1/2]\).

For the proof first take a rational proper isometry \(g_0\) with
trivial spinor norm doing this. For \(x\ne y\) use reflection in
\(x-y\), followed by reflection in a vector of half-norm \(Q(x-y)\)
in the last four coordinates, again by four squares. For \(x=y\)
use the identity. We use the product of half-norms formula and
the characterization of the spin image in
[Schulze-Pillot, §9.2, Definition 9.9 and Lemma 9.10](https://www.math.uni-sb.de/ag/schulze/rsp_lecturenotes_quadraticforms.pdf#page=133).
An even product lifts exactly when this product is square, by
rescaling the Clifford product to norm one.

At every odd prime \(\ell\) there is such an isometry \(g_\ell\)
integral on \(L_\ell\). For \(\ell\ne p\), at least one of
\(Q(x\pm y)\) is a unit since their sum is \(4p\).
Use the corresponding reflection and, if needed, central negation.
At \(p\) use \(x-y\) if its half-norm is a unit. Otherwise
\(\bar x,\bar y\) are nonzero and perpendicular. Choose a vector
pairing nontrivially with both modulo \(p\) and add a multiple of
\(\bar x\) to make it singular without changing either pairing.
It lifts to a vector \(z\) of half-norm \(p\) by successive correction
using a unit derivative. Reflections in \(x-z,z-y\) now suffice.
All reflection norms here are units, including for central negation
written in the coordinate axes. Correct determinant and spinor norm
by one or two last-summand unit reflections fixing \(y\). Any unit
is represented there by lifting a nonsingular solution modulo \(\ell\),
since two squares represent every nonzero residue by the sizes of
the sets of squares and translated negative squares.

The corrections \(g_\ell g_0^{-1}\) fixing \(y\) lift to the spin
group of \(y^\perp\). Indeed the spinor norm restricts by the same
reflection formula on this orthogonal summand. Take identity
corrections wherever \(g_0\) is already integral. The complement
has rank seven and is isotropic over \(\mathbb Q_2\). In the ambient
space take \((\sqrt{-7},1,\ldots,1)\) and its image by simultaneous
quarter-turns. These span a totally singular plane meeting the
complement nontrivially, since \(-7\equiv1\bmod8\) is a dyadic
square and \(-1\) is not. Apply
[Kneser, *Starke Approximation in algebraischen Gruppen I*, Satz 2, p. 191](https://gdz.sub.uni-goettingen.de/download/pdf/PPN243919689_0218/PPN243919689_0218.pdf#page=196)
to this simply connected group of type \(B_3\), noncompact at two.
In the formulation of [Schulze-Pillot, Theorem 9.15 and Remark 9.16](https://www.math.uni-sb.de/ag/schulze/rsp_lecturenotes_quadraticforms.pdf#page=134),
take \(S=\{\infty,2\}\). Approximate the corrections by one rational
spin element so that its image composed with \(g_0\) preserves
\(L_\ell\) at every odd prime. This is open in the restricted product,
since outside finitely many places \(L_\ell\) splits off the line
of \(y\) integrally and we take the integral stabilizer on the
complement. This gives \(g\).

### Passing through lattices containing the same vector

Connect \(L\) to \(M=g^{-1}L\) through even unimodular lattices
containing \(x\). Their discrepancies are all at two. At a current
lattice \(N\ne M\), choose \(m\in M\setminus N\) with \(w=2m\in N\)
by taking an element of order two modulo \(M\cap N\). Use
\[
 N'=\{z\in N:(z,w)\equiv0\bmod2\}+\mathbb Zm .
\]
The displayed sublattice of \(N\) has index two by unimodularity.
Adjoining \(m\) doubles it and preserves evenness and integrality,
so \(N'\) is again even unimodular. The intersection with \(M\)
grows from \(N\cap M\) by adjoining \(m\), so this terminates.
All lattices contain \(x\), and are isometric to \(L\) by the
rank-eight uniqueness used in P1. If the number of steps is odd,
append \(g^{-1}s_{2e_8}L\), where the reflection changes the last
sign. The intersection of \(L\) and its reflected copy is the
integral even-sum lattice of index two in each. The new endpoint
still admits an identification taking \(x\) to \(y\).

Consider two successive steps with middle lattice \(N\). Each
outer lattice is described as above by a nonzero singular direction
\(u\in N/2N\), with representative \(2m\) for a vector in that outer
lattice. Indeed either way across an index-two intersection,
twice an outside vector lies in the intersection and its pairing
kernel modulo two is exactly the intersection. The direction
determines the neighbor. Two choices of \(m\) differing by an
element of \(N\) differ by an element of that kernel by evenness.

If the directions coincide there is nothing to do. For distinct
perpendicular directions \(u,v\) the two outer lattices \(N_1,N_2\)
intersect exactly in the joint kernel \(T\) in \(N\), since their
outside cosets modulo \(N\) differ. Thus \(T\) has index four in
each, and contains \(2N_1,2N_2\) by perpendicularity. For
nonperpendicular directions interpolate a third neighbor of \(N\)
through \(x\) perpendicular in direction to both. Choose a nonzero
singular vector in \(\langle u,v,\bar x\rangle^\perp\), of dimension
at least five, with reduction here modulo two. Such a vector exists
since a quadratic form cannot be one on every nonzero vector even
on a three-space, by polarization. Lift to \(w\) with \(4\mid Q(w)\)
by adding twice a vector if necessary, using unimodularity.
The construction with \(m=w/2\) works and contains \(x\).
This replaces one passage by two perpendicular passages.

Finally \(N_1+N_2=T^*\) by inclusion and index. In \(N_1/2N_1\)
the plane \(2T^*/2N_1\) is totally singular since represented by
\(2N_2\). Its perpendicular lifts to \(T\). By E3, in any current
identification of \(N_1\) with \(L\), an even Weyl element brings
\(T\) to \(D\oplus D\), carrying the image of \(x\) within its
component. In these coordinates the glue of \(N_2\) must be the
graph of a permutation of the three nonzero classes. Indeed an
isotropic glue subgroup of order four projects injectively on both
sides by odd squared lengths in nonzero classes. It meets diagonal
glue trivially, so its permutation is a three-cycle. One of the
two maps \((h^{\pm2},1)\) identifies \(N_2\) with \(L\), carrying
the common vector within its component by the first two covers.

Iterate, retaining each new identification for the next passage.
At the endpoint the image of \(x\) differs from the **fixed** \(y\)
by a lattice automorphism. Every such automorphism is Weyl. Indeed
the displayed simple roots have Gram determinant one (eliminate
the three arms of lengths \(1,2,4\)) and off-diagonal entries zero
or \(-1\). They form a lattice basis, and any root has coefficients
of just one sign, since otherwise its positive and negative parts
would give squared length at least four. Thus positivity of all
eight simple pairings defines one chamber of the root hyperplanes.
Reflections act transitively on chambers by crossing one wall at
a time along a generic segment. An automorphism preserving this
chamber permutes its inward simple normals, necessarily trivially
by the distinct arm lengths. A reflection in a last-summand root
fixes \(y\), so even Weyl moves suffice to reach \(y\).

We have joined every \(x\) to \(y\) by equal rows, proving
connectivity. In each such step the common multiplicity must agree
at both ends, even when weights in different covers are unrelated.
Its sum is the shell size under the mass condition since every
block has 240 vectors. This proves J1 by the [shell design criterion](LEHMER_E8_INCIDENCES.md#what-the-design-would-require).
It does not force the individual block weights to be one.

## How often do entire rows agree?

For an explicit incidence calculation take \(I\) to be the integral
quarter-turn \((a,b)\mapsto(-b,a)\) on every consecutive pair in
the standard splitting. Let \(p\equiv3\bmod4\). Regard the reduction
as a four-dimensional space over \(\mathbb F_{p^2}\), with \(i\) acting by \(I\).
Use the Hermitian pairing
\[
           [x,y]_I=(x,y)+i(Ix,y).
\]
Write \(\mathcal U\) for the full family of \(I\)-stable generators,
which are the totally isotropic Hermitian two-spaces. A Gaussian
line means a singular one-space over \(\mathbb F_{p^2}\).
Every such line lies on \(p+1\) members of \(\mathcal U\), since
its perpendicular quotient is a nonsingular Hermitian plane. In
a diagonal basis, isotropy is a prescribed nonzero norm ratio with
\(p+1\) solutions. The same count gives \(p+1\) Gaussian lines in
each summand. Diagonal bases exist by splitting off vectors of
nonzero norm, which exist by polarization.

In the coordinates constructed for \(K=I\) in J1, the unshifted
\(\mathcal F_0\) consists of all members of \(\mathcal U\)
transverse to the vertical and \(p\) copies of the vertical.
Indeed the graph condition is commutation with
\(\operatorname{diag}(J,J)\), so the off-diagonal block belongs
to \(\langle 1,J\rangle\). A member of \(\mathcal U\) meeting
one summand nontrivially is a product \(P\oplus R\) of Gaussian
lines, because a singular line in that summand equals its own
perpendicular there. These products have the 48 pure and 192
balanced vectors of P3.

Two vectors on the same Gaussian line modulo \(p\) have identical
rows in \(\mathcal U\) and in this small cover. Vectors on different
lines share at most one member of \(\mathcal U\), determined by
the span. This characterizes row equality in both families, with
the sole modification that in the small cover **all** vectors of
the vertical block have the same row.

**Proposition J2 (Coincidences on Gaussian lines).**
For \(p\equiv3\bmod4,\ p>8\), the nonempty Gaussian lines contain
the following numbers of Gaussian unit orbits of shell vectors.
Each orbit is \(\{\pm x,\pm Ix\}\).

| Orbits on a line | Number of lines | Scaled root system for multiple orbits |
|---:|---:|---|
| 1 | \(60(p^3+1)-1860(p+1)\) | |
| 2 | \(360(p+1)\) | \(A_1^4\) |
| 3 | \(320(p+1)\) | \(A_2^2\) |
| 6 | \(30(p+1)\) | \(D_4\) |

In particular the number of ordered pairs sharing the whole row
in \(\mathcal U\), with the second vector outside the first unit
orbit, is \(16(720+1920+900)(p+1)\). This counts pairs of vectors
once, before any multiplicity from common blocks.

### Why there are only three kinds of repetition

Work in the free Gaussian lattice \(L\) with the pairing above.
Its diagonal norms are even. A norm \(2p\) vector is Gaussian
primitive, since any Gaussian divisor would have norm dividing
\(p\) by evenness and \(p\) is inert. Thus one complex direction
contributes one unit orbit. If three complex independent vectors
reduce to the same line, the sublattice they generate in its
saturation has index divisible by \(p^4\), since reduction has
rank one over the residue field of size \(p^2\). Saturated
sublattices are direct summands as modules over the Gaussian
integers, a Euclidean ring. The Hermitian Gram determinant scales
by this index (the squared modulus of the basis determinant).
It is positive and at most \(8p^3\) by Hadamard, impossible.

Hence a repeated line determines a unique complex plane spanned by
two such vectors. Let \(\Lambda\) be the saturated section of \(L\)
in that plane. Now the index is divisible by \(p^2\), so its
Hermitian determinant \(D\) is at most four. The following reduction
applies both to \(\Lambda\) and to the inverse images used below.
Take a shortest vector, necessarily primitive, and complete to a
Gaussian basis. Subtract a Gaussian multiple of the first vector
from the second to get Gram entries \(a,b\) on the diagonal and
\(z,\bar z\) off it, with
\[
 a\le b,\qquad |\Re z|,|\Im z|\le a/2,\qquad
 4\ge D=ab-|z|^2\ge a^2/2.
\]
Evenness gives \(a=b=2\), since \(b\ge4\) would give \(D\ge6\).
Up to a unit \(z=0,1,1+i\), giving \(D=4,3,2\), respectively.
The first two real forms split as four orthogonal roots or two
orthogonal copies of \(A_2\) on taking each basis vector and its
\(I\)-image. For the third, \(1+i,1+j\) in the quaternionic \(D_4\)
have these pairings up to a unit with \(I\) acting by left \(i\). They generate
it since the real Gram determinant is \(D^2=4\), that of \(D_4\).
The three forms have respectively \(8,12,24\) roots.

Conversely every such plane reduces to a nonsingular Hermitian
plane since \(p>8\). For any of its \(p+1\) singular lines the
inverse image inside \(\Lambda\) has index \(p^2\). Divide the
pairing by \(p\), integral by isotropy, still even since \(p\)
is odd, and of determinant \(D\). The same reduction shows that
its roots span the plane. No other plane can contribute to that
line by the three-vector bound. Thus we need only count planes
of roots in the **unscaled** \(L\).

Take one of each of the 60 unit orbits of roots and span every
unordered pair. Record the set of indices in the span by vanishing
of the Hermitian three-by-three Gram determinant. Equal sets
determine equal planes since each contains a spanning pair.
The [integer enumeration](check_lehmer_e8_sharing.py) gives
360 sets of size two, 320 of size three and 30 of size six.
The check \(360+3\cdot320+15\cdot30=\binom{60}2\) accounts for
all pairs. For comparison the same three counts occur in
[Deraux, Figure 12, the \(G_{31}\) arrangement](https://www-fourier.univ-grenoble-alpes.fr/~deraux/recherche/chl3d_2.pdf#page=40).
The enumeration requires no identification of reflection groups.
Subtracting the multiple orbits from \(60(p^3+1)\) proves J2.

## A branch count on the balanced shell

Call \(y\in X_p\) balanced if \(Q(y_A)=Q(y_B)=p/2\). The
balanced vectors carry the nonzero glue labels in a product block.
A pure vector singles out eight of them by two inner products. Their
joint angular sum can be calculated even after sorting by the two
branch types of E3.

**Proposition J3 (Balanced angles and branch signs).**
In a product
\(P\oplus R\), write \(A(P),B(R)\) for the corresponding pure shells
of 24 vectors each, identified with vectors in their respective
summands. Use the angular marks of E1 and put
\[
 F_P=\sum_{x\in A(P)}P_6(x),\qquad G_R=\sum_{v\in B(R)}P_8(v).
\]
For \(x\in A(P)\) and \(y\) balanced in this block take
\(m=(x,y)/p,\ n=(Ix,y)/p\). The ordered pair sum at each entry is
\[
 \left(\sum_{x,y\ \mathrm{at}\ (m,n)}P_6(x)P_8(y_B)\right)_{m,n=-1,0,1}
 =\frac{F_PG_R}{48}
 \begin{pmatrix}1&4&1\\4&4&4\\1&4&1\end{pmatrix}.
\]
In particular the matched sum at \(m=n=1\) is one forty-eighth
of the pure pair sum of P3. On the entire balanced shell one has
\[
             \sum_{y\ \mathrm{balanced}} P_6(y_A)P_8(y_B)=20C_pD_p .
\]

Suppose further that \(p\equiv7\bmod8\). The four coordinate squares
of \(x\in A(P)\) are a permutation of \(1,9,4,0\bmod16\). The sign
of that permutation is constant on \(A(P)\). Denote it by
\(\delta_P\) and define \(\delta_R\) likewise. All 192 balanced
vectors in \(P\oplus R\) have the same type in E3, given by
\[
                    2\epsilon(y)-1=\delta_P\delta_R.
\]
Each side has \((p+1)/2\) lines of each sign. The two sign classes
give identical sums of every polynomial of degree at most eleven
on that pure shell.

### Two angles and the angular marks

Identify each summand with the quaternions in the basis \(1,i,j,k\),
so \(I\) acts by left multiplication by \(i\). Put \(\psi=(1+I)/2\).
Then
\[
 \psi D_4=D_4^*,\qquad \psi^{-1}D_4=(1-I)D_4=2D_4^* .
\]
Indeed \((1\pm I)x\) has all coordinate parities equal for \(x\in D_4\),
and the indices in \(D_4\) are four on both sides. Use brackets
for classes in \(D_4/2D_4^*\). By diagonal glue the balanced vectors
of the product are exactly
\[
      y=(\psi u,\psi v),\qquad
      u\in A(P),\quad v\in B(R),\quad [u]=[v].
\]
Here \(\psi\) halves the squared norm and is an invertible Gaussian
scalar modulo \(p\), so the reductions still belong to \(P,R\).
Each balanced vector of \(X_p\) occurs in exactly one such product
since both pure reductions are nonzero and determine their lines.

On either side the three nonzero classes give three sets of eight
vectors. Indeed the pairing on \(D_4/2D_4^*\) modulo two is
nondegenerate alternating. In one class any two nonopposite distinct
vectors have even inner product, hence are orthogonal by the root
angles in P1 and oddness of \(p\). There are at most four antipodal pairs per class,
so all three attain four. Between classes the normalized inner
products are \(\pm1/2\).

Every harmonic sextic sums equally on these three sets. To see this,
normalize the vectors to unit length and take the first set as the
signed coordinate axes. The other sets consist of half-sign vectors
with respectively even and odd numbers of minus signs, by the inner
products. Their sixth moment polynomials in a variable \(w\) agree
with that of the axes modulo \(\|w\|^2\). Indeed, put \(b_j=w_j^2\).
The terms with odd exponents are proportional to
\(w_1w_2w_3w_4\sum b_j\). The even terms are
\[
 \tfrac18\left(\sum b_j^3+15\sum_{j\ne l}b_j^2b_l
                   +90\sum_{j<l<k}b_jb_lb_k\right)
 \equiv 2\sum b_j^3\pmod{\sum b_j}.
\]
Applying the sextic as a differential operator kills the multiples
of \(\|w\|^2\) by harmonicity. In particular each class contributes
\(F_P/3\) to \(F_P\).

Fix \(x,v\). If \([x]=[v]\), the choices \(u=\pm x,\pm Ix\)
give the four corners \((\pm1,\pm1)\) once each, and the other four
give \((0,0)\). Indeed \(I\) preserves the classes and
\[
       (m,n)=\frac{1}{2p}
          \big((x,u)-(Ix,u),\ (Ix,u)+(x,u)\big).
\]
If \([x]\ne[v]\), both inner products on the right are \(\pm p\),
and rotation of \(u\) by \(I\) gives each of the four axial entries
twice. Thus for fixed \(v\) the matched corner uses \(u=x\), and
for fixed \(x\) it admits eight choices of \(v\). In the complex
coordinates of E1, \(\psi\) multiplies by \((1+i)/2\), whence
\(P_6(\psi u)=-P_6(u)/8\) and \(P_8(\psi v)=P_8(v)/16\).
The three class sums give the displayed matrix. They also give
\(-F_PG_R/384\) for the single-vector sum over balanced vectors of
the product. Summing over all products uses
\(F=\sum F_P=-96C_p,\ G=\sum G_R=80D_p\), proving the shell identity.

### The sign on a Gaussian line

Take \(p\equiv7\bmod8\). Write \(h=(1+i+j+k)/2\). The eight
units \(\pm1,\pm i,\pm j,\pm k\) act on \(D_4\) by signs and double
transpositions, fixing its three nonzero classes. Left multiplication
by \(h\) also preserves \(D_4\), since the coordinates become integral
with sum twice the first coordinate and the map is orthogonal.
It cycles the three classes since \(h(1+i)=i+j\) and \(h^3=-1\).

For a pure \(u\) of class \(c\), take a signed \(D_4\) root \(\alpha\)
with \(u=\alpha+2a,\ a\in D_4\). The root pair is unique by E3
applied to the pure vector, since the nonzero class forces its
root into the same summand. Now \((\alpha,a)\) is odd by \(p\bmod4\).
The two signs of \(\alpha\) give the two classes \([a]\ne0,c\),
so choose the sign making \([a]=hc\). In particular \(Q(a)\) is odd.
Define
\[
                       \delta(u)=(-1)^{(Q(a)-1)/2}.
\]
Switching the root sign changes \(Q(a)\) by \((u,\alpha)/2\),
which is two modulo four by \(4Q(a)=p+1-(u,\alpha)\).
Thus \(\delta\) is invariant under coordinate sign changes and
alternating under coordinate permutations. Indeed transpositions
interchange two of the three classes, conjugating the cycle to its
inverse and switching the prescribed root sign.

The sum of the four squares is \(14\bmod16\), forcing residues
\(1,9,4,0\) in some order. In that order choose coordinate signs
so that \(u_1,u_2\equiv1,3\bmod8\), respectively. Then
\(\alpha=1+i\) has \([a]=[i+j]\) and the squares of \(a\) sum to
two modulo eight. This gives exactly the permutation sign in J3.

The sign prescription commutes with the eight units and \(h\), so
these maps preserve \(\delta\). They preserve the Gaussian line
of \(u\) modulo \(p\) as well. Indeed all left multiples of its
reduction form a totally singular space by multiplicativity of
quaternion norm. It contains the independent reductions of \(u,Iu\)
and has dimension at most two. The eight units and their products
on the right by \(h,h^2\) give 24 distinct left multipliers, hence
24 distinct images of \(u\) in its pure shell. This proves constancy.

For \(y=(\psi u,\psi v)\) write \(v=\beta+2b\) using the same
prescription. Then \([a]=[b]\), so
\[
           y=(\psi\alpha,\psi\beta)+2(\psi a,\psi b)
\]
is the root decomposition in E3. Consequently
\(\epsilon(y)=(Q(a)+Q(b))/2\bmod2\), giving the asserted sign rule.
Finally the sign-weighted sum on the whole pure shell annihilates
all polynomials of degree below twelve. Averaging over coordinate
signs and alternating over permutations leaves a polynomial in the
squares divisible by \(\prod_{j<l}(u_j^2-u_l^2)\). The constant
test gives the equal numbers of lines.

### Counts in the two covers

In \(\mathcal U\), each product occurs once. Thus half the products
have balanced type zero and the two types split every angular entry
equally by the sign cancellation for \(P_6,P_8\). The adapted
\(\mathcal F_0\) with \(C=J\) uses the products with both lines
nonvertical once and \(P_\infty\oplus R_\infty\) with multiplicity
\(p\). No other blocks contribute pairs with a pure first vector.
Put \(e=\delta_{P_\infty}\delta_{R_\infty}\). The number of product
occurrences of balanced type zero is
\[
                         (p+1)(p-e)/2 .
\]
For the matched corner the sum over type one minus the sum over
type zero, **before** division by \(p\), is
\[
                   (p+1)e F_{P_\infty}G_{R_\infty}/48.
\]
Indeed the nonvertical signed sums on each side are the negatives
of the vertical terms, by cancellation. Their product and the \(p\)
vertical copies give both formulas, using the constant mark on lines
for the count. At \(p=7\) the pure vector \((1,3,2,0)\) and its
image under swapping the first two coordinates give opposite signs.
The two vertical sign choices yield 24 and 32 products of balanced
type zero out of 56. The degree bound for sign cancellation is sharp
here too, since all pure vectors are signed permutations of this one and the signed
Vandermonde above is constantly 4320.

## Sampling in adapted bases

The unshifted family in P3 has a prescribed relation to the two pure
shells. Sampling over all hyperbolic bases in P6 need not control a
subfamily defined by such a relation. We can instead change the two
four-dimensional bases independently.

**Theorem J4 (Adapted sampling).**
Fix a splitting and, for each odd prime, the matrix \(C\) of P4.
Choose uniformly a pair of hyperbolic bases of the two summands as
in P3. For any fixed finite list of uniformly bounded tests on the
generators and any fixed positive tolerance, the averages on **all**
\(p^2\) graph cosets differ from their ruling averages by less than
the tolerance outside a fraction \(O(1/p)\) of these adapted bases.
The tests may depend on \(p\) but are fixed before sampling.

Consequently, for all sufficiently large primes, in a fraction
\(1-O(1/p)\) of adapted bases one set of positive rational weights
\(1+O(1/p)\) satisfies all four conclusions of P4 simultaneously
for \(\mathcal I,\mathcal G\) and every \(\mathcal F_i\), including
the unshifted family in P3. In particular its mixed angular counts
are preserved at their original values. This still allows the
multiplicities of individual vectors to change.

### Two matrix coordinates

Write \(u=(x,y)\), \(v=(r,s)\) in two-coordinate parts. The graph
equations and the two matrix coordinates are
\[
 r=aJx+Dy,\qquad s=-D^tx+bJy,\qquad X=[x,-Jr],\quad Y=[y,Js].
\]
Then \(\det X=x^tr,\ \det Y=-y^ts\). For \(\delta=\det D\ne0\),
elimination using \(DJD^t=\delta J\) gives
\[
 Y=RXS,\qquad R=D^{-1}J,\qquad
 S=\begin{pmatrix}-a&ab-\delta\\1&-b\end{pmatrix}.
\]
Thus we sample determinant-preserving maps between two matrix spaces.

Put \(G=SL_2(\mathbb F_p)\), of order \(p(p^2-1)\) by choosing columns.
All maps \(X\mapsto RXS\) with \(\det R\det S=1\) belong to the
special orthogonal group of the determinant. Two pairs give the same
map exactly up to reciprocal scalar factors, since only scalars commute
with all matrices. This gives \(|G|^2\) maps, the entire special group.
Indeed the full orthogonal group has order
\((p^2-1)(p+1)p^2\cdot2(p-1)\) by counting hyperbolic bases.
The first vector is a nonzero rank-one matrix, the dual isotropic
partner has \(p^2\) choices (one norm correction along the first
vector), and the remaining hyperbolic plane has \(2(p-1)\) bases.
A hyperbolic swap has determinant \(-1\).
The graphs of the \(|G|^2\) maps are in one ruling by special
isometries of the second summand alone. They account for
\(1-O(1/p)\) of that ruling by P6.

The subspace \(\mathcal E=\langle I,C\rangle\) is the field
\(\mathbb F_{p^2}\) acting by multiplication. With \(\phi\) its
Frobenius map, every endomorphism is uniquely \(D=z+\beta\phi\)
for \(z,\beta\in\mathcal E\), since the two summands intersect
trivially. Its determinant is \(N(z)-N(\beta)\), with \(N\) the
field norm, by using the two conjugate embeddings as coordinates
over \(\mathcal E\). A graph coset fixes \(\beta\) and varies
\(z,a,b\) uniformly. Each determinant occurs \(p+1\) times among
the \(z\)'s except for \(-N(\beta)\), occurring once, by cyclicity
of the multiplicative group. Discarding singular \(D\) costs \(O(1/p)\)
in bounded averages. The two remaining determinant square classes
each have proportion \(1/2+O(1/p)\).

In a fixed class with representative \(\epsilon\), take both solutions
of \(t^2\delta=\epsilon\) equally often. Use coordinates in \(G^2\)
\[
 R'=t^{-1}R\operatorname{diag}(1,\epsilon),\qquad
 S'=tS\operatorname{diag}(1,\epsilon^{-1}).
\]
They recover the original map by undoing the two fixed diagonal
corrections, with a simultaneous sign ambiguity. Uniform \(G^2\)
therefore gives uniform maps in that class. For random bases we may
condition in each summand on a coset of the subgroup acting by left
and right multiplication by \(G\). This subgroup has index four in
the orthogonal group by the count above. Absorb the fixed coset
representatives into the test. The remaining basis changes on input
and output supply independent uniform left and right translations
on each of \(R',S'\), common to all graph cosets in this class.
Indeed precomposition and postcomposition each give two independent
multipliers, and the fixed diagonal corrections merely conjugate
some multipliers. The ruling to compare with is transported by
the same fixed representatives.

### The two marginal averages

Lift a bounded test to \(f(R',S')\). Subtract its uniform mean in
\(G^2\) and separate the two single-coordinate averages. The
remaining function has zero mean in either coordinate separately.
Each single-coordinate average is even under negation, since \(f\)
is invariant under simultaneous negation.

The lower-left entry of \(S'\) is \(t\). Given \(t\), varying \(a,b\)
fills uniformly the \(p^2\) matrices with that entry. The law of \(t\)
has atoms \(O(1/p)\) and differs from uniform on \(\mathbb F_p^*\)
by \(O(1/p)\) in total variation, by the determinant count. Hence the
\(S'\) marginal gives error \(O(1/p)\) even after translation.

For the \(R'\) marginal use \(tD=J\operatorname{diag}(1,\epsilon)R'^{-1}\).
The even centered test becomes a function on projective matrices of
determinant square class \(\epsilon\). Extend it by zero to the rest of
\(\mathbb P^3\), retaining mean zero. Translation acts on \([D]\) by
independent uniform left and right multipliers in \(G\).
For \(\beta=0\) the sample is uniform on the given square class
on the line \(\mathbb P(\mathcal E)\). For \(\beta\ne0\) it is uniform
on that class in the plane \(\mathbb P(\mathcal E+\mathbb F_p\beta\phi)\)
off the line, since fixing the nonzero coefficient singles out one
representative of each such point. There are just \(p+1\) such planes.
Proportional nonzero \(\beta\)'s give identical marginal averages
under the common translations.
In both cases the retained fraction is bounded below by the norm count.

The line and plane orbits each occupy a fraction bounded below among
all flats of that dimension. For \(L_1\mathcal E L_2=\mathcal E\)
we have \(L_1L_2\in\mathcal E\) of norm one, and \(L_1\) normalizes
the field. There are at most \(2(p+1)\) such normalizers in \(G\)
by the two field automorphisms and the norm-one centralizer. Indeed
a map commuting with the field action is multiplication by its value at one.
A plane has equation \(\operatorname{tr}(MD)=0\) for invertible \(M\),
since no rank-one functional \(u^tDv\) with \(u,v\ne0\) vanishes on
\(\mathcal E\). Its stabilizer satisfies \(L_2ML_1=\pm M\).
Thus the orbit sizes are \(\gg p^4,\gg p^3\), respectively, while
there are \((p^2+1)(p^2+p+1)\) lines and \((p^4-1)/(p-1)\) planes
by counting independent vectors and linear forms.

For a centered bounded function on \(\mathbb P^3\), the mean square
of its average on a uniform projective \(j\)-flat is \(O(p^{-j})\).
Two distinct uniform points of that flat give a uniform distinct
pair by transitivity, with nonpositive covariance, and the diagonal
has probability \(O(p^{-j})\). Restricting to either orbit costs a
bounded factor. Deleting the line from a plane costs \(O(1/p)\) in
the average, and normalizing on the chosen square class costs a
bounded factor. Hence the mean squares are \(O(1/p)\) for the line
and \(O(p^{-2})\) for each of the \(p+1\) planes.

### The mixed average

For a probability \(\mu\) on a finite group \(K\), write
\(\pi(\mu)=\sum_g\mu(g)\pi(g)\) for each irreducible unitary complex
representation of dimension \(d_\pi\). For a test with uniform
mean-square norm one, the mean square of its average against
independent uniform left and right translates of \(\mu\) is at most
\[
             \max_{\pi}\ \|\pi(\mu)\|_F^2/d_\pi ,
\]
using just the representations occurring in the test. Indeed averaging
a linear map between irreducibles by conjugating its two sides gives
an intertwiner, zero for inequivalent representations and scalar
with the same trace for equal ones, by kernels and eigenspaces.
Applying this to matrix units gives orthonormal coefficients
\(\sqrt{d_\pi}\pi_{ij}\) for uniform measure. They span since the
regular representation splits by invariant orthogonal complements
and its coefficients include all point indicators. For each coefficient
block, write \(A=\pi(\mu)\), \(Z=\pi(l)A\pi(r)\) with independent
uniform \(l,r\in K\). Two applications of orthogonality give
\[
 \mathbb E[Z_{ij}\overline{Z_{kn}}]
 =1_{i=k}1_{j=n}\|A\|_F^2/d_\pi^2
\]
and inequivalent blocks have zero cross terms. Restoring the
\(\sqrt{d_\pi}\) normalization proves the bound.

Use \(K=G^2\) and the law of \((R',S')\). Products of the coefficient
bases span, and the mixed test uses only \(\pi_1\otimes\pi_2\) with
both factors nontrivial. Each \(d_i=\dim\pi_i\) is at least \((p-1)/2\).
Indeed the upper unitriangular subgroup \(U\) acts nontrivially since
its conjugates generate \(G\) by row operations. The diagonal torus
permutes a nontrivial additive character through all square multiples.
Also the \(U\)-fixed space has dimension at most two. Diagonalize the
torus there. A coefficient between two eigenvectors transforms on the
two sides by the corresponding upper triangular characters and is
nonzero as a function by orthogonality. There are two upper triangular
double cosets, represented by \(I,J\) by elimination. Nonvanishing
at either forces the two characters to agree or be inverse, respectively.
Each character has multiplicity one at most, since multiplicity \(k\)
gives \(k^2\) independent coefficients determined by two values.

Average \(\pi_2(S')\) first over \(a,b\), obtaining \(H_t\).
The matrices with lower-left entry \(t\ne0\) form a single \(U\)
double coset, so this compresses \(\pi_2(S')\) to its \(U\)-fixed
space on both sides. By orthogonality the uniform mean square of
each retained entry on \(G\) is \(1/d_2\). The law of \(S'\) has
bounded density relative to uniform, hence
\(\mathbb E\|H_t\|_F^2=O(1/d_2)\).

Let \(q\) be the largest atom of \(R'\). It is \(O(p^{-2})\)
for \(\beta\ne0\), since \(tD\) then recovers \(t,D\), and
\(O(1/p)\) for \(\beta=0\) by allowing \(p-1\) choices of \(t\).
Orthogonality in the first factor gives
\[
 \|\mathbb E[\pi_1(R')\otimes H_t]\|_F^2
 \le \frac{|G|}{d_1}\sum_{g\in G}
       \|\mathbb E[1_{R'=g}H_t]\|_F^2
 \le \frac{|G|q}{d_1}\mathbb E\|H_t\|_F^2 .
\]
Thus after division by \(d_1d_2\) the mixed mean-square bound is
\(O(p^{-3})\) for each nonzero coset and \(O(p^{-2})\) for the zero
coset. Chebyshev and a union bound over these cosets, the marginal
line and planes, the two square classes and the fixed list of tests
give the claimed exceptional fraction. The vertical copies cost
\(O(p^{-3})\) in bounded averages. Applying this estimate to the
finite list used after P5, in place of P6 in the construction of
P4, proves the assertion about the weights.

## Repeated pairs distinguish the two branch types

**Proposition J5 (Balanced pairs with the same row).**
Let \(p\equiv-1\bmod24\) be prime. This includes the remaining
prime progression of E1 after imposing \(p\equiv-1\bmod12\).
Consider the balanced vectors, and require equality of the two
incidence rows in \(\mathcal U\). Exclude partners in the same
Gaussian unit orbit. Then the following counts hold.

| Type \(\epsilon\) | Gaussian lines admitting such partners | Vectors on those lines | Partners per vector at \(0,+p,-p\) |
|---:|---:|---:|---:|
| 0 | \(48(p+1)\) | \(384(p+1)\) | \(4,0,0\) |
| 1 | \(16(p+1)\) | \(384(p+1)\) | \(4,8,8\) |

All other balanced vectors have no such partner. For example
the two types contribute equally many eligible first vectors, yet every
one of the \(3072(p+1)\) ordered pairs at inner product \(+p\)
has type one. Each such pair occurs in all \(p+1\) common blocks,
one product and \(p\) nonproducts. It also occurs \(p\) times
in the adapted small cover for \(I\) by row equality there.

There is a consequence even if the second vector is **unrestricted**.
Count distinct ordered pairs at inner product \(+p\) lying together
in at least one nonproduct of \(\mathcal U\), with the first vector
balanced of type \(\epsilon\). The count is exactly
\[
           56p\cdot96(p+1)^2-\epsilon\,3072(p^2-1).
\]
Indeed there are \(96(p+1)^2\) first vectors of each type by J3,
each in \(p\) nonproducts with 56 partners apiece by P1. Different
lines have at most one common block. A partner on the very same
line is necessarily balanced, since the two projected norms vanish
modulo \(p\) and neither projection vanishes modulo \(p\).
In detail the two squared lengths are positive integers divisible
by \(p\) with sum \(2p\), so both equal \(p\). Unit multiples cannot
contribute at \(+p\). Each pair from the table at this angle was
counted \(p\) times instead of once, giving the correction.

### Which planes can contain such lines?

For a plane of J2 let \(G\) be the Hermitian Gram matrix of
two independent roots spanning it, and \(G_A\) the Gram matrix
of their first projections. The compression of orthogonal
projection has matrix \(G^{-1}G_A\). The [checker](check_lehmer_e8_sharing.py)
computes its trace and determinant for the first two orbit
representatives on every plane, using exact fractions.
Each entry below gives (trace, determinant) followed by multiplicity.

| Orbits of roots | Compression data |
|---:|---|
| 2 | \((1/2,0)\) 48, \((1,0)\) 24, \((1,1/8)\) 192, \((1,1/4)\) 48, \((3/2,1/2)\) 48 |
| 3 | \((2/3,0)\) 96, \((1,1/6)\) 128, \((4/3,1/3)\) 96 |
| 6 | \((0,0)\) 1, \((1,0)\) 12, \((1,1/4)\) 16, \((2,1)\) 1 |

A balanced vector reduces to a singular vector for both forms.
The spanning pair is a basis modulo \(p\) since its full determinant
is \(2,3\) or \(4\) before doubling coordinates. Every nonzero
characteristic discriminant in the table is a nonzero square
modulo \(p\), since \(2,3\) are squares by quadratic reciprocity.
Equivalently, for \(2\) take the sum of a primitive eighth root
and its inverse, and for \(3\) use a primitive twelfth root.
These sums lie in \(\mathbb F_p\) since Frobenius inverts both roots.
In these cases the self-adjoint compression has two distinct
eigenvalues in \(\mathbb F_p\), hence two mutually orthogonal
nonsingular eigenlines. In an eigenbasis simultaneous isotropy
would force both coordinate norms to vanish, impossible.

For zero discriminant the compression is scalar already over the
complex numbers by self-adjointness. Scalars zero and one give
pure planes, leaving exactly 48 and 16 planes with scalar \(1/2\).
Every vector of the shell in those planes is balanced.

### Identifying the branch sign

We exhibit all 64 planes as graphs of isometries \(M\) of \(D_4\)
commuting with \(I\). Take the 16 complex monomial maps on the two
complex coordinates with unit entries \(i^a,i^b\) and \(a+b\) even,
allowing interchange of coordinates. They act trivially on the
three classes in J3, since the underlying real permutations are
identity or double transpositions. The map \(\operatorname{diag}(i,1)\)
induces a transposition. Right quaternion multiplication by \(h\)
commutes with \(I\) and induces a three-cycle. Indeed it preserves
\(D_4\) by conjugating left multiplication by \(\bar h\) by quaternion
conjugation, and sends \(1+i\) to \(i+k\). Compose the 16 original
maps with each of the three conjugates of the transposition map
by powers of this right multiplication. This gives another 48
distinct maps.

For each graph, the vectors of half-norm one are precisely
\((\psi u,\psi Mu)\) for \(D_4\) roots \(u\) whose classes are
fixed by \(M\), by the same glue calculation as J3. There are
24 for the first 16 maps and eight for each of the other 48,
spanning the graph since one class already gives four real axes.
The graphs are distinct and exhaust the scalar \(1/2\) rows.

For the shell at \(p\), the sign prescription of J3 gives
\(\delta(Mu)=\operatorname{sgn}(\sigma_M)\delta(u)\), where
\(\sigma_M\) permutes the three classes. Indeed an even permutation
commutes with the prescribed cycle, so the signed root is carried
to the prescribed root. An odd one reverses the cycle, forcing a
root sign switch. Thus the 48 planes give type zero and the 16
give type one. Each has \(p+1\) lines as in J2. On the former the
roots are four orthogonal pairs. On the latter a \(D_4\) root has
six orthogonal partners and eight at each of the two nonzero
nonparallel angles by the coordinate description \(\pm e_i\pm e_j\).
Removing \(\pm Ix\) from the orthogonal partners proves J5.

## Verification and the unweighted question

Run from the repository root with CPython 3.12.3, standard library only.

~~~sh
python3 research/arithmetic/check_lehmer_e8_sharing.py
~~~

The [checker](check_lehmer_e8_sharing.py) uses the doubled-coordinate
[enumerator of P2](check_lehmer_e8_pairs.py) with exact integers and fractions.
The finite steps in the proofs are membership for the seven
permutations in J1 and the 60-orbit plane enumeration in J2 with
its twelve trace and determinant entries in J5.
The internal run returned the orbit sizes in J1 and plane counts
\(360,320,30\) in J2. Replacing the second conjugating element by
the first or changing 360 to 361 was rejected.

Three further controls test the formulas on actual shells. At eleven,
divide the reduction of each vector by its first nonzero Gaussian
coordinate. Direct grouping of all 319680 vectors gave
\(57600,4320,3840,360\) lines of sizes \(4,8,12,24\). At seven,
group all balanced vectors by the two projected Gaussian lines.
Compute the E3 types by testing all 240 roots for the decomposition
modulo two, and check the nine angular entries by direct pair
enumeration in each of 64 products. Among the 64 choices of vertical,
32 gave 24 type-zero product occurrences and 32 gave 32. The signed
angular differences also agreed. At 23, enumerate pairs of doubled
four-tuples of squared length 92 satisfying the lattice parities
and sum condition. Group the 110592 balanced vectors by Gaussian
line and compute E3 directly on every repeated line. The 1152
type-zero and 384 type-one repeated lines had exactly the angle
counts in J5. These examples do not test strong
approximation or the asymptotic sampling argument.

**Open question (uniform octic sum).**
J1 also has a one-cover consequence. Use the second cover, for
\((h,\bar h)\), and require its induced vector weights to be
invariant under the even Weyl group. They are then constant, since
the proof only used the other three covers to obtain that invariance.
In particular averaging a putative solution to the weighted equations
over the Weyl group need not leave it realizable in this cover.

The equalities along the paths of J1 hold for unit weights regardless
of the value of \(\tau(p)\). J3 separates two branch counts even
though the pure angular marks through degree eleven give identical
totals on the two signs. J4 allows changes of individual multiplicities
and makes no assertion about the particular four bases in J1.
What remains is to exclude
\[
           \operatorname{avg}_{W\ \mathrm{nonproduct}} S_W
                    =-\frac{72}{p(p-1)}
\]
with unit weights in the adapted unshifted cover, where
\(S_W=p^{-4}\sum_{x\in R_W}H(x)\) as in P3. A possible further
test is to determine the contribution of the nonproduct blocks
through the balanced lines of each sign. Every balanced vector lies
on exactly one product in \(\mathcal U\), hence on \(p\) nonproducts
there. J5 counts the distinct partners at inner product \(+p\) across
these nonproducts. To control the octic sum one would still need
information about how their projected lengths vary with the block.
No inconsistency of the unweighted joint counts with a spherical
8-design has been derived. Lehmer nonvanishing remains open.
