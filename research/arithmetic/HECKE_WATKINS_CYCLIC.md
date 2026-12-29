# Cyclic cubic two-division and the elliptic congruence exponent

**Theorem (Cyclic cubic image at semistable two or cubic inertia and their twists).**

Let \(E/\mathbf Q\) have cyclic cubic two-division field \(K\) and be
semistable up to quadratic twist at 2 or have potentially good
reduction there with inertia of order 3 or 6. Let \(\ell\) count the primes
ramifying in \(K\). With the Fontaine–Mazur preprint input (FM) and
the local and modular inputs of the
[additive comparison](HECKE_WATKINS_ADDITIVE.md), and for orders
3 and 6 the inputs of the [tame chart](HECKE_WATKINS_TAME_TWO.md),
one has
\[
                        v_2(m_E)\ge s(E)+\ell-1.                       \tag{C}
\]
There is no class number or signature hypothesis. This includes
\(\ell=1,\ \sigma=1,\ h_K=2\). The argument is internal. It needs
independent review, especially of the invariant complex, its
normalization at the elliptic point and the use of FM at reducible
residue. The other genuinely additive dyadic types remain separate.

The residual characters become distinct over \(\mathbf F_4\). Keep
both off-diagonal spaces until **after** forming the complex of the
global equations. Taking weight zero then retains their products.
A canonical differential gives an integral linear functional on
the invariant ring. We compute its denominator on the specific
elliptic projector. Two powers of two are spent passing from the
framed tangent count to that denominator. The dyadic factor supplies
a functional vanishing on the reducible packets without any further
division by two.

## Which class directions and which products

First suppose there is a semistable twist at 2. The
[last section](#cyclic-image-with-cubic-inertia-and-its-twists)
gives the changes for cubic inertia. Here \(s(E)\) is the binary
dimension of the 2-Selmer group and \(m_E\) is the least modular
degree. Write \(h_K=\dim_{\mathbf F_2}\mathrm{Cl}(K)[2]\).
Use the [untwisting in (7)](HECKE_WATKINS_ADDITIVE.md#cyclic-cubic-image).
Thus \(E=F^{(D)}\), where \(F\) is semistable at 2, the odd
additive set \(U\) consists of the \(\ell\ge1\) ramified primes,
and \(R\) consists of \(r\) odd multiplicative primes. Put
\(\delta=1\) at multiplicative 2 and 0 at good 2. The residual
module \(V\) is trivial locally at 2 and at \(R\), and good 2 is
ordinary. Use \(S=\{2,\infty\}\cup R\cup U\).

Let \(P\subset H^1(G_{\mathbf Q,S},V)\) impose just these conditions
at 2. At good 2 both coordinates must be unit Kummer characters.
At multiplicative 2 the pairing with the toric point must be a unit
character. Write \(d=\dim_{\mathbf F_2} P\). There is **no** condition
at infinity or at \(R\). In particular all square-norm virtual units
(classes of elements with even valuations everywhere finite) occur.
Their dimension is \(2+h_K\), by the divisor sequence and Dirichlet,
since one can correct the rational norm by a sign and rational units
of square norm are squares. More explicitly the norm of a virtual
unit is a signed square, and \(-1\) has negative norm. All classes
in \(\mathrm{Cl}(K)[2]\) lift by squaring an ideal. The two
norm-positive unit dimensions remain in the kernel.

This differs from [Zhou, Lemma 2.1 and Theorem 2.5](https://www.impan.pl/shop/en/publication/transaction/download/product/82552#page=2).
At split 2 the tame kernel has binary rank
\(5+\operatorname{rk}_2\mathrm{Cl}(\mathcal O_K[1/2])\).
For \(h_K=2\) localization can remove the whole class plane. In
fact the classes above 2 span either zero or all of
\(\mathrm{Cl}(K)/2\), by cyclic symmetry and the norm relation.
The two possible ranks in that formula are 7 and 5. We use the
full virtual units before localization.

There is always a nonzero real test on \(P\), even without a
mixed-signature unit. Lift the order-three representation of \(V\)
to the unramified quadratic integer ring acting on a free
lattice of rank two over \(\mathbf Z_2\), by Teichmüller units.
Take its difference from \(T_2F\) modulo four, i.e.
\((\rho_F\widetilde\rho^{-1}-1)/2\bmod2\). Project this matrix
cocycle along the centralizer \(\mathbf F_4\) onto the plane
\(V\), using the identification
\[
 \operatorname{End}(V)/\mathbf F_4
      \simeq\operatorname{ad}^0(V)/\mathbf F_2 I\simeq V
\]
of the [plane construction](HECKE_WATKINS_ADDITIVE.md#selmer-classes-of-a-different-twist).
At good 2 each column is the Kummer class of a rational two-torsion
point, hence has unit coordinates by the split finite flat
sequence. At multiplicative 2 any nonunit part comes only from the
upper entry in a Tate basis (the diagonal bits are unramified or
from \(-1\)). Its projection is in the toric line. Thus the class
belongs to \(P\).

At the real place conjugation is diagonal \(1,-1\) in an integral
basis, since its two rational projectors \((1\pm\rho(c))/2\) are
integral. In the reduced basis \(v_+,v_-\) the difference is
\(\operatorname{diag}(0,1)\). Subtracting a matrix of order three
gives plane class \(v_++v_-\) (the two choices differ by a scalar).
The real Kummer line is \(v_-\), by halving in the complex
uniformization with rectangular period lattice. For the other real
twist it is \(v_+\). This proves the claimed nonzero test for either
twist. With \(G,H,h\) as in (4), killing the additional valuation
bits gives
\[
 s(E)\le d-1+\sum_{p\in G}d_p+|H|+(2-\delta)\mathbf1_{h>0}.           \tag{C1}
\]
Indeed use zero valuation at \(G\), allow all at \(H\subset R\)
(the displayed \(|H|\) can even be dropped), and impose the
conditions defining \(P\) at 2. Elsewhere use the valuation tests
of (7). The remaining subspace must satisfy the real test.

In the eigenbasis of a lift of a residual three-cycle the two
off-diagonal entries of \(\rho_F(c)\) each have valuation one.
Indeed they are conjugate up to units, and the rank-one projector
above does not reduce into the field \(\mathbf F_4\). Every
off-diagonal entry is even. Thus the ideal generated on this
elliptic lattice by opposite products is **exactly \((4)\)**.
This is the reducibility-ideal mechanism of
[Wake–Wang-Erickson, §3.1.4](https://arxiv.org/pdf/1804.06400#page=18)
in this matrix image. The two projectors are supplied by the
distinct roots of the chosen element, so opposite products vanish
precisely when the diagonal entries are characters, equivalently
the pseudo splits lifting the ordered characters. For the converse
recover the diagonal entries from the two traces with and without
the chosen element. Their squarefree-level Eisenstein comparison
does not apply at 2 here. The ideal calculation alone would give
the same answer for all \(h_K\).

## The weighted presentation

Extend coefficients to \(O=W(\mathbf F_4)\), enlarging unramifiedly
if needed. Work with fixed cyclotomic determinant. Diagonalize one
fixed element \(g_*\) with residual eigenvalues of order three
in the chosen order, by setting its two off-diagonal entries to
zero. Retain the diagonal conjugation action modulo scalars,
parameterized by \(\operatorname{diag}(t,1)\), of weights \(+1,-1\)
on the upper and lower coordinates. This is a slice for two frame
coordinates, even over Artin rings, by the unit eigenvalue difference.
Choose \(g_*\) in an odd inertia group with residual image of order
three. The two eigenlines at the elliptic point are conjugate over
\(\mathbf Z_2\). Write \(A\) for the resulting deformation ring.
Its conditions are as follows.

* At \(U\) impose nothing. At infinity use trace zero and determinant
  \(-1\), one hypersurface in three variables near the identity.
* At \(R\) use the signed **new** quotient of the
  [scalar factor](HECKE_SCALAR_RAISES.md#the-local-factor-with-the-frobenius-root)
  keeping both signs. The matrices \(P_p,M_p\) give a two-by-four
  cone of rank at most one with the two prescribed traces and a
  separate sign square.
* At 2 take the [scalar ordinary chart](HECKE_WATKINS_LOCAL_DEFECT.md#the-two-dyadic-charts)
  for good reduction or the [scalar sign chart](HECKE_WATKINS_SEMISTABLE.md#the-signed-dyadic-condition)
  for multiplicative reduction. This is one two-by-\(l\) cone,
  \(l=4+2\delta\), with prescribed traces and one mark, with the
  sign square in the multiplicative case.

All these equations are homogeneous for the torus. Restore all
cone entries to independent variables, including both diagonal
entries in each matrix. Denote the ambient power series ring by
\(L=O[[z,b,c]]\) with weights \(0,+1,-1\), respectively.
Here \(b,c\) denote lists and \(c\) no longer denotes conjugation.
Write \(n\) for the total number of variables. The two lists have
the same length \(m\ge2\). Besides the cone ideals there are
homogeneous equations \(f\) including traces, signs, real, slice
and global equations, with
\[
                   \# f+\sum_{\rm cones}(l-1)=n-1.                    \tag{C2}
\]
Their total weight is zero. In this formula \(l\) is the individual
column count.

Here are the presentation details. Use the
[one-frame count](HECKE_WATKINS_ADDITIVE.md#the-equation-count)
before removing any frame, with \(T=S\setminus U\). Surjectivity
on \(H^2\) follows from any place of \(U\), independently of
absolute irreducibility. The multiplication defect and matching
discrepancy bound the number of global equations over the local
product by \(g+3(|T|-1)\), with \(g\) relative generators, the
kernel dimension on \(Z^1\). This is equivariant. On each of the
three weight summands of \(\operatorname{ad}^0\) the Euler difference
is zero (the same real term occurs on both sides and the omitted
odd Euler terms vanish). Thus on weight \(i\) use \(g_i\)
generators and at most \(g_i+|T|-1\) equations, by the same
pushout, with coordinates transforming as matrix entries. The
opposite counts agree by coefficient conjugation. One takes
homogeneous lifts by projection in finite jets and passage to the
limit. Pad with zero equations if necessary. The local relative
dimension is \(3|T|\). Two slice equations now give (C2).
All prescribed traces and sign squares have weight zero.
This count makes no assertion that the equations are regular
on the entire framed space.

Let \(A_0\) denote the weight-zero ring. Invariants are exact by
coefficient projection, including on finite equivariant modules
by passage through the homogeneous jets. Thus \(A_0\) is a quotient
of \(L_0\), the completed ring in \(z\) and the entries
\(u_{ij}=b_i c_j\) with all two-by-two minors of \(u\). This description
follows by pairing factors in each monomial and interchanging
pairs. It also shows every fixed-weight module of \(L\) is finite
over \(L_0\). Intrinsically \(A_0\) is generated topologically by
traces and the local marks. Indeed one can first present by
matrix entries and marks using tangent generation, then take
invariants. The two projectors from \(g_*\) express individual
diagonal entries and opposite products as traces of products with
projectors. The projectors are polynomials in \(g_*\) over the
trace ring by Hensel. This also applies to the diagonalizing slice
over coefficient fields.

## Fields for the strict Selmer bound

**Lemma (Cubic strict Selmer bound).**
Fix \(k=\mathbf F_4\), a character \(\alpha\) of order three over
\(\mathbf Q\) with field \(K\), and a finite odd set \(\Sigma\)
containing all its ramified primes. The character is even and
unramified at two. There exist totally real abelian two-extensions
\(A\subseteq B\) of the rationals, split completely at two, with
\(d_A=[A:\mathbf Q]\) arbitrarily large. Allow the real and dyadic
places and all primes over a common enlarged rational odd set
in both fields, keeping the odd counts \(u_A,u_B\) bounded. Put
\(d=[B:\mathbf Q]\) and \(u=u_B\).

If \(\alpha_2\ne1\) take \(A=B\) without marks. Otherwise mark
all \(m=[B:A]\) places over one dyadic place of \(A\), with \(m\)
also arbitrarily large. For either \(\beta=\alpha^{\pm1}\), classes
in \(H^1(G_{B,S_B},k(\beta))\) vanishing on the marks have
dimension at most \(d+u\) without marks and \(2d-3m+u\) with them.
Here \(S_B\) consists of the allowed places.

**Proof.** This is the order-three case needed from (26) of
[FM §6](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf).
Adapt the change of local conditions there. Squaring coefficients
interchanges the two problems. Pair opposite characters by cup
product, multiplication and local invariant. The binary cyclotomic
twist is trivial, and applying field trace after arbitrary scaling
recovers perfection and global reciprocity over \(k\). Use
[Milne, Arithmetic Duality Theorems, I.2.3, I.2.8, I.4.10 and I.5.1](https://www.jmilne.org/math/Books/ADTnot.pdf)
for duality and Euler characteristics.

Take \(n>a>0\). For any odd prime \(p\) split completely in
\(E_n=\mathbf Q(\zeta_{2^{n+1}},2^{1/2^n})\), a surjective
cyclotomic quotient \(\gamma_p\) of conductor \(p\) and order
\(2^n\) kills complex conjugation and decomposition at two.
Modulo two it cuts out \(\mathbf Q(\sqrt p)\). Take a new
such prime \(\ell\) inert in \(K\) with each element of
\(\Sigma\) a nonsquare modulo \(\ell\). Chebotarev applies by
odd ramification of every nontrivial product of the square
roots, and coprimality with \([K:\mathbf Q]\). Initially take
\(D=\mathbf Q\). In the marked case use \(D=\mathbf Q(\sqrt{q_0})\)
for a further prime \(q_0\equiv1\bmod8\) inert in \(K\). At
\(\ell,q_0\) the local \(H^1\) downstairs vanishes by duality
and the odd Euler formula.

Let \(X\) consist of classes for \(\alpha\) over the rationals
unramified at every odd prime and zero at two and infinity.
Take \(t=\dim X\) new primes \(T\) splitting completely in
\(K E_n D(\sqrt p:p\in\Sigma)\) whose Frobenius evaluations
identify \(X\) with \(k^T\). Indeed restriction to this field is
injective by inflation–restriction and averaging over the cubic
factor, which has no invariants. This works over \(D\) too and
after adjoining further Galois two-extensions. On restriction
the classes are homomorphisms, so evaluations separate them.
Choose a basis of evaluations and apply Chebotarev to the finite
quotient recording the cocycles and fields.

Put \(\gamma=\gamma_\ell+\sum_{p\in T}\gamma_p\) and reduce
it to \(\delta\) modulo two. Change the unramified condition at
every prime of \(T\) to \(k\delta\). Both lines are self-orthogonal,
by unramified cohomology and by \((b,b)=(b,-1)=1\) at these primes.
They are distinct and pair perfectly. Pairing a changed class
with every coefficient conjugate of a class in \(X\) forces it
to vanish at \(T\). It lies in \(X\) and is zero by evaluation.

In the marked case the changed group over \(D\) with zero
conditions at both dyadic places is also zero. Any nonzero
group would have a nonzero fixed class under the involution
\(\sigma\), descending by inflation–restriction. The real,
dyadic and changed places split, and inertia is unchanged
elsewhere except at \(q_0\), where local \(H^1\) downstairs
is zero. Now allow arbitrary restriction at one dyadic place
\(w_1\) alone. The resulting \(W\) embeds into the three-dimensional
local \(H^1\). Its pairing with the coefficient conjugate can
contribute only at \(w_1\), hence vanishes. Thus \(2\dim W\le3\).

If \(W=kc\ne0\), take one new prime \(r\) inert in \(D\),
split in \(J=K E_n(\sqrt p:p\in\Sigma\cup T)\), with nonzero
evaluation of \(c\) over \(D\). Indeed choose \(g\) fixing \(J\)
inducing \(\sigma\), possible by ramification at \(q_0\).
On \(G_{JD}\) one has
\[
 c((gh)^2)=c(g^2)+(c+\sigma c)(h)
\]
since \(\alpha(g)=1\). The sum is nonzero by the complementary
dyadic supports and restriction is injective. Choose \(h\) giving
a nonzero value and apply Chebotarev with representative \(gh\).
The inert Frobenius over \(D\) is the square. Add \(\gamma_r\)
to \(\gamma\), update \(\delta\), and add \(r\) to \(T\). Quadratic
reciprocity preserves every old changed line. Pair a new class
with \(\sigma\bar c\). The dyadic supports are disjoint, and the
nonzero unramified evaluation at the inert place forces the
new class to vanish there. It belongs to the old \(W\) with zero
evaluation, hence vanishes. Conjugate for the other character.

Let \(L\) be cut out by \(\gamma\). It is totally ramified at
\(\ell\) and every prime of \(T\), with generating Frobenius at
each prime of \(\Sigma\). Take \(B=DL\) and in the marked case
\(A=DL_a\) using the degree \(2^a\) subfield, marking over one place
of \(A\) above \(w_1\). Allow \(\Sigma\cup T\) in both layers.
The odd counts are at most \(2(|\Sigma|+t+1)\).

A class unramified outside \(S_B\) and zero at every allowed
place except the marks must vanish. Even free every place above
\(w_1\) in the marked case to get a stable group. A nonzero
fixed class for the cyclic two-group would descend to \(D\).
Over \(T\) the local kernel is exactly \(k\delta\) by total
ramification and cyclicity. Over \(\ell\) the local \(H^1\)
over \(D\) is zero, since the residue degree divides two.
Every other condition descends by unchanged inertia or complete
splitting. This contradicts the preceding vanishing.

By Poitou–Tate the degree-two localization kernel vanishes
and localization in degree one onto the marks is surjective.
Indeed an annihilating dual tuple extended by zero would be
the localization of a global class just ruled out. Globally
\(h^0=\chi=0\) by nontriviality and trivial real action.
Thus \(h^1=h^2\le\sum_{S_B} h_v^2\), with one per real place,
at most one per odd place and one per dyadic place only in
the marked case. Subtract three per mark as required.

The [article, Lemma 11.2](../../unpublished/watkins/main.tex)
illustrates the extra prime with curve 1849.c1. The
[integer checks](../../unpublished/watkins/verification/fields.py)
use the stored equation and test the Kummer element at both
dyadic places and at the inert prime. The general argument does
not depend on the example.


## Finiteness and characteristic zero

We need finiteness of **invariants** over \(O\). If a special-fibre
curve exists, normalize after finite extension. Its traces vary
since the marks are roots of monic polynomials over the trace
ring (at ordinary 2 use the local Frobenius trace and determinant).
It lifts after ramification to a matrix curve. Indeed factor a
nonzero rank-one matrix \(u\) over the DVR using an entry of least
valuation, and after ramification distribute that valuation so
both vectors vanish residually. If \(u=0\) use zero vectors. All
homogeneous relations hold, since one can multiply a relation
by opposite monomials to reach weight zero, or set both vectors
zero when \(u=0\). The same argument applies to coefficient points.
The varying trace must be absolutely irreducible generically.
Otherwise both characters have trivial inertia at 2 by the local
charts, and bounded inertia at the finitely many odd primes by
local class field theory (the wild parts have odd order and the
tame abelian inertia quotient is finite). By Kronecker–Weber
they would be constant.

Use the [special-fibre case](HECKE_WATKINS_ADDITIVE.md#propagation-at-finite-level)
of [FM, Theorem 5.1](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf),
with the modular seed \(F\), in the **marked** case. As in the
[additive comparison](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison)
use the seed side of §7.4 with the [tree estimate](HECKE_WATKINS_TAME_TWO.md#the-size-of-a-hecke-component)
for its dimension. At the distinguished dyadic
place only a common line is needed. Take three generators
\(x,y,z\) of the local maximal pro-two quotient by Kummer theory
and the Frattini quotient. Impose on lifts the four conditions
\[
 T(x)=T([x,y])=T([x,z])=T([y,z])=0.
\]
Take \(d_A>u_A+4\). The [curve test](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison)
now applies. The local reduction on a stable lattice on the
chosen curve is an extension of trivial characters, so the image
is pro-two. For determinant-one matrices \(U,V\) the commutator
condition gives \(\det(UV-VU)=2-T([U,V])=0\). In a diagonal
basis with distinct eigenvalues this forces an off-diagonal entry
of \(V\) to vanish. In upper Jordan form it forces the lower left
entry to vanish. Thus each pair shares a line geometrically.
If \(x\) is nontrivial unipotent its unique line works. Otherwise
\(x=1\) and a common line of \(y,z\) works.

In both layers allow all places over
\(\Sigma\cup T\) from the [field construction](#fields-for-the-strict-selmer-bound). The seed cuts therefore give finite images at
every allowed odd place upstairs. The seed curve enters a
transverse chart. Our curve enters such a chart directly. It stays absolutely
irreducible on the first abelian two-extension. Otherwise an
invariant line and its translates give a global line, an invariant
pair permuted transitively, or scalar restriction. The last is
excluded by distinct residual characters there, the pair by
trace zero on a quadratic coset, incompatible with the cubic
residual trace. At the distinguished dyadic place take the
invariant line just obtained for the seed, or one supplied
by the local character pair for our curve. Generate a stable lattice
by the global orbit over that first field of a vector on the
line. The orbit spans the ambient vector space by irreducibility,
and compactness bounds it in a lattice. In the lattice generated
by this orbit the vector is primitive, since otherwise the whole
orbit would reduce to zero. Its reduction generates the residual
representation, so the marked line misses every globally invariant
residual line. The ratio of order three stays nontrivial on a
subgroup of two-power index, so restriction is injective on
extension classes. Thus this persists under restriction, and
transporting the line gives all marked lines as in §7.4.

Here is the dimension check from
[Lemma 11.1](../../unpublished/watkins/main.tex). Write \(d,m,u\)
for the degree of the second field, number of marks and number
of allowed odd places there. Take \(d>2m+u+1,\ m>u+1\) when
marked. The residual action is trivial at a mark because a
global line and its transverse local line split that restriction.
Moving the marked line and lifting the determinant-one upper
triangular matrices gives one slope and six tangent parameters
with at most two obstruction equations by local duality. The
relative global count over the real and marked places gives
at least \(3-6m\) more generators than relations. In the two
obstruction tests, restriction on \(H^2\) is onto since an
omitted place over 11 can cancel the global invariant obstruction
by local duality. Thus the
completed chart has a presentation with net count at least
\(2d+5m+3-6m=2d-m+3\). By [connectedness](https://stacks.math.columbia.edu/tag/0ECR)
the intersections needed have dimension at least \(2d-m+2\).

In the reducible locus, fix the diagonal characters and the
global line. A moving transverse line at a mark forces the
upper extension to vanish locally in the relative tangent.
The [strict Selmer bound](#fields-for-the-strict-selmer-bound), one
coboundary, the character dimension at most one by the same
unit argument and \(1+m\) line parameters give at most
\(2d-2m+u+3<2d-m+2\). Without marks use \(d+u+3<2d+2\).
Thus the generic point of each chosen intersection is
absolutely irreducible. The [trace chart lemma](HECKE_WATKINS_ADDITIVE.md#trace-charts-in-characteristic-two)
applies directly in the completion. Forgetting the frame
and lines costs at most \(3+m\) dimensions. Imposing the \(u\) odd traces leaves dimension at
least \(2d-2m-1-u>d\) on the closed trace image. This gives
the curves required to iterate vertical propagation. The two
orientations of a residual extension meet at the split point
by scaling the cocycle to zero and letting the marked lines
vary in the transverse open set. This uses no family assertion
of FM Theorem 7.1 for a vertical component.

After the further base change the trace
still varies by the monic trace-of-powers identity. The dyadic
pseudo is unramified in characteristic two. Use the inverse
cyclotomic determinant in FM as in the additive comparison.
The [single compact-open test](HECKE_WATKINS_TAME_TWO.md#a-single-compact-open-test)
covers the scalar and distinct unramified cases. Thus \(A_0\) is
finite by complete Nakayama.

At irreducible characteristic-zero points, FM Theorem 1.1 and
the [generic argument with unrestricted odd places](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison)
give weight-two packets. CM is impossible by the same quadratic
coset test. At \(R\) and at multiplicative 2 the prescribed
eigenvalues exclude zero monodromy by the same Whittaker test. At \(U\) use the
same Swan bound and depletion. Newton–Thorne and the local
infinitesimal arguments there and in the
[signed comparison](HECKE_WATKINS_SEMISTABLE.md#the-comparison-with-the-full-hecke-order)
give only conjugations. All marks are simple. In the slice this
leaves exactly the one-dimensional torus orbit, free at these
points, since opposite nonzero entries occur. On inverting a
nonzero product the weight spaces are trivialized by a unit of
weight one, so the invariant points are simple. In detail the
entries on a fixed-weight component are polynomials in a chosen
weight-one unit and its inverse over localized invariants.
Infinitesimal invariant lifts therefore lift to matrices, fixing
that unit at its given value. Matrix identities and continuity
can also be checked by the convergent expansions in \(z,u\) times
finitely many fixed-weight monomials. Thus on the product of
these field factors the integral image of \(A_0\) is a quotient
of the full Hecke order. Send good traces to their values by
Chebotarev, odd signs and \(U_2\) at multiplicative 2 to the
marks and \(U_p\) at \(U\) to zero. At good 2 the unramified
unit root is recovered by Hensel from \(T_2\). The traces and
marks generate as above.


## The integral functional

Impose only the independent cones in \(L\) to obtain \(T\). In
the additive variants also impose the separate fixed-sign dyadic
factor in its own variables. Keep traces on the cones, signs and
all other equations in \(f\). Put \(j=\operatorname{codim}_L T\),
\(e=\# f\), so \(j+e=N=n-1\). Over \(T\) use the Koszul complex
\(K=K_T(f)\) in nonpositive degrees, generators weighted as their
equations. A weight-zero class \(\Theta\) in
\(\omega_T=\operatorname{Ext}^j_L(T,\det\widehat\Omega_{L/O})\)
gives the composite
\[
           K\longrightarrow T[e]\longrightarrow
                   \det\widehat\Omega_{L/O}[N].
\]
The first arrow projects onto the last exterior power, of weight
zero by (C2). The second is a cocycle on a homogeneous resolution,
obtained by lifting weight generators and then projecting the
representative in finite jets. It kills the incoming differential
even if the resolution continues. Only the class modulo
\((f)\omega_T\) matters. Move each \(f_i\) back to \(K\), where
multiplication by it is null homotopic by exterior multiplication.
Use coefficient classes of the opposite weight. This also works
after inverting invariants.

Here is the extension argument used twice below. For an
equidimensional quotient \(R\) of codimension \(j\) in a regular
local ring, its canonical module has depth at least \(\min(2,h)\)
at every prime of height \(h\) in \(R\). Dualize a free resolution.
It is exact below \(j\) by grade. Locally the cokernel into degree
\(j\) has depth at least \(h\) by the depth lemma in ambient
dimension \(j+h\). Its image in the next free term is torsion
free, so its kernel has the stated depth. Vanishing of local
cohomology in degrees zero and one thus extends canonical classes
uniquely over closed subsets of codimension at least two.

Write the rows of an independent two-by-\(l\) cone as \(x,y\).
All our \(l\) are even. On the chart \(x_i\ne0\) write
\(y_j=t x_j\). For \(0\le k\le l-2\) take
\[
                       t^k\,dx_1\cdots dx_l\,dt .
\]
On the opposite row chart \(x_j=s y_j\) this becomes
\(-s^{l-2-k}\,dy_1\cdots dy_l\,ds\). Hence it is regular away
from the vertex. In the cyclic basis the columns occur in pairs
of matrix columns. The top entries have weights \(0,1\) in each
pair and \(t\) has weight \(-1\). Choose \(k=(l-2)/2\) to make
the form invariant.

For the numerator relative to the \(l-1\) pivot equations
\(p_j=x_i y_j-y_i x_j\), use \(y_i=t x_i\) and
\(y_j=t x_j+p_j/x_i\) for \(j\ne i\). The Jacobian in the
\(y\)-variables is \(\pm x_i^{2-l}\). Thus the numerator is
\[
                x_i^{l-2}t^k=x_i^{l-2-k}y_i^k                     \tag{C4}
\]
up to sign. For two matrices (\(l=4\)) this says simply
\(x_i y_i\) in the cyclic case. In the strict case choose the
endpoint giving the pure power of a least-valuation entry.

Here are the ring details for using these forms together.
The cone is finite free over the variables
\(x_1,y_l,x_{i+1}-y_i\ (1\le i<l)\). Indeed, modulo these
linear forms the minors kill every quadratic monomial. The two
rows become \((0,t_1,\ldots,t_{l-1})\) and
\((t_1,\ldots,t_{l-1},0)\), and a minor moves the two indices
apart until one hits the zero boundary. Thus \(1\) and lifts of
the \(l-1\) linear variables span over the parameter ring by
graded induction. In degree \(j\) the monomial basis obtained by
pairing row and column indices has size
\((j+1)\binom{j+l-1}{l-1}\), exactly the coefficient of
\((1+(l-1)X)/(1-X)^{l+1}\). This proves freeness over \(O\)
with the stated parameters, and completion preserves it.

Consequently the product \(T\) is finite free over a power series
extension of the separate dyadic factor \(D\) (use \(O\) when \(D\) is absent), of the
claimed pure codimension in \(L\). Setting a cone to its vertex
costs \(l+1\) dimensions. Off these vertices combine the cone
forms with the given dyadic class and the volume on the remaining
variables. This is adjunction for the pivot equations over \(D\).
More explicitly, extend a resolution of \(D\) by flat base change
and use the Koszul complex of the pivot equations, which solve
independent variables over \(D\) on the polynomial charts. The
calculation persists under flat completion at the original closed
point followed by localization. The two row formulas agree on
overlaps, so the resulting section of \(\omega_T\) extends
uniquely by the depth argument above. In the
cyclic case it has weight zero since the remaining ambient
variables have total weight zero. This supplies \(\Theta\).


Take weight zero term by term and trivialize the ambient volume.
This gives \(C_\bullet=K_0\to L_0[N]\), with \(H_0=A_0\).
All homologies are finite over \(O\). Before taking weight zero
they are finite \(T/(f)\)-modules by the Koszul homotopies, and
fixed weights are finite over \(A_0\).

Here are details on the normalization that converts this map
into an integral residue. Write
\(B=O[[z,(u_{ij})]]\) with independent entries, of relative
dimension \(a\), and \(q=a-N=(m-1)^2\). The Segre quotient
\(L_0\) has an integral canonical class in
\(\operatorname{Ext}^q_B(L_0,\Omega_B^a)\), with continuous
relative differentials, given off the vertex by
\[
  \omega=\iota_{\mathcal E}\Omega,\qquad
  \mathcal E=\sum b_i\partial_{b_i}-\sum c_i\partial_{c_i},
  \qquad\Omega=dz\,db\,dc .                                          \tag{C3}
\]
Indeed start over the polynomial ring. On any \(u_{ij}\ne0\)
one has a free multiplicative coordinate \(b_i\) and quotient
coordinates \(z,b_k/b_i\ (k\ne i), b_i c_j\) (all columns).
The equal list sizes give \(\Omega=\pm d\log b_i\wedge\omega\)
with \(\omega\) the ordinary coordinate volume there. This is
the adjunction identification of Ext by the Koszul resolution on
the solved minor equations. The vertex
has codimension \(2m-1\ge3\), so the depth argument above gives
extension. The pivot calculations persist in continuous differentials
after completion.

Place chain degree \(i\) in cohomological degree \(-i\). Composition
with this class gives
\[
 C_\bullet\longrightarrow L_0[N]\longrightarrow \Omega_B^a[a].
\]
The composite corresponds to an integral \(O\)-linear functional
\(\Lambda:A_0\to O\). Here is an explicit justification of the
duality used in this assertion. For a finite \(O\)-module \(M\)
with continuous local \(B\)-action the Ext groups into \(\Omega_B^a\)
vanish below \(a\) and in degree \(a\) give
\(\operatorname{Hom}_O(M,O)\). For free \(M\) use the Koszul
resolution on \(X_i\otimes1-1\otimes X_i|_M\) on \(B\otimes_O M\),
where \(X_i\) are the variables of \(B\). Evaluation in each
variable is exact by power series division since the actions are
topologically nilpotent. Dualize and evaluate the transpose matrices
in the same way, pairing with the coordinate volume. For torsion
use a composition series and the regular local Koszul resolution
of the residue field, then separate free quotient from torsion.
Truncation by homology now gives the assertion, since contributions
of \(H_i\) for \(i>0\) in total degree \(a\) or \(a-1\) involve
Ext below \(a\). This construction commutes with localization at a
generic section. On a simple section it pairs the Koszul complex
on translated coordinates with their volume with value one.
Replacing the equations by a different regular system thus divides
the numerator by the corresponding Jacobian determinant. These
statements follow also by comparing top exterior powers in the
two Koszul resolutions.

### Why reducible points contribute zero

We show the composite above is zero locally over every reducible
characteristic-zero point, including possible thickening. Choose
the diagonal representative, with lines ordered for this paragraph
so the cyclotomic line at 2 is first. Both characters are globally
finite order times powers 1 and 0 of the cyclotomic character.
Indeed their restrictions on dyadic inertia have this form by
the chart. Removing the powers leaves characters of bounded
conductor by abelian class field theory. The ratio for the lower
entry is consequently \(\theta\chi_{\rm cyc}^{-1}\) with \(\theta\)
finite order.

There is no lower off-diagonal tangent in the slice at this
diagonal point. Locally at 2 such a deformation is a coboundary,
since the distinguished image line lifts by the nonzero trace
of a cone matrix and projecting away its shear kills the lower
entry. Globally, after restriction to a number field splitting
\(\theta\), we have a class in \(H^1(-,\mathbf Q_2(-1))\) trivial
at 2. At every odd place the local group is zero by local duality
and Euler characteristic. Thus it is unramified outside 2 and
strict there. This strict group vanishes by
[Rognes–Weibel, Theorems 4.9(a) and 4.10](https://sites.math.rutgers.edu/~weibel/archive/papers-dir/RognesWeibel.pdf#page=22)
with \(i=2,\ \ell_{\rm coeff}=2\) over the ring of 2-integers.
Indeed the dual strict group for \(\mathbf Q_2/\mathbf Z_2(2)\)
is zero. Pass to rational coefficients by clearing denominators
and killing any local torsion, and descend by corestriction.
The slice kills the remaining coboundary by the eigenvalue
difference at \(g_*\). There is no independent lower mark. The strict vanishing used
here is \(\ker\beta^1(R;\mathbf Z_2(-1))=0\) in the notation of
Rognes–Weibel, dual to \(\ker\beta^2(R;\mathbf Q_2/\mathbf Z_2(2))\).
The integral local class at each real place is also killed by
multiplication by two.

For the scheme-theoretic consequence, localize the weight modules
at the corresponding prime of \(L_0[1/2]\), which has \(u=0\).
Each lower-weight equation of weight \(-1\) is a linear combination
of the \(c_j\) with invariant coefficients, using here the ordering
just chosen. Their coefficient matrix at the diagonal point has
full column rank by the tangent vanishing, including the minors
among the equations. Hence **all** \(c_j\) belong to the localized
equation ideal, with homogeneous expressions. This argument only
inverts invariant units at that point.

In the dyadic cone choose the first entry in the first column
of a matrix of nonzero trace at the diagonal point as pivot.
It is an invariant unit there. In \(T\) the lower entry of
this column lies in \((f)\), hence so does the slope \(t\).
Since \(l=4,6\), the middle exponent in (C4) is positive.
Thus \(\Theta\in(f)\omega_T\) locally, including at the vertices
of other cones. Indeed first extend the product of the other
forms by depth and then use the regular dyadic pivot chart.
Exchanging the axes gives the same middle exponent. The Koszul
homotopy above kills the entire reducible contribution, even on
a thickening.

### Evaluation at the elliptic point

At the elliptic section every cone has a pivot of valuation \(a_p\)
at \(p\in R\) as in (9), and of valuation 1 at 2. In each case
the two entries of a least-valuation column have the **same**
valuation. Indeed the common image line is defined over
\(\mathbf Q_2\) in the original binary lattice, and its primitive
vector has both coordinates units in the conjugate eigenbasis.
Take a pivot in that column. Form a matrix \(J\) of \(n-1\) rows
in the \(n\) ambient coordinates by differentiating \(f\) and
the pivot minors on each cone, dividing each of the \(l-1\)
minor rows by \(2^{a_p}\), with \(a_2=1\). These rows are integral.
In characteristic zero the kernel is the orbit line by the
infinitesimal comparison, hence all rows are independent by (C2).
The orbit vector has entry ideal \((2)\). All nonzero weights
vanish residually, and the conjugation calculation with \(F[4]\)
(or the real cone coordinates themselves) gives an entry of
valuation one.

Let \(j_0\) be the minimum valuation of maximal minors of \(J\).
On the product-inverted chart the complexes reduce to the Koszul
complex on the transverse equations. The selected form
evaluates by (C4) with valuation \((l-2)a_p\) per cone. Before
row division the cofactor vector of the equations is a multiple
of \(\mathcal E\) with multiplier of valuation
\(j_0+\sum(l-1)a_p-1\), by primitivity of \(\mathcal E/2\).
Equivalently wedge the undivided rows and compare with (C3).
This multiplier is the Jacobian on the quotient in the chosen
volume. For weighted equations this computation can be made by
dividing each by a weight-one coordinate to its weight on that
open set. Their differentials at the zero acquire only the
corresponding powers, cancelled by changing the Koszul basis
and using the weight-zero form (C4). Hence for the elliptic
projector \(e_F\) in the generic invariant algebra we obtain
\[
             -v_2\Lambda(e_F)=j_0+\sum_{\rm cones}a_p-1.              \tag{C5}
\]
In particular the orbit contributes a **loss** of one.
No primitivity of a projected linear form on the entire Hecke
block is presumed.

Since the reducible factors contribute zero, \(\Lambda\) descends
integrally to the image on irreducible packets. Indeed an element
in the kernel has value zero after inverting two and the target
is torsion free. The normalized projector at the exact-level
elliptic form maps to \(e_F\) by trace separation and the chosen
marks. Its denominator in the full Hecke order is at least (C5).
Apply [Agashe–Ribet–Stein, Theorem 2.1 and Remark 5.3](sources/agashe-ribet-stein-modular-degree-congruences.pdf)
as in (2), since \(4\nmid N_F\), and factor through the optimal
curve. This bounds \(v_2(m_F)\) from below by (C5).

## Binary nullity and the degree

Before imposing the divided rows we obtain the following dimension
of binary solutions to the differentials of \(f\), at least
\[
                        d+(r+\ell+1+\delta)+(r+1).
\]
In fact lift \(P\) by the trace-zero plane section, add scalar
characters supported on \(-1,R,U\) and also 2 if \(\delta=1\),
and vary the \(r+1\) marks independently. At scalar ordinary 2
the unit-entry test follows from the
[ordinary equations](HECKE_WATKINS_LOCAL_DEFECT.md#the-two-dyadic-charts).
At scalar multiplicative 2 and the odd scalar places all binary
matrix characters are allowed with these marks. At infinity
trace zero follows from the determinant. Adjust representatives
uniquely by the two off-diagonal coboundaries at \(g_*\). There
is no further loss from a trace-one conjugation since the global
centralizer contains a trace-one matrix. Thus these are independent
actual dual-number solutions.

Charge three rows at each odd cone and three at good 2. At
multiplicative 2 charge at most four of the five. In a Tate basis
the divided rows are \(w_1dY_i-w_i dY_1\) for \(2\le i\le6\)
as in [the five-row computation](HECKE_WATKINS_SEMISTABLE.md#the-five-dyadic-rows).
Here \(dY_5=0\) on our subspace because the lower left entry on
the generator dual to 2 is the valuation bit of the pairing with
the toric point. Also \(w_5=0\bmod2\), since that generator fixes
\(i=\sqrt{-1}\) and its cyclotomic difference is divisible by four.
These ranks are basis independent. The span of the divided pivot
rows is the span of all minor differentials divided by the common
entry depth, by elimination with a minimum-depth pivot.

It follows that the binary kernel of \(J\) has dimension at least
\(d+\ell-r-1\). Each maximal minor therefore has valuation at
least \(d+\ell-r-2\), losing one for the rectangular matrix.
Since \(\sum a_p\ge r+1\), (C5) gives
\[
                            v_2(m_F)\ge d+\ell-r-2+r+1-1
                                         =d+\ell-2 .
\]
Finally [the twist increments (4)–(5)](HECKE_WATKINS_ADDITIVE.md#degree-change-and-proof-of-the-theorem)
cover every localization cost of (C1). This proves (C).
\(\square\)

For the case \(\ell=1,\ \sigma=1,\ h_K=2\), \(d\ge4\) already from
virtual units, so the argument gives at least three powers of
two on the base eigenline even before any extra allowed
valuation directions.

## Cyclic image with cubic inertia and its twists

Untwist the odd additive primes unramified in \(K\) as before
and take the dyadic order-three base by DFV. Use \(F\) for this
base. By the [local classification](HECKE_WATKINS_TAME_TWO.md#local-models-and-the-weil-extension)
the local image on \(V\) is unramified \(C_3\), since neither
a transvection nor local \(S_3\) can occur. Now let \(P\) impose
**no** test at 2 and \(d=\dim P\). The mod-four real class
still belongs to \(P\). Thus (C1) holds without any dyadic loss.

In the weighted presentation replace the dyadic cone and mark
by [chart (T)](HECKE_WATKINS_TAME_TWO.md#varying-the-framed-lattice)
in the actual global frame. Its two matrices have conjugation
weights and its scalar parameter and five equations have weight
zero. It has relative dimension four as required. Use the same
two global slice equations. The equation count (C2) is unchanged.
There are no FM marks since the local character ratio is nontrivial.
The [unmarked propagation and distinct-character exclusion](HECKE_WATKINS_TAME_TWO.md#global-comparison-and-twisting)
apply with the count above for \(m=0\) and \(d>u+2\). The
extension families still meet at the split point. Reducible special-fibre curves
are constant by the unramified dyadic pseudo as before.

There are **no reducible characteristic-zero points**, by the
irreducible dyadic Weil representation. Use the same generic
infinitesimal argument with this chart. All packets have the same
dyadic representation with \(U_2=0\). Thus use (8) with
\(\epsilon=0\) in place of Agashe–Ribet–Stein. The integral Hecke
image is generated by traces and the remaining marks. If working
over \(O\), the same projector comparison follows by taking the
image of the original integral Hecke order on these packets and
all their coefficient conjugates. Its integral projector maps
to the one tested by the \(O\)-linear functional.

Use (C3)–(C5) with only the odd cones, allowing their tensor
product to be empty. Include the five dyadic equations among
\(f\). At the elliptic point four differential rows are primitive
after elimination and one has common factor 2 by the gradient
calculation for \(bc=4v(S)\). Divide the latter by 2, adding
one to the right of (C5) for this division. The five rows
thereafter impose exactly the saturated dyadic tangent. Before
requiring saturation we can start with the entire unrestricted
local representation problem at 2. On cocycles the cost of
requiring the saturated subspace is at most \(7-4=3\), by the
dimension in (9) with \(d_2=0\). For any surviving cocycle the
dyadic coordinates exist uniquely because the chart is a framed
quotient. Equivalently first select the global binary deformations
meeting this local subspace, then use their images in the
presentation. The \(d\) plane dimensions, \(r+\ell+2\) scalars
and \(r\) odd marks consequently leave nullity at least
\(d+r+\ell+2+r-3-3r=d+\ell-r-1\).
Thus the degree exponent at \(F\) is at least
\[
               d+\ell-r-2+\sum_R a_p+1-1\ge d+\ell-2 .
\]
The odd twist factors are those of (4), while the dyadic factor
is nonnegative by the [order-six transfer](HECKE_WATKINS_TAME_TWO.md#global-comparison-and-twisting)
using [the integral lift of §14.1](../../unpublished/watkins/main.tex). For clarity, if the twist at 2
is unramified the factor is zero, and otherwise both squared
coefficient series there are 1. The odd isogeny argument at the
base uses only transitivity. Combining with the real test proves
(C) in these cases also. \(\square\)
