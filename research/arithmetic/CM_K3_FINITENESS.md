# Effective finiteness of CM K3 surfaces and hyperkähler varieties

Fix an embedding of the algebraic numbers into \(\mathbb C\). Count geometric
isomorphism classes admitting **some** model over **some** number field of
degree at most \(D\ge1\). Take the union before counting. We impose no
condition on reduction or on the square of a starting polarization.
CM means a commutative Mumford–Tate group on the transcendental rational
\(H^2\), equivalently on \(H^2\) since the remaining summand is Tate.
We work with smooth projective varieties. Fix the deformation type at a
complex embedding, as in [FLTZ, §9](https://arxiv.org/pdf/2203.10391v2#page=36).

**Theorem (Polynomial CM counts).**

For K3 surfaces the number is at most
\[
  2^g(a_g cD)^{a_g}P(D)
  \ \le\ 2^g(a_g c)^{a_g}P(1)D^{(g(M+1)+M)a_{2g}+1262a_g},
  \qquad
  g=2^{27},\quad M=(2g)^2,\quad c=2\cdot3^{784}.                  \tag{1}
\]
Here \(a_j=\operatorname{ack}(6,j+9)\) in Mathlib's convention and
\(P\) is the explicit polynomial in
[the K3 isogeny argument, (2), (5)–(10)](K3_ISOGENY_CLASSES.md#putting-the-bounds-together).
For each fixed \(K3^{[n]}\) or \(\mathrm{Kum}_n\), \(n\ge2\), and for
OG6 and OG10, the corresponding bound is the polynomial (4) below.

The [period bound](#integral-periods-from-the-discriminant) gives a
second proof with a polynomial-size **enumerable** cover. It bounds
the discriminant of the integral Hodge endomorphism order, including
nonmaximal orders. The [equations argument](CM_K3_EQUATIONS.md)
turns that cover into projective models over number fields and a recursive
bound on their coefficient heights. Only the first proof uses the
cardinality clause of the arithmetic input.

[Orr–Skorobogatov, Theorem B, Lemma 4.3 and Proposition 4.4](https://arxiv.org/pdf/1704.01647#page=2)
pass from a common ambient period to finitely many surfaces.
[Fu–Li–Takamatsu–Zou, Theorem 1.10](https://arxiv.org/pdf/2203.10391v2#page=6)
give geometric birational finiteness for \(b_2\ge4\) and isomorphism
finiteness for \(b_2\ge5\) in a fixed type. We quantify the latter in
the four indicated types. [Goel, Theorem 1.2 and Question 6.1(3)](https://hexagonmath.org/pdf/2612.01229v1#page=25)
distinguishes isolated CM points on a proper subvariety in fixed degree
from bounded-field-degree surfaces across all polarizations. We address
the latter. Our \(D\) bounds a field of the variety. For the height convention see the [geometric bound](CM_K3_EQUATIONS.md#what-the-height-bound-measures).

## From orders to isogeny classes

Write \(U_j(e)=(a_j e)^{a_j}\). The [retained statement](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean)
has the quantifiers \(\forall j,e\ \exists S\ \forall K,A\).
For all abelian \(j\)-folds with a model of degree at most \(e\),
the geometric rings are isomorphic to members of this **same** set of
size at most \(U_j(e)\). Each order has nonzero absolute regular trace
discriminant at most \(U_j(e)\). We use the first existential following
the field and dimension hypotheses, the one for the geometric pullback.
See [the statement and proof bridge](K3_UNIFORM_POLARIZATIONS.md#the-endomorphism-input)
for the external theorem and trace convention. Rigidity identifies geometric
and complex homomorphisms as in [the product argument](K3_ISOGENY_CLASSES.md#a-short-isogeny-in-the-geometric-hom-lattice).

**Lemma (CM isogeny classes).**

At most \(2^g U_g(e)\) complex isogeny classes of CM abelian \(g\)-folds
have a member admitting such a model.

*Proof.* Let \(H=H_1(A,\mathbb Q)\). A polarizable CM structure is a
representation of a rational torus. Over a splitting field it decomposes
into character spaces. Each rational simple constituent is one Galois
orbit of characters, each occurring once. Indeed over the splitting
field take a line in a weight space defined over its character field
(the weight equations are defined there) and descend the direct sum of
its conjugates. Its endomorphisms are the equivariant tuples of scalars
on these lines, a field \(F\) of degree the orbit size. The constituent
is a line over \(F\). Complex conjugation exchanges the two homology
types. The weight-one polarization gives the CM involution on \(F\).
More explicitly the adjoint preserves the field, and on its complex
eigenlines it acts on real endomorphisms by complex conjugating the
eigenvalues, by the positive polarized metric. No real embedding is
possible since the two types are distinct.

By the complex torus description of homomorphisms (clear denominators),
\[
  \operatorname{End}^0(A)=\operatorname{End}_{\rm Hdg}(H)
       \simeq\prod_i M_{m_i}(F_i),\qquad
       \sum_i m_i[F_i:\mathbb Q]=2g .
\]
The commutant here is that of the Mumford–Tate torus by its defining
minimality. The abstract algebra determines the multiset of fields
and multiplicities by its simple blocks, including repeated isomorphic
blocks. Order the blocks once. On \(F_i\) the choice of one embedding
from each conjugate pair for the first type determines the Hodge
structure. Repeat it \(m_i\) times. This gives at most
\(2^{\sum_i[F_i:\mathbb Q]/2}\le2^g\) possibilities, even allowing
imprimitive types and duplicate presentations. For instance a power of
one CM elliptic curve costs at most two choices, independent of the power.
A rational Hodge isomorphism gives an isogeny. Tensor the common ring
list with \(\mathbb Q\) to finish. \(\square\)

Both ambient lifts below are CM. After twisting, the orthogonal period
is the transcendental structure plus trivial summands. Its circle lies
in a rational torus. In GSpin the inverse image of that torus is a
central extension by \(\mathbb G_m\), with torus identity component.
Indeed its unipotent radical maps trivially and its derived semisimple
group lies in the central kernel, hence is trivial. The spin Hodge map
lands there, including its weight scalars. This proves the needed
direction of [FLTZ, Lemma 9.1](https://arxiv.org/pdf/2203.10391v2#page=36)
for either regular representation.

## Counting polarized images and their fibres

For \(M=(2g)^2\) set
\[
 \begin{split}
 W_g(e)&=(2g M)^2 M^M(4g)^{2M}a_{2g}^{a_{2g}}e^{a_{2g}},\\
 J_g(e)&=W_g(e)^{g(M+1)}(1+2W_g(e))^M .
 \end{split}                                                     \tag{2}
\]
By [the small map and polarized targets proposition](K3_ISOGENY_CLASSES.md#a-short-isogeny-in-the-geometric-hom-lattice),
\(J_g(e)\) bounds principally polarized targets in one unpolarized
isogeny class, over all fields together. Choose a counted lift as the
reference separately in each nonempty class. Its product with any other
lift in that class has field degree at most \(e^2\), as already accounted
for in (2). The principal forms need only exist geometrically.

For K3 use the [full lift](K3_UNIFORM_POLARIZATIONS.md#one-lift-at-fixed-level)
with \(e=cD\) and the [principal form](K3_ISOGENY_CLASSES.md#the-full-clifford-lattice).
For one fixed polarized target, [the fibre lemma](K3_ISOGENY_CLASSES.md#recovering-the-k3-surfaces)
bounds the number of pairs of square at most \(Q_*\) by \(F_0F_1\).
Every surface has such a primitive ample class by the uniform degree
theorem. The product \(J_g(cD)F_0F_1=P(D)\) counts the entire fibre
over one **abelian isogeny class**. This application uses the proof of
the fibre lemma, without requiring the converse to the comparison of
transcendental structures. Multiplying by the preceding lemma proves (1).

For the other types use the notation \(b,\delta,I,B\) of
[the four-type table](HYPERKAHLER_SHAFAREVICH.md#geometric-inputs), and put
\[
 t=2+8b,\quad s=t+2,\quad g=2^t,\quad m_0=(96\delta)^{b^2},
 \quad e=m_0D,\quad
 Z=g^s(2g)^{(2g)^2}U_g(e),\quad P_0=\delta Z.                     \tag{3}
\]
Use \(Q_0,C_{\rm ext}\) from [the chamber and extension bounds (3)–(5)](HYPERKAHLER_SHAFAREVICH.md#small-ample-classes-inside-a-prescribed-chamber).
One integer polynomial bound is
\[
  P_\tau(D)=2^g U_g(e)J_g(e)(1+2gs)^{16g^4} C_{\rm ext}(Q_0).
                                                                    \tag{4}
\]
Take \(C_\tau=P_\tau(1)\), \(A_\tau=\deg_D P_\tau\), as all coefficients
are nonnegative. For example, with \(q=2(b+1)\), \(u=1+bq\), the degree is
\[
 [g(M+1)+M]a_{2g}+
 [1+2ub^2+(u+q)b+(1+2ub)b]a_g .
\]
Indeed \(Q_0\) has degree \(qa_g\) and \(R_1\) in the extension bound has
degree \(ua_g\).

Here is the integral normalization needed in (4). The
[even lift](HYPERKAHLER_SHAFAREVICH.md#a-single-ambient-lattice-and-a-bounded-field)
has lattice \(C^+\) for the sign-reversed even unimodular lattice of rank
\(s\), and alternating form given by regular trace on \(C^+\) with the
unit \(\alpha=f_1 f_2\). On the **full** Clifford algebra set
\(m=2^{s/2}\), \(N=2^s\). The trace divided by \(m\) is integral by the
matrix trace argument in the principal form lemma. The determinant of
the divided pairing with reversal has absolute value
\(m^N 2^{-sN/2}=1\), by the same orthogonal monomial calculation since
\(s\) is even and the signed lattice unimodular. Insertion of \(\alpha\)
is an integral automorphism. Even and odd monomials are orthogonal
for this pairing, since odd products have zero trace. Thus both
integral blocks are perfect. For an even element the two regular traces
are equal by right multiplication by \(f_1\), a parity-changing unit.
The restriction is therefore \(2/m\) times the given even Riemann form,
with unchanged positive sign. It is principal, also at two.
Multiplying back recovers the original polarization, so the
[projector count](HYPERKAHLER_SHAFAREVICH.md#the-trace-determinant-without-reduction-hypotheses)
can use \(d=1\) in the metric argument. Indeed the adjoints and projection
are unchanged and the metric on endomorphisms is unchanged. Round
\(\sqrt{s}\) up to \(s\). Now apply (2) and the integral extension
count, including its monodromy index \(I\), and forget the ample class.
Complex isomorphism descends to the algebraic closure by specialization.
This proves (4). \(\square\)

## Integral periods from the discriminant

Write \(L=H^2(X,\mathbb Z)\), \(N_X=\mathrm{NS}(X_{\mathbb C})\),
\(T=N_X^\perp\), \(r=\mathrm{rk}\,T\), and use the original intersection
or Beauville–Bogomolov form \(b_T\) on \(T\). Use (3) for the four types.
For K3 set \(b=22,\delta=1,e=cD\), use \(g\) from (1), and take
\(Z=P_0=B(D)\) from [the K3 degree theorem](K3_UNIFORM_POLARIZATIONS.md).
Thus
\[
  |\det T|\le Z,\qquad |\det N_X|\le P_0,\qquad U=U_g(e).
\]

**Proposition (CM order and period bounds).**

The field \(E=\operatorname{End}_{\rm Hdg}(T_{\mathbb Q})\) is CM of
degree \(r\), and for its order \(\mathcal O_T=E\cap\operatorname{End}_{\mathbb Z}(T)\)
one has
\[
                 |\Delta_E|\le |\operatorname{disc}\mathcal O_T|
                     \le U^{4r}.                                  \tag{5}
\]
Use \(B=2\) for K3 and the wall bound in the table for the other types.
There is an algorithm listing polynomially many integral polarized
Hodge lattices covering the varieties in the theorem, with
\[
  0<h^2\le Q=U_{\rm ch}(P_0,B),\qquad
  |\det(h^\perp\cap N_X)|\le QP_0.                                \tag{6}
\]
Here \(U_{\rm ch}\) is \(U(P,C)\) of the
[small vector lemma](HYPERKAHLER_SHAFAREVICH.md#small-ample-classes-inside-a-prescribed-chamber).
The distinguished class \(h\) can be taken primitive and ample. The
list includes the period line in algebraic coordinates. Its construction
uses no oracle for the finite set of endomorphism rings.

*Proof.* The rational Hodge structure \(T\) is simple. A substructure
missing \(H^{2,0}\) is algebraic by Lefschetz \((1,1)\), hence zero.
For one containing that line use its orthogonal complement. Thus the
torus argument of the lemma applies with multiplicity one. There is one
orbit of \(r\) distinct weight lines. They are the images of mutually
annihilating spectral idempotents \(P_1,\ldots,P_r\), summing to one,
conjugate over \(\mathbb Q\). One projects to \(H^{2,0}\) along the
other Hodge types. The adjoint for \(b_T\) restricts to \(E\)
since the form on \(T(1)\) is a Hodge pairing.
It acts by complex conjugation at **every**
embedding because the adjoint on Hodge maps equals their adjoint
for the positive majorant. Indeed they commute with the sign change.
Here the majorant keeps
the form on the real period plane and reverses it on the orthogonal
complement.
The commuting field and its adjoints are simultaneously unitarily
diagonalizable. Thus the involution conjugates each eigenvalue.
It is nontrivial since the \(H^{2,0}\) and \(H^{0,2}\) characters differ.
Its fixed field is totally real and there are no real embeddings.
In particular \(E\) is CM. The \(P_i\) are the coordinate idempotents
of \(E\otimes\overline{\mathbb Q}\) and are Hermitian orthogonal for
the majorant.

### Clearing a projector on the abelian homology

Let \(H_{\mathbb Z}\) be the integral homology of the lift,
\(R=\operatorname{End}(A_{\mathbb C})\), \(u=D_{\rm reg}(R)\le U\).
On complex homology the projection \(p\) onto one of the two Hodge
types is a **central idempotent** of \(R_{\overline{\mathbb Q}}\).
Indeed in the weight decomposition of a torus, the commutant is a product
of full matrix algebras on the weight spaces. The Hodge projector selects
whole blocks. In particular it is defined over algebraic numbers even
though no field of periods has been supplied.

For \(x\in R\), the regular trace of \(px\) is an algebraic integer.
It sums the eigenvalues of left multiplication by \(x\) on the selected
blocks, a submultiset of the eigenvalues on the integral order.
Inverting the regular Gram matrix in an integral basis proves
\(up\in R\otimes\overline{\mathbb Z}\), where
\(\overline{\mathbb Z}\) is the ring of algebraic integers. The same
holds for \(1-p\). Consequently
\[
                 z\longmapsto pz(1-p)
\]
on \(\operatorname{End}(H)\) has denominator dividing \(k=u^2\).
It selects one extreme type of the endomorphism Hodge structure.
Choose the order of the two factors to select \(H^{2,0}(1)\) on \(T(1)\).
Both [the full](K3_ISOGENY_CLASSES.md#recovering-the-k3-surfaces)
and [the even](HYPERKAHLER_SHAFAREVICH.md#the-trace-determinant-without-reduction-hypotheses)
constructions embed \(T(1)\) **primitively** into the integral endomorphisms
of homology. The restriction therefore has the same denominator bound
in an integral basis of \(T\), by extending that basis. Conjugate the
matrix entries to get
\[
                   kP_i\in\operatorname{End}(T)\otimes
                     \overline{\mathbb Z}\quad(1\le i\le r).      \tag{7}
\]
Here and below integral endomorphisms of a lattice are all linear maps
unless a Hodge condition is indicated.

On the unimodular matrix lattice \(\operatorname{End}(T)\) with trace
pairing, the trace-orthogonal projection to \(E\) is
\(z\mapsto\sum_iP_i zP_i\) by diagonalization. It is rational by Galois
invariance. Its image on the integral lattice is exactly
\(\mathcal O_T^\vee\) for the field trace. Indeed \(\mathcal O_T\)
is saturated, so every integral functional extends and is represented
by an integral matrix. The trace on \(T\) is field trace since \(T\)
has rank one over \(E\). By (7), \(k^2\mathcal O_T^\vee\subseteq\mathcal O_T\),
giving (5) by taking indices and using the squared order index in
the field discriminant formula.

### Enumerating the transcendental data

Give \(T_{\mathbb R}\) the positive majorant just used, with norm
\(\|\cdot\|\) and covolume \(\sqrt{|\det T|}\).
For nonzero \(x\in T\), some \(b_T(x,P_i x)\ne0\). In fact each is,
up to the sign of its real plane, the squared Hermitian length of
the corresponding component of the real vector \(x\).
All conjugates of \(k b_T(x,P_i x)\) have absolute value at most
\(k\|x\|^2\). Its nonzero integral norm implies \(\|x\|\ge1/u\).
By the successive lengths box argument in
[the small map proof](K3_ISOGENY_CLASSES.md#a-short-isogeny-in-the-geometric-hom-lattice),
there are \(r\) independent integral vectors \(v_j\) with
\[
 \|v_j\|^2\le R_T=r^r Z U^{2(r-1)} .
\]
This handles integral isotropic vectors as well as the positive
definite rank-two case.

Loop over even \(2\le r\le b-1\) and integers \(1\le u\le U\).
List the integral Gram matrices \(G\) of signature \((2,r-2)\) with
entries bounded in absolute value by \(R_T\). In the \(v_j\) coordinates
one matrix \(P\) projecting onto the period line is specified by
\[
                     C=kGP,\qquad |C_{ij}^\sigma|\le U^2 R_T       \tag{8}
\]
for every embedding. Its entries are algebraic integers of degree at
most \(r\), since the entire matrix has orbit size \(r\). List them
as roots of monic integral polynomials of degree at most \(r\) with
coefficients of absolute value at most \((1+U^2R_T)^r\), by the
elementary symmetric functions. Recover \(P\) by inversion over
algebraic numbers. In particular the absolute logarithmic projective
height of the line in these coordinates is at most
\(\log(r!\,U^2 R_T^r)\), using any nonzero column of
\(\operatorname{adj}(G)C\). These are **Betti** coordinates.

Keep only orbits of size \(r\) of rank-one, mutually annihilating
idempotents summing to one, with transpose for \(G\) equal to the
complex conjugate on every idempotent. Require that conjugation have
no fixed idempotents and that \(P\) define a positive isotropic
period, i.e. \(b_T(z,z)=0,\ b_T(z,\bar z)>0\) on a generator.
All tests are exact in a common normal closure. To see sufficiency,
observe that the rational diagonal algebra, obtained by solving the commutation
equations with all \(P_i\) over \(\mathbb Q\), is the degree-\(r\)
field of equivariant tuples by transitivity. The transpose condition
makes conjugation equivariant, so this is a CM field. The line and its
conjugate, with their orthogonal complement of type \((1,1)\), define
a CM Hodge structure since the Hodge map lies in the diagonal torus.
No nonzero rational vector is of type \((1,1)\), by conjugating its
vanishing period component. The only two positive lines among the
idempotent images are the period and its conjugate, since all other
lines lie in the negative definite complement.

Enumerate integral overlattices of the span of the \(v_j\) via subgroups
of its discriminant group, retaining absolute determinant at most \(Z\).
This gives \(T\) with its line. For (6) refine the geometric ample
chamber by **all** integral normals with \(1\le-w^2\le B\).
These hyperplanes are locally finite inside the positive cone by
the positive majorant on compact subsets. Choose a subchamber there,
apply the small vector lemma and remove content. The resulting primitive
\(h\) avoids every such hyperplane, and pairing modulo \(h^2\) gives
\([N_X:\mathbb Zh\oplus(h^\perp\cap N_X)]\le h^2\), proving (6).

For a check at rank two take \(G=2I_2\) and period \((1,i)\).
Then \(2P\) has rows \((1,-i),(i,1)\), the other projector is
\(1-P=\bar P\), and the diagonal field in the rational basis is
\(\mathbb Q(i)\) acting by complex multiplication. The integral order
is \(\mathbb Z[i]\) of absolute discriminant four. In this example
\(P\) has a denominator even though the lattice splits into two
orthogonal integral generators. Discarding denominators would lose it.

### Completing the list

Enumerate the geometric algebraic part with its distinguished vector
by the first paragraph of [the integral extension lemma](HYPERKAHLER_SHAFAREVICH.md#counting-the-geometric-fibers)
with \(Q_*=Q\), also for K3 with the substitutions above.
Explicitly, use rank \(b-r\), entries bounded by \(R_1^2\) and
pairings with \(h\) bounded by \(R_1Q\), where \(R_1=b^bP_0Q^b\).
They determine \(h\) rationally. Enumerate integral even overlattices
of the resulting orthogonal sum with \(T\). Require \(T\) primitive,
the full signature and discriminant form of the type, and in the
actual integral complement of \(T\) check the determinant bound \(P_0\),
primitivity and square of \(h\), and absence of the indicated short
negative normals perpendicular to \(h\). This last search is definite.
The lattice test is sufficient by
[Huybrechts, Chapter 14, Theorem 1.5](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=285):
the lattices are even indefinite with discriminant length at most
two and rank at least seven. This also handles the unimodular K3 case.
For a primitive ample square prescribed separately one can substitute
it for \(Q\) in the extension search. In the K3 case exclude just
perpendicular roots.

All integer boxes and polynomial coefficient bounds have polynomial
size at fixed type, the number of entries is bounded, and discriminant
groups of polynomial size need at most \(b\) generators for any
subgroup. These are size bounds on the list, without a running time
claim. Integral Torelli for K3 and the monodromy index in (4) now also
give polynomial finiteness directly from (7)–(8). \(\square\)

## Scope of verification

The arithmetic input is the external project 01 theorem as identified
in the linked bridge comparison. The count and period construction are
internal written deductions. No independent review, formalization of
these deductions or local replay of project 01 is asserted. The
Ackermann constants make even the first nonempty search impractical.
Review should check both lift lattices, the normalization at two, the
two projector restrictions and the positive majorant in (8).
