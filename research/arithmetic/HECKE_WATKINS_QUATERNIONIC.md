# Watkins divisibility for cyclic cubic two-division

**Theorem (Cyclic cubic bound).**

Let \(E/\mathbf Q\) have cyclic cubic two-division field, \(m_E\)
its least modular degree, \(s(E)=\dim_{\mathbf F_2}\operatorname{Sel}_2(E)\)
and \(\ell\) the number of primes ramified in that field. With the
modularity and deformation inputs below,
\[
                 v_2(m_E)\ge s(E)+\ell-1\ge\operatorname{rank}E(\mathbf Q).
\]
In the remaining split cases \(e=8,\ n_2=5,6\) we obtain
\[
             v_2(m_E)\ge d+u-2\ge s(E)+u-1,                    \tag{Q}
\]
where \(u\) counts all odd additive primes and \(d\) is the
dimension of the unrestricted cohomology used in
[(J)](HECKE_WATKINS_WILD_TWO.md#cyclic-cubic-image).

This is an internal argument. It uses the same FM preprint,
local Langlands, Hecke and differential comparisons as (J), and
uses the **cycle** statement of geometric Breuil–Mézard at 2 in
the form specified below. Independent review of these inputs and
of the argument is outstanding.

There are two different quadratic operations. The **ramified
self-twist** within one Weil extension gives a free quadratic
algebra. Passing to its base removes the generic doubling of the
special fibre. There one can divide a suitable volume form by 2.
Returning through the quadratic algebra gives a second division.
The **unramified twist** changes the Weil extension. Its sign
variable contributes a third power in the global determinant and
accounts for the sign of each Whittaker coefficient.

In particular the two extensions do not give a new characteristic-zero
tangent. We construct a primitive fourth vector at one sign by
splitting off three conjugations, and work with both possible ranks
of its plane projection. This avoids having to identify the precise
Kummer intersection or a canonical matrix lattice over the trace base.

## The framed ring and the two special-fibre components

Use the notation of the [wild calculation](HECKE_WATKINS_WILD_TWO.md).
Take trivial local residue, fixed cyclotomic determinant and weights
\(0,1\). Untwist exponent six locally to five throughout the local
proof. This preserves the framed problem up to isomorphism, the
saturated tangent in cocycle coordinates, and the conjugation action.
By [Dembélé–Freitas–Voight, Proposition 6.5.1(a,b)](https://jvoight.github.io/articles/inertial-types-042325.pdf#page=27)
the inducing quadratic field is \(\mathbf Q_2(\sqrt{-1})\) or
\(\mathbf Q_2(\sqrt{-5})\). Denote its character by \(\eta\).
It fixes each Weil extension under twisting by induction from its
kernel. Indeed the inducing inertia character has two distinct
conjugates, so its two lines are permuted as for that induction.
Both extensions differ by unramified quadratic twist and are distinct
by irreducibility on inertia.

Let \(R\) be the reduced flat framed closure for the extension
of the elliptic point over a finite **unramified** coefficient DVR
\(O\) with residue field \(k\) containing \(\mathbf F_4\).
The sign is defined over the ground field since the elliptic packet
is rational. Use [Kisin, Theorem 1.2.2](https://people.math.harvard.edu/~kisin/dvifiles/licm.pdf#page=7)
as in the [trace disk argument](HECKE_WATKINS_TAME_TWO.md#from-the-compact-modules-to-trace-disks).
The generic ring is smooth of relative dimension four in the
completed deformation sense. The determinant accounts for one
unramified parameter, split off locally by its square root.
Specifying the extension selects open and closed generic components.
For example use the interpolating Hecke action of
[Tung, Theorem 5.1.1](sources/tung-1908.06174v3.pdf) on the compact
type. The normalizer element interchanging the ends acts on the
inducing space with the two choices differing by sign. By reciprocity
it gives an operator on the multiplicity line with two distinct
values (compose translation with the inverse of one extension's
intertwiner). Its quadratic identity holds by density. This also
gives the splitting after a coefficient extension, which descends
since the two packet conditions are stable. We use only smoothness
after inverting 2. The normalizer operator here is defined on
compact induction from the Iwahori with the central uniformizer
acting trivially, the quotient appropriate to our fixed central
character. Equivalently one can work before that quotient, where
its square acts by the central uniformizer.

### Cycle comparison

Use [Tung v3, Conjecture 5.1.3 and Corollary 8.0.2](sources/tung-1908.06174v3.pdf)
for the trivial two-dimensional representation of \(G_{\mathbf Q_2}\),
trivial auxiliary determinant character and weight two. The
four-dimensional cycle of the framed special fibre for the entire
inertial type is linear in the Jordan–Hölder multiplicities of its
compact type. Here these multiplicities are twice those at exponent
three.

Indeed both exponents are twist minimal by the nonintegral single
upper break \(n/2-1\), since a character has integral break.
With \(I=K_0(2),\ K=\mathrm{GL}_2(\mathbf Z_2)\) and \(H\) the
edge normalizer including the centre, compactly induce from \(H\)
and use the restriction of the inducing representation to \(I\)
induced up to \(K\). See [Gee–Geraghty, Theorem 3.2 and Proposition 3.7](https://www.ma.imperial.ac.uk/~tsg/Index_files/BMquaternion.pdf#page=7)
and [Loeffler–Weinstein, Theorems 3.3, 3.5–6 and proof on p. 8](https://math.stanford.edu/~conrad/JLseminar/refs/LW.pdf#page=8).
For \(n=2m-1\) the inducing space has the upper unipotent characters
of conductor \(2^{m-1}\) once each, hence dimensions one and two
respectively. Equivalently, inducing its restriction from \(ZI\)
back to \(H\) gives the two extensions, so by reciprocity the
induced compact type detects just these two packets with multiplicity
one at fixed central character. Unramified twisting removes the
central uniformizer restriction. The pro-2 group \(I\) has only
trivial simple reductions. Induction therefore gives one and two
copies of the permutation representation on three letters in the
Grothendieck group. Enlarging coefficients to split types does not
change the comparison, using the residue fibre over a uniformizer.

The two signs have identical reductions as framed quotients by
unramified twisting. Their cycles add in the inertial closure:
the injection into the product has cokernel killed by a power of
2, whose kernel and cokernel under multiplication by 2 have equal
length at the generic vertical points. Thus with \(R_3\) the
single-sign ring [(R)](HECKE_WATKINS_WILD_TWO.md#the-framed-closure-and-its-top-tor-index),
\[
                         Z(R/2)=2 Z(R_3/2).                     \tag{1}
\]
The support of \(R_3/2\) has two parts, each generically reduced.

* Where the Frobenius trace is nonzero, \(q\) is invertible.
  Diagonalize \(X\) after separable extension in (R). Its roots
  are distinct since \(r\bmod2=S\). The trace equations make
  \(Y\) off-diagonal and its entries have product zero. The
  nonzero \(Y\) locus is dense there, with the two choices of
  axis interchanged as necessary. The equations have full rank
  there. The pseudo is an unramified pair, and inertia acts by
  upper unipotents in a common ordering, by the
  [special-fibre argument](HECKE_WATKINS_WILD_TWO.md#the-global-bound-at-split-exceptional-two).
  Inertia is generically nontrivial since otherwise the matrices
  would be generated by Frobenius alone, giving dimension at most three.
* At zero Frobenius trace the four-dimensional part is the
  common nilpotent cone \(D_3\), reduced at its generic point by
  [(V)](HECKE_WATKINS_WILD_TWO.md#flatness-and-the-special-fibre)
  on the nonzero \(Z\) locus. Intrinsically, on three minimal
  pro-2 generators the matrices are \(1+b_iN\) for one nonzero
  square-zero matrix \(N\). Indeed the trace test forces this,
  and the full locus is irreducible of dimension four by the
  parametrization of \(D_3\). Consequently all three amplitudes
  are generically independent once the nilpotent line is normalized.

The rings have pure special fibres in the sense of minimal primes
by flatness, generic equidimensionality and catenarity. No assertion
about embedded primes is needed.

## Three generators

Choose \(B,C,F\) over \(-1,5,2\) in local reciprocity, also
writing the same letters for their matrices. Thus \(B,C\) are
in inertia and
\[
  \det B=-1,\quad \det C\equiv1\bmod4,\quad\det F=1,\qquad
                  \eta(B)=-1,\quad\eta(C)=1 .
\]
The reciprocity convention on units can be inverted. We may
and do choose \(C\) so that **\(C=1\) on the reduced locus of
distinct Frobenius roots**.

Here are details on the group relation and that choice. The
representations factor through the maximal pro-2 quotient by
trivial residue. The three generators are dual modulo squares
to the Kummer classes \(-1,2,5\) by the dyadic Hilbert symbol.
In the free pro-2 group on them there is a relation whose image
in the quotient with central elementary abelian Frattini
subgroup is
\[
                             B^2[F,C].                           \tag{2}
\]
Precisely, divide the free group by the squares of its Frattini
subgroup and the commutators of that subgroup with the whole group.
The six central coordinates are the three squares and three
pair commutators. This follows by reordering and independence,
tested by cyclic groups of order four and upper unitriangular
three-by-three binary matrices. The possible relation vectors
are dual to the cup products: a linear functional killing all
relation vectors is exactly a pushout central extension of the
elementary abelian quotient that splits on pullback to the Galois
group. Indeed a lift exists precisely when the chosen generator
lifts satisfy the relations, independently of central changes.
The three square and three mixed cup classes give the dual
coordinates by their bilinear cocycles. Lifting here is the same
on the full group since the extensions are 2-groups. Local Kummer
theory identifies their values with the Hilbert symbols, nonzero
just for \((-1,-1)\) and \((2,5)\) in this list. Thus the
relation image is exactly the line (2).

To arrange \(C\), test a relation lifting (2) in the affine group
over \(\mathbf F_2[[T]]\), with \(F\) acting by multiplication by
\(1+T\) and \(B,C\) by translations. Its translation is
\(P(T)b+Q(T)c\) for the two translation coordinates. This follows
by composition and passage to the limit. The multiplier is one
by the unramified quotient. Modulo \(T^2\) the Frattini image
is central elementary abelian, so \(P\in(T^2)\),
\(Q\equiv T\bmod T^2\). On the distinct locus diagonalize \(F\)
and take \(1+T\) equal to the ratio of the two eigencharacters
in the upper triangular representation. The ratio specializes
to 1 and is nonconstant. The identity gives \(c=(P/Q)b\).
These substitutions can be made in the fraction field of the
complete local component with the Frobenius roots adjoined:
the difference of the roots is inverted only for the basis change.
The series converge before that fixed denominator, or one can
use a valuation centred at the closed point. Multiply \(C\) by
the product of the iterated commutators of \(F\) with \(B\)
corresponding to the positive powers in \(P/Q\). The \(j\)-fold
commutator translates by \(T^j b\), and the product converges in
the pro-2 group. This leaves the abelianization unchanged and
gives the promised choice on every component. Formula (2)
still holds.

## The integral self-twist quotient

Write \(\epsilon(g)=(1-\eta(g))/2\), \(x=B_{11}\) in the global
slicing basis of (J), and \(P=R^{\eta}\) for the fixed subring
under twisting. The notation denotes invariance under the
involution, with no division by two understood. We have
\[
                 R=P\oplus xP=P[X]/(X^2-x^2).                    \tag{3}
\]
Indeed \(x\) is an odd unit for the involution. Use as even
generators the entries of \(g/x^{\epsilon(g)}\) on the three
generators and \(x^2\). The closed subalgebra they generate is a
complete Noetherian quotient of a power series ring, and adjoining
\(x\) as in (3) surjects by completeness. Independence follows
by applying the involution and using torsion freeness. This
also identifies the fixed subring. Everything respects diagonal
conjugation weights.

At each generic point of \(P/2\) the residue field is the same
as that upstairs. The possible extension is purely inseparable
of degree at most two. On the common nilpotent cone \(C-I\)
recovers the common line. On the distinct locus the common line
is a Frobenius eigenline, hence separable over the lower field
(use the normalized Frobenius). It is defined upstairs by the
nontrivial inertia, so descends. Knowing the line recovers
\(x\) since \(B\) acts by 1 there. Consequently (1) and freeness
in (3) give length **one** at every generic point of \(P/2\).
The vertical height-one rings of \(P\) are DVRs with uniformizer 2.

### Invariant trace functions

For any \(A\) lifting Frobenius with \(\eta(A)=1\) put
\(S=\operatorname{tr} A\). We need the following boundedness
statement on the whole framed ring:
\[
    \text{every twist-invariant polynomial in traces lies in }
                         O[[S]] .                               \tag{4}
\]
Here is a rank argument for it. In the compact calculation of
[(E)](HECKE_WATKINS_WILD_TWO.md#a-signed-compact-calculation-at-conductor-eight)
replace the character of \(H\) by a lattice in the two-dimensional
inducing representation above, extending coefficients to \(O'\)
if necessary. The \(H\)-coinvariants with the Steinberg projective
are free of rank four over \(O'[[S]]\). Indeed first take \(I\)
coinvariants, torsion free by compact projectivity. Modulo the
uniformizer the inducing lattice has a two-step trivial filtration
for \(H/Z\), a pro-2 group. Exactness for \(I\) gives two graded
pieces, each free of rank two over \(k'[[S]][w]/(w^2-1)\) by the
edge calculation, with \(w\) exchanging the ends. This includes
the central action and works for any Frobenius lift. Split the
filtration over this group ring by freeness, lift a basis and
use torsion freeness as in (E). Taking \(w=1\) gives the claim.

Every coefficient lift of our sign pairs nontrivially with this
module, by the [compact pairing proof](HECKE_WATKINS_WILD_TWO.md#what-the-centre-detects):
the inducing space generates the irreducible smooth induction and
has dense span under the group in its completion. At its central
character the quotient has dimension at least two by the
Cayley–Hamilton action and absolute irreducibility. Distinct
characters at the same \(S\) give disjoint quotients in the sense
that the map to their direct sum is onto. Hence at most two
traces occur there. Outside the zero set of the trace of an
\(\eta\)-odd Frobenius lift these are exactly a twist pair whenever
there is one lift. There are infinitely many such \(S\), since
on the distinct component of (1) both Frobenius traces agree
and vary, and coefficient points are dense. For example finitely
many values would give a monic polynomial vanishing there after
multiplication by the odd trace and reduction.

On these fibres any invariant trace polynomial acts by one scalar
on the entire four-space. Its matrix over \(O'[[S]]\) is therefore
scalar by Weierstrass preparation. At every lifted point its
value is that scalar by the same pairing, hence the identity holds
on \(R\) after extension by density. Since \(O[[S]]\to R\) is
injective by variation modulo 2 and flatness, expansion in an
integral basis containing 1 descends the identity. This proves (4).

### A trace congruence at the scalar component

We need two inertia traces and one Frobenius trace. Take \(G=B\)
or \(BC\). At the distinct generic vertical point of \(P\),
\(\operatorname{tr}(G)/x\) reduces to zero by unipotence. Thus
\((\operatorname{tr}G)^2\) belongs to \(4O[[S]]\) by (4).
Indeed the map on residual series is injective there since \(S\)
varies. At the elliptic point \(G=I+2D\) and
\(\det G\equiv-1\bmod4\), so \(\operatorname{tr}D\) is odd and
\(\operatorname{tr}G\) is divisible by four. Consequently
\((\operatorname{tr}G)^2/4\) vanishes at \(2=S=0\). At the scalar
vertical DVR we have \(S=0\) in the residue field and \(x^2\)
is a unit. The valuation of \((\operatorname{tr}G/x)^2\) is
therefore at least three, hence at least four. We have proved
\[
             \operatorname{tr}(B)/x,\quad
             \operatorname{tr}(BC)/x \in (4).                    \tag{5}
\]
The remaining assertion at this DVR is
\[
            \operatorname{tr}(BF)/x^{\epsilon(BF)}\in(4).         \tag{6}
\]

Here is the useful feature of working modulo four. Write \(A\)
for the scalar vertical DVR modulo four and \(N=E_{12}\).
Let \(D_0\subset\mathrm{GL}_2(A)\) consist of matrices reducing
to \(I+bN\) modulo two. All their squares lie in the central
elementary abelian subgroup
\[
              U_0=\{I+2(aI+dN):a,d\in A\}.
\]
Indeed for \(M=I+bN+2H\) we have
\[
 M^2=I+2b\big(H_{21}I+(1+\operatorname{tr}H)N\big),
\]
and centrality follows by reduction. The quotient has exponent
two, so all commutators also belong to \(U_0\).

Pass to the free extension \(A\otimes_P R\). The residue fields
agree by (3) and the argument following it. Choose a unit \(u\)
of \(A\) lifting the residue of \(x\). Then \(y=x/u\) satisfies
\(y^2\in1+2A\), even though \(y\) need not lie in \(A\).
Align the common residual nilpotent with \(N\) by lifting a
change of basis over the residue field. For \(G=B,C,F\) the
matrix \(G/y^{\epsilon(G)}\) belongs to \(D_0\), by invariance
before reduction and the common nilpotent description.
Thus the actual matrices belong to \(\langle D_0,yI\rangle\).
Adjoining this scalar preserves both assertions about \(U_0\)
since \(y^2 I\in U_0\).

The subgroup on the three matrices is finite. Reorder any word
into three binary powers followed by the three central squares
and three central commutators, each with exponent zero or one.
It is also the full pro-2 image, since the kernel of reduction
to this localized ring is closed by contraction to the original
complete Noetherian ring. Hence (2) holds. By (5) and
\(\det B=-1\), Cayley--Hamilton gives \(B^2=I\). It follows
that \(F\) commutes with \(C\). As \(C_{12}\) is a unit at
the generic point of the common nilpotent cone, \(e_2,Ce_2\)
are a basis. A commuting matrix is therefore in the span of
\(I,C\), determined by its value on \(e_2\). Both are killed
by \(\operatorname{tr}(B\,\cdot)\) by (5), proving (6) by
faithful flatness.

## The fourth direction and a weight-zero form

**Proposition (Quaternionic volume form).**

At the split elliptic section there is an integral canonical class
of conjugation weight zero evaluating on the saturated four-space
with valuation \(-2\). The two-sign marked problem has such a
class with valuation \(-3\).

*Proof.* Write \(\mathcal T\) for the lattice cut out on the
ambient integral tangent by the generic tangent equations of
\(R\). It is free of rank four by generic smoothness and saturated
by construction. We use nine variables, three entries of each
generator with the remaining diagonal entry solved by determinant.
The three weights on each are \(0,1,-1\). There are three integral
vectors
\[
           g\longmapsto [X,(\rho_E(g)-I)/2],\qquad
                   X=E_{11},E_{12},E_{21},
\]
independent modulo two by [(F)](HECKE_WATKINS_WILD_TWO.md#the-order-and-the-three-conjugation-directions).
To construct a fourth, choose a unit three-row minor of these
columns. Set those three entries of a generic tangent vector to
zero. Take a nonzero vector on the remaining line by signed maximal
minors of five independent conormal rows restricted to the six
remaining coordinates, then divide by the common entry power
of two, clearing denominators first. Projection to the chosen
three entries splits the conjugations integrally, so this gives
a basis of \(\mathcal T\). This is a construction from the
generic equations, independent of generators for the integral
ideal. The sign equation alone cannot be used for the last
column.

Let \(W=\mathcal T/2\) in the ambient binary tangent, and \(p\)
the projection to the two off-diagonals on each generator.
We now give forms that work without knowing the five chosen
rows. Use the actual slicing basis with conjugate nonbinary
axes. On \(W\) conjugation of coefficients interchanges the two
off-diagonal lists up to units. This follows by descent of the
rational elliptic representation and the sign condition, since
the two slicing eigenlines are conjugate. On matrix variations
at the identity, normalizing \(g\) by \(x^{\epsilon(g)}\)
does not change the off-diagonal entries.

We explain the integrality test used below. For an equidimensional
flat quotient \(D\) of relative dimension four of a regular power
series ring \(L\) in \(b\) variables use
\[
          \omega_D=\operatorname{Ext}^{b-4}_L(D,L)
                               \otimes\det\widehat\Omega_{L/O}.
\]
It suffices to check a rational top form at primes of height at
most one. Indeed the dual of a free resolution is exact below
the codimension by grade. The cokernel at that step of the
incoming differential has depth at least the local dimension
of \(D\) by the depth lemma after localization. Its map to the
next free module has torsion-free image over the ambient domain,
so the kernel \(\omega_D\) has depth at least two at primes of
height at least two, and at least one at height one. This proves
extension and uniqueness by the first two local cohomology groups.
We use this for \(P\) and \(R\), equidimensional by (3) and the
generic description. After inverting 2 the extension (3) is
étale, so the usual smooth adjunction formula applies to both.
At vertical height one of \(P\) it also applies with integral
differentials: the special fibre is generically reduced over a
perfect field. Explicitly at such a prime the fraction field of
the reduced component has 2-basis of size four by finite power
series normalization over \(k\) and invariance of the 2-degree
under finite extension. Derivations of power series in characteristic
two are determined by the variables, by grouping monomials over
squares. Thus the reduced fibre has Jacobian rank \(b-4\)
there. Lift independent equations, using flatness and Nakayama
to get local generators. The unit Jacobian minor gives exactly
the integral volume in the remaining four coordinates.

Every integral form \(\theta\) on \(P\) yields on \(R\) the
integral class
\[
                         \frac{1}{2x}\,\theta                    \tag{7}
\]
in pullback notation. This is adjunction for the monic equation
in (3), also at the vertical primes: extend a free resolution,
then tensor with the two-term complex for that equation and use
the variable \(X-1\). There is no smoothness requirement on
\(R/2\). The unit \(x\) has weight zero.

**Four plane directions.** If \(\dim pW=4\), take
\[
              d(B_{12}/x),\quad d(B_{21}/x)
\]
and complete them on \(W\) by the off-diagonal differentials
of normalized generators, one of each weight. Indeed the first
two are independent by conjugation since
\(\operatorname{tr}((B_E-I)/2)\) is odd. On their two-dimensional
common kernel the opposite lists span together and have equal
rank by conjugacy. Thus one from each can be chosen independently.
Write \(\Omega\) for the wedge of all four. It has weight zero
and unit value at the elliptic point. On either reduced vertical
component the first two differentials are dependent. In fact
\(B-I\) is a square-zero matrix and the ratio of its off-diagonals
is a square in the common residue field, by the determinant.
If one entry vanishes identically the conclusion is immediate.
It follows that \(\Omega/2\) is integral on \(P\). Equation (7)
gives the desired valuation.

**Three plane directions.** Otherwise the three conjugations
together with a nonzero scalar cocycle \(vI\) span \(W\).
We have \(v(B)=0\). To see this lift that vector integrally in
\(\mathcal T\) and use the trace-zero cocycle
\(Z_g=d\rho(g)\rho_E(g)^{-1}\). Modulo four the adjoint action
on its values is trivial since \(\rho_E(g)\equiv I\bmod2\)
and every value is scalar modulo two. Hence the upper diagonal
entry is an additive character modulo four and kills the
order-two element of the abelianization after reduction modulo two.
Choose \(G=C\) or \(F\) with \(v(G)\ne0\). Put
\[
             T=\operatorname{tr}(BG)/x^{\epsilon(BG)},\qquad
 \theta=\frac{dT\wedge d(B_{12}/x)\wedge dC_{21}\wedge dC_{11}}{4}.
                                                                    \tag{8}
\]
This form on \(P\) has weight zero. At a distinct vertical prime
both \(C_{21}\) and \(C_{11}-1\) are divisible by 2 by the choice
of generator. At the scalar vertical prime \(T\) is divisible
by four by (5) or (6). Hence (8) is integral by the same test.

At the elliptic point \(dT/2\) is integral on \(\mathcal T\)
and reduces to zero on the conjugations. Indeed the trace of
\(BG\) is zero modulo four since its determinant is \(-1\)
modulo four. The derivative of the normalizing unit therefore
drops out, and
\[
             \frac12 d\operatorname{tr}(BG)
                 =\operatorname{tr}\big(Z_{BG}(\rho_E(BG)-I)/2\big)
\]
has reduction \(v(G)\) on the scalar vector. On conjugations
the three remaining rows of (8) are independent. In fact
\(D_C=(\rho_E(C)-I)/2\bmod2\) has trace zero and in the binary
root axes both off-diagonals equal 1 by [(L)](HECKE_WATKINS_WILD_TWO.md#stable-lattices-at-split-two):
the two classes have odd valuation. Thus it has just one
eigenline, binary, and both off-diagonals are nonzero in the
slicing basis. The \(C_{21}\) row reads a nonzero multiple of
\(\operatorname{tr} X\). With that set to zero the \(B_{12}/x\)
row reads \(X_{12}\), and then \(C_{11}\) reads a nonzero
multiple of \(X_{21}\), by the commutator formula. This proves
that (8) has value of valuation \(-1\) on the four vectors.
Again (7) gives \(-2\).

Finally take the marked two-sign algebra
\[
                 R[a]/(a^2-1),\qquad
                 g\longmapsto a^{\nu(g)}\rho(g),                 \tag{9}
\]
where \(\nu\) is unramified parity. Its image in \(R\times R\)
is exactly the pairs agreeing modulo two, by interpolation.
The quotient by this image is \(R/2\), so the marked order
has one factor of two relative to the product (elementary
divisors \(1,2\) over \(R\)). The same calculation holds after
scalar extension of any fixed family matrix order by this mark:
the group generators differ by marked units. The derivative at
\(a=1\) is 2. Thus the saturated tangent has \(da=0\) and
adjunction gives the claimed valuation \(-3\).
\(\square\)

## What the unmarked joint order measures

For a separate saturation test, keep the same framed base \(R\)
with ordinary diagonal scalars in the product. Let \(L\) be
the \(R\)-order spanned by the group matrices and \(L_i\) the
span at unramified parity \(i\). Thus \(L=L_0+L_1\) and
\(L_1=L_0 F\). The joint image **without** adjoining the sign is
\[
  J=\{(u+v,u-v):u\in L_0,\ v\in L_1\},\qquad
  (L\times L)/J \simeq L/2(L_0\cap L_1).                         \tag{10}
\]
Indeed the parity spans multiply with addition of subscripts.
The first projection is surjective, and the second projection
of its kernel is \(2(L_0\cap L_1)\). After inverting two, \(L_0\)
is full: at every coefficient point restriction to the unramified
quadratic extension remains absolutely irreducible by WD inertia.
Use the matrix algebra criterion and Nakayama at all maximal
ideals of the generic ring. Thus the product is the saturation
inside \(L\times L\). Adjoining the sign replaces both parity
spans by \(L\). The distinction already matters on elliptic sections.

More precisely, specialize the matrices first and take their image
orders over \(\mathbf Z_2\). With \(h=uv\bmod8\) in the root
notation of [(L)](HECKE_WATKINS_WILD_TWO.md#stable-lattices-at-split-two),
we get
\[
\begin{array}{c|c|c|c}
 h & (L\times L)/J & [L\times L:J] & [L\times L:J[a]]\\ \hline
 1,5 &(\mathbf Z/2)^4 & 2^4 &2^4\\
 3,7 &(\mathbf Z/2)^2\oplus(\mathbf Z/4)^2 &2^6 &2^4 .
\end{array}
\]
Here \(a=(1,-1)\). Indeed in the binary root axes the even
subgroup has equal off-diagonal characters on the divided
matrices. The first two classes in (L) agree on this subgroup
and are nontrivial there by their odd valuation. Their common
restriction and the trace character are independent by testing
\(C,B\). Thus for \(M=M_2(\mathbf Z_2)\),
\[
 L_0=\mathbf Z_2 I+2\{D\in M:D_{12}\equiv D_{21}\pmod2\}.
\]
As in [(O)](HECKE_WATKINS_WILD_TWO.md#the-order-and-the-three-conjugation-directions),
products of the doubled lifts supply \(4M\). For \(h=1,5\)
the two characters agree everywhere and \(L_0=L=L_1\).
Otherwise they differ by the unramified character, so \(L_0\)
has index two in \(L=\mathbf Z_2I+2M\), and \(F\notin L_0\).
Right multiplication by \(F\) preserves \(L\) bijectively.
Hence \(L_0,L_1\) are distinct index-two sublattices with
intersection of index four containing \(2L\). This proves the
table from (10). All these image orders are unchanged by scalar
quadratic twists. The table concerns specialization, without
assuming that intersections commute with base change. Neither
a maximal overorder on a trace surface nor the exact top Tor
image is required for (Q).

## Global comparison

*Proof of the theorem.* Use \(V=E[2]\), \(\mathcal S\) the bad
primes and infinity, \(d=\dim H^1(G_{\mathbf Q,\mathcal S},V)\),
and \(r\) odd multiplicative primes. Each of these has split
residue. The real mod-four class in the
[cyclic proof](HECKE_WATKINS_CYCLIC.md#which-class-directions-and-which-products)
gives \(s(E)\le d-1\) and the diagonal orbit has entry ideal
\((2)\). The cyclic field is unramified at 2 and ramifies at
some odd additive prime, so \(u\ge\ell\ge1\).

Use the [proof of (J)](HECKE_WATKINS_WILD_TWO.md#cyclic-cubic-image)
with the local ring (9), transported to the type of \(E\).
It is a framed quotient at fixed mark by untwisting. Its
reduced special-fibre points have exactly the unramified
semisimple pair and invariant line needed there by (1). Thus
the same rank-one lifting, marked FM propagation and scalar-block
exclusion give finite invariants \(A_0\). On the generic fibre
dyadic irreducibility excludes reducible global points.
For the non-CM hypothesis use the **global** quadratic coset
test: an induced trace would vanish on a quadratic coset
containing elements of nonzero residual cubic trace by
disjointness. Quaternionic inertia alone would not exclude CM.
All the hypotheses for the generic comparison in (J) now hold:
potentially crystalline infinitesimals by Kisin, FM modularity,
local compatibility, odd new signs and depletion, and the same
adjoint vanishing. Thus only the diagonal orbit survives, the
generic invariant algebra consists of packet fields with the
elliptic packet once, and full Hecke operators land in the
torsion-free image. The unramified twist is distinct, and the
sign mark accounts for either parity of \(j-h_i\) in (W).
The [integral cusp lemma (I)](HECKE_WATKINS_WILD_TWO.md#an-integral-functional-for-both-signs)
applies with \(\epsilon=0\) since the cubic field is disjoint
from \(\mathbf Q(i)\).

Here are the changes in the complex giving the functional.
There are nine local variables of total weight zero before
the mark and codimension five. Use a finite homogeneous free
resolution over that regular ambient ring, choosing homogeneous
syzygy generators by projection and Nakayama. **It can extend
past degree five.** Represent the class (7) by a cocycle on
term five with the ambient volume fixed. The representative
can be taken of weight zero by projection in finite jets,
since the form and volume have weight zero. The cocycle
annihilates the image from degree six. Tensor with the Koszul
top projection for \((a-1)(a+1)\), the odd middle projections
and the other Koszul top projection. With \(b\) total ambient
variables, (C2) puts this map in degree \(b-1\), by the same
relative dimension four and the same one-mark matching.
Extend it by zero on the other summands. It is a chain map
to the shifted ambient ring since each factor is a cocycle.

Take weight zero and compose with (C3). As in the
[integral functional proof](HECKE_WATKINS_CYCLIC.md#the-integral-functional),
the fixed-weight homologies are finite over \(O\): all equation
ideals act null homotopically, and \(A_0\) is finite. The same
Ext vanishing on finite modules below the ambient relative
dimension identifies the composite with an integral functional
\(\Lambda:A_0\to O\), regardless of the additional resolution
terms. On the smooth generic section comparison with a Koszul
resolution identifies the local cocycle with its evaluated form
by adjunction. In particular no equality with a Tor index for
a non-Cohen–Macaulay ring is being assumed.

Use the rectangular matrix of [(L2)](HECKE_WATKINS_WILD_TWO.md#cyclic-cubic-image)
at fixed sign, now with five saturated local rows, and write
\(j_0\) for the minimum valuation of maximal minors. The
fixed-sign local cost on all cocycles is at most \(9-4=5\).
The \(d\) plane classes, \(r+u+2\) scalars and \(r\) odd marks
therefore leave binary nullity at least
\(d+r+u+2+r-5-3r=d+u-r-3\) after the odd rows.
There is one excess column, so \(j_0\ge d+u-r-4\).
The two divisions in (7)–(8) or the four-plane case, the sign
row and the orbit correction give
\[
 -v_2\Lambda(e_E)=j_0+2+1+\sum_{p\ \mathrm{odd\ mult.}} a(p)-1
                     \ \ge\ d+u-2
\]
since every odd pivot has depth at least one. The sign is
counted once, equivalently by the last adjunction of (9).
This proves (Q) by (I).

The [dyadic triples](HECKE_WATKINS_WILD_TWO.md#exact-support-of-the-local-triples)
leave only [semistable two up to twist or cubic inertia and its
twists](HECKE_WATKINS_CYCLIC.md), the [inert bound](HECKE_WATKINS_WILD_TWO.md#global-consequences-and-remaining-rows)
and [split defect 24](HECKE_WATKINS_WILD_TWO.md#cyclic-cubic-image).
Each gives at least \(s(E)+\ell-1\). Kummer theory and absence
of rational two-torsion finish the rank assertion.
\(\square\)
