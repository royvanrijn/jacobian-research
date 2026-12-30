# The four-strand congruence kernel and the two braid closures

Let \(G_0\) be either of [Salter’s four-strand targets](FOUR_BRAID_SALTER.md#the-two-conventions-and-the-integral-lift)
or its quotient by the centre. Write \(B_0\) for the braid image. In
\[
 q:\widehat{G_0}\longrightarrow G_c,\qquad
 C_*=\ker q,\quad P=\overline{B_0}^{\,\mathrm{prof}},\quad
 Q=q(P),\quad C_B=C_*\cap P
\]
the left side uses all finite groups and the right side all finite-index
ideals of \(\Lambda=\mathbb Z[t,t^{-1}]\). On a central quotient divide
each finite image by the image of the centre. Thus \(Q\) is the
congruence braid closure. The discrepancy over that closure is the
compact space
\[
                 q^{-1}(Q)/P=C_*P/P\simeq C_*/C_B.                 \tag{1}
\]
Indeed \(q(P)=Q\) by compactness, and \(cC_B\mapsto cP\) is a continuous
bijection of compact Hausdorff spaces. We use cosets \(gH\).
In general one cannot divide groups by \(P\) or \(C_B\).

The specialization at \(-1\) detects a large part of **both** kernels.
To see the difference between them, keep the order-ten fold as well.

**Theorem A (size).** Each of \(C_*\) and \(C_B\) maps continuously onto
the free profinite group of countably infinite rank. In particular
each maps onto
\[
                 \prod_{m\ge5} A_m^{\mathbb N}.
\]
Thus one may take \(\mathcal C_0=\mathcal C=C_*\) and \(m_0=5\)
in the twelve-copy question. The free profinite group here has a
countable basis converging to the identity.

**Theorem B (congruence closure).** In the reduced target, \(Q\) is
exactly the preimage of the braid image modulo
\[
       \mathfrak a=(2304,(t^2-1)^2(t^2-t+1)(t^2+1)).              \tag{2}
\]
The same test works after restriction from the unreduced target
and after passage to the central quotients. In particular \(Q\) is
open. The element \(W_0\) of the [reflection construction](FOUR_BRAID_SALTER.md#a-reflection-in-the-target)
itself belongs to \(q^{-1}(Q)\).

**Theorem C (comparison images).** Let \(T=\Delta(2,3,10)\) and
\(K_5=\Delta(5,5,5)\) be the kernel of \(T\to S_3\). Write
\(K'_5=[K_5,K_5]\), a subgroup of index 25. For the two order-ten
comparisons \((\alpha,\beta)\) of the
[triangle fibre product](FOUR_BRAID_SALTER.md#the-image-in-the-two-triangle-groups),
put \(R=\ker(\widehat K_5\to\mathrm{PSL}_2(\mathbb F_5))\), where the map
is modular reduction at \(-1\) after folding. Then
\[
 \begin{aligned}
 (\alpha,\beta)(C_*)&=R\times\widehat{K'_5},\\
 (\alpha,\beta)(C_B)&=\operatorname{diag}(R\cap\widehat{K'_5}).
 \end{aligned}                                                    \tag{3}
\]
In particular (1) maps onto \(\widehat K_5\) by the difference
\(\beta\alpha^{-1}\) taken pointwise. Already the discrete congruence
closure realizes every value in \(K_5\). Also \(C_*\) has a continuous
**group** quotient isomorphic to \(\widehat{\mathbb Z}^{\,2}\) killing
\(C_B\). We give the joint description before the first fold is
specialized below.

**Theorem D (separability reduction).** If a discrete element lies
in \(P\), a single braid matches its determinant, both first jets at
\(1,-1\), value at the primitive sixth roots, action modulo the radical
at \(i\), and full specialized matrices at orders \(8,10,18\) of \(-t\).
Work upstairs for these tests. The remaining separability question is
exactly closure of a subgroup of the two-generator folding kernel in
the simultaneous kernel of the tests, with the ambient topology.
We do not decide that last question.

## A short route from the twelve factors

Here is a separate proof of the requested virtual surjection, with an
explicit sufficient cutoff. It does not need the all-depth approximation
argument. [Everitt’s theorem](https://arxiv.org/pdf/math/9907148)
applies to finitely generated non-elementary Fuchsian groups, including
the hyperbolic triangle groups here. The [twelve-factor theorem](FOUR_BRAID_SALTER.md#more-factors-from-deleting-a-strand)
already gives free quotients, so no threshold for triangle generation
is needed. [Larsen and Pink, Theorem 0.2](https://people.math.ethz.ch/~pink/ftp/LP5.pdf)
give a bounded-index series with a Lie-type layer over fields.
The following elementary obstruction suffices even for **sections**
(quotients of subgroups).

No finite congruence image has \(A_m\) as a section for \(m\ge49\).
A simple section of a finite product occurs in one factor. For a
subgroup mapping onto the simple group, the kernel of projection
to one factor maps either onto it or trivially. In the first case
use the remaining factors, in the second use the projection. Split a
finite ring into its local factors by the Chinese remainder theorem
on powers of maximal ideals. In a finite local ring of residue
characteristic \(p\), reduction to the field has a \(p\)-group
kernel by the additive layers of the nilpotent maximal ideal.
Its intersection with the subgroup dies in a nonabelian simple
quotient. Central quotients cause no problem since sections lift.

In degree at most four, for \(\ell=5,7\) different from \(p\), every
\(\ell\)-subgroup over a finite field is abelian. Extend the field
to size \(s\equiv1\bmod\ell\). In the order of \(\mathrm{GL}_d(s)\)
each \(s^j-1\), \(1\le j\le d\), has the same \(\ell\)-part as
\(s-1\), so a diagonal Sylow subgroup suffices. Abelian Sylow
subgroups pass to sections by taking Sylow subgroups of preimages.
But \(A_m\) contains for each of 5 and 7 a nonabelian \(\ell\)-group
on \(\ell^2\) letters, generated by disjoint \(\ell\)-cycles and a
cyclic shift of their blocks. At least one prime differs from \(p\).

Take the finite-index domain \(J\) of the twelve free quotients.
Each free factor maps onto every \(A_m,\ m\ge5\). For odd \(m\)
use \((1\,2\,3)\) and the long cycle, for even \(m\) use
\((1\,2\,m)\) and \((1\,2\,\ldots\,m-1)\). The conjugates give
successive triples in the first case and successive pairs with
a common last letter in the second. Adjoin one letter at a time.
The first two overlapping triples give \(A_4\), and thereafter
two-transitivity supplies all triples through the new letter.

For any finite set of degrees the maps from a given free factor
are jointly onto. By simplicity a failure at the last group would
make it a quotient of the preceding product (project the kernel
of projection to that product). Commuting normal images then make
it a quotient of a single preceding factor, impossible by order.
The twelve copies at the same degree are independently supplied
by the direct product. In \(\widehat J=\overline J\) the image of
\(C_*\cap\widehat J\) is normal in this finite product and projects
onto each factor for \(m\ge49\). Otherwise that factor would be a
quotient of \(q(\widehat J)\), hence a section of a finite congruence
image by continuity and a common refinement of the tests. Commuting
with one supported factor shows the normal image contains it, by
perfectness. Compactness gives the whole infinite product. The use
of \(\widehat J\) inside the ambient completion follows by taking
finite-index cores. No congruence assumption on \(J\) is needed.

## The modular fold and the exceptional tests

We use the reduced matrices \(A,B,C\), form \(G\), and integral lift
in the [target calculation](FOUR_BRAID_SALTER.md#the-two-conventions-and-the-integral-lift).
The two targets are isomorphic, also for their congruence topologies.
Restriction is integral, and the lift with denominator
\(h=1+t+t^2+t^3\) is continuous by
[monic cancellation](FOUR_BRAID_CONGRUENCE.md#passing-to-unreduced-burau).
All centres lie in the braids. Upstairs the kernels of passage to
the central quotients are the respective closures of the centre
in the two completions, by finite quotients and common refinement.
The profinite central closure maps onto the congruence one. Hence
both \(C_*,C_B\) map onto their downstairs counterparts by correcting
lifts centrally. The comparisons kill the centre. It therefore
suffices to work in the reduced target upstairs.

Write \(\tau:G_0\to\mathrm{PSL}_2(\mathbb Z)\) for the action at
\(-1\) on the quotient by the radical, projectivized. We also use
the same letters for continuous extensions to completions. In the
basis \([e_1,e_2,e_1+e_3]\) the first two generators act at \(-1\)
by the blocks
\[
 a_0=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
 b_0=\begin{pmatrix}1&0\\-1&1\end{pmatrix}
\]
and fix the last coordinate. The elements \(x=CA^{-1},y=BxB^{-1}\)
are lower translations with rows \((0,-1),(-1,-1)\). Let
\(L=\langle x,y\rangle\) and \(S_0=\langle A,B\rangle\).
The [conjugation formulas (V3)](FOUR_BRAID_UNKNOTTING_ONE.md#lifting-matrix-relations)
give \(B_0=LS_0\) and identify \(L\) with the **image** of the
folding kernel. Generic faithfulness is unnecessary.

By the [projective normal form](FOUR_BRAID_SALTER.md#two-projective-comparisons)
the modular group is \(C_2*C_3\), and the kernel on \(S_0\)
is generated by \((AB)^3\), whose determinant is \(t^6\).
The kernel of reduction modulo two in the modular group is free
on the images of \(A^2,B^2\). Indeed the conjugation formulas for
the squares in the [triangle calculation](FOUR_BRAID_SALTER.md#the-image-in-the-two-triangle-groups)
hold before imposing the order-ten relation and give the quotient
\(S_3\). Freeness follows on the real projective line. Nonzero
powers of \(a_0^2\) send \(|z|<1\) into \(|z|>1\), and those of
\(b_0^2\) do the reverse. A mixed cyclically reduced word starting
with an \(a_0^2\)-power and ending with a \(b_0^2\)-power sends
\(\infty\) to a finite point by these strict inclusions.

Denote the completion of this rank-two group by \(F\) and its
generators by \(X,Y\). Define
\[
 \lambda:F\to\mathrm{SL}_2(\widehat{\mathbb Z}),\quad
       (X,Y)\mapsto(a_0^2,b_0^2),\qquad
 \sigma:F\to\widehat{\mathbb Z}^{\,2}\quad\text{(abelianization)}.
\]
Use \(j:F\to P\) for the lift \(X,Y\mapsto A^2,B^2\).
Set \(\rho=t^2-t+1,\ f=(t^2-1)^2\rho\). Write \(E\) for the joint
test consisting of the determinant, the matrix modulo \(f\), and
the action at \(i\) modulo the radical. The radical vector
\((1,1+i,i)^t\) is fixed by the lift condition. Modulo \(f\) we
can equivalently compare values and first derivatives at \(\pm1\)
and values modulo \(\rho\). This means exact equality over
\(\widehat{\mathbb Z}\). The finite free coefficient lattice injects
into the separate tests by passing to \(\mathbb Q_p\) at each prime.
This does not require separate interpolation modulo each integer.
Determinants are \(\pm t^w\) with \(w\in\mathbb Z\), continuously
read in \(\{\pm1\}\times\widehat{\mathbb Z}\) by reductions modulo
\((3,t^n-1)\).

### A direct strengthening for large alternating groups

Already \(\tau\) and the elementary section bound give countable
multiplicities on the whole kernel for \(m\ge49\). In the modular
group take the projective principal subgroups at levels \(2^k\).
These lie in the rank-two free group above with unbounded indices
by the upper shear, hence have unbounded free ranks by the coset
graph formula. Their preimages in \(G_0\) are congruence open.
So their completions contain \(C_*\), and each maps onto the
corresponding completed free group. For fixed \(m\ge49\) this
gives arbitrarily large finite powers of \(A_m\) by using separate
pairs of generators. The normal image argument from the twelve
factors gives the same powers on \(C_*\). Thus for each \(m\)
there are infinitely many distinct kernels of maps onto \(A_m\)
on this one group. Choose countably many. Any finite selection
is jointly onto by the same simple-product argument, since a
dependence would identify two kernels, even within a degree.
Compactness finishes the proof. Only the extension to small
degrees and arbitrary finite groups below uses the stronger
lifting argument.

### Why the test suffices at all depths

In \(G_c\) we have
\[
                 \ker E\ \subseteq\ \overline L^{\,c}.           \tag{4}
\]
Here and below superscript \(c\) denotes closure in \(G_c\).
We detail the slight strengthening of the
[congruence proof](FOUR_BRAID_CONGRUENCE.md#a-sufficient-condition-for-congruence-approximation).
In the product of completed local rings (obtained by Chinese
remaindering finite tests) the residual is a determinant-one
isometry. At odd primes the proof starts at \((t-1)^2\) and
\((t+1)^2\rho/t^2\), exactly the factors supplied here. The
[combined lattice](FOUR_BRAID_CONGRUENCE.md#the-combined-neighbourhood-of-minus-one-and-order-three)
works also at 3. At the fourth roots only a translation is required.
At 2 the [separate order-three correction](FOUR_BRAID_CONGRUENCE.md#separating-order-three-at-two)
starts at \(\rho\). Thus no derivative at \(\rho\) is needed.

At the [dyadic collision](FOUR_BRAID_CONGRUENCE.md#the-collision-in-characteristic-two)
the division in the proof of (4) there is still integral in
\(\mathbb Z_2[[t-1]]\). After the indicated change of basis, all
blocks of the difference from the identity vanish modulo
\((t^2-1)^2\), and all except the lower left vanish also modulo
\(t^2+1\). For these three blocks reduce modulo the monic product.
The finite free quotient injects into the separated tests over
\(\mathbb Q_2\), so the remainders vanish. Indeed the polynomial
quotient over \(\mathbb Z_2\) is already complete since \(t-1\)
is nilpotent modulo two there. The kernel of the series projection
is the principal ideal by polynomial division and closedness of
the ideal (compactness). This gives the same starting lattice.
The subsequent layer corrections take place in the completed rings.
At [larger orders](FOUR_BRAID_CONGRUENCE.md#all-higher-orders-including-mixed-characteristic)
the residue and additive-layer proof applies to every such local
isometry, with inversion relating paired factors. The simultaneous
product and exceptional-prime arguments there use the word images
alone. This proves (4), including for limits. In particular for
\(H=L,B_0\) the closure \( \overline H^{\,c}\) is the preimage
of the closure of \(E(H)\) in \(E(G_c)\).

## First jets and the braid part of the kernel

For a matrix with value \(I\) at 1 record its derivative there by
the six coefficients \(\ell_{rs}\), in order \(12,13,14,23,24,34\),
of the edge matrices
\[
             (e_r-e_s)(e_r-e_s)^t
\]
on the sum-zero space. They are unique. In fact the form at 1
is the dot product there and the derivative is self-adjoint by
differentiating the form equation. Extend by zero on the constant
line over each \(\mathbb Q_p\). The symmetric matrix has row sums
zero, so the negatives of its off-diagonal entries give the coefficients.
The only possible denominator divides four by the projection along
the constant line. The trace is \(2\sum\ell_{rs}\). The coefficients
add on products with value \(I\) and braid conjugation permutes edges.
For a pure braid they are integral. The square of a half twist gives
coefficient one on its pair by the generator formula, and conjugates
of adjacent squares generate the pure group by the presentation of
\(S_4\).

For pure braid matrices, also in their profinite closure, we have
\[
 \sigma\tau=(s_1-s_3,s_2-s_3),\qquad
 (s_1,s_2,s_3)=(\ell_{12}+\ell_{34},\ell_{23}+\ell_{14},
                                      \ell_{13}+\ell_{24}).       \tag{5}
\]
Indeed the fold sends the first two adjacent squares to \(X,Y\)
and the third to \(X\). On abelianization the modular group acts
by permuting the classes \(X,Y,-X-Y\), by the conjugation formulas
for squares. These are precisely the three opposite pair classes,
with the third represented by the \(13\) twist. This proves (5)
on the generating conjugates. The formula extends by continuity,
since the pure condition is a finite test.

At \(-1\), if a determinant-one matrix has identity value, the
derivative in the basis used above is of the form
\[
                  \begin{pmatrix}a&0&0\\0&a&0\\r&s&-2a\end{pmatrix}.
                                                                    \tag{6}
\]
Indeed it is traceless and self-adjoint for the alternating form
with radical last. Over \(\widehat{\mathbb Z}\) there is no
2-torsion. In the first-three-strand subgroup the bottom row is
constant, so this derivative vanishes. We will also use the version
where the value is \(I\) modulo an even integer \(n\). With constant
bottom row, the derivative is zero modulo \(n/2\). The upper right
column vanishes modulo \(n\), the two diagonal entries agree and
twice each off-diagonal entry in the plane vanishes. The trace
condition then gives the assertion.

### Which exponent pairs survive classical reduction?

The exact answer is
\[
 \sigma(\ker\lambda)=
 \mathcal A=\{(8u,8v):u,v\in\widehat{\mathbb Z},\
                                  u+v=0\bmod3\}.                \tag{7}
\]
Modulo 16 the commutator of \(a_0^2,b_0^2\) is
\(\left(\begin{smallmatrix}13&8\\8&5\end{smallmatrix}\right)\),
central in their image, of order four. A product \(a_0^{2r}b_0^{2s}\)
in that derived subgroup has lower right entry 1, so it is the
identity since 5 has order four modulo 16. Thus \(8\mid r,s\).
Modulo 3 the two squares have the same nonzero class under
\(\mathrm{PSL}_2(\mathbb F_3)=A_4\to C_3\) (use the action on
the four lines and conjugacy).

For the reverse inclusion let \(H=\lambda(F)\). Powers by elements
of \(\widehat{\mathbb Z}\) yield both elementary shears at level
\(2\widehat{\mathbb Z}\), independently prime by prime. At odd
primes they generate all of \(\mathrm{SL}_2(\mathbb Z_p)\) by
elimination. The diagonal \(\operatorname{diag}(u,u^{-1})\) is
obtained with shears of level \(b\) whenever \(u=1+bc\) is a unit
and \(c\) is in the same level. Indeed eliminate the off-diagonal
entries of the product of upper and lower shears with entries
\(b,c\), using \(-b/u,-c/u\) on the appropriate sides.

At 2 take \(u=5\), and at all odd primes take \(u=2\). Commuting
these diagonals with the shears puts both shears of level
\(48\widehat{\mathbb Z}\) in the closed derived subgroup \(H'\),
since the multiplier ideals are generated by \(u^2-1\) or
\(u^{-2}-1\). In particular \(H'\) contains the principal level
\(48^2\) by the same elimination, using the unit upper left pivot
at 2 and 3. At 2 alone the level obtained for the shears is 16,
at 3 it is 3, and elsewhere it is 1. At 3 the two generating
squares are conjugate. Therefore \(a_0^{16u}b_0^{16v}\in H'\)
under the condition in (7). Correct \(X^{8u}Y^{8v}\) by an element
of \(\ker\sigma\), which maps onto \(H'\) by compactness.

### Two small values of first-three-strand words

For \(g\in F\), the following checks refer to \(j(g)\).

* If \(\lambda(g)=I\bmod3\), the value modulo \(\rho\) is \(I\).
  Over the sixth-root field the first two coordinates have an
  orthogonal fixed complement since \(1+t+t^2\ne0\). On the plane
  the linear image of \(A,B\) has order at most 24. Indeed
  \((ABA)^2=(AB)^3=-I\) and \(A^3=I\) there. Dividing by
  \(\{I,-I\}\) gives a quotient
  of \(\langle s,z:s^2=z^3=(z^{-1}s)^3=1\rangle\). The three
  conjugates of \(s\) by powers of \(z\) have product one in cyclic
  order, so generate at most a Klein four. Reducing the plane
  matrices at \(t=-1\bmod3\) gives all 24 elements of
  \(\mathrm{SL}_2(\mathbb F_3)\), proving injectivity on this image.
* If \(\lambda(g)=I\bmod8\) and both exponents are multiples of
  four, the action modulo the radical at \(i\) is trivial. On that
  plane \(A^2,B^2\) are involutions and their product squares to
  \(-I\). Their commutator is thus central of order two. In the
  classical image modulo eight the commutator is \(5I\), also
  central of order two, and each generator has order four.
  Collect a word in these class-two groups. With the generator
  powers killed, triviality in the latter forces even commutator
  exponent in the former. Both tests are finite, so this applies
  to limits.

We deduce
\[
                   \tau(C_B)=D:=\ker\lambda\cap\ker\sigma,
              \qquad D\le\tau(C_*)\le\ker\lambda.               \tag{8}
\]
Indeed \(C_*\) acts trivially at \(-1\) modulo every integer.
Its modular image lies in \(F\) by reduction modulo two. The linear
representative \(\lambda\) can differ from the actual plane action
only by a **single** sign, by density from integral words. Since
its diagonal entries are 1 modulo four, that sign is positive for
identity action. For \(C_B\), (5) kills \(\sigma\) as well.
Conversely \(j(D)\) has determinant one, both first jets trivial
by additivity at 1 and (6) at \(-1\), and the two small values
just checked. By (4) it can be corrected by a point of the
profinite closure of \(L\) with the same congruence image. This
correction leaves \(\tau\) unchanged.

## Why these images are free profinite

[Mel’nikov, §4, following Proposition 4.2](https://www.mathnet.ru/links/60a34f6ffb65b49c6b369fc494ac0f95/im1664_eng.pdf)
proves countable profinite freeness of the classical
\(\mathrm{SL}_2(\mathbb Z)\) congruence kernel using central
subgroups of the quotient. For (8) we give the lifting argument
also with the extra abelian test present.

Let \(N\) be any closed normal subgroup of \(F\) between \(D\) and
\(\ker\lambda\). Given continuous epimorphisms \(N\to B_1\) and
\(A_1\to B_1\) with \(A_1,B_1\) finite, we construct a continuous
epimorphism \(N\to A_1\) lifting the first. Extend the first map
to \(NV\) by killing an open normal \(V\) of \(F\) with \(N\cap V\)
contained in its kernel. This works since \(NV/V=N/(N\cap V)\).

The image of \(F/D\) in \(H\times\widehat{\mathbb Z}^2\) contains
\(H'\times1\) by commutators. Thus it contains every full
\(\mathrm{SL}_2(\mathbb Z_p)\) factor for \(p\ge5\) separately.
The image of \(V\) is open there in \(F/D\), so contains all these
factors outside a finite set. For such a large prime \(p\) take
\(U\le NV\) by restricting \(\lambda\bmod p\) to \(\{I,-I\}\).
Then \(U\) contains \(N\), maps onto \(B_1\times C_2\) by the
extension and this sign, and \(U/N\) has a central element mapping
to the nonidentity sign. Indeed take \(-I\) supported only at \(p\)
in the image of \(V\) in \(F/D\), and pass to \(F/N\).

The open subgroup \(U\) is free profinite of rank \(1+[F:U]\)
by the spanning tree of the coset graph of the dense abstract
free group and the full topology on finite-index subgroups.
The index tends to infinity since reduction on \(V\) is onto
\(\mathrm{SL}_2(\mathbb F_p)\). For sufficiently large \(p\)
lift the map on \(U\) onto
\[
              (A_1\times_{B_1} A_1)\rtimes C_2
                    \longrightarrow B_1\times C_2
\]
where the involution swaps the copies. Indeed keep a bounded
subset of basis elements generating the finite target downstairs,
choose lifts and adjust spare generators by words in that subset
to have trivial image downstairs. Send these to generators of the
finite kernel.

The image of \(N\) is in the base and projects onto the same normal
subgroup \(M\) of \(A_1\) in each coordinate, by normality and the
swap. It maps onto \(B_1\). If \(M\ne A_1\), the lifted map would
give a surjection from \(U/N\) onto
\((A_1/M)^2\rtimes C_2\) preserving the sign. Indeed the kernel of
\(A_1\to B_1\) maps onto \(A_1/M\), giving both coordinates
independently. No element with nonidentity sign centralizes this
base, contradicting the central element above. Projection onto
the first copy now gives the required lift on \(N\).

For completeness this lifting property identifies \(N\).
The free profinite group on a sequence tending to 1 is the limit
over finite marked quotients killing all but finitely many basis
elements. It has a countable base and the same lifting property
by using spare generators. Also \(N\) has a countable base as a
subgroup of \(F\). Starting at the trivial common quotient,
alternately refine the map on one side by adjoining the next
finite quotient on its list, taking the joint image. Lift the
other map onto that image by the property just proved. The
resulting common inverse system is cofinal on both sides,
giving the isomorphism. This proves Theorem A by (8), as each
of its images is normal in \(F\). To get the product, send basis
elements to generators supported in one finite coordinate at a
time. These tend to 1 and generate densely, so compactness gives
surjectivity. In particular neither kernel is topologically
finitely generated.

## One finite test for the full congruence closure

The following correction will be useful twice. By (7) take
\(g\in\ker\lambda\) with \(\sigma(g)=(8,-8)\).
Then \(j(g)\) has determinant one, trivial jet at \(-1\) by (6),
and trivial small values at \(\rho\) and on the quotient at \(i\).
At 1 its derivative has edge coefficients 8 on \(12\) and \(-8\)
on \(23\), with the rest zero. Conjugate by braids and take
profinite powers. Differences of adjacent edges generate all
sum-zero vectors by connectedness of the graph of edges sharing
an endpoint. We can therefore prescribe **every** sum-zero vector
in \(8\widehat{\mathbb Z}^{\,6}\) without changing the other tests.

Here are the additional finite inputs. Set
\[
 u=[x,y],\quad v=[x,u],\quad w=[y,u],\quad z=[xy,u],
 \qquad D_\circ=t^{16}W_0.
\]
We use the [normalized reflection \(W_0\)](FOUR_BRAID_SALTER.md#a-reflection-in-the-target),
so the scalar is central and cancels its determinant. Each row has
determinant one and value \(I\) at both \(1,-1\). The fourth column
gives the action on the radical quotient. The [exact check](verify_four_braid_kernel.py)
uses the three diagonal and row parameters of (6) and multiplies
the edge matrices by the difference basis to check the last column.

| Element | \((a,r,s)\) at \(-1\) | mod \(\rho\) | at \(i\) | Edge coefficients at 1 |
|---|---|---|---|---|
| \(D_\circ\) | \((-2,-102,0)\) | \(t^2I\) | \(-I\) | \((3,3,-13,-3,5,5)\) |
| \(u\) | \((-2,6,6)\) | \(t^2I\) | \(-I\) | \((-1,1,1,-1,-1,1)\) |
| \(v\) | \((0,0,6)\) | \(I\) | \(I\) | \((0,-2,-2,2,2,0)\) |
| \(w\) | \((0,6,6)\) | \(I\) | \(I\) | \((2,0,-2,2,0,-2)\) |
| \(z\) | \((0,6,12)\) | \(I\) | \(I\) | \((2,-2,0,0,2,-2)\) |

First consider a discrete target element trivial modulo (2).
Put \(n=2304=48^2\). It has determinant \(t^k\) with \(n\mid k\)
by the jet at 1. Its values at 1, modulo \(\rho\) and on the
quotient at \(i\) are exactly identity. Indeed these images are
finite. At 1 use permutations. At the other two values use the
[diagonalization by \(S\)](FOUR_BRAID_SALTER.md#a-reflection-in-the-target)
of \(G/(1+t)\) with diagonal \(1,1,t+t^{-1}\), positive definite
after removing the radical. Integral isometries form finite groups
by boundedness in the imaginary quadratic lattices. The kernel
modulo 3 on a free integral lattice is torsion-free. For a putative
prime order element \(I+3^a U\), \(a\ge1\) maximal, the binomial
expansion has first nonconstant term of valuation \(a\) for other
primes and \(a+1\) for order three, with later terms deeper.
This proves the assertion also on the Gaussian quotient lattice,
which is free by the unit coordinate in the radical vector.

We successively remove braid factors, allowing limits in \(Q\).
Keep the values at 1, modulo \(\rho\) and on the quotient at \(i\)
fixed throughout.

1. Divide by the central scalar \(t^{k/3}I\) to obtain determinant
   one. The exponent is a multiple of 12, and the two jets still
   agree with the identity modulo \(n/3\).
2. The original value at \(-1\) is unchanged. Its plane action is
   in principal level \(n\), hence is \(\lambda(g)\) for some
   \(g\in\ker\sigma\) by the proof of (7). Divide on the right by
   \(j(g)\). Its two small values are trivial as above. Its derivative
   at 1 is zero, and at \(-1\) divisible by \(n/2\) by (6) and
   the constant last row. What remains at \(-1\) is a translation
   of level \(n\), since the radical is fixed.
3. Remove that translation by powers of \(x,y\) with exponents
   divisible by \(n\), using their integral row basis. They have
   orders dividing \(2,3,4\) respectively at the three fixed tests
   by the [small-order formulas](FOUR_BRAID_FINITE_IMAGES.md#one-word-for-all-parameters).
   At 1 the derivatives of these powers are divisible by \(n/2\).
   Modulo \((t+1)^2\), the fourth power of \(x-I\) or \(y-I\)
   vanishes since its square vanishes at \(-1\). In the binomial
   expansion through degree three the nonconstant coefficients
   for an exponent divisible by \(n\) are divisible by \(n/6\).
   Thus both values at \(\pm1\) are now \(I\) and both derivatives
   are divisible by \(384=n/6\).
4. Remove the derivative (6) by \(u,v,w\) in the table. Use exponent
   \(-a/2\) on \(u\), divisible by 192 and thus by six. Correct
   the remaining two bottom entries by dividing by six and using
   the unimodular rows \((0,1),(1,1)\). Those exponents are
   multiples of eight, and all three powers preserve the fixed
   values. At 1 the initial multiple of 384 gives coefficients
   divisible by 96 even with the possible denominator four.
   The corrections preserve divisibility by eight. The coefficients
   sum to zero by the determinant, so the adjacent-edge correction
   finishes the matching.

Now (4) applies. Discrete points in the kernel of (2) are dense in
the completed kernel since this is an open test. Hence the whole
kernel belongs to \(Q\), proving the equality in Theorem B. In a
central quotient take the image of the same test modulo the image
of the centre, already contained in the braid image. No minimality
of the modulus is asserted.

### The reflection discrepancy itself

From the same table,
\(D_\circ u^{-1}v^{-17}w^{18}\) has trivial tests other than the
derivative at 1, where its coefficients are
\((40,36,-16,0,-28,-32)\). The word \(vwz^{-1}\) also has just
that derivative, with vector \((0,0,-4,4,0,0)\).
Subtract the latter after interchanging labels 3 and 4 by braid
conjugation. Every entry is now divisible by eight. The adjacent-edge
correction and (4) prove \(q(D_\circ)\in Q\), hence \(q(W_0)\in Q\).
Thus the **entire** group generated by \(B_0,W_0\) passes the
congruence braid tests. Its two comparisons realize the full
discrete fibre product by the [order-ten proof](FOUR_BRAID_SALTER.md#the-image-in-the-two-triangle-groups).
The diagonal never contains \((1,\beta(W_0))=(1,Y)\), where here
\(Y\) is the order-five image of the modular square. This also
proves the discrete assertion of Theorem C.

## The exact modular image

To turn (8) into equality on the right, we need all of (7).
For instance (5) on an approximating braid for \(D_\circ\) gives
\((0,-24)\). Its translates only yield multiples of 24. A
three-strand element supplies the missing direction modulo three.

Use [Lee, Definition 4.8 and the example on p. 32](https://arxiv.org/pdf/2405.16607v3#page=32).
The [exact calculation](verify_four_braid_lee.py) expands the two
ellipses and checks the identities directly. Put \(\Phi=1+t+t^{-1}\)
and \(G(r)=\left(\begin{smallmatrix}t-r^2&r\\-\Phi r&t^{-1}-r^2\end{smallmatrix}\right)\).
Read the following list from left to right.

* For \(k=1,\ldots,9\), use \(-1/k\) for odd \(k\) and \(k\) for even \(k\).
* Append \(-11/8,13/17,-18/19,25/9,8/31,-41/17,31/46,
  -38/43,29/37,-20/23\).
* For \(k=21,\ldots,1\) in descending order use \(-k\) for odd \(k\)
  and \(1/k\) for even \(k\).

For \(r=n/m\) use \(m^2G(r)\) at odd positions, starting with the
first, and its adjugate at even positions. Divide the product by
the positive gcd of its Laurent coefficients. The result is
\[
  \begin{pmatrix}a&b\\-\Phi\bar b&\bar a\end{pmatrix},\qquad
  a\bar a+\Phi b\bar b=1.
\]
Conjugate by \(\operatorname{diag}(-\Phi,1)\) over the fraction
field, preserving the order of multiplication. Set
\[
 S_2=\begin{pmatrix}1&1\\0&1+t\end{pmatrix},\qquad
 M_2=S_2\begin{pmatrix}a&-\Phi b\\ \bar b&\bar a\end{pmatrix}S_2^{-1}.
\]
It preserves the upper two-by-two form \(G_2\) since
\(S_2^*G_2S_2=(1+t)\operatorname{diag}(1,\Phi)\).
Use the basis \([e_1-e_2,e_2-e_3,(1,t,t^2)^T]\) to lift it by
\(\operatorname{diag}(M_2,1)\) in three strands, then append a fixed
fourth strand. The calculation checks cancellation of all
denominators and the full Salter form identity. Denote the reduced
element by \(D_L\). Its determinant is one and
\[
 \begin{gathered}
 D_L(1)=D_L(i)=I,\quad D_L=I\bmod\rho,\qquad
 M_2(-1)=\begin{pmatrix}1&3600\\0&1\end{pmatrix}=a_0^{3600},\\
 M_2'(1)=\begin{pmatrix}-8&16\\8&8\end{pmatrix},\qquad
 \ell(D_L)=(-8,8,0,0,0,0).
 \end{gathered}
\]
For example \(a(-1)=1,\ b(-1)=0,\ a'(-1)=-900,\ b'(-1)=900\).
The upper right entry at \(-1\) is
\(-2a'(-1)+2b'(-1)=3600\). Thus \(\tau(D_L)=X^{1800}\).

By (7) choose \(g\in F\) with \(\lambda(g)=a_0^{3600}\) and
\(\sigma(g)=(-16,-8)\), adjusting \(X^{1800}\) by the difference
\((-1816,-8)\in\mathcal A\). Put \(h=j(g)(AB)^{24}\in P\).
Its determinant is one and its edge vector is that of \(D_L\),
since each three-strand full twist adds one on \(12,13,23\).
The small values agree by the two checks above, since \((AB)^3\)
acts by \(t^3I\) on the plane. The value at \(-1\) agrees on the
plane and on the complementary fixed line, as both use the same
three-strand lift, invertible there. The ratio has constant last
row, so (6) gives agreement of the first jet there too.
By (4), \(D_Lh^{-1}\) can be corrected by a point of the profinite
closure of \(L\) to give an element of \(C_*\) with
\(\sigma\tau=(1816,8)\).

Conjugating by braids gives the orbit under permutations of the
three pair coordinates modulo the diagonal. After division by eight
these are \((r-s,q-s)\) for permutations \((r,q,s)\) of \((227,1,0)\).
Their coordinate sums vanish modulo three and the gcd of their
two-row minors is three. Thus their closed span before division
is exactly \(\mathcal A\). Together with (8) this proves
\[
           \tau(C_*)=\ker\lambda,\qquad
           \tau(C_B)=D,\qquad
           \tau(C_*)/\tau(C_B)\simeq\mathcal A
                     \simeq\widehat{\mathbb Z}^{\,2}.              \tag{9}
\]
The last isomorphism uses the completion of a rank-two integral
lattice of index 192. In particular the homomorphism
\(\sigma\tau\) on \(C_*\) kills \(C_B\), even though (1) is only
a coset space.

## The joint comparison and the discrepancy

Let \(\pi:F\to\widehat K_5\) impose the triangle relations
\(X^5=Y^5=(XY)^5=1\). On the relevant domain
\(\alpha=\pi\tau\). Modular reduction at 5 projectivizes to a
surjection \(\chi:\widehat K_5\to\mathrm{PSL}_2(\mathbb F_5)\).
Indeed the two shears generate modulo five, and their product
has trace \(-2\). We first compute
\[
        \pi(D)=\ker\chi\cap\widehat{K'_5},\qquad
        \pi(\ker\lambda)=\ker\chi.
\]

For the first equality the inclusion follows from the two tests
defining \(D\). The image \(F/D\) in \(H\times\widehat{\mathbb Z}^2\)
is a product of the closed local images generated by the two marked
pairs. Indeed taking profinite powers of each generator with a single
prime component isolates precisely that component, by unipotence.
In \(\widehat K_5/\pi(D)\) every factor except that at five dies
since both generators have order dividing five. The factor at five
is \(\mathrm{SL}_2(\mathbb Z_5)\times\mathbb Z_5^2\), by the
commutator argument for (7). The fifth-power relations kill
level-five shears separately from the abelian part by commuting
with \(\operatorname{diag}(2,1/2)\). These shears and their conjugates
kill the whole principal level five. In the elimination for a
diagonal unit \(1+5c\), the product of shears with entries \(5,c\)
followed by elimination reduces, after killing level-five shears,
to a lower shear with entry \(c-c/(1+5c)\), also of level five.
Thus the relations kill \(5\mathbb Z_5^2\) as well. Finally
\((XY)^5\) kills \(-I\) modulo five by the trace calculation.
The quotient is therefore at most
\(\mathrm{PSL}_2(\mathbb F_5)\times\mathbb F_5^2\), and maps
onto it via \(\chi\) and abelianization by the full local product.
This proves the first equality. The second follows since (7)
projects onto all of \(\mathbb F_5^2\).

We next show \(\beta(C_*)\subseteq\widehat{K'_5}\).
The comparison modulo \(S_3\) is already a permutation test.
For the abelianization take a discrete element congruent to \(I\)
at \(t_{10}\) modulo \((1-t_{10})^2\), with \(t_{10}=-\exp(2\pi i/10)\).
A realizing braid exists by the [order-ten theorem](FOUR_BRAID_SALTER.md#counting-the-cosets).
It is pure by faithful permutation reduction modulo \(1-t_{10}\).
Its derivative at 1 on the difference space vanishes modulo 5 by
Taylor expansion. All six edge coefficients vanish modulo 5
because four is a unit. By (5) and agreement of the folds on
braids, its class in \(K_5/K'_5\) vanishes. This finite Laurent
test therefore kills the abelian comparison on its kernel, proving
the inclusion by density.

For the other direction use the [simultaneous approximation](FOUR_BRAID_SALTER.md#finite-group-quotients-and-the-two-closures)
of \(D_*=[W_0,L_0]\) by \(L\). The corrected element lies in
\(C_*\cap\ker\tau\) and has second coordinate
\([Y,Y^{-1}X^{-1}Y^{-3}]\), since both comparisons kill \(L\).
Its normal closure is \(K'_5\) since killing this commutator
makes \(X,Y\) commute. Conjugation by pure braids realizes all of
\(K_5\). Taking closures gives the full second axis. Hence
\[
 (\tau,\beta)(C_*)=\ker\lambda\times\widehat{K'_5},\qquad
 (\tau,\beta)(C_B)=\{(d,\pi(d)):d\in D\}.                         \tag{10}
\]
This proves (3). Finite-index subgroups such as \(K'_5\) have full
induced topology by cores, so these completions really are the
indicated closed subgroups.

More precisely the space (1) has a continuous quotient
\[
 \{(v,k)\in\mathcal A\times\widehat K_5:
                       [k]_{\rm ab}=-v\bmod5\},
 \qquad cC_B\longmapsto
       (\sigma\tau(c),\,\beta(c)\alpha(c)^{-1}).
\]
The formula is constant on right multiplication by \(C_B\).
Given a pair, choose \(n\in\ker\lambda\) with \(\sigma(n)=v\)
and use \((n,k\pi(n))\) in (10). Conversely two pairs in the first
image in (10) with the same displayed invariant differ on the right
by its indicated graph. Thus this is exactly the coset space
seen by these comparisons. In particular \(P\) has infinite
index while \(Q\) is open. We do not claim these comparisons
separate all the points of (1).

## Reduction of full separability

Return to discrete elements upstairs. Use \(\omega\) for the exponent
of \(t\) in the determinant. The map \((\tau,\omega)\) identifies
\(S_0\) with the subgroup of
\(\mathrm{PSL}_2(\mathbb Z)\times\mathbb Z\) given by
\(\tau_{\rm ab}=\omega\bmod6\), using the generator class as 1.
Indeed the modular abelianization is cyclic of order six and
\((AB)^3\) realizes the remaining steps of six injectively.
Its preimage in \(G_0\) has finite index and retracts onto \(S_0\)
by this identification. It contains all braids and the retraction
is their fold. Thus any \(g\in G_0\cap P\) can be divided on the
right by an actual member of \(S_0\) to land in the ambient
profinite closure of \(L\). The reason is continuity of
\(g\mapsto g\,r(g)^{-1}\) for the retraction \(r\) on this open
subgroup. Also \(B_0\cap\ker r=L\). This already gives equivalence
of separability for \(B_0\) and for \(L\).

### Simultaneous specialized matrices

Write \(H_d,L_d,S_d\) for the evaluations of \(B_0,L,S_0\) at
\(t_d=-\exp(2\pi i/d)\), \(d=8,10,18\). Each \(H_d\) has finite
index in the evaluated ambient group by the
[finite-index argument](FOUR_BRAID_SALTER.md#finite-index-from-the-other-embeddings).
The projective three-braid fold \(\beta_d\) is defined on \(H_d\)
by the same kernel inclusion used for the
[twelve maps](FOUR_BRAID_SALTER.md#more-factors-from-deleting-a-strand).
The triangle target is residually finite by reducing projective
matrix representatives over the cyclotomic integer ring modulo
primes preserving a nonscalar entry or diagonal difference.
In \(H_d\) we have
\[
                        L_d=\ker(\beta_d,\det).
\]
Indeed \(H_d=L_dS_d\). For the \(S_d\) part the triangle presentation
says that a trivial fold is a product of conjugates of \(A^d\)
and a power of \(Z=(AB)^3\). The former vanish. On the first two
coordinates \(Z\) acts by \(t_d^3 I\) and fixes the complementary
line, since \(1+t_d+t_d^2\ne0\). Trivial determinant for \(Z^j\)
requires \(d\mid6j\), killing the matrix at ten and eighteen.
At eight we get \(4\mid j\), and \(Z^4\in L_8\) because
\((ABC)^8\) specializes to identity and folds to \(Z^4\).
This proves the equality and also shows that \(L_d\cap S_d\)
is finite.

The full profinite topology on \(L_d\) is induced by \(H_d\).
Given a finite-index subgroup of \(L_d\), shrink to a characteristic
one \(V\) by intersecting the finitely many subgroups of that index
(\(L_d\) is two-generated). Take a finite-index normal subgroup
\(S'\) of \(S_d\) centralizing \(L_d/V\) and avoiding the nonidentity
points of \(L_d\cap S_d\), possible by integral matrix reduction.
Then \(VS'\) is normal and of finite index in \(H_d\), and meets
\(L_d\) in \(V\). Taking cores passes the tests to the evaluated
ambient group.

Let \(T_0\) denote simultaneous evaluation at the three orders.
Its image on \(L\) is precisely the fibre product of the \(L_d\)
over their common permutation \(V_4=\langle x(1),y(1)\rangle\).
Indeed \(t_d\mapsto1\) modulo \(2,5,3\) respectively detects
the permutation faithfully on the difference lattice (even in
characteristic two, the supports detect every pair).
At each coordinate take powers of \(x,y\) by the lcm of the
other two orders. Their orders divide \(d\) since \(A,C\)
commute and have order \(d\) there. The gcd of that lcm with
\(d\) is two, so we obtain \(x^2,y^2\) supported separately.
All braid conjugates are available by normality. Killing these
conjugates leaves two involutions whose product also squares to
one, by \(AyA^{-1}=x^{-1}y\). This leaves at most \(V_4\),
proving the fibre product assertion. In particular \(T_0(L)\)
is finite-index in the product. The kernel of any finite test on this
image contains a product of finite-index subgroups of the factors.
The preceding paragraph therefore induces the test from finite
ambient tests on the three specializations.

### Keeping the same word for the jets

If \(g\in G_0\cap\overline L^{\,\mathrm{prof}}\), then at every
order above \(g_d\in H_d\) by finite index, and \(g_d\in L_d\)
by the kernel description. The permutations agree, so divide
by a single element of \(L\) to arrange \(T_0(g)=1\).
Put \(L_0^*=L\cap\ker T_0\).

For every finite coefficient reduction \(e\) of \(E\), the map
\(L\to e(L)/e(L_0^*)\) factors through \(T_0(L)\). By the induced
tests just proved, we can force an approximating word for \(g\)
to die in that quotient while also matching \(e(g)\). Consequently
\(e(g)\in e(L_0^*)\). We explain why all these finite matches
yield **one** word matching \(E(g)\) integrally.

Take words from \(L_0^*\) matching modulo \(n!\) as \(n\) increases.
The determinant of \(g\) is one. The tests at 1, modulo \(\rho\)
and on the quotient at \(i\) are finite, so eventually agree exactly.
Divide by one such word, leaving the words in the subgroup killing
these values. At \(-1\) the values are translations. Their rows
form a subgroup of \(\mathbb Z^2\). By Smith normal form its
coefficientwise profinite closure meets \(\mathbb Z^2\) in just
that subgroup. Choose lifts of a lattice basis. The row of the
limit has integral coordinates and the coordinates of the words
converge to them in \(\widehat{\mathbb Z}\), by the same Smith form
and injectivity of multiplication by nonzero integers. Strip off
these lifted powers in a fixed order on the words and on \(g\).
Convergence in the remaining tests persists since powers in every
finite test depend on exponents modulo its order. Now the two
first derivatives are additive integral matrices. Applying the same
lattice argument to the **joint** derivative image gives the desired
word. Reversing the divisions proves Theorem D.

### What remains open

Define \(U_0=\ker(E,T_0)\) inside \(G_0\), and \(L_1=L\cap U_0\).
The argument gives the precise remaining equivalence
\[
 B_0\text{ is separable in }G_0
 \quad\Longleftrightarrow\quad
 U_0\cap\overline{L_1}^{\,\mathrm{prof}}=L_1.                   \tag{11}
\]
To see why the smaller closure occurs, take a discrete element
of \(U_0\cap\overline L^{\,\mathrm{prof}}\) and any ambient finite
test. Repeat the simultaneous matching proof with the finite
test appended to the finite values. More explicitly, on
\(T_0(L)\) use the quotient of the **joint** finite image by
the image of \(L_0^*\). The first matching word carries the
prescribed finite value. After dividing by it, keep that additional
test at identity throughout the stripping argument. This produces a word of \(L_1\)
matching that test. Conversely \(B_0\cap U_0=L_1\) since
\(\tau,\omega\) vanish there. Together with the retraction and
Theorem D this proves (11). The centre is contained in the
braids, so separability upstairs and downstairs is equivalent
by quotienting finite images by the central image.

Every point of \(U_0\) already passes the congruence tests for
\(L\) by (4). A further separation must use the ambient profinite
topology. Equivalently, for \(J_0=\ker(\tau,\omega)\) the needed
tests on \(J_0\) come from finite-index normal subgroups of
\(J_0\) invariant under \(S_0\). Indeed the open group of the
retraction is \(J_0\rtimes S_0\). A quotient of \(J_0\) of this
type extends by the finite action of \(S_0\), then by a core,
and ambient tests restrict to such quotients. The outstanding
task is to separate each \(g\in U_0\setminus L_1\) from \(L_1\)
by such a test or exhibit an element surviving them all. Full
intrinsic profinite topology on \(U_0\) has not been assumed.

## Evidence and limits

From the repository root with Python 3.12.3 and SymPy 1.14.0 run

~~~sh
.venv/bin/python research/jones-unknot/verify_four_braid_image.py
.venv/bin/python research/jones-unknot/verify_four_braid_jets.py
.venv/bin/python research/jones-unknot/verify_four_braid_congruence.py
.venv/bin/python research/jones-unknot/verify_four_braid_salter.py
.venv/bin/python research/jones-unknot/verify_four_braid_kernel.py
.venv/bin/python research/jones-unknot/verify_four_braid_lee.py
~~~

These internal checks passed. The first four are the earlier
[congruence](FOUR_BRAID_CONGRUENCE.md#scope-and-replay) and
[Salter](FOUR_BRAID_SALTER.md#evidence-and-scope) controls. The
last two check the finite identities here, including the mod-16
commutator, the edge and derivative corrections and the full
40-factor example. The example is used for (9). Theorem A uses
(8) alone. The simultaneous lifting, quotient and separability
arguments are written proofs. There is no claim of independent
replay, formal verification, external review, or a classification
of \(C_*\) itself.
