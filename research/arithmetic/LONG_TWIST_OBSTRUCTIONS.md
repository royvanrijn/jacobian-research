# A rank-five ceiling for low-genus covers of Long's twist

Fix \(E:Y^2=X(X-120)(X+8)\) over \(\mathbb Q\). All ranks, isogenies
and coordinate changes below are over the stated rational ground field.
Write \(C_F\) for the smooth curve obtained by adjoining \(\sqrt F\) to
the rational function field. Branch sets count geometric points, including
infinity, with odd valuation. Multipliers are taken modulo rational squares.

**Theorem LT1 (four characters).** Let \(A,B\) have disjoint two-point
branch sets on the rational line. Suppose that the four squareclasses
\(H,HB,HA,HAB\) are geometrically nonconstant and the corresponding
curves have genera at most two. Over the genus-one cover
\(T:\ a^2=A,\ b^2=B\), the generic rank of \(E^{(H)}\) is at most five.

* For genera \(2,1,2,1\), equality occurs precisely in the example of
  [Long, §§2–6](sources/long-quadratic-twists-2612.01930v1.pdf), up to a
  rational projectivity, relabelling and square factors. Relabelling includes
  choosing any of the four characters as the initial twist. On the cover
  this leaves its squareclass unchanged. Thus every nonsingular rational
  twist value in this equality case has root number \(-1\).
* For four genus-two characters, if two contribute two each and
  \(T(\mathbb Q)\ne\varnothing\), the rank is at most four. The parity
  question with contributions \(2,1,1,1\) and four genus-two characters
  is left open.

**Theorem LT2 (the octic).** A genus-three hyperelliptic curve over
\(\mathbb Q\) with Jacobian isogenous to \(E^3\) is isomorphic over
\(\mathbb Q\) to \(C_D\), where
\[
 D=-2(3t^2+1)(5t^2+3)(4t^2-t+1)(4t^2+t+1).
\]
For **any** \(G\) with four branch points sharing exactly two with \(D\),
the rank of \(E^{(D)}\) over \(\mathbb Q(C_G)\) is at most five.
If \(C_{DG}\) has a degree-two map to a genus-one curve with deck
involution defined over \(\mathbb Q\), rank five again forces Long's
family and sign.

For disjoint even quartics, [LT4](#even-quartics-disjoint-from-the-octic)
forces both quotient curves to lack rational elliptic involutions
in any rank-six example with rational parameters.
[LT5](#the-sign-before-finding-the-last-quotient) proves negative
sign on the entire octic and gives a local test elsewhere.
[LT6](#how-many-of-the-remaining-maps-can-have-low-degree)
forces at least two of the three single contributions in the
four-sextic pattern to require degree at least five.

These are restrictions on generic constructions for one isogeny class.
They do not bound ranks of individual specializations. The rank-five
cutoff in [Park–Poonen–Voight–Wood, §8.3](https://arxiv.org/pdf/1602.01431#page=22)
is a prediction for each fixed twist family. Infinitude at rank at least
six, and even the corresponding positive-sign construction with five
sections outside these cases, remain unresolved here. Exact rank six
would also require upper bounds.

## The one-parameter replacement

In Long's coordinates put
\[
 H=(x^2-1)(x^2-25)(5x^2+3),\quad B=-(x-1)(x-5),
 \qquad A=c(x+1)(x-\lambda).
\]
Cancelling squares in \(HAB\) gives \(-c(x+5)(x-\lambda)(5x^2+3)\).
For a binary quartic with coefficients \(a,b,c_2,d,e\) in descending
order put
\[
 I=12ae-3bd+c_2^2,\qquad
 J=72ac_2e+9bc_2d-27ad^2-27b^2e-2c_2^3.
\]
Use \(j=6912 I^3/(4I^3-J^2)\). This follows by sending a simple root
to infinity and computing the cubic invariants. Indeed \(I,J\) scale by
the fourth and sixth powers of the determinant under linear substitution
(check translation, scaling and reversal), and a cubic has
\(c_4=16I,c_6=32J\) after making it monic by scaling the coordinates.

Equating this \(j\) to each entry of the isogeny list below and taking
all rational roots gives just \(-1,19/9\) among finite nonsingular
quartics. The first makes \(A\) geometrically constant. The collision
at \(-5\) destroys the elliptic factor. The added branch at infinity
also fails. At \(19/9\) the quartic is in class \(E_6\) exactly for
\(c=-1\) modulo squares. Indeed for \(F\) without the multiplier, the
required multiplier has class \(2I c_6(E_i)/(J c_4(E_i))\), since twisting
scales \(c_6/c_4\) by that multiplier. The checker also makes the cubic
directly at a rational root. At 31 the remaining sextic has trace 8,
whereas \(E\) has trace zero. Thus there is no solution even before
requiring positive rank on the parameter curve. Long proves the
stronger geometric nonisogeny at this surviving parameter.

## Why the list of degree-two projections is exhaustive

The issue in varying \(H\) is that an isogeny to a power need not come
with degree-two maps. We prove that it does here.

**Lemma LT3 (small elliptic quotient).** If \(g=2,3\) and a smooth
curve of genus \(g\) over \(\mathbb Q\) has Jacobian isogenous to \(E^g\),
it has a rational involution with genus-one quotient.

### Isogeny and Galois data

Use the following \(E_i:y^2=x(x^2+l_i x+m_i)\). The last column gives
the targets of the quotients by the rational roots in increasing order.

| \(i\) | \(l_i\) | \(m_i\) | two-isogenies |
|---|---:|---:|---|
| 0 | 248 | 15360 | 1, 6, 7 |
| 1 | 272 | 14400 | 2, 5, 0 |
| 2 | 656 | 5184 | 3, 4, 1 |
| 3 | 2576 | 64 | 2 |
| 4 | −1264 | 419904 | 2 |
| 5 | −112 | 40000 | 1 |
| 6 | 224 | 16384 | 0 |
| 7 | −496 | 64 | 0 |

Here \(E_0\) is a translate of \(E\). Translate each kernel root to
zero and use \((l,m)\mapsto(-2l,l^2-4m)\), as in Long §3. The displayed
targets are checked for rational isomorphism. For the odd primes
\[
 (3,5,7,11,13,17,19,37,43,67,163)
\]
in [Mazur, Theorem 1 and §7](sources/mazur-rational-isogenies-1978.pdf),
the discriminant \(a_p^2-4p\) of Frobenius is nonsquare modulo the
respective prime at
\[
 p=(7,7,17,13,7,7,7,19,17,17,17).
\]
Thus there is no stable line at any odd prime, also after a two-power
isogeny. This proves completeness by factoring a rational isogeny
through stable prime-order subgroups, removing full prime torsion by
multiplication first. The \(j\)'s are distinct. Rational endomorphisms
of an elliptic curve over \(\mathbb Q\) are integers, since their
differentials are rational algebraic integers.

Put \(F=E_1\). On \(T_2 F\) choose a basis lifting generators of the
two cyclic order-four kernels along \(1,0,7\) and \(1,2,3\). A second
edge different from the dual makes the composite kernel cyclic, and the
first edges are distinct. Galois matrices are diagonal modulo four. If
the entries are \(a,b,c,d\) in row order, the characters \(c/4,b/4\bmod2\)
describe the actions on the two quotient curves' two-torsion. For example
the first quotient lattice has basis \(e_1/4,e_2\), giving lower entry
\(c/4\). The two characters correspond to 15 and 5 by the quadratic
factors in the table. The determinant modulo four corresponds to \(-1\)
by the Weil pairing. These three squareclasses are independent.

Consequently the integral 2-adic span of Galois contains \(4M_2(\mathbb Z_2)\)
and \(2e_{11}\) (matrix units). Indeed subtract \(d\) times the identity
from a matrix with determinant \(-1\bmod4\) and double to get
\(4e_{11}\bmod8\). The identity supplies the other diagonal. With
determinant \(1\bmod4\), subtracting the scalar leaves a multiple of
four, and the two independent off-diagonal choices now give both other
units times four modulo eight. These four lifts span the full multiple
of four by reduction modulo two after division. Returning to the first
undoubled difference gives \(2e_{11}\).

### The polarization lattice

Take a basis of \(\operatorname{Hom}_{\mathbb Q}(F,J)\) for \(J=\operatorname{Jac} C\).
It has rank \(g\) by the isogeny hypothesis. The sum of the maps gives
an isogeny \(P:F^g\to J\) with kernel \(K\). Indeed, composing with an
isogeny back to \(F^g\) gives a full-rank integer matrix. For no prime
\(\ell\) and nonzero \(v\bmod\ell\) can \(K\) contain \(v F[\ell]\).
Otherwise the corresponding combination factors through multiplication
by \(\ell\) over \(\mathbb Q\), contradicting the basis. At odd \(\ell\)
the module \(F[\ell]\) is simple with scalar commuting ring (complex
conjugation has two distinct eigenvalues, and Schur's lemma applies).
Every simple submodule of its direct sum is thus such a copy. At two,
an element of order eight would give a forbidden copy on applying
\(4e_{ij}\) to its nonzero primitive row. Hence \(K\subset F[4]^g\).

The pullback principal polarization has symmetric positive integral
matrix \(M=P^\dagger P\) for the product pairing. Then
\[
 |K|=\det M,\qquad K\subset\ker M,\qquad
 q(v)=v^TMv=|\ker(Pv)|\,d_v
\]
for a primitive column \(v\), where \(d_v\) is the degree of the
polarizing line bundle on the image elliptic curve. The determinant
identity follows by taking degrees, and the last identity by restriction
to \(F\). On the complex homology lattice the pulled-back alternating
form is the product symplectic form with cross matrix \(M\). The
overlattice given by \(K\) is integral and unimodular since it is the
lattice of \(J\). Equivalently \(K\) is its own orthogonal in
\(\ker M\) for this form modulo one, using fractional lifts. Compare
[Milne, Proposition 16.8 and Remark 16.9](sources/milne-abelian-varieties-2022.pdf).

The adjoint of the elliptic inclusion composed with Abel–Jacobi gives
a curve map of degree \(d_v\) over the algebraic closure. Indeed the
induced pushforward is the adjoint, pullback is the inclusion by
Jacobian duality (on homology these are adjoint by the intersection
pairing), and push-pull multiplies by the degree. Changing the geometric
base point translates the map. Degree one is impossible by genus,
and for degree two the unique deck involution descends since its
conjugates are deck transformations of translates. Thus it suffices to
contradict \(d_v\ge3\) for every primitive \(v\).

### The finite lattice calculation

In the two rows of \(F[2]^g\) write \(U=K[2]\), \(W=2K\subset U\).
Each separate row projection of \(W\) lies in \(U\) by \(2e_{ii}\).
The pure first and second row subspaces of \(U\), viewed in
\(\mathbb F_2^g\), intersect trivially by the forbidden-copy condition.
Hence \(\dim W\le g\). Also \(\dim U\le\lfloor3g/2\rfloor\), since each
pure part has dimension at least \(\dim U-g\). Thus
\(\det M=|U||W|\) runs through powers of two up to 32 or 128.

Choose a basis lexicographically minimizing the diagonal \(a,b[,c]\).
These entries are nondecreasing and at least three. With off-diagonal
entries \(r=M_{12},s=M_{13},t=M_{23}\), sign changes and adding
earlier vectors give \(0\le 2r,2s\le a,\ |2t|\le b\) and
\(2(r+s-t)\le a+b\) by subtracting both from the third. The second
Gram–Schmidt length squared is at least \(3b/4\). Rounding the third
successively along the second and first orthogonal directions subtracts
integer multiples of the corresponding basis vectors, leaving in-plane
squared length at most \((b+a)/4\). Thus the third orthogonal component
has squared length at least \(c/2\). In particular the product of the
diagonal entries is at most four times the determinant, also in dimension
two. These inequalities give the finite loops in the checker.

For every matrix and every binary subspace \(U\), discard forbidden
copies, require both rows in \(\ker(M\bmod2)\), and for each nonzero
parity \(v\) represented with \(q<6\) in the box \([-2,2]^g\) exclude
all three copies \((v,0),(0,v),(v,v)\) from \(U\). Otherwise
\(|\ker(Pv)|\ge2\) for that primitive representative. The box is only
a necessary test. Count the elements of \(U\) whose separate projections
belong to \(U\) and whose rows each lift into \(\ker(M\bmod4)\).
There must be at least \(\det M/|U|\) of them to contain \(W\).
Among 67 and 2825 subspaces respectively, the surviving pairs \((M,U)\)
are none for \(g=2\), and 20 with \(M=4I_3\) and eight with
\(M=\operatorname{diag}(4,4,8)\) for \(g=3\). Subspaces are generated
by adjoining a coset whose minimum binary integer exceeds the previous
maximum. This is exhaustive by splitting off the highest occupied bit.

For the last diagonal matrix, both third-coordinate half periods pair
integrally with all quarter periods, so belong to \(K\), impossible.
For \(4I_3\), \(W=U^\perp\) in the binary symplectic space by integrality
and \(\dim W+\dim U=6\). The dimensions \((\dim U,\dim W)\) are
\((4,2)\) or \((3,3)\). In the former, if either row projection of \(U\) were surjective,
orthogonality would force \(W\) into the same pure row. This plane
forces the opposite projection of \(U\) to have dimension at most one,
so \(U\) contains the whole first-mentioned row, including a unit vector. Thus both projections
have dimension two and \(U\) is their product. Each plane without a
unit vector must be the even-weight plane, giving a forbidden copy.

In the latter case \(U=W\) splits as a product by row projection.
Up to interchange it is \(L\times L^\perp\) for the even-weight plane
\(L\), since a whole row or a unit vector is impossible. For \(v\in L\)
lift \((v,0)\) to \((v+2a,2b)\in K\) in quarter-period coordinates.
The class of \(b\bmod L^\perp\) is linear in \(v\), and the pairing
\(v'\cdot b(v)\) is symmetric by integrality of the pairing of the
lifts. Its diagonal is therefore linear in characteristic two. Choose
nonzero \(v\) where it vanishes. Then \(b\in\langle v,(1,1,1)\rangle\).
Adding twice elements of \(U\) clears the \((1,1,1)\) term and makes
the first row zero off the two coordinates of \(v\). The lift now
lies on a signed weight-two integral column with order four. Its norm
is eight, giving degree at most two. This proves LT3.

## From the involution to the full list

For genus two the elliptic involution and its product with the
hyperelliptic involution each fix two points. Downstairs on the
hyperelliptic line their common involution has two rational fixed points,
one for each fixed pair. Indeed no fixed point can be a branch point
(an involution upstairs would have derivative squaring to \(-1\)
there), so each pair is a whole fibre, distinguished over \(\mathbb Q\).
Use coordinates putting these values at zero and infinity.
Then the curve is \(y^2=h(x)=d\prod_i(x^2-r_i)\). The two quotient
cubics use \(x^2,y\) and \(1/x^2,y/x^3\), each with rational infinity.
Both elliptic curves are in the table. This is the degree-two gluing
mechanism of [Howe–Leprévost–Poonen, Propositions 3–4](sources/howe-leprevost-poonen-split-jacobians.pdf).
Here the quotient coordinates give a direct enumeration, extending
the [two-projection method](QUADRATIC_MIRROR_RANK_TWO_FROM_BIELLIPTIC_TWISTS.md)
without requiring a marked three-torsion point.

Let \(f,g_0\) be the two monic cubics and \(\alpha_i,\beta_i\)
their roots in corresponding order. The rational changes preserving
infinity are affine, giving
\[
 \alpha_i=a+b r_i,\quad\beta_i=c+e/r_i,\quad
 (\alpha_i-a)(\beta_i-c)=k=be.
\]
There is a unique linear solution for \(c,a,k-ac\) from the three
equations, unless the tuples are affinely related. The latter is
impossible since a reciprocal and a nonconstant affine function cannot
agree at three points. Taking \(h=f(a+bx^2)\) absorbs a rational square
by the first quotient. At zero its value \(f(a)\) has class \(e\)
by the reciprocal quotient, so \(b\) has class \(k/f(a)\). Rescaling
\(x\) removes all further choices. This also proves sufficiency by
comparing leading coefficients in the reciprocal variable.

The matching is Galois-equivariant. The first three cubics split, and
the others have pairwise distinct quadratic fields. For a nonsplit
cubic only the self-match exchanging conjugates remains, with
\(a=c=-m_i/l_i,\ k=a^2\). Taking unordered pairs and all permissible
matchings gives \(3\cdot5+3\cdot6+5=38\) models before removing
possible isomorphisms.

Two finite conclusions will be used repeatedly.

1. Deleting any rationally stable pair from the branch set leaves
   a quartic with \(j\) in the table only for \(25H\) and the pairs
   \(\{1,5\},\{-1,-5\}\). In either case the necessary multiplier
   on that quartic is \(-1\). This checks irreducible quadratic pairs
   as well as two rational roots.
2. No two such sextic branch sets can share exactly five points, up to
   rational projectivities. The omitted points must be rational.
   There are 52 single-root marks. Match the remaining five in every
   possible way. Every rational projectivity matching them also matches
   the omitted points.

For this and subsequent matches every root is \(a+b\sqrt d\) with
rational \(a,b\), including rational roots with \(b=0\) and \(d=1\).
A rational projectivity preserves the field of a point. For each
field-compatible permutation equate rational and radical parts of
\(u\alpha+v=\beta(w\alpha+z)\). A nonsingular solution is unique up to
scale since there are at least three points. This includes all rational
coordinate changes, even ones moving a nonshared branch to infinity.

## The character square

As in Long Proposition 2, rational rank for a geometrically nontrivial
squareclass is the multiplicity of \(E\) in the Jacobian. Indeed odd
maps to \(E\) induce homomorphisms on divisor classes with only
two-torsion constants in the kernel. Conversely composing
\(P\mapsto[P-\iota P]\) with a homomorphism induces twice that
homomorphism. Use [Milne, I Proposition 10.1 and III Proposition 6.1](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf)
over the base field for the complement and over the algebraic closure
for the pointed map, which descends on differences. Taking rational
character spaces of the two sign changes therefore adds the four
multiplicities. Riemann–Hurwitz gives genus one for \(T\).

Changing a character by \(A\) or \(B\) toggles two branch points. The
effects on the genus add because the pairs are disjoint. Thus if rank
at least five is possible, either all genera are two, or they are
\(2,1,2,1\) after relabelling. In the latter case one sextic must
contribute two. Its neighboring sextic cannot do so by the five-point
test. Consequently both quartics must contribute one. The deletion
test forces \(H,B\) in Long's coordinates after reflection if necessary.
The remaining pair exchanges one of \(-1,-5\) for a new rational
point. For \(-1\) the one-parameter calculation applies, and Long
Propositions 2 and 3 supply equality and the sign. For \(-5\) the
same quartic test forces the new point \(-1/3\) and multiplier 6.
At 19 the new sextic has trace \(-8\), whereas \(a_{19}(E)=4\).
The complementary elliptic trace would be \(-12\), contradicting
\(12^2>4\cdot19\). This proves the claimed rigidity for these genera.

### Four sextics

Two contributions of two must be opposite by the five-point test.
Write the first sextic \(h=f(x)(x-r)(x-s)\), and let \(u,v\) replace
\(r,s\), respectively. All four exchanged points are rational, as each
toggle exchanges one old and one new point. The opposite sextic must
be a projective transform of a listed model. There are 58 marks by
unordered rational pairs. Take each unordered pair of marks with
repetition, match the remaining four roots as above, and retain only
disjoint removed and added pairs. This gives 134 matches. Test both
assignments and both mixed corners. The product of the multipliers
in \(A,B\) is forced by the transformed opposite sextic, using binary
forms of degree six so that a pole introduces only a square denominator.

Here is the arithmetic test. For a good reduction of a candidate
sextic compute
\[
 T_i=p^i+1-\#C(\mathbb F_{p^i}),\qquad S=(T_1^2-T_2)/2.
\]
If a constant twist contains \(E\), the untwisted polynomial must have
an elliptic factor of trace \(t=\pm a_p(E)\), so
\(S=2p+t(T_1-t)\). Indeed the other two roots have product \(p\).
At a good odd prime of the model and \(E\), the twisting character
must be unramified, since otherwise inertia acts by a nontrivial
scalar on the twisted rational Tate module. Thus for known multiplier
\(d\) take \(t=(d/p)a_p(E)\). This uses the point-count formula in
[Milne, III Theorem 11.1](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf)
and good reduction, for which prime-to-\(p\) torsion specializes
isomorphically over an unramified extension by finite étaleness.
The checker counts directly, using the norm to test squares over
\(\mathbb F_{p^2}\). At a simple branch at infinity it first moves
infinity away from the branch set.

At good primes from 7 to 59, no match passes for both mixed corners.
This already proves the ceiling. For the refinement about rational
parameters, six marked corners pass individually. Up to reflection,
write \(A=\alpha(x-r)(x-u), B=\beta(x-s)(x-v)\), ordering the
surviving corner first. They give only two rows.

| \(h\) | \(r\) | \(s\) | \(u\) | \(v\) | \(\alpha\beta\) | \(\alpha\) |
|---|---:|---:|---:|---:|---:|---:|
| \(25H\) | 1 | −5 | \(-19/9\) | \(-1/3\) | −6 | −1 |
| \(-343(x^2-4/49)(x^2-900/49)(x^2+500/49)\) | \(2/7\) | \(-30/7\) | \(-110/7\) | \(230/77\) | −55 | 5 |

To check the last column multiply the mixed sextic by the displayed
class and test further twists by every signed squarefree product
supported on \(2,3,5\), the discriminant and coefficient denominators
of this model. The inertia argument proves exhaustiveness, and only
the trivial further twist survives the signed tests. No sufficiency
is needed.

In the first row the two homogeneous quadratics have no simultaneous
square values modulo 7 on \(\mathbb P^1(\mathbb F_7)\), allowing zero.
In the second put \(z=7x/2\). The classes are
\(5(z-1)(z+55)\) and \(-(z+15)(11z-115)\).
Infinity and \(z=-55\) are impossible. The first square forces
\(t^2=5(z-1)/(z+55)\). Substituting \(z=(5+55t^2)/(5-t^2)\)
in the second and writing \(t=m/n\) in lowest terms gives
\[
 (m^2+2n^2)(13n^2-18m^2)=\square .
\]
Both factors are positive, with gcd dividing 49 since their indicated
linear combination with coefficients 18 and 1 is \(49n^2\).
The first is prime to 7 because \(-2\) is nonsquare there. Both must
be squares. Modulo eight the first rules out odd \(n\), then the
second rules out odd \(m\). This finishes LT1.

## The genus-three curve and quadratic base changes

Apply LT3 to a hyperelliptic genus-three curve with Jacobian isogenous
to \(E^3\). Write \(\sigma\) for the elliptic involution and \(\iota\)
for the hyperelliptic involution. They commute, and the quotient by
both has genus zero. The third quotient, by \(\iota\sigma\), has genus
two by decomposing differentials under the sign changes, with Jacobian
isogenous to \(E^2\). The common base is its hyperelliptic line, hence
split over \(\mathbb Q\) by the genus-two canonical map. The inertia
groups upstairs have order two. The three involutions
\(\iota,\sigma,\iota\sigma\) fix \(8,4,0\) points respectively, giving
\(4,2,0\) branch values on this line. Thus the genus-two cover has all
six branch points, the genus-one cover four of them, and the remaining
degree-two cover the complementary pair. The quartic deletion test
fixes their equations as \(H,HB,B\) modulo squares. In particular
the last cover is rational,
\(x=(1+5t^2)/(1+t^2)\). Pulling back \(H\) gives \(D\) times
\((16t/(1+t^2)^3)^2\). This proves uniqueness. Existence also follows
from the two elliptic projections of \(25H\) and the surviving quartic.

Now the generic rank over \(C_G\) is three plus the multiplicity in
\(C_{DG}\). The latter is another octic sharing six roots with \(D\).
Each omitted pair is a whole irreducible quadratic, since \(D\)
factors into four such quadratics. If the second multiplicity were
three, uniqueness would identify the two branch sets by a rational
projectivity. But all 24 projective matches between the six-point
subsets obtained by deleting one factor on each side extend to matches
of the omitted pairs, a contradiction.

For the sign assertion suppose the second octic has a rational elliptic
involution. It induces a rational projective involution on the parameter
line acting freely on its eight branch points. Among the common six it
pairs at least four internally. Choose two such pairs forming a rationally
stable four-set. This is automatic if only four points pair internally.
If all six do, the permutation of the three pairs commutes with Galois
in the sense that Galois permutes the pairs, and its image is a two-group
because the six points lie in quadratic fields. Hence one pair is stable
and its complement works.

For each of the four possible common six-sets, omit one more quadratic
and run the projective matching test on the remaining four. Require
trace zero of the matrix and no fixed branch on the four-set.
If the omitted common pair moves, its image must be the new pair.
Discarding the original octic gives six possibilities. For each,
one of 23, 31, 37 excludes two copies of \(E\) even allowing either
sign, since the necessary identity is now
\(S=3p+t^2+2t(T_1-2t)\).
If the omitted pair is preserved, the six surviving choices of common
set and involution all preserve the missing pair of \(D\) as well,
and both fixed points are rational. Put those points at zero and
infinity so the involution becomes \(t\mapsto-t\) in the new coordinate.
All octic branches are free orbits, as are the two pairs in \(G\).
Writing \(x=t^2\), the two octics descend to quartics differing by
one branch replacement, and \(G\) descends to a quadratic with these
two branch values. Indeed the binary products of each pair are
multiples of \(t^2-c\), and all scalar factors are retained.
Adjoining \(\sqrt{x}\) and this second square root gives precisely
the \(2,1,2,1\) situation of LT1, after choosing the sextic character
as initial twist. This proves LT2.

## Even quartics disjoint from the octic

**Theorem LT4 (the two quotients).** Put
\[
 d(u)=-2(3u+1)(5u+3)(16u^2+7u+1),\qquad G(t)=g(t^2)
\]
where \(g\) is a squarefree rational quadratic prime to \(u d(u)\).
Let \(m_2,m_3\) denote the multiplicities of \(E\) in the Jacobians of
\(C_2=C_{dg}\) and \(C_3=C_{udg}\). Then the generic rank over
\(\mathbb Q(C_G)\) is \(3+m_2+m_3\).

* Always \(m_3\le2\). If \(C_G\) has a real point then \(m_2\le1\).
* A rational elliptic involution on \(C_3\) gives \(m_3\le1\).
  A rational elliptic involution on \(C_2\) with \(m_2>0\) gives \(m_3=0\).

Thus with rational parameters, rank six requires exactly \(1+2\)
and **neither** quotient can have a rational elliptic involution.
Here an elliptic involution means a degree-two deck transformation
with genus-one quotient. The original genus-five curve always has
the specified involutions.

Indeed the two signs on \(t,y\) for \(y^2=d(t^2)g(t^2)\) give
quotients by \((t,y)\mapsto(-t,\pm y)\) with coordinates
\((u,y)\) and \((u,ty)\). Their differentials account for all five
dimensions. The quadratic character decomposition over \(C_G\)
now gives the rank formula. The branch at zero on \(C_3\) rules out
\(E^3\) by LT2 since \(D\) has no rational branch.

For \(m_2=2\), match the roots of \(d\) with the four remaining roots
after deleting a stable pair from each of the 38 models. The four
projectivities give just two classes for \(g\), including the scalar
from pulling back the binary sextic and dividing by \(d\):
\[
 u,\qquad -3927(u+7/33)(u+33/119).
\]
The first has the wrong branch data. The second makes \(G\) strictly
negative on the real projective line, also at infinity.

### Involutions on the eight branches

Write \(S=\{0,\infty\}\cup Z(d)\). A rational elliptic involution
induces a projectivity free on the eight branches, as in LT2. At
least four points of \(S\) pair internally. If all six pair internally,
a stable four-subset exists since only one pair of points is nonrational.
In the coordinate \(1/(u-2)\) all six points are finite. For each
stable pair removed from \(S\), test all trace-zero projectivities
of the other four without fixed branches. If the removed pair moves,
its image gives both new roots. The complete moving list is

| Projectivity on \(u\) | \(g\) up to nonzero scalar |
|---|---|
| \(-(5u+3)/(15u+5)\), \(1/(5u)\) | \(25u^2+35u+16\) |
| \(-(4u+1)/(12u+4)\) | \((4u+1)(16u+7)\) |
| \(-(33u+7)/(119u+33)\) | \((33u+7)(119u+33)\) |
| \(1/(16u)\) | \((48u+5)(16u+3)\) |
| \((5u+3)/(13u-5)\) | \((13u-5)(7u+1)\) |

All five have \(m_3=0\) by the point counts below. The unique free
involution preserving \(S\) is \(u\mapsto-(3u+1)/(5u+3)\).
In \(x=(1+5u)/(1+u)\) this is negation and \(ud(u)\) becomes
\(16H(x)/(5-x)^6\). The extra pair has equation \(x^2=z\)
with \(z\ne0\) rational. With \(F(v)=(v-1)(v-25)(5v+3)\), the two
quotients now have equations, up to a common constant,
\[
 y^2=F(v)(v-z),\qquad y^2=vF(v)(v-z).
\]
For the second to supply two copies, its five fixed points
\(0,1,25,-3/5,\infty\) must match one of the 52 marked configurations
of five. There is no match, using \(1/(v-2)\) on that fixed set.
For the first to supply one copy its \(j\) must be in the table.
Solving the eight polynomial equations over \(\mathbb Q\) leaves
16 distinct nonzero values. At each the second curve fails the
genus-two point-count test for either sign at some prime from 7 to 59.
This handles the entire family without bounding the height of \(z\).

### Involutions on the six branches

If \(C_2\) has an elliptic involution and \(m_2>0\), one of the
two elliptic quotients must be isogenous to \(E\). Choose the ordering
of the two rational fixed points downstairs so this quotient uses
\(X^2,y\) in coordinates where the involution negates \(X\) and
the sextic is even. At least one pair of roots of \(d\) must be
exchanged internally.

If all four are paired, the unique free rational involution on them is
\(-(33u+7)/(119u+33)\) with fixed points \(-1/7,-7/17\).
For both orders \(p,s\) put \(X=(u-p)/(u-s)\). The two known
orbits of branches give two known squared coordinates. Use a variable
third one and solve the cubic's \(j\) equations. Pulling back that
third root and retaining squarefree quadratics prime to \(ud\)
gives 34 distinct monic possibilities.

Otherwise choose the internally exchanged pair, a rationally stable
pair. Use the two charts \(v=1/(u-i)\), \(i=0,1\), so the fixed
point going to zero is finite in at least one chart. Write it as \(w\)
and the pair's monic equation as \(q(v)=v^2-Uv+V\). Then take
\[
 X=\frac{v-w}{mv-n},\qquad m=2w-U,\quad n=Uw-2V .
\]
Indeed \(X\) takes opposite values on the pair, of square
\(1/(U^2-4V)\). With the zero prescribed this determines the pole,
including \(m=0\). The determinant is \(2q(w)\ne0\).
If the remaining two old points have transformed binary equation
\(aX^2+bX+c=0\), their squares satisfy
\(a^2 Z^2+(2ac-b^2)Z+c^2=0\). Multiply by
\(Z-1/(U^2-4V)\) and solve the eight \(j\) equations for \(w\).
An infinite squared root would be a fixed branch and is inadmissible.
Negating the two transformed points and undoing the substitution
gives 14 further monic possibilities. The checker uses homogeneous
degree two throughout the inverse change, including drops of degree.

For each of these 48 pairs and the five in the moving list, a good
prime between 11 and 37 excludes even one copy on \(C_3\) for
both signs. In addition to \(T_1,S\) from LT1, count \(T_3\) over
\(\mathbb F_p[w]/(w^3-w-n)\) with the first \(n\) giving no root.
Set \(e_3=(T_3-T_1^3+3T_1S)/3\). Newton's identities and duality give
\[
 X^6-T_1 X^5+S X^4-e_3 X^3+p S X^2-p^2T_1 X+p^3.
\]
Neither \(X^2\pm a_p(E)X+p\) divides it at the witness prime.
The same inertia argument as in LT1 permits arbitrary rational
multipliers. This proves LT4.

## The sign before finding the last quotient

**Theorem LT5 (local test and octic sign).** For \(h\in\mathbb Q^\times\)
put \(s=-2h\), \(k_p=v_p(s)\), \(s_p=s p^{-k_p}\). Then
\[
 W(E^{(h)})=-\operatorname{sgn}(s)\,\eta_3(s)\eta_5(s),\qquad
 \eta_p(s)=
 \begin{cases}
  1&k_p\text{ odd},\
  \epsilon_p(s_p/p)&k_p\text{ even},
 \end{cases}
 \quad \epsilon_3=1,\quad\epsilon_5=-1 ,
\]
where \((s_p/p)\) denotes the Legendre symbol. In particular
\(W(E^{(D(t))})=-1\) **on all of** \(\mathbb P^1(\mathbb Q)\),
using the binary value at infinity. This holds after arbitrary
rational base change at every rational point of the new base.

Use Long's model \(E^{(-2)}:y^2=x(x-1)(x+15)\) with integral
model \(V^2+UV=U^3+4U^2+U\) of discriminant \(225\). It is good
outside 3 and 5, nonsplit multiplicative at 3 and split multiplicative
at 5 by the node tangents of the first model. Twist by \(s\).
For the local calculation see [T. Dokchitser, §§3.3–3.4, Theorem
3.12, Proposition 3.17 and Examples 3.20–3.22](sources/dokchitser-parity-notes-1009.5389v2.pdf).
At a good prime the underlying representation is unramified with
positive determinant on Frobenius. After twisting by the quadratic
character \(\chi_p\), its root number is \(w(\chi_p)^2=\chi_p(-1)\)
by the unramified twist and duality formulas. This includes 2.
At a multiplicative prime the semisimplification is again unramified
with positive determinant. A ramified twist has no inertia invariants
on either representation, so the determinant correction is trivial,
giving the same formula. An unramified twist there has local sign
\(\epsilon_p\chi_p(\mathrm{Frob}_p)\), and \(\chi_p(-1)=1\).
Ramification at these odd primes is exactly odd \(k_p\). Multiplying,
the finite product of \(\chi_p(-1)\) is \(\operatorname{sgn}(s)\)
by quadratic reciprocity (the global character is trivial on \(-1\)).
The archimedean root number is \(-1\).

For coprime \(m,n\) the class of \(s\) at \(t=m/n\) is represented by
\[
 (3m^2+n^2)(5m^2+3n^2)(4m^2-mn+n^2)(4m^2+mn+n^2)>0 .
\]
At 3 exactly one factor vanishes, according as \(3\mid n\),
\(3\mid m\), or \(m/n\equiv\pm1\). Its valuation is one. At 5 the
valuation is one if \(5\mid n\) or \(m/n\equiv\pm2\). For the
last two factors use \(4(4m^2\pm mn+n^2)=(2n\pm m)^2+15m^2\)
at either prime. Otherwise the product is \(3n^8\bmod5\) for
\(m/n\equiv0,\pm1\), a nonsquare. Both corrections are always \(+1\).
In particular no sign change is available on the nonbielliptic
second octics of LT2 either.

### Using the test on four sextics

Choose the full character \(h\) first. On \(T\) use the sign of
\(h(x)\), unchanged by either square toggle. At a proposed rational
point \(x_0\) off the branches the two multipliers for exchanges
\(r\to u,\ s\to v\) are forced, modulo squares, by
\((x_0-r)(x_0-u)\) and \((x_0-s)(x_0-v)\). Use binary forms for
infinity. Thus the sign and a rational lift can both be imposed
before solving the last quotient equations.

One positive unbranched lift suffices for the sign condition if
\(T(\mathbb Q)\) is infinite. The sign is locally constant in the
real, 3-adic and 5-adic neighborhoods in LT5. Translate the lift
by multiples of a nontorsion rational point tending simultaneously
to zero in the three compact groups, obtained by differences in
a convergent subsequence. Each squareclass occurs only finitely often
by [Faltings, Satz 7, p. 365](sources/faltings-1983-endlichkeitssaetze.pdf)
on its fixed smooth genus-two twist of \(C_h\) and finiteness of the
map from \(T\) to the line.

For clarity, generic independence persists outside a finite set here.
As in [Long, Proposition 4](sources/long-quadratic-twists-2612.01930v1.pdf),
untwist on the connected double cover of \(T\) by \(\sqrt h\).
The degrees of the resulting maps to \(E\) give the squared norms
of pullbacks of an invariant differential with the area norm normalized
on \(E\). The Gram matrix has rational entries by polarization and
is positive definite since a rational null vector would give a constant
combination, necessarily two-torsion by oddness. For each map and each
pair sum the canonical height divided by \(h_{\rm abs}(x)/8\) tends
to its degree. Indeed the height differs by a bounded term from half
the height of the elliptic \(X\)-coordinate, and the difference of the
corresponding divisors after degree normalization has degree zero.
Its height is \(o(h_{\rm abs}(x))\) by adding either sign to an
arbitrarily small positive rational multiple of the pole divisor of
\(x\), then using boundedness below for ample heights. Thus the
normalized height matrices tend to the positive definite one, and
bounded rational \(x\)-height costs only finitely many parameters.
Five sections under these conditions would give infinitely many
rank-at-least-six twists **assuming Mordell–Weil parity**.

For a positive-sign example with fewer sections take
\[
 h=H,\quad A=-(x-1)(9x+19),\quad B=15x(x+1),\qquad
 (x,a,b)=(3/17,70/17,30/17).
\]
The class is \(1799490\) with positive sign. The quotient \(y^2=AB\)
via \(w=1/(x-1)\) has cubic \(w^4 A(1+1/w)B(1+1/w)\).
Multiplying the two coordinates \(w,w^2y\) by its leading coefficient
gives the monic model and point \((1020,-9000)\). Its orders at good
primes 11 and 17 are 6 and 10. The differing 5-parts imply nontorsion
by prime-to-residue-characteristic injectivity. Hence \(T\) has
positive rank, since the nonconstant map of pointed genus-one curves
induces an isogeny on their Jacobians. The contributions are exactly
\(2,1,0,0\) in order \(h,hA,hB,hAB\) by the projections below, the
five-point test and the two genus-two exclusions. This example only
demonstrates the local and parameter requirements.

## How many of the remaining maps can have low degree?

**Theorem LT6 (four sextics).** Assume all four characters in LT1
have genus two and one, denoted \(h\), contributes two. Call a map
small here if it is a rational morphism of degree at most four to
an elliptic curve in the rational isogeny class of \(E\).

* In the \(2,1,1,1\) pattern at most one of the last three curves
  has a small map, even without imposing rational solubility.
* If \(T(\mathbb Q)\) is infinite then at most one of the other
  three has a small map, regardless of their contributions.

Each sextic has at least two rational branch points from the two
exchanges. Thus any elliptic factor gives a map by Abel–Jacobi
based at a rational branch point. The degree restriction concerns
maps to **all eight** targets. No bound on the degree follows from
multiplicity one alone.

### Completing five fixed branches

A neighbor of \(h\) keeps five fixed branches and adds one rational
branch, possibly infinity. We give the finite procedure for any
of the five-sets used below. Translate the image of a rational
Weierstrass point to the origin. The hyperelliptic involution then
acts by negation on the map since a hyperelliptic fibre is linearly
equivalent to twice the base point. The induced map of lines \(R\)
has the same degree. Above the four elliptic branch values, the points
of odd multiplicity are exactly the six sextic branches. This follows
by pulling back the quadratic extension, which is nontrivial because
the map does not factor through the rational line. Compare
[Shaska, §3, Theorems 1–2](https://arxiv.org/pdf/1209.3187#page=5)
for ramification types. We use the parity rule directly, allowing
higher ramification.

In degree two the involution must pair four fixed branches with
each other and the fifth with the unknown point. Omit each rational
singleton, find the free involutions of the four-set and take the
image of the singleton. This is a necessary test only.

In degree three the odd counts are \(3,1,1,1\). The three-point fibre
is rational as a set. By translation by its rational target two-torsion
point we may use the three roots of a listed cubic as the singleton
values. Two fixed singleton points \(p,t\) can be chosen as a stable
pair. Indeed if the new point is a singleton the remaining two are
stable, and otherwise three fixed singletons include a rational one
since the five-set splits into linear and quadratic factors. Use
\(K=\mathbb Q(p,t)\). The corresponding target roots \(e_1,e_2\)
must have the same splitting field and \(e_3\) is rational.
Range over all assignments, making the target coordinate
\((Y-e_1)/(Y-e_2)\). The triple now maps to 1 and the last singleton
to \(\lambda=(e_3-e_1)/(e_3-e_2)\).

If the new branch is a singleton put \(X=(x-p)/(x-t)\).
The map has form \(X(X-a)^2/[k(X-b)^2]\) over \(K\), since zero
and infinity have odd multiplicity and the map has degree three.
For the monic fixed triple \(P=X^3+P_2X^2+P_1X+P_0\) we require
\[
 X(X-a)^2-k(X-b)^2=P,\quad
 k=-P_2-2a,\quad 2kb=P_1-a^2,\quad (P_1-a^2)^2+4kP_0=0 .
\]
Solve the last quartic over \(K\), removing \(k=0\) and common
factors. The fibre at \(\lambda\) needs a repeated root. Its unique
odd root gives the new branch even if all three coalesce.

If the new branch belongs to the triple, scale \(X\) to place the
remaining fixed singleton at 1 and divide the target by \(\lambda\).
Write the fibre identity
\[
 X(X-a)^2-(wX-c)^2=(X-1)(X-c)^2 .
\]
Indeed the constant term fixes the denominator up to the displayed
choice of sign, with \(c\ne0\). Comparing coefficients gives
\(a=c+(1-w^2)/2\) and \((w-1)^2((w+1)^2-4c)=0\).
The first factor forces cancellation. Substitute \(c=(w+1)^2/4\)
and require the known pair in the triple to divide
\(X(X-a)^2-\lambda^{-1}(wX-c)^2\). Take the gcd of both remainder
coefficients as polynomials in \(w\). Every gcd is nonzero.
For its roots in \(K\), recover the third branch by division and
undo the scaled coordinate. Neither calculation discards a new
branch at infinity in the original coordinate.

In degree four the odd counts are \(4,2,0,0\) or \(2,2,2,0\).
In the former case, over the algebraic closure, sending the two
even values to zero and infinity makes \(R\) a scalar times the
square of a degree-two function. Its deck involution on the source
line is rational since the two values are stable as a pair and
another ordering merely replaces the function by a scaled reciprocal.
It lifts to the sextic by fixing the elliptic function field in the
pullback. The lifted involution has genus-one quotient since the
quotient maps nontrivially to the target and Riemann–Hurwitz bounds
its genus by one. This case is covered by the degree-two test.

In the latter case translate the unique even target to infinity.
The partner \(s\) of the unknown branch is rational. Set \(X=1/(x-s)\)
and partition the other four fixed points into two pairs with monic
quadratics \(F,G\) in \(X\). Include pairs exchanged by Galois.
Those require two quadratic orbits over the same field since a
rational point would fix its pair, and either quadratic orbit then
identifies the character interchanging the pairs. Use their field of
definition \(K\) and the target assignments as above, with \(e_3\)
the value at infinity on the source. Put
\[
 P=F(X)(X-a)^2,\quad Q=G(X)(X-b)^2,\quad m=(e_3-e_1)/(e_2-e_1).
\]
Writing \(R=N/L\) with \(L\) monic gives
\(N-e_1L=(e_3-e_1)P\) and \(N-e_2L=(e_3-e_2)Q\). Hence
\[
 mP+(1-m)Q=(X^2+vX+t)^2,\qquad
 \operatorname{disc}_{3}(P-Q)=0 .
\]
The binary cubic in the second equation is the fibre of \(e_3\)
after removing one infinity. A degree drop retains an infinity
root. Determine \(v,t\) successively from the cubic and quadratic
coefficients of the first equation. Use a lexicographic Gröbner
basis of the two remaining coefficients together with the cubic
discriminant in \(K[a,b]\). The unit ideal excludes a solution and
the basis \(a-b\) forces cancellation. In every other case the
quotient algebra has dimension two with two distinct solutions
in \(K\), so no roots are missing. Recover the odd root as before.

### Results and the parameter obstruction

Run this procedure on all 52 single marks. For each distinct change
require the genus-two Frobenius test of LT1 for a possible \(E\)
factor up to constant twist. The check allows either sign at each
good prime through 59, so a rejection excludes every multiplier.
A survivor still needs an actual map. Up to reflection, the six
surviving marked changes give exactly the following rows, with
\(J=-7(x^2-1)(x^2-225)(x^2+125)\) obtained from the second model
in LT1 by \(z=7x/2\) and renaming \(z\) as \(x\).

| Full character | Replacement | Toggle, including multiplier | Degree |
|---|---|---|---|
| \(H\) | \(1\to-19/9\) | \(a=-(x-1)(9x+19)\) | 2 |
| \(J\) | \(1\to-55\) | \(b=5(x-1)(x+55)\) | 2 |
| \(J\) | \(15\to65/79\) | \(c=-(x-15)(79x-65)\) | 3 |

For the first two, putting the two fixed points of the elliptic
involution at zero and infinity gives a cubic isomorphic to \(E_0\).
The multipliers are forced by LT1. For the third put
\(f=Jc/(x-15)^2\) and
\[
 U=\frac{-3600(x+1)(2x+5)^2}{(79x-65)(x^2+125)},\qquad
 V=\frac{7200(x-35)(11x-25)(2x+5)}
 {(79x-65)^2(x^2+125)^2}.
\]
Then \(U(U^2+272U+14400)=f V^2\), giving the degree-three map to
\(E_1\). The only further twist surviving the signed test in LT1
is the trivial one, using the primes of the discriminant and
denominators of \(f\) together with \(2,3,5\) for the support.
Each row contributes exactly one by the five-point test.

If **both neighbors** have small maps, combine the corresponding
rows and reflections with distinct removed points. The opposite
sextic always fails the Frobenius test. If a **neighbor and the
opposite** have small maps, repeat the five-set procedure starting at
each displayed neighbor and removing in turn one of the other three
old rational roots. Require disjoint exchanges. On all eight surviving
marked outputs (counting map degrees separately) the other neighbor
fails the same Frobenius test. These two alternatives prove the first
assertion of LT6. Here are intermediate counts for checking the
finite reduction. The cubic columns count choices of fixed singletons
before solving over the eligible fields. Quartic systems include the
target assignment.

| Marks | New singleton | New in triple | Quartic systems | Basis \(a-b\) | Finite nonempty |
|---|---:|---:|---:|---:|---:|
| 52 | 168 | 232 | 2104 | 140 | 4 |
| 9 | 36 | 54 | 486 | 10 | 0 |

For the second assertion, in the neighbor-and-opposite case four
of the eight outputs are the two full opposite corners of LT1
(each appears at degrees two and three). Their multipliers are
forced and \(T(\mathbb Q)\) is empty by the two descents there.
For the other four outputs the putative opposite degree-two maps
fail the \(j\) test on both elliptic quotients of every free
involution. In the two-neighbor case the pairs
\[
 (a,a(-x)),\quad(b,b(-x)),\quad(c,c(-x)),\quad(b,c(-x))
\]
have no simultaneous squares even allowing zero on
\(\mathbb P^1(\mathbb F_7)\). The remaining choice \((b,c)\)
has a positive-sign point \(x=25/11\) with square roots
\(210/11,420/11\) and class \(J(x)=190\bmod\mathbb Q^{\times2}\).
Here the generic rank is four. The parameter condition is essential.

In fact the quotient \(y^2=bc\), in \(w=1/(x-1)\), has cubic
\(54880(w-1/14)(w+1/56)(w+79/14)\). Set
\(X=(54880w+980)/4900,\ Y=54880 w^2 y/70^3\). This gives
\[
 L:\quad Y^2=X(X-1)(X+63).
\]
We give the descent to show \(L(\mathbb Q)\) is finite. If it
were infinite, by [Mordell–Weil, Milne I.16.7](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf)
each coset modulo doubling would have infinitely many representatives.
Choose one in each with finite, distinct \(X\)-coordinates, avoiding
two-torsion and pairwise differences in two-torsion. The squareclasses
\((X,X-1)\) distinguish the chosen representatives. Indeed if two
pairs agree, the line through one point and the negative of the other
shows by evaluating at each cubic root that all three differences
between the abscissa of the difference point and the roots are
squares. Such a point \((X_0,Y_0)\) is twice a rational point.
Choose \(r_i^2=X_0-e_i\) for roots \(e_i\) with
\(\prod r_i=-Y_0\). Put \(S=\sum_{i<j}r_i r_j\). Direct substitution
shows the line of slope \(-\sum r_i\) through \((X_0,-Y_0)\)
meets the curve twice at abscissa \(X_0+S\), proving the claim.

Write \(X=iR^2/T^2,\ X-1=jU^2/T^2,\ X+63=ijV^2/T^2\).
Here \(i,j\) are signed squarefree, \(i\mid63,\ j\mid2,\ ij>0\).
Indeed the reduced denominator is square by the cubic, and a prime
of odd numerator valuation must divide a root difference. The real
intervals force the signs, and \(ij\) is squarefree since the supports
are disjoint. Reducing
\[
 iR^2-T^2=jU^2,\qquad iR^2+63T^2=ijV^2
\]
modulo 32, with \(R,T\) not both even, leaves just
\((1,1),(1,2),(-7,-1),(-7,-2)\). But full rational two-torsion
and positive rank would give at least eight cosets. This proves
finiteness, hence also finiteness on \(T\), and completes LT6.

## Replay and remaining work

Run from the repository root with SageMath 10.9.

~~~sh
sage -python research/arithmetic/verify_long_twist_obstructions.py
sage -python research/arithmetic/verify_long_even_and_sextics.py
~~~

The [original checker](verify_long_twist_obstructions.py) supplies
the models and the earlier exclusions. The [second checker](verify_long_even_and_sextics.py)
replays LT4–LT6 using exact arithmetic. Its finite sign comparisons
against elliptic root numbers are controls on the formula. The proof
of that formula uses local representations. Both runs are internal.
The enumerations, descent, specialization argument and applications
of imported results still need independent mathematical review.
No independent replay or formal verification is asserted.

For an even disjoint quartic, the remaining rank-six problem is
\(m_2=1,m_3=2\) without rational elliptic involutions and with an
infinite rational parameter curve. LT3 cannot force an involution
from either of these partial multiplicities. General disjoint
quartics need not have this splitting. For a positive sign, leave the
octic entirely. In the four-sextic pattern seek at least two maps of
degree five or greater whose curves have no lower-degree map to the
isogeny class, testing LT5 at a rational lift and proving positive
rank of the parameter curve. Neither infinitely many twists of rank
at least six nor finiteness has been established.
