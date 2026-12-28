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

## Replay and remaining work

Run from the repository root with SageMath 10.9.

~~~sh
sage -python research/arithmetic/verify_long_twist_obstructions.py
~~~

The [checker](verify_long_twist_obstructions.py) uses exact arithmetic,
no random searches and no numerical isogeny recognition. Internal replay
gave the counts above. The lattice deductions, descent and application
of the imported results require mathematical review. No independent
replay or formal verification is asserted.

A concrete next case is the disjoint four-point cover of \(C_D\).
Here \(C_{DG}\) has genus five and only three copies of \(E\) are
needed there. LT3 concerns a whole Jacobian, so it does not apply
to that factor alone. For two common branches, a second octic with
two copies and no rational elliptic involution is still relevant to
parity. A positive root number with five specialized independent points
would force rank at least six under Mordell–Weil parity. The argument
here produces no such infinite set.
