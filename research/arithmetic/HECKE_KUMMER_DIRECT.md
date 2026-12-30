# Four maps on a common twist for the 431 surface

Use the [curves and matching](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499)
of conductors \(431,228442499\). Set
\(V=E[2](\overline{\mathbb Q})=A[2](\overline{\mathbb Q})\)
using this matching, with Galois image \(S_3=\mathrm{GL}(V)\).
Let \(C/\mathbb Q\) be smooth projective geometrically connected,
hyperelliptic of genus at least two with involution \(\iota\),
quotient \(\mathbb P^1\) and set of geometric Weierstrass points \(W\).
An odd map here means \(f\iota=-f\), with no parity condition on its degree.

## A weaker sufficient criterion

**Theorem (Separate independence).**
Suppose there are two odd maps over \(\mathbb Q\) to each
of \(E,A\). Record their values on \(W\) as four columns in \(V^W\).
Suppose the first two columns are linearly independent over \(\mathbb F_2\)
and the last two columns are linearly independent over \(\mathbb F_2\).
Then the rational points of \(\operatorname{Kum}(E\times A)\) are dense
in its \(\mathbb Q_p\)-points separately at every sufficiently large prime.
Relations **between** the two pairs are allowed.

In particular, if \(W\) has a Galois orbit of size not divisible by four it suffices to have
\(\operatorname{rank}\operatorname{Hom}_{\mathbb Q}(JC,B)\ge2\)
for each \(B=E,A\).

The result applies to direct maps as well as maps through a gluing.
It weakens the joint connectedness assumption in the
[rational-base criterion](HECKE_KUMMER_TWISTS.md#a-criterion-for-other-primes).
The starting point is [Konstantinou–Navone–Spencer, Theorem 1.7 and
§§5–7](https://arxiv.org/pdf/2612.02165) for the square of a single curve.
Here the two pairs may satisfy affine relations modulo doubling after
specialization. Every allowed translate of these relations still contains
generators on both sides.

For a search with rational functions \(x_1,x_2,u_1,u_2\), require
\(F(x_1), F(x_2), H(u_1), H(u_2)\) to have the same geometrically nonsquare
class \(d\) over \(\mathbb Q(z)\), with \(F,H\) as in the
[twist criterion](HECKE_KUMMER_TWISTS.md#the-ordered-fibre).
Then \(C\) is the smooth model of \(y^2=d\) and the ordinates are
rational multiples of \(y\). The marks lie exactly over places of
odd valuation of \(d\). At each mark read off the finite root label
or use zero for a pole. In each pair the test is simply that both
columns are nonzero and distinct.

### The two-torsion test

For any sublist of \(r\) maps, let \(v\) be the joint pushforward
on \(J=JC\). Then \(v(J[2])\subset V^r\) is given by exactly the
scalar linear relations among its columns on \(W\).
Indeed \(J[2]\) is the space of even subsets of \(W\) modulo complements,
via differences of marks. To see this, subtract half the subset size
times a hyperelliptic fibre. Doubling gives a principal divisor,
and the full set represents zero by the divisor of the square root
in a squarefree even-degree model over \(\overline{\mathbb Q}\).
No nonempty proper even subset represents zero. A sum of at most
\(2g\) distinct marks cannot belong to \(|k\,\mathrm{fibre}|\)
for \(k\le g\), since the functions with poles bounded by \(k\)
times the fibre at infinity are polynomials of degree at most \(k\)
in the base coordinate. Counting gives all of \(J[2]\).
Thus scalar relations on the image mean constant linear combinations
on \(W\). Such a constant is Galois fixed, hence zero. Finally
\(V\) is simple with endomorphism ring \(\mathbb F_2\), so any
Galois submodule of \(V^r\) is cut out by scalar relations.

### Saturating the two pairs

For each \(B=E,A\) write \(L_B=\operatorname{Hom}_{\mathbb Q}(J,B)\),
a free abelian group of finite rank by the action on integral homology.
A homomorphism in \(L_B\) vanishes on \(J[\ell]\) exactly when
it belongs to \(\ell L_B\), by factorization through multiplication by
\(\ell\), unique and therefore rational. The homomorphisms induced by
rational odd maps form a subgroup containing \(2L_B\), since
\(P\mapsto h([P-\iota P])\) induces \(2h\).

In fact, if some orbit in \(W\) has size not divisible by four,
**every**
\(h\in L_B\) comes from an odd map. Fix a geometric mark \(w\).
The odd map \(P\mapsto h([P-w])\) has exactly four odd translates,
by \(V\). They form a Galois set with affine action having linear part
\(\mathrm{GL}(V)\). The translation subgroup in the image is either
\(V\) or zero by simplicity. In the first case the four translates
are transitive, yet the assignment sending a mark to the translate
vanishing there is equivariant. This would make every orbit size a
multiple of four. In the second case the image has order six in
\(S_4\), hence fixes a translate (its normal subgroup of order three
has a unique fixed letter). This gives descent.

The two columns for \(B\) give independent elements of \(L_B/2L_B\).
The lattice they generate has odd index in its saturation, the
intersection of their rational span with \(L_B\). Thus every element
of the saturation is still induced by a rational odd map, by the
\(2L_B\) observation. Replace each pair by a basis of its saturation.
In the orbit assertion one can start with two elements of a
basis of \(L_B\). Their columns pass the same test by divisibility.

Here are the residual facts needed for odd \(\ell\), also used in
[the torsion tests](HECKE_KUMMER_DENSITY.md#torsion-tests-without-restrictions-on-the-orders).
For clarity the traces on the two integral models are
\[
\begin{array}{c|rrrrr}
p&2&3&5&7&11\\ \hline
E&-1&3&-3&2&1\\
A&-1&-1&-3&-2&-3 .
\end{array}
\]
They follow by counting affine ordinates at each abscissa in increasing
order. The lists of counts are respectively \(21,000,22202,2002010,00220220020\) and
\(21,202,22220,2012022,20220022022\), with each sum subtracted from \(p\).
For every odd prime both residual representations are irreducible. At \(\ell=3,5\)
the Frobenius discriminant \(-7\) at 2 is nonsquare, and at
\(\ell=7,13\) use \(-11\) at 5. For 11 and primes at least 17 apply
[Mazur, Corollary 4.4](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf#page=17)
to exclude a rational isogeny, since both curves are multiplicative
at 431. Each commuting endomorphism is scalar by irreducibility and
the two distinct eigenlines of complex conjugation modulo
\(\ell\). The representations are nonisomorphic by the trace
difference 4 at 3, using 7 if \(\ell=3\).

Consequently the new \(v:J\to E^2\times A^2\) is surjective on
\(\ell\)-torsion for every odd \(\ell\). Otherwise a nonzero scalar
combination within one pair would vanish on \(J[\ell]\), contradicting
saturation. In particular \(v\) is onto, and its dual has only a finite
two-primary kernel by the perfect Weil pairings. At two we have
\(v(J[2])=V\otimes R\) for a subspace \(R\subset\mathbb F_2^4\)
projecting onto both pairs of coordinates. The same image occurs on
common quadratic twists. These conclusions persist after excluding
finitely many primes, by spreading out the kernel of the dual isogeny
onto its image and the inclusion of that image, and keeping the
identification of the finite étale two-torsion and its maps.

### Allowing affine offsets at two

Use a non-anomalous unit row in the
[simultaneous count](HECKE_KUMMER_TWISTS.md#the-simultaneous-count)
over \(\mathbb F_p\). Write \(G_B=B^\delta(\mathbb F_p)\) for its
two groups, with common doubling quotient
\[
 T=V/(\mathrm{Fr}-1)V\simeq G_B/2G_B
\]
by taking the Frobenius difference of a half. The kernel of this
map from \(G_B\) is \(2G_B\) and the sizes agree. On \(C^\delta\)
the four images modulo doubling lie in an affine coset of \(T\otimes R\)
in \(T^4\). Indeed the geometric monodromy of pulling back multiplication
by two along the four maps is \(v(J[2])\). A character annihilates this
monodromy exactly when its associated two-torsion line bundle pulls
back trivially, equivalently when it annihilates \(v(J[2])\) by duality.
Passing to the quotient by \((\mathrm{Fr}-1)V\) in each coordinate
gives the claimed subgroup. Explicitly this quotient cover is a
torsor under the constant group \(T^4\), and the fibre Frobenius translations are
the four doubling classes. Its geometric components are permuted
by translation modulo \(T\otimes R\), so the offset can be read at
any rational point of the source, which exists for large \(p\) by
Hasse–Weil.

Every such coset contains a tuple spanning \(T\) on both sides.
After independent basis changes within each pair, the equations of
\(R\) identify the first \(r\) coordinates of the two pairs, for
\(r=4-\dim R\le2\). Indeed the relation space projects injectively
to each dual pair, so bases of these images can be extended to full
bases. Complete the affine offsets arbitrarily to a two-column
difference \(D_0\in T^2\). For \(\dim T=1\) avoid at most the two
rows \(0,D_0\), and for \(\dim T=0\) there is no condition.
For \(\dim T=2\) seek both \(M,M+D_0\) invertible. Reduce \(D_0\)
by left and right basis changes to zero, \(\operatorname{diag}(1,0)\)
or the identity. Take respectively the identity, the swap matrix
or \(\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)\).

Fix one such tuple. For an odd subgroup test of index \(j\) in the
simultaneous count, the number with this tuple and passing that test is
\[
           \frac{p+1}{|T\otimes R|\,j}+O(\sqrt p).
\]
In fact the odd Lang cover has full geometric monodromy by the
odd-torsion result and the same character test. The two monodromies
combine as a product by coprimality. To count the prescribed tuple
subtract its translation from the Frobenius descent datum on the
constant-group cover. Each geometric component is now defined over
\(\mathbb F_p\), since the prescribed translation has the correct
offset. One component has degree \(|T\otimes R|\,j\) over the
source, and the fibre on it has that many rational points for
accepted inputs and zero otherwise. The cover is étale, so
Riemann–Hurwitz and Hasse–Weil give the uniform error after division.
The bounded exclusions in the count cost \(O(1)\).

This changes the sieve by only a bounded factor, since
\(|T\otimes R|\le256\). Apply the same odd-prime sieve and rational
base lifting as in the simultaneous count. Its
[order-\(p\) step](HECKE_KUMMER_TWISTS.md#an-order-equal-to-the-characteristic)
and [ramified step](HECKE_KUMMER_TWISTS.md#from-unit-twists-to-the-full-local-factor)
depend only on the surface once the non-anomalous unit rows are
available. This proves the theorem. \(\square\)

## A lower bound even with disconnected kernel

**Theorem (Exclusion through genus six).**
If \(JC\) surjects
over \(\mathbb Q\) onto \(U=E^2\times A^2\), then \(g(C)\ge7\).
This holds for any hyperelliptic quotient of genus zero. In particular
each of four independent odd maps on a common twist has degree at least
four, regardless of the degrees of the other three.

The issue in genera five and six is that a congruence at four could make the
degree determinants of the elliptic pairs large enough without forcing
large odd congruences with the complementary elliptic curve. We rule
this out by recovering an involution of the marks from the image of
its difference with the identity on the Jacobian.

### The two elliptic squares inside the Jacobian

Choose a saturated pair in each \(L_E,L_A\), now without requiring
odd maps over \(\mathbb Q\). Denote the resulting map by \(v:J\to U\)
and its dual by \(i:U\to J\) under the principal polarizations.
By the divisibility and simplicity arguments above, \(K=\ker i\)
is a finite two-group and projects injectively to each square. Indeed
the individual pairs have full image on torsion at **every** prime.
Write \(Z=i(U)\), \(B=(\ker v)^0\). The dual of the inclusion of \(Z\)
has connected kernel \(B\), so \(J/B=Z^\vee\). On \(U\) the composite
\(vi\) is block diagonal with symmetric positive definite integral
degree matrices \(D_E,D_A\), by nonisogeny. A nonzero combination on
either factor has degree the value of its quadratic form, by
push-pull. To see the curve map geometrically, compose the corresponding
homomorphism with \(P\mapsto[P-w]\) for a geometric mark \(w\).
It is odd, so its descended map on the line, of the same degree,
takes all \(2g+2\) marks to the four branch values. The minimum
of each form is therefore at least \(\lceil(2g+2)/4\rceil\).

Suppose \(g\le6\). Choose a Galois element \(\sigma\) acting by a
three-cycle on \(V\) and of 3-power order on the marks, taking a
suitable power of a lift. On \(Z[2]\) its characteristic polynomial
is \((X^2+X+1)^4\), by the isogeny from \(U\) (compare integral
Tate lattices over \(\mathbb Q_2\) and then reduce). On \(J[2]\)
we may use the permutation of the marks, removing two trivial factors.
A cycle of length nine contributes only two primitive cube roots
and no longer cycle is possible. Thus at least four triples are
necessary. This excludes \(g<5\), and for \(g=5,6\) gives exactly
four triples and zero or two fixed marks. In \(J[2]\) the sum of
the four even planes within these triples is precisely \(Z[2]\),
the part with no \(\sigma\)-invariants. Since \(J/Z=B^\vee\) by
duality, \(\sigma\) fixes \(B^\vee[2]\), hence \(B[2]\). In particular
\(Z\cap B\) has odd order and
\[
                        J[2]=Z[2]\oplus B[2].
\]

### Why level four cannot occur

Use the [Tate parameter at 61](HECKE_KUMMER_DENSITY.md#torsion-tests-without-restrictions-on-the-orders).
There is an inertia element \(\tau\) acting trivially on the
two-adic module of \(E\) and as \(1+4N\) on that of \(A\), where
\(N\bmod2\) is a nonzero rank-one nilpotent. Indeed \(v_{61}(j_A)=-4\)
and over the maximal unramified field the unit part of the Tate
parameter has all its two-power roots.
Here we use [Tate uniformization as in Kedlaya, Theorems 1–2](https://kskedlaya.org/18.727/tate-curve.pdf#page=5)
and an inertia generator on the compatible two-power roots of a
uniformizer. Since \(K\) projects
injectively to the first square, \(\tau\) and its conjugates fix
\(K\) pointwise. Two conjugates of \(N\) have distinct kernel lines
modulo two, hence invertible difference. It follows that \(4K=0\).

Use the [matching at four](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499)
to identify the two torsion modules at that level. In bases on the
multiplicities the graph \(K\) is a sum of two diagonal graphs at
levels \(d_1,d_2\in\{1,2,4\}\). Indeed the algebra of Galois matrices
on the common module is all of \(M_2(\mathbb Z/4)\). Modulo two,
subtracting identity from the elementary transvections and multiplying
gives all matrix units, then lift by Nakayama. Hence each stable
subgroup of a sum of copies is a sum of two identical coordinate
subgroups by the matrix units. Apply Smith reduction on the
multiplicity space of the first square. The images under the graph
isomorphism of its cyclic coordinate generators of orders \(d_j>1\)
are \((4/d_j)\) times vectors independent modulo two, by injectivity
on their elements of order two. Thus one may also choose a basis of
the second multiplicity space as claimed.

Lift these bases to \(\mathbb Z_2\). The Tate lattice of \(Z=U/K\)
is obtained from that of \(U\) by adjoining the corresponding lifts
of \(K\) in the rational Tate space modulo the lattice. In block
\(j\) use the basis \(e,(e+a)/d_j\) with \(e,a\) the matched pairs
of Tate basis vectors on \(E,A\). On \(Z[2]\) the action of \(\tau-1\)
is zero except in the blocks \(d_j=4\), where it sends the second
plane to the first by \(\bar N=N\bmod2\), killing the first plane.
On the two diagonal planes \(\sigma\) acts by the same three-cycle
(the off-diagonal block need not vanish).

Suppose there are \(r>0\) blocks of level four. On \(J[2]\) consider
the two commutators
\[
              \sigma^j\tau\sigma^{-j}\tau^{-1},\qquad j=1,2.
\]
Both act trivially on \(B[2]\). On each level-four block they
differ from identity by the upper-right block
\(\bar\sigma^j\bar N\bar\sigma^{-j}-\bar N\).
These two matrices are distinct and invertible since the three-cycle
permutes the three kernel lines. Thus these are distinct involutions
with **the same image after subtracting identity**, of dimension
\(2r\le4\).

This is impossible on twelve or fourteen marks. The permutation
action on \(J[2]\) is faithful since two-element subsets are
distinguished. For an involution with a fixed mark the image of
its difference from identity has a basis of its transposed pairs,
using the fixed mark to adjust parity. The pairs are recovered as
the two-element subsets in this image, since at rank at most four
at least four marks are fixed. For a fixed-point-free involution the
image consists of even numbers of pairs modulo complements, of
dimension \(m-2\) for even \(m=|W|/2\) and \(m-1\) for odd \(m\),
since the full set belongs to that subspace before quotienting only for
even \(m\). Only twelve marks are possible at rank at
most four. There are no two-element subsets in this image, and its
four-element subsets are exactly the unions of two pairs. They
recover the pairs by intersection. This proves \(2K=0\).

Consequently Galois acts on \(Z[2]\) through the common \(S_3\).
An element trivial on \(V\) acts trivially in the displayed basis
since the matrices on the elliptic curves agree modulo four and
\(d_j\le2\). It fixes each of the twelve marks in the triples
since it fixes the classes of all pairs within each triple. These
twelve marks themselves are Galois stable, being precisely the
union of the pairs representing elements of \(Z[2]\). Thus
Galois acts on these marks through \(S_3\), and may also exchange
the two remaining marks in genus six.

### The complementary elliptic curve

Write \(d_E,d_A\) for the determinants of \(D_E,D_A\) and \(e_E,e_A\)
for their odd parts. Each determinant has two-part at most four.
Indeed \(U\to Z\) and its dual both have degree \(|K|\), whereas
\(Z\to Z^\vee\) has odd degree since its kernel is \(Z\cap B\).
Thus the two-primary kernel of \(vi\) has size \(|K|^2\). Each
diagonal block already kills the corresponding projection of \(K\),
so its own two-primary kernel has size \(|K|\le16\), the square
of the two-part of its determinant. The odd kernel of \(vi\) embeds
via \(i\) into \(B\), since \(v\) has component group of two-power
order.

Now take \(g=5\). Both determinants are at least seven. Complete
a shortest vector of value \(a\ge3\) to a basis and reduce the
mixed entry to absolute value at most \(a/2\), giving determinant
at least \(3a^2/4\). Thus \(e_E,e_A>1\). Since \(B\) is elliptic,
Smith reduction at odd primes gives
\[
        (e_E,e_A)=1,\qquad B[e_E]\simeq E[e_E],\qquad
                            B[e_A]\simeq A[e_A]
\]
as Galois modules. Two nontrivial Smith entries at one prime would
require four dimensions in its torsion.

At \(p=3,5,11\) both traces are odd, so Frobenius acts by a
three-cycle on \(V\). On all twelve marks the action factors through
this residual group, so \(B[2]\) is rational over each local field.
For any \(n>1\) dividing \(e_E\) or \(e_A\) and prime to \(p\),
\(B[n]\) is unramified. Its Frobenius trace modulo \(n\) is either
\(\pm(p+1)\) or an integer \(a\) with
\(|a|\le2\sqrt p,\ a\equiv p+1\bmod4\).

To justify this even at bad reduction, write \(B:y^2=\prod(x-b_i)\)
over \(\mathbb Q_p\) and put \(m=\min_{i\ne j}v_p(b_i-b_j)\).
The substitution \(x=b_1+p^m X\) gives, up to twist by \(p^m\),
a monic integral cubic with at least two distinct reduced roots.
It has good or nodal reduction. The smooth reduction subgroup over
the maximal unramified field contains a free rank-one line of
\(n\)-torsion in either case, by smooth lifting and invertibility
of multiplication by \(n\) on the formal kernel. A ramified twist
would act nontrivially by negation on this line. In the good case
apply Hasse and full rational two-torsion on reduction. In the nodal
case Frobenius acts on the torus torsion by \(\pm p\) according
to splitting of the tangents, and the determinant is \(p\) by the
Weil pairing.

At 3 the prime-to-three part of \(e_E\) divides one of \(3,1,7\)
by the trace 3 of \(E\). At 5 the trace \(-3\) excludes a factor
7 by comparison with \(\pm2,\pm6\). Thus \(3\mid e_E\), and \(e_A\)
is prime to three. At 3 the trace \(-1\) for \(A\) forces \(e_A=5\).
At 11 the trace for \(B\) would be \(1\bmod3\) and \(-3\bmod5\),
impossible among \(0,\pm4,\pm12\). This excludes genus five.

## The complementary surface in genus six

Suppose \(g=6\). The two marks outside the four triples form a
Galois-stable pair. Their difference is a rational class in \(J[2]\),
killed by all our homomorphisms since \(V\) has no rational invariants.
Thus using either as base point gives rational odd maps for every
element of both lattices, with both extra marks mapping to the origin.

Both binary degree forms have minimum at least four, hence determinant
at least twelve. As \(|K|=1,4,16\), the common two-part of their
determinants is \(1,2,4\), respectively. In the first two cases both
odd parts are at least eleven. For two-part two, determinants 14 and
18 are impossible because minimum four makes the determinant a
negative square modulo four, and larger minimum gives determinant at
least \(75/4\). In the third case \(K\) projects onto the full
two-torsion of both squares, so each matrix is twice an integral form
of odd determinant and minimum at least two.

### Why determinant twelve is impossible

Neither original determinant can be twelve. Otherwise the halved form
has determinant three, necessarily
\(\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\)
by binary reduction. The two basis maps, with a sign change on one,
and the negative of their sum are three distinct degree-four maps
\(a,b,c\) to the same elliptic curve with \(a+b+c=0\).

For any degree-four or degree-six odd map, the number of marks sent to
each finite branch label is the same even integer. Indeed the three
labels are conjugate, and in a fibre over a two-torsion point the
nonfixed points come in pairs while a fixed point has odd local degree
by oddness. Since the origin fibre contains at most six marks and
at least two, that integer is four. Thus \(a,b,c\) take each of the
other twelve marks to the three distinct nonzero labels, by their
zero sum.

Their unordered divisor gives a morphism to \(|3O|\), the plane of
lines in the Weierstrass model, pulling back a hyperplane to degree
twelve. Indeed the hyperplane of lines through a general elliptic point
pulls back to the sum of its three preimage divisors. At the twelve
marks the image is the line of ordinate zero. The image is therefore
contained in a pencil. Otherwise two independent linear equations
vanishing at this line would give independent sections vanishing on
the same full degree-twelve divisor. At either extra mark the line
cuts \(3O\), so the pencil contains the line at infinity. Thus the
three points always have equal ordinate, using completed-square
coordinates.

The three abscissae are rational functions over \(\mathbb Q\) on the
genus-zero quotient. They have identical pole divisors by equality of
the ordinates and the monic cubic equation. This degree-four divisor
is the sum of the two extra branch places plus twice a single rational
point. Indeed the two branch places have odd pole order and every
other pole order is even. At the rational point, the ratios of
abscissae therefore specialize to rational cube roots of unity, hence
to one. Yet the three distinct generic abscissae sum to a constant by
the cubic equation. Dividing by the first at the pole gives
\(3=0\), a contradiction.

### Frobenius bounds on the odd parts

The odd parts \(e_E,e_A\) are now at least five. The odd kernels
\(K_E,K_A\) of the two blocks of \(vi\) have orders
\(e_E^2,e_A^2\), and their product embeds in \(B\).

Use \(p=3,5,11,19,23,29\), with respective trace pairs
\((3,-1),(-3,-3),(1,-3),(7,3),(1,-7),(-7,1)\).
Fix a lift \(\sigma\) of arithmetic Frobenius at \(p\).
It acts on \(V\) as a three-cycle. On the marks it acts by four
three-cycles, and possibly a swap on the two remaining marks. Thus on
\(B[2]\) the difference \(\sigma-1\) has rank at most one and is
nilpotent. Indeed \(J[2]/Z[2]\) is the space left after removing
the four even planes of the triples. On the remaining permutation
space only the swap can act, and taking even subsets modulo complements
and dualizing preserve these bounds.

For \(\ell\ne p\), let \(P\) be the characteristic polynomial of
\(\sigma\) on \(T_\ell B\). We explain its possible shapes without
assuming good reduction of \(B\). Apply
[Dokchitser–Dokchitser–Morgan, Theorem 1.5, (1.2) and Corollary 4.8](https://arxiv.org/pdf/1809.10208v2#page=2)
to \(C/\mathbb Q_p\) after choosing a finite Galois extension of
semistable reduction. On the graded pieces for \(T_\ell J\) one gets

* the integral finite-order action on the first homology of the dual
  graph, together with its dual times \(p\), and
* the action on the Tate module of the Picard variety of the
  normalized special fibre. This has an integral characteristic
  polynomial independent of \(\ell\) and all eigenvalues have
  absolute value \(\sqrt p\).

Indeed, for the latter take \(m\) the order of \(\sigma\) on the
chosen extension, a multiple of the residue degree. Base changing
the Picard variety to \(\mathbb F_{p^m}\), the semilinear action of
\(\sigma\) supplies cyclic descent to \(\mathbb F_p\), since its
\(m\)-th power is the natural action over that extension. Descent
is effective for this projective variety, and on geometric points
\(\sigma\) acts as arithmetic Frobenius for the descended abelian
variety. Apply the Weil theorem over the finite field.

Pass from \(J\) to \(B\) by dividing out the two copies of each good
elliptic polynomial. These remove only middle-piece eigenvalues.
Thus \(P\) is integral and independent of \(\ell\). The graph has
first Betti number at most two. The action on \(B[2]\) gives
\[
             P(X)\equiv(X+1)^4\bmod 2,\qquad 8\mid P(1),
\]
the latter by the rank bound applied to the determinant at 2.
In rank two the only nonreal possibilities on graph homology are
conjugate primitive roots of orders three, four or six by integrality.
Orders three and six contradict the reduction modulo two. Order four
would give \(P(1)=2(1+p^2)\), contradicting divisibility by eight.

It follows that
\[
   P(X)=\prod_{i=1}^2(X^2-t_iX+p),\qquad
   Q(T)=(T-t_1)(T-t_2)=T^2-sT+u .
\]
Here each \(t_i\) is either \(\pm(p+1)\) from graph homology or real
in \([-2\sqrt p,2\sqrt p]\) by reciprocal pairing of the middle
roots. This pairing also follows from the symplectic similitude on
the rational Tate module, with even multiplicities at self-paired
roots. The coefficients \(s,u\) are even integers and
\(Q(p+1)=P(1)\) is divisible by eight.

Write \(n_{p'}\) for the prime-to-\(p\) part of \(n\). Then
\[
 (e_E)_{p'}\mid Q(a_p(E)),\qquad (e_A)_{p'}\mid Q(a_p(A)),
 \qquad (e_Ee_A)_{5'}\mid Q(-3)\quad\text{at }p=5.
\]
Indeed on \(T_\ell B\) the operator \(\sigma+p\sigma^{-1}-a\)
has determinant \(Q(a)^2\), nonzero since \(a\) is odd. On
\(B[\ell^\infty]\) it therefore has kernel of size
\(\ell^{2v_\ell(Q(a))}\) by Smith normal form. For \(a=a_p(E)\)
this kernel contains the \(\ell\)-part of \(K_E\) by Cayley–Hamilton
on the good elliptic curve, and likewise on the other side. Equal
traces allow the whole product at once.

At five we get \((e_Ee_A)_{5'}\le81\) since
\(|-3-t_i|\le9\). The other tests leave just
\[
           (5,5),(5,9),(5,15),(7,5),(7,9),(9,7).
\]
Here are full bounds to reproduce the enumeration. For each prime
put \(x=p+1\). With a graph root take one of \(\pm x\) and for the
other root either sign of \(x\) or any even integer in the Weil
interval. Otherwise take even \(s\) with \(s^2\le16p\) and
\(u\equiv xs-x^2\bmod 8\) in
\[
           2\sqrt p\,|s|-4p\le u\le s^2/4.
\]
These are exactly the discriminant and endpoint inequalities for
both real roots in the interval. At three take divisors prime to
three of \(|Q(3)|\) and \(|Q(-1)|\) for the **same** polynomial,
multiplying each by one of \(1,3,9,27,81\). Retain both lower
bounds and the product bound at five. This gives 43 distinct pairs.
Requiring a common polynomial for the two divisibilities at
\(11,19,23,29\) successively leaves \(13,8,7,6\) pairs.

### The two pairings at two

Since at least one odd part is below eleven, \(|K|=16\).
Write \(D_E=2M_E,D_A=2M_A\). A basis change in either pair
permutes the three nonzero parity classes. The graph \(K\)
matches them by a linear isomorphism using the common \(V\).
Matched combinations have identical columns on the marks. Indeed
their pullbacks agree on \(V\), so the pushforwards agree on
\(J[2]\) by duality and the matching preserves the Weil pairing
at two. Both columns vanish at the extra marks.

For integral vectors with matched nonzero reductions \(r,t\), write \(x=M_E[r],y=M_A[t]\).
Then \(x+y\) is even. Moreover if the twelve marks form two
\(S_3\)-orbits of size six, then
\[
                              x+y\equiv0\bmod4.                 \tag{1}
\]
To see this use the Tate lattice of \(Z\) above. Take matched
symplectic Tate bases \(e_1,e_2\) and \(a_1,a_2\) modulo four,
possible by the [direct four-isomorphism](HECKE_KUMMER_GLUING.md#the-sign-for-431-and-228442499).
Here the bases use a common generator of \(\mathbb Z_2(1)\).
The elements
\[
                 (r\otimes e_j+t\otimes a_j)/2,\qquad j=1,2,
\]
belong to \(T_2 Z\) and pair under the polarization from \(J\)
to \((x+y)/2\), an integer in \(\mathbb Z_2\). Modulo two their
span is a copy of \(V\), since the actions on the matched bases
agree modulo four and \(r,t\) are nonzero modulo two.

In the two-orbit case every such copy is isotropic. Indeed the
Weil pairing in the even-subset description is parity of intersection
(in additive notation).
Two disjoint pairs of marks pair trivially by the Weil formula applied
to the ratios of their linear factors on the base, evaluated on
the opposite differences. Thus two pairs sharing a mark must pair
nontrivially by bilinearity and nondegeneracy. This gives the formula.
The four even planes split into two blocks, one per size-six orbit.
In each block an equivariant map from \(V\) contributes even subsets
on that orbit. The membership functional at one mark is either zero
or a nonzero linear functional on \(V\), and every nonzero functional
occurs twice by transitivity of the regular action. Thus intersection
sizes on the image are even. This proves (1).

The small binary forms can now be checked directly. For a reduced
basis with diagonal \(a,c\) and mixed entry \(b\) take
\(2\le a\le c,\ 0\le 2b\le a,\ 3a^2\le4\det M\).
The entries in the table are the values of the form on the two
basis vectors and their difference, representing its three nonzero
parity classes. Values modulo four depend only on the class.
\[
\begin{array}{c|l}
 \det M & (a,c,a+c-2b)\\ \hline
 5 &(2,3,3)\\
 7 &(2,4,4)\\
 9 &(2,5,5),(3,3,6)\\
 15 &(2,8,8),(3,5,8),(4,4,6)
\end{array}
\]
The three pairs involving seven are impossible by parity. In the
other three, the \(E\)-directions have maps of degrees \(4,6,6\).
All three columns are nonzero on each of the twelve marks as shown
above. Since the third is the sum of the first two, those two
labels are distinct at every such mark. Their stabilizer in \(S_3\)
is trivial. Thus these marks form two regular orbits.

Now (1) requires the three \(A\)-values modulo four to be
\(2,1,1\) in matched order. Only \((2,5,5)\) can work, and it
matches two degree-four maps. Their abscissae \(x_E,u_A\) satisfy
\(u_A=M(x_E)\) at the twelve marks, with
\(M(x)=h/(x-c)-r\) the fractional linear
[root matching](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
Agreement at more than eight points forces identity, whereas both
abscissae are infinite at the two remaining marks and \(M(\infty)\)
is finite. This contradiction excludes genus six. \(\square\)

## On the first possible genus

**Proposition (Quartics).**
If four odd maps induce a surjection to
\(U\), three of degree four would force the fourth to have degree
at least six. If the kernel is
geometrically connected, in **each** pair at least one map has degree
at least five.

Only \(g=7\) needs consideration, by the mark bound and the theorem.
Suppose one pair \(f,h\) has degrees four. Each of the four branch
fibres of each map consists of four distinct marks. In the table
counting \((f(w),h(w))\) for the sixteen marks, Galois symmetry
gives first row \((a,b,b,b)\), first column its transpose, and a
three-by-three block with diagonal \(d\) and off-diagonal \(e\).
Thus \(a+3b=4,\ b+d+2e=4\).

Write \(m\) for the mixed entry of this degree form. Then
\(m\equiv d-e\bmod2\). Indeed \(h_*f^*=[m]\), and on the
difference of two distinct nonzero labels we subtract the corresponding
rows as sums of labels. Also \(a+3d\) marks are zeros of both
\(f+h\) and \(f-h\), so
\[
                     a+3d\le 8-2|m|.
\]
This leaves only \((a,b,d,e)=(4,0,0,2),(1,1,1,1)\), both with
\(d-e\) even. Hence the entire block vanishes modulo two.

For the lift \(\sigma\) of 3-power order used above, at least four
triples are again necessary and at most five fit on sixteen marks.
The non-invariant part of \(J[2]\) thus has dimension at most ten and
contains the images of two-torsion under all four pullbacks.
It is nondegenerate, since averaging over the cyclic group is a
self-adjoint projection onto the invariants. If the kernel is
connected, \(i\) is injective, so \(i(U[2])\) has dimension eight.
The restriction of the Weil pairing to it has radical of dimension
at least four by the vanishing block and nonisogeny. In the space
of dimension at most ten the radical can have dimension at most
two, a contradiction.

Without connectedness, three quartics would give three pullbacks
spanning a totally isotropic space, hence of dimension at most five.
By the column test and duality this dimension is twice the column
rank. Within the first pair the columns are distinct and nonzero by
the table. The opposite quartic cannot equal either column by the
same twelve-point root matching as in genus six. It must therefore
give their sum. Another opposite quartic would have to give the
same sum, contradicting distinctness on its side.

Suppose the fourth map has degree five. Each finite label occurs
five times, since its count is odd and the origin fibre can contain
at most five marks. The unique zero mark is rational, hence a zero
of every column. Compare either quartic in the first pair with this
quintic. The finite block again has diagonal \(d'\) and off-diagonal
\(e'\), with \(d'+2e'=4\). Pushing the difference of two labels
pulled back through the quartic gives \(d'-e'\) even by nonisogeny.
Moreover \(3d'\le 9\) by root matching and the common zero mark.
Thus \(d'=0\).

In the all-ones table a mark labelled \((v,0)\), for \(v\ne0\),
is unique. The stabilizer of \(v\) must fix its quintic label,
which is nonzero and therefore \(v\), a contradiction. In the
other table, at twelve marks the first two labels are distinct
nonzero vectors. The quintic must take the remaining nonzero
label there since \(d'=0\). This agrees with the opposite quartic
on twelve marks, impossible for distinct abscissae of degrees
five and four. \(\square\)

## Checks and remaining question

The [exact tables](hecke-slice-profiles/replay/check_kummer_direct_431.py)
can be replayed from the repository root with

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_kummer_direct_431.py
```

They check the ordinate counts, polynomial sieve and small binary
forms. The proofs of the geometric and local statements are written
arguments. No independent review is claimed.

The construction problem starts at sixteen marks. A search may admit
binary overlap between the pairs, even full overlap. For instance,
when the columns match, the two descended functions must agree
under the fractional linear root matching on all marks with nonzero
label. If their degrees sum to less than the number of such marks,
the functions agree under that matching identically. A common mark
of label zero then rules this out. These tests give no example in
the remaining degrees. The [individual local result](HECKE_KUMMER_ORDERS.md)
uses the two presentations of the surface instead. The adelic
Brauer–Manin assertion remains open.
