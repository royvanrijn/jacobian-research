# Projective equations from the finite CM period list

**Theorem (Geometric covering algorithm).**

For input \(D\ge1\) and K3 surfaces, or one of \(K3^{[n]},\mathrm{Kum}_n\)
with \(n\ge2\), OG6 and OG10, there is a terminating algorithm returning
a finite list of projective varieties over number fields. It contains,
up to geometric isomorphism, every projective CM member of the type
admitting a model of field degree at most \(D\). It returns polynomially
many entries at fixed type, with no complexity bound on the search
for one entry. In particular it gives a recursive bound in the input
on the degree of a field of equations, the ambient dimension, the
number and degrees of equations and their absolute logarithmic
coefficient heights for **some geometric representative** of each class.

We use the [integral period list, (5)–(8)](CM_K3_FINITENESS.md#integral-periods-from-the-discriminant).
The key is to certify an exact period by a single rational operator.
No test of equality between numerical periods and algebraic numbers
is needed. [Hassett–Kresch–Tschinkel, §5, Assumption 18](https://arxiv.org/pdf/1203.2214#page=8)
use an effective construction of the quasi-polarized moduli space for
their forward Kuga–Satake construction in general degree. Here we do
not compute that map, invert a presentation of a Shimura variety or
assume an algorithm deciding the Hodge conjecture.

## The finite test

Each retained datum consists of the full integral lattice \(L\), the
primitive ample candidate \(h\), a primitive \(T\) with rational orthogonal
complement \(N_{\mathbb Q}\), and a period line \(\ell\) in \(T_{\mathbb C}\).
Here \(N=L\cap N_{\mathbb Q}\). The diagonal field \(E\) of the idempotents
in (8) acts on \(T_{\mathbb Q}\) with rank one. Find a nonzero primitive
element of \(E/\mathbb Q\) by enumerating rational linear combinations
of a basis until the minimal polynomial has degree \(r=\mathrm{rk}\,T\).
Write \(f\) for its action extended by zero on \(N_{\mathbb Q}\).
It is a rational Hodge endomorphism of the prescribed structure.

Seek a smooth projective member \(Y\) with an integral isometry
\(\eta:H^2(Y,\mathbb Z)\to L\), subject to the following tests.

1. Supply divisor classes spanning \(\eta^{-1}N_{\mathbb Q}\).
   Supply an embedding whose hyperplane class maps to a positive
   integral multiple of \(h\).
2. Certify \(\eta^{-1}f\eta\) as a Hodge endomorphism by a correspondence
   as specified below. Require equality of rational **Betti matrices**.
3. In higher dimension require the indicated marking by parallel transport
   from a fixed reference, as explained below.

Indeed \(H^{2,0}(Y)\) must be in \(\eta^{-1}T_{\mathbb C}\) by the
divisors and orthogonality. There \(f\) has distinct eigenvalues, and
the only eigenlines positive for \((z,\bar z)\) are \(\ell,\bar\ell\).
Thus the tests certify the period up to complex conjugation. The
hyperplane condition makes \(\eta^{-1}h\) ample by Lefschetz \((1,1)\)
and the criterion using a positive tensor power. In the search one can
include the actual line bundle and the isomorphism of a power with
the embedding bundle, using algebraic transition functions.
For any realization these data exist, including the spanning divisors
by Lefschetz. A divisor class can be presented as a difference of
effective classes by twisting by a large ample power.

### K3 surfaces

Check that \(Y\) is a smooth connected projective surface with trivial
canonical bundle and \(H^1(\mathcal O_Y)=0\). Use rational algebraic
cycles of codimension two on \(Y\times Y\) as correspondences. For
existence apply [Buskin, Theorem 1.1 and the CM corollary after it](https://arxiv.org/pdf/1510.02852#page=2)
on projective K3 surfaces. In detail the norm-one torus of \(E/E^+\)
contains a rational generator of \(E\) given by
\((1+x)/(1-x)\) with \(x\) anti-invariant and all its embedding
values distinct. Each coincident pair cuts out a proper rational
linear subspace, as seen after splitting the field, where the coordinates
are independent up to opposite signs on conjugate pairs. These proper
subspaces cannot cover the rational vector space. The resulting generator
and all its powers are isometries on \(T\) since the adjoint is CM
conjugation. Extend by the identity on \(N_{\mathbb Q}\) and apply
Buskin. Linear combinations and subtraction of the required multiple
of the algebraic projector to \(N_{\mathbb Q}\) give \(f\). The latter
projector is made from products of divisors using the inverse intersection
matrix. This argument also works at rank two.

Every retained K3 datum has a complex realization. Use surjectivity of
periods and the positive integral class for projectivity. Since \(h\)
is perpendicular to no integral \((-2)\)-class in \(N\), changing the
marking by a sign and root reflections makes it ample without changing
the period line. These facts and uniqueness of the polarized pair follow
from [Huybrechts, Chapter 6, Corollary 3.5 and Remark 3.7, Chapter 7, Theorems 4.1 and 5.3](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=114).
The reflection argument applies to the actual primitive vector in
the given lattice. Run the finite-certificate search below and output
the first successful pair and its complex conjugate. On the conjugate
surface the topological identification changes the sign of a divisor
Chern class, so negate the marking there to retain \(h\).
This gives both possible periods. Integral Torelli proves coverage.

## How to enumerate certificates over number fields

**Lemma (Algebraic witnesses).**

The tests above, including the motivated expressions and finite
transport chains described below, admit an exhaustive search over
real and imaginary algebraic coordinates. If a complex witness exists,
the search terminates.

*Proof.* We give details because a bare enumeration of CM varieties
with a cardinality upper bound would have no stopping rule.

* Enumerate finite polynomial presentations, affine charts, graphs
  of maps and rational coefficients. Work with projective varieties,
  cycles, divisors, line bundles and smooth projective families over
  algebraic bases. Algebraic conditions here are effective by polynomial
  ideal arithmetic, elimination and finite-dimensional linear algebra.
  For example use homogeneous ideals and the Jacobian criterion on
  charts, and compute coherent cohomology by graded free resolutions
  on projective space. Isomorphisms can be supplied with inverses,
  ample bundles with a very ample power, and regular differential forms
  with chart data. Irreducibility, dimensions and Hilbert polynomials
  can be checked by decomposition and Gröbner bases. These tests are
  constructible in any fixed finite presentation, allowing stratification
  by the polynomial divisions and ranks used. Equivalently include finite
  bases and elimination computations with the witness. For families one
  can specify smooth bases and relative Jacobian charts. In the transport
  search below one may use the smooth locus of a Hilbert scheme.
* Compute integral singular cohomology by finite semialgebraic
  triangulations, as in [Poonen–Testa–van Luijk, proof of Proposition 7.8](sources/poonen-testa-van-luijk-1210.3720v4.pdf#page=9).
  In particular one may **enumerate** finite simplicial complexes and
  semialgebraic homeomorphisms of their realizations with the compact
  sets in question, compatible with finitely many closed subsets.
  Existence is the semialgebraic triangulation theorem. The graph,
  homeomorphism and compatibility conditions on each proposed finite
  description are first order over real closed fields. For induced
  maps one can include simplicial approximations after subdivision,
  checking the open-star criterion. This needs no simultaneous
  triangulation of an arbitrary map. Use ordinary simplicial cup
  products, fundamental classes and integral basis changes. The class
  of an irreducible complex subvariety is its top fundamental cycle,
  with the complex orientation on the smooth part. One can choose
  the sign by positive hyperplane degree, taking the ambient projective
  generator positive on a complex line. To fix this last orientation
  one can use the usual oriented affine coordinate on the line at a
  regular point inside a top simplex. Alternatively certify the sign
  there by the Jacobian of the semialgebraic parametrization on a
  smooth open piece. The singular part of a reduced irreducible
  variety has real codimension at least two. Pushforward in cohomology
  between smooth projective varieties uses homology pushforward and
  Poincaré duality. Thus the rational action
  \(x\mapsto p_{2*}(p_1^*x\smile\gamma)\) is computable. On higher
  dimensional members compute the primitive Beauville–Bogomolov form
  by factoring the top cup polynomial, a positive constant times
  its \(n\)-th power in dimension \(2n\). Normalize the bilinear
  matrix to primitive integral content and positivity at the hyperplane
  class, as in the four lattices with hyperbolic planes.
* For a given finite witness all topological data just described can
  be fixed as finite combinatorial data. Graphs of semialgebraic paths
  and their compact pullbacks are allowed. The remaining conditions
  on coefficients, including the triangulation and open-star tests,
  are first order over the real algebraic numbers, writing complex
  arithmetic in pairs. Integer matrices and simplicial calculations
  are fixed outside these formulas. For algebraic tests with variable
  coefficients one may fix the successful finite branches of the
  algebraic computations, or use the corresponding constructible
  strata. Thus a real solution for that finite description gives
  a real algebraic solution by real closed field transfer. This applies
  to the **whole** certificate at once. In particular no transcendental
  period equality is imposed in the transfer. Enumerate descriptions
  and algebraic witnesses by increasing total encoding length and
  check by real quantifier elimination and exact arithmetic.
  All algebraic coordinates in a successful finite witness generate
  a number field. \(\square\)

The K3 algorithm ends here. The next steps justify the two additional
ingredients needed for the higher-dimensional search.

## Higher-dimensional correspondences and markings

For the four higher-dimensional types, use
[Floccari–Fu–Zhang, Corollary 1.17(ii)](https://arxiv.org/pdf/1911.06572v4#page=7).
All rational Hodge classes on powers of a projective member are motivated.
In particular the Künneth class of the endomorphism \(f\), using
\(H^2(Y)^\vee\) via Poincaré duality, is motivated on \(V=Y\times Y\).
Use [Soldatenkov, §2.1, (2.1)](https://arxiv.org/pdf/1904.11320v3#page=5)
for an enumerable description. Take finite rational sums of
\[
                  p_{V*}(\alpha\smile *_a\beta)
\]
on \(V\times Z'\) with \(Z'\) smooth projective, \(\alpha,\beta\)
algebraic cycle classes and \(a\) the sum of pulled-back ample classes.
The Lefschetz involution sends \(a^i x\) for primitive \(x\) of degree
\(j\) to \(a^{m-j-i}x\), \(m=\dim(V\times Z')\). It is computed by
rational kernels and direct sums in the cup ring. Each term of the
required degree is Hodge by the primitive decomposition. Use codimension
\(\dim Y\) on \(V\). This supplies both existence and soundness without
assuming algebraicity of all Hodge classes on a hyperkähler square.

Fix a projective reference in the type and identify its lattice with
the standard \(\Lambda\) by searching for an integral isometry. A way to
produce the reference is given below. Write \(\mathcal M\) for its
component of marked manifolds. Markings in \(\mathcal M\) are the ones
obtained by transport from this reference. We use
[Markman, Theorems 1.3, 2.2, 5.16, §4 and Corollaries 7.3–7.4](https://arxiv.org/pdf/1101.4606v3)
and the [four-type lattice, monodromy and wall inputs](HYPERKAHLER_SHAFAREVICH.md#geometric-inputs).

For each abstract datum choose isometries \(L\to\Lambda\) covering all
actions on the discriminant form, determinant signs and orientations of
positive three-spaces. Indeed the map onto discriminant isometries
is surjective by [Huybrechts, Chapter 14, Theorem 2.4](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=291)
after one identification. Reflections in vectors of squares \(2,-2\)
in \(U\) act trivially on the discriminant and together realize both
independent signs. Thus enumeration of matrices stops for all required
choices. The common kernel of the three actions is in the monodromy
group in all four cases. Hence this finite set suffices up to left
monodromy. For each choice transport the datum to \(\Lambda\).

For just one of \(\ell,\bar\ell\), the oriented period plane followed by
\(h\) gives the orientation of \(\mathcal M\). This is the only one
possible with \(h\) ample in that component. It is realized there.
Indeed surjectivity gives the period, and positivity of an integral
\((1,1)\)-class implies projectivity. The marked Kähler cones over a
period fill the positive cone away from the wall arrangement. To see the
specific use here, [Markman, Lemma 5.11(1) and Theorem 5.16](https://arxiv.org/pdf/1101.4606v3#page=16)
give a marked realization with a very general nearby positive class
Kähler. No possible wall separates it from \(h\) in a sufficiently
small ball. In the full real \((1,1)\)-space the short integral
hyperplanes are locally finite by the same positive majorant argument
as in the period list. The chamber description is
[Amerik–Verbitsky, Theorem 1.19](https://arxiv.org/pdf/1401.0479)
with the four wall bounds. Thus \(h\) is ample there.
This argument uses the exclusion of **all** short perpendicular
normals, avoiding any need to recognize which of them are walls.

The certificate search need not compute the orientation chosen by
the reference. Require transport of the marking, the positive ample
multiple and the unordered pair of period lines as above. Two successes
in \(\mathcal M\) necessarily have the same line and differ by a
parallel transport Hodge isometry carrying the ample class to the
ample class. They are isomorphic by Markman's Theorem 1.3(2). Every
target admits a marking in \(\mathcal M\) by deformation equivalence.
Changing it by monodromy puts its datum among the choices just made.
It remains to show that **transport can be witnessed using algebraic
families**, since an arbitrary analytic deformation is not a finite
algebraic certificate.

## Transport by projective families

**Lemma (Chains with the specified marking).**

Any two projective marked members in \(\mathcal M\) are connected with
their prescribed markings by a finite chain of paths in smooth projective
families over smooth algebraic bases, with isomorphisms of the end
fibres at the joins. The paths may be taken semialgebraic.

*Proof.* First suppose that one lattice vector gives ample classes
at both ends. The marked ample locus for this vector is path connected
by Markman, Corollary 7.3. As in the proof of Corollary 7.4, cover
a path by finitely many local polarized families. Locally embed by a
sufficiently high complete power of the polarization and a frame of
its sections. The path pieces now map to the smooth family on the
Hilbert scheme. Smoothness of the base near these points follows
from [Gritsenko–Hulek–Sankaran, Lemma 1.3](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/051314B2C20743D9718756519529E2FA/S0010437X0900445Xa.pdf/moduli_spaces_of_irreducible_symplectic_manifolds.pdf#page=6).
Here one can take a common sufficiently high power along the compact
path. Work in the open locus of smooth fibres with a nondegenerate
two-form spanning the holomorphic two-forms. Homotope the paths with
fixed endpoints to semialgebraic ones, by subdividing inside coordinate
balls. Transport is unchanged. The gluing isomorphisms of projective
fibres are algebraic.

We show that changes of ample vector can always be made at intermediate
projective members. Join two positive integral vectors \(x,y\) by an
edge if
\[
 (x,y)>\sqrt{x^2 y^2}
 \quad\text{and}\quad
 \Lambda\cap\langle x,y\rangle_{\mathbb Q}
       \text{ represents none of } -1,\ldots,-B .
\]
An edge gives simultaneous ampleness. The span has signature \((1,1)\),
and its perpendicular has signature \((2,b-4)\). Choose a general period
in that perpendicular so that the saturated span is the entire Picard
lattice (avoid countably many proper hyperplanes). Choose the orientation
giving the positive component containing both vectors. By surjectivity
in \(\mathcal M\) and absence of walls, both are ample on the resulting
member.

This graph is connected. The real positive cone of a space of signature
\((3,b-3)\) is path connected. Locally about each positive real direction
one obtains an open cone of common neighbors for the **strict inequality**
by adding to the given vector a small nonzero perpendicular negative vector.
By continuity this works for all nearby directions. Subdivide a path
using these neighborhoods and take rational intermediate directions
in overlaps, clearing denominators. Thus it suffices to find one
integral neighbor \(v\) in a given open cone for two such integral
directions \(x_1,x_2\), imposing the finite exclusions on both edges.

For each \(i=1,2\) and \(1\le j\le B\) choose a different odd prime
\(p\nmid j\det(\Lambda)x_i^2\) with \(-j/x_i^2\) a nonsquare modulo
\(p\). Such primes exist outside every finite set. For example take
a positive odd integer congruent to \(-1\) modulo the conductor of
the quadratic character of the imaginary quadratic field and prime
to the excluded primes. The character is odd, so some prime divisor
has value \(-1\). Modulo this \(p\), prescribe \(v\) to be a nonzero
isotropic vector in \(x_i^\perp\), possible since this nondegenerate
space has dimension at least three. In a diagonal ternary subspace,
two translates of scaled square sets of size \((p+1)/2\) intersect
to solve the equation with last coordinate one. The pair is independent
modulo \(p\), so its span is already saturated at \(p\). Every norm
on the saturated span reduces to \(x_i^2\) times a square, excluding
\(-j\). Combine all prescriptions by the Chinese remainder theorem.
A translate of a full lattice meets the open cone by rounding far along
an interior ray. This proves connectivity.

Apply the fixed-vector case successively through the simultaneous
ample members. The marking at each join is the same on both segments,
so the resulting transport is the specified one. \(\square\)

A certificate supplies such families, paths and joins, starting with
the reference. It checks smoothness and projectivity, and the condition
on the holomorphic two-form along the path (an algebraic open condition
in these smooth projective families, by base change and properness).
Simple connectivity propagates by smooth proper local triviality.
To compute transport, include each endpoint fibre into the pullback
over the closed path interval. Both inclusions induce isomorphisms in
cohomology by local triviality over a contractible interval. Compose
one inverse restriction with the other restriction and use the graphs
of the joining isomorphisms. These are precisely finite tests of the
kind in the algebraic witnesses lemma.

## Constructing a reference without a moduli algorithm

**Lemma (Reference members).**

One can obtain equations for a projective reference in each of the
four deformation types.

*Proof.* It suffices to give an explicit irreducible parameter space
with a constructible equivalence relation whose generic quotient is
birational to a projective member. Here is the precise search. Seek a
smooth connected projective irreducible holomorphic symplectic variety
\(Y_0\) and a dominant rational map from the parameter space to it
whose equal-image relation on some nonempty open is exactly the given
relation there. This is a finite test by elimination, with one extra
positive certificate for simple connectivity. On a finite triangulation
supply proofs of triviality for a generating set in the edge presentation using
the triangle relations and a maximal tree. Check that the space of
global two-forms is one dimensional with nondegenerate generator.
By the algebraic witnesses lemma existence over \(\mathbb C\) suffices.
If two such dominant maps exist, the closure of their joint image
projects birationally to both targets. Indeed the image of the common
open contains an open in the joint image, with both projections
injective on it, and we are in characteristic zero.
Thus any success is of the right type by
[Markman, Theorem 3.1](https://arxiv.org/pdf/1101.4606v3#page=9)
on bimeromorphic irreducible holomorphic symplectic manifolds.

For \(K3^{[n]}\) take distinct ordered points on a smooth quartic K3,
and for \(\mathrm{Kum}_n\) take \(n+1\) distinct ordered points summing
to zero on a product of elliptic curves. In each case forget the order.
These parameter spaces are open in products of surfaces (eliminate
the last point in the second case). Their quotients are dense open
sets in the defining examples.

For the other two types use
[Perego–Rapagnetta, Definitions 1.5 and 2.1, Theorem 1.6 and the definition of \(a_v\)](https://arxiv.org/pdf/1008.0190#page=3).
On a surface \(S\) take \(v=(0,2H,6)=2(0,H,3)\), \(H^2=2\).
The half-vector is primitive of square two. We specify the primitive
generic polarization \(A\) separately.

* For OG10 take a smooth double plane branched over a sextic whose
  restriction to no line or smooth conic is a square. Such sextics
  can be found by enumeration and elimination. The restriction
  maps onto binary forms of degrees 6 and 12 are surjective. Squares
  have codimensions 3 and 6, exceeding the parameter dimensions 2
  and 5, respectively. Take \(H=A\) pulled back from a line. An
  irreducible curve of \(H\)-degree at most two must be a full inverse
  image of a line, since a birational component over a line or smooth conic
  would give a square restriction (a rational square section with no
  poles has a regular square root). Hence any effective divisor of
  \(H\)-degree two has class \(H\). A proper summand with equal reduced
  Hilbert polynomial must have degree two and Euler characteristic
  three since the total degree is four. Thus \(A\) is \(v\)-generic.
* For OG6 take a product of two nonisogenous elliptic curves, for example
  with \(j=0,1728\) and distinct rational CM fields. Write the two
  fibre classes as a basis of the Néron–Severi group (the cross Hom
  group vanishes). Take \(H=(1,1)\), \(A=(1,3)\). A summand class
  \((a,b)\) has \(0\le a,b\le2\) by intersection with the nef fibres.
  Its degree \(3a+b\) must be four for a nonzero proper summand, since
  the total degree is eight and the Euler characteristic six. Hence
  \(a=b=1\) and the Euler characteristic is three. Again \(A\) is
  \(v\)-generic.

Use actual line bundles representing \(H\). The smooth connected
curves \(C\in|2H|\) form a nonempty open by base point freeness,
Bertini and ampleness. They have genus five. Over them take effective
degree-ten divisors \(D'\) on \(C\), with equivalence given by the same
curve and linear equivalence on it. The data are explicit, for instance
via the relative symmetric power, computed by finite permutation
invariants on affine charts. Linear equivalence is the test
\(h^0(\mathcal O_C(D'-D''))>0\), constructible by cohomology and
base change. Use the family of sheaves \(i_*\mathcal O_C(D')\)
for \(i:C\hookrightarrow S\). These are stable by purity and rank one
on integral support, with Euler characteristic six and vector \(v\).

In the abelian case choose one such pair \((C_0,D'_0)\) over the
algebraic numbers as reference sheaf and impose
\(\sum D'=\sum D'_0\) in \(S\) using the group law with multiplicities.
Indeed the determinant of our sheaves is fixed. Their classes in
\(K_0(S)\) equal \([\mathcal O_S]-[\mathcal O_S(-2H)]\) plus the
skyscraper terms at \(D'\). In the determinant of the Poincaré
transform defining \(a_v\), the common terms cancel, and a point
contributes the Poincaré line of that point. This proves exactly the
stated condition on the first component of \(a_v\).

These parameter spaces map onto the nonempty smooth-support open
of \(M_v\) or of \(K_v=a_v^{-1}(0,\mathcal O_S)\), respectively.
On that open the sheaves are exactly line bundles on the support
pushed forward. Indeed generic length one and purity kill the ideal of the
support, and torsion-free rank one on a smooth curve is invertible.
The open is irreducible by the resolution theorem. Over a line bundle
the divisors form a projective space of dimension five by Riemann–Roch.
Here is a dimension check on irreducibility of the divisor space.
Without a sum constraint it is a relative symmetric power over
an irreducible smooth open with irreducible fibres. In the abelian
case the Abel map on each curve is a projective bundle by degree
ten and genus five, and the sum on the degree-ten Picard variety
is a translate of the surjection \(\mathrm{Jac}(C)\to S\). Indeed the
ample curve generates \(S\). The differential is surjective in
characteristic zero. Thus imposing the sum cuts out a smooth
space of pure dimension \(3+10-2=11\), since \(\dim |2H|=3\).
Every component dominates the six-dimensional smooth-support
moduli open by the fibre dimension bound five. The fibres are
connected projective spaces and distinct components of a smooth
space are disjoint, so there is only one component.

The maps lift over these stable opens to the projective symplectic
resolutions of Perego–Rapagnetta. Their fibres are precisely the
prescribed equivalence classes. This gives existence for the reference
search, without computing a compactified sheaf moduli space. \(\square\)

## What the height bound measures

Run the searches on all the finitely many retained data, including
the finite marking choices in higher dimension. Each terminates by the
existence proofs. Take the maxima on the outputs, with zero allowed
for an empty list. For instance for each equation choose one nonzero
coefficient and form the ratios to it. For each ratio use the primitive
integral minimal polynomial with positive leading coefficient. If
\(M\ge1\) bounds all absolute coefficients of all these polynomials,
each ratio has absolute logarithmic height at most \(\log(2M)\) by
the Mahler measure bound (or \(2\log(2M)\) by the root bound).
Summing the latter estimate over ratios bounds the projective height
of the coefficient vector. This is a recursive numerical prescription.
It gives no polynomial estimate for these algebraic heights. The
polynomial discriminants and the logarithmic height in (8) concern
lattices, the CM field and Betti coordinates.

For K3 the list covers all primitive ample pairs up to the square
in (6), and can use any separately supplied finite square cutoff in
the extension step. In an effectively given algebraic moduli presentation
with an evaluation algorithm on these pairs, one can take the same
maxima on the images (and on finite level fibres if computably given).
There is no assertion of a uniform bound for arbitrary presentations
or for the coordinates of every polarization of unbounded degree.
Even a fixed projective CM K3 can have unbounded primitive
algebraic discriminants as the polarization varies. Its Picard
rank is even and positive. Extend a primitive ample \(a\) to a basis
including \(b\). Then \(h=ma+b\) is primitive and ample for all
large \(m\), and
\[
  |\det(h^\perp\cap N)|=|\det N|\,h^2/\mathrm{div}_N(h)^2
\]
by pairing with \(h\). The divisibility divides \(|\det N|\)
by primitivity. Thus (6) must select a polarization.

The list can contain repetitions and classes with no degree-\(D\)
or smaller model. Neither a test for descent to that degree nor a
height bound on equations over the original fields is used.

## Verification scope

This is an internal algorithmic proof. No list was run, and there is
no independent or formal verification here. The K3 argument ends
before motivated cycles, marked transport and the construction of
reference varieties. Those higher-dimensional steps require separate
review, in particular the real closed field certificates, the change
of ample class, and the two smooth-support descriptions.
