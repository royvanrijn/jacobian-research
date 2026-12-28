# Two new branches in Long's twist construction

Fix \(E:Y^2=X(X-120)(X+8)\). In the three rows of
[LT6 and LT8](LONG_TWIST_OBSTRUCTIONS.md#results-and-the-parameter-obstruction)
put
\[
 H=(x^2-1)(x^2-25)(5x^2+3),\qquad
 J=-7(x^2-1)(x^2-225)(x^2+125).
\]

| Row | \(h\) | Removed \(r\) | \(A\) | Added |
|---|---|---:|---|---:|
| 1 | \(H\) | 1 | \(-(x-1)(9x+19)\) | \(-19/9\) |
| 2 | \(J\) | 1 | \(5(x-1)(x+55)\) | \(-55\) |
| 3 | \(J\) | 15 | \(-(x-15)(79x-65)\) | \(65/79\) |

Write \(f=hA/(x-r)^2\). Let \(B\) be a binary quadratic with two
distinct geometric zeros disjoint from the union of the two sextic
branch sets. Include infinity and allow any nonzero scalar. The
characters in order are \(h,f,hB,fB\), of genera \(2,2,3,3\).
For a rational construction all coefficients are rational. Write
\(m(g)=\mathrm{rk}\,\mathrm{Hom}_{\mathbb Q}(\mathrm{Jac}(C_g),E)\)
where \(C_g:y^2=g(x)\) means the smooth projective curve.

The two octics have full product monodromy. More decisively, for
**either octic alone**, even one fixed elliptic isogeny class cannot
persist on a curve of new pairs. For multiplicity two, effective
Zilber–Pink applies to **points** after marking the target. For the
rational problem there is a separate finite elimination using an endomorphism discriminant.
Neither large enumeration has been executed. The calculation below
exhausts maps of degrees at most four, eliminates elliptic involutions
on a double contributor, and gives positive-rank parameters with four
sections in all three rows. For these examples, [LT15](#unramified-double-covers)
excludes any rank gain from an unramified double cover.

## The two monodromies

**Theorem LT9 (Joint monodromy).**
For any two distinct complex six-sets differing in one place, over
the surface of disjoint ordered pairs \(u,v\) off their union, the
Zariski closure of geometric monodromy on the two first homologies is
\(\mathrm{Sp}_6\times\mathrm{Sp}_6\). The same holds for unordered pairs.
This is a statement about algebraic groups, without an integral index
claim.

*Proof.* Hold \(v\) fixed. We recall the [single-pencil calculation B3](COMPLEX_BRANCH_SPECIALIZATION.md#geometry-of-the-moduli-map)
to keep track of the individual loops. For one projection move one stationary
point to infinity. Join \(u\) by six simple arcs to the six other
finite stationary points, with interiors disjoint and avoiding
the extra puncture. The inverse images of the arcs are circles.
In a square-root coordinate at \(u\), ordered tangent rays become
lines ordered in a half-turn. Orient them in that half-turn. The
intersection matrix has ones above the diagonal up to overall sign,
since there are no other intersections. It is invertible in even
size (successive row differences force alternating entries in a
null vector, then the first row forces zero).

A circuit about one endpoint along the arc gives a transvection
squared, up to orientation. Locally remove the square root of the
other unit factors and center the two branches. The node smoothing
has equation \(zw=c s^2\) for branch difference \(s\) and constant
\(c\ne0\). The two boundary circles of its annulus wind twice
relative to one another, with the exterior trivialized over the
disk. Each crossing gains two signed copies of the core. Thus the
Lie algebra contains \(N_i:t\mapsto\langle t,e_i\rangle e_i\) for
each lifted arc class \(e_i\), by taking the closure of powers.
Under \(\mathfrak{sp}\simeq\mathrm{Sym}^2\) these give the squares.
Their brackets give every mixed product because the pairings are
nonzero. Both projections are full.

At the branch belonging only to the first six-set the second family
is smooth across the disk. Hence the joint Lie algebra contains
\((N,0)\) with \(N\ne0\). Conjugating by the full first projection
gives every rank-one symplectic nilpotent in that summand up to
scale. They span it. Interchange the two sets to finish. Passing
to finite covers or changing a model by a quadratic character
preserves the connected closure. The ambient product is connected
and orders of the two new roots do not interchange the two
Jacobians. \(\square\)

## Why a fixed factor cannot persist

**Theorem LT10 (Rigidity on the two-parameter surface).**
Fix six distinct complex branches. No nonconstant curve of new pairs
has a fixed elliptic isogeny factor throughout. Nor can a curve have
two copies of the same elliptic isogeny factor throughout, even with
varying elliptic curve. The conclusions apply also to a factor over
the algebraic closure of the function field of a curve.

*Proof.* On a small disk of a putative curve order the two roots
and use a fixed chart with all eight branches finite. Write
\[
 y^2=F(x)(x-u)(x-v),\quad \deg F=6,\qquad
 \omega=P(x)\,dx/y,\quad\deg P\le2 .
\]
Dots denote differentiation along the disk. The derivative of the
periods is represented by
\[
 \eta=\left(\dot P+\frac{\dot u P}{2(x-u)}
                         +\frac{\dot v P}{2(x-v)}\right)dx/y .
\]
Indeed a basis of cycles can be represented off the ramification
and transported with fixed projections for a sufficiently small
disk. The only possible poles are double poles without residues at
the moving ramification points, as seen in a square-root coordinate.

The infinitesimal period map sends \(\omega\) to this derivative
modulo holomorphic periods. Its kernel is exactly
\[
                  \dot u P(u)=\dot v P(v)=0.                     \tag{1}
\]
To see necessity, subtract the holomorphic form with the given
periods. The difference has a single-valued meromorphic primitive
by integration, with at most simple poles at those two points.
There is no nonconstant such function. Two distinct Weierstrass
points do not form a hyperelliptic fibre. A second degree-two
pencil would give a birational image of bidegree \((2,2)\) in
the product of lines, of arithmetic genus one. A degree-one
function is impossible too. Thus the difference is zero. Vanishing
of the two principal parts suffices, proving (1). The rank of the
infinitesimal period map in this direction is the number of moving
roots with nonzero velocity.

A fixed elliptic factor gives locally a nonzero holomorphic form
with constant periods by pullback. Its \(\eta\) is identically zero
by the same primitive argument. Hence
\[
               \partial_t\big(P^2/((x-u)(x-v))\big)=0 .
\]
The two odd places of this rational function are precisely \(u,v\),
even when \(P\) vanishes there. They cannot move.

For two copies of a varying elliptic factor, the polarized rational
variation splits locally as two copies and a complementary elliptic
variation by orthogonal projection. The derivative on the two
copies has rank two at a general point if the elliptic modulus
varies, since the elliptic period coordinate is nonconstant.
By (1) the complementary derivative must vanish identically.
Its period line is then constant, again giving a flat holomorphic
form. A constant modulus already contradicts the preceding argument.

These local splittings suffice. In a flat marking there are countably
many rational maps from a fixed elliptic Hodge structure and countably
many pairs of rational two-planes with a specified rational isomorphism
between them. For the latter use independent planes with direct sum.
Being Hodge and respecting the isomorphism are closed analytic
conditions on flags. On a disk a countable union of discrete subsets
cannot cover an open set. Thus one choice works on a disk, also
if the condition holds off a countable set. A generic algebraic
map spreads out after finite base change on an open set, so this
argument also applies there. \(\square\)

This leaves room for a single **varying** elliptic quotient. For
example, on the full \(H\) side take \(B=x^2-z\). The quotient by
\(x\mapsto-x\) has four branch values \(1,25,-3/5,z\) and varying
modulus. LT10 suffices for the multiplicities in the question on
either side. It does not classify curves sharing a varying factor
of multiplicity just one on both sides.

## Marking the target in Zilber–Pink

**Proposition LT11 (Optimal points).**
For any fixed non-CM elliptic curve \(E_*\) and fixed complex six-set,
each octic Jacobian \(J_{u,v}\) with **two or more** copies of
\(E_*\) up to isogeny gives an optimal point on its locally closed
image stratum in \(\mathcal A_3\times\mathcal A_1\),
where the last coordinate is \([E_*]\). In particular there are only finitely many such
pairs using the effective Zilber–Pink input below. For algebraic
data its listing theorem gives a finite candidate list given
equations of the moduli image strata. Long's \(E\) is non-CM by
[the two Frobenius centralizers](UNIFORM_SPLIT_SPECIALIZATION.md#the-two-possible-multiplicities).

*Proof.* Use the algebraic Jacobian map and stratify its constructible
image into finitely many irreducible locally closed pieces. Fibres
are finite by (1), since a positive-dimensional fibre would have
a constant period map on a disk after marking. We use special
dimension \(a(Z)\), the dimension of the smallest special containing
\(Z\), and defect \(\delta(Z)=a(Z)-\dim Z\). An optimal point has
strictly smaller defect than every strict irreducible enlargement
closed in the stratum.

Recall the description by Hodge tensors in
[Moonen–Oort, §§1.3, 2.2–2.3, Definition 3.6 and Examples 3.9, 3.12](https://webspace.science.uu.nl/~oort0109/ModuliHandbook-moonenoort.pdf#page=6).
In a marking, take the orbit of the Hodge structure by the real
identity component of its Mumford–Tate group. This gives the local
special domain through the point. Indeed its group is contained
in any defining rational subdatum through the lift, and its own
subdatum gives a special containing the point. Use a very general
point for a subvariety, marking the two summands by their rational
projectors. The generic tensors remain Hodge by analytic continuation.
Thus along any chosen local branch the point domain is inside
the generic domain, including at a specialization. Their dimensions
are the corresponding special dimensions. Equivalently use the
complex flag orbit dimensions, since the holomorphic tangent is
the \((-1,1)\) part of the Lie algebra. Work upstairs locally to
avoid quotient stabilizers.

The surface has special dimension seven. On the universal cover
the Zariski closure of the lifted flags contains the entire Lagrangian
Grassmannian times the given elliptic flag by the first projection
of LT9 and transitivity. The generic complex group orbit closure
contains this set, since all the continuing flags lie in the same
compact dual of the generic domain. The projection of the generic
group to the elliptic factor contains the derived \(\mathrm{SL}_2\), since the elliptic
curve is non-CM. Indeed a proper connected reductive Hodge group
in \(\mathrm{SL}_2\) containing the Hodge circle would be a torus
and give extra endomorphisms. Translating this whole fibre therefore
fills the product of flag spaces. In particular the surface has
defect five. At a point \(p\) as in LT11, two independent maps identify a rational
four-space with two copies of the marked elliptic structure. Its
polarization is the elliptic pairing times a positive definite
symmetric matrix since the target has no CM. The orthogonal
complement is an elliptic plane. Thus \(a(p)\le1+1=2\).
The projection forgetting the mark immerses this point domain,
since the mark's flag is recovered from the copies.

It remains to test **every curve** \(Z\) through \(p\) in the image.
Take a branch on its normalization, lift locally, and write \(D\)
for its generic special domain. Work in unitary coordinates at the
lift of \(p\), so the holomorphic tangent of \(D\) is
\[
           W\ \subset\ \mathrm{Sym}_3(\mathbb C)\oplus\mathbb C.
\]
It projects onto the last coordinate, again by non-CM. Write
\(W_0=\{X:(X,0)\in W\}\). We claim \((0,1)\in W\).
Choose \((A,1)\in W\) with \(A\perp W_0\) in the Hilbert–Schmidt
metric. For any \(X\in W_0\),
\[
                 X\bar X A + A\bar X X\in W_0 .
\]
Indeed bracket the upper symmetric block for \(X\) with its
conjugate lower block and then with the upper block for \((A,1)\)
in the Hodge-graded Lie algebra. The last component vanishes.
Taking inner product with \(A\) gives
\(\|X^* A\|^2+\|A X^*\|^2=0\).

If \(A\ne0\), every \(X\in W_0\) therefore kills the same nonzero
vector in \(\mathrm{im}(\bar A)\). This yields an actual **constant
holomorphic form in the flat marking** along the local fibre over
the elliptic flag. Here are details of this step. The projection of
the domain to the elliptic disk is a submersion. For \(X\in W_0\)
the real Lie algebra element obtained by adding the off-diagonal
block to its real conjugate has zero elliptic component. In the
splitting into the holomorphic plane and its conjugate, take \(X\)
to be the map from the holomorphic plane to its conjugate (or
conjugate the block convention throughout). This element kills the
common vector in the holomorphic plane. Its exponential fixes the
vector. The exponential images of the base flag as \(X\) varies
fill a neighborhood in the fibre by the real inverse function
theorem, since their derivatives give the entire vertical tangent.
Thus all these flags contain the vector. The curve has constant
last coordinate, so this contradicts the primitive argument of LT10
on a nonconstant disk of parameters above the curve. Such a disk
exists over a general nearby point by quasi-finiteness and dominance
of a component over the curve, in characteristic zero. This proves
the claim.

Now \(D\) has projected tangent of dimension \(a(Z)-1\) on the
threefold side, containing the projected point tangent of dimension
\(a(p)\). If \(a(Z)-1\le a(p)\), these projected tangents coincide.
So do the projected germs. Indeed the projection on \(D\) has
constant rank by equivariance, and the immersed point domain
already fills its image locally. Throughout that image the
threefold has a repeated elliptic factor, varying at most with
the forgotten mark, since the rational identifications hold on
the point domain. This contradicts LT10. Hence
\(\delta(Z)=a(Z)-1>a(p)\), as needed.

Apply [OpenAI, *Effective Zilber–Pink for mixed Shimura varieties*,
December 11 edition, Theorems 1.1–1.2](https://github.com/openai/math/blob/main/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/build/main.tex#L189-L271).
The first bounds the sum of degrees of all optima in each fixed
embedded stratum, hence the number of these points. The second
lists optima, defects and special closures for a connected component
at congruence level with canonical embedding data over the algebraic
numbers and locally closed input given over a number field. Use the
product of the two Siegel moduli spaces at such a level, passing to
a finite level cover and fixing a lift of the mark if desired.
With equations of the moduli map, elimination supplies the strata
and the finite inverse images. We import these theorems, including
their period comparison, without an independent verification or
an implementation of the list. \(\square\)

One can also work in the proposed \(\mathcal A_3\times\mathcal A_3\)
for **shared varying factors**. The joint image closure is a surface
by (1) and has special dimension twelve by LT9 and transitivity
on the two flag spaces, hence defect ten. Any irreducible image
curve with a shared elliptic factor at a general point has special
dimension at most \(1+3+3=7\). Indeed in a marking the two elliptic
planes and the isogeny between them are rational Hodge data.
One choice persists by countability on a disk, and the two
complements each have dimension four over \(\mathbb Q\).
Thus the closure of this curve is itself optimal in the surface
closure. Every strictly larger irreducible closed subset is the
surface. The same theorems therefore give finitely many candidate
image curves, listable given the algebraic image equations. One
must still inspect the candidates and pull them back. In the
requested double case LT10 already excludes all such curves.

The double hypothesis matters. In the \(x^2-z\) example the cross
ratio is a projectivity in \(z\), so infinitely many members have
one quotient in a fixed complex isogeny class. For non-CM \(E_*\),
cyclic quotients by different prime orders are nonisomorphic since
the Hom group to any one of them has rank one and prime degrees
cannot differ by a rational square factor. Mere absence of fixed
families would miss this issue.

## A finite rational computation in principle

**Proposition LT12 (Both degrees bounded).**
In these rows the rational pairs and scalar squareclasses yielding
the required octic multiplicities can be enumerated by a terminating
calculation before the test on the genus-one parameter. This reduction
uses the rational endomorphism ring bound and LT10, independently of LT11.

*Proof.* Write \(L=\mathrm{Jac}(C_{gB})\) for \(g=h\) or \(f\).
It has rational multiplicity \(s\le2\) by
[LT2](LONG_TWIST_OBSTRUCTIONS.md#the-genus-three-curve-and-quadratic-base-changes),
since there are rational Weierstrass points and Long's unique cube
has none. Use the **ground-field** clause of
[UniformEndRings](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean)
as in [the import audit](UNIFORM_K3_BRAUER.md#the-import-and-the-existing-implication),
now for \(L\times E\) over \(\mathbb Q\). Put \(a=\mathrm{ack}(6,13)\),
\(D=a^a\). The absolute regular trace discriminant is at most \(D\).

For \(s>0\) give \(\mathrm{Hom}_{\mathbb Q}(L,E)\) the Gram matrix
\(M_{ij}=\phi_i\phi_j^\dagger\in\mathbb Z\) in a basis. Its norm
squared is the degree of the pointed curve map by push-pull.
The two off-diagonal blocks of the endomorphism ring of \(L\times E\)
are integral direct summands, dual to one another by the principal
polarizations. For the trace of left multiplication on products,
each is isotropic, both are orthogonal to the diagonal blocks and
their cross matrix is \((s+1)M\). Indeed, up to rational isogeny the
\(E\)-block is \(M_{s+1}(\mathbb Q)\), whose regular trace is
\(s+1\) times matrix trace. The other simple factors do not enter.
The remaining determinant is a nonzero integer. Thus
\((s+1)^s\det M\le\sqrt D\). In rank two choose a shortest vector,
extend to a basis and reduce the second by the first. With diagonal
\(b\le c\) the off-diagonal has absolute value at most \(b/2\),
so \(\det M\ge3bc/4\). In either rank a basis therefore has degrees
at most \(N=\lfloor\sqrt D\rfloor\).

Point every map at the same fixed rational branch. For each
\(2\le n\le N\) use coprime degree-\(n\) binary forms \(P,Q\)
up to common scalar, with \(Q\) vanishing there. With \(q\) a
normalized binary quadratic defining the new pair impose
\[
     P Q(P-120Q)(P+8Q)=g q W^2,\qquad \deg W=2n-4.              \tag{2}
\]
Work geometrically in affine coefficient charts, inverting the
resultant and the discriminant of \(gq\). These equations express
exactly the pointed maps up to sign and choice of scalar twist,
by pulling back the elliptic double cover as in
[LT6](LONG_TWIST_OBSTRUCTIONS.md#completing-five-fixed-branches).
The projection to pairs is finite by LT10 and constructibility.
For a fixed pair there are only finitely many pointed maps of bounded
degree. On homology the maps are integral matrices and degree is a
positive definite norm squared on the space of Hodge maps by the
polarizations. Thus even the normalized pencils form a finite list.
Solve by elimination, keep rational \(q,P,Q\), and recover the unique
scalar class of \(B\) from the ratio in (2), a rational scalar times
a rational square by factorization. Intersect the two lists including
this class. Independence within one list is tested by independence
of the pulled-back invariant differentials. Indeed the target is
non-CM, so on its isotypic component the maps are rational rows in
isogeny coordinates and have the same rank on differentials.
This recovers the full rational multiplicities. The cutoff is far
too large for a direct run. \(\square\)

## Exact low-degree obstruction

**Theorem LT13 (The five sextics).**
In the three rational rows, if either octic admits a rational map
of degree at most four to **any** elliptic curve in the rational
isogeny class of \(E\), the two octic contributions sum to at most
one. Moreover, an octic contributing twice has no rational elliptic
involution, even allowing a quotient outside the class.

### Enumerating the maps

Use [the eight cubics and the 38 full genus-two models](LONG_TWIST_OBSTRUCTIONS.md#isogeny-and-galois-data).
Every octic has four fixed rational Weierstrass points. Take a
map of least degree to the class, pointed at the first one in
increasing order. Its kernel on the Jacobian is connected, since
quotienting by the identity component otherwise lowers the degree
over \(\mathbb Q\). Thus the induced map on two-torsion surjects
by correcting lifts by halves in the kernel. Differences of
Weierstrass points generate the source two-torsion. For example
with one at infinity, the seven other differences sum to zero.
An extra relation would give a subset of size at most three by
taking complements, impossible since functions with pole order
at most three there are linear in \(x\). So the images meet at
least three of the four elliptic labels.

Let \(n=2,3,4\). The induced line map \(P/Q\) has degree \(n\),
and odd multiplicities above the four target branches give exactly
the eight source branches by (2) with the appropriate cubic.
For each target assign the four fixed rational branches to rational
labels with the first above infinity. Assign the conjugate pair
equivariantly. Assign the two unknown points by a stable multiset
of labels. Require each total at most \(n\) and congruent to \(n\)
modulo two, and at most one empty label. If the quadratic field
of the target roots differs from the fixed pair's field, both
nonrational labels have no fixed points. In even degree either
both remain empty or at least four new points are needed, so
skip that case.

The six fixed conditions are linear in the coefficients of \(P,Q\).
Use the rational kernel, equating both field coordinates. At each
label divide the fibre form by the assigned fixed linear factors,
once each. Let \(R\) be the remaining binary form of degree \(l\),
and \(b\) the assigned number of new points. We use necessary tests.

* For \(l=b\) impose nothing. For \(l-b=2\) impose zero binary
  discriminant, including multiplicity at infinity.
* For \((l,b)=(4,0)\), \(R\) is a square up to scalar. Require
  a nonzero quadratic \(q_0\) with \(2q_0'R-q_0R'=0\) in the affine
  chart by vanishing of the three-column maximal minors. The
  coefficient of degree \(i\) in column \(j\), starting at zero,
  is \((3j-i-1)R_{i+1-j}\), with missing coefficients zero.

For degree two the nonzero kernels are already lines. Otherwise
these equations in the projective kernel give a finite set after
removing excess components. The checker saturates when needed by
nonvanishing of the complementary fibre at each fixed point and
then by the resultant. At a conjugate pair the rational coordinates
of a value cannot all vanish for a coprime pencil. The final affine
cones all have dimension at most one. Set the first nonzero
coordinate to one in turn. A lex basis of each nonempty chart
gives a polynomial with pure-power leading monomial for each
variable. Solve over \(\mathbb Q\) from last to first and check
the resulting tuples against all equations together.

Finally require a coprime pencil of full degree. Factor the product
of its four fibre forms and keep exactly the factors of odd exponent,
including infinity by parity. Removing the fixed sextic must leave
a disjoint squarefree quadratic, possibly linear on the affine chart.
The leading coefficient ratio gives the scalar class, and the
checker verifies the square identity in the function field.
The table counts **distinct new pairs** at each degree, after the
label restriction. Each retained pair occurs just once per sextic
over all three degrees and targets.

| Fixed form | Degree 2 | Degree 3 | Degree 4 | Moving involution pairs | Stable involutions |
|---|---:|---:|---:|---:|---:|
| \(H\) | 16 | 0 | 0 | 5 | 1 |
| \(J\) | 16 | 0 | 0 | 5 | 1 |
| Row 1 \(f\) | 17 | 2 | 0 | 5 | 1 |
| Row 2 \(f\) | 17 | 0 | 0 | 5 | 1 |
| Row 3 \(f\) | 0 | 0 | 0 | 9 | 0 |

For each form the numbers of assignments are \(168,682,854\)
in degree order. The two cubic outputs, both to \(E_6\), have
\(B=-26x^2-96x-86\) and \(-x^2-26x-101\) up to squares.
The degree-four column excludes a *least* degree of four.
Maps composed with isogenies need not satisfy the label restriction.

All pairs are disjoint from the other sextic in their row.
For each of \(35,33,16\) cases respectively the
[LT4 three-trace test](LONG_TWIST_OBSTRUCTIONS.md#involutions-on-the-six-branches)
at primes from 7 to 47 excludes multiplicity two on the producing
side and multiplicity one on the opposite side. The two witnesses
may differ. More explicitly, on a good octic reduction bound the
multiplicity by the larger exponent of \(X^2\pm a_p(E)X+p\)
in the Frobenius polynomial. Ramified scalar twists cannot contribute
by inertia. For a branch at infinity replace \(x\) by \(c+1/x\)
at a rational nonbranch \(c\), multiplying by \(x^8\). The tests
allow all multipliers. This proves the first assertion.

### The complementary genus-two quotient

Suppose a rational elliptic involution exists on a double contributor.
It induces a rational projective involution acting freely on the
branches. As in LT2, the other lift gives a genus-two quotient
whose six branches are the four orbit values and the two critical
values of the line quotient. The elliptic quotient cannot be in
the class by the first assertion, so the genus-two Jacobian must
be full.

If the involution moves two fixed branches to the new pair, the
two form a rationally stable pair. On the other four it is free.
For every such choice use all rational projective matches of the
four-set with itself, testing trace zero and no fixed branches.
The images of the removed pair give the moving column above.
Every pair fails the multiplicity-two Frobenius test through 29.

Otherwise the six fixed branches are permuted freely. Enumerate
their involutions by the same test. For each of the four stable
involutions \(x\mapsto a(x)/b(x)\) the invariant \(x a(x)/b(x)\)
has degree two. Write it after a chart change as \(P/M\) so
the three orbit values and two critical values are finite.
For variable \(t\), the resultant in \(x\) of the sextic and
\(P-tM\) is a scalar times the square of the orbit cubic.
Adjoin the two roots of the quadratic discriminant of the fibre.
The new orbit value is rational. No resulting five-set matches
the complement of a rational branch in any full model by a
rational projectivity. This is the linear projectivity test of
[LT1](LONG_TWIST_OBSTRUCTIONS.md#from-the-involution-to-the-full-list),
including all field-compatible permutations. This proves LT13.

## Parameters and independence

**Proposition LT14 (Positive sign with four sections).**
All three rows have positive-rank parameter curves with a positive
sign on infinitely many distinct twists and generic rank exactly
four. In the following examples the fourth contribution comes
from \(fB\) in row 1 and \(hB\) in rows 2 and 3.

| Row | \(B\) | \(x_0\) | \(\sqrt A,\sqrt B\) at \(x_0\) | Class of \(h(x_0)\) | Reduction orders |
|---|---|---|---|---:|---|
| 1 | \(315x^2-10x+175\) | \(3/17\) | \(70/17,230/17\) | 1799490 | \(6,5\) at \(11,13\) |
| 2 | \(119x^2+3850\) | \(25/11\) | \(210/11,735/11\) | 190 | \(8,7\) at \(13,19\) |
| 3 | \(119x^2+3850\) | \(25/11\) | \(420/11,735/11\) | 190 | \(8,6\) at \(13,19\) |

*Proof.* The maps in LT13 have degree two to \(E_2,E_1,E_1\)
respectively. For example, in the last two rows \(X=x^2\)
gives the quartic \(-7(X-1)(X-225)(X+125)(119X+3850)\).
The contributions are exact by LT13 and LT6.

Put \(T:a^2=A,\ b^2=B\). Disjoint branching gives genus one.
Map to \(y^2=AB\) by \(y=ab\). For \(w=1/(x-r)\) write
\(G=w^4(AB)(r+1/w)\) and let \(l\) be its cubic coefficient.
The monic coordinates \((lw,lw^2y)\) yield respectively
\[
 (16320,-1104000),\quad (873180,875164500),\quad
 (2695000,-540225000).
\]
The displayed orders at good primes have different 5-parts
in the first row and different 2-parts in the others. Thus
these images are nontorsion by injectivity on prime-to-residue
torsion. With a rational lift the map induces an isogeny on
Jacobians, proving positive rank. The signs are positive by
[LT5](LONG_TWIST_OBSTRUCTIONS.md#the-sign-before-finding-the-last-quotient).
Its compact-group argument applies unchanged, and each fixed
squareclass occurs only finitely often on the genus-two \(C_h\)
twist by Faltings. \(\square\)

For **any** candidate, the rank over \(\mathbb Q(T)\) is
\[
                     3+m(hB)+m(fB).
\]
Indeed the two sign changes of \(T\) give four independent
character spaces by [the character argument](LONG_TWIST_OBSTRUCTIONS.md#the-character-square).
The first two contribute \(2,1\). Two independent Jacobian maps
on one octic and one on the other would give six independent
sections. The cover by \(\sqrt h\) is geometrically connected since
the sextic class is outside the span of \(A,B\). Hence the
[height specialization argument of LT5](LONG_TWIST_OBSTRUCTIONS.md#using-the-test-on-four-sextics)
applies to the six just as to the four here. If \(T(\mathbb Q)\)
is infinite this would give infinitely many rank-at-least-six
twists without a parity assumption. Even one suitable isolated
pair would suffice.

## Unramified double covers

**Theorem LT15 (No gain on a double cover).**
For each of the three examples in LT14, the generic rank
of \(E^{(h)}\) is four even over \(\overline{\mathbb Q}(T)\).
It stays four on **every** connected étale double cover of
\(T_{\overline{\mathbb Q}}\), and on pullback by \([2]\) on \(T\).
The cover pairing \(r\) with one root of \(B\) descends to
\(\mathbb Q\) with a rational lift. Its parameter curve still gives
infinitely many distinct positive-sign twists.

*Proof.* The key is the same prime in all three rows. At 79 the target has
trace zero, whereas every new Jacobian is ordinary. This separates
the factors under every finite extension of constants.

### Descent and the four characters

Let \(u,v\) be the roots of \(B\), with splitting field \(K\)
and nonidentity automorphism \(\sigma\). At the indicated point
write \(b_0=b(x_0)\). Put
\[
 C=\frac{(x-r)(x-u)}{(x_0-r)(x_0-u)},\qquad
 D=\frac{x-r}{x_0-r}\frac b{b_0}.
\]
Then \(CC^\sigma=D^2\). On \(c^2=C\) extend \(\sigma\) by
\(c\mapsto D/c\), fixing \(x,a,b\). Since \(D\) is rational the
extension squares to the identity. Explicitly the descended field
is obtained by adjoining
\[
 w=c+D/c,\qquad w^2=C+C^\sigma+2D.
\]
Indeed \(c=(C+D)/w\) in the function field. The lift \(c=1\)
gives \(w=2\) above the LT14 point.

Over algebraically closed constants \(A,B,C\) are independent
squareclasses on the line. The second root of \(A\), then \(v\),
then \(u\) detect their successive exponents. Thus the cover is
geometrically connected. The zeros \(r,u\) of \(C\) already ramify
with index two on \(T\) and its pole at infinity has even order.
Consequently the normalized double cover is étale and has genus one.
With the lifted point and its image as origins it is a degree-two
isogeny. Its dual carries a nontorsion rational point upstairs by
LT14. The compact-group and fixed-squareclass argument there applies
on this curve too, since the map to the \(x\)-line is still finite.

Over \(K(x)\) the three independent signs give eight eigenspaces
after tensoring with \(\mathbb Q\). As in
[Long, Proposition 2](sources/long-quadratic-twists-2612.01930v1.pdf)
and [the character square](LONG_TWIST_OBSTRUCTIONS.md#the-character-square),
each space is the rationalized Hom from the corresponding Jacobian
to \(E\). All characters multiplied by \(h\) are geometrically
nonsquare, as witnessed by a root of \(h\) outside \(A B\).
The new characters \(hC,hAC,hBC,hABC\) form two pairs since
\(C^\sigma/C=D^2/C^2\) has class \(B\) **on the line**.
Representatives after removing squares are
\[
 S=hC/(x-r)^2,\qquad O=fC,
\]
of degrees six and eight. In each pair the descent involution
exchanges the two spaces. Projection to the first is an isomorphism
from the invariant space, with inverse \(P\mapsto P+\sigma P\)
using the lifted action. Thus the rational rank gain would be
\(m_K(S)+m_K(O)\), where the Hom ranks are taken over \(K\).
There is no further sign condition on those homomorphisms.

### The split prime test

Use \(p=79\) and the place specified by \(u\bmod p\) below.
Write \(P(X)=X^{2g}+c_1X^{2g-1}+\cdots+c_{2g}\) for the Jacobian
Frobenius polynomial, so \(c_0=1\) and
\(c_{2g-i}=p^{g-i}c_i\) for \(0\le i\le g\). Counting gives
\(P_E=X^2+79\) and the following complete data.

| Row | \(K\) | \(u\bmod p\) | \(S:(c_1,c_2)\) | \(O:(c_1,c_2,c_3)\) |
|---|---|---:|---|---|
| 1 | \(\mathbb Q(\sqrt{-551})\) | 6 | \((-8,62)\) | \((-8,109,-752)\) |
| 2 | \(\mathbb Q(\sqrt{-374})\) | 11 | \((-6,-2)\) | \((6,77,436)\) |
| 3 | \(\mathbb Q(\sqrt{-374})\) | 11 | \((-2,142)\) | \((0,61,192)\) |

All denominators are units and the reduced binary branch forms
are squarefree. In row 3 the octic has affine degree seven at 79,
giving a simple branch at infinity. For \(F=S,O\) compute the first
\(g\) power sums by summing \(-\chi(F(t))\) over the affine line
over \(\mathbb F_{p^j}\), \(1\le j\le g\), and subtracting the
quadratic character of the coefficient of degree \(2g+2\), with
\(\chi(0)=0\). Newton's identities give the displayed coefficients.

For the trace formula, reciprocal roots, good reduction and the
Tate module comparison use [Milne, *Abelian Varieties*, II Theorem
1.1, III Theorem 11.1, IV after Corollary 3.6 and Proposition 4.1](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf).
In general over \(q=p^d\), the roots are integral and pair as
\(\lambda,q/\lambda\). If \(c_g\) is a unit at \(p\), reduction
modulo \(p\) gives exactly \(g\) unit roots with multiplicity.
Their partners have valuation \(d\), normalizing \(v_p(p)=1\).
Here all six middle coefficients are units. Both target roots have
valuation \(1/2\) at \(p\), hence \(d/2\) over \(\mathbb F_q\).
A geometric quotient would be defined over a number field and give
a quotient on rational \(\ell\)-adic Tate modules for \(\ell\ne p\).
At a place above the chosen one its eigenvalues must therefore occur
after raising the spectra to a common residue extension power.
The valuation discrepancy persists under all powers. This proves
geometric vanishing for the two representatives and hence for their
conjugates. In particular neither Hom space in the descent is nonzero.

### Checking every geometric cover

Write \(A=\alpha(x-r)(x-s)\). A coordinate on the first conic is
\(z=a/(x-r)\), with
\[
 x=n/q_0,\quad n=rz^2-\alpha s,\quad q_0=z^2-\alpha,\qquad
 G=q_0^2 B(n/q_0),\qquad L=q_0^6 h(n/q_0).
\]
Here \(n-rq_0=\alpha(r-s)\) is constant. Thus \(G\) has degree
four and \(L\) degree ten, with simple disjoint roots. In this
coordinate \(T\) is \(y^2=G\), \(y=q_0 b\), and \(h\) has class
\(L\). For any pair of roots \(i,j\) of \(G\), put
\(U=(z-i)(z-j)\). Adjoining \(\sqrt U\) to \(T\) gives an étale
double cover. Complementary pairs agree, and these are the only
identifications since the kernel on squareclasses from the line is
generated by \(G\). This exhausts the three geometric covers.
Indeed halving the divisor of an unramified squareclass identifies
such classes with \(\mathrm{Pic}^0(T)[2]\), since constants are
squares and a divisor class killed by two has principal double.

The pair above \(u\) gives \(C\) up to squares. In fact this is
the only nontrivial geometric class fixed over \(\mathbb Q\).
Write the roots as \(\pm i,\pm j\) over \(u,v\) respectively.
The two cross partitions are distinguished by the product \(ij\)
or \(-ij\) of either pair in the partition. Its square is
\(G(0)/\mathrm{lc}(G)=\alpha^2 B(s)/B(r)\), of squareclass \(30,33,89\)
respectively. Both partitions are thus exchanged by Galois.

For each partition the two new characters over the \(z\)-line
are \(LU\) and \(L\) times the complementary quadratic, up to
geometric squares. All six curves have genus five. We give a
small coefficient test that also checks the old geometric rank.

For a squarefree binary form of degree \(2g+2\) with affine
polynomial \(F\) over \(\mathbb F_{p^d}\), set
\[
 M_{ij}=[z^{pj-i}]F^{(p-1)/2}\quad(1\le i,j\le g),\qquad
 N=M M^{(p)}\cdots M^{(p^{d-1})},
\]
where superscripts denote entrywise powers. Here \(g\le5<p\).
Then \(P(X)\equiv X^g\det(XI-N)\pmod p\).
Indeed for \(Q=p^{dk}\), reducing the point count modulo \(p\)
gives the power sum
\(\sum_{i=1}^g [z^{i(Q-1)}]F^{(Q-1)/2}\).
The constant term sums to zero over the field, and the term for
\(i=g+1\) cancels the correction at infinity. In the product of
\(dk\) Frobenius twists of \(F^{(p-1)/2}\), the first exponent
contributing to index \(i\) must be \(pj-i\) with \(1\le j\le g\)
by the degree bound. Subtract it and divide by \(p\), leaving
\(ip^{dk-1}-j\). Iteration gives paths returning to \(i\), hence
the sum is \(\mathrm{tr}(N^k)\). Newton's identities through \(g\)
and reciprocity prove the congruence.

| Row | Old residual middle coefficients mod 79 | Six values of \(\det N\) mod 79 for \(LU\) |
|---|---|---|
| 1 | \(1,16,60,30\) | \(38,52,71,71,71,71\) |
| 2 | \(1,71,32,4\) | \(9,31,32,32,32,32\) |
| 3 | \(1,6,32,16\) | \(2,13,13,45,45,76\) |

For the last column work over \(\mathbb F_{79^2}\), where \(G\)
splits with four distinct roots and \(LG\) stays squarefree.
Thus \(\det N\) is the norm of \(\det M\). This checks all six
pairs regardless of the residue fields of their individual labels.
The simple roots lift over the unramified quadratic extension by
Hensel's lemma, so these reductions cover every geometric pairing.
The same valuation test excludes every new geometric factor
isogenous to \(E\).

For the middle column take \(d=1\) on the original \(x\)-line,
in order \(h,f,hB,fB\). Divide \(P\) by \(P_E^m\) for the known
LT14 multiplicities \(m=(2,1,0,1)\) or \((2,1,1,0)\).
These factors exist by complete reducibility over \(\mathbb Q\)
(Milne, I Proposition 10.1).
If \(g\) is the original genus, the residual middle coefficient
is at degree \(g-m\). Since \(P_E\equiv X^2\), it reduces to the coefficient
of \(X^m\) in \(\det(XI-M)\), also for a constant quotient.
Each residual factor is ordinary. Since \(E\) is non-CM
(\(j=241^3/225\), as in Long, Proposition 2), each known copy
still contributes just one geometrically. This proves exact rank
four in all cases. Finally \([2]\) has deck group \(T[2]\) over
the algebraic closure, and each nontrivial character factors
through a double cover just checked. This proves LT15. \(\square\)

## Replay and open problem

Run from the repository root with SageMath 10.9.

~~~sh
sage -python research/arithmetic/verify_long_two_branches.py
sage -python research/arithmetic/verify_long_unramified.py
~~~

The [checker](verify_long_two_branches.py) uses the exact arithmetic
and orbit routines of LT1 and LT4. It checks all five forms, the
map and involution totals, the good-prime exclusions and the three
positive lifts. The [LT15 checker](verify_long_unramified.py) reuses the
rows and point counts. It verifies the displayed Frobenius coefficients
at the split places, the old residual coefficients and all eighteen
genus-five determinants. These are internal calculations. The proofs,
external inputs and code await independent review.

It remains to find or exclude a rational \(B\) with octic
multiplicities at least \(2,1\) in either order and infinitely
many rational parameters. Both least map degrees must be at least
five. One next test is to solve the degree-five fibre equations
in (2) using the six assigned fixed branches before varying \(B\).
Neither LT11 nor LT12 decides positivity of the parameter rank.
These results do not settle rank jumps in individual specializations
or the general infinitude problem.
