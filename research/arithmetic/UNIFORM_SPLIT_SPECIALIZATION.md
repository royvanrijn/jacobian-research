# Uniformly counting split genus-two specializations

Five branch points are fixed. How often can a sixth point of bounded
degree make the Jacobian split up to isogeny? Two estimates suffice.
The least degree of an elliptic subcover is at most the square root
of the regular endomorphism discriminant. The total degree of the
equations for subcovers through degree \(N\) is at most \(3N^4\).

**Theorem S1 (Uniform specialization).** Let \(f\in\mathbb Q[x]\) be
squarefree of degree four and \(d\ge1\) an integer. Put
\(a=\operatorname{ack}(6,11)\) in Mathlib's convention. Then
\[
 \#\{t\in\overline{\mathbb Q}: [\mathbb Q(t):\mathbb Q]\le d,\ f(t)\ne0,\
     \operatorname{Jac}(y^2=f(x)(x-t))\text{ geometrically nonsimple}\}
 \ \le\ 3(ad)^{2a}.                                               \tag{1}
\]
The curve means its smooth projective model. Conjugates count separately.
The same bound works for any Galois-stable five-set in \(\mathbb P^1\)
over \(\mathbb Q\), including a possible moving point at infinity off
the five-set. Over a number field \(K\) of degree \(e\), use \(ed\)
in place of \(d\) for a five-set over \(K\) and \([K(t):K]\le d\).
There is a terminating enumeration given the five-set and degree bound.

This answers the fixed-genus-two version of
[Ellenberg–Elsholtz–Hall–Kowalski, Question 1](https://arxiv.org/pdf/0804.2166#page=2).
Their unrestricted question would also require uniformity in genus.
We use their Theorem 9 only to rule out identically zero equations.
The arithmetic constant is computable but impractical. The
[Long sieve](#a-finite-test-for-longs-eight-targets) instead gives
an exact classification for a fixed geometric isogeny class at rational
parameters without using (1).

## The least elliptic degree

**Lemma S2 (A column estimate).** Let \((A,\lambda)\) be a geometrically
nonsimple principally polarized abelian surface over a number field.
Write \(R=\operatorname{End}_{\overline{\mathbb Q}}A\) and
\[
 D(R)=|\det(\operatorname{Tr}(L_{b_i b_j}:R\to R))|
\]
in any integral basis, with \(L\) left multiplication. For an elliptic
subvariety \(i:U\hookrightarrow A\) over the algebraic closure, define
\(n_U\) by \(i^\dagger i=[n_U]\), using the canonical elliptic polarization
and \(\lambda\) for the adjoint. Then
\[
                        n=\min_U n_U\ \le\ \sqrt{D(R)}.             \tag{2}
\]
Thus some integral symmetric endomorphism has eigenvalues \(0,n\),
squared Hilbert–Schmidt norm \(n^2\) on the tangent space and
eigenvalue discriminant \(n^2\). The trace on first homology would
give squared norm \(2n^2\).

*Proof.* Embed in \(\mathbb C\). We use the polarized torus description
in [Milne, I §2, especially Theorem 2.9 and pp. 14–15](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf).
In orthonormal tangent coordinates the adjoint is conjugate transpose.
It preserves the integral endomorphism ring by principality. On the
homology lattice the principal alternating form is unimodular. On
\(H_1(U,\mathbb Z)\) its restriction is \(n_U\) times the primitive
positive alternating form, with \(n_U\) a positive integer.

The inclusion of the subtorus has primitive lattice image. Its
adjoint is surjective on integral homology, since any integral
functional on a primitive sublattice extends and the forms used for
duality are unimodular. In particular \(V=\ker i^\dagger\) is connected,
and \(U\cap V=U[n_U]\). Addition \(U\times V\to A\) is an isogeny.
The lines are orthogonal, so the same kernel argument for \(V\)
gives \(n_V=n_U\). If \(P_U\) is orthogonal projection onto the
first line, then
\[
                  i i^\dagger=n_U P_U\in R.
\]
Any positive rank-one Hermitian element of \(R\) with image \(U\)
has the form \(cP_U\), where \(c\) is a positive integer since
restriction to \(U\) preserves a lattice and is real scalar.
It kills \(V\), so \(n_U\mid c\) by the intersection formula. In
particular its nonzero eigenvalue is at least \(n\).

Choose \(U\) minimizing \(n_U\) and write \(P=P_U,\ Q=1-P\).
Think of \(y\in R\) as two columns \(yP,yQ\), with ordinary Euclidean
column lengths. We will measure the first column of every element
and the second column of those with first column zero.

* If \(yP\ne0\), the rank-one positive element \(y(nP)y^\dagger\)
  has nonzero eigenvalue \(n\|yP\|^2\). Thus \(\|yP\|\ge1\).
* If \(yP=0\) and \(y\ne0\), then \(y^\dagger y=\|yQ\|^2 Q\),
  so \(\|yQ\|\ge\sqrt n\). If the second column space is
  one-dimensional over \(\mathbb R\), it is spanned by \(Q\).
  Then \(y=cQ\) and the previous intersection argument applied up
  to sign gives the stronger \(|c|\ge n\).

Use the metric
\[
                  (y,z)_R=\operatorname{Tr}(L_{y z^\dagger})
\]
on \(R_{\mathbb R}=R\otimes\mathbb R\). Its lattice covolume is
\(\sqrt{D(R)}\), since the integral adjoint has determinant \(\pm1\).
Here is the metric and dimension calculation. Via the addition isogeny,
for nonisogenous factors the algebra is a product of two elliptic
endomorphism algebras. Each is \(\mathbb Q\) or an imaginary quadratic
field, as follows also by acting by scalars on a rank-two lattice.
In a real column of dimension \(j=1\) or \(2\) the regular trace
metric is \(j\) times the ordinary metric. For isogenous factors the
algebra is \(M_2(F)\) for one such field \(F\). Each column has real
dimension \(j=2[F:\mathbb Q]\), by multiplication on the right by
one of the two rank-one idempotents. The regular trace is twice
the field trace of the matrix trace. The analytic representation
is conjugate via an isogeny to the usual matrix action with one
embedding of \(F\) on both coordinates. Thus the metric is again
\(j\) times the ordinary real Hilbert–Schmidt metric. In all cases
the two column spaces are orthogonal. This also proves positivity.

Right multiplication by \(P\) is rational, so its projected lattice
is discrete and full in the first column space. A basis of its kernel
in \(R\) extended by lifts of a projected basis gives the covolume as
the product of the two covolumes. A \(j\)-dimensional lattice of
ordinary minimum length at least \(s\) has covolume in the scaled
metric at least
\[
         \operatorname{vol}(B_j(1))(\sqrt j/2)^j\,s^j
\]
by disjoint balls modulo the lattice. For \(j=1,2,4\) the coefficients
are \(1,\pi/2,\pi^2/2\). The projected lattice therefore contributes
at least one. The kernel contributes at least \(n\) in dimension one
and at least \(n^{j/2}\ge n\) otherwise. This proves (2). \(\square\)

For two nonisogenous non-CM elliptic factors equality holds. The only
two elliptic lines are those factors, and the ring consists of pairs
of integers congruent modulo \(n\), by descent through addition.
Its discriminant is \(n^2\), as in the
[graph quotient calculation](HECKE_UNIFORM_KUMMER_EXPONENT.md#intersection-of-the-elliptic-factors).
For an elliptic square there are many lines. The minimum in (2) is
essential. A bound for an arbitrary short nonscalar symmetric element
would also allow nonsquare discriminant.

## From the lattice to the parameter line

For a Jacobian take a base point and compose the Abel–Jacobi map
with \(i^\dagger\). The resulting map \(C\to U\) has degree \(n_U\)
and does not factor through an isogeny of degree greater than one.
Indeed Abel–Jacobi identifies the integral first homologies, with the
intersection form giving the canonical polarization
[Milne, III §2, Theorem 2.5 and III §6, Proposition 6.1](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf).
The induced homology map is \(i^\dagger_*\), surjective as above.
The pullback on cohomology under Poincaré duality is its adjoint
\(i_*\), so the cup product of a symplectic basis pulls back with
multiplier \(n_U\), which is the mapping degree. In genus two degree
one is impossible. Conversely a pointed elliptic map induces a
surjective Jacobian homomorphism, and its dual has elliptic image.
Factoring the homomorphism by the identity component of its kernel
gives the primitive elliptic quotient. These constructions are defined
over the ground field when the curve, chosen point and initial map are.

**Proposition S3 (Intersections through degree \(N\)).** For a fixed
algebraic five-set, at most \(3N^4\) moving geometric points off the
set give a smooth genus-two curve admitting an elliptic map of
degree at most \(N\). There is no field degree condition here.

*Proof.* Take a binary quintic \(G(X,Z)\) with those roots. At a
parameter \([u:v]\) the sextic is \(G(X,Z)(vX-uZ)\). We use
[Shaska, Definition 2.1, §2.3, Theorem 5.5 and Corollary 5.6](https://arxiv.org/pdf/2608.16426#page=12),
version 1, for the equation \(F_n\) of the maximal degree-\(n\)
subcover locus on smooth curves. Here maximal means primitive with
respect to isogenies. This is the pullback of \(H_{n^2}\).
The Igusa invariants \(J_i\) have coefficient degrees \(i=2,4,6,10\).
Consequently the weighted degree \(w_n\) bounds the number of roots
on the entire parameter line, provided the restriction is nonzero.
No degree of a map from the line to coarse moduli needs to be divided out.

To check nonvanishing, extend the field to a number field containing
the five points and send one to infinity. By
[Ellenberg–Elsholtz–Hall–Kowalski, Theorem 9](https://arxiv.org/pdf/0804.2166#page=6)
only finitely many parameters in this infinite field give geometrically
nonsimple Jacobians. The transformed polynomial is a squarefree quartic.
A scalar twist does not affect geometric simplicity. Thus at least one
smooth parameter avoids every split locus. We need no estimate for
the finite set in that theorem.

The cited degree formula gives \(w_2=30\) and for \(n\ge3\)
\[
 w_n=n^2\prod_{p\mid n}(1-p^{-2})
  +12\sum_{k=1}^{n-1}
       \sum_{\substack{h^2\mid k(n-k)\\(h,n-2k)=1}}
         \psi\big(k(n-k)/h^2\big),\qquad
 \psi(m)=m\prod_{p\mid m}(1+1/p).
\]
Here \(x=n-2k\) in Corollary 5.6. For example \(w_3=8+12(3+3)=80\).
Dropping coprimality uses
\(\sum_{h^2\mid m}\psi(m/h^2)=\sigma_1(m)\), checked on prime powers
by grouping consecutive powers in pairs. Also
\(\sigma_1(ij)\le\sigma_1(i)\sigma_1(j)\) by the prime-power sums.
For real \(X\ge0\),
\[
 S(X)=\sum_{j\le X}\sigma_1(j)
     =\sum_{r\le X}r\lfloor X/r\rfloor\le X^2.
\]
Thus
\[
 \sum_{i+j\le N}\sigma_1(i)\sigma_1(j)
 \le\sum_{i\le N}\sigma_1(i)(N-i)^2
 =\int_0^N 2(N-x)S(x)\,dx\le N^4/6
\]
with positive indices. Sum over primitive degrees. For \(N\ge3\)
we get at most \(30+N^3+2N^4\le3N^4\), and \(N=1,2\) follow
directly. \(\square\)

*Proof of S1.* A rational five-set gives a binary quintic over
\(\mathbb Q\) up to scalar, even when individual points are not rational.
The Jacobian is defined over \(\mathbb Q(t)\). In the
[uniform endomorphism statement](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean)
of Alpöge, Anonymous and Claude take \(g=2\) and the **first** existential
conclusion of `UniformEndRings`, for `geometricGrp`. The `Order` bound
on `traceDiscr` is precisely \(D(R)\le(ad)^a\), since `HasEndRing`
identifies addition and composition and the trace uses left multiplication.
See the [source and bridge audit](UNIFORM_K3_BRAUER.md#the-import-and-the-existing-implication)
for project 01, Sutherland edition d4095ece. This imports the theorem
without a local replay. By S2 take \(N=\lfloor\sqrt{(ad)^a}\rfloor\)
in S3. Over \(K\) apply the same proof to \(K(t)\). Only the
nonvanishing argument uses a field splitting the five-set.

To enumerate without precomputed Humbert equations, for each
\(2\le n\le N\) use coprime binary forms \(P,Q\) of degree \(n\)
and a binary form \(W\) of degree \(2n-3\). Solve over the algebraic
closure in each parameter chart
\[
 P Q (P-Q)(P-\lambda Q)=G(X,Z)(vX-uZ) W^2,\qquad
 \lambda(\lambda-1)\operatorname{Res}(P,Q)G(u,v)\ne0.               \tag{3}
\]
Indeed translate a Weierstrass image to zero on the target. The
hyperelliptic involution acts by negation on the map, since each
hyperelliptic fibre is linearly equivalent to twice the base point.
On the quotient lines the map has degree \(n\). Normalize the elliptic
branches to \(0,1,\lambda,\infty\). The pulled-back quadratic extension
is nontrivial, since the elliptic map cannot factor through a rational
curve. The odd zero divisor is exactly the six branches, giving (3)
after absorbing a scalar square. Conversely the identity lifts the
line map to the elliptic curve, with the same degree. This argument
allows imprimitive maps as well. Invert the inequation by an auxiliary
variable and eliminate to the parameter. By S3 the projection is finite
and hence already closed. Factor the resulting univariate equations and
keep the required degrees, including the infinity chart. This proves
effectivity even though the arithmetic cutoff is enormous. \(\square\)

## A finite test for Long's eight targets

Use the [38 sextics, 52 rational single marks and eight targets](LONG_TWIST_OBSTRUCTIONS.md#isogeny-and-galois-data)
for \(E:y^2=x(x-120)(x+8)\). Remove a marked rational branch
\(r\) and replace it by \(u\ne r\) outside the remaining five.
By S1 there are at most \(156(ad)^{2a}\) marked exceptions of
degree at most \(d\) even for **arbitrary geometric factors**.
For one fixed isogeny class we can do much better.

**Theorem S4 (Geometric Long factors).** For \(u\in\mathbb P^1(\mathbb Q)\),
including infinity, the new Jacobian has a factor geometrically
isogenous to \(E\) exactly for the three marked changes below and
their reflections \((r,u)\mapsto(-r,-u)\). Use the coordinates of
[LT6](LONG_TWIST_OBSTRUCTIONS.md#results-and-the-parameter-obstruction),
so \(H=(x^2-1)(x^2-25)(5x^2+3)\) and
\(J=-7(x^2-1)(x^2-225)(x^2+125)\).

| Model | \(r\) | \(u\) | Optimal geometric degree to the isogeny class |
|---|---:|---:|---:|
| \(H\) | 1 | \(-19/9\) | 2 |
| \(J\) | 1 | \(-55\) | 2 |
| \(J\) | 15 | \(65/79\) | 3 |

The factor occurs with geometric multiplicity one. No choice of
scalar affects the geometric assertion. For rational maps, the
multipliers and explicit maps are those of LT6. There is no bound
on degrees of arbitrary compositions with isogenies.

### The two possible multiplicities

*Proof.* Write \(A\) for the new Jacobian. First,
\(\operatorname{End}^0_{\overline{\mathbb Q}}E=\mathbb Q\).
Here is a check needing only two good primes. The traces at 11 and
13 are \(-4,2\), respectively. Neither Frobenius has eigenvalues
with root-of-unity ratio, since the ratio plus its inverse would
be \(a_p^2/p-2\), a nonintegral rational. Thus every positive power
has the same two-dimensional centralizer on \(V_2 E\) as Frobenius.
Geometric endomorphisms are defined over a common finite extension
and hence commute with some power at each prime. Their algebra
tensored with \(\mathbb Q_2\) acts faithfully, by the homology
lattice description of complex torsion. If quadratic it would equal
both centralizers. The discriminants \(-28,-48\) give a split centralizer
for Frobenius at 11 and a field for Frobenius at 13, since \(-7\) is a square in \(\mathbb Q_2\)
and \(-3\) is not. This proves the assertion.

If \(E\) has geometric multiplicity one then
\(\operatorname{Hom}_{\overline{\mathbb Q}}(A,E)\) is free of rank
one. Galois acts by a sign character. Twisting the curve by that
character twists its Jacobian by the same sign, so a nonzero map
to \(E\) is now defined over \(\mathbb Q\). Indeed the hyperelliptic
involution acts by negation on divisor classes of degree zero.
There is a rational Weierstrass point for the pointed map.
[LT8](LONG_TWIST_OBSTRUCTIONS.md#a-uniform-obstruction-for-the-four-sextics)
therefore gives exactly the displayed possibilities. Conversely
LT6 provides the maps. Once multiplicity two is excluded, the
connected kernel of a quotient to the class is unique over the
algebraic closure, since it is the complementary nonisogenous
factor. Every map to the class factors through this primitive
quotient up to translation. The exhibited prime degrees are
therefore optimal even geometrically.

It remains to exclude \(A_{\overline{\mathbb Q}}\sim E^2\).
A rational trace test for a single factor alone would miss possible
Galois actions on two copies. We give a separate test.

### Five simultaneous avoidance conditions

Use exactly the monic full model \(g\) scaled to have largest rational
root 1 as in [LT8](LONG_TWIST_OBSTRUCTIONS.md#specialization-separates-unequal-labels),
with the scaled \(r,u\) in this paragraph. Write \(f=g/(x-r)\).
Let \(S\) consist of \(2,3,5\) and the primes of nonzero valuation
of the discriminant of \(g\). Outside \(S\) the fixed points are
integral with distinct reductions and \(E\) has good reduction.

If \(A\) becomes isogenous to \(E^2\), then \(u\) must avoid **all
five** fixed points modulo every prime outside \(S\). Indeed a
collision yields a nodal reduction with elliptic normalization,
after removing any scalar twist over a finite extension. In local
coordinates the other four factors are units. Extracting a square
root of their product in the completed local ring after unramified
extension and translating to the midpoint of the two colliding
roots gives \(XY=\text{unit}\cdot\pi^{2s}\), where \(\pi\) is a
uniformizer and \(s>0\) the valuation of their difference.
Resolution inserts a chain of rational curves between the two
branches of the node. Blowing up the singular point lowers the
exponent by two in the middle chart and leaves smooth outer charts.
The dual graph thus has first Betti number one, also after further
finite extension by the same calculation. By
[Dokchitser–Dokchitser–Morgan, Theorem 1.5 and (1.2)](https://arxiv.org/pdf/1809.10208v2#page=2)
the prime-to-residue-characteristic rational Tate module has a
Frobenius eigenvalue of absolute value 1 from this graph. Over a
field of isogeny every eigenvalue would have absolute value
\(\sqrt q>1\) for residue size \(q\), by
[Milne, II Theorem 1.1 and III Theorem 11.1](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf).
This rules out a collision at any depth.

Each five-set has a rational root \(b\) and a quadratic pair.
After the change \(z=1/(x-b)\) the pair is
\(a\pm c\sqrt d\). By the
[one-pair unit calculation of LT8](LONG_TWIST_OBSTRUCTIONS.md#certifying-the-unit-equations),
\(y=(1/(u-b)-a)/c\) must be \(S\)-integral with \(y^2-d\) an
\(S\)-unit. Indeed \(1/(u-b)\) is integral outside \(S\) by avoidance
of \(b\), and both differences from the pair are units there.
The checker verifies the denominators and that \(c\) is a unit.
Use the complete one-pair list, recover \(u\) allowing infinity,
and require \(l^5 f(k/l)\) to be an \(S\)-unit on primitive
coordinates \([k:l]\), with homogeneous evaluation at \(l=0\).
This last test imposes the other two avoidances and requires no
restriction on prime divisors of \(l\). Remove the old point.
There are 279 possibilities over the 26 positive marks, including
26 infinities. Reflection handles negative marks.

### Detecting a geometric square

The evaluation map gives a Galois-equivariant isomorphism
\[
 V_\ell E\otimes_{\mathbb Q_\ell}
   \big(\operatorname{Hom}_{\overline{\mathbb Q}}(E,A)\otimes\mathbb Q_\ell\big)
        \longrightarrow V_\ell A
\]
under the square hypothesis. This follows by composing with a
geometric isogeny to \(E^2\) and using the non-CM calculation.
Galois acts on the integral rank-two Hom lattice through a finite
group. For an arithmetic Frobenius lift its trace and determinant
\((s,e)\) there must belong to
\[
               \{(-2,1),(-1,1),(0,1),(1,1),(2,1),(0,-1)\}.
\]
Indeed the eigenvalues are roots of unity and the characteristic
polynomial is integral. At a good prime \(p\ne\ell\), multiplying
the two pairs of eigenvalues shows that the total trace \(T\)
and second elementary symmetric function \(D\) must satisfy
\[
           (T,D)=\big(s a_p(E),\ p(s^2-2e)+e a_p(E)^2\big).          \tag{4}
\]
Any sign twist is absorbed by replacing \(s\) by \(-s\). We may
therefore take a convenient local scalar. For an infinite residue
use the quintic reduction and send a nonbranch residue to infinity
to count on a sextic. Use only smooth reductions.

The [square checker](verify_long_specialization_sieve.py) computes
\(T=p+1-\#C(\mathbb F_p)\) and
\(2D=T^2-(p^2+1-\#C(\mathbb F_{p^2}))\) by the two character sums
in the original Long checker. In increasing order the first
exclusions by (4) are as follows.

| \(p\) | 7 | 11 | 13 | 17 | 19 | 23 |
|---|---:|---:|---:|---:|---:|---:|
| Excluded | 135 | 56 | 72 | 11 | 3 | 2 |

This accounts for all 279 possibilities. As a positive control
the original branch passes the unit and trace tests at every
mark. This proves S4. \(\square\)

## Replay and scope

Run from the repository root with SageMath 10.9.

~~~sh
sage -python research/arithmetic/verify_long_twist_obstructions.py
sage -python research/arithmetic/verify_long_even_and_sextics.py
sage -python research/arithmetic/verify_long_branch_units.py
sage -python research/arithmetic/verify_long_specialization_sieve.py
~~~

These are internal proofs and local replays. The Long calculation
uses the unit bounds in LT8 and does not use (1). Review should
check the regular metric factors, the degree formula import, the
unit enumeration, the graph after base change and the finite
Galois action in (4). No independent replay, local formalization,
external review or priority claim is made. S4 concerns a specified
geometric isogeny class and rational replacements. It does not
classify all nonsimple fibres of those pencils or decide how often
a quadratic twist has rank at least six.
