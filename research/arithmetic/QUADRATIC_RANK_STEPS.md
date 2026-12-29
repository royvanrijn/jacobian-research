# Rank growth under rational quadratic base change

For \(E:Y^2=F(X)\) over \(\mathbb Q\) write \(E^{(h)}:hY^2=F(X)\).
Use smooth projective curves, and count branch points geometrically,
including infinity. Consider the following two starting twists.

| | \(F(X)\) | \(h(t)\) | Initial rank \(g\) |
|---|---|---|---:|
| Sextic | \(X^3+1\) | \(t^6+1\) | 2 |
| Long | \(X(X-120)(X+8)\) | \(D=-2(3t^2+1)(5t^2+3)(4t^2-t+1)(4t^2+t+1)\) | 3 |

**Every first quadratic step from the sextic preserves rank two.**
[QR6](#the-sextic-admits-no-first-gain) proves this by descent to
a fixed quartic and reduction of the new branch pair at 5. For Long
a first gain with a rational parameter remains open. Any such gain
requires a map of **even degree at least ten**.
[QR7](#how-large-must-a-new-map-for-long-be) and
[QR8](#no-degree-six-map-for-long) handle low degrees.
[QR9](#no-odd-degree-map-for-long) excludes all odd degrees.
[QR10](#degree-eight-for-long) shows that every degree-eight map
factors through degree four and that its parameter conic has no
real points.

**Theorem QR1 (One quadratic step).**
Let \(q\) be any rational binary quadratic with two distinct roots,
with any nonzero rational multiplier. Over
\(\mathbb Q(t)(\sqrt{q(t,1)})\) the rank of \(E^{(h)}\) is at most
**three** in the sextic row and **five** in the Long row.
This includes nonsplit conics. For a strict increase the two roots
of \(q\) must coincide on reduction at 5 and 7 respectively, using
primitive local coefficients in the displayed coordinates.

**Theorem QR2 (Power substitutions).**
For the sextic row, replacing \(t\) by \(c z^m\) with
\(c\in\mathbb Q^\times\) and **any** integer \(m\ge1\) leaves the
rank over \(\mathbb Q(z)\) exactly two. This includes every depth
of iterated squaring.

For both rows [QR4](#looking-for-a-single-gain) excludes even a
single gain on a split conic up to branch coefficient height 128.
[QR5](#all-even-quadratics-for-long) also excludes all even split
steps for Long.

The main issue in QR1 is a bad fibre that survives tests at good
reduction. If the moving pair collapses away from the old branches,
a scalar twist of the old curve reappears as the normalization.
Its elliptic factors pass a test allowing both signs automatically.
The missing information is the difference of the
two points glued at the node. We recover the degree of the remaining
elliptic quotient from the order of this difference away from the
residue characteristic.

## What the quadratic step contributes

A geometrically connected degree-two cover of the line by a genus-zero
curve has exactly two branch points by Riemann–Hurwitz. Up to squares
this gives precisely the binary quadratics above. The conic must have
a rational point to give a rational function field over \(\mathbb Q\).
Write \(C_b:y^2=b(t)\) for the normalized double cover and
\(m_E(b)=\operatorname{rk}\operatorname{Hom}_{\mathbb Q}(J(C_b),E)\)
for geometrically nonconstant squareclasses. Then
\[
 \operatorname{rk} E^{(h)}(\mathbb Q(t)(\sqrt q))
       =m_E(h)+m_E(hq).                                           \tag{1}
\]
Indeed the two signs after tensoring with \(\mathbb Q\) give the old
group and the group for \(hq\), by multiplying the second coordinate
of the latter by \(\sqrt q\). Clear denominators and kill a torsion
error to get actual eigenpoints. Untwisting over \(C_b\) gives maps to
\(E\) odd under the deck involution \(\iota\). Passing to degree-zero
divisors kills only constant two-torsion. Conversely the map
\(P\mapsto[P-\iota P]\) realizes twice every homomorphism since
\(P+\iota P\) is a fibre. Thus no rational branch is required.
Rational endomorphisms of \(E\) are integers by their action on
the rational differential and the integral period lattice. By
complete reducibility \(m_E\) is the multiplicity up to rational
isogeny and is at most the genus.

Compare [Rubin–Silverberg, Lemma 2.1 and Corollaries 2.2, 2.6](sources/rubin-silverberg-rank-frequencies-quadratic-twists.pdf#page=2)
and [Long, §3 and Proposition 2](sources/long-quadratic-twists-2612.01930v1.pdf#page=4).
For Long, \(J(C_D)\sim_{\mathbb Q}E^3\). His rank-five construction
uses a further **genus-one** cover, branched at four points of this
line. [LT2](LONG_TWIST_OBSTRUCTIONS.md#the-genus-three-curve-and-quadratic-base-changes)
also concerns four branch points. Here the branch count is two.
In the sextic row the maps
\[
 (t,y)\longmapsto(t^2,y),\qquad (t,y)\longmapsto(t^{-2},y/t^3)
\]
pull \(dX/Y\) back to \(2t\,dt/y,-2\,dt/y\), giving the full two.

Neither \(h\) has a rational root. Hence a common branch with \(q\)
removes a whole quadratic and gives genus \(g-1\) for \(C_{hq}\).
Otherwise \(C_{hq}\) has genus \(g+1\). To prove the rank ceilings
it suffices to exclude a subvariety \(B\sim_{\mathbb Q}E^g\) in
\(J=J(C_{hq})\) in this latter case.

## Reduction with distinct new branches

At an odd prime of good reduction of both \(E\) and \(C_h\) used
below, make \(q\) primitive locally. A discarded scalar of odd
valuation can be handled by adjoining \(\sqrt p\), a totally ramified
extension with unchanged residue field, and rescaling \(y\).
Retain the unit, which gives either sign in the Frobenius test.
When the two reduced roots of \(q\) are distinct, the product has
at most double roots. Its normalization in the special fibre is
obtained by removing the square of the common factor. Each double
root yields one node if the generic branches were disjoint. Common
pairs already cancelled in characteristic zero are simply absent.

Here and below the binary equation defines a proper flat double
cover of the projective line, locally free of rank two. At a node,
over a strict henselization, isolate the two nearby roots as a monic
quadratic by Hensel factorization and absorb a square root of the
remaining unit. Completing the square gives \(uv=\pi^e\) up to a
unit, for a uniformizer \(\pi\) and \(e\ge1\) since the generic
branches are distinct. Resolving inserts only a chain of rational
curves of multiplicity one. Indeed blowing up the singular point
gives regular outer charts and replaces \(e\) by \(e-2\) in the
middle chart for \(e\ge2\), with no node there for \(e=2\).
Use [Bosch–Lütkebohmert–Raynaud, §9.5 Theorem 4(b) and §9.2 Example 8](sources/bosch-lutkebohmert-raynaud-neron-models-jacobian-excerpt.pdf)
on this regular model with perfect residue field and reduced fibre.
The Néron identity component in the special fibre is an extension of
the Jacobian of the normalization by a torus, one geometric loop
per node. A chain does not change the gluing of a multidegree-zero
line bundle, since its restrictions to the inserted lines are trivial.

In particular \(s\) copies of \(E\) in the generic Jacobian force
\(s\) copies of the reduction of \(E\) in the Jacobian of the
normalization over the residue field. Take maps from and back to
\(E^s\) whose composite is a nonzero integer multiplication by
complete reducibility and clearing denominators. Extend by the
Néron mapping property and reduce. The return map kills the torus
since there are no nonconstant maps from a rational curve to an
abelian variety. The composite remains an isogeny. We use
[Milne, I Proposition 10.1, I §17, III Proposition 6.1 and IV §3](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf)
for complements, Jacobian maps and reduction.

### A small matrix test

For a smooth binary model \(y^2=f(t)\) of genus \(r<p\) over
\(\mathbb F_p\), of binary degree \(2r+2\), set
\[
 M(f)_{ij}=[t^{pi-j}] f(t)^{(p-1)/2},\qquad 1\le i,j\le r.
\]
The Frobenius polynomial modulo \(p\) equals
\(Z^r\det(ZI-M(f))\). To check this directly, the trace at \(p^k\)
modulo \(p\) is the sum of coefficients of \(f^{(p^k-1)/2}\) in
degrees \(i(p^k-1)\) for \(1\le i\le r\). This follows by summing
the quadratic character on the affine line, with the top coefficient
cancelled by the term at infinity, using
[Milne, III Theorem 11.1](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf#page=124).
Factor the power into \(k\) Frobenius translates of \(f^{(p-1)/2}\).
The selected exponents \(e_j\) before translation have
\(\sum_{j=0}^{k-1}p^j e_j=i(p^k-1)\). Starting with \(i_0=i\),
one has \(e_j=p i_{j+1}-i_j\) with integral carries by successive
division and \(i_k=i\). The bounds \(0\le e_j\le(r+1)(p-1)\)
keep the carries in \(1,\ldots,r\). Conversely each such cyclic
sequence contributes once. This gives \(\operatorname{Tr}(M^k)\).
Newton identities through \(r\) suffice since \(p>r\), and the
remaining coefficients vanish modulo \(p\) by reciprocity from
the Weil pairing (the roots pair as \(\alpha,p/\alpha\)).

If \(a=a_p(E)\ne0\bmod p\) then \(s\) copies require multiplicity
at least \(s\) at \(Z=a\) in the matrix polynomial. A scalar
nonsquare negates the matrix. If \(a=0\bmod p\) then even one
copy forces \(\det M=0\), since the elliptic factor contributes
\(Z^2\) and the complementary polynomial contributes at least
\(Z^{r-1}\) by the same pairing.

### A uniform test at the supersingular prime

In the two rows we have respectively
\[
 (p,\bar h,a_p)=(5,t^6+1,0),\qquad(7,3t^8+1,0).
\]
In fact whenever \(\bar h=A t^{p+1}+1\), \(A\ne0\), put
\(m=(p-1)/2,\ r=m+1\). For any binary quadratic \(q\) with distinct
roots over the residue algebraic closure, \(M(\bar h q)\) is
invertible. Its \(i,j\) entry is
\[
 \binom m{i-1}A^{i-1}[t^{p+1-i-j}]q^m
\]
since the possible exponents in \(q^m\) range from 0 to \(p-1\).
Removing the nonzero row multipliers gives the matrix on degree-\(m\)
binary forms of
\[
 (U,V)\longmapsto[X^{p-1}Z^{p-1}]q^m UV
\]
in increasing \(X\)-degree. This coefficient on total degree
\(2p-2\) is invariant under shears, since
\(\binom j{p-1}=0\bmod p\) for \(p\le j\le 2p-2\).
Diagonals scale it and swapping variables preserves it. Change
coordinates to \(q=XZ\) up to scalar, where the matrix is anti-diagonal
with nonzero entries.

Even if \(\bar h q=d^2 f\) with a nonconstant common factor \(d\),
invertibility passes to the smaller matrix \(M(f)\). On polynomials
of degree below the indicated genus the matrix operation is to
multiply by the half-power and extract coefficients in degrees
\(pi-1\) as coefficients in degrees \(i-1\). On input \(dU\)
the extra factor becomes \(d^p=d(t^p)\), so the output is
\(d M(f)U\) in polynomial notation. There is no truncation by the
degree bounds. Thus the normalization cannot have an \(E\) factor.
This proves the necessary collision in QR1, also for removable pairs.

### Forcing one node at two further primes

Return to disjoint generic branches and suppose \(B\) exists. At
each of the following primes \(h\) stays squarefree with no root
on the residue projective line. For each distinct reduced pair, take the
monic affine representative of degree one or two. Of the \(p^2\)
possibilities, \(g+1\) share a full quadratic with \(\bar h\).
The normalization then has genus \(g-1\), too small. For the rest
the columns count the larger of the two multiplicities at \(a,-a\)
in the matrix polynomial of size \(g+1\).

| Row | \(p\) | \(a_p\) | Shared | 0 | 1 | 2 | \(\ge3\) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Long | 11 | −4 | 4 | 39 | 60 | 18 | 0 |
| Long | 71 | 8 | 4 | 4845 | 186 | 6 | 0 |
| Sextic | 19 | 8 | 3 | 328 | 30 | 0 | 0 |
| Sextic | 127 | 20 | 3 | 15766 | 360 | 0 | 0 |

The [checker](verify_quadratic_rank_steps.py) evaluates every entry.
There is no multiplicity \(g\) or larger. Thus at both primes of
each row the reduced \(q\) is a scalar times a square of a linear
form. Its double point \(c\) is rational, hence off \(\bar h\).
We have exactly one node before regular resolution, with normalization
\(X\) a scalar twist of the old curve over the residue field.

## The elliptic quotient and the node

**Lemma QR3 (A complementary elliptic curve at one node).**
Let a Jacobian \(J\) of dimension \(g+1\) over \(\mathbb Q\) contain
\(B\sim_{\mathbb Q}E^g\) of dimension \(g\). Let \(i:L\hookrightarrow J\)
be the complementary elliptic curve for the principal polarization,
and \(n\) the degree of the restricted polarizing line bundle on \(L\).
Suppose \(E\) has good reduction at \(p\) and, possibly after totally
ramified extension, the curve has the one-node reduction just described,
with smooth normalization \(X\) of genus \(g\). Let \(P,Q\) be the two
geometric points over the node and \(d\) the order of \([P-Q]\) in
\(J(X)\). With \(n_{p'}\) denoting the prime-to-\(p\) part,
\[
                 n_{p'}\mid d,\qquad d\mid n,\qquad
                 n_{p'}\mid p+1-\epsilon a_p(E),                 \tag{2}
\]
where \(\epsilon=1\) for split branches of the node and \(-1\)
otherwise. The degree \(n\) is also that of the geometric map from
the generic curve to \(L\) induced by \(i^\dagger\).

*Proof.* Write \(\pi=i^\dagger:J\to L\) for the adjoint, using
the canonical principal polarizations. Then \(\pi i=[n]\) and
\(\ker\pi=B\). Indeed take \(L\) as the identity component of the
orthogonal complement of \(B\), as in Milne I Proposition 10.1.
Symmetry kills \(B\) under \(\pi\). On complex homology the
sublattice for an embedded elliptic curve is primitive, so every
integral functional on it extends to the ambient lattice. Unimodularity
makes the adjoint surjective on lattices, hence its kernel is connected.
The alternating form on the sublattice is \(n\) times the elliptic
form. In particular \(i(L[n])=B\cap i(L)\). Composing a pointed
Abel–Jacobi map with \(\pi\) gives a curve map with pushforward
\(\pi\) and pullback \(i\), by adjunction for the intersection
pairings. Its degree follows from push-pull. A different geometric
base point translates this map.

Work over the local extension in the hypothesis. By the normalization
sequence the special identity component \(G\) of \(J\) fits into
\[
             1\longrightarrow T\longrightarrow G
                \longrightarrow J(X)\longrightarrow 0
\]
with a one-dimensional torus \(T\). Over the residue algebraic
closure, \(G\) parametrizes degree-zero line bundles on \(X\) with
an identification of their fibres at \(P,Q\). Thus the associated
line bundle on \(J(X)\) is the ratio of the two restrictions of
the universal bundle. It lies in \(\operatorname{Pic}^0\) since
the two restrictions are algebraically equivalent. Its pullback
under Abel–Jacobi is \(\mathcal O_X(P-Q)\) up to sign, by restricting
the diagonal divisor on \(X\times X\) and cancelling the base-point
normalization. This gives order exactly \(d\) by
[Milne, III §6 and Lemma 9.3](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf#page=120).
In particular a nowhere vanishing function on \(G\) transforming by
the \(k\)-th power under \(T\) exists precisely if \(d\mid k\).
In local trivializations such a function is a unit times the
\(k\)-th power of the fibre coordinate, giving exactly a trivialization
of the corresponding tensor power.

Reduce \(\rho=i\pi\) on \(G\). The map \([n]-\rho\) factors through
\(B\) since \(\pi([n]-\rho)=0\). This abelian variety has
good reduction by [Milne, IV Corollary 3.6](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf#page=148)
applied to \(B\sim E^g\). Thus \(\bar\rho\) restricts to \([n]\)
on \(T\). Its image lies in \(T\), since it factors through the
one-dimensional special identity component of \(L\) and already
covers \(T\). More explicitly the connected image closure has
dimension at most one and contains \(T\). Choosing a geometric
coordinate on \(T\), this gives a function of weight \(n\) on \(G\),
so \(d\mid n\).

For every \(\ell\ne p\), lift \(T[\ell^j]\) to the generic
\(J[\ell^j]\) over the strict henselian local ring. Each point has
a unique lift reducing to it because multiplication by \(\ell^j\)
is étale on the smooth Néron model. These lifts are compatible
in \(j\), with Frobenius acting by \(\epsilon p\), since swapping
\(P,Q\) inverts the gluing coordinate. They give a line in
\(T_\ell J\) on which \(\rho\) acts by \(n\) by the same uniqueness.
It is contained in \(T_\ell L\) via \(i\), since \(n\) times it is
there and \(T_\ell(J/L)\) is torsion-free. At level \(\ell^j\)
a lifted generator has exact order \(\ell^j\) by reduction.

Now take \(\ell^j\mid n\). The lifted generator lies in \(B\) by
the intersection formula. Every weight-\(d\) unit on \(G\) is
constant on the special image of \(B\) by properness. Comparing its
values at the reduced generator and the identity gives \(\ell^j\mid d\).
Also \(Z^2-a_p Z+p\) kills Frobenius on \(T_\ell B\), by the
rational Tate-module isomorphism with \(E^g\) and torsion-freeness.
The same polynomial kills the generator in \(B[\ell^j]\).
Substituting \(\epsilon p\) gives
\(\ell^j\mid p(p+1-\epsilon a_p)\), proving (2). \(\square\)

## The two degree tests

For Long, at 11 we obtain \(n_{11'}\mid16\) or \(n_{11'}\mid8\).
At 71 the possibilities divide 64 or 80, so \(11\nmid n\).
Hence \(n\mid16\). At 71 **none** of the 72 possible collision
centres has \(16[P-Q]=0\). This excludes \(B\).

For the sextic, at 19 the prime-to-19 part divides 12 or 28, and
at 127 the prime-to-127 part divides 108 or 148. Neither exceptional
prime can occur by the other test. The four gcds divide 12.
At 19 the only centres with \(12[P-Q]=0\) are \(0,\infty\),
both giving order three. Thus (2) forces **\(n=3\)**.

Here is the finite test for these orders. The scalar twist does not
matter geometrically. Use a coordinate \(w=t-c\), or \(w=1/t\)
with the binary form reversed at infinity. Normalize the resulting
polynomial \(H(w)\) by its nonzero constant term, and let
\(y^2=H(w)\) with \(y(0)=1\) at \(P\). The opposite point is \(Q\).
For \(N\ge g+1\) a function with poles of order at most \(N\)
at this pair and no others is
\[
       (A(w)+B(w)y)/w^N,\qquad
       \deg A\le N,\quad\deg B\le N-g-1 .
\]
Indeed multiplication by \(w^N\) gives a regular function on the
smooth affine curve, and at the two infinities use its even and odd
parts separately. The difference is killed by \(N\) precisely if
a nonzero such numerator vanishes to order \(2N\) at \(P\), by
degree of a principal divisor. Eliminate \(A\) using orders zero
through \(N\). This is rank less than \(N-g\) for
\[
   \big([w^{i-j}]\sqrt H\big)_{N+1\le i<2N,\ 0\le j<N-g}.
\]
The square root is a formal series modulo \(w^{2N}\) over the
prime field. The checker uses \(N=16\) at 71 and \(12,3,4\)
at 19. For the positive control \(y-1\) has order six at \(w=0\)
for \(H=1+w^6\), yielding the function \((y-1)/w^3\).

### Excluding the residual cubic for the sextic

Invert \(t\) if necessary so the new pair reduces to \(0,0\) at 19.
Over the algebraic closure, point the degree-three map to \(L\)
at a Weierstrass point. It is then odd, and on the two lines it
induces a degree-three pencil. The eight branches are exactly the
odd-multiplicity points in the four fibres over \(L[2]\), by pullback
of the quadratic function field. Indeed the pulled-back square root
is anti-invariant and generates the source double cover. Each fibre
has one or three such points, so two fibres consist of three distinct
branches each and the other two have one odd point each, called the
singles. This pattern is Galois stable. Changing the geometric
Weierstrass base point translates by a two-torsion point, which
only permutes the four target values.

The old roots form a pair \(\{i,-i\}\), \(i^2=-1\), and the
transitive four-set of primitive twelfth roots. Thus the singles
are either the new pair or the old pair. The four-set must meet
each triple in two points, since it is transitive, cannot fit in one
triple and the two triples are permuted as a set.

* Suppose the singles are new. Each triple contains one of \(i,-i\)
  and two primitive roots by transitivity. Over \(\mathbb Q(i)\)
  the latter split into the two irreducible quadratics
  \(t^2\pm it-1\), with discriminant 3. Thus the pencil is generated
  by \(P=(t-i)(t^2\pm it-1)\) and its conjugate \(Q\).
  The plus choice gives \(t^3+i,t^3-i\), whose only ramified
  fibres have singles at zero and infinity, impossible.
  For the minus choice
  \[
                 P'Q-PQ'=4i(t^4+t^2/2+1).
  \]
  The generators remain coprime at 19 since the six old roots
  remain distinct. Both fibres of the singles reduce to the fibre
  through zero. Each has a repeated root (possibly the single
  itself). Their repeated roots must reduce to the same point,
  since a nonzero cubic cannot have two distinct multiple roots.
  In fact the two distinct characteristic-zero ramification points
  then give a double zero of the reduced homogeneous Wronskian.
  This is impossible since the displayed quartic is squarefree
  modulo 19 and has no root at infinity.
* Suppose the singles are \(i,-i\). By transitivity each triple
  now contains two primitive roots and one new root. Reducing
  generators given by the two triples gives \(tU,tV\) in the affine
  chart with \(U,V\) coprime monic quadratics on the four primitive
  roots. They stay linearly independent after reduction. For each
  single \(s=\pm i\), the limiting fibre through \(s\) is \(tW_s\)
  with \(W_s\) in the pencil of \(U,V\), vanishing at \(s\).
  This follows by taking the combination given by evaluation at
  \(s\), where neither generator vanishes. It must still be a
  linear factor at \(s\) times a square of a linear form, since
  the generic fibre has that form. As \(s\ne0\), the factor at zero
  must occur twice. Thus both \(W_i,W_{-i}\) vanish at zero.
  Coprimality makes these the same projective member, which would
  have three distinct roots \(0,i,-i\).

All reductions of geometric points here are at one fixed place over
19 and all fibres are binary forms, so the argument includes poles.
This finishes QR1. \(\square\)

## Why the power tower stops

[Ulmer, Theorem 3.2](https://arxiv.org/pdf/math/0609716#page=6)
bounds the multiplicity of a fixed abelian variety in Fermat Jacobians
in characteristic zero. The curve below is dominated geometrically
by a Fermat curve, using \(v^{6m}=1+z^{6m}\) and \(y=v^{3m}\).
We give the precise calculation for this target.

Put \(N=6m\). Over \(\mathbb C\) absorb \(c\) by scaling \(z\).
On \(y^2=1+z^N\) let \(R(z,y)=(\zeta_N z,y)\) with
\(\zeta_N=\exp(2\pi i/N)\). The differentials
\(z^{j-1}dz/y\), \(1\le j<N/2\), form a basis, with eigenvalues
\(\zeta_N^j\). Let \(\omega\) come by pullback of \(dX/Y\) on
\(E:Y^2=X^3+1\). Its periods, divided by one fixed nonzero
elliptic period, belong to \(K=\mathbb Q(\zeta_3)\). Indeed the
elliptic lattice is stable under \(\zeta_3\) by the automorphism
\(X\mapsto\zeta_3X\), so its rational span is one-dimensional over \(K\).

For every cycle \(\gamma\) take the finite Fourier sums
\[
           \sum_{k=0}^{N-1}\zeta_N^{-jk}\int_{R^k\gamma}\omega .
\]
They vanish for \(N/2\le j<N\). For any occurring exponent \(j\)
some sum is nonzero, since it is \(N\) times a period of the nonzero
eigencomponent and a holomorphic differential with zero periods
has a global holomorphic primitive. After period normalization,
conjugation over \(K\) therefore forces the orbit of \(j\) under
units \(a\bmod N\) with \(a\equiv1\bmod3\) to stay in the lower half.

Let \(d\) be the order of \(\zeta_N^j\). If \(3\nmid d\) one can
send the character to its inverse by the Chinese remainder theorem.
Otherwise the orbit corresponds to all units modulo \(d\) in one
residue class modulo three, by lifting units prime power by prime
power. The class of 2 contains \(d-1\), so only the class of 1
can work. For every \(3\mid d,\ d>6\) there is a unit less than
\(d/2\) congruent to 2 modulo three. Take 2 for odd \(d\),
\(d/2-1\) if \(12\mid d\), and \(3k-4\) for \(d=6k\) with
\(k\ge3\) odd. In the last case the candidate is odd and prime to
both \(3\) and \(k\). Its negative in each case excludes the class
of 1. Only \(d=3,6\) remain, giving \(j=2m,m\).

Undoing the scaling, the original rational maps pulled back along
\(t=c z^m\) realize both lines. All rational pullbacks have rational
coefficients in the unscaled monomial basis, and the differential
map is additive with kernel just constants, hence torsion for odd
maps. This proves QR2 over \(\mathbb Q(z)\). \(\square\)

## Looking for a single gain

**Proposition QR4 (Bounded branch pairs).**
Write \(q=\delta(at^2+bt+c)\) in affine notation with primitive
integer triple \((a,b,c)\), and let \(H_q=\max(|a|,|b|,|c|)\).
For \(H_q\le128\) there is **no rank gain with a rational parameter**
in either row, allowing every \(\delta\in\mathbb Q^\times\).
Even without requiring a rational parameter the only gains, up to
\(t\mapsto-t\) and square scalars, are in the Long row for
\[
             -(16t^2+7),\qquad -(79t^2+10t+23).
\]
Both conics have no real points.

*Proof.* Take \(a,b\ge0\) using an overall sign and reflection, since
both \(h\) are even. For \(a=0\) this can repeat a representative,
which is harmless. Require nonzero discriminant divisible by the
collision prime \(p_0\) of QR1. If \(p_0\nmid a\) this fixes
\(c\bmod p_0\), otherwise it requires \(p_0\mid b\). Of the
primitive triples in the indicated box 687636 and 499019 respectively
pass these loops, counting repetitions. For the sextic use
\(19,31,37,43,61,67,73\), and for Long use
\(11,29,37,41,43,47,53\) and all primes from 59 through 131.
Skip a test prime when the reduced pair is a double point. Otherwise
apply the matrix test on the normalization, allowing either sign.
These necessary conditions leave no triple in the sextic row and
only \((16,0,7),(79,10,23)\) in the Long row.

For \(u=(t-1)/(3t+1)\), multiplication by \((3t+1)^8\) takes
\(D(u)\) to \(256D(t)\), and multiplication by \((3t+1)^2\)
takes \(16u^2+7\) to \(79t^2+10t+23\). Thus the first case
suffices. For \(f(t)=D(t)\,(16t^2+7)\), both \(C_f\) and \(E\)
have good reduction outside \(2,3,5,7,13\) by their discriminants.
An odd valuation of \(\delta\) outside this set is impossible.
Indeed inertia acts trivially on prime-to-residue-characteristic
Tate modules at good reduction, and the deck involution acts by
\(-1\) on the Jacobian. Thus on twisting by such a \(\delta\)
some inertia element acts by \(-1\) everywhere on the source
and trivially on the target, excluding any nonzero homomorphism.
For the 64 signed squarefree products on that support, test the
matrix polynomial at \((\delta/p)a_p\) at all primes from 17
through 89. Only \(-1\) survives.

There really is an extra map. Put
\[
 x=\frac{1+5t^2}{1+t^2},\quad H=(x^2-1)(x^2-25)(5x^2+3),\quad
 B=-(x-1)(x-5),\quad A=-(x-1)(9x+19).
\]
Then \(H=D(t)(16t/(1+t^2)^3)^2\), \(B=(4t/(1+t^2))^2\) and
\(A/B=-(16t^2+7)\). The reflected map of Long §3 satisfies
\[
 R=\frac{-80(x+3)^2}{(x+1)(x-5)},\quad
 S=\frac{-160(x+3)}{(x+1)^2(x-5)^2},\qquad
 F(R)=HA\left(\frac{S}{x-1}\right)^2 .
\]
This nonconstant point in the complementary twist is independent
of the three old sections by (1). The required negative sign makes
each binary form strictly negative on real projective points. \(\square\)

### All even quadratics for Long

**Corollary QR5 (Even quadratic covers).**
In the Long row every \(q=at^2+c\) with \(ac\ne0\) gives rank
three except the class \(-(16t^2+7)\), which gives rank four.
Thus the rank stays three for all even quadratics with a rational
parameter, at every coefficient height.

*Proof.* Use the same \(x,H,B\) as in QR4. The class \(q\)
descends to
\[
          M=(5-x)\big(a(x-1)+c(5-x)\big).
\]
Indeed \(t^2=(x-1)/(5-x)\), so this differs from \(q\) by a square.
The roots of \(M\) are 5 and a point \(\lambda\ne1,5\), allowing
infinity. If \(\lambda\) is another branch of \(H\), the two
branches of \(q\) lie on \(D\) and stay distinct at 7 by the good
reduction of \(D\). QR1 applies. Otherwise the gain is the sum of
the contributions of \(HM,HMB\) over \(\mathbb Q(x)\) by (1)
applied to the \(B\) cover. These replace 5 and 1 respectively
in the full sextic \(H\) by \(\lambda\).

Apply the [LT8 classification](LONG_TWIST_OBSTRUCTIONS.md#a-uniform-obstruction-for-the-four-sextics)
with its [marked rows and multipliers](LONG_TWIST_OBSTRUCTIONS.md#results-and-the-parameter-obstruction).
The second full model there has nonrational branches over
\(\mathbb Q(\sqrt{-5})\), whereas those of \(H\) are over
\(\mathbb Q(\sqrt{-15})\). The only rational projectivities of
the branch set of \(H\) are \(x\mapsto\pm x\). Indeed the rational
four-set has cross ratio \(4/9\) in the order \(1,-1,5,-5\),
with six distinct transforms, so its group consists of the identity
and the three double transpositions \( -x,5/x,-5/x\).
Only the identity and reflection preserve the nonrational pair.
Consequently replacement of 5 gives nothing, and replacement of 1
requires \(MB=A\) up to a square with the notation of QR4.
This is exactly \(q=-(16t^2+7)\) up to squares on the \(t\)-line,
with contribution one by LT8. \(\square\)

## The sextic admits no first gain

**Theorem QR6 (All quadratic steps from the sextic).**
For \(E:Y^2=X^3+1\), every binary quadratic \(q\) over \(\mathbb Q\)
with distinct geometric roots gives
\[
 \operatorname{rk} E^{(t^6+1)}\big(\mathbb Q(t)(\sqrt{q(t,1)})\big)=2 .
\]
This includes every scalar, linear affine representatives and conics
without a rational point. Hence every degree-two rational substitution
preserves the two original independent sections and adds no rank.

The key is to lift the **branch pair** to a fixed quartic of rank
zero. Reduction at 5 then detects the class of the pair on that
quartic. This forces an involution even though no symmetry of the
proposed cover was assumed.

### Labels and the inert prime

Suppose there is a gain. By (1) and the collision at 5 in QR1
we have a nonzero elliptic quotient of the Jacobian of
\[
 C:y^2=hq,\qquad h=t^6+1=(t^2+1)F(t),\qquad F=t^4-t^2+1 .
\]
The two new roots \(u,v\) are disjoint from the old ones. Indeed
any common root would give the factor \(t^2+1\), separable modulo 5.
Take the quotient \(\pi:J(C)\to U\) with connected kernel obtained
by dividing out the identity component of the original kernel.
Then \(U\) is rationally isogenous to \(E\).

Every such \(U\) has precisely one rational nonzero point \(T\)
of order two and its other two labels \(R,S\) are conjugate over
a quadratic field of discriminant squareclass \(3\) or \(-3\).
Indeed factor an isogeny from \(E\) into its two-primary part
followed by an odd isogeny, which preserves the two-torsion module.
Remove full two-torsion from the kernel by factoring out doubling
whenever possible. Otherwise the nonzero two-torsion of the kernel
gives a rational point and one factors out that point. The only
two-edges starting from the translated model with coefficients
\((-3,3)\) alternate between it and \((6,-3)\) up to isomorphism,
by the formula
\[
 (a,b)\longmapsto(-2a,a^2-4b)
 \quad\text{for}\quad Y^2=X(X^2+aX+b).
\]
Both have just one rational nonzero two-torsion point. Applying
the same argument to the quotient of \(U\) by \(T\) shows that in
these coordinates on \(U\) with \(T=(0,0)\), **\(b\) has squareclass
\(3\) or \(-3\)**. Indeed the remaining quadratic of that quotient
has discriminant \(16b\). See
[Cremona, §3.6, pp. 84–86](sources/cremona-modular-elliptic-curves-chapter3.pdf)
for the isogeny and descent formulas.

Point \(C\) at the branch over \(i=\sqrt{-1}\) and compose Abel–Jacobi
with \(\pi\). This gives an odd map \(P:C\to U\) over \(\mathbb Q(i)\),
sending the branches to \(O,T,R,S\). The labels generate \(U[2]\).
In fact the branch differences generate \(J(C)[2]\), and a lift of
a two-torsion point under \(\pi\) can be corrected by a half in
the connected kernel. For the first assertion send the base branch
to infinity. The other seven differences have sum zero by the divisor
of \(y\) on the resulting degree-seven model. Any further relation
would involve at most three by taking complements, impossible since
a function with poles only at infinity of order at most three is
linear in the line coordinate and has even vanishing at branches.

The label at \(-i\) is rational since the difference of these two
branches is rational two-torsion. Write \(G=hq\) and consider
\(D=G X(P)\in\mathbb Q(i)(t)^\times\). Its squareclass is supported
on precisely the branches labelled \(R,S\). Indeed away from
branches the zeros and poles of the elliptic coordinate are even.
At a branch with label \(O\) or \(T\) the vanishing order of \(X(P)\)
on the line is odd, and the value of \(D\) after removing an even
order is respectively \(1\) or \(b\) modulo squares in the residue
field. To see this, use \(y\) as uniformizer and \(X/Y\) on \(U\)
at either \(O\) or \(T\). The latter pulls back to an odd series
with leading term \(c y^k\), \(k\) odd. The leading terms of
\(X\) are respectively \((X/Y)^{-2}\) and \(b(X/Y)^2\).
Multiplication by \(y^2\) now gives the claims. At infinity use
the degree-eight binary chart, which only changes \(D\) by a square.

Galois acts on the labels by its linear action followed by translation
by the label of the conjugate base point. Translation by \(T\)
preserves \(\{R,S\}\), so the support is rational. Write
\(D=\lambda L(t)\) modulo squares with \(L\) the rational product
of the finite linear factors of that support and
\(\lambda\in\mathbb Q(i)^\times\).
If \(-i\) had label \(T\), then \(L(-i)/L(i)\) would have class
\(b\) over \(\mathbb Q(i)\). Its valuation at the inert prime 3
is zero by conjugation, whereas that of \(b\) is odd. This excludes
the translation.

Thus \(P\) descends to \(\mathbb Q\). The four primitive twelfth
roots form one orbit, so their labels are all equal or two each
of \(R,S\). In either case their sum is zero. Since all branch
labels sum to zero, \(u,v\) have the same rational label. Generation
forces the primitive roots to carry \(R,S\), and now
\(D=\lambda F\) modulo squares over \(\mathbb Q(t)\).
As \(F(i)=3\), \(3\lambda\) is square in \(\mathbb Q(i)\).
At \(u,v\) the value class is \(1\) or \(b\), the same choice at
both. It follows that for one \(d\in\{1,-1,3,-3\}\) **both new roots
lift over their own fields** to
\[
                       W_d:s^2=d F(t).
\]
Use the binary quartic value for infinity. Choose the lifts
\(P_u,P_v\) conjugately if the roots are conjugate.

### The class of two colliding points

The Jacobian of \(W_d\) has rank zero. The degree-two map
\((t,s)\mapsto(d t^2,d t s)\) to
\(A_d:Y^2=X(X^2-dX+d^2)\) induces an isogeny of degree two on
Jacobians, by push-pull and duality. For clarity, use the two-isogeny
formula (3.6.2) of Cremona cited above with the partner
\(B_d:Y^2=X(X-d)(X+3d)\).
The two descent image sizes multiply to \(2^{2+\mathrm{rk}}\).
The classes are represented by \(X\) off \(O,(0,0)\), and by
\(1,b\) there. They are supported on the signed prime divisors
of the respective linear coefficients \(d^2,-3d^2\).

* On \(A_d\), positivity leaves just \(1\) for \(d=\pm1\)
  and \(1,3\) otherwise. For \(d=3\), \(X=3z^2\ne0\) would make
  \(3(z^4-z^2+1)\) square, impossible by its odd valuation at 3
  for integral and nonintegral \(3\)-adic \(z\).
* On \(B_d\) there are at most four classes. For \(d=-3\),
  \(X=3z^2\ne0\) would make \(3(z^2+1)(z^2-3)\) square.
  For \(v_3(z)\le0\) its valuation is odd, and for \(v_3(z)>0\)
  division by 9 leaves a unit equal to \(-1\bmod3\).
  Thus the subgroup misses 3 and has size at most two.

This proves rank zero in all four cases. The Jacobian has good
reduction at 5 by the smooth quartic model. Reduction there is
injective on its rational points. Indeed these are torsion by
Mordell–Weil, and each \(A_d\) has eight points at 7 by direct
count, so there is no rational 5-torsion. Here we use only
prime-to-residue torsion injectivity at good reduction, since
multiplication by such an order is étale.

Let \(H\) be the fibre class of the double cover \(W_d\to\mathbb P^1\).
The rational class \(\xi=[P_u+P_v-H]\) is nonzero. Otherwise
\(P_v\) would be the hyperelliptic conjugate of \(P_u\) by
injectivity of the degree-one Abel map, contradicting \(u\ne v\).
The following involutions of \(W_d\) are translations by nonzero
two-torsion, also after reduction at 5.
\[
    (-t,-s),\qquad (1/t,-s/t^2),\qquad (-1/t,s/t^2).
\]
Indeed each preserves \(W_d\) and interchanges the sheets at every
fixed point of its line involution, hence has no fixed point.
On a genus-one curve a fixed-point-free automorphism is a translation,
since subtracting any nonidentity linear part from the identity gives
a surjective endomorphism. The translation classes are rational by
taking the difference between the translated point and the point.

By QR1 the new pair reduces to a single \(c\in\mathbb P^1(\mathbb F_5)\).
Every such \(c\) is fixed by one of the three line involutions,
respectively \(0,\infty\), \(1,-1\), or \(2,-2\). None is a root
of \(F\). Over the residue algebraic closure, opposite lifts would
give \(\bar\xi=0\). Equal lifts give the difference between one
sheet and the other, precisely the indicated translation class.
Injectivity on rational points now identifies \(\xi\) with that
class in characteristic zero. Thus \(P_v\) is the corresponding
translate of the hyperelliptic conjugate of \(P_u\). The two roots
are exchanged by one of
\[
                       -t,\qquad 1/t,\qquad -1/t.                 \tag{3}
\]

### Excluding the three involutions

For \(-1/t\), \(q\) belongs to the pencil \(a(t^2-1)+bt\).
The [checker](verify_quadratic_rank_steps.py) applies the QR1 matrix
test at 67. All 68 projective members there are separable and disjoint
from \(h\), including \(t\). None has \(16\) or \(-16\) as a matrix
eigenvalue, whereas \(a_{67}(E)=-16\). This handles every scalar.

For the other two involutions the complementary rank splits once
more by (1). Here \(\delta\) is the original rational multiplier.
The two tests are for \(\delta f\) and \(\delta f k\) in the \(x\)
coordinate.

| Involution | \(q/\delta\) | \(x\) | \(f\) | \(k\) |
|---|---|---|---|---|
| \(-t\) | \(t^2-a\) | \(t^2\) | \((x^3+1)(x-a)\) | \(x\) |
| \(1/t\) | \(t^2-at+1\) | \(t+1/t\) | \(x(x^2-3)(x-a)\) | \(x^2-4\) |

Indeed in the second row \(hq=\delta t^4 f\). The root \(a\)
is finite, avoids the fixed branches and differs from the two
branch values of the parameter map. It reduces at 5 to one of
these last two values by collision. By exchanging \(0,\infty\)
in the first row via \(t\mapsto1/t\), and changing the sign of
\(t\) in the second, take the reduction to be \(\infty\) and
\(2\) respectively. These changes preserve \(h\) up to squares.

The first test in either row has genus one, the second genus two.
For any contribution repeat the connected-kernel quotient argument,
pointing at \(a\). At least three of the fixed branches have nonzero
label. Indeed their labels generate all of \(U[2]\) and sum to zero.
In genus two, the generation argument on a quintic is the same as
above with subsets of size at most two, and in genus one the three
other labels are exactly the three nonzero points.

At every \(p>3\) the fixed branches stay distinct and \(U\) has
good reduction. Consequently \(a\) avoids each nonzero-labelled
branch modulo every such prime. This is the
[separation argument of LT8](LONG_TWIST_OBSTRUCTIONS.md#specialization-separates-unequal-labels).
In a chart where the colliding points are finite, rescale their
difference to one after passing to a splitting field. The other
factors reduce to units, so the two sections lie on a smooth affine
chart with rational geometric special fibre. The map to the good
elliptic curve extends there and is constant on that fibre. Distinct
two-torsion cannot specialize together.

The fixed set is contained in the three rational points
\(0,-1,\infty\) or \(0,-2,2\), respectively, together with the
conjugate pair cut out by \(x^2-x+1\) or \(x^2-3\).
The point of collision at 5 cannot be a nonzero label. Therefore
both members of the conjugate pair and at least one rational
\(r\) have nonzero label, since the nonzero set is Galois stable.
With \(v=1/(a-r)\) we get the following alternatives.

| Row | \(r\) | \(y\) | \(D_0\) |
|---|---:|---|---:|
| First | \(0\) | \(2v-1\) | \(-3\) |
| First | \(-1\) | \(6v-3\) | \(-3\) |
| Second | \(0\) | \(3v\) | \(3\) |
| Second | \(-2\) | \(v-2\) | \(3\) |

The transformations send \(r\) to infinity and the pair to
\(\pm\sqrt{D_0}\). They are invertible outside 2 and 3. Thus
\(y\) is integral and \(y^2-D_0\) a unit away from 2 and 3.

### Two small unit equations

Set \(z=(y+\sqrt{D_0})/(y-\sqrt{D_0})\). It has norm one and
both \(z,1-z\) are units outside 2 and 3. Neither prime splits,
so \(z\) is an ordinary unit by its norm. For \(D_0=-3\) these
are the sixth roots of unity by the norm form. For \(D_0=3\)
they are \(\pm e^n\) with \(e=2+\sqrt3\), since \(e\) is the
least norm-one unit above one in \(\mathbb Z[\sqrt3]\) and we
can divide by powers of it.

For \(n\ne0\), \(1-z\) divides \(1-e^{12|n|}\). Now
\(1-e^{12}\) is divisible by 12 with absolute norm
\(7300800=2^6 3^3 65^2\). For \(p=2,3\) the valuation of
the norm of \(1-e^{12|n|}\) increases over that initial value by
\(2v_p(n)\). Indeed raising a principal unit to a prime-to-\(p\)
power leaves the valuation of its difference from one unchanged,
and raising it to \(p\) increases it by \(v(p)\), by binomial
expansion starting with a multiple of \(4\) or \(3\) respectively.
Consequently
\[
  3^{|n|}-2 < |N(1-z)| \le 2^6 3^3 n^2 .
\]
This fails at 12 and thereafter by the growth ratio. Testing
\(|n|\le11\) and the imaginary torsion, omitting \(z=1\), gives
the following lists up to sign.

| \(D_0\) | \(|y|\) |
|---:|---|
| \(-3\) | \(0,1,3\) |
| \(3\) | \(0,1,3/2,5/3,7/4,2,3\) |

Recover \(a=r+1/v\) for nonzero \(v\) and impose the reduction at 5.
The first row has no candidate. The second leaves \(a=-3,-7/4\)
after excluding \(a=2\). These give \(t^2+3t+1\) and
\(4t^2+7t+4\) up to scalar. Both are excluded for **all** scalars
by the sextic part of QR4, which had no surviving primitive triple
even before testing rationality. This finishes QR6. \(\square\)

In particular, two quadratic steps from this sextic cannot add rank
if the composite parameter extension is rational and Galois with
group \((\mathbb Z/2)^2\). Each of the three intermediate double
covers has genus zero by Riemann–Hurwitz from the rational top
curve, so QR6 kills each nontrivial character by (1).

## How large must a new map for Long be?

**Theorem QR7 (Low degrees over the octic).**
For the Long row, let the two new branches be disjoint from \(D\).
If \(C_{Dq}\) admits a nonconstant rational map of degree at most
five to any elliptic curve in the rational isogeny class of \(E\),
then, modulo squares and \(t\mapsto-t\), the class of \(q\) is
\[
             -(16t^2+7)\quad\text{or}\quad -(79t^2+10t+23).
\]
Each gives a degree-four map, and neither parameter conic has a real
point. For a rational first gain the least degree must therefore be
at least six. A common branch cannot give a gain since a common
quadratic stays separable at 7, by QR1.

### Pointing the map over the rationals

Take an elliptic quotient with connected kernel as in QR6.
The degree of its pointed map over the algebraic closure divides
the original degree, since the original map factors through it up
to translation by the universal property of the Jacobian. Put the
first branch of \(A=3t^2+1\) at label \(O\). The ten labels in
\(U[2]\) sum to zero and generate, as before. In the degree-nine
odd model the relation argument uses subsets of size at most four
and polynomials of degree at most two, which still have even
vanishing at the finite branches.

The other member of \(A\) has label \(T\in U[2](\mathbb Q)\).
In fact \(T=O\). Otherwise the action on labels is the linear
action followed by translation by \(T\) when the two roots of
\(A\) are exchanged. Choose an element of Galois fixing
\(K=\mathbb Q(\sqrt{-15})\) and exchanging the roots of \(A\).
It interchanges \(O,T\), so all six old branches defined over \(K\)
must lie over the two remaining labels. These two labels are
either interchanged or fixed together by every Galois element.
They cannot both be fixed by all of Galois, since the differences
between them and \(O\) under the linear action would then transform
with the same exchange character as the roots of \(A\). This would
require two-torsion field \(\mathbb Q(\sqrt{-3})\), absent in the
[isogeny table of LT3](LONG_TWIST_OBSTRUCTIONS.md#isogeny-and-galois-data).
Thus each of the three conjugate pairs occupies both remaining
labels. The old sum is \(T+3T=0\). The two new labels must then
coincide and be fixed by all of Galois, impossible.

The pointed map is therefore rational. Take the models \(E_j\)
of LT3. Only \(j=0,1,2,6\) need be considered. The first three
have full rational two-torsion, and the last has two-torsion field
\(K\). For any other target the six \(K\)-branches would all
carry rational labels. A generating configuration would need both
nonrational labels, once each on the new pair, contrary to the
zero sum since the four old pairs then have sum zero.

In particular, at **any odd degree** the connected-kernel map
can only use \(E_6\), with two individually rational new roots
mapping to the two distinct rational labels. Indeed the numbers
over all four labels have the parity of the degree by pullback
of the target double cover. Each old pair contributes evenly to
the rational labels, so every rational label must receive a new
branch in odd degree.

### Exhausting the pencils through degree five

The pointed map is odd, with line coordinate \(P/Q\) of the same
degree \(n\). In binary forms of degree \(n\), the odd-multiplicity
zeros in the four target fibres are exactly the branches of \(Dq\).
Thus \(4n\ge10\), leaving \(n=3,4,5\) here. Use the
[checker](verify_quadratic_rank_steps.py), adapting the
[incidence tests of LT13](LONG_TWO_BRANCHES.md#enumerating-the-maps).
Write \(w=\sqrt{-15}\). Assign each of
\[
           w/5,\quad (1+w)/8,\quad (-1+w)/8
\]
to any of the four labels and their conjugates accordingly.
Assign the new pair by any Galois-stable multiset of size two.
Require each total at most \(n\), with parity \(n\bmod 2\),
and at least three occupied labels. In particular no restriction
on the root field of a pair mapping to a single label is needed.

Write \(Q=A U_0\). Use the two rational components over \(K\)
of each of the three linear conditions on \(P,U_0\). At label
\(e\) take the fibre \(P-eQ\), or \(Q\) at infinity, and divide
out one linear factor per assigned old root. For residual binary
degree \(r\) and \(b\) assigned new roots this leaves a form of
degree \(b\) times a square up to scalar. Apply the following
necessary equations on the rational kernel in projective coordinates.

* For \(r=b\) impose nothing. For \(r-b=2\) impose zero binary
  discriminant (degrees two through four).
* For \(r=4,b=0\) the residual \(H\) admits a nonzero quadratic
  \(V\) with \(2V'H-VH'=0\). Impose vanishing of the maximal
  minors of this linear system for \(V\).
* For \(r=5\) the only case here is \(b=1\). Omit this test
  and check the full factorization at the end.

Split coefficients over \(K\). Six systems have affine cone
dimension two. In each, one residual quadratic must have exactly
the two new roots. Both rational components of its discriminant
belong to the equation ideal, contradicting distinctness.
Every other nonempty projective solution set is finite.
Normalize the first nonzero coordinate to one and set earlier
ones to zero. A lexicographic Gröbner basis of each nonempty
chart contains a leading pure power of each variable by dimension
zero. Solve these equations from last to first by taking all
rational roots after substitution, retaining only common zeros.

| Degree | \(j\) | Systems | Zero linear kernel | Forced repeated pair | Rational projective points left | Maps |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 6 | 8 | 8 | 0 | 0 | 0 |
| 4 | 0 | 150 | 0 | 0 | 18 | 3 |
| 4 | 1 | 150 | 0 | 0 | 9 | 0 |
| 4 | 2 | 150 | 0 | 0 | 0 | 0 |
| 4 | 6 | 62 | 0 | 6 | 0 | 0 |
| 5 | 6 | 26 | 0 | 0 | 0 | 0 |

Finally require coprimality including infinity and factor
\[
      P Q (P^2+l_j P Q+m_j Q^2).
\]
Its squareclass must be \(D q\). Divide the monic odd part by
the monic octic, permitting affine degrees one and two, and restore
the ratio of leading coefficients modulo squares. The three
residual classes are the first displayed quadratic and both signs
of the linear term in the second. The checker verifies the exact
square identities. The reflected section and parameter symmetry in
QR4 also give these three maps directly. \(\square\)

## No degree-six map for Long

**Theorem QR8 (Degree six).**
For the Long row and any rational binary quadratic \(q\) with
two distinct geometric roots, the smooth curve \(C_{Dq}\) admits
**no degree-six map over \(\mathbb Q\)** to any elliptic curve in
the rational isogeny class of \(E\). There is no restriction on
the multiplier or on the height of the pair.

Consequently, a gain over a rational conic requires an elliptic
map of degree at least **seven**. For a pair of conjugate
quadratic branches the minimum is at least **eight**. A degree-seven
map requires two individually rational new branches and the optimal
target \(E_6\) of LT3.

*Proof.* A common branch is excluded by QR1 as in QR7. Otherwise
the genus is four. The connected-kernel quotient associated to
a degree-six map has degree dividing six. Degrees one and two
cannot account for ten branches, and degree three has zero linear
kernel in QR7. Thus it suffices to exclude degree six for the
pointed, connected-kernel map. We use its rationality, the target
list and the two-torsion labels proved in QR7.

The simplification in degree six is to work directly with the
square factors in the four fibres. At an old branch the ratio of
two *other* fibres is prescribed. Taking square roots converts
this into a pair of possible linear equations over the branch
field. For the remaining projective planes it will suffice to test
133 points over \(\mathbb F_{11}\).

### The square factors and their relative constants

Use the [degree-six checker](verify_long_degree_six.py) with
\(K=\mathbb Q(w)\), \(w^2=-15\). As in QR7, put the first
conjugate pair above infinity. The four old orbit representatives
are
\[
  \sqrt{-3}/3,\qquad w/5,\qquad (1+w)/8,\qquad (-1+w)/8 .
\]
Assign the last three representatives to any of the four labels
and their conjugates accordingly. Assign a Galois-stable multiset
of two new labels. Require even totals at most six and at least
three occupied labels. For \(j=0,1,2\) all labels are rational,
so both new branches must carry the same label. For \(E_6\) use
the ordered labels
\[
      \infty,\quad 0,\quad -112+16w,\quad -112-16w
\]
with indices \(0,1,2,3\) respectively. Here the two new labels
are either equal and rational or the pair \(2,3\).

For coprime binary sextics \(P,Q\) let
\(H_0=Q,\ H_i=P-e_iQ\) for the finite labels \(e_i\).
Write \(F_i\) for the monic product of the linear factors for the
old points assigned to \(i\), including conjugates as assigned.
By a pure fibre we mean one receiving no new branch. Then
\[
 H_i=c_i F_i V_i^2,\qquad
 \deg V_i=3-\tfrac12\deg F_i
\]
in binary forms. The coefficient field is \(\mathbb Q\) for a
rational label and \(K\) for a nonrational label. This follows by
factoring the residual form over that field, since every geometric
multiplicity is even. Take conjugate factorizations for conjugate
labels. Choose any one rational pure fibre as reference and scale
\(P,Q\) together to set its constant to one.

Let \(a\) be an old point with label \(i\), and \(h,k\) two
different pure indices distinct from \(i\). Set
\(b_{ji}=e_i-e_j\) if both indices are finite, and \(b_{ji}=1\)
if one is the infinity index. Evaluation at the target coordinates
\([e_i:1]\) or \([1:0]\) gives
\[
 \left(\frac{V_k(a)}{V_h(a)}\right)^2
   = \frac{c_h}{c_k}\,r_{hk}(a),\qquad
 r_{hk}(a)=\frac{b_{ki}F_h(a)}{b_{hi}F_k(a)}.                  \tag{4}
\]
Neither fibre vanishes there, by coprimality. Each square root in
the field of evaluation gives a linear equation. Expand it in a
rational basis, using both signs unless normalized below.

For rational \(c_k/c_h\) and \(r=r_{hk}(a)\in\mathbb Q(\sqrt d)\)
with \(d=-3,-15\), the possible classes of \(c_k/c_h\) are easy
to exhaust. Require \(N(r)=s^2\) over \(\mathbb Q\), then take a
nonzero \(c=\operatorname{Tr}(r)\pm2s\). Since
\((r\pm s)^2=cr\), \(r/c\) is a square in the field. Exactly the
classes \(c,dc\) work, since a rational number square in that
quadratic field has class \(1\) or \(d\). Use signed squarefree
representatives and absorb rational squares in the \(V_i\).

### Three linear systems according to the labels

1. **Rational labels on \(E_0,E_1,E_2\).** At each old representative
   list the pure indices other than its label, in index order.
   Compare the first to each other one by (4). These edges connect
   the three pure indices. Indeed an old point over the remaining
   label already connects all three. Otherwise the old points occupy
   at least two pure labels, giving two distinct edges. Start with
   the first edge, then use the first different edge to finish a
   tree. On each tree edge introduce the new constant by the
   quadratic-field test and fix one choice of the
   square root by changing the sign of the newly introduced \(V_i\).
   On every other edge the constants are set, so require a square
   and use both signs. The conjugate equations follow automatically.
   Recover \(P,Q\) from two pure fibres and check the third identity.

2. **Equal new labels on \(E_6\).** Let \(h\) be the other rational
   label with \(c_h=1\). Each of \(F_2,F_3\) has degree two.
   Indeed at least one of the three old \(K\)-pairs must be split
   between \(2,3\) to generate, and the number split must be even.
   At one root \(a\) of \(F_3\) set \(c_2=r_{h2}(a)\) and
   \(c_3=\bar c_2\), absorbing the square in \(K\) from (4).
   Compare \(h,2\) at both roots of \(F_3\), fixing the first sign
   by simultaneous negation of the conjugate square roots.
   Write \(V_2=B+wC,\ V_3=B-wC\) for rational quadratics \(B,C\).
   At each other old representative over \(h\), compare \(2,3\).
   At one over the remaining rational label compare \(h,2\) at
   both conjugates for a \(K\)-pair. For the first pair one such
   comparison suffices as a necessary condition, evaluated over
   \(K(\sqrt{-3})\). Use the same compositum for a comparison of
   \(2,3\) at that pair. The checker uses
   \(a_0=\sqrt{-3}+w\) satisfying \(a_0^4+36a_0^2+144=0\),
   with \(2\sqrt{-3}=a_0+12/a_0\).
   From \(H_2\) recover \(Q\) as minus its \(w\)-coefficient
   divided by 16, then \(P\) as its rational component minus
   \(112Q\). Check the rational pure fibre.

3. **Different new labels on \(E_6\).** The pure fibres are
   \(Q=F_0 V_0^2,\ P=c_1F_1V_1^2\). Here \(\deg F_2=\deg F_3\)
   is one or three by parity. Compare \(0,1\) at all roots of
   \(F_2\), using its first root to choose the two possible classes
   of \(c_1\) and fix the relative sign. Again the conjugate
   equations follow. In this case only, an additional multiplicity
   test will be needed on projective planes.

For each choice take the rational kernel in the coefficients of
the square roots, using all coefficients through the binary degrees,
including possible vanishing leading terms. The following counts are
before identifying different systems that describe the same map.
The constants column counts choices passing the required square
tests, prior to sign choices. The last four columns count systems
after sign choices by vector-space dimension.

| Target | New labels | Assignments | Constants | 0 | 1 | 2 | 3 |
|---|---|---:|---:|---:|---:|---:|---:|
| \(E_0\) | Equal | 210 | 126 | 534 | 120 | 66 | 0 |
| \(E_1\) | Equal | 210 | 126 | 537 | 120 | 63 | 0 |
| \(E_2\) | Equal | 210 | 114 | 393 | 129 | 54 | 0 |
| \(E_6\) | Equal | 48 | 15 | 72 | 90 | 0 | 6 |
| \(E_6\) | Different | 32 | 64 | 0 | 64 | 0 | 48 |

For dimension one evaluate a generator. For dimension at least
two with equal new labels, keep the kernel coordinates as
indeterminates. In **all 189** such systems the homogeneous
resultant of \(P,Q\) is identically zero. This uses the determinant
of the full \(12\times12\) Sylvester matrix for sextics, so a common
root at infinity is included. No specialization can restore degree six.

Of the 523 generators, 30 lose degree or have a common root. For
the others factor \(P Q(P^2+l_j P Q+m_j Q^2)\) as in QR7. Count
the geometric odd roots by adding the degrees of the odd factors
and one for infinity if the affine degree is odd. There are 26
with eight branches, 3 with twelve, and 464 with fourteen. None
has the required ten.

The three cases with twelve branches give a direct control on this
distinction. Put
\[
 \begin{aligned}
 B&=-(33t^2+7)(119t^2+33),\\
 P&=-32(5t^2+3)B,\quad Q=(3t^2+1)(13t^2-5)^2,\\
 V&=256(13t^2-5)(2679t^4+1986t^2+391).
 \end{aligned}
\]
Then \(P Q(P^2+224P Q+16384Q^2)=D B V^2\).
The three ratios are \(P/Q\) and its substitutions by
\(u(t),u(-t)\) for \(u=(t-1)/(3t+1)\), which preserve the class
of \(D\). This genuine degree-six example uses the
[quartic of LT4](LONG_TWIST_OBSTRUCTIONS.md#even-quartics-disjoint-from-the-octic).
It adds four branches and \(B\) is strictly negative on the
real projective line.

### The remaining planes at 11

Each of the 48 planes has different new labels and \(\deg F_2=1\).
The residual binary quintic
\[
                         H=(P-e_2Q)/F_2
\]
must be a linear form times a quadratic squared, up to scale. This
is the partition \((2,2,1)\) in the terminology of
[Chipalkatti, Definition 2.2 and §3.1](https://arxiv.org/pdf/math/0110224#page=5).
We only need necessary equations. The two homogeneous partial
derivatives must have a common quadratic factor, even if some
roots coincide. In the affine chart put \(f=5H-tH'\), \(g=H'\).
Form the four-by-four coefficient matrix in bidegrees zero through
three of
\[
                \frac{f(X)g(Y)-g(X)f(Y)}{X-Y}.
\]
It has rank at most two. After factoring out the common quadratic
in each variable, the remaining divided difference for two binary
quadratics has bidegree at most \((1,1)\). This argument still
works if the common quadratic has a root at infinity, since the
two remaining forms still have affine degree at most two.

Use the three-by-three minors and split both rational components
over \(K\). These equations are homogeneous in the three rational
kernel coordinates. In 12 systems the common polynomial factor is
the square of the first coordinate, which also divides every
coefficient of \(Q\). Since \(Q\) cannot vanish identically, divide
out that factor. In the other 36 systems the gcd is one. Clear
rational denominators equation by equation. The checker evaluates
each system at every point
\[
             [1:s:t],\qquad [0:1:t],\qquad [0:0:1]
             \quad (s,t\in\mathbb F_{11}).
\]
In each system every one of these 133 points fails at least one
equation. A rational solution would admit primitive integral
coordinates, reducing to one of these points by homogeneity. This
excludes the last cases without any assumption of good reduction
of the original map at 11.

This proves the exclusion. QR7 gives the asserted lower bounds
and the odd-degree restriction. The conclusion concerns the degree
of an elliptic map on a complementary curve. It gives no upper
bound on that degree. \(\square\)

## No odd-degree map for Long

**Theorem QR9 (All odd degrees).**
For the Long row, let \(q\) be any rational binary quadratic with
two distinct geometric roots. Every nonconstant map over \(\mathbb Q\)
from \(C_{Dq}\) to an elliptic curve in the rational isogeny class
of \(E\) has **even degree**. This holds for every multiplier,
including nonsplit parameter conics. Together with QR7 and QR8 it
forces degree at least **eight** for any gain over a rational conic.

*Proof.* Such a map gives a nonzero homomorphism to \(E\) up to
isogeny, hence a strict increase by (1). By QR1 the new pair must
coalesce at 7. As in QR7 this excludes a common branch with \(D\).
Suppose the degree is odd. The pointed map for the connected-kernel
quotient in [QR7](#pointing-the-map-over-the-rationals) still has
odd degree. Its target is
\[
 E_6:Y^2=X(X^2+224X+16384),\qquad e=-112+16w,\qquad w^2=-15.
\]
Write \(O,T,R,S\) for the labels with coordinates
\(\infty,0,e,\bar e\). The roots of \(A=3t^2+1\) carry \(O\).
The new roots \(u,v\) are individually rational and carry \(O,T\)
respectively, in some order.

### A norm common to both rational labels

Each of the three old pairs
\[
 B=5t^2+3,\qquad C_-=4t^2-t+1,\qquad C_+=4t^2+t+1
\]
either carries a single rational label or contributes one branch
each to \(R,S\). Call the latter pairs selected. The number selected
is one or three by parity in the fibre of \(R\).

Write the induced line map in coprime rational binary forms as
\(P/Q\). Work over \(K=\mathbb Q(w)\). As in QR8 the fibre of
\(R\) satisfies \(P-eQ=c F V^2\), where \(F\) is the monic product
of the linear factors for branches carrying \(R\), \(c\in K^\times\)
and \(V\) is a binary form over \(K\). Indeed, all remaining
multiplicities are even, also at infinity. Taking norms gives
\[
 P^2+224P Q+16384Q^2=d\,G(V\bar V)^2,
 \qquad d=c\bar c>0,\quad G=F\bar F.
\]
Here \(G\) is the product of the selected quadratics made monic.
At **every** branch \(a\) carrying \(O\) or \(T\), the left side
is \(P^2\) or \((128Q)^2\), nonzero. Thus \(dG(a)\) is a nonzero
square in the residue field of \(a\), since \(V\bar V\) has rational
coefficients. The condition is independent of homogeneous coordinates
because \(G\) has even degree.

For \(z=G(a)\) in an imaginary quadratic field with norm \(s^2\),
\(s>0\) rational, use
\[
             (z+s)^2=(\operatorname{Tr}(z)+2s)z.
\]
When \(r=\operatorname{Tr}(z)+2s>0\), this forces the positive
rational squareclass of \(d\) to be that of \(r\). A positive
rational number square in an imaginary quadratic field is already
a rational square. Put
\(\alpha=\sqrt{-3}/3,\ \beta=w/5,\ \gamma=(1+w)/8\), roots of
\(A,B,C_-\) respectively. The following evaluations use only
branches carrying rational labels.

| Selected | \(a\) | \(G(a)\) | \(s\) | \(r\) | Class of \(d\) |
|---|---|---|---:|---:|---:|
| \(B\) | \(\alpha\) | \(4/15\) | \(4/15\) | \(16/15\) | 15 |
| \(B\) | \(\gamma\) | \((61+5w)/160\) | \(2/5\) | \(25/16\) | 1 |
| \(C_-\) | \(\alpha\) | \(-(1+\sqrt{-3})/12\) | \(1/6\) | \(1/6\) | 6 |
| \(C_-\) | \(\beta\) | \(-(7+w)/20\) | \(2/5\) | \(1/10\) | 10 |
| All three | \(\alpha\) | \(1/135\) | \(1/135\) | \(4/135\) | 15 |

The two requirements in each single-pair case conflict.
Reflection \(t\mapsto-t\) exchanges the two \(C\)'s.
With all three selected we have \(G=B C_- C_+/80\). Since
\(d\) has class 15, **both** \(u\) and \(v\) must lift to
rational points of
\[
             s^2=240G(t)=3(5t^2+3)(16t^4+7t^2+1).
\]
Infinity is excluded by the leading coefficient 240.

### Rational parameters on the auxiliary sextic

For \(t\ne0\) there is a map
\[
 X=15+9/t^2,\qquad Y=9s/t^3,\qquad
 L:Y^2=X(X^2+33X+576).
\]
We show that \(L(\mathbb Q)=\{O,(0,0),(24,\pm216)\}\).

Use [Cremona, §3.6, (3.6.2), pp. 84–86](sources/cremona-modular-elliptic-curves-chapter3.pdf)
as in QR6. For the coefficients \((a,b)=(33,576)\) and their
two-isogenous partner \((-66,-1215)\) the descent image sizes
multiply to \(2^{2+\operatorname{rk}L(\mathbb Q)}\). Each image
contains the classes of \(1,b\). Every class has a representative
that is a signed squarefree divisor \(r\) of \(b\) and requires a
solution with coprime integers \(m,n\) to
\[
              z^2=r m^4+a m^2 n^2+(b/r)n^4.
\]
On \(L\) positivity of \(X\) away from \(O,(0,0)\) leaves
\(1,2,3,6\). For \(r=2,3\) the only residues of the right side
modulo 5 are 2 and 3. Class 6 occurs at \((24,216)\).
On the partner the possibilities are
\(\pm1,\pm3,\pm5,\pm15\). Modulo the subgroup generated by
\(-15\), test \(-1,3,-3\). The first two give only
\(\{7,12,15\}\) and \(\{3,11,12\}\) modulo 16 respectively,
and the last fails modulo 128. For the last, the residues modulo 128
after normalization are
\[
                     5,21,29,69,80,93,117,125.
\]
For each modulus \(p^k\) one checks \((m,1)\) for all residues
\(m\) and \((1,n)\) for \(p\mid n\), since scaling by a unit
multiplies by a fourth power. The [checker](verify_long_odd_degree.py)
gives the full tests. Both images have size two, so the rank is zero.

By Mordell–Weil the group is finite. At the good primes 7 and 11
direct counting gives 12 points in each case. Reduction at each
prime \(p\) is injective on torsion of order prime to \(p\), so
the group order divides 12.
There is no rational point of order three. Such a point would have
\(Y\ne0\) and \(X(2P)=X(P)\), giving by the tangent formula
\[
           3(X+12)(X^3+32X^2+768X-9216)=0.
\]
At \(-12\) the curve has negative right side. The monic cubic has
no root modulo 7. The four displayed points thus exhaust the group.

Since \(X>15\), we must have \(X=24\) and \(t=\pm1\). Restoring
\(t=0\) gives precisely \(0,1,-1\), with \(s=\pm3\) at zero and
\(s=\pm24\) at the other two. No two distinct members coalesce
at 7, contradicting QR1. \(\square\)

## Degree eight for Long

**Theorem QR10 (Factorization in degree eight).**
For the Long row, let \(q\) be any rational binary quadratic with
two distinct geometric roots. Every degree-eight map over \(\mathbb Q\)
from \(C_{Dq}\) to an elliptic curve in the rational isogeny class
of \(E\) factors, up to translation, through a degree-four map to
\(E_0\) followed by a rational two-isogeny. Such maps exist precisely
for the three squareclasses
\[
             -(16t^2+7),\qquad -(79t^2+10t+23),\qquad
             -(79t^2-10t+23).
\]
All three parameter conics lack real points. In particular a first
gain over a rational conic requires an elliptic map of **even degree
at least ten**, with no height restriction on the exclusion.

*Proof.* By (1) and QR1 any map forces a collision of the new pair
at 7, excluding a common branch with \(D\) as in QR7. For a map of
degree eight, the associated pointed map with connected kernel on
Jacobians has degree dividing eight. Degrees one and two cannot
account for ten branches. In degree four the QR7 calculation gives
exactly the three classes displayed, all with target \(E_0\). The
remaining isogeny then has degree two and the translation is rational,
since the pointed map is rational. Conversely the maps of QR4 followed
by any of the three two-isogenies from \(E_0\) give degree eight.
The [checker](verify_long_degree_eight.py) verifies the nine
compositions into \(E_1,E_6,E_7\) of
[LT3](LONG_TWIST_OBSTRUCTIONS.md#isogeny-and-galois-data).

It remains to exclude degree eight **with connected kernel**. The
key is that the induced map of lines retains its degree at 11 and
29 even when the new pair coalesces. This allows us to discard
common factors over the residue field before doing elimination
over \(\mathbb Q\).

### Why the line map keeps its degree

Consider a map \([P:Q]\) of degree \(n<p\) over a \(p\)-adic field,
in a fixed coordinate on the source. Fix four target points distinct
on reduction. Mark the distinct geometric preimages of odd multiplicity
in these four fibres. Suppose at most two marked points specialize to
each geometric residue point. Then the reductions of the two binary
forms after common primitive scaling are coprime.

Indeed, suppose there is a common zero. Work over an algebraic closure,
put this residue point at zero by an integral projective coordinate
change and let \(m>0\) be the common order, the minimum of the two
orders. By an invertible integral change of target coordinates we can
arrange that **both** reductions have order exactly \(m\) there.
Each row need only avoid one line over the residue field.
Carry the four target points along by the same change.

Choose a root \(a\) of \(P\) reducing to zero. Such a root exists
by factoring the primitive binary form into primitive linear factors
over a finite extension and reducing. For \(0<r\le1\) set
\[
 M_P(r)=\max_i |P_i|r^i,\qquad P(a+z)=\sum_i P_i z^i
\]
in the affine chart, and similarly for \(Q\). For \(r<1\) sufficiently
close to one both maxima are \(r^m\). Near zero \(M_P<M_Q\) since
\(Q(a)\ne0\). At the first equality \(r_0\) the **smallest**
maximizing index for \(P\) is strictly greater than that for \(Q\).
These indices give the exponents just to the left of \(r_0\), where
the ratio is less than one. Thus \(r_0<1\) belongs to the value
group of the algebraic closure by equality of two monomials with
different exponents.

Set \(t=a+\rho z\) with \(|\rho|=r_0\), scale the two forms together
to norm one and reduce. Their orders at \(z=0\) differ, so after
cancelling the common factor we have a nonconstant map of some
degree \(1\le d\le n\). Every finite residue point in this chart
lifts only to points reducing to zero in the coordinate before rescaling.
At a finite zero of the cancelled factor its order must be even.
Otherwise at least three of the four reduced fibres **before**
cancellation have odd multiplicity there, since at most one fibre
after cancellation contains that point. Each odd multiplicity lifts
to at least one marked point by reducing linear factors. All four
fibre forms are primitive in the new chart since the reduced map is
nonconstant. Three such lifts contradict the hypothesis.

The reduced degree-\(d\) map is separable since \(d<p\). Across
the four fibres it has at least four odd preimages. Indeed the
sum of the multiplicities is \(4d\) and replacing a multiplicity
\(e\) by its parity loses at most \(2(e-1)\), hence at most
\(2(2d-2)\) in total by Riemann–Hurwitz. At least three of the
odd preimages are finite, and their parities persist before
cancellation by the even-order observation. Lifting them gives
the same contradiction. This proves coprimality.

For \(p=11,29\) the old octic has eight distinct geometric roots
and no rational root modulo \(p\). If the two new roots coalesce
their common reduction is rational. Consequently no three of the
ten marked points can meet, even allowing one new point to reduce
to an old root. The four target labels on each of \(E_0,E_1,E_2,E_6\) stay
distinct at both primes. The argument applies to the pointed line
map of QR7, whose marked set is exactly the ten branches.

### Two residue tests on the square factors

Use the [three systems of QR8](#three-linear-systems-according-to-the-labels)
with degree eight. The assignment rule is unchanged except for an
upper bound of eight per label. In fact three occupied labels and
even totals summing to ten already force at most six per label.
For each pure fibre take
\[
                  H_i=c_i F_i V_i^2,\qquad
                  \deg V_i=4-\tfrac12\deg F_i
\]
in binary forms. The constants, signs and equations (4) are as
before, with all coefficients of these larger \(V_i\). Write \(z\)
for rational coordinates in each resulting linear kernel. Reconstruct
\(P,Q\) from two pure fibres. Their coefficients are quadratic in
\(z\). When the new labels coincide there is a third pure fibre.
The difference between its two expressions vanishes at all eight
old roots by (4), hence equals
\[
                        c(z)D^{\rm monic}.
\]
The [shared calculation](verify_long_degree_six.py) checks this
polynomial identity in each kernel. We must impose \(c(z)=0\).
With different new labels there are only two pure fibres and we
set \(c=0\).

For each prime use every point of the projective kernel coordinates
over \(\mathbb F_p\), normalizing the first nonzero coordinate to one.
The checker uses a rational basis integral at the test primes,
changing to a lattice basis when necessary and checking equality of
the rational spans. It verifies integrality of all quadratic
coefficients and that every tested point satisfying \(c=0\) gives
\(P,Q\) not both identically zero. Hence scaling any rational \(z\)
to primitive coordinates produces a primitive pair there. Discard
any common zero, including infinity, by the preceding argument.

For equal new labels \(i\) test \(H_i/F_i\). For the two different
labels on \(E_6\) test
\[
             (P^2+224P Q+16384Q^2)/(F_2 F_3).
\]
In each case this residual binary form must have at most two
odd-multiplicity roots on reduction. Generically it is a scalar
times the new quadratic times a square, by the prescribed fibres.
The old factors are monic and integral at the primes in question,
and the tested numerator has nonzero reduction by coprimality.
Thus this condition persists by reducing primitive factors. Count
the degrees of the odd affine factors and add the parity of the
degree drop at infinity. To skip some factorizations one can bound
the degree of a square divisor's square root by
\(\deg\gcd(h,h')+\lfloor (N-\deg h)/2\rfloor\) for affine
polynomial \(h\) of binary degree \(N\).

The columns headed by dimensions count systems after choosing the
constants and signs. The last two columns count systems surviving
the successive residue tests, allowing unrelated points at the two
primes. All 2,296 kernels are nonzero.

| Target | New labels | Assignments | Constants | Dim 1 | Dim 2 | Dim 3 | Dim 4 | Dim 5 | At 11 | Both |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(E_0\) | Equal | 210 | 126 | 189 | 135 | 342 | 54 | 0 | 37 | 4 |
| \(E_1\) | Equal | 210 | 126 | 189 | 138 | 339 | 54 | 0 | 37 | 12 |
| \(E_2\) | Equal | 210 | 114 | 93 | 99 | 330 | 54 | 0 | 37 | 6 |
| \(E_6\) | Equal | 48 | 15 | 45 | 69 | 48 | 6 | 0 | 0 | 0 |
| \(E_6\) | Different | 32 | 64 | 0 | 0 | 64 | 0 | 48 | 6 | 0 |

### The last 22 conics

In each remaining system the kernel has dimension three, \(c\ne0\),
and no old point carries the common new label \(i\). Thus \(H_i\)
must be a quadratic times the square of a cubic. On the conic
\(c(z)=0\) the checker obtains three binary quadratics parametrizing
\(z\). It verifies identically zero substitution in \(c\) and an
invertible coefficient matrix in the basis \(1,u,u^2\) on the
affine chart. This is a linear transform of the Veronese embedding,
so the whole conic is covered over \(\mathbb Q\).

The two homogeneous source partials of \(H_i\) must have a common
root. In affine notation these are \(H_i'\) and \(8H_i-tH_i'\).
After parametrization each coefficient is homogeneous of degree
four in the parameter pair. The full \(14\times14\) Sylvester
determinant is therefore of binary degree 56. It is nonzero in
every system. Take every rational affine root and include infinity
whenever the affine degree drops below 56.

| Target | Rational zeros counted by system | Coprime degree-eight pairs | With ten branches |
|---|---:|---:|---:|
| \(E_0\) | 6 | 6 | 0 |
| \(E_1\) | 30 | 12 | 0 |
| \(E_2\) | 12 | 6 | 0 |

For all 24 coprime pairs the monic odd part of
\(P Q(P^2+l_j P Q+m_j Q^2)\) is precisely \(D^{\rm monic}\).
Its degree is even so infinity adds no branch. This contradicts
the required ten branches. The factorization follows, and QR7–QR9
give the asserted lower bound for a rational gain. \(\square\)

## From a tower to rational twists

At any finite stage with a rational parameter \(z\), let \(b(z)\)
be the pulled-back squareclass. If the generic rank reaches six,
\(C_b\) has genus at least six by (1), provided the squareclass
stays geometrically nonconstant. This proviso holds starting with
either row, since each step on a curve of genus \(g\ge2\) gives
genus at least \(2g-1\) by the branch count below.

Apply the [height argument of Long, Proposition 4](sources/long-quadratic-twists-2612.01930v1.pdf)
as in [LT5](LONG_TWIST_OBSTRUCTIONS.md#using-the-test-on-four-sextics)
with \(z:C_b\to\mathbb P^1\) of degree two. For any independent
sections, take their odd maps and pair sums. For each such map
\(v\), the canonical height of its value divided by
\(h_{\rm abs}(z)/2\) tends to \(\deg v\). The difference of
the corresponding divisors after normalization has degree zero,
so its height is \(o(h_{\rm abs}(z))\) by adding either sign to
an arbitrarily small positive rational multiple of the pole divisor
of \(z\) and using the ample height lower bound. The limiting
pairing is positive definite. Indeed degree is the squared area
norm of the pulled-back differential divided by that on \(E\).
The Gram matrix is rational by polarization, so a nullspace would
give an integral relation up to a constant odd map. Thus the
sections stay independent outside a finite set of rational parameters.
Each fixed squareclass \(d\) occurs only finitely often by
[Faltings, Satz 7](sources/faltings-1983-endlichkeitssaetze.pdf)
on \(d y^2=b(z)\). This explains why a successful stage would
suffice for infinitely many twists and why an indefinitely increasing
rational tower would suffice for unbounded rank.

## Replay and open steps

Run from the repository root with SageMath 10.9.

~~~sh
sage -python research/arithmetic/verify_quadratic_rank_steps.py
sage -python research/arithmetic/verify_long_branch_units.py
sage -python research/arithmetic/verify_long_degree_six.py
sage -python research/arithmetic/verify_long_odd_degree.py
sage -python research/arithmetic/verify_long_degree_eight.py
~~~

The internal exact replay checks the 25 and 49 distinct pairs at
5 and 7, the four full residue tables, the old matrix polynomials
as positive controls, the torsion tests including infinity, and the
QR4 sieve, changes of variable and reflected section. For QR6 it also
checks the point counts at 7, the centres at 5, all 68 anti-reciprocal
forms at 67 and the two unit lists with their final candidates.
For QR7 it checks the incidence table, the six forced discriminants
and the three squareclasses. The second command replays the LT8
unit calculation used only in QR5. It returns
the same three LT6 rows among 10020 proposals. The third command
checks QR8, including all 710 assignments, the rational kernels,
the branch counts, the symbolic resultants and the 48 plane tests.
The fourth checks the QR9 norm classes, auxiliary sextic map,
local descent tests, torsion and final collision obstruction.
The fifth checks the degree-eight systems at 11 and 29, all 22
conics, every rational discriminant zero and nine compositions.
The test at 19 with \(N=4\) returns no centre. The written arguments,
including the Néron specialization, cubic pencil, label descent,
quartic translation argument, sign choices, degree-six elimination,
odd-degree norm obstruction and degree-eight reduction and
factorization, still need independent review.
There is no independent replay or formal verification.

QR6 excludes a strictly increasing tower starting at the sextic.
A first rank-preserving change followed by a gain remains open.
For Long the first gain is at most two and requires collision at 7.
A rational step increasing rank needs height above 128 in these
coordinates and must also leave the even-quadratic case. QR7–QR10
require an elliptic map of even degree at least ten. In degree
ten the possible optimal targets are \(E_0,E_1,E_2,E_6\) of LT3.
The new labels must coincide or, on \(E_6\), form the nonrational
pair as in QR8. The reduction argument of QR10 still applies at
11 and 29. With three pure fibres their discrepancy after dividing
out the old octic is now a binary quadratic, giving three equations
in the kernel coordinates.
These are necessary conditions. After a general change of
parameter the new branch set need not have either special form.
For example if \(q\) shares \(s\) geometric roots with \(h\), the
pullback to the conic has \(2(2g+2-s)\) branches, hence genus
\(2g+1-s\) for its untwisting curve. A later gain need not use all
but one dimension of the new complementary Jacobian, as required by
QR3. The next construction problem is to find a rational conic and
a map intertwining the two involutions for a surviving Long
complement, then test a second step on that pullback.
Neither arbitrarily long increasing
towers nor infinitely many distinct rational twists of rank at least
six follow. The bounds concern generic ranks and do not control
specialization jumps or [the genus-one two-branch problem](LONG_TWO_BRANCHES.md#replay-and-open-problem).
