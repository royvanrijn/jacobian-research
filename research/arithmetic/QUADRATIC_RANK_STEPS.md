# Rank growth under rational quadratic base change

For \(E:Y^2=F(X)\) over \(\mathbb Q\) write \(E^{(h)}:hY^2=F(X)\).
Use smooth projective curves, and count branch points geometrically,
including infinity. Consider the following two starting twists.

| | \(F(X)\) | \(h(t)\) | Initial rank \(g\) |
|---|---|---|---:|
| Sextic | \(X^3+1\) | \(t^6+1\) | 2 |
| Long | \(X(X-120)(X+8)\) | \(D=-2(3t^2+1)(5t^2+3)(4t^2-t+1)(4t^2+t+1)\) | 3 |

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
~~~

The internal exact replay checks the 25 and 49 distinct pairs at
5 and 7, the four full residue tables, the old matrix polynomials
as positive controls, the torsion tests including infinity, and the
QR4 sieve, changes of variable and reflected section. The second
command replays the LT8 unit calculation used only in QR5. It returns
the same three LT6 rows among 10020 proposals.
The test at 19 with \(N=4\) returns no centre. The written arguments,
including the Néron specialization and the cubic pencil, still need
independent review. There is no independent replay or formal verification.

One open step is whether even **one** new section occurs for the
sextic. It would have to come from a disjoint pair colliding at 5.
For Long the analogous gain is at most two and requires collision
at 7. A rational step increasing rank needs height above 128 in
these coordinates, and for Long it must also leave the even case.
These are necessary conditions. After a general change of
parameter the new branch set need not have either special form.
For example if \(q\) shares \(s\) geometric roots with \(h\), the
pullback to the conic has \(2(2g+2-s)\) branches, hence genus
\(2g+1-s\) for its untwisting curve. A later gain need not use all
but one dimension of the new complementary Jacobian, as required by
QR3. The next construction problem is to find a rational conic and
an odd map for one of the surviving complements, then test a second
step on that actual pullback. Neither arbitrarily long increasing
towers nor infinitely many distinct rational twists of rank at least
six follow. The bounds concern generic ranks and do not control
specialization jumps or [the genus-one two-branch problem](LONG_TWO_BRANCHES.md#replay-and-open-problem).
