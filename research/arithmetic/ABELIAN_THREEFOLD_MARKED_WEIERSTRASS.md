# Marked Weierstrass points and threefold uniformity

Three individually rational Weierstrass points remove the restriction on
both the size and the number of additive primes. The key is that a quadratic
twist giving good reduction leaves the orthogonal projection unchanged,
even at the residual prime.

One rational Weierstrass point and a nonzero rational three-torsion class
give a different conclusion. **Every additive prime in the stated range
then has cubic inertia**, and in a putative exceptional tensor the
orthogonal factor must ramify there. Below we give examples over
\(\mathbb Q\) with arbitrarily many such primes, and a local tensor
example even in residue characteristic \(p\).

We address the residual conclusion of
[Goel, Conjecture 8.1](https://hexagonmath.org/pdf/2612.04096v3#page=19)
in dimension three over \(\mathbb Q\). Throughout, \(C\) is a smooth
projective geometrically connected hyperelliptic curve of genus three,
\(J=\operatorname{Jac}(C)\), and “additive” means that \(J\) is not
semistable. Potential smooth reduction is imposed on **the curve**.
The [threefold alternative](ABELIAN_THREEFOLD_TENSOR_INERTIA.md)
and its imported global inputs are retained. The bound on the residual
prime \(p\) is an absolute existence bound. In the exceptional case write
\[
 J[p]=U\otimes W,\qquad
 \dim U=2,\quad \dim W=3,\quad
 \mathrm{PSL}_2(\mathbb F_p)\subseteq\tau(G_{\mathbb Q})
 \subseteq \mathrm{SO}(W)\simeq\mathrm{PGL}_2(\mathbb F_p)
\]
with the [normalized action](ABELIAN_THREEFOLD_TENSOR_TESTS.md#notation-and-normalization)
\(\tau\) on \(W\).

## Three marked points

**Theorem (Uniformity with three marks).**

Suppose \(C/\mathbb Q\) has three individually rational Weierstrass
points and \(\operatorname{MT}(J)=\operatorname{GSp}_6\).
At every additive prime \(q\) suppose \(q\) is odd and \(C\) acquires
smooth proper reduction. Then for all \(p>B\), uniformly in \(C\),
\[
             \bar\rho_{J,p}(G_{\mathbb Q})=\operatorname{GSp}_6(\mathbb F_p).
\]
In particular semistability at all primes through 31 suffices for the
small primes in the question. No ERH or three-torsion hypothesis is needed.
It suffices to have three individually \(\mathbb Q_q\)-rational
Weierstrass points at each additive \(q\), possibly different triples.

### Separation of the marks

Here is a local description also useful with just one mark. At an odd
prime \(q\), put a rational branch point at infinity. The quotient is a
projective line since it has a rational point. Write
\[
          y^2=c\prod_{i=1}^7(x-r_i).
\]
By [Dokchitser–Dokchitser–Maistret–Morgan, Theorem 10.3(3)](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf)
potential good reduction of the curve excludes proper clusters of
cardinality \(2,\ldots,6\). Thus **every** \(v_q(r_i-r_j)\) for
\(i\ne j\) is the same. Otherwise a disc centred on an endpoint of a
closer pair, with depth greater than the minimum, cuts out a prohibited
cluster. The Jacobian criterion alone in Theorem 10.3(6) is weaker.

Over a finite Galois extension, translate by one root and divide the
coordinate by a difference of two roots. The new roots are integral and
distinct on reduction. Rescale \(y\) by a square root of the new leading
coefficient. The resulting monic equation gives a smooth proper double
cover, using \(1/x,y/x^4\) on the other chart in the new coordinates.
Hence the eight branch points remain distinct. The inertia action on
the geometric fibre commutes with the hyperelliptic involution \(\iota\),
descends to a projectivity, and acts on the branch points by the
original permutation. This follows also directly by changing the two
chosen roots in the normalization, an affine change with unit slope.
By [Dokchitser–Dokchitser–Morgan, (1.2) and Theorem 1.5](https://arxiv.org/pdf/1809.10208v2#page=2)
the fibre action gives the inertia action on \(T_\ell J\) for
\(\ell\ne q\). The dual graph is a point.

Three fixed marks force the identity on the quotient. The kernel on
the double cover is \(\{1,\iota\}\), and \(\iota\) acts by \([-1]\)
on the Jacobian since \(P+\iota P\sim 2\infty\). In fact the two
finite rational marks can be used in the normalization itself.
Now the affine coordinate is defined over \(\mathbb Q_q\), and the
normalized monic polynomial belongs to \(\mathbb Z_q[x]\) with unit
discriminant. Removing the leading squareclass gives a quadratic twist
\(J'\) with good reduction **over \(\mathbb Q_q\)**. This proves the
scalar assertion away from the residue characteristic and provides
the twist without a global choice of coordinates.

### The residual prime

For every \(p\), the generic representations satisfy
\(J'[p]\simeq J[p]\otimes\epsilon\) for the local quadratic character
of the leading squareclass. The isomorphism over the quadratic field
changes by \(\iota\) under the nontrivial automorphism, giving this
formula directly. Thus the tensor on \(J'[p]\) is
\((U\otimes\epsilon)\otimes W\) with exactly the same \(\tau\).

* At \(q\ne p\), good reduction makes \(J'[p]\) unramified. A tensor
  acting trivially has scalar factors, and the only scalar in
  \(\mathrm{SO}_3\) for odd \(p\) is 1.
* At \(q=p\), apply the [local tensor proposition](ABELIAN_THREEFOLD_TENSOR_INERTIA.md#the-local-calculation)
  to \(J'/\mathbb Q_p\), with \(e=1\) and \(p>11\). It kills the
  projective action on \(W\), hence \(\tau(I_p)\). In fact inertia
  on \(J[p]\) itself is **not scalar**. Its multiplier is cyclotomic
  and surjects onto \(\mathbb F_p^\times\) on \(I_p\), whereas scalar
  multipliers are squares.

The same proposition and the prime-to-\(p\) semistable argument of the
alternative already cover all other places. So the field cut out by
\(\tau\) is everywhere unramified at finite places over \(\mathbb Q\).
Minkowski forces it to be trivial, contrary to the simple subgroup in
the alternative. Symplectic containment and the surjective cyclotomic
multiplier prove the theorem.

Equivalently one can twist globally by
\(\prod_{q\ {\rm additive}}(-1)^{(q-1)/2}q\). This signed squarefree
integer is \(1\bmod4\), so the twist is unramified away from the
indicated odd primes. At each of them its character agrees on inertia
with the local correcting character, since a unit squareclass gives
at most an unramified quadratic extension. The result is everywhere
semistable. In particular these marked Jacobians fall into the
quadratic twists of the semistable case.

## One mark and three-torsion

**Proposition (Exactly cubic inertia).**

At \(q>7\) suppose \(C/\mathbb Q_q\) acquires smooth proper reduction,
has one rational Weierstrass point and \(J[3]^{I_q}\ne0\).
Either \(J\) has good reduction or the inertia image on every
\(T_\ell J\), \(\ell\ne q\), has order three, with polynomial
\[
                        (T^3-1)^2.
\]
In the latter case the branch permutation has type \(1^2 3^2\).
In a large-\(p\) exceptional tensor, \(\#\tau(I_q)=3\) in this case
**including \(q=p\)**.

Indeed the image on the smooth geometric fibre \(X\) embeds modulo
\(\iota\) into permutations of the seven finite marks. The kernel of
that permutation action has order at most two by the three-point
argument. For \(q>7\) the image is therefore tame cyclic. It cannot
contain \(\iota\) because \(-1\) fixes no nonzero vector on \(J[3]\).
Thus its order equals the order of its projective action. If trivial,
good reduction follows from the same unramified Tate module criterion
as in the [smooth reduction argument](ABELIAN_THREEFOLD_FROBENIUS_WEIGHTS.md#split-frobenius-at-order-four).

Otherwise over the algebraically closed residue field a generator is
conjugate on the line to \(x\mapsto\lambda x\) of order \(h>1\).
It has two fixed points and every other orbit has length \(h\).
One fixed point is marked. If the second is unbranched then \(h=7\).
The lift fixes the marked point and both points over the other fixed
value, since it has odd order. Tame Riemann–Hurwitz gives quotient
genus zero from \(4=7(2g'-2)+3\cdot6\). Hence on the rational
3-adic Tate module the sum \(1+s+\cdots+s^6\) for the generator
\(s\) vanishes by pullback and norm to the quotient. This integral
identity reduces modulo three and acts as 7 on a fixed vector,
a contradiction.

If both fixed points are branched, \(h\mid6\). An involution on the
line fixing a branch point has only order-four lifts. At that point
a local parameter on the line pulls back to a square of a parameter
upstairs. The derivative of the lift therefore squares to \(-1\),
so its square is the nontrivial deck transformation. Thus even \(h\)
is impossible by applying this to the involution in the projective
group. In particular the order-four row surviving the
[general three-torsion test](ABELIAN_THREEFOLD_FROBENIUS_WEIGHTS.md#three-torsion-and-inertia)
cannot occur here.

This leaves \(h=3\). The two fixed points give
\(4=3(2g'-2)+2\cdot2\), so \(g'=1\). Pullback and norm show that
the invariant dimension is two, as in the
[smooth quotient proof](ABELIAN_THREEFOLD_FROBENIUS_WEIGHTS.md#smooth-curve-quotients).
The other characters have equal multiplicities by the pairing.
This gives the stated polynomial and excludes semistability.

For \(q\ne p\) reduce this order-three action modulo \(p>3\).
For \(q=p>31\) instead use the
[tame descent proposition](ABELIAN_THREEFOLD_TENSOR_TESTS.md#recovering-the-same-orders-at-the-residual-prime)
over \(\mathbb Q_p\) with auxiliary module \(V_3J\).
In both cases the six labels are the products of two labels with
\(1,z,z^{-1}\), where \(z\) has the actual order of \(\tau(I_q)\).
The order divides three, and \(z=1\) would make every multiplicity a multiple
of three. Each is two. Thus the orthogonal image has order three.
The auxiliary two-dimensional order may be 1 or 3. This uses descent over the tame cubic extension at \(p\), avoiding
an identification of generic and auxiliary inertia eigenvalues.

### What the fixed vector measures

Let \(W_0,W_\infty\) be the two ramified fixed points of the cubic
action and \(\pi:X\to E=X/\langle s\rangle\) the quotient, with
origin \(O=\pi(W_\infty)\). Then
\[
               J(X)[3]^{\langle s\rangle}=\pi^*E[3]
                    \simeq\mathbb F_3^2.
\]
To see this without averaging in characteristic three, represent a
fixed nonzero class by \(D-eW_\infty\) with \(D\) effective and \(e\)
minimal. Riemann–Roch gives \(e\le3\). There is only one such \(D\),
since two independent sections give one vanishing at \(W_\infty\).
Thus \(D\) is \(s\)-stable and avoids \(W_\infty\). A divisor supported
on \(W_0\) gives only two-torsion. Hence \(D\) is a free orbit of
length three and the class is \(\pi^*(P-O)\).

Pullback on \(E\) is injective. For \(P\ne O\), a function with divisor
\(\pi^*P-3W_\infty\) would have a pole of order three at a Weierstrass
point. On the septic model the functions with pole bounded by
\(3W_\infty\) are spanned by \(1,x\), as \(x,y\) have pole orders
2 and 7. This proves the formula. The same proof of injectivity
works in characteristic zero. In particular three independent
inertia-fixed three-torsion classes rule out the additive case.

### The remaining global obstruction

**Corollary (One-mark restrictions and ranges).**

Assume \(C/\mathbb Q\) has a rational Weierstrass point,
\(J(\mathbb Q)[3]\ne0\), \(\operatorname{MT}(J)=\operatorname{GSp}_6\),
and at every additive prime \(q\) we have \(q>7\) and potential smooth
reduction of \(C\). Put \(R=\prod_{q\ {\rm additive}}q\).
In the exceptional alternative the field \(F\) cut out by \(\tau\)
is totally real with
\[
       \operatorname{Gal}(F/\mathbb Q)=\mathrm{PSL}_2(\mathbb F_p),
       \qquad \operatorname{rd}(F)=R^{2/3}.
\]
These restrictions apply even for varying support containing \(p\).
Uniform full residual image follows in each of these cases.

* The branch permutation group contains no element of type \(1^2 3^2\).
  For instance a rational unordered pair among the other seven marks
  suffices, since the two-element set would have to be fixed pointwise.
  Three independent rational three-torsion classes also suffice by the
  fixed-space computation. Both criteria force semistability everywhere.
* \(R\le474\) unconditionally, or \(R\le3159\) under the Dedekind ERH
  input of the [weighted test](ABELIAN_THREEFOLD_FROBENIUS_WEIGHTS.md#retaining-the-local-weights).
  With at most one additive prime these give \(q<479\) and \(q<3163\),
  respectively.

Indeed all finite inertia images have order 1 or 3, and exactly the
additive places ramify, tamely. The different exponent is then 2 at
each ramified place, giving the displayed root discriminant. The
quotient by \(\mathrm{PSL}_2\) is unramified at every finite place
and hence trivial by Minkowski.

For the real place use the [double-cover obstruction and reciprocity](ABELIAN_THREEFOLD_TENSOR_TESTS.md#odd-projective-images-at-fixed-ramification)
for \(\mathrm{SL}_2(\mathbb F_p)\to\mathrm{PSL}_2(\mathbb F_p)\).
At an unramified prime lift Frobenius arbitrarily. At a ramified prime
lift tame inertia to its unique lift of order three and lift Frobenius
arbitrarily. The relation \(PsP^{-1}=s^q\) still holds by uniqueness
of the odd-order lift. This defines a continuous lift through the tame
quotient, including at \(q=p\). Thus every finite local obstruction
vanishes. Reciprocity forces vanishing at infinity as well, so complex
conjugation is trivial projectively since a nontrivial projective
involution lifts to order four. This argument needs no fixed-support
weight-one theorem.

For the numerical assertions, if exceptional \(p\) were unbounded the
degrees would tend to infinity. On the indicated bounded products we
can pass to a constant support. Keeping only the real term in the
weighted test gives
\[
 R\ge(4\pi e^{1+\gamma})^{3/2}>474,\qquad
 R\ge(8\pi e^{\pi/2+\gamma})^{3/2}>3159
       \quad\text{in the ERH case}.
\]
For \(R=1\) use Minkowski directly. These sufficient inequalities
leave unrestricted products open.

## A local tensor with cubic inertia at the residual prime

**Proposition (Local realization).**

For every prime \(q>31\) with \(q\equiv11\bmod12\), the curve
\[
                   D_q:\quad y^2=x^7+q^4x
\]
over \(K=\mathbb Q_q\) has rational Weierstrass points, nonzero
\(\operatorname{Jac}(D_q)(K)[3]\) and potential smooth reduction. For **every** \(p>3\),
including \(p=q\), its \(p\)-torsion admits a symplectic tensor
decomposition over \(\mathbb F_p\) with orthogonal inertia of order
three. This is a local example with extra geometric endomorphisms.

Put \(\lambda^3=q\). The substitution
\((x,y)=(\lambda^2 X,\lambda^7 Y)\) gives the good curve
\(X_0:Y^2=X^7+X\). The degree-three map
\((x,y)\mapsto(x^3,xy)\) on \(D_q\) has target
\(v^2=u^3+q^4u\), isomorphic over \(K\) to \(E_0:v^2=u^3+u\).
It is geometrically the cubic quotient above. Since \(q\equiv3\bmod4\),
pairing \(u\) with \(-u\) gives \(\#E_0(\mathbb F_q)=q+1\).
This is divisible by three, so a nonzero three-torsion point lifts by
good reduction and pulls back injectively.

Here are the pairing and descent details. On \(X_0\) use
\[
 r(X,Y)=(\zeta X,\zeta^{-1}Y),\quad
 s(X,Y)=(1/X,Y/X^4),\qquad \zeta^3=1,\quad\zeta\ne1.
\]
They satisfy \(srs=r^{-1}\). The quotient maps are
\[
 \pi_0=(X^3,XY):X_0\to E_0,\qquad
 \pi_1=(X+X^{-1},Y/X^2):X_0\to E_1,\quad
 E_1:v^2=u^3-3u.
\]
Compare [Novoselov, Theorem 1 and the odd-genus map on p. 6](https://arxiv.org/pdf/1902.05992v1)
for the finite-field formulas. Here the equations, invariance under
\(r,s\) respectively, and degrees 3 and 2 follow by substitution and
solving for \(X\).

Let \(i=\pi_0^*, j=\pi_1^*\), and \(j_a=r_*^a j\) for
\(a\in\mathbb Z/3\). Use pullback and pushforward as adjoints for
the Jacobian pairings. On \(E_0\) the involution induced by \(s\)
is \((u,v)\mapsto(1/u,v/u^2)\), acting as \(-1\) on its Jacobian
by its differential in characteristic zero. Since \(s_*j=j\),
\(i^\dagger j=0\), and then \(i^\dagger j_a=0\).
The identity \(ii^\dagger=1+r_*+r_*^2\) gives \(\sum j_a=0\).
We have
\[
 i^\dagger i=[3],\qquad
 j_a^\dagger j_b=\begin{cases}{[2]}&a=b,\\{[-1]}&a\ne b.\end{cases}
\]
Indeed \(s\) exchanges the two off-diagonal terms in the first row
and their sum is \(-[2]\), and rotation gives the other rows.

There is a \(K\)-isogeny \(E_0\to E_1\) of degree two. First map to
\(v^2=u^3-4u\) by \((u+1/u,v(1-1/u^2))\). This extends over the
poles and sends the origin to the origin. Then rescale using a fourth
root of \(3/4\). Quadratic reciprocity gives \((3/q)=1\), and
\(q-1\equiv2\bmod4\) makes every residue square a fourth power.
Hensel lifting applies. Composing all \(j_a\) with this isogeny
doubles their Gram entries. Thus \(i,j_0,j_1\) after composition
have Gram determinant \(3\cdot(4^2-2^2)=36\). For \(p>3\) they
identify the full torsion with \(E_0[p]\) tensored with a
three-dimensional symmetric space (one line and three generators
with sum zero).

Transport these maps to \(D_q\) by the displayed scaling. Galois
fixes the first map and permutes the other three. In fact if
\(g\lambda/\lambda=\zeta^b\) and \(g\zeta=\zeta^c\), the scaling
is changed by precomposition with \(r^{-b}\), so the indices go
to \(ca-b\). Inertia cycles the three indices, preserving the
Gram form. Absorb the determinant sign of the orthogonal action
into both factors to normalize the second to \(\mathrm{SO}_3\).
This leaves the order-three action unchanged. All maps used are
in characteristic zero and the Gram determinant is a unit at
\(p=q\) as well. This verifies compatibility for the entire local
decomposition group.

## Families over the rationals

**Proposition (Unbounded additive support).**

Both marking conditions occur with full Mumford–Tate group over
\(\mathbb Q\) and arbitrarily many additive primes above 31. In the
one-mark examples the indicated mark is the **only** rational one
and the Jacobian has a nonzero rational three-torsion point.

### Three marks by quadratic twisting

Start with
\[
  y^2+x(x-1)y=x(x-1)(x^5+x+1).
\]
Its branch points include \(0,1,\infty\). At two the only possible
affine singularities have \(x=0,1\), hence \(y=0\), and the derivative
in \(x\) is nonzero at both. In this example and the next the other
chart \(1/x,y/x^4\) is smooth at infinity by the monic term of degree
seven on the right. The two charts give a finite flat double cover
of the projective line.

At odd primes complete the square with branch polynomial
\[
 f=x(x-1)(4(x^5+x+1)+x(x-1)).
\]
Its discriminant is \(2^{12}3^2 11^2\cdot105701\), with last factor
prime. At 3 and 11 the gcd with \(f'\) has degree one. At 105701
the same follows from discriminant valuation one, since the nullity
of the Sylvester matrix modulo the prime is at most that valuation.
Thus the bad fibres are geometrically integral with one ordinary node.
Such a stable model gives semistable Jacobian by
[Deligne–Mumford, Theorems 2.4–2.5](https://www.numdam.org/item/PMIHES_1969__36__75_0.pdf#page=16).
The verification of full Mumford–Tate group is below.

Choose any finite set of primes \(q>31\) avoiding 105701 and twist
by the product of their signed primes as above. Elsewhere the twist
is unramified, preserving semistability. At each selected prime the
curve becomes smooth over the quadratic extension and the Jacobian
has nontrivial scalar inertia of order two on auxiliary Tate modules.
The marks persist, and the geometric isomorphism preserves the
Mumford–Tate group.

### One mark with rational three-torsion

Take \(d\) a positive squarefree product of primes above 31, with
\(d\equiv1\bmod7\). There can be arbitrarily many factors, for example
by choosing primes \(1\bmod7\). Consider
\[
 C_d:\quad y^2+d^3xy=x^7-3d^2x^4+3d^4x+d^6.
\]
Write \(Y=y+d^3x/2\), so \(4Y^2=g_d\), where
\(g_d=4(x^7-3d^2x^4+3d^4x+d^6)+d^6x^2\).
Modulo seven this septic is irreducible. Thus the curve is smooth
over \(\mathbb Q\) and infinity is the only rational branch point.

Put \(A=d^3(1+x^2/2)\). The identity
\[
                   (A+xY)(A-xY)=(d^2-x^3)^3
\]
gives a rational three-torsion class. Indeed the factors have no common
finite zero since \(x^2=-2,\ x^3=d^2\) would give \(d^4=-8\).
The three roots of \(x^3=d^2\) are distinct and unbranched, and above
each the first factor has a triple zero on one sheet. Its pole at
infinity has order nine. Dividing its divisor by three gives a
nonprincipal rational divisor, since a function with pole order three at infinity cannot exist.

If \(q\mid d\) take \(\lambda^3=d\) and substitute
\(x=\lambda^2 X,\ Y=\lambda^7 Z\). The equation becomes
\[
  4Z^2=H_t(X)=4(X^7-3X^4+3X+t)+t^2X^2,\qquad t=\lambda^4.
\]
Modulo the uniformizer the right side is \(4X(X^6-3X^3+3)\)
with distinct roots. The extension is totally ramified of degree
three and the descent on the geometric fibre rotates \(X\) by a
primitive cube root. Thus the inertia image is nontrivial and
cubic. The same model calculation works at every divisor of \(d\).

At two the affine fibre has just one singular point \((0,1)\)
with tangent cone \((y-1)^2+x(y-1)\). It is geometrically integral
because there is a single smooth point above infinity, and all
components of the finite flat cover must dominate the line.
At any odd prime away from \(d\), use the same normalized equation
over the algebraic closure of the residue field, now with \(t\ne0\).
A triple or higher root would be nonzero. Put \(v=X^3\). From
\(2H_t-XH_t'=0,\ XH_t''-H_t'=0\), and then \(H_t'=0\), we obtain
\[
  2t=X(5v^2-6v-3),\quad 35v^2-24v-3=0,\quad
  (v-1)^3(25v^2+15v-24)=0.
\]
The middle polynomial takes value 8 at 1. The resultant of the two
quadratics is \(-2^3 3^4 5^2 7\). At 3 the middle equation forces
\(v=0\), and at 5 the last quadratic is a nonzero constant.
At 7 the middle equation gives \(v=-1\), hence \(t=4X\),
so \(d^4=t^3=-1\bmod7\), impossible. Thus the odd fibres here
have only simple or double roots, giving integral nodal or smooth
curves. Integral nodal fibres of arithmetic genus three are stable
in this setting, including when the normalization is rational and
has six points over three nodes. This proves semistability away
from \(d\). At 3 the polynomial reduces to \(x^7+x^2+1\)
and has precisely one double root, at 1.

### Checking the Mumford–Tate hypothesis

For each untwisted model just studied, the single node at 3 gives
toric rank one. Indeed identifying two points on a connected
normalization adds one gluing parameter in \(\mathbb G_m\).
Resolving a node of thickness greater than one subdivides the loop
without changing its rank. By the
[semistable Tate filtration](ABELIAN_THREEFOLD_FROBENIUS_WEIGHTS.md#passing-to-actual-equalities)
the invariants on \(V_\ell J\) have codimension one for \(\ell\ne3\).
A nontrivial inertia element is then a transvection since it fixes a
hyperplane and preserves the symplectic form.

Here are a good prime \(r\), an auxiliary prime \(\ell\), the three
curve point counts over extensions of degrees 1 through 3, and the
arithmetic Frobenius polynomial on \(V_\ell J\).

| Model | \(r\) | \(\ell\) | Counts | Polynomial |
|---|---:|---:|---|---|
| Three marks before twisting | 13 | 7 | 13, 179, 2254 | \(T^6-T^5+5T^4+14T^3+65T^2-169T+2197\) |
| \(C_d,\ d\equiv1\bmod 7\) | 7 | 23 | 11, 55, 359 | \(T^6+3T^5+7T^4+17T^3+49T^2+147T+343\) |

Indeed the power sums are \(r^j+1-\#C(\mathbb F_{r^j})\)
by the curve trace formula ([Dokchitser–Dokchitser–Morgan, Remark 1.7](https://arxiv.org/pdf/1809.10208v2#page=2)).
Newton identities and reciprocity give the table. Both polynomials
are irreducible modulo the indicated \(\ell\) and have nonzero trace.

To justify this test, let \(F\) be that Frobenius and \(v\) the
transvection direction. The six vectors \(v,Fv,\ldots,F^5v\)
are a basis by irreducibility over \(\mathbb Q_\ell\).
Use the entire orbit \(F^jv,\ j\in\mathbb Z\), joining two vectors
if their symplectic pairing is nonzero. The spans of its connected
components are mutually orthogonal and form a direct sum since the
whole form is nondegenerate. Frobenius permutes them transitively.
More than one summand would give trace zero. Thus the graph is connected.

The Lie algebra of the Zariski closure contains each square
\((F^jv)^2\) under \(\mathfrak{sp}\simeq\operatorname{Sym}^2 V_\ell J\)
by taking powers of the transvection and conjugating. Bracketing
squares at adjacent vertices gives their symmetric product up to
a nonzero factor. Induct along shortest paths. For vertices \(a,c\)
at distance at least two and predecessor \(b\) of \(c\), the bracket
of \(ab\) with \(c^2\) gives a nonzero multiple of \(ac\) since
\(\langle a,c\rangle=0\) and \(\langle b,c\rangle\ne0\).
Thus the Lie algebra contains all of \(\mathfrak{sp}_6\).
The cyclotomic multiplier gives the remaining dimension.
The connected monodromy group lies in the Mumford–Tate group
by [Zywina, Proposition 2.11](https://arxiv.org/pdf/1910.14171#page=7),
using [Deligne, Proposition 2.9 and Theorem 2.11](https://jmilne.org/math/Documents/Deligne82.pdf)
on Hodge tensors. Polarization gives the reverse containment in
\(\mathrm{GSp}_6\), proving equality in both rows.

## Evidence and open question

Run `gp -fq research/arithmetic/verify_threefold_marked.gp` from
the repository root. The [exact checker](verify_threefold_marked.gp)
with PARI/GP 2.15.4 reproduced the displayed discriminant, gcd tests,
norm, elimination, point counts and irreducibility tests. It counts
points directly by enumerating each field and testing squares. It
also verifies the numerical product bounds with rational arithmetic.
It uses Machin's formula and alternating arctangent sums for
\(\pi>3.14159\), and \(H_{65535}-16\log2>0.5772\) for a lower
bound on \(\gamma\), bounding the log series tail by a geometric
series. For each squared threshold it truncates the exponential
from below through degree 40. These are internal finite checks.
Independent review of the twist at \(p\), cubic descent, pairing
calculation and family arguments is pending.

The examples separate three questions. The global \(C_d\) disprove
scalar inertia with one mark and three-torsion under the full
geometric hypotheses. They have uniform large-prime image themselves
by [toric rank one at the fixed prime 3](ABELIAN_THREEFOLD_FROBENIUS_WEIGHTS.md#positive-toric-rank).
The local curves \(D_q\) demonstrate a compatible ramified tensor, without
a large global projective image. It remains to exclude an **occurring**
totally real \(\mathrm{PSL}_2\) tensor with exactly cubic inertia at
every additive prime for unrestricted \(R\), even for one moving prime.
Neither example contradicts that uniformity statement.
