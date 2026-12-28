# Marked Weierstrass points and threefold uniformity

Three individually rational Weierstrass points remove the restriction on
both the size and the number of additive primes. The key is that a quadratic
twist giving good reduction leaves the orthogonal projection unchanged,
even at the residual prime.

One rational Weierstrass point and a nonzero rational three-torsion class
give a different conclusion. **Every additive prime in the stated range
then has cubic inertia**, and in a putative exceptional tensor the
orthogonal factor must ramify there. The [support of each rational
three-torsion line](#cubic-support-fields) detects every such prime
by total ramification. With two independent classes, the four cubic
fields can exclude all additive primes or share arbitrarily many,
even with joint Galois group \(S_3^4\).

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

### Cubic support fields

**Theorem (Specialization of the support).**

Fix the rational Weierstrass point \(W_\infty\). For any
\(0\ne P\in J(\mathbb Q)[3]\) there is exactly one effective divisor
\(D_P\) of degree three representing \(P+3W_\infty\). At every
additive \(q>7\) where \(C\) acquires smooth proper reduction, its
three geometric points specialize bijectively and equivariantly to a
single free orbit of cubic inertia. In particular all three are
distinct and inertia acts through the **same quotient** as on the
smooth fibre. The orbit assertion also holds locally for an
inertia-fixed class.

The septic norm description in
[Lupoian, Proposition 1](sources/lupoian-genus-three-three-torsion-2210.02225v4.pdf)
is a useful comparison for computing the divisor. We need minimality
in both characteristics and compatibility of the actual effective
divisors with specialization. Here are the details.

Over either algebraically closed field, Riemann–Roch gives an
effective representative after adding at most three copies of
\(W_\infty\). If the least number \(e\) is at most two, a function
realizing the triple has poles bounded by \(6W_\infty\), hence is a
polynomial in the septic coordinate \(x\). Its finite zeros occur in
hyperelliptic pairs with even multiplicity at branch points. Dividing
by three preserves the pairs and the even multiplicities, so the
original class vanishes. Thus \(e=3\). Two independent sections would
give one vanishing at \(W_\infty\), contradicting minimality. This
proves uniqueness, hence descent, and also excludes a conjugate pair
in \(D_P\), including a doubled branch point. The cubic
\[
           U_P(T)=\prod_{A\in D_P}(T-x(A))
\]
counts multiplicities. Its roots distinguish the distinct support
points and have the same residue fields, by Galois equivariance.
Also \(D_{-P}=\iota D_P\), so the cubic depends only on the line.

Take the smooth model above over a finite Galois extension also
splitting the divisor. By properness its points and the mark extend
to sections. Their signed sum defines a relative degree-zero line
bundle whose restriction to the special fibre represents
\([\overline D_P-3\overline W_\infty]\), counting any collisions with
multiplicity. This is Jacobian specialization by
[Bosch–Lütkebohmert–Raynaud, Theorem 9.5/4(b)](sources/bosch-lutkebohmert-raynaud-neron-models-jacobian-excerpt.pdf#page=3)
(the model is regular with a smooth geometrically integral fibre of
multiplicity one). It is injective on three-torsion by
[Serre–Tate, §1, Lemma 2](sources/serre-tate-good-reduction-1968.pdf#page=5)
over the good extension, since \(q\ne3\). Transport of sections and
line bundles commutes with the semilinear descent action, including
inertia over the original field.

The specialized class is therefore nonzero and fixed. By the
[fixed-space argument](#what-the-fixed-vector-measures) its unique
effective representative is the pullback of a nonzero point of
\(E[3]\), a free orbit of three distinct points away from the mark.
It must equal \(\overline D_P\). No loss of degree, repetition or
cancellation is possible. Equivariance now gives the assertion in
characteristic zero.

**Corollary (A uniformity test using cubics).**

Suppose \(C/\mathbb Q\) has the rational mark, nonzero rational
three-torsion and potential smooth curve reduction at **every**
additive prime, all \(q>7\). Write \(R\) for their product.
If any \(U_P\) is reducible, including repeated support, there are
no additive primes. Otherwise let \(K_L\) be the field of a point
of \(D_P\) for \(L=\langle P\rangle\), defined up to conjugacy.
It is cubic. For every additive \(q\) and every \(L\),
\[
 q\mathcal O_{K_L}=\mathfrak q^3,\qquad
 v_q(\operatorname{disc}K_L)=2,\qquad
 R^2\mid\gcd_L|\operatorname{disc}K_L|.
\]
Indeed inertia transitivity implies local degree three and residue
degree one (the unramified part would give separate orbits). A
uniformizer generates this totally ramified local extension, with an
Eisenstein cubic as minimal polynomial and integral power basis.
The derivative has valuation two upstairs since \(q>3\), giving the
discriminant assertion. These are **field** discriminants. A polynomial
discriminant can acquire extra factors from the index.

Consequently, if there is no common totally ramified prime
\(q>7\), the Jacobian is everywhere semistable. In either exclusion
case, assuming \(\operatorname{MT}(J)=\operatorname{GSp}_6\),
the [threefold alternative](ABELIAN_THREEFOLD_TENSOR_INERTIA.md)
gives uniform full residual image under its global inputs, with no
bound on the support fields. More generally one may use the product
of the surviving candidate primes in the numerical tests below.
For each \(K_L\) the Jacobian becomes everywhere semistable over
\(K_L\), even when the test leaves primes. At an additive place the
local inertia subgroup fixing the chosen point is exactly the kernel
on the smooth fibre, so the Jacobian acquires good reduction there.
For a large exceptional tensor under the Mumford–Tate hypothesis,
the same inertia kernel kills \(\tau\), since the cyclic tame
quotient of order three is unique, even for \(q=p\).
Thus an exceptional field \(F\) as below gives \(FK_L/K_L\)
unramified at every finite place with the same simple group, since
the normal closure of a cubic is solvable.

### Four lines at once

**Proposition (Joint local test).**

Take two independent classes \(P,Q\). Use all four lines represented
by \(P,Q,P+Q,P-Q\). At any additive \(q\) as above, \(q\equiv1\bmod3\).
All four completions are cyclic totally ramified cubics. Their
isomorphism classes can be tested together as follows.

Put the second inertia-fixed branch at zero. It is rational over
\(\mathbb Q_q\), since the decomposition group preserves the two
fixed branches and fixes infinity. Make the septic monic over
\(\mathbb Q_q\) by scaling \(x,y\). Let \(d\) be the common valuation
of the branch differences. The six nonzero roots have valuation \(d\)
and inertia orbits of size three, so \(3d=h\in\mathbb Z\).
If \(d\) were integral, scaling by \(q^d\) would give distinct
residues fixed by inertia, which is impossible. Write \(\lambda^3=q\).
Then \(h\) is even. Otherwise making the scaled septic monic by
dividing \(y\) by a square root of \(\lambda^{7h}\) would introduce
an inertia involution over the maximal unramified field extended by
\(\lambda\), acting by \(\iota\) on the good fibre.

With \(X=x/\lambda^h,\ Y=y/\lambda^{7h/2}\), the reduced equation and
quotient are
\[
 Y^2=X^7+aX^4+bX,\qquad
 (u,v)=(X^3,XY),\qquad E:\ v^2=u^3+au^2+bu .
\]
Indeed the nonzero roots reduce in two triples under
\((X,Y)\mapsto(zX,z^{-1}Y)\) for \(z\) a primitive cube root.
Only powers \(1,4,7\) survive, with coefficients in \(\mathbb F_q\).
The scaling characters cancel on \(u,v\), so descent there is
ordinary residue Galois action. By injectivity of pullback the two
specialized classes give a basis of \(E[3](\mathbb F_q)\).
In particular the four projected triples reduce in the \(X\)
coordinate to the roots of \(X^3-u_i\), where the \(u_i\) are the
four distinct roots of
\[
 3u^4+4au^3+6bu^2-b^2=0.
\]
This follows by equating the tangent doubling abscissa to \(u\)
at a point with \(v\ne0\). The quartic discriminant is
\(-3(48b^2(a^2-4b))^2\). Its splitting forces \(-3\) square and
hence \(q\equiv1\bmod3\).

For any unit lifts \(\widetilde u_i\), the four fields locally are
\[
              \mathbb Q_q\big(\sqrt[3]{q^h\widetilde u_i}\big).
\]
Indeed for a support abscissa \(x_i\) the ratio
\(x_i^3/(q^h\widetilde u_i)\) is a principal unit, hence a cube
by Hensel in its field. The indicated radical already has degree
three. The fields are cyclic since \(\mu_3\subset\mathbb Q_q\).
Two coincide exactly when \(u_i/u_j\) is a cube. Otherwise their
compositum contains an unramified cubic from the unit ratio and
cannot itself be totally ramified of degree three. Thus one may
enumerate smooth \(a,b\) over the residue field, require four
nonzero roots giving nonzero square values of the cubic, and compare
the four local fields for a common \(h\bmod3\), allowing permutations.
For example the [finite test](verify_threefold_marked.gp) over all
\(q(q-1)\) pairs with \(b\ne0\) leaves three smooth pairs at 13
and nine at 19. Grouping the four roots by their cube classes gives
multiplicities \(2+2\) in every case at 13 and \(2+1+1\) at 19.
Thus even four totally ramified completions with the wrong pattern
exclude an additive prime.

The [two families below](#two-families-with-four-cubic-fields)
show both outcomes of the common ramification test. Even joint
Galois group \(S_3^4\) allows arbitrarily many shared additive primes.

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

### An infinite family with reducible support

**Proposition (One line with reducible support).**

For every integer \(t\equiv1\pmod{462}\) the curve
\[
 y^2+txy=x^7-3x^4+3x+t
\]
has only one rational Weierstrass point, full Mumford–Tate group,
everywhere semistable Jacobian and rational three-rank exactly one.
Its support cubic is \(x^3-1\).

Indeed put \(Y=y+tx/2\). The norm of \(1+tx^2/2+xY\) is
\((1-x^3)^3\). The two sheets are separated over the three roots,
since \(t^3\ne-8\). The pole-order argument above proves the claim
about the class. The completed equation is \(4Y^2=H_t(x)\) from
the one-mark family. At two the integral equation has the same
reduction. At odd primes with \(t\ne0\) in the residue field, the
same elimination excludes triple roots (at seven use \(t=1\)).
When \(t=0\) in the residue field, the prime is greater than three
and \(H_0=4x(x^6-3x^3+3)\) is squarefree. At three and seven we
recover the one-node and good fibres of \(C_1\), so the mark and
monodromy tests apply. At 11 the good fibre gives counts
\(16,110,1276\), hence Jacobian order \(1812\) by the same trace
formula. Exactly one factor of three divides this order.

On a fixed geometric curve there are finitely many choices of mark
and torsion line. The three distinct projected support points fix
the coordinate up to finitely many choices by requiring their set
to be the cube roots of unity. The monic branch polynomial in this
coordinate recovers \(t\) from its constant term. This gives
infinitely many geometric classes.

## Two families with four cubic fields

**Theorem (Common ramification can be absent or unbounded).**

There are two infinite families over \(\mathbb Q\) with exactly one
rational Weierstrass point, full Mumford–Tate group, and
\(J(\mathbb Q)[3]\simeq\mathbb F_3^2\). Each has infinitely many
geometric curve classes. All four supports are irreducible and the
joint Galois group of their splitting fields is \(S_3^4\) in both.

* In family A the first two fields have no common odd discriminant
  prime. The Jacobians are everywhere semistable.
* In family B every additive prime is greater than seven with potential
  smooth curve reduction. There can be arbitrarily many such primes,
  all totally ramified in all four fields. In particular there is a
  member with additive set exactly \(\{13\}\).

The idea is to construct **two** cubic norms with different linear
multipliers \(x,x-1\). Their difference must factor into two quintics.
A cubic change of variable finds the factors by linear equations.
We give the inputs and the exact checks for the two families. The
[checker](verify_threefold_marked.gp) uses rational polynomial
arithmetic in the parameter and finite tests at one integer per
family. The passage to infinitely many parameters is given below.

### Constructing both norms

Use indeterminate \(t\), and take the following monic quintic \(A(z)\)
and clearing factor \(m\) in the two rows.

\[
\begin{array}{c|l}
 \mathrm A & A=z^5+z^3-6z^2-6z-3+t,\quad m=t+3\\
 \mathrm B & A=z^5+(t^2-3t)z^4+(t^2-t-5)z^3
              +(4t-2t^2)z^2+(3-t^2)z-t\\
           & m=t^4-6t^3+12t^2-16t+18
\end{array}
\]

Choose \(B(z)\) with leading term \(-z^5\) and constant \(A(0)\)
so \(H=(z-1)AB\) has zero coefficients in degrees \(1,4,7,10\).
These four linear equations are nonsingular over \(\mathbb Q(t)\).
Write \(H=\sum_{j=0}^3(h_{3j}+h_{3j+2}z^2)z^{3j}\) and put
\[
 (U,V)=m\sum_{j=0}^3(-h_{3j},h_{3j+2})x^j(x-1)^{3-j},\qquad
 N_A=\operatorname{Res}_z(A,x-(x-1)z^3),
\]
with \(N_B\) defined likewise. Taking the product over
\(z^3=x/(x-1)\) gives
\[
 N_A N_B=x^2(V/m)^3-(x-1)^2(U/m)^3 .
\]
Indeed \(H=(z^2V-U)/(m(x-1)^3)\) on these roots and
\(\prod(z-1)=1/(x-1)\). Set
\[
 G_1=m^3(N_A+N_B)/(x-1),\qquad G_2=m^3(N_A-N_B)/x .
\]
Then the following expressions agree, and direct division gives
\(F,U,V,G_1,G_2\in\mathbb Z[t,x]\) of \(x\)-degrees \(7,3,3,4,4\).
\[
 F=\frac{G_1^2+4m^3 U^3}{x^2}
  =\frac{G_2^2+4m^3 V^3}{(x-1)^2}.
\]

On \(Y^2=F\), take the zeros of \(G_1+xY\) and \(G_2+(x-1)Y\)
above \(U,V\), respectively. Require smoothness, nonzero \(m\),
distinct coprime separable cubics avoiding the branch locus, and
\(U(0)V(1)\ne0\). The norm identities give triple zeros on one sheet
and the poles have order nine. As in the one-mark example the two
divisors give nonzero classes \(P,Q\), independent since the cubics
are different.

For \(j=-1,1\) interpolate \(T\) of degree at most five congruent
to \(-G_1/x\) modulo \(U\) and \(-jG_2/(x-1)\) modulo \(V\). Form
\[
 H_4=(T^2-F)/(UV),\qquad S_3=(-T)\bmod H_4,\qquad
 Z_j=(S_3^2-F)/H_4 .
\]
At the indicated specializations the degrees of \(T,H_4,Z_j\)
are \(5,4,3\). The residual four zeros of \(Y-T\) represent
\(-(P+jQ)\) after subtracting four infinities. Their conjugates
are zeros of \(Y-S_3\), leaving the divisor over \(Z_j\)
representing \(-(P+jQ)\) after subtracting three infinities.
This counts multiplicities by factoring the two norms, including at a
branch root where the zero on the curve is simple. Thus \(Z_j\)
is the support cubic up to scale. All these conditions persist
outside finitely many parameter values once verified at the seeds.

### The two specializations

Take \(t=2\) in A and \(t=3\) in B. For B one can use \(F/729\)
for reduction tests, rescaling the ordinate by 27. In the order
\(P,Q,P-Q,P+Q\), the four cubics in B, up to scale, are
\[
\begin{split}
 &-52x^3+130x^2-78x-9,\qquad -52x^3+52x^2+65x-66,\\
 &832x^3+1248x^2-3003x+1234,\qquad
 1300x^3-57629x^2+35100x+26820 .
\end{split}
\]
Their reciprocals are Eisenstein at 13. The values of
\(-13\) times constant over leading coefficient reduce to
\(1,3,-1,-3\). Hence locally there are two pairs of equal fields.
Indeed \(13x^3\) reduces to the indicated unit for each root,
\(-1\) is a cube and \(3\) is not. Globally all four differ.

In A the four cubics are irreducible modulo 59. In each row the
following primes have valuation one in the corresponding polynomial
discriminant and zero in the other three.

| Row | \(P\) | \(Q\) | \(P-Q\) | \(P+Q\) |
|---|---:|---:|---:|---:|
| A | 13 | 181 | 193 | 3938063 |
| B | 167 | 73 | 11 | 317 |

Thus the squareclasses are independent. In using \(Z_j\) we fix the
rational scalings giving primitive integral polynomials at the seed.
Irreducibility and these valuation tests persist on a sufficiently
small congruence class, by continuity of the formulas. Each Galois
group is \(S_3\). Inductively the intersection of the next splitting
field with the previous compositum is Galois. A nontrivial intersection
contains its quadratic subfield, whereas every quadratic character
of the previous product is a product of the sign characters.
Independence gives the claimed direct product.

Here are the additional finite checks. The septic is irreducible
modulo 29 in A and 31 in B. The node column gives an integral
one-node fibre with leading coefficient a unit. The good-prime
point counts and the indicated irreducibility test use the
[monodromy argument above](#checking-the-mumfordtate-hypothesis).

| Row | Node | \(r\) | Counts | Frobenius polynomial | \(\ell\) |
|---|---:|---:|---|---|---:|
| A | 7 | 11 | 11, 121, 1373 | \(T^6-T^5+14T^3-121T+1331\) | 19 |
| B | 17 | 19 | 22, 408, 6874 | \(T^6+2T^5+25T^4+52T^3+475T^2+722T+6859\) | 13 |

In each case the trace is nonzero and the polynomial at 1 has
3-adic valuation two, so specialization bounds the rational
three-rank by two. These checks also persist in a congruence class.

### Reduction at all primes

Here are the polynomial tests controlling the **whole** parameter
line away from finitely many primes. Write \(F=\sum c_i x^i\)
and use the following auxiliary polynomials.

| Row | \(D\) | \(S\) | \(T_0\) |
|---|---|---|---|
| A | \(1\) | \(t^2+7t+13\) | \(1\) |
| B | \(t^2+t+1\) | \(7t^2-38t+52\) | \(t^4-8t^3+16t^2-3t-12\) |

* Put \(f=F/D\in\mathbb Z[t,x]\). The gcd over \(\mathbb Q[t]\)
  of \(\operatorname{Res}_x(f,f')\) and
  \(\operatorname{Res}_x(f,f'')\), with \(x\)-derivatives and fixed
  degrees, is \(D^{12}S^9m^3T_0^3\) up to a nonzero constant.
  The nonconstant factors displayed are pairwise coprime.
  At each root of \(mT_0\) the degree drops to six and
  \(\gcd(f,f',f'')=1\) in the residue field in characteristic zero.
  Away from the displayed loci a degree drop would kill both
  resultants, as would a finite triple root. Thus away from \(DS=0\)
  the homogenized branch octic has at most double roots.
* Modulo \(S\), the quartic \(\sum_{i=0}^4 c_i x^i\) and the cubic
  \(\sum_{i=4}^7(c_i/S^{i-4})x^{i-4}\) have full degree and are
  squarefree. The divisions are integral.
* In B the orders of \(c_0,\ldots,c_7\) along \(D\) are
  \((1,1,2,2,2,3,3,3)\), and
  \(\sum_{j=0}^2 (c_{3j+1}/D^{j+1})X^{3j+1}\) is a squarefree
  septic modulo \(D\).

All assertions about coprimality or nonvanishing here persist over
algebraic closures modulo all but finitely many primes by clearing
denominators in Bézout identities, including in the indicated
quotient rings. Exclude also primes through seven. For an integer
parameter and any remaining prime \(q\) use the following cases.

1. Away from \(DS\), the double cover is smooth or nodal, counting
   infinity as a branch of the binary octic. A square branch form
   gives two rational components meeting in four nodes. Otherwise
   the cover is integral and stable as in the previous examples.
2. If \(s=v_q(S)>0\), four roots are integral with distinct residues.
   The other three have valuation \(-s\) and distinct residues after
   multiplication by \(S\), by applying Hensel to \(S^4 F(X/S)\)
   at the nonzero roots of the displayed cubic. All roots are
   unramified. The only nonsingleton clusters are the whole set
   and the four integral roots, at depths \(-s,0\). The leading
   coefficient has valuation \(3s\), so their \(\nu\)'s are
   \(3s-7s=-4s\) and \(3s-3s=0\). This gives semistability by
   [Dokchitser–Dokchitser–Maistret–Morgan, Definition 1.7 and Theorem 10.3(1)](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf).
3. If \(q\mid D\) in B, set \(\lambda^3=D(t)\),
   \(x=X/\lambda,\ Y=\lambda Z\). The valuations above give an
   integral equation reducing to the displayed smooth septic.
   If \(3\mid v_q(D)\) an unramified extension suffices. Otherwise
   inertia rotates \(X\) by a primitive cube root and the prime
   is additive, by the cubic action on the smooth fibre.

It remains to justify the congruence conditions at the finitely many
excluded primes. We verify the desired reduction at **every** prime
of each seed, so we need no estimate on the exceptional set in the
Bézout argument. Use \(F_*=F\) at the A seed and \(F_*=F/729\) at
the B seed.

* At two write \(Y_*=2y+h\) with \(h=x^3+x^2+x\).
  Then \(y^2+hy=(F_*-h^2)/4\) is integral. The homogeneous quartic
  for \(h\) has four simple geometric zeros including infinity.
  Singularities can only lie there. At such a singularity the mixed
  term in the tangent cone is nonzero, giving two distinct tangent
  lines. The cover is generically separable. If split, its two
  sections meet at all four zeros, again giving a stable fibre.
* At odd primes other than 31 for A or 13 for B, factor
  \(\operatorname{lc}(F_*)\operatorname{disc}(F_*)\).
  At each odd divisor in this range the reduction has degree at
  least six with no triple root. This is the first case above.
* At 31 for A the second test works with \(S(2)=31\). At 13
  for B the third works with \(D(3)=13\), giving
  \(Z^2=4X^7+6X\) for the scaled \(F_*\).

These are open conditions at each fixed prime, using the same fixed
rescalings and keeping the relevant valuations. Thus one progression
through each seed suffices for all exceptional primes and the earlier
finite tests. In A the discriminants of \(U,V\) are coprime over
\(\mathbb Q[t]\) and their integer values at 2 have gcd four.
A Bézout identity restricts every common prime to a fixed finite set.
Keep the seed residues at its odd members. Any prime ramifying in a
cubic field divides the discriminant of its integral binary cubic,
even when the leading coefficient vanishes modulo that prime. Indeed
a unit discriminant gives three distinct projective roots, lifting
over an unramified extension. This proves the claimed absence of
common odd ramification.

In B infinitely many primes divide values of \(t^2+t+1\). Given a
finite list, substitute a large multiple of their product to obtain
a value greater than one coprime to all of them. Outside the fixed
exceptions and the progression modulus the roots are simple.
At any finite selection of these primes impose valuation exactly
one by choosing a lift modulo the prime square. The Chinese remainder
theorem then gives infinitely many parameters with those additive
primes, after excluding the finitely many degenerate parameters.

Finally each fixed geometric curve allows only finitely many choices
of the mark and ordered classes. For each choice the two functions
with divisors \(3D_P-9W_\infty,3D_Q-9W_\infty\) are unique up to
scalars. Their odd parts under \(\iota\), divided by a generator
of the one-dimensional odd part of \(L(7W_\infty)\), single out the
base points \(0,1\). Together with infinity these determine \(x\).
Thus the monic normalization of \(U\) is fixed. Its constant term
is nonconstant in \(t\) in each row, so each geometric class occurs
only finitely often.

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
from below through degree 40. The same run checks the division
quartic and the two families by `fourlines`, including
both quintic systems, the two eliminations, the seed support fields,
discriminant witnesses and reductions. These are internal finite
checks. Independent review of the twist at \(p\), cubic descent,
specialization, pairing calculation and family arguments is pending.

The global \(C_d\) disprove
scalar inertia with one mark and three-torsion under the full
geometric hypotheses. They have uniform large-prime image themselves
by [toric rank one at the fixed prime 3](ABELIAN_THREEFOLD_FROBENIUS_WEIGHTS.md#positive-toric-rank).
The two four-field families likewise have a fixed
toric-rank-one witness, at 7 or 17. On the [whole rational lines
and an open set in marked moduli](ABELIAN_THREEFOLD_MOVING_WITNESSES.md),
moving witnesses give uniformity without bounding the additive
product, using the height inputs specified there. The open-set
argument allows a second possibility of two simple nodes and
leaves a proper closed subset untreated. The local curves \(D_q\) demonstrate
a compatible ramified tensor, without
a large global projective image. It remains to exclude an **occurring**
totally real \(\mathrm{PSL}_2\) tensor with exactly cubic inertia at
every additive prime for unrestricted \(R\), even for one moving prime.
These examples leave that uniformity statement open.
