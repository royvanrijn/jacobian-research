# Rational three-torsion stabilizes in two towers of hyperelliptic curves

The first cubic substitution on the [second marked octic](QUADRATIC_MIRROR_CLASS_RANK_FOUR_FROM_MARKED_OCTIC.md#a-second-marked-octic)
raises the rational three-rank from three to four. Every further
cubing leaves it at four. On the Levin–Yan–Wiljanen decic the
corresponding ranks are four and five, and the same ceiling of five
holds after a family of translations. Both conclusions hold even
over \(L=\mathbb Q(\zeta_9+\zeta_9^{-1})\).
This rules out one way of producing the [growing ranks needed for
specialization](QUADRATIC_THREE_RANK_GROWTH.md#specialization-without-a-rational-branch-point).
The key is that a new point at any height in this tower would give
a nontrivial point near the bottom of the filtration by powers of
the deck transformation minus the identity.

## A test on the first cubic cover

Let \(C/\mathbb Q\) be a smooth projective geometrically connected
curve and \(t\in\mathbb Q(C)\) a nonconstant function with simple
zeros and poles, all defined over a common extension of \(L\) of
degree at most two, with at least one individually defined over \(L\).
Fix \(c\in\mathbb Q^\times\).
Let \(C_n\) be the normalization in \(t=c u_n^{3^n}\), with
\(C_0=C,\ u_0=t/c\) and \(u_{n-1}=u_n^3\). Write \(J_n\) for its
Jacobian. The points \(P_{n,i}\) over the zeros and poles have
unchanged residue fields and are totally ramified, and \(u_n\) has orders \(\epsilon_i=1,-1\)
there. Indeed the simple zeros give Eisenstein extensions at every
step, also over the algebraic closure, and the poles work by inversion.

Write \(\Gamma\) for the action of \(\operatorname{Gal}(\overline{\mathbb Q}/L)\)
on the boundary points. Use the same space at each level,
\[
 H=\left(\{a\in\mathbb F_3^r:\textstyle\sum_i a_i=0\}/\langle\epsilon\rangle\right)^\Gamma,
 \qquad
 \partial_j(a)=\left[\sum_i \widetilde a_i P_{j,i}\right]
                  \pmod{3J_j(L)}.
\]
Here \(r\) counts all geometric boundary points. Average over
\(\Gamma\) modulo three to choose an invariant representative. Lift
with constant integers on each orbit, adjusting the sum to zero at
the chosen point over \(L\) by a multiple of three. The divisor of \(u_j\) accounts for the relation and changing lifts
changes the class by a triple.

**Proposition T1 (stabilization test).**

Suppose the geometric deck group of \(C_1/C\) fixes \(J_1(L)[3]\)
pointwise. Then the following are equivalent.

1. \(\partial_1\) is injective.
2. Pullback gives \(J_2(L)[3]=J_1(L)[3]\).
3. Pullback gives \(J_n(L)[3]=J_1(L)[3]\) for every \(n\ge1\).

*Invariant divisors.* For \(n\ge2\) take \(\pi:C_n\to C_1\)
of degree \(m=3^{n-1}\), with geometric cyclic group \(G\). Pullback
on Jacobians is injective. Indeed a principal pullback has a defining
function that is a deck eigenfunction, hence of the form
\(u_n^b\pi^*h\). Its boundary orders are multiples of \(m\), so
\(m\mid b\) and the function comes from downstairs.

As in [CK1](MARKED_CUBIC_BASE_CHANGE_RATIONAL_THREE_TORSION.md#a-ramification-divisor-criterion-for-the-cubic-prym),
a fixed class over the algebraic closure admits an invariant divisor.
A generator acts on the line bundle by a chosen lift whose \(m\)-th
power is a scalar. Rescale to make that power one and apply Hilbert 90
to obtain an invariant rational section. Off the boundary, every orbit
sum is a pullback. Recording coefficients at the boundary therefore gives
\[
 J_n(\overline{\mathbb Q})^G / \pi^*J_1(\overline{\mathbb Q})
 \simeq
 \{b\in(\mathbb Z/m)^r:\textstyle\sum_i b_i=0\}/\langle\epsilon\rangle .
\]
Indeed sum-zero lifts give representatives, and the eigenfunction
calculation gives exactly the relation shown. The module on the right
is free of rank \(r-2\) over \(\mathbb Z/m\), by eliminating one
coordinate with the sum and another with a unit entry of \(\epsilon\).

The identification respects Galois action by permutation of the
boundary points. Thus the \(L\)-invariants of its subgroup killed by
three are \(H\) embedded by multiplication by \(m/3\). A \(G\)-fixed
point of \(J_n(L)[3]\) has the form
\[
 \pi^*A+(m/3)\left[\sum_i\widetilde a_i P_{n,i}\right],
 \qquad 3A=-\left[\sum_i\widetilde a_i P_{1,i}\right].
\]
The second equation follows by total ramification and injectivity.
The chosen boundary term is defined over \(L\), so injectivity also gives \(A\in J_1(L)\).
Conversely such an \(A\) exists for every element of \(\ker\partial_1\)
and gives a point as displayed. Thus the quotient of the fixed
three-torsion over \(L\) by \(\pi^*J_1(L)[3]\) is exactly
\(\ker\partial_1\). This proves \(2\Rightarrow1\).

*From arbitrary depth to fixed points.* Let \(\tau\) generate the
geometric deck group of \(C_n/C\) acting on \(J_n[3]\), and set
\[
 T=\tau-1,\qquad D=\tau+\tau^{-1}-2=\tau^{-1}T^2 .
\]
Here \(T^{3^n}=0\) and \(G=\langle\tau^3\rangle\). If a point
\(v\in J_n(L)[3]\) has least annihilating exponent \(s\ge2\) for
\(T\), take \(k=\lfloor(s-2)/2\rfloor\). Then \(w=D^k v\) has
least exponent two or three. In particular \(\tau^3w=w\) and
\(\tau w\ne w\).

Crucially \(w\) is still defined over \(L\). For any
\(\sigma\in\operatorname{Gal}(\overline{\mathbb Q}/L)\) the exponent
in \(\sigma\tau\sigma^{-1}=\tau^a\) is \(\pm1\bmod9\). As
\(\tau^9=1+T^9\), the conjugate of \(D\) equals \(D\) modulo
\(T^9\) in the group algebra. For \(k>0\) the difference of the
\(k\)-th powers is divisible by \(T^{9+2(k-1)}\), which kills \(v\)
since \(s\le2k+3\). For \(k=0\) there is nothing to check.

Under condition 1, the invariant-divisor calculation puts \(w\) in
\(\pi^*J_1(L)[3]\), fixed by \(\tau\) by hypothesis. This contradiction
forces every \(v\) to be fixed by \(\tau\). Applying the same calculation
to \(v\) proves 3, which implies 2. \(\square\)

In particular **one equality between consecutive levels over \(L\)
forces equality at all subsequent levels**. Start the tower at the
earlier level, using its parameter as the new function. Equality
makes the first deck action trivial on the indicated points and
forces injectivity of the boundary map at the new base by the
degree-three invariant-divisor calculation. The map at the next
level is then injective too, since pushforward on the Jacobians takes
each boundary point to its predecessor. Apply T1. Thus unbounded
rational three-ranks in such a fixed tower require strict growth over
\(L\) at every step. An equality over \(\mathbb Q\) alone does not
supply this test.

## The marked octic at every scale

**Theorem T2.**

For every \(n\ge1\) and \(c\in\mathbb Q^\times\), take
\[
 C_n:\quad R^2=F(cu_n^{3^n}),\qquad
 F(t)=49t^8+750t^6-2403t^4+27000t^2+63504 .
\]
Then \(g(C_n)=4\cdot3^n-1\) and
\[
 J_n(L)[3]=J_n(\mathbb Q)[3]=
 \pi_{n,1}^*J_1(\mathbb Q)[3]\simeq(\mathbb Z/3)^4.
\]
In particular the four functions of [CK3](MARKED_CUBIC_BASE_CHANGE_RATIONAL_THREE_TORSION.md#consequence-for-cubic-norm-functions),
pulled up from the first level, span all functions with cube norm and
divisor divisible by three modulo cubes over \(\mathbb Q\).

*First level.* The polynomial is squarefree with nonzero constant
term by [MO1](QUADRATIC_MIRROR_CLASS_RANK_FOUR_FROM_MARKED_OCTIC.md#a-second-marked-octic),
so substitution preserves squarefreeness and gives the stated genus.
The four boundary points have \(R(0)=\pm252\) and
\(R/t^4=\pm7\) at infinity. Denote the minus point minus the plus
point over each end by \(\delta_{j,0},\delta_{j,\infty}\) at level \(j\).
By [CK2](MARKED_CUBIC_BASE_CHANGE_RATIONAL_THREE_TORSION.md#exact-rational-torsion-on-the-marked-cover),
the three inherited classes and
\(U=2[\delta_{1,0}+\delta_{1,\infty}]\) are an independent rational
basis over \(\mathbb Q\). All four are deck fixed.

Put \(a_c(v)=49s^4+750s^3-2403s^2+27000s+63504\) for
\(s=c^2v^3\). Use the two CK2 quotients
\[
 A_c:Z^2=a_c(v),\quad (v,Z)=(u_1^2,R),\qquad
 B_c:Z^2=v a_c(v),\quad (v,Z)=(u_1^2,u_1R).
\]
The two pushforwards are jointly injective on three-torsion since
the sum of pushforwards followed by the respective pullbacks is
multiplication by two, by the two opposite involutions.

Both \(89\) and \(17\) are \(-1\bmod9\), so \(L\) embeds into each
\(\mathbb Q_p\) by the cyclotomic Frobenius action. At either prime
compare with \(c_0=3/7\) by choosing \(d^3=c/c_0\).
If the valuation is a multiple of three the unit part has a cube
root in \(\mathbb Q_p\) by Hensel's lemma since \(p\equiv2\bmod3\).
Otherwise adjoining a root gives a totally ramified cubic extension
by the value group. In both cases the residue field stays \(\mathbb F_p\).
The change \(u_1\mapsto d u_1\) preserves the boundary labels and
acts on the quotients by \(v\mapsto d^2v\), keeping \(Z\) on \(A\)
and multiplying it by \(d\) on \(B\). Thus the following good
reductions for \(c_0\) bound the \(L\)-rational three-torsion for
**all** \(c\), including those divisible by the test prime.
Prime-to-\(p\) torsion specializes injectively because multiplication
by its order on the good Jacobian is finite étale.

| Quotient | Prime | Jacobian order | Three-primary generators |
|---|---:|---:|---|
| \(A_{c_0}\) | 89 | \(243\cdot28172800\) | \(28172800[(0,28)-W]\) of order 81 and the image of \(U\) of order 3 |
| \(B_{c_0}\) | 17 | \(243\cdot79520\) | \(79520[(1,2)-W]\) and \(79520[(3,3)-W]\) of orders 27 and 9 |

Here \(W\) is infinity in each odd model. For \(B\) use the displayed
equation. For \(A\), \(54\) is a simple root modulo 89. Set
\(v=54+1/x,\ z=x^6Z\). The plus points over zero and infinity map to
\((28,3)\) and \((0,28)\), respectively. Indeed \(28=-1/54\)
and the two ordinates are \(252\cdot28^6\) and \(7c_0^4\) modulo 89.
The conjugate of a point represents its negative relative to \(W\).
Hence the pushforward of \(U\) is
\[
 -4\big([(28,3)-W]+[(0,28)-W]\big).
\]
In each row the generators have distinct order-three subgroups.
Their cyclic groups therefore intersect trivially, and their product
exhausts the three-part by the order. The two three-ranks are at most two
each. This proves \(J_1(L)[3]=J_1(\mathbb Q)[3]\). Moreover \(U\)
is **not** divisible by three in \(J_1(L)\). A third would have order
nine and would give a third of the indicated direct summand generator
on \(A\) after pushforward and reduction.

*Boundary map.* The two differences give a basis of \(H\), since
the relation has equal coefficients within each pair. The image of
\(\delta_{0,0}\) under the third elliptic map in MO1 is
\(-2(75/121,1750/1331)\). It has order nine in a group of order 18
at the good prime 17 by the [CK2 certificate](verify_marked_cubic_base_change_rational_torsion.py).
Thus \([\delta_{0,0}]\) cannot be divisible by three over \(L\),
by reducing at a degree-one prime. The sum of the two differences
has order two at level zero by [MO5](QUADRATIC_MIRROR_CLASS_RANK_FOUR_FROM_MARKED_OCTIC.md#rigidity-of-the-two-boundary-fibers).
Consequently \(\ker\partial_0\) is exactly the sum line.
Pushforward gives \(\ker\partial_1\subseteq\ker\partial_0\), and
nondivisibility of \(U\) excludes that line. This proves T2 by T1.
The assertion about functions follows by the divided-divisor argument
of CK3, since any remaining constant whose square is a cube is a cube.
\(\square\)

## The Levin–Yan–Wiljanen decic and translations

**Theorem T3.**

Use the degree-ten \(f\), leading square \(a^2\) and five \(y_i\)
of [LY1](LEVIN_YAN_WILJANEN_DEGREE_TEN_MIRROR_SLICE.md#exact-model-and-literature-boundary)
from [Levin–Yan–Wiljanen, Theorem 9](sources/levin-yan-wiljanen-large-three-rank.pdf#page=12).
For every \(n\ge1\), \(b\in179\mathbb Z_{179}\cap\mathbb Q\) and
\(c\in\mathbb Q^\times\), take
\[
             C_n:\quad y^2=f(t),\qquad t=b+c u_n^{3^n}.
\]
The Jacobian has three-rank exactly five over both \(\mathbb Q\)
and \(L\), with basis given by the divided divisors of the five
\(\gamma_i=y-y_i(t)\). For \(c=-2a\) the [valuation loss (2)](QUADRATIC_THREE_RANK_GROWTH.md#specialization-without-a-rational-branch-point)
is zero at every level.

*Five directions.* At 179 the value \(f(0)\) is a nonsquare unit.
Thus \(f(b)\ne0\), the substitution preserves squarefreeness, and
the genus is \(5\cdot3^n-1\). Since \(179\equiv-1\bmod9\), \(L\)
embeds in \(\mathbb Q_{179}\). The points over \(t=b\) therefore
form a conjugate pair over \(L\), while both infinities are rational.
Use T1 with base function \(t-b\).

On \(C_0\) the finite orders of each \(\gamma_i\) are multiples of
three by \(y_i^2-f=x_i^3\) and \(\gcd(x_i,f)=1\) in LY1.
At the negative infinity it has pole order five, and at the positive
infinity pole order four by the norm and \(\deg x_i=3\).
Thus the four ratios \(\gamma_i/\gamma_5\), \(i\le4\), have
divisors divisible by three. Their divided classes are independent.
A principal divided combination would make the product a cube times
a rational constant. Its cube norm forces the constant to be a cube.
But evaluation in [the four residue rows of LY2](LEVIN_YAN_WILJANEN_DEGREE_TEN_MIRROR_SLICE.md#a-uniform-local-slice)
would then give a relation in the kernel of an invertible matrix.
For this last step each simple residue point lifts by Hensel with
the specified parameter and all values are units. Pullback preserves
these four independent classes by total ramification as in T1.

On \(C_1\) the poles of \(\gamma_5\) acquire the factor three.
Its divided divisor has unequal coefficients modulo three at the two
infinities, namely \(-5,-4\). It is deck invariant, and the invariant
divisor calculation for \(C_1/C_0\) shows it is outside the pullbacks,
since the relation has equal coefficients there. This gives five
independent deck-fixed rational classes. For \(b=0,c=1,n=1\) these directions are
already in Theorem 9. On the genus-four base the four independent
directions exhaust the rational three-torsion even over \(L\),
since the Weil pairing is trivial on it (\(L\) is real) and the
geometric pairing is nondegenerate.

*Upper bound and boundary.* As in T2, removing \(c\) over
\(\mathbb Q_{179}\) costs at most a totally ramified cubic extension.
The resulting good reduction at the first level is \(y^2=f(u^3)\),
independent of \(b\) in the indicated ball. Modulo 179 the polynomial
has a simple zero at \(65\). Put \(u=65+1/x,\ z=x^{15}y\) and
let \(W\) be infinity in this odd model. The two old infinities
map to \((0,\pm45)\). The Jacobian has order
\(3^9 N\), \(N=1846164989767130889933224512\) prime to three.
The classes \(N[(x,z)-W]\) at
\[
                 (3,3),\ (6,45),\ (10,65),\ (13,84),\ (0,45)
\]
have respective orders \(9,9,9,9,3\). Their order-three multiples
are independent, as checked by adjoining each to the span of the
preceding ones. This proves injectivity from the product of those
cyclic groups, since a nontrivial kernel would have an element of
order three. The orders then give the full three-part. In particular
the three-rank over \(L\) is at most five and the difference of the two infinities
is not divisible by three in the reduced group. Indeed multiplying
it by \(N\) gives twice the last direct summand generator up to sign.

The space \(H\) of T1 is now one-dimensional, generated by the
infinity difference. The other difference is negated by conjugation.
Any third of the infinity difference over \(L\) would reduce to a
third over \(\mathbb F_{179}\), by properness and unchanged residue
field. Thus \(\partial_1\) is injective. T1 proves the rank assertion.
In particular the increase from four to five cannot be iterated
even though the genus tends to infinity.

Finally for \(c=-2a\), at the negative infinity
\[
          \gamma_i\ \sim\ (-2a)c^5 u_n^{5\cdot3^n}
                   = (c^2u_n^{5\cdot3^{n-1}})^3 .
\]
At each of the finitely many primes in the valuation test, take \(u_n\)
sufficiently large locally. The two branches split since the leading
coefficient is a square. The quotient by the displayed cube tends to
one, hence is a local cube, also at three. The cube norm deals with
the other branch. Normalizing to norm one preserves classes modulo
cubes. This realizes zero rows everywhere. \(\square\)

## Evidence and scope

Run from the repository root with SageMath 10.9.

```sh
sage -python research/arithmetic/verify_hyperelliptic_three_power_covers.py
sage -python research/arithmetic/verify_marked_cubic_base_change_rational_torsion.py
.venv/bin/python research/arithmetic/verify_lyw_degree_ten_mirror_slice.py
```

The [tower checker](verify_hyperelliptic_three_power_covers.py) verified
the three squarefree models, the orders from their Frobenius polynomials
and the generator tests by exact Jacobian arithmetic. A repeated line
with opposite sign was rejected. The second command replayed the CK2
inputs, including the elliptic reduction. The last command replayed
the polynomial identities and character rows in LY1–LY2 with Python
3.12.3 and SymPy 1.14.0. The tower checker imports the same coefficient
arrays. These are internal checks.
The passage to all scales and levels is a written proof. Its main
review points are the boundary quotient at composite degree, the
cyclotomic congruence in T1 and transport of the boundary class at 89.

For comparison, [Rasmussen–Tamagawa, Theorem B and the outline of §§2–6](https://arxiv.org/pdf/1803.08524)
study torsion fields and filtrations for cyclic covers of the projective
line with good reduction and branch-field hypotheses in Theorem B.
Here the bases of the cyclic covers have genera three and four. We use no
torsion-field containment theorem. The rank bound concerns this
pair of constructions. It permits growing orders of individual
points and does not bound class ranks of individual quadratic fibres
or exclude changing the branch fibres between substitutions.
