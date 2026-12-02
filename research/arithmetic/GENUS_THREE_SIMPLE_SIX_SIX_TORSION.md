# A geometrically simple genus-three Jacobian with exact torsion [6,6]

This note supplies an explicit smooth hyperelliptic genus-three curve over
\(\mathbb Q\) whose geometrically simple Jacobian has full rational torsion
\((\mathbb Z/6)^2\). It also gives a nonconstant rational family with
infinitely many such geometric isomorphism classes. These conclusions use
exact polynomial identities and finite-field certificates; external
mathematical review, formal verification and independent external replay
are not asserted.

The comparison is with
[Müller–Reitsma, arXiv:2211.03372v4, Theorem 1.1 and Remark 1.2](sources/muller-reitsma-genus-three-torsion-2211.03372v4.pdf).
Their March 2023 theorem leaves [6,6] among four possible exceptions for
**exact full torsion** on geometrically simple hyperelliptic genus-three
Jacobians, while their remark supplies split examples. The theorem below
realizes that exact group. This comparison does not assert that the
March 2023 list describes the entire later literature or establish a
historical-priority claim.

## The explicit curve

Put
\[
\begin{aligned}
 U&=1372x^2-2005x-20,&V&=1372x^2+659x-2,\\
 H&=-444528x^2+909144x-810,&
 K&=-455504x^2+488x-2.
\end{aligned}
\]
The key identity is
\[
 F=x^2H^2-xU^3=(x-2)^2K^2-(x-2)V^3.                 \tag{1}
\]
Explicitly,
\[
\begin{split}
F(x)={}&-2582630848x^7+208927682544x^6-824713407924x^5\\
 &+834992995021x^4-1233258180x^3+3062100x^2+8000x.
\end{split}                                                    \tag{2}
\]

**Theorem HG16.** The smooth projective curve \(C:y^2=F(x)\) has genus three,
its Jacobian \(J\) is geometrically simple, and
\[
                         J(\mathbb Q)_{\mathrm{tors}}\simeq[6,6].
\]

**Three-torsion and its ramified support.** Define
\[
\begin{array}{c|c|c|c}
i&\ell_i&g_i&q_i\\ \hline
1&x&x^2H&xU\\
2&x-2&(x-2)^2K&(x-2)V.
\end{array}
\]
Then (1) gives
\[
                         g_i^2-F\ell_i^2=q_i^3.       \tag{3}
\]
Let \(W_0=(0,0)\), \(W_2=(2,0)\), and let \(\infty\) be the unique
point at infinity. Let \(D_1\) be the rational effective divisor of degree
three consisting of \(W_0\) and the two points over the roots of \(U\)
where \(y=-xH\); define \(D_2\) using \(W_2\), \(V\), and
\(y=-(x-2)K\).

These are well-defined divisors: \(F\) is squarefree; \(U,V\) are
squarefree; and
\[
       \gcd(U,x(x-2)H)=\gcd(V,x(x-2)K)=1.
\]
At a root of \(U\), the conjugate factors \(g_1\pm xy\) do not vanish
together, so the selected factor has zero multiplicity three by (3).
At \(W_0\), the valuation of \(x\) is two and that of \(y\) is one.
Since \(H(0)\ne0\), \(x^2H\) has valuation four and \(xy\) has
valuation three. Thus \(g_1+xy\) has valuation three there as well.
This handles the common factor of \(g_1,\ell_1,q_1\); a coprimality
argument at that branch point would be invalid. The same calculation
with \(x-2\) applies at \(W_2\) for the second row.

At infinity, \(x\) has pole order two and \(y\) pole order seven.
Each \(g_i\) has pole order eight and \(\ell_i y\) pole order nine.
Consequently
\[
          \operatorname{div}(g_i+\ell_i y)=3D_i-9\infty,
          \qquad T_i=[D_i-3\infty]\in J[3](\mathbb Q).       \tag{4}
\]
The checker verifies (4) also by exact Cantor arithmetic over
\(\mathbb Q\), with monic Mumford coordinates. At 11 the reductions of
\(T_1,T_2\) span nine elements. Hence they are independent.

The branch classes \([W_0-\infty]\), \([W_2-\infty]\) are rational
two-torsion. They are independent by the usual even-branch-subset
description of hyperelliptic two-torsion; the checker also verifies that
their combinations with the two marked three-torsion classes give 36
distinct elements after reduction at 11. Thus \(J(\mathbb Q)\) contains
\((\mathbb Z/6)^2\).

**The full torsion bound.** The primes 11, 19, 43 are primes of good
reduction. Their Frobenius polynomials and Jacobian orders are

| Prime | Frobenius polynomial | Jacobian order |
|---|---|---:|
| 11 | \(X^6+X^5+6X^4+58X^3+66X^2+121X+1331\) | 1584 |
| 19 | \(X^6+9X^4+88X^3+171X^2+6859\) | 7128 |
| 43 | \(X^6+3X^5-6X^4+202X^3-258X^2+5547X+79507\) | 84996 |

Their orders have gcd 36. Rational torsion injects into the reductions
at these odd good primes, in the scope stated in
[Müller–Reitsma, Section 1.1](sources/muller-reitsma-genus-three-torsion-2211.03372v4.pdf).
The lower bound already has order 36, so there is no additional
rational torsion, including no four-torsion. This proves the asserted
exact group.

**Geometric simplicity.** Let \(P\) be the displayed polynomial at 11.
It is irreducible over \(\mathbb Q\). No ratio of distinct roots of
\(P\) is a root of unity. Here is a complete finite certificate for the
latter assertion. A ratio has degree at most 36, so an order \(m\) for
such a root of unity satisfies \(\varphi(m)\le36\). The prime-factor
formula gives \(\varphi(m)^2\ge m/2\), hence \(m\le2592\). For all 71
integers \(2\le m\le2592\) with \(\varphi(m)\le36\), the exact residual
resultant
\[
                \frac{\operatorname{Res}_X(P(X),P(zX))}{(z-1)^6}
\]
is not divisible by \(\Phi_m(z)\); its value at 1 is also nonzero.

Therefore every positive power of a Frobenius root still has six
distinct conjugates. Its degree remains six, so the Frobenius
characteristic polynomial over every finite extension is irreducible.
The reduction at 11 is absolutely simple. A proper geometric abelian
factor of \(J\), after a finite field extension, would specialize to a
proper abelian factor in this good reduction, a contradiction. This
proves geometric simplicity and completes the theorem.

## A rational family producing the example

The ramified marking shape in (3) leads to the following construction,
which gives actual rational parameters rather than formal arcs. Work
over \(\mathbb Q(s)\), and put
\[
\begin{split}
\Delta&=(s-1)(s+1)(s^2+s+1)^3,\\
u&=(-4s^6-4s^5+5s^3+10s^2+6s+2)/\Delta,\\
v&=-(s^3+5s^2+3s+1)/\Delta,\\
w&=(-3s^5+4s^3+6s^2+6s+2)/\Delta,\\
z&=-(s^2+3s+1)/\Delta,\\
U_s&=t^2+ut+v,\qquad V_s=t^2+wt+z,\qquad a=(1-s^3)^{-1}.
\end{split}                                                       \tag{5}
\]
Then
\[
 B_s=\frac{tU_s^3-(t-1)V_s^3}{(t-a)^3}                  \tag{6}
\]
is a polynomial of degree three. Put
\[
\begin{split}
 L&=z,\qquad\kappa=z^2/a^3,\\
 P_s&=\kappa(t-a)^3,\qquad Q_s=-L B_s/\kappa,\\
 h_s&=(P_s+Q_s)/(2t),\qquad
 k_s=(Q_s-P_s)/(2(t-1)).
\end{split}                                                       \tag{7}
\]
Both quotients in (7) are polynomials of degree two, and
\[
 f_s=t^2h_s^2+LtU_s^3=(t-1)^2k_s^2+L(t-1)V_s^3.        \tag{8}
\]
This is a degree-seven polynomial with branch points 0, 1, infinity.
The markings have \(\ell_1=t\), \(q_1=tU_s\), \(g_1=t^2h_s\), and
\(\ell_2=t-1\), \(q_2=(t-1)V_s\), \(g_2=(t-1)^2k_s\).
Their norms are \(-Lq_i^3\), so the divisor proof above applies on the
open set of smooth, nondegenerate parameters.

For completeness, (5) can be derived by linear Padé equations. The
function \(r(t)=((t-1)/t)^{1/3}\) has value \(s\) at \(a\). Impose
that \(U_s-rV_s\) vanishes through order two at \(a\), using
\[
 r'(a)=\frac{s}{3a(a-1)},\qquad
 r''(a)=\frac{s(4-6a)}{9a^2(a-1)^2},
\]
and impose \(U_s(1)+s^6V_s(0)=0\). These four linear equations determine
the four coefficients in (5). They imply (6). The endpoint relation,
\(a/(1-a)=-s^{-3}\), and \(V_s(0)=z\) give
\(P_s(0)+Q_s(0)=0\) and \(Q_s(1)-P_s(1)=0\), proving the divisions in
(7). Finally \(P_sQ_s=-L[tU_s^3-(t-1)V_s^3]\) proves (8).

At \(s=-3\),
\[
\begin{aligned}
L&=-1/2744,&U_s&=t^2-2005t/2744-5/1372,\\
&&V_s&=t^2+659t/2744-1/2744,\\
h_s&=-81t^2/686+113643t/941192-405/7529536,\\
k_s&=-83t^2/686+61t/941192-1/7529536.
\end{aligned}
\]
The change \(x=2t\), \(Y=30118144y\) gives (1)–(2).

**Theorem HG17 (infinitely many geometric classes).** Every integer
\(s\equiv-3\pmod{8987}\), where \(8987=11\cdot19\cdot43\), gives a
well-defined smooth genus-three curve \(y^2=f_s(t)\) with geometrically
simple Jacobian and exact full torsion [6,6]. Indeed the coefficient
denominators in (5)–(8) are units at \(s=-3\) at all three primes;
the checker verifies this after clearing rational polynomial contents.
Hence these congruences fix all three good reductions and the marked
classes. The same independence, upper bound and simplicity certificates
apply. The common good reduction gives smoothness. At 19 the reductions
of \(U_s,V_s\) are squarefree, their gcd and branch-point conditions in
the divisor proof hold, and \(h_s(0),k_s(1)\ne0\). These same controls
hold throughout the progression. Squarefreeness of \(U_s\) cannot be
deduced from its reduction at 11, which has a double root; the prime-19
control is included explicitly in the checker.

To see that the family varies geometrically, homogenize \(f_s\) to a
binary octic \(B_s\), and use unnormalized classical transvectants
\[
       J_2=(B_s,B_s)_8,\qquad G=(B_s,B_s)_4,\qquad J_4=(G,G)_8.
\]
The quotient \(J_4/J_2^2\) has equal coefficient and determinant weights
in numerator and denominator, so it is a geometric invariant where
defined. The checker verifies exactly that its values at \(s=-3\) and
\(s=4\) are defined and unequal. It is therefore a nonconstant rational
function of \(s\), with finite fibres. Its values on the infinite
progression above are consequently infinite. This proves infinitude of
geometric isomorphism classes.

## Relation to the marked-deformation starting point

The inspected upstream
[Müller–Reitsma search results](https://github.com/bernoreitsma/g3hyptorsion/blob/ddb4cdb1a0a093425103539283881f0fe5a7b66c/searchresults.m)
contain 31 equations in their [6,12] block. One of them is
\[
 y^2=x^8-2x^7-5x^6+10x^5+5x^4-12x^3-4x^2+16x.
\]
It has rational branch points \(-2,0,2\). Normalizing these to
\(\infty,0,1\), extracting its two rational three-torsion directions,
and taking their sum and difference gives ramified marking shapes
\(q_1=t(t-2)(t-2/3)\), \(q_2=(t-1)(t-2)(t-2/3)\). Allowing the two
quadratics to vary separately leads to (8). This describes the source
of the construction; the theorem and checker are self-contained and
do not depend on the upstream torsion classifications. The one-parameter
Padé slice (5) is not asserted to pass through that particular seed.

## Exact replay and assurance

From the canonical repository root run

```sh
sage -python research/arithmetic/verify_genus_three_simple_six_six_torsion.py
```

The checker passed under SageMath 10.9 with exact rational and finite-field
arithmetic and no random input. It checks the identities, smoothness,
Mumford classes, nine marked reductions and 36-element lower bound, all
three Frobenius polynomials and torsion orders, and the complete finite
root-of-unity exclusion. Separate direct counts over the fields of sizes
\(p,p^2,p^3\) reconstruct each Frobenius polynomial: the counts are
\((13,133,1489)\), \((20,380,7124)\), \((47,1829,80195)\) for
\(p=11,19,43\), respectively. It also checks the rational family,
specialization, denominator units and unequal geometric invariants.
The unrestricted infinitude and specialization arguments are the written
proofs above. Mathematical review and replay assurance remain separate
from the fact that these internal calculations pass.
