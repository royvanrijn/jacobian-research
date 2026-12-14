# The common linear factor in the third-norm construction

Consider the exact equations (8)–(9) of
[HG23e](GENUS_THREE_GLOBAL_MARKED_OBSTRUCTIONS.md).
Use its \(a,v,d,D,E,w\), \(v\ne\pm1,\ w\ne0\), and write the three
identities \(g_i^2+q_i^3=t^2 f\), with \(q_i\) monic cubic,
\(\deg g_i\le4\) and \(f=f_{a,v}\) monic of degree seven.
Work on the smooth locus where the three rows give marked classes
via divisors as below. The usual condition \(\gcd(q_i,tg_i)=1\)
for each row suffices.
Then \(F_i=g_i+ty\) on \(y^2=f\) has divisor \(3D_i-9\infty\)
where \(D_i\) is effective of degree three. Under this sufficient condition the conjugate
factors have disjoint zeros over \(q_i\), and the pole of \(ty\)
has order nine. Write \(P_i=[D_i-3\infty]\). The goal here is
independence of these classes. More generally the arguments only
require the displayed divisors, since the norm then identifies the
projection of \(D_i\) with the zeros of \(q_i\) including multiplicities. Exact full torsion and absolute
simplicity would be additional requirements.

## Finite fibers in geometric moduli

**Proposition ML1.** On this locus with independent \(P_i\), there
are only finitely many parameter tuples over \(\overline{\mathbb Q}\)
above any one geometric isomorphism class. In particular infinitely
many rational tuples suffice for infinitely many geometric classes.

**Proof.** Fix the curve and choose the marked Weierstrass point
\(\infty\) in finitely many ways. The ordered triples of classes
are finite since \(J[3]\) is finite. No nonzero three-torsion class
has a representative \(D-j\infty\) with \(D\) effective, \(j\le2\).
A function realizing its triple would have pole order at most six,
so would be a polynomial in \(t\). Its finite zeros then consist
of conjugate pairs and even multiplicities at ramification points.
Dividing by three preserves these properties, forcing the original
class to vanish. Consequently \(D_i\) is unique, since a moving
linear system of degree three contains a divisor through infinity.
This argument works over an algebraic closure also in characteristic
5 for a smooth monic septic.

The function with divisor \(3D_1-9\infty\) is unique up to scale.
The quotient of its anti-invariant part by any fixed odd coordinate
\(y_0\) of pole order seven is a linear polynomial up to scale.
Indeed \(L(7\infty)\) has odd part spanned by \(y_0\), and
\(L(2\infty)\) is spanned by 1 and a hyperelliptic coordinate.
Thus the zero on the base of this linear polynomial fixes the
translation in \(t\), leaving only a scaling. The projected divisor
\(D_1\) has monic cubic with constant \(-1\), so scaling is fixed
up to a cube root of unity. Monicity of \(f\) then fixes \(y\)
up to sign. Each \(q_i\) is determined by the projected divisor,
and \(F_i\) by normalizing the coefficient of \(ty\). Recover
\(a\) from \(q_1\), \(v^2\) from \(q_2\), \(w^2\) from \(q_3\)
and \(D,E\) from \(g_3\). All choices are finite.

## Which reductions at 5 can occur?

**Theorem ML2.** On the same locus over \(\mathbb Q_5\), three
independent classes are impossible if the displayed \(f\) is
5-integral and squarefree modulo 5. Integrality of the row
coefficients or parameters need not be assumed. The assertion
concerns this normalized equation. It does not exclude good
reduction in some other coordinates.

**Proof.** Assume independence. Good reduction gives injection on
three-torsion, as in [Müller–Reitsma, §1.1](sources/muller-reitsma-genus-three-torsion-2211.03372v4.pdf).
Each effective divisor \(D_i\) specializes to an effective divisor
of degree three representing the reduced class after subtraction
of \(3\infty\). One may split its points over a finite extension,
use properness of the smooth model, and specialize their sum in the
Jacobian. By the degree-two exclusion in ML1, no such point goes to
infinity. Thus the monic \(q_i\) have integral coefficients.
The same is true of \(g_i\) by the Gauss valuation applied to
\(g_i^2=t^2 f-q_i^3\). The functions \(g_i+ty\) still have pole
order nine and reduce to functions with divisor
\(3\overline D_i-9\infty\). Indeed their generic orders specialize
with no vertical term, since the special fiber is irreducible
and the odd coefficient is a unit polynomial. In particular equal
reduced cubics would give equal functions up to conjugation and
scalar, hence dependent classes.

Now \(a,d,v\) are integral by the first two cubics. If
\(v\equiv-1\bmod5\), the numerator of \(H\) in (8) has Gauss
valuation zero, and integrality of \(g_1-g_2=H(q_2-q_1)\)
forces equal reduced cubics. Otherwise \(H\) has unit leading
coefficient since \(v^2+v+1\) has no root modulo 5. Enumerate
\((a,v,d)\in\mathbb F_5^3\) satisfying
\[
 v\ne-1,\qquad (v-1)d=av+3v^2+2a+6v+3 .
\]
This deliberately allows \(v=1\) with \(d\) free when \(a=1\).
The smooth cases and their Jacobian orders are

| Order | Triples \((a,v,d)\) |
|---|---|
| 144 | \((1,0,0),(1,1,4),(1,3,4),(3,0,1),(4,3,4)\) |
| 180 | \((1,1,1)\) |
| 108 | \((1,2,1)\) |
| 81 | \((1,1,2),(2,3,4)\) |

Only the last two rows allow order divisible by 27. The two
triples in the final row give the same polynomial. For each of
the two surviving polynomials, enumerate **all** 125 monic cubics
\(Q\) and retain those with \(t^2 f-Q^3=G^2\) in \(\mathbb F_5[t]\).
There are precisely three cubics in each case. The following
choices of signs display a relation. Tuples give coefficients in
ascending order, including the leading coefficient.

| Order | \(Q\) | \(G\) |
|---|---|---|
|108| \((4,1,1,1)\) | \((1,1,3,3,1)\) |
|108| \((1,2,1,1)\) | \((2,1,4,1,4)\) |
|108| \((1,0,3,1)\) | \((2,0,2,3)\) |
|81| \((4,3,2,1)\) | \((1,3,0,0,4)\) |
|81| \((1,1,4,1)\) | \((2,3,1)\) |
|81| \((4,3,1,1)\) | \((4,2,1,1,2)\) |

Take \(U=t^3+2t^2+2t+2,\ V=2-t\) for order 108 and
\(U=3t^4+2t^3+t^2+4t+1,\ V=3-t\) for order 81. Directly
\[
 U^2-V^2 f=-\prod Q,\qquad Q\mid(tU-VG),\qquad \gcd(Q,tVG)=1
\]
for each list and each of its rows. Thus \(U+Vy\) vanishes on
the selected sheets \(y=-G/t\). At any root shared by cubics the
selected sheet is the same because \(V\ne0\). Its conjugate is
nonvanishing there, so the norm gives the **sum** of the required
multiplicities, even at shared or multiple roots. The pole has
order nine. The three signed divisor classes therefore sum to
zero. Changing the signs of \(G\) only negates individual classes.
This contradicts independence.

### Exact finite coverage

Run with CPython 3.12.3 and PARI/GP 2.15.4 from the repository root.

    python3 research/arithmetic/verify_genus_three_common_linear.py

The [checker](verify_genus_three_common_linear.py) loops over all
125 triples, tests squarefreeness, and counts effective divisors
of degrees one and three on the smooth curves by splitting all
monic irreducibles of degrees one to three, including the factor
for infinity separately. If these counts are \(b_1,b_3\), then
\(\#J=b_3-5b_1\). Indeed every degree-three class is effective,
and by Riemann–Roch only the distinct classes \(K_C-P\) for
rational points \(P\) have a pencil of six representatives
instead of one. The checker verifies the table, both exhaustive
cubic lists and the signed identities. The specialization and
divisor arguments are written proofs. This is internal computation.

### Remaining construction

Seek infinitely many rational solutions of (9) with the smoothness,
coprimality and independence above. By ML2, concentrate on denominators
of \(f\) at 5 or singular reduction of that equation. A rational
curve in this open locus or a positive-rank elliptic curve in it
with nonconstant parameter tuple would suffice by ML1. Independent
local rows in the different HG22 octic chart do not solve (9).
