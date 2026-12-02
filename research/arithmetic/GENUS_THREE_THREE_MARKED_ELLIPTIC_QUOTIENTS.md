# Three marked cubic norm directions on a genus-three hyperelliptic curve

The curve below has three rational \(3\)-torsion directions
on its Jacobian. The three associated cubic norm functions
remain independent on a congruence family of quadratic
fields. Two separate valuations then remove two directions
from the virtual-unit subspace. The surviving direction can
come from a real quadratic unit.

## A split genus-three hyperelliptic Jacobian

**Theorem HG1.** The smooth projective model of
\[
 C:\quad R^2=t^8-6t^7-t^6+18t^5+93t^4-36t^3-4t^2+48t+16
          =F(t)
 \tag{1}
\]
has genus three and
\(\operatorname{Jac}(C)(\mathbb Q)[3]\simeq(\mathbb Z/3)^3\).
Its Jacobian is \(\mathbb Q\)-isogenous to the product of
the three curves
\[
 E_i:\quad Y^2=X^3+\bigl(h_iX+h_i+1\bigr)^2,\qquad
 (h_1,h_2,h_3)=(3/2,-3/4,-7/6).
 \tag{2}
\]
For the quadratic twist by \(F(t)\) each of these fixed
curves has generic rank one over \(\mathbb Q(t)\).
Their marked cubic norm functions on \(C\) are independent
over \(\overline{\mathbb Q}(C)\).

Here are explicit maps and the calculation behind the
construction. Parametrize \(6x^2+3y^2=2\) by
\[
 d_0=3(t^2+2),\qquad
 x=\frac{t^2-4t-2}{d_0},\qquad
 y=\frac{-2t^2-4t+4}{d_0},\qquad w=\frac{12R}{d_0^2}.
\]
The conic parameter comes from the line
\(y=2/3+t(x-1/3)\), and direct substitution gives
\[
 w^2=-\frac92 x^4-\frac{117}{16}y^4+\frac{59}{18}.
 \tag{3}
\]
The polynomial \(F\) is squarefree, for example modulo
\(7\). In (3) view \(x,y\) as the affine coordinates on the
conic and \(w\) as the function cutting out its double cover.
The involutions \(x\mapsto-x\) and \(y\mapsto-y\) fix \(w\).
Their three nonidentity combinations give genus-one
quotients, with respective equations
\[
 v_i^2=a_i z_i^4+b_i z_i^2+c_i,\qquad
 \begin{array}{c|l|l|r|r|r}
 i&z_i&v_i&a_i&b_i&c_i\\ \hline
 1&y&w&-135/16&3/2&25/9\\
 2&x&w/2&-135/16&39/8&1/144\\
 3&x/y&-w/(3y^2)&25/9&59/18&1/144 .
 \end{array}
 \tag{4}
\]
These identities follow by eliminating one squared conic
coordinate. Each has a rational point at \(z_i=0\),
since \(c_i\) is a nonzero square. The full group quotient
of \(C\) has genus zero: on eliminating \(x^2\), it is
a conic in \(y^2,w\). Thus the three genus-one quotients give
the three distinct nontrivial eigenspaces of the sign
group on the Jacobian.

For any even quartic in (4) the functions
\[
 U=\frac{v^2}{4z^2},\qquad
 V=\frac{v}{8z}\left(a z^2-\frac{c}{z^2}\right)
 \tag{5}
\]
map it to \(V^2=U(U^2-\frac b2 U+(b^2-4ac)/16)\).
Indeed \(V^2/U=\frac1{16}(a z^2-c/z^2)^2\), which equals
\(U^2-bU/2+(b^2-4ac)/16\).
This map factors through the two degree-two maps given
by \((a z^2,a z v)\) and the quotient by the marked
\(2\)-torsion on \(Y^2=X(X^2+bX+ac)\).
Equivalently, its abscissa is an even rational function
of degree four in \(z\), which gives degree four after
accounting for the two hyperelliptic covers.
For each row in (4), \(X_i=U_i-1,\ Y_i=V_i\) give a map
from \(C\) to the corresponding \(E_i\) of degree eight.
The factors are pairwise nonisogenous over \(\mathbb Q\):
the traces at \(11\) are \(6,-6,0\).
The sign eigenspaces show that the product map on
Jacobians is an isogeny. The three rational Hom spaces
to the targets have rank one, since an elliptic curve
over \(\mathbb Q\) has rational endomorphism ring
\(\mathbb Z\). The points in (5) are anti-invariant under
\(R\mapsto-R\). This gives the exact generic twist ranks.

On \(E_i\), the function \(Y+h_iX+h_i+1\) has divisor
\(3((0,-h_i-1)-O)\). Pullback along a degree-eight map
keeps the divided divisor nonzero by pushforward.
The three pulled-back classes are independent: each is
fixed by the involution defining its quotient, and the
other two involutions act by \(-1\) on it. This follows
on the quotient in (4), where the other involutions act
by \(z_i\mapsto-z_i\) and send (5) to its negative.
The Weil pairing bounds the rational \(3\)-rank by
three, since \(\mathbb Q\) does not contain a primitive
cube root of unity.

This construction is a specialization of the genus-three
hyperelliptic gluing in
[Howe–Leprévost–Poonen, Proposition 14](sources/howe-leprevost-poonen-split-jacobians.pdf).
The direct quotient calculation above establishes the
specified claims on (1). The question of genus three
with rational Jacobian \(3\)-rank three is recorded after
Theorem 9 in
[Levin–Yan–Wiljanen](sources/levin-yan-wiljanen-large-three-rank.pdf).
The explicit curve (1) satisfies that property, independently
of the class-group applications.

For a focused comparison, the retained Levin–Yan–Wiljanen
preprint (arXiv:1910.12276v1, printed p. 13) asks for
hyperelliptic genus three with rational Jacobian \(3\)-rank
three; its preceding rank-three example has genus four.
HG1 answers that stated existence question. The gluing
mechanism is classical: Howe–Leprévost–Poonen,
Proposition 14, constructs hyperelliptic Jacobians from
three elliptic curves when the specified twisting factor
vanishes. The direct equations, squarefreeness, map degrees,
sign characters and push-pull argument above supply the
proof for this particular octic.

[Müller–Reitsma, Theorem 1.1 and Remark 1.2](sources/muller-reitsma-genus-three-torsion-2211.03372v4.pdf)
(arXiv:2211.03372v4, pp. 1–2) distinguish geometrically
simple Jacobians and exact full torsion groups from
subgroups of rational torsion. HG1 has a split Jacobian
and determines its rational \(3\)-torsion subgroup; it
does not assert geometric simplicity or that the entire
torsion group is \((\mathbb Z/3)^3\). HG6 below determines the full
group as \(\mathbb Z/3\oplus\mathbb Z/6\oplus\mathbb Z/12\).
These inspected statements support a separate existence
result, but do not settle historical priority or exclude
later constructions. Specialist novelty and proof review
remain open.

## Dependencies of the genus-three existence result

HG1 is a result about the single smooth projective curve (1),
independent of the later field counts, unit arguments and conductor
calculations. Its rational \(3\)-torsion assertion has the following
proof dependencies.

| Required part | Argument or exact evidence |
|---|---|
| Smooth genus-three curve | The degree-eight polynomial is squarefree modulo \(7\); the smooth double cover has genus three. |
| Three rational marked torsion classes | Equations (3)–(5) give three degree-eight maps to the stated elliptic curves. Their marked points \((0,-h_i-1)\) have order three, and pullback is nonzero because pushforward composed with pullback is multiplication by eight. |
| Independence | The three pullbacks lie in distinct nontrivial characters of the sign group; its order four is prime to three. |
| Exact rational \(3\)-rank | The Weil pairing on the principally polarized Jacobian is Galois equivariant. Its restriction to rational points is trivial because \(\mu_3(\mathbb Q)=\{1\}\). The rational subspace is isotropic of dimension at most three, matching the constructed lower bound. |
| Classical construction and benchmark | Howe–Leprévost–Poonen Proposition 14 supplies the gluing mechanism; the direct equations above verify this model. The question after Levin–Yan–Wiljanen Theorem 9 concerns exactly hyperelliptic genus three and rational Jacobian \(3\)-rank three. |

The [exact checker](verify_genus_three_marked_elliptic_quotients.py)
checks the squarefreeness, quotient identities, map degrees and
elliptic data. The sign-character and Weil-pairing arguments remain
written proof inputs. Specialist proof review and comparison with
later models are the open obligations for this standalone existence
result. Neither the full torsion group nor geometric simplicity is
part of HG1's assertion; HG6 supplies the former separately.

## Three specialized Kummer directions and a common conductor

**Theorem HG2.** Impose the rational parameter congruences
\[
 t\equiv1\bmod 9,\qquad t\equiv1\bmod13,\qquad
 t\equiv4\bmod19,\qquad t\equiv1\bmod31 .
 \tag{6}
\]
The field \(K=\mathbb Q(\sqrt{F(t)})\) is real quadratic,
with discriminant \(D\).
The three elements
\(\alpha_i=Y_i+h_i X_i+h_i+1\) are independent in
\(K^\times/K^{\times3}\).
The three \(D\)-twists of (2) are pairwise nonisogenous
elliptic curves over \(\mathbb Q\), each of positive rank
and conductor \(10D^2\).

First \(F(t)>0\) for all real \(t\). In (3), substitute
\(y^2=2/3-2x^2\) and take \(0\le x^2\le 1/3\).
The right hand side is concave as a function of \(x^2\),
and its endpoint values are \(1/36\) and \(25/9\).
Thus the specialized fields are real. Also
\(F(1)=129\equiv3\bmod9\), so the field is ramified
at \(3\), with local squareclass \(3\).

At \(13,19,31\), (3) has the following split evaluations.
The second column specifies \(w\) rather than \(R\).
Write each cube residue \(\alpha_i^{(q-1)/3}\) as a power
of the indicated primitive cube root in \(\mathbb F_q\).
\[
 \begin{array}{c|r|r|r|c|c}
 q&t&w&\zeta&
 (\alpha_1,\alpha_2,\alpha_3)\bmod q&
 \text{exponents}\\ \hline
 13&1&6&3&(9,10,4)&(2,1,2)\\
 19&4&7&7&(15,3,17)&(2,1,1)\\
 31&1&6&5&(20,10,8)&(1,1,0).
 \end{array}
\]
The rows have nonzero determinant modulo three.
The quadratic norms of the \(\alpha_i\) are
\(-X_i^3\), so the other split branch negates each
corresponding row. Independence therefore holds on (6).
The cubic factor after removing \(X\) from the \(3\)-division
polynomial of each \(E_i\) is irreducible over \(\mathbb Q\).
Hence there is no nonzero anti-invariant \(3\)-torsion
point in \(E_i(K)\).
The [Cohen–Pazuki evaluation](sources/cohen-pazuki-2009-three-isogeny.pdf)
on the quadratic twist differs from
\(\alpha_i\) by a cube or inversion, as in BT2. The
noncubic classes give infinite-order twist points.

The base conductors of the three curves are \(90,90,30\).
As shown in HG3 below, \(2\) and \(5\) both split in \(K\),
so \(D\) is the positive squarefree radicand and is
coprime to \(10\). At \(3\), each twist is locally
isomorphic to the twist by \(3\). Those three fixed
twists have conductor \(720=2^4\cdot3^2\cdot5\), so only
their exponent two at \(3\) is relevant. At the split
prime \(2\) the local twist is trivial and preserves
the base exponent one; the same holds at \(5\).
At other primes dividing \(D\) the base curves have
good reduction and the twist conductor exponent is two.
Thus all three conductors are
\[
 N=2\cdot3^2\cdot5\,(D/3)^2=10D^2.
\]
Importing the entire conductor of the twist by \(3\)
would incorrectly replace the exponent at \(2\) by four.
Twisting preserves rational isogeny and nonisogeny.

## Two independent valuation obstructions

**Proposition HG3.** For any nonsplit quadratic
specialization of (1) away from poles and zeros of the
displayed norm functions, \(2\) and \(5\) split in \(K\).
At \(2\) the classes of \(\alpha_1,\alpha_3\) have zero
valuation modulo three, and \(\alpha_2\) has nonzero
valuation. At \(5\), the classes of \(\alpha_2,\alpha_3\)
have zero valuation modulo three, and \(\alpha_1\) has
nonzero valuation. Under (6), the virtual-unit subspace
of the marked span is exactly the line of \(\alpha_3\).
At \(t=1\), the class of \(\alpha_3\) is nontrivial and
comes from a unit of \(\mathbb Q(\sqrt{129})\).

At \(2\) the valuations of the two conic terms \(6x^2\)
and \(3y^2\) have opposite parity. Their minimum must be
one, so \(x\) is odd and \(y\) is even. Reduction
modulo eight shows \(v_2(y)=1\). Put \(y=2u\) with \(u\)
odd, so \(3x^2+6u^2=1\). Reducing modulo sixteen gives
\(x^2\equiv9\bmod16\). From the second row of (4),
\[
 X_2=\frac{-1215 x^4+126x^2+1}{576x^2}.
\]
Write \(x^2=1+8j\) with \(j\) odd. Then
\[
 X_2=-\frac{17+288j+1215j^2}{9x^2}
\]
is even. Its associated linear term is
\(L_2=(1-3X_2)/4\) of valuation \(-2\).
The ratio \(Y_2^2/L_2^2=1+X_2^3/L_2^2\) is
\(1\bmod 2^7\), so \(2\) splits in \(K\).
On one branch \(Y_2/L_2\equiv1\bmod4\), which gives
\(v_2(\alpha_2)=v_2(2L_2)=-1\). The other branch has
opposite valuation modulo three by the cube norm.
As \(U_2=X_2+1=w^2/(16x^2)\) is odd, \(v_2(w^2)=4\).
In each of the first and third rows of (4) this makes
\(U_i\) odd, hence \(X_i\) even and the respective linear
terms \(L_i\) have valuation \(-1\).
On one branch \(v_2(\alpha_i)=v_2(2L_i)=0\), and the norm
again gives a multiple of three on the other.

At \(5\), the conic forces \(v_5(y)=0\). A positive
valuation would require \(x^2\equiv2\bmod5\).
A negative valuation would require \(x\) to have the same
valuation and \((y/x)^2\equiv-2\bmod5\).
In the first row of (4),
\[
 X_1=\frac{-135 y^2/16-5/2+25/(9y^2)}{4}.
\]
If \(y^2\equiv1\bmod5\) then \(X_1/5\equiv0\bmod5\),
and if \(y^2\equiv4\bmod5\) then \(X_1/5\equiv1\bmod5\).
In either case \(L_1=(5+3X_1)/2\) has valuation one.
Hence \(Y_1^2/L_1^2\equiv1\bmod5\), which gives
splitting and \(v_5(\alpha_1)=1\) on one branch.
For \(\alpha_2,\alpha_3\) the constant terms of the
linear forms are units at \(5\). The cube norm then
gives the virtual-unit condition by the same local
argument as in BT2.

For \(t\) satisfying (6), \(3\) is ramified and there is
only one prime above it. Any element with rational cube
norm has valuation divisible by three at a rational
prime with just one prime above it. At every prime
other than \(2,3,5\), the coefficients of all three
linear terms are integral and their constants are units.
The pole or unit argument of BT2 applies. Thus the
two independent valuation obstructions cut out exactly
the specified line.

At \(t=1\), write \(r=\sqrt{129}\) with the sign giving
\(w=12r/81\). The field has trivial class group, and
\[
 \alpha_3=-\frac{251}{50}-\frac{217r}{250}
  =(16855-1484r)\left(-\frac{397}{10}-\frac{7r}{2}\right)^3 .
\]
Here \(16855-1484r\) is a fundamental unit, up to
inversion and sign. This is an explicit specialization
where a noncubic virtual unit yields the trivial ideal
class. The class group and fundamental unit in this
example are checked with proof enabled.

## An unbounded family with the same three ranks and conductor law

**Corollary HG4.** At least
\(\gg X^{1/4}/(\log X)^2\) real quadratic fields with
discriminant at most \(X\) satisfy HG2 and HG3. There are
\(\gg Z^{1/8}/(\log Z)^2\) such common conductor values
at most \(Z\).

The integral homogenization of \(F\) is a squarefree
binary octic. Apply
[Stewart–Top, Theorem 2](sources/stewart-top-ranks-of-twists.pdf)
with \(k=2\) and the fixed congruences (6) on the
numerator and denominator, the latter congruent to one.
The resulting distinct squarefree parts are all positive
and give the required discriminants by HG2–HG3.
The conductor formula is injective in \(D>0\), which
gives the second lower bound. The
[exact checker](verify_genus_three_marked_elliptic_quotients.py)
replays the three maps and the witnesses for the local
and conductor calculations.

## Exact transfer of three-primary descent

**Theorem HG5.** For either curve in HG1 or
[MO1](QUADRATIC_MIRROR_CLASS_RANK_FOUR_FROM_MARKED_OCTIC.md#a-second-marked-octic),
let \(J=\operatorname{Jac}(C)\), let
\(\pi_i:C\to E_i\) be the specified degree-eight maps, and put
\[
 A=E_1\times E_2\times E_3,\qquad
 \Phi=\sum_i\pi_i^*:A\longrightarrow J,\qquad
 \Psi=(\pi_{1*},\pi_{2*},\pi_{3*}):J\longrightarrow A.
\]
Then
\[
 \Psi\Phi=[8]_A,\qquad \Phi\Psi=[8]_J,\qquad
 \deg\Phi=\deg\Psi=8^3=2^9.
\]
For every \(d\in\mathbb Q^\times/\mathbb Q^{\times2}\) and
every integer \(n\ge1\), these maps induce isomorphisms
\[
 \operatorname{Sel}_{3^n}(J^d/\mathbb Q)
 \simeq\bigoplus_{i=1}^3\operatorname{Sel}_{3^n}(E_i^d/\mathbb Q),
 \qquad
 \Sha(J^d/\mathbb Q)[3^n]
 \simeq\bigoplus_{i=1}^3\Sha(E_i^d/\mathbb Q)[3^n].
\]
They also identify the full \(3\)-primary Sha groups.
No finiteness assumption on Sha is needed.

For the proof, the pullbacks occupy distinct nontrivial
characters of the sign group. For \(i\ne j\), choose a
sign involution whose eigenvalues on the two images are
opposite. Equivariance gives
\(\pi_{i*}\pi_j^*=-\pi_{i*}\pi_j^*\).
The group of homomorphisms of abelian varieties has no
integer torsion, so the cross term vanishes. Equivalently,
pairwise rational nonisogeny of the targets makes it zero.
On the diagonal, push-pull for a degree-eight morphism gives
\(\pi_{i*}\pi_i^*=[8]\). Thus \(\Psi\Phi=[8]_A\).
In particular \(\ker\Phi\subset A[8]\) is finite; since
\(\dim A=\dim J=3\), \(\Phi\) is an isogeny.
Composing with the surjection \(\Phi\) now gives
\(\Phi\Psi=[8]_J\). Under the canonical principal
polarizations, pullback and pushforward are dual.
Hence their degrees agree and
\[
 (\deg\Phi)^2=\deg[8]_A=8^6.
\]
The maps are defined over \(\mathbb Q\) and commute with
\([-1]\), so both identities persist after every quadratic
twist.

Set \(m=3^n\), and choose an integer \(a\) with
\(8a\equiv1\bmod m\). On \(m\)-torsion, \(\Phi^d\)
and \(a\Psi^d\) are inverse Galois-module maps. They
therefore identify global and local \(H^1\).
For each completion \(k=\mathbb Q_v\), the same maps are
inverse on \(A^d(k)/mA^d(k)\) and \(J^d(k)/mJ^d(k)\).
Naturality of the Kummer connecting maps identifies
their images in local \(H^1\), including at \(v=3\)
and the archimedean place. Taking the global classes
satisfying all local Kummer conditions proves the Selmer
isomorphism. The product has the direct sum of the three
elliptic local conditions. Finally, the induced maps on
global and local \(H^1\) of the abelian varieties preserve
the kernel defining Sha. Their composites are multiplication
by eight, which is invertible on every \(3^n\)-torsion
subgroup and on the full \(3\)-primary group.

This transfer uses the particular isogeny of degree \(2^9\).
The earlier genus-five decomposition with degree \(3^8\)
does not permit the same argument at three. The
genus-eleven cubic cover likewise needs its own descent
analysis; its power-of-three isogeny is not covered by HG5.

The written push-pull and Kummer argument proves the
unrestricted statement. The Sage replay checks the
displayed maps and their degrees, not all Selmer groups.

The internal replay used SageMath 10.9 from the repository
root, with both commands passing:
```sh
sage -python research/arithmetic/verify_genus_three_marked_elliptic_quotients.py
sage -python research/arithmetic/verify_marked_octic_mirror_class_rank_four.py
```
The first includes the local conductor exponents and the
conductor fixture at \(D=129\); the second checks the MO
norm identities, local data and conductor inputs. These
are internal exact computations, not independent review
or a computation of every Selmer group.

## Rational points and the full Mordell–Weil group

**Theorem HG6.** For the curve (1),
\[
 C(\mathbb Q)=\{(-1,\pm9),(0,\pm4),(2,\pm36),\infty_+,\infty_-\},
 \qquad
 J(\mathbb Q)\simeq\mathbb Z/3\oplus\mathbb Z/6\oplus\mathbb Z/12.
\]
In particular \(\operatorname{rank}J(\mathbb Q)=0\),
\(\#J(\mathbb Q)=216\), and its full three-primary subgroup is
\((\mathbb Z/3)^3\). The conductor of \(J\) is
\(90\cdot90\cdot30=243000\). Here \(R/t^4\) has value
\(\pm1\) at \(\infty_\pm\).

**Rank and reduction.** Exact elliptic descent, with the rank database
disabled, gives rank bounds \((0,0)\) for all three factors (2).
Their Cremona labels are respectively \(90a1,90b1,30a2\), and their
rational torsion orders are \(6,6,12\). The isogeny in HG1 gives rank
zero; the conductor is isogeny invariant. At good primes the orders are

| \(p\) | 7 | 11 | 13 | 17 | 19 |
|---|---:|---:|---:|---:|---:|
| \(\#J(\mathbb F_p)\) | 432 | 1296 | 3888 | 3456 | 13824 |

The gcd is 432, so rational torsion has order dividing
\(16\cdot27\). HG1 therefore determines the full three-primary part,
including the absence of rational nine-torsion. The following argument
determines the remaining two-primary part; the gcd alone is not its order.

**Rational points.** The first factor is \(90a1\), equivalently LMFDB
\(90.a4\), and its six rational points in coordinates (2) are
\[
 O,\quad(-1,0),\quad(0,\pm5/2),\quad(5,\pm15).
\]
The proof uses exact elliptic descent and torsion enumeration, rather
than assuming that a database rank or numerical analytic rank is proved.
For a rational point of the conic, \(y=0\) would force \(x^2=1/3\),
and the projective conic has no rational point at infinity. Thus (5)
has finite abscissa \(U=X+1\), necessarily \(0,1\), or \(6\).
Substitute these into
\[
 -\frac{135}{16}y^4+\left(\frac32-4U\right)y^2+\frac{25}{9}=0.
\]
Only \(U=1\) has rational roots, namely \(y=\pm2/3\): its factorization
is \(-135(y-2/3)(y+2/3)(y^2+20/27)/16\).
The other two quartics have no rational roots, as exact factorization
over \(\mathbb Q\) certifies. Then \(x=\pm1/3\) and \(w=\pm4/3\).
The conic parametrization gives \(t=-1,0,2,\infty\); substitution into
(1), including both leading-coefficient branches, gives precisely the
eight stated points. This is an exhaustive elliptic-fibre argument.

**The two-primary upper bound.** At 7 the whole Sylow two-subgroup is
\((\mathbb Z/4)^2\). A short exact certificate in the
[arithmetic checker](../../results/genus-three-rational-three-torsion/verify_arithmetic.py)
uses the reductions of
\[
 I=[\infty_- -\infty_+],\quad P=[(0,4)-\infty_+],\quad
 Q=[D-2\infty_+],\quad
 D:\ (t^2+1,R-t+2)=0\quad\text{over }\mathbb F_7.
\]
The classes \(27I,27P,27Q\) are killed by four and generate subgroups
of orders 4, 8, 16 successively. Exactly four of these sixteen elements
are killed by two. As \(v_2(432)=4\), this exhausts the Sylow group.
Good reduction injects rational two-primary torsion into this group.

**A nondivisible rational point of order two.** Put
\(T=3[(0,4)-\infty_+]\). The polynomial identity
\[
 \begin{split}
 g_0&=t^6-3t^5-3t^4-12t^3+6t^2-12t-8,\\
 g_0^2-F(t)(t^2+2)^2&=-200t^6
 \end{split}
\]
gives
\(\operatorname{div}(g_0+(t^2+2)R)=6(0,4)-6\infty_+\);
hence \(2T=0\). On the good reduction at 17, the usual even-degree
\(t-\theta\) homomorphism kills doubles and sends a rational infinity
to the trivial class. This is precisely
[Poonen–Schaefer, Section 5, Proposition 5.1 and (8)](sources/poonen-schaefer-explicit-descent.pdf),
with exponent two; the rational point ensures
\(\operatorname{Pic}^0(C)=J(\mathbb Q)\), and likewise over
\(\mathbb F_{17}\). No assertion that the fake descent map is injective
is used. The image of \(T\) is \(-\theta\), modulo squares and scalars.
The factor \(t^2+5\) of \(F\bmod17\) is irreducible. In its residue
field \(\mathbb F_{17^2}\), the norm of \(-\theta\) is 5, a nonsquare
in \(\mathbb F_{17}\). Multiplication by any nonzero scalar \(c\) changes
this norm to \(5c^2\), still a nonsquare. Thus \(T\) is nonzero and
is not twice a rational Jacobian point, already after reduction at 17.

**A point of order four and completion.** The following Pell certificate
gives \(12I=0\):
\[
 \begin{split}
 A={}&-t^8+8t^7-4t^6-52t^5-115t^4+296t^3+746t^2+764t-139,\\
 B={}&-t^{12}+11t^{11}-23t^{10}-74t^9-3t^8+1053t^7+621t^6\\
     &{}-2916t^5-8697t^4-3923t^3+487t^2+278t-4444,\\
 B^2-FA^2={}&19440000.
 \end{split}
\]
The leading terms show
\(\operatorname{div}(B+AR)=12\infty_- -12\infty_+\).
The reduction of \(3I\) has order four at 7, so \(3I\) has order four
over \(\mathbb Q\). Its unique nonzero double cannot equal \(T\), since
\(T\notin2J(\mathbb Q)\). Hence the rational two-primary group contains
\(\mathbb Z/4\oplus\mathbb Z/2\). A larger subgroup of
\((\mathbb Z/4)^2\) must be the entire group, in which every element of
order two is a double. The obstruction for \(T\) excludes this case.
Thus its order is eight and the claimed invariant factors follow.

The exact replay is
```sh
sage -python results/genus-three-rational-three-torsion/verify_arithmetic.py
```
from the repository root. SageMath 10.9 internally replayed the proved
elliptic rank bounds, torsion enumeration, fibres, principal divisors,
the sixteen-element finite Sylow certificate and the residue obstruction.
This is not an independent replay or a computation of the full Sha group.
The [marked-norm deformation calculation](GENUS_THREE_MARKED_TORSION_DEFORMATIONS.md)
uses the same three cubic norm certificates and records the still-open
geometrically simple, infinite-family, virtual-unit and large-Sha targets.

## Frobenius powers and the three-primary groups at 17

For a smooth genus-\(g\) curve \(C/\mathbb F_q\), let
\(P(T)=\det(T-F\mid T_\ell\operatorname{Jac}(C)\otimes\mathbb Q_\ell)\).
The extension count \(q^j+1-\#C(\mathbb F_{q^j})\) is the
\(j\)-th power sum of the \(2g\) Frobenius roots. Newton's identities
give the first \(g\) coefficients after the leading coefficient from
the first \(g\) counts. The pairing \(\alpha\leftrightarrow q/\alpha\)
determines the others. In particular \(\#J(\mathbb F_q)=P(1)\) and
\(\#J(\mathbb F_{q^2})=P(1)P(-1)\). These are the standard
zeta-function identities. An integral hypothesis gives additional
information about the group structure over higher extensions.

**Proposition HG16.** Let \(A/\mathbb F_q\) be a principally polarized
abelian variety of dimension \(g\), and let \(\ell\) be an odd prime
with \(\ell\nmid q\) and \(q\equiv-1\bmod\ell\). Suppose
\(\dim_{\mathbb F_\ell}A(\mathbb F_q)[\ell]\ge g\). There are two
\(g\)-tuples of positive integers \(e_i^+, e_i^-\) such that, for every
\(n\ge1\),
\[
 A(\mathbb F_{q^n})[\ell^\infty]\ \simeq\
 \bigoplus_{i=1}^{g}\mathbb Z/\ell^{e_i^++v_\ell(n)}\mathbb Z
 \ \oplus\
 \begin{cases}
 0,&n\text{ odd},\\
 \displaystyle\bigoplus_{i=1}^{g}
       \mathbb Z/\ell^{e_i^-+v_\ell(n)}\mathbb Z,&n\text{ even}.
 \end{cases}
 \tag{HG16}
\]
Their sums are \(v_\ell(P(1))\) and \(v_\ell(P(-1))\), respectively.
If both valuations equal \(g\), all the exponents \(e_i^\pm\) equal
one. The same sums can be obtained from the two group orders over
\(\mathbb F_q\) and \(\mathbb F_{q^2}\).

To prove this, the rational \(\ell\)-torsion is isotropic for the
perfect Weil pairing. Indeed \(F\) fixes its vectors and multiplies
the pairing by \(q=-1\) in additive coordinates on \(\mu_\ell\).
Thus the rational subspace has dimension exactly \(g\) and is
Lagrangian. Pairing with it identifies the quotient with its dual
on which \(F\) acts as \(-1\). These distinct scalars give the
decomposition into the \(+1\) and \(-1\) eigenspaces modulo \(\ell\).
Over \(\mathbb Z_\ell\) the two coprime factors of the characteristic
polynomial modulo \(\ell\) lift by Hensel's lemma to coprime monic
factors. Bézout and Cayley–Hamilton split \(T_\ell A\) into the
corresponding rank-\(g\) summands \(T_+\) and \(T_-\), with
\(F|_{T_\pm}\equiv\pm I\bmod\ell\). Define \(e_i^+\) as the
valuations of the Smith factors of \(F-I\) on \(T_+\) and \(e_i^-\)
as those of \(-F-I\) on \(T_-\). These maps are nonsingular over
\(\mathbb Q_\ell\) by the Weil absolute values \(q^{1/2}>1\).
The complementary factors at \(+1\) and \(-1\) are units, giving
the determinant valuation assertions.

For any endomorphism \(B\equiv I\bmod\ell\) on a free
\(\mathbb Z_\ell\)-module, the factor multiplying \(B-I\) in
\(B^m-I\) is a unit if \(\ell\nmid m\), since it reduces to \(mI\).
For \(m=\ell\) this factor is \(\ell\) times a unit. To see the
latter, put \(D=B-I\) and divide the binomial polynomial
\(\sum_{j=1}^{\ell}\binom{\ell}{j}D^{j-1}\) by \(\ell\).
The intermediate terms are divisible by \(\ell\) and the last
term is divisible by \(\ell^{\ell-2}\), so the quotient is
congruent to \(I\) modulo \(\ell\). Iteration shows that each
Smith valuation for \(B^n-I\) increases by exactly \(v_\ell(n)\).
Apply this on \(T_+\) to \(F\) and on \(T_-\) to \(-F\) for even
\(n\). For odd \(n\), \(F^n-I\) is invertible on \(T_-\).
The \(\ell\)-primary rational group is the kernel on
\(T_\ell A\otimes\mathbb Q_\ell/\mathbb Z_\ell\), equivalently the
cokernel on \(T_\ell A\), since the map over \(\mathbb Q_\ell\) is
invertible. This proves (HG16).
[Rybakov, §2, Frobenius cokernels](https://arxiv.org/abs/0903.0106v4).

**Application to HG1.** At \(p=17\) the hyperelliptic octic \(F(t)\)
in (1) is squarefree. The successive degrees in the Euclidean
algorithm for \(F,F'\) over \(\mathbb F_{17}\) are
\(8,7,6,5,4,3,2,1,0\). The elliptic models (2) also have good
reduction there, with cubic discriminants \(2,13,16\bmod17\),
respectively. The isogeny in HG1, induced by the three degree-eight
maps, preserves the Frobenius polynomial. Prime-to-17 reduction preserves the three independent
rational three-torsion points.

For exact counts, reduce \(h_i\) to \(10,12,13\), respectively.
In the following table the second column lists \(x\) for which
\(x^3+(h_i x+h_i+1)^2\) is a nonzero square, and the third lists
its zeros. Each nonzero square contributes two points and each
zero one point. There is one point at infinity.

| \(h_i\bmod17\) | Nonzero-square arguments | Zero arguments | \(\#E_i(\mathbb F_{17})\) | Trace |
|---:|---|---|---:|---:|
| 10 | \(0,3,4,5,6,7,8,9,11,12\) | \(1,2,16\) | 24 | \(-6\) |
| 12 | \(0,9,11,14\) | \(2,8,16\) | 12 | \(6\) |
| 13 | \(0,1,5,11\) | \(4,15,16\) | 12 | \(6\) |

Consequently \(P(T)=(T^2+6T+17)(T^2-6T+17)^2\),
\(P(1)=24\cdot12^2=3456\), and \(P(-1)=12\cdot24^2=6912\).
As an exact count check, evaluating the octic directly over the base
field and its extensions defined by \(u^2-3\) and \(u^3+3u+1\)
gives \(12,284,5004\) curve points, respectively. Both displayed
determinants have three-adic valuation three. For every odd \(n\), the
three-primary group of the HG1 reduction over \(\mathbb F_{17^n}\)
is \((\mathbb Z/3^{1+v_3(n)}\mathbb Z)^3\). For every even \(n\)
it is \((\mathbb Z/3^{1+v_3(n)}\mathbb Z)^6\). In particular the
least extension degree making all of \(J[3^a]\) rational is
\(2\cdot3^{a-1}\) for each \(a\ge1\).

The group formula uses the rational torsion directions in addition
to the counts. The earlier order calculation at 17 gives the
three-adic order at degree one. The second determinant and the
integral splitting give the full three-primary structure over
every extension. For a prospective simple genus-three example,
a good prime with a three-adic order of exactly three still
certifies that a known rank-three rational subgroup is the full
three-primary torsion. Geometric simplicity and other torsion
primes require separate tests.
[Müller–Reitsma, §1.1 and Theorem 1.1](sources/muller-reitsma-genus-three-torsion-2211.03372v4.pdf).
