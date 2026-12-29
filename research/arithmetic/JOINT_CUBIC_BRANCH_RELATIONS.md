# Joint relations at two split cubic branch fibres

There is a second gain from the **same** joint line. For example, take
\[
              y^2=x^{2m}-23326x^m+1,\qquad m=7^r,\quad r\ge0,
\]
and cube the parameter twice. The gains over pullback in the part
fixed by the current cubic deck group are two and one. The full
valuation loss is zero at both levels. For \(m=1\) the rational
three-ranks are exactly \(0,2,3\) and stay at three for every
subsequent split continuation. Increasing \(r\) increases the
starting genus, without increasing the number of these steps.

Two general conclusions help distinguish this stopping phenomenon
from the question of an unbounded construction.

* From a fixed initial curve of genus at least two, arbitrarily long
  paths of joint gains would already suffice. They give an infinite
  path with bounded valuation loss on the **full** rational three-torsion.
  The two split branches may move.
* Even allowing the initial curve to vary, a fixed split pair with a
  joint relation at depth \(n\) gives \(n\) independent directions
  simultaneously surviving the local conditions there. Starting on
  any conic, the relation fails by depth two for that pair.

## What persistence would give

Use smooth projective double covers over \(\mathbb Q\). On a split
fibre put \(\Delta_a=P_a^+-P_a^-\) and \(\delta_a=[\Delta_a]\),
transporting signs on rational lifts. A step branches a cubic map
of lines at two such fibres and normalizes the base change. In line
coordinates it has the form \(x=d z^3\), \(d\in\mathbb Q^\times\).
Write \(C_i,J_i\) for the curve and Jacobian at depth \(i\), and
\(K=\mathbb Q(\zeta_3)\). A joint relation downstairs means
\[
       D_\epsilon=\Delta_0+\epsilon\Delta_\infty,\quad
       [D_\epsilon]\in3J(\mathbb Q),\qquad \epsilon\in\{1,-1\}.
\]
It supplies a *joint gain* at the step. Indeed choose \(f\) with
\(\operatorname{div}f\equiv D_\epsilon\bmod 3\) as divisors. There
is a rational point for divisor descent. Replacing \(f\) by
\(\iota f/f\) for the hyperelliptic involution preserves the residues
and makes its norm one. Then \(\operatorname{div}(\pi^*f)/3\)
gives a new rational three-torsion class modulo pullback, fixed
by the geometric deck group. The whole fixed gain equals the
dimension of the relation space by
[VF1](VARYING_CUBIC_BRANCH_FIBRES.md#detecting-new-classes-and-testing-the-next-branch).
Pullback is injective. Once the pair has ramified, [NS1](NORMALIZED_CUBIC_SWITCH.md#a-split-fibre-cannot-supply-an-individual-gain-twice)
leaves just the two possible lines \(a=\pm b\), at most one at
a time. Pushforward of lifted differences gives the original
differences. Thus on a fixed pair switching signs cannot restart a
failed line or replace a surviving one.

Write \(V=J(\mathbb Q)[3]\) and take \(\lambda,M=\dim V-\lambda\)
as in [R2](QUADRATIC_THREE_RANK_GROWTH.md#specialization-without-a-rational-branch-point).
A row at a split local parameter records valuations modulo three
of norm-one functions for \(V\). A nonsplit parameter gives a zero
row. The loss is the minimum rank of a choice of one row per prime.

**Theorem JR1 (norms along a joint relation).**

Suppose a fixed split pair has a joint relation on \(C_n\).
For \(n\ge1\) there are \(n\) independent rational three-torsion
classes on \(C_n\), one gained at each step, with zero simultaneous
valuation loss on their span. On the next cubic cover one can add
another independent class with loss at most one on the enlarged
span, or zero for a suitable last scale. In particular
\(M(C_n)\ge n\) when the genus is at least two.

*Proof.* Take \(f_n\) as above and recurse by
\(f_{j-1}=\operatorname{Norm}_{C_j/C_{j-1}}f_j\).
The involution commutes with the maps. Divisors push forward under
norm, so each \(f_i\) has norm one for its double cover and the
prescribed signed residues. Use \(f_{j-1}\) for the gain at step
\(j\). Independence follows successively from VF1.

At the positive zero use \(z\) upstairs and \(x=d_j z^3\)
downstairs. If the leading term of \(f_j\) is \(A z^e\), that of
\(f_{j-1}\) is \(A^3(x/d_j)^e\), by multiplication over the three
conjugates. Pulled back, its coefficient is a cube and the order
is a multiple of three. Both properties persist under all later
substitutions. At each prime a sufficiently close split parameter
to zero therefore kills all \(n\) evaluations modulo three in
valuation. One can avoid any finite list of excluded parameters.

At the next step \(f_n\) has coefficient \(A d_{n+1}^e\) after
pullback, with \(e\equiv1\bmod3\). Only this last coordinate can
cost a dimension. Taking \(d_{n+1}=A^{-1}\) also makes it a cube.
These bounds concern the displayed span, allowing other rational
classes in \(V\). \(\square\)

There is a moving version of the argument. Suppose a set of split
labels survives to level \(n\), and make a graph joining two labels
when their differences agree up to sign modulo \(3J_n(\mathbb Q)\).
In any one connected component, count the steps whose two endpoints
belong to it. Then \(M(C_n)\) is at least that count in genus at
least two. Indeed for each counted step take a relation on its
endpoints at the top, then norm down to the level just before the
step. At the step itself the leading coefficient is a cube at the
first endpoint by the same norm calculation. This persists at its
later lifts, including unramified ones, since the order is a multiple
of three. By VF1 the evaluation on a difference only depends on
its class modulo three and equals the square of the positive leading
coefficient modulo cubes. Thus every one of these independent gains
has cube coefficient at **one common label** of the component. Use
local parameters near that label. In particular, if the same pair
is used for \(k\) joint gains with other steps interspersed, the
level just before the last use has at least \(k-1\) such directions.

## Uniform control when the pair can move

**Theorem JR2 (bounded loss from a fixed starting curve).**

Fix an initial double cover of genus at least two. There is a finite
set of primes \(S\) depending only on that cover such that on every
path of successive joint gains at split pairs, all levels with a
further joint gain have \(\lambda\le |S|\). For a finite path one
can choose its last scale to include the last level in the bound.
Arbitrarily long such paths from the fixed curve are equivalent to
an infinite such path. Either would imply unbounded three-ranks of
both real and imaginary quadratic class groups.

*Proof.* By [Faltings, Satz 7](sources/faltings-1983-endlichkeitssaetze.pdf#page=17)
the initial list of split rational labels is finite. Rational labels
upstairs inject into that list since rational cubing is injective and
a split lift projects to a split fibre. Include 2 and 3 in \(S\)
and enlarge it so the initial double cover has a smooth proper
model away from \(S\) with geometrically integral fibres, reduced
branch divisor étale over the base, and the split labels distinct
and disjoint from the branch divisor on the line. This is possible
by clearing denominators and excluding the discriminant and finitely
many coincidences of sections.

Suppose these properties hold at a level. Work at \(p\notin S\).
Send the chosen labels to zero and infinity by a projective
coordinate change integral and invertible at all such primes,
using primitive homogeneous coordinates with unit determinant
there. There are two cases for a step admitting a further joint gain.

1. If a third split label lifts, normalize that label and its lift
   to one. The scale is now one. Equivalently, for a given third
   label downstairs its coordinate specifies the scale modulo
   rational cubes.
2. Otherwise the next gain must use the same pair. Take its
   function upstairs and norm it down as in JR1, obtaining \(f\)
   downstairs. Its leading coefficient at the positive zero has
   valuation divisible by three. Indeed on the smooth model the
   vertical coefficient of \(\operatorname{div}f\) vanishes, since
   the fibre is integral and \(\iota f=1/f\). The horizontal divisor
   differs from the signed sections by three times a divisor.
   The regular local ring at the section is factorial, so locally
   \(f=x\cdot u\cdot h^3\) with \(u\) a unit and \(h\) rational.
   Taking the leading term along the section gives the assertion,
   allowing zeros or poles of \(h\). But that coefficient equals
   \(A^3 d^{-e}\) by JR1 with \(3\nmid e\). Hence \(3\mid v_p(d)\).

In both cases we can rescale the new coordinate over \(\mathbb Q\)
so that \(d\) is a unit outside \(S\). The cubic map is étale
away from the two sections, so the inverse image of the branch
divisor stays étale. The resulting double cover is smooth, also
at the endpoints where the previous cover was étale. Its geometric
fibres stay connected since they are branched. Distinct split
labels remain disjoint because they have distinct images. This
proves the induction. At the last step without a further required
gain choose unit scale, since the relation is downstairs.

For any class of \(V\) use the same vertical argument on its norm-one
function, now with every horizontal multiplicity divisible by three.
Locally it is a unit times a cube. Properness extends local points
over the valuation ring, so all rows outside \(S\) vanish on **all**
of \(V\). This proves the claimed bound.

At each vertex there are finitely many pairs and only finitely many
scales modulo cubes for steps admitting further gains, since the
group of \(S\)-units modulo cubes is finite. Equivalent scales
give isomorphic continuation problems by rescaling the line.
Discard terminal steps. If depths are unbounded, repeatedly choose a
child with unbounded remaining depths in this finitely branching tree.
This gives an infinite path. Its rational three-rank increases at
least by one each time, so \(M\) tends to infinity. R2 gives both
mirror ranks at least \(M-1\), as claimed. \(\square\)

For a fixed pair the same argument works from any genus, using just
the two specified sections and case 2. In particular the problem
for one fixed pair reduces to finding divisibility at unbounded
depth along a finitely branching tree of scales. Even without a
fixed starting curve JR1 suffices if the depths are unbounded.

## Exactly when a split conic gives a second gain

Normalize a double cover of genus zero with two split fibres to
\[
  C_0:\ y^2=x^2+b x+1,\qquad b\in\mathbb Q,\quad b^2\ne4.
\]
Indeed the constant and leading coefficients are nonzero squares
after putting the two fibres at zero and infinity. Take the positive
sign at zero to be \(y=1\) and at infinity to be \(y/x=1\).
Write \(x=d u^3\) and then \(u=k z^3\), with nonzero rational scales.
Since \((y/d)^2=u^6+(b/d)u^3+(1/d)^2\), the first cover
is in the genus-two family of
[Levin–Yan–Wiljanen, proof of Theorem 9](sources/levin-yan-wiljanen-large-three-rank.pdf#page=13).
The additional question is whether a given signed combination of
its two boundary differences admits a rational third.

**Theorem JR3 (the second joint gain).**

The plus relation on \(C_1\) holds exactly when \(d\) is a rational
cube and
\[
        D=b-2=-108\left(\frac{t(t-1)}{t^3-3t^2+1}\right)^3,
                   \qquad t\in\mathbb Q\setminus\{0,1\}.        \tag{1}
\]
The minus relation has the same test with \(b\) replaced by \(-b\).
For either sign the first two deck-fixed gains are then two and one
for every \(k\).

*Proof.* For \(s=\pm1\) put
\[
 h_s=\frac{y-(x+s)}{y+(x+s)}, \qquad g_s=(b-2s)/4 .
\]
On \(C_0\) the divisor is \(s\Delta_0+\Delta_\infty\), since the
product of the numerator and denominator is \(4g_s x\). These
independent residue vectors give the two classes on \(C_1\).
Their positive leading coefficients at zero and infinity on \(C_1\)
are respectively \((g_s d)^s\) and \(g_s/d\). Evaluation on a plus
relation would force both \(g_+^2\) and \(d^{-2}\) to be cubes by
VF1. Thus we can take \(d=1\) by rescaling \(u\). Replacing
\((x,u)\) by \((-x,-u)\) reverses the infinity sign and changes
\(b\) to \(-b\), giving the other case.

The inversion \((u,y)\mapsto(1/u,y/u^3)\) gives the degree-two map
\[
 v=\frac{u}{(1+u)^2},\qquad w=\frac y{(1+u)^3},\qquad
 E:\ w^2=(1-3v)^2+Dv^3 .
\]
Here \(D\ne0,-4\), so the cubic is smooth. With origin at infinity,
\(T=(0,1)\) is a flex of order three. The pullback of
\([T]-[-T]\) is \(D_+\), so the plus relation is equivalent to
\(T=3R\) on \(E(\mathbb Q)\). Indeed pushforward after pullback
is multiplication by two, and \([T]-[-T]\) represents \(2T\).
Any such \(R\) has order nine.

For clarity we derive the specialization of the order-nine Tate
normal form used in [Bennett–Ingram, proof of Proposition 3](https://personal.math.ubc.ca/~bennett/BI.pdf#page=3).
Put \(R=(0,0)\) and its tangent at \(Y=0\) in a Weierstrass equation.
The coefficient of \(Y\) is nonzero and so is that of \(X^2\)
on the right, since \(R\) has neither order two nor order three.
Scale \(X,Y\) by a square and a cube to make these coefficients
equal to \(-B\). This gives
\[
 Y^2+(1-c)XY-BY=X^3-BX^2,\quad
 2R=(B,Bc),\qquad 3R=(c,B-c).
\]
Here \(c\ne0\) since \(2R\) is not of order two. Write
\(Z=2Y+(1-c)X-B\), \(F(X)=((1-c)X-B)^2+4(X^3-BX^2)\),
and \(\ell=B/c-1\). Tangency to order three at \(3R\) requires
\[
 (2FF''-(F')^2)(c)=16c^3(c^2-c\ell-\ell^3)=0 .
\]
Thus \(\ell\ne0\) and \(t=c/\ell\) gives
\(c=t^2(t-1)\), \(B=c(t^2-t+1)\). Conversely with these parameters
\[
 Z^2=(Z_0+m_0(X-c))^2+4(X-c)^3,\quad
 Z_0=-t^3(t-1)^3,\qquad m_0=-t^3+3t^2-1 .
\]
Take \(w=Z/Z_0\), \(v=-m_0(X-c)/(3Z_0)\), obtaining
\(D=-108 Z_0/m_0^3\) as in (1). These coordinates are forced for
the marked model. The function \(v\) with double pole at the origin
and zero at \(T\) is unique up to scaling, and the odd function
\(w\) with pole order three is normalized by \(w(T)=1\). The
slope \(-3\) fixes the remaining scale. The denominator in (1)
has no rational root, and
\[
 D+4=\frac{4(t^2-t+1)^3(t^3-6t^2+3t+1)}{(t^3-3t^2+1)^3}
\]
does not vanish for rational \(t\). Hence the converse models
are smooth and \(3R=T\). VF1 and NS1 give the stated gains.
\(\square\)

## Why the third joint gain fails

**Theorem JR4 (sharp bound for a fixed pair on a conic).**

For every split conic above and every pair of nonzero rational
scales, the two differences on \(C_2\) are independent modulo
\(3J_2(\mathbb Q)\). No further cubing at this pair gives a new
deck-fixed class over pullback.

*Proof.* A relation on \(C_2\) pushes down to the same relation on
\(C_1\). By NS1 and JR3 we may assume the plus sign, \(d=1\) and
(1). On the Tate model take
\[
 M_0=Y(Y-cX),\qquad h=M_0(X,Y)/M_0(X,B-(1-c)X-Y).
\]
The first factor cuts out \(2[R]+[-2R]\), the second
\([R]+[2R]+[-T]\), away from infinity. Thus
\(\operatorname{div}h=3[R]-3[-R]-[T]+[-T]\). Pull back to
\(C_1\), where its residues are \(-D_+\), and then to \(C_2\),
where the divisor is divisible by three.

At \(T\) the leading term of \(h\) is \(\beta/v\), with
\[
                \beta=-\frac{t^3-3t^2+1}{3t^3}.
\]
Indeed the numerator there equals \(-t^6(t-1)^5\) and the
derivative of the denominator along the curve with respect to \(X\)
is \(-t^6(t-1)^2\). Use \(dX/dv=-3Z_0/m_0\).
At the two positive endpoints on \(C_2\) the leading coefficients
are \(\beta/k\) and \(\beta k\). Their product must be a cube,
so \(\beta\) is a cube independently of \(k\). Hence
\[
                   t^3-3t^2+1+3s^3=0                         \tag{2}
\]
for rational \(s\). If \(s=1\) then \(t=2,-1\). Otherwise
\[
       X=-\frac{t+s}{s-1},\qquad
       Y=\frac{-t^2+s^2+t+s}{(s-1)^2}
\]
satisfy \(Y^2+Y=X^3\). The exact two-descent and torsion check below
give rank zero and only \((0,0),(0,-1)\) off infinity. Thus
\(t=-s\) and (2) gives \((s-1)^2(2s+1)=0\), so \(t=1/2\).
All three parameters give \(D=32\), or \(b=34\).

At 5 adjoin a cube root of \(k\) to remove this last scale. The
residue field remains \(\mathbb F_5\). For valuation divisible by
three the unit part has a cube root by Hensel's lemma, and otherwise
the extension is totally ramified by the value group. The resulting
curve \(y^2=z^{18}+34z^9+1\) maps by inversion to
\[
 H:\quad w^2=v^9(L_9(1/v-2)+34),\qquad
 v=\frac{z}{(1+z)^2},\quad w=\frac{y}{(1+z)^9},
\]
where \(L_0=2,\ L_1=X,\ L_j=XL_{j-1}-L_{j-2}\), so
\(L_j(z+1/z)=z^j+z^{-j}\). Put \(W\) at infinity and
\(T_2=[(0,1)-W]\). The pushforward of the plus combination is
\(4T_2\). A rational third therefore implies a third of \(T_2\)
after good reduction on \(H\).

Modulo 5 the polynomial is squarefree of degree nine and equals
\[
        2v^9+v^8+v^6+3v^5+2v^4+4v^3+2v+1 .
\]
The point counts in degrees one to four are \(9,27,135,675\).
Newton identities and the zeta functional equation give Jacobian
order \(1215=5\cdot3^5\). Put \(U=5[(1,1)-W]\). In Mumford
coordinates with the second polynomial giving \(w\), one has
\[
 \begin{aligned}
 9T_2&=27U=0,\\
 3T_2&=(v^3,2v^2+v+1),\\
 9U&=(v^4+2v^3+2v^2+3v,2v^3+3v^2+4v+4).
 \end{aligned}
\]
These nonzero order-three elements generate distinct lines.
Consequently \(T_2,U\) generate a direct product of orders nine
and 27, exhausting the three-primary subgroup. Its first generator
has no third. This contradiction proves independence. Pushforward
excludes relations at all greater depths. \(\square\)

## Zero loss and a full rank calculation

**Theorem JR5 (two gains, then stabilization for the seed).**

Let \(m=7^r\) for \(r\ge0\), \(b=-23326\) and
\[
        X_i:\quad y^2=x_i^{2m3^i}+b x_i^{m3^i}+1,\qquad
                   x_{i-1}=x_i^3 .
\]
The genus is \(m3^i-1\). On \(X_1,X_2\) the deck-fixed gains
are two and one respectively, with \(\lambda=0\) on the full
rational three-torsion. After these steps the only split labels
are zero and infinity, and all later split steps have zero
deck-fixed gain, even allowing arbitrary nonzero rational scales.
For \(r=0\) the full three-ranks over \(\mathbb Q\) and \(K\)
are as follows, also allowing these later scales.

| Level | Over \(\mathbb Q\) | Over \(K\) |
|---|---:|---:|
| 0 | 0 | 0 |
| 1 | 2 | 3 |
| 2 and later | 3 | 4 |

*Two gains.* With \(t=3\) in (1), \(D=-23328\) and
\(\beta=-1/81\). The curves map to the corresponding \(m=1\)
levels by raising the parameter to \(m\). The two functions \(h_s\)
on the conic and the function \(h\) on the first cubic cover pull
back with boundary residues multiplied by \(m\), prime to three.
The two first residue vectors remain independent and the plus line
survives on \(X_1\). VF1 and NS1 give exactly the asserted fixed
gains. A relation on \(X_2\) would push to one for \(m=1\),
contradicting JR4. The polynomials are squarefree by substitution
away from zero, giving the genus formula.

*Valuations.* Good reduction and the unit argument of JR2 apply
outside \(2,3,7,17\), since
\[
              2-b=2^5 3^6,\qquad 2+b=-4\cdot7^3\cdot17 .
\]
The exponent \(m3^i\) is odd. At 2 and 3 use the parameter \(-1\).
The value \(2-b\) has odd valuation at 2 and unit part \(32\)
nonsquare at 3. At 7 and 17 use \(1\), where \(2+b\) has odd
valuation. These nonsplit fibres give zero rows, persisting on
open balls. This proves zero loss even for any additional rational
directions. The same proof works at all depths when every scale
equals one.

*Rational labels.* For \(m=1\), the elliptic quotient in JR3 has
Weierstrass coordinates \(X=Dv,Y=Dw\) and equation
\[
              E_D:\ Y^2=X^3+9X^2-6DX+D^2 .
\]
Exact two-descent gives rank zero. Its nine rational points have
finite \(v\)-coordinates \(0,1/36,-1/27,-1/6\). The last three
give nonsquares \(1-4v\), whereas a rational lift with \(u\ne-1\)
has \(1-4v=((1-u)/(1+u))^2\). At \(u=-1\) the value \(2-b\)
is nonsquare. Thus only zero and infinity carry rational points
on \(C_1\). This carries over to every \(X_1\) and every later
split continuation by projection. In particular switching pairs
cannot evade JR4 here.

*All classes for \(m=1\).* On \(C_1\) take the two elliptic
quotients from \(u\) and \(-u\), namely \(E_D,E_A\) with
\(A=-D-4=23324\). The two quotient involutions \(\rho,\iota\rho\) differ
by the hyperelliptic involution. Adding the two pushforwards
followed by their respective pullbacks gives
\((1+\rho^*)+(1-\rho^*)=2\), since \(\iota^*=-1\). Thus these quotients give the
three-torsion decomposition, by injectivity and equal geometric
dimensions. The three-division polynomial on \(E_D\) is
\[
             3X(X^3+12X^2+279936X+2176782336)
\]
with cubic factor irreducible modulo 13, so \(E_D(K)[3]\) has
dimension one. On \(E_A\) there is the rational flex \((0,A)\)
and the independent three-torsion point
\(P=(-1372,24696q)\), \(q=\sqrt{-3}\), sent to its negative by
conjugation. Thus \(h_+,h_-\) and the pullback of a tangent ratio
for \(P\) give a basis over \(K\) of the three-torsion, viewed as
an \(\mathbb F_3\)-space. Indeed \(h_+,h_-\) already give two
independent rational classes. At \((0,A)\) the ratio of the
tangents for \(P,-P\) (slope \(-37q\) at \(P\)) has value
\[
             \frac{-1-q}{2}\left(\frac{1-3q}{1+3q}\right)^3 .
\]
This is a noncube in \(K\), since \(K\) has no primitive ninth
root. The ratio has divisor \(3[P]-3[-P]\) and norm one.

On \(C_2\) let \(N=\tau^*-1\) for the cubic deck generator over
\(C_1\), acting on \(J_2(K)[3]\). Its kernel has these three
pullbacks and the class of \(h\) as basis by VF1 and NS1 over
\(K\). Evaluate at the two ramified differences. The positive
leading coefficients of \(h_+\) are cubes since \(g_+=(-18)^3\).
For \(h_-\) they are \(g_-^{-1},g_-\) with \(g_-=-7^3\cdot17\),
and for \(h\) they are \(\beta,\beta\). These last two rows are
independent already at the first endpoint by the valuations at 17
and 3. Rational cube classes inject into those of \(K\) by norm.
The conjugate tangent ratio contributes a nonzero anti-invariant
row, independent of the rational rows. Thus the kernel of evaluation
on \(\ker N\) is just the line of \(h_+\). Evaluation kills
\(N J_2(K)[3]\) because the two differences are pointwise fixed.

To exclude that line use the local argument of
[NS3](NORMALIZED_CUBIC_SWITCH.md#testing-torsion-moved-by-the-deck-group)
for this single cubing. At the place of \(K\) over 2 take
\(u=\zeta_3\) and \(y=2a\) with \(a^2=1+D/4\). There is a root
in \(\mathbb Q_2\) congruent to \(1\bmod4\) since \(1+D/4\equiv1\bmod8\).
As \(v_2(D/4)=3\), \(h_+=(a-1)/(a+1)\) has valuation one.
The residue of \(u\) generates \(\mathbb F_4^\times\), so
\(z^3=u\) gives an unramified cubic extension with the three lifts
conjugate. Evaluate on one lift minus its hyperelliptic conjugate.
The pulled-back \(h_+\) gives valuation two, while every class in
the image of \(N\) gives valuation zero modulo three. Indeed one
can move the representing divisor off these points, and the two
evaluations in the deck quotient have equal valuation by local
conjugacy. Hence \(\ker N\cap\operatorname{im} N=0\). Since
\(N^3=0\), all classes over \(K\) are fixed. Taking conjugation
invariants gives exactly three rational classes.

*Every later scale.* Here is the version of the
[T1 filtration](HYPERELLIPTIC_THREE_POWER_COVERS.md#a-test-on-the-first-cubic-cover)
needed over \(K\). At depth \(j>2\) let \(\sigma\) generate the
geometric deck group over \(C_1\), of order \(3^{j-1}\), and
write \(T'=\sigma^*-1\). Such a cyclic cover exists because the
composite line map is a constant times a power, after transporting
the two labels in order. The \(\langle\sigma^3\rangle\)-fixed
classes in \(J_j(K)[3]\) are exactly the pullbacks from \(J_2(K)[3]\).
Indeed the invariant-divisor calculation in T1 works with this
constant and field, and the boundary map on \(C_2\) is injective
also over \(K\). A third over a quadratic extension for a rational
combination would give a third over \(\mathbb Q\) by trace and
coprimality. These pullbacks are all fixed by \(\sigma\) by the
calculation on \(C_2\).

If a \(K\)-rational class \(v\) has least annihilating exponent
\(s\ge2\) for the nilpotent \(T'\), then \(w=(T')^{s-2}v\)
has exponent two. This \(w\) is still defined over \(K\). A
Galois conjugate of \(\sigma\) over \(K\) is \(\sigma^a\) with
\(a\equiv1\bmod3\), so \(T'\) changes by a multiple of \((T')^3\)
in characteristic three. The change in its \((s-2)\)-nd power
kills \(v\), including the trivial exponent-zero case. Now
\(\sigma^3\) fixes \(w\) but \(\sigma\) does not, a contradiction.
This proves the last row of the table for every continuation.
\(\square\)

## Reproduction and remaining question

Run the [finite certificate](verify_joint_cubic_branch_relations.py)
from the root with SageMath 10.9.

~~~sh
sage -python research/arithmetic/verify_joint_cubic_branch_relations.py
~~~

It checks the flex and tangent identities, the auxiliary cubic,
the genus-four point counts and group calculations, and the
elliptic and local inputs for the seed. Both rank-zero checks use
the proof-enabled mwrank two-descent. The norm, good reduction,
boundary and all-depth arguments are written proofs. This is an
internal check.

Unbounded length remains open here. For a fixed pair, a productive
next test is a positive-genus starting cover without a map to a
split conic carrying the two endpoint differences to the conic
tower at every level. For moving pairs, JR1 allows testing a whole
connected set of surviving labels at once. JR4 only excludes the
fixed conic route, and the full rank ceiling in JR5 is specific to
\(m=1\) with the two indicated initial scales.
