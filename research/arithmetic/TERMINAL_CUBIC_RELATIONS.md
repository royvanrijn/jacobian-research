# Terminal cubic relations on varying seeds

One can bound the degrees in a search for a signed relation at the
last level, including the degree of the auxiliary square factor.
For reciprocal quartics there is a further restriction. When inversion
lifts over \(\mathbb Q_3\) to the ninth-power cover, the inversion-invariant
combination of the two differences **cannot** have a rational third
there. The obstruction is local at three. A quartic below attains the
preceding level.

Depth counts completed substitutions. A relation at depth two
(\(M=9\)) enables a third gain. A relation at depth three
(\(M=27\)) would already enable a fourth. Neither target is reached
here. The initial cover in this problem may depend on the target
depth, unlike the fixed-cover question in
[JR2](JOINT_CUBIC_BRANCH_RELATIONS.md#uniform-control-when-the-pair-can-move).

## A bounded polynomial test

Let \(F\in\mathbb Q[x]\) be squarefree of degree \(2d\), \(d\ge2\),
with nonzero squares as constant and leading coefficients. Use
\(M=3^n\), \(n\ge1\), and set
\[
 G=F(z^M),\qquad C_n:\ y^2=G,\qquad g=dM-1.
\]
Use smooth projective models. Substitution preserves simple roots
since none lies over zero or infinity. Label the points at zero
\(U,V\) and those at infinity \(P,Q\), choosing square roots to
mark \(U,P\). Write \(\Delta_0=U-V,\ \Delta_\infty=P-Q\).
For this test all polynomials and divisor classes are defined over
\(\mathbb Q\).

**Proposition TC1 (terminal certificate).**

For \(\epsilon=\pm1\), the class of
\(\Delta_0+\epsilon\Delta_\infty\) belongs to \(3J_n(\mathbb Q)\)
if and only if there are polynomials satisfying
\[
 A^2-GB^2=c z C^3,\qquad c\in\mathbb Q^\times,\qquad
 \deg(A,B,C)=(3g+3,2g+2,2g+1),                              \tag{1}
\]
where the degree tuple lists individual degrees. Require
\(\gcd(A,B)=1\), \(C\) squarefree, \(\gcd(C,zG)=1\),
and \(A+By\) zero at \(U\). At infinity the leading terms of
\(A+By\) must add at \(P\) for \(\epsilon=1\) and at \(Q\)
for \(\epsilon=-1\).

*Proof.* Write \(f=A+By\) and \(\bar f=A-By\). At a finite
unbranched fibre the two conjugate factors cannot vanish at the
same point by coprimality. There are no branch zeros. Thus
\(f/\bar f\) has residues \(1,-1\) at \(U,V\) and zero at all
remaining finite points, where residues mean orders modulo three.
The pole orders of \(f\) at the two infinities sum to \(6g+4\)
by (1). The larger is \(3g+3\), so the smaller is \(3g+1\).
The difference of orders is \(-2\equiv1\) at the adding point.
This proves sufficiency by taking the divisor of the ratio.

Conversely, let \(P',Q'\) be \(P,Q\) in the indicated order, with
\(P'\) the adding point. Put \(a=3g+3,\ b=3g+1\). The divisor
\(D=aP'+bQ'-U\) of degree \(3(2g+1)\) has a rational third in
the Picard group. Indeed \(D-\iota D\) is the negative of the
prescribed combination modulo three, and \(D+\iota D\) is linearly
equivalent to \((a+b-1)(P+Q)\) by the double-cover pencil.
Here \(\iota\) is the hyperelliptic involution. Since 2 is invertible
modulo three, the assertion follows.

The third has a rational divisor representative since the curve
has a rational point. Choose an effective representative \(E\)
avoiding the four points, all branch points, repeated points and
conjugate pairs. By [Riemann–Roch and duality, Lemma 53.5.2](https://stacks.math.columbia.edu/tag/0B5B),
a line bundle of degree \(m\) on a smooth projective geometrically
connected curve has \(h^0\ge m+1-g\), with
equality for \(m>2g-2\) since the dual term then has negative degree.
Thus the degree \(2g+1\) system separates every length-two subscheme,
also over the algebraic closure. Containing a double point or
an entire fibre imposes two linear conditions with a one-dimensional
parameter, and each fixed point imposes one. The resulting proper
closed subsets cannot cover the rational members of projective space.
Now take \(f\) with divisor \(3E-D\), defined over \(\mathbb Q\)
by descent of principal divisors. Regularity on the smooth affine
curve gives \(f=A+By\) with polynomial coefficients. Taking the sum
and difference with its conjugate gives the two asserted degrees,
and taking the norm gives (1) with \(C\) the monic polynomial of
the abscissas of \(E\). Avoidance of whole fibres gives coprimality.
\(\square\)

There is a smaller complete test if one allows common factors. Take
\(a+b=3g+1\), with \(a>b\) as close as possible, and order \(P',Q'\)
so \((b-a)(P'-Q')\equiv\epsilon\Delta_\infty\bmod3\).
The same argument gives a third of degree \(g\), hence an effective
representative by Riemann–Roch. Thus one may search
\[
 \deg A\le a,\qquad \deg B\le a-g-1,\qquad \deg C\le g,
 \qquad A^2-GB^2=c z C^3.                                   \tag{2}
\]
Check the orders of the ratio at \(U,P\) directly in parameters
\(z,1/z\). At every other finite abscissa except zero and branch
values, require the multiplicity in \(\gcd(A,B)\) to be divisible
by three. Indeed it is the smaller of the two orders of \(f\),
whose sum is divisible by three. This test is necessary and
sufficient there. At branch points the ratio automatically has
order zero. These tests also work for smaller witnesses with
\(z^2\) in place of \(z\), with the endpoint residues checked as
before. For quartics at \(M=27\), (2) gives caps \(81,27,53\).
The bounds concern degrees, with no bound on rational heights.

By [JR1](JOINT_CUBIC_BRANCH_RELATIONS.md#what-persistence-would-give),
solutions at unbounded depths would give \(M(C_n)\ge n\) in the
notation of [R2](QUADRATIC_THREE_RANK_GROWTH.md#specialization-without-a-rational-branch-point),
hence both mirror ranks at least \(n-1\) for suitable specializations.
A positive real interval exists at zero. This uses one curve at a
time. [Levin–Yan–Wiljanen, Theorem 9 and its proof](sources/levin-yan-wiljanen-large-three-rank.pdf#page=12)
give particular rational three-ranks through five, including a
degree-ten to degree-thirty substitution. Those divisors alone
do not assert the successive divisibility required here.

## Reciprocal quartics and the cubic norm

**Theorem TC2 (invariant sign obstruction).**

Work in this theorem over \(\mathbb Q_3\). Take
\(D,b_0\in\mathbb Q_3^\times,\ a_0\in\mathbb Q_3\) such that
\[
 F(x)=(x^2-a_0x+D^9)^2-4b_0 x^2                              \tag{3}
\]
is squarefree. Mark the positive points by \(y=D^9\) at zero and
\(y/z^{18}=1\) at infinity on \(C_2\). Then
\[
             [\Delta_0+\Delta_\infty]\notin3J_2(\mathbb Q_3).
\]
The same sign fails at every higher depth by pushforward. This
excludes a rational third for rational seeds of form (3) even when
\(D^9\) has only a local ninth root. In particular it applies to
all monic palindromic quartics with constant 1 by taking \(D=1\).
The theorem only addresses the sign
fixed by \(z\mapsto D/z,\ y/z^9\mapsto y/z^9\).

*Two quotient curves.* Write \(L_j(t+c/t,c)=t^j+(c/t)^j\),
so \(L_0=2,\ L_1=x,\ L_{j+1}=xL_j-cL_{j-1}\).
Put \(d_0=D^3\). Use
\[
 H_9:\ w^2=(L_9(x_9,D)-a_0)^2-4b_0,\qquad
 H_3:\ w^2=(x^3-3d_0x-a_0)^2-4b_0 .
\]
The maps are \(x_9=z+D/z,\ w=y/z^9\), then
\(x=x_9^3-3D x_9\) with \(w\) unchanged. The polynomial on
\(H_9\) has simple roots since every multiple root would pull
back to a multiple root of \(F(z^9)\). The same holds for \(H_3\)
by the second substitution. The genera are eight and two.
Let \(\delta_j\) be the positive infinity minus the negative one
on \(H_j\), using the monic square root at the positive infinity,
and also write \(\delta_j\) for its class.

The first map pulls \(\delta_9\) back to the marked combination
and sends that combination to \(2\delta_9\). The joint relation is
therefore equivalent to \(\delta_9=3R_9\) over \(\mathbb Q_3\).
In fact \(\delta_j\) has exact order \(j\). The function
\((L_j-a_0+w)/2\) with the appropriate parameter has norm \(b_0\)
and divisor \(-j\delta_j\). A function with just one pole of
smaller order would be polynomial in the line coordinate, by
taking the difference with its conjugate and dividing by \(w\).
Such a polynomial cannot have just one pole. Compare the complex
Pell–Abel criterion in [Bogatyrëv–Gendron, §2, Remark 1(3)](sources/bogatyrev-gendron-pell-abel-2025.pdf).
Here the extra requirement is a rational third of this specified
order-nine class.

Suppose \(R_9\) exists and push it down to \(R_3\), so
\(3R_3=\delta_3\). On \(H_3\) put \(P,Q\) at positive and negative
infinity and write
\[
 p=x^3-3d_0x-a_0,\qquad T=(p+w)/2,\qquad T\bar T=b_0.
\]
Represent \(R_3\) by \(E-P-Q\) with \(E\) effective of degree two,
using Riemann–Roch. It cannot be a whole fibre as \(R_3\ne0\).
Take a rational function \(f\) with
\[
                     \operatorname{div}f=3E-4P-2Q.              \tag{4}
\]
Its affine expression is linear in \(T\), with coefficient of
degree at most one by the pole bounds on \(f-\bar f\). The pure
polynomial part has degree at most two by the bound at \(Q\),
where \(T\) has order three. The coefficient of \(T\) cannot
vanish identically since the two orders in (4) differ modulo three.
If \(P\) belonged to \(E\), both pole orders would be at most two,
forcing this coefficient to vanish. Thus it has degree one.
If \(Q\) belonged to \(E\), the polynomial part would vanish and
the order at \(Q\) would be two, impossible in (4). After a constant
rescaling we have
\[
 X=x-\ell,\qquad f=XT+kQ_2(X),\qquad
 f\bar f=kR(X)^3,                                             \tag{5}
\]
where \(Q_2,R\) are monic quadratics, \(k\ne0\), and \(R\)
records the abscissas of \(E\). In particular \(Q_2(0)\ne0\),
as a factor \(X\) of \(f\) would force a full fibre in \(E\),
including multiplicity two at a branch point.

*Two cubes and a norm.* Evaluation of \(T\) on \(\delta_3\) gives
\(1/b_0\) modulo cubes by its leading coefficients. Likewise
the pullback of \(f\) to \(H_9\) has divisor divisible by three
since both infinities ramify totally. Its evaluation on \(\delta_9\)
is \(1/k\) because \(x=x_9^3-3Dx_9\) is monic.
Both evaluations are cubes by the [VF1 evaluation argument](VARYING_CUBIC_BRANCH_FIBRES.md#detecting-new-classes-and-testing-the-next-branch)
since the respective differences are triples. Write \(k=h^3\)
and \(b_0=(hm)^3\) over \(\mathbb Q_3\). The evaluation proof uses
Weil reciprocity and a rational point, both available over this field.

There is another necessary condition. Represent \(R_9\) by a
rational degree-zero divisor \(Z\), and take \(g_9\) with divisor
\(3Z-\delta_9\). Its norm down to \(H_3\) and \(f\) differ by a
constant times a cube, since the pushforward of \(Z\) represents
\(R_3\). Taking the quotient by hyperelliptic conjugation cancels
the constant. A cube from downstairs is itself a norm. Consequently
\[
                   f/\bar f\ \text{is a norm from }H_9/H_3.   \tag{6}
\]
This holds after any constant extension and at every unramified
specialization outside a finite set, by evaluating the norm
product. We will contradict it on a local open set.

*Solving the coefficient equations.* In (5) write
\(Q_2=X^2+sX+t\). Then
\[
                R^3=h^3Q_2^2+pXQ_2+m^3 X^2 .                 \tag{7}
\]
In the quadratic algebra modulo \(Q_2\), \(X,R\) are units and
\(\alpha=mX/R\) satisfies \(\alpha^3=X,\ R=m\alpha^2\).
It generates this algebra even for repeated roots. Write
\(\alpha^2=u\alpha-v\). Cubing gives
\(X=(u^2-v)\alpha-uv\), so \(u^2-v\ne0\). Trace and norm give
\(s=-u^3+3uv,\ t=v^3\). At zero (7) gives \(R(0)=hv^2\).
Comparing the constant and linear coefficients of \(R-Q_2\)
with \(m(uX+v^2)/(u^2-v)\) now yields
\[
 m=(h-v)(u^2-v),\quad R=X^2+(s+(h-v)u)X+hv^2.
\]
Dividing in (7) and matching \(p=(X+\ell)^3-3d_0(X+\ell)-a_0\)
gives
\[
\begin{aligned}
 \ell&=u(h+v-2u^2/3),\\
 9d_0&=3h^3-3hu^4+9hu^2v-9hv^2+u^6-3u^4v+3v^3,\\
 \ell^3-3d_0\ell-a_0&=2h^3u^3-3h^3uv-3h^2u^3v+6h^2uv^2 .
                                                               \tag{8}
\end{aligned}
\]

## The obstruction at three

Work over \(L=\mathbb Q_3(i,\pi)\) where \(i^2=-1,\ \pi^2=-3\).
It has uniformizer \(\pi\) and residue field \(\mathbb F_9\).
It contains a square root \(\lambda\) of \(D\) since all rational
3-adic units have square residue over \(\mathbb F_9\) and lift
by Hensel's lemma. Normalize \(D=1\) by dividing
\[
  x_9,u\ \text{by }\lambda,\quad
  h,v\ \text{by }\lambda^2,\quad
  x,X,\ell,s\ \text{by }\lambda^3,\quad
  m\ \text{by }\lambda^4,\quad
  a_0,T,w\ \text{by }\lambda^9,\quad b_0\ \text{by }\lambda^{18}.
\]
Thus \(f\) scales by \(\lambda^{12}\) and its ratio is unchanged.
Keep the same letters. In particular \(h,v,u^2\in\mathbb Q_3\),
and \(d_0=1\).

Write \(\nu(3)=1\). We first prove
\[
 h,v\in\mathbb Z_3^\times,\qquad v\equiv1,\quad h\equiv-1,\quad
 u^2\equiv0\pmod3.                                             \tag{9}
\]
Put \(r=\min(\nu(h),\nu(v),\nu(u^2))\). The right side in the
middle of (8) is a homogeneous cubic in these three entries.
Thus \(r\le0\). Divide each entry by \(3^r\) and temporarily
denote the new entries by \(H,V,U\), respectively. The cubic on
them is divisible by nine. Modulo three only \(U^3\) remains,
so \(3\mid U\). Dividing the cubic by three and reducing again
gives \(H+V\equiv0\), hence both are units. Write \(H=-V+3j\)
and \(U=3e\). The cubic divided by nine is
\[
 V^3+9j^3-9j^2V+3e^3-9e^2j+e(9jV-3V^2).
\]
It is a unit. Its value \(3^{-3r}\) forces \(r=0\) and
\(v\equiv1\bmod3\), as claimed.

Specialize \(x=t+1/t\) over \(L\). The three points of the
cubic fibre have \(x_9=r_0+1/r_0\) for \(r_0^3=t\). When this
cubic radical has degree three, so does \(x_9\), since \(r_0\)
has degree at most two over it. Thus (6) requires a norm from
\(L(\sqrt[3]{t})/L\). Below the choices vary over open sets, so
we omit all exceptional specializations.

*Case \(\nu(u)\ge1\), including \(u=0\).* Now
\(\nu(\ell)\ge2,\ \nu(s)\ge2,\ \nu(a_0)\ge3\) by (8) and (9).
For the last estimate combine the terms linear in \(u\) using
\(h-2v\equiv0\bmod3\). Also
\[
 hm=h(h-v)(u^2-v)\equiv-2v^3\equiv-2\pmod9,\qquad
 b_0\equiv-8\pmod{27}.
\]
Take \(t=1+\pi^3 c\) for integral \(c\) with residue 1. Substituting
\(r_0=1+\pi Y\) gives \(Y^3-\pi Y^2-Y=c\). Its reduction is
separable and irreducible since \(Y^3-Y\) has trace zero to
\(\mathbb F_3\) and 1 does not. This is an unramified cubic.
Here \(x\equiv2\bmod27,\ p\equiv2\bmod27\), so
\(w^2\equiv36\bmod27\), admitting both roots with \(\nu(w)=1\).
We have \(X\equiv2\bmod9,\ Q_2\equiv5\bmod9\) and
\(h^3\equiv-1\bmod9\). Thus
\[
 f+\bar f=Xp+2h^3Q_2\equiv-6\bmod9,\qquad f-\bar f=Xw.
\]
Both have valuation one, so \(\min(\nu(f),\nu(\bar f))=1\).
Their product is a cube by (5). In the integer valuation
\(2\nu\) the minimum is two and the sum is divisible by three.
Their difference is therefore nonzero modulo three, contradicting
the valuation of a norm from an unramified cubic.

*Case \(\nu(u)=1/2\).* These cases exhaust (9). Now
\(\nu(\ell)=1/2\) by (8), \(\nu(s),\nu(a_0)\ge3/2\), and
\(b_0\equiv1\bmod3\). Take
\(t=i(1+\pi^2 c)\) for a unit \(c\) to be chosen. Then
\(x\equiv0\bmod\pi^2\). Choose the root \(T\equiv-i\bmod\pi^2\)
of \(T^2-pT+b_0=0\) by Hensel's lemma. From \(X\equiv-\ell\),
\(Q_2\equiv1\) and \(h^3\equiv-1\bmod\pi^2\) we get
\[
     f\equiv-1+i\ell,\quad \bar f\equiv-1-i\ell,\quad
     f/\bar f\equiv1-2i\ell\pmod{\pi^2}.                       \tag{10}
\]

Here \(i\) is a cube and the extension is generated by
\(\beta=\pi/(\sqrt[3]{1+\pi^2 c}-1)\) with Eisenstein equation
\[
              c\beta^3+\pi\beta^2+\pi^2\beta-\pi=0 .
\]
A norm congruent to 1 modulo \(\pi\) must be the norm of a unit
of residue 1, by total ramification and bijectivity of residue
cubing. Such a unit is \(A(1+B\beta+C\beta^2)\) with
\(A\equiv1\bmod\pi\) and \(B,C\) integral in \(L\). Indeed
\(1,\beta,\beta^2\) form an integral basis by their distinct
valuations modulo the base value group. Taking the determinant
of multiplication in that basis gives
\[
        N\equiv 1+(\pi/c)(B^3-B)\pmod{\pi^2},
\]
since the linear coefficient before reduction is
\((B^3-B-3BC)/c\), \(3=-\pi^2\) and \(A^3\equiv1\bmod\pi^2\).
Hence the residue of
\(c(N-1)/\pi\) has trace zero. Choose \(c\) with
\(c(-2i\ell/\pi)\equiv1\bmod\pi\). Equation (10) has trace
two in this test, a contradiction. This proves TC2. \(\square\)

## A quartic attaining the preceding level

**Proposition TC3 (two joint gains).**

Over \(\mathbb Q\), in (3) take
\(D=1,\ a_0=-648,\ b_0=25^3\). Then
\[
  F=(x^2+398x+1)(x^2+898x+1).
\]
The first two unscaled cubic steps give joint gains with zero loss
on their span. Neither joint sign survives at depth two.

*Proof.* The quadratics are separable and disjoint, giving a
genus-one seed. With \(B=z^2+9z+1\) set
\[
 \begin{aligned}
 A&=B(z^6+648z^3+1)-2z^2(B^2+9zB+64z^2),\\
 C&=B^2-6zB-16z^2=(z^2+z+1)(z^2+11z+1).
 \end{aligned}
\]
Direct expansion, or (7) with \(u=3,v=4,h=-1\), gives
\[
                   A^2-F(z^3)B^2=-4z^2 C^3 .
\]
Here \(A,B\) are coprime by reduction modulo \(B\), and \(C\)
is prime to \(zF(z^3)\). The ratio has order \(-2\) at both
positive points by the constant and leading terms. This is the
plus relation at depth one. It gives the first two joint gains
by [JR1](JOINT_CUBIC_BRANCH_RELATIONS.md#what-persistence-would-give),
with simultaneous zero valuation loss on their span at depth two
with scale one at both steps. Indeed the ratio
has leading coefficient \(-1\) at the positive zero by the norm
identity, and the first gain already has cube coefficient by
norm descent. TC2 excludes the plus relation at depth two.
The opposite sign would push to a second independent relation
at depth one, impossible by [NS1](NORMALIZED_CUBIC_SWITCH.md#a-split-fibre-cannot-supply-an-individual-gain-twice).
This conclusion concerns the marked pair after the specified
substitutions. It gives no upper bound for the full three-rank.
\(\square\)

## Checking the formulas and remaining search

Run the [coefficient check](verify_terminal_cubic_relations.py)
from the root with SageMath 10.9.

~~~sh
sage -python research/arithmetic/verify_terminal_cubic_relations.py
~~~

It checks (7)–(8), the normalized cubic, both local polynomials,
the norm determinant and TC3 by exact arithmetic. The divisor,
local-field and specialization arguments are written proofs.
Independent review remains open.

The nearest remaining target is (2) at \(M=9,d=2\), with caps
\(27,9,17\). For (3) use the opposite sign, for which the quotient
by inversion composed with hyperelliptic conjugation has model
\(w^2=(x_9^2-4D)((L_9(x_9,D)-a_0)^2-4b_0)\), obtained by
multiplying the old \(w\) by \(z-D/z\). Its predecessor has
genus three, outside the genus-two calculation in (4)–(8).
Quartics without the indicated local lifted inversion and
higher-degree seeds also remain available. Unbounded terminal
depth and the class-group consequence remain open.
