# Exact differentials in the degree-gcd 16 normal form

**Theorem (restricted exclusion).**
In characteristic zero the polynomial normal form below with
\(\mu_0\ne0\) is impossible for every positive \(j\) divisible by three
and for \(1\le j\le7\). The infinite family has a written proof using
reduction at 3. The finite interval has a separate exact computation.
The cases left by these arguments are \(j\ge8\) with \(3\nmid j\).

[Guccione, Guccione and Valqui, arXiv:1401.1784v3](https://arxiv.org/pdf/1401.1784v3)
give \(B=16\) or \(B>20\) in Corollary 7.12. Here \(B\) is the
minimum degree gcd of a plane counterexample, or infinity if none
exists. Corollary 7.13 supplies a standard minimal pair if \(B=16\).
Theorem 8.12 takes such a pair to the form studied here, with degree
multipliers \(3j+1,2j+1\). Thus the restricted exclusion constrains the
index in that reduction. It leaves \(B=16\) open.

Exchange their two source variables. Write \(d=j+1\ge2\) and
\((\mu_3,\mu_2,\mu_1,\mu_0)=(2a,n,\ell,k)\). The letter \(a\) here
denotes **half the cubic coefficient**. The index-three family parameter
in the question about ruled charts is fixed at one. Use the convention
\(J=P_x Q_y-P_y Q_x\). The hypotheses needed here are
\[
\begin{split}
 P&=xy^3+p_2(x)y^2+p_1(x)y+p_0(x),\qquad Q=xy^2+2u(x)y+c(x),\\
 p_2(0)&=2u(0)=2a,\qquad
 J=-xy^4-2ay^3-ny^2-\ell y-k.                                      \tag{1}
\end{split}
\]
The degrees in \(x\) of \(p_2,p_1,p_0,u,c\) are bounded by
\(d,2d-1,3d-2,d,2d-1\), respectively, with equality for \(p_0,c\).
These follow from the two leading forms and face endpoints of Theorem
8.12. The minus sign comes from exchanging variables. The two
equalities at zero are essential to this formulation. The
[ruled polynomial conditions](#the-boundary-conditions-in-a-ruled-chart)
alone do not supply them, even with nonzero constant. No assumption on
Orevkov maps or number of sheets occurs in the proof.

## Splitting the fibre differential

Write \(w=xy+u=z/2,\ h=u^2-xc,\ g=h+xt,\ K=xh'-h\). On \(Q=t\)
we have \(w^2=g\) and \(2xw\,w'=w^2+K\), with \(t\) held fixed.
In the following calculation \(J\) denotes the prescribed right side
of (1). Consider the differential \(\omega=J\,dx/(2w)\).
A polynomial solution gives \(dP=\omega\) there. In the coordinates
\(x,w\), write
\[
 x^2P=w^3+D w^2+A w+E,\qquad
 D=p_2-3u,\quad A=xp_1-2up_2+3u^2 .
\]
Then \((D w^2+E)/x^2\) is invariant under \(w\mapsto-w\) and
\(w(w^2+A)/x^2\) is anti-invariant. Put
\[
 F=u^4-2au^3+nxu^2-\ell x^2u+kx^3.
\]
Multiplying \(dP-\omega\) by \(2x^3 w/dx\) cancels the quartic term.
The coefficients of \(w^3,w\) give the invariant equations
\[
 2xD'-2D=4u-2a,\qquad
 2xE'-4E=4u^3-6au^2+2nxu-\ell x^2-2DK .                            \tag{2}
\]
The coefficients of \(w^2,1\) give the anti-invariant equations
\[
 K=A-(2xA'+nx)/3-2u^2+2au,\qquad AK=-F.                            \tag{3}
\]
Here one can compare coefficients before imposing \(w^2=g\), since
\(t\) is indeterminate and the coefficients are independent of \(t\).

The first equation of (2) forces \(u'(0)=0\), \(D(0)=-a\).
Subtract a multiple of \(Q\) from \(P\) to set \(D'(0)=0\).
Polynomiality gives \(A(0)=-a^2\) and \([x]K=0\) gives \(A'(0)=n\).
Put \(r=[x^2]A,\ b_2=[x^2]u\). Then
\[
 [x^2]D=2b_2,\qquad [x^2]K=-2ab_2-r/3 .
\]
The coefficient of \(x^2\) on the right of the second equation of
(2) must vanish. The coefficient of \(x^3\) in \(AK+F\) must vanish
as well. They are \(-\ell-2ar/3\) and \(k-nr/3\), respectively. Thus
\[
 \boxed{\ell=-2ar/3,\quad k=nr/3,\quad \mu_3\mu_0+\mu_2\mu_1=0.}      \tag{4}
\]
This derivation includes \(a=0\). In particular \(k\ne0\) requires
both \(n\) and \(r\) nonzero. The invariant obstruction in (2) is a
residue, since \((E/x^2)'=(2xE'-4E)/(2x^3)\).

Eliminating \(K\) gives one identity
\[
 \begin{split}
 A(2xA'-3A+6u^2-6au+nx)
   &=3u^4-6au^3+3nxu^2+2ar x^2u+nr x^3,\\
 u&=a+O(x^2),\qquad A=-a^2+nx+rx^2+O(x^3).                         \tag{5}
 \end{split}
\]
In fact \(\deg u=d,\ \deg A=\deg h=2d\). If \(\deg u<d\), the
endpoint of \(c\) makes \(\deg K=2d\), so the first equation of (3)
forces \(\deg A=2d\), contradicting the second. With \(\deg u=d\)
the right side \(F\) has degree \(4d\), so both factors on the left
of \(AK=-F\) have full degree. In particular with
\(\alpha=[x^{2d}]A/([x^d]u)^2\) we get
\[
 (4d-3)\alpha^2+6\alpha-3=0 .                                      \tag{6}
\]

### The boundary conditions in a ruled chart

**Proposition (a nonzero constant does not force the GGV boundary data).**
In the index-three polynomial chart with weights \((1,j)\), even
allowing polynomial automorphisms of the source and target, the two
equalities at zero do not follow from the support, coprime faces and
prescribed determinant with nonzero constant. The counterexample has
\(j=2\), the \(6j+3=15\) member of the numerical family.

*Proof.* Take
\[
\begin{aligned}
 P&=xy^3+(4x^3+14)y^2+(16x^5/3+32x^2)y+64x^7/21+16x^4-192x,\\
 Q&=xy^2+(2x^3+6)y+8x^5/5 .
\end{aligned}
\]
The two pure endpoints give weights seven and five. Substitution of
\(y=x^2Y\) gives the leading polynomials
\(Y^3+4Y^2+16Y/3+64/21,\ Y^2+2Y+8/5\), with resultant
\(1024/18375\). Direct differentiation gives
\[
 J=-xy^4-22y^3-1152,\qquad
 s^9 J(1/s,Y/s^2)=-Y^4-22s^3Y^3-1152s^9 .
\]
This satisfies the [Newton segment condition](OREVKOV_TWENTY_ONE_RULINGS.md#the-branch-at-infinity)
since \(4\cdot3+9\cdot3>36\). The coefficients \(14,6\) would both
have to equal \(22\) in (1).

In fact \(J+1152=-y^3(xy+22)\) has a triple component. Composing
the pair with polynomial automorphisms changes the determinant by a
nonzero scalar and an automorphism of the source, preserving the
existence of such a fibre. In (1) with \(k\ne0\), (4) forces
\(n\ne0\). A repeated factor of any \(J-\lambda\) must divide
\(J_x=-y^4\), and the \(y^2\) coefficient is nonzero. Thus no
fibre has a triple component. This also covers the rescalings, changes
of section and target shears used in the polynomial chart. \(\square\)

The example is a polynomial pair only. It neither realizes the
geometric label nor decides the implication restricted to \(j\ge8\).
The reduction of a minimal pair in Theorem 8.12 already supplies the
two equalities separately.

### Comparison with the Abel equation

With \(q_1=2u\), (5) is the expansion of equation (3.8) of
[Valqui, Guccione and Guccione, arXiv:1310.8249v3](https://arxiv.org/pdf/1310.8249v3)
after (4). There is a discrepancy in the printed initial data.
With their definition of \(A\), (4) gives
\(\mu_3 A''(0)=-6\mu_1\). Their (3.9) and Theorem 2 include an
additional \(-2\mu_3 q_1''(0)\) on the right. One can check (4)
directly from their four bracket equations on page 6. With
\(p_2'(0)=0\), the quadratic coefficient of \(p_2\) is \(5b_2\),
\(p_1'(0)=3c'(0)-4ab_2\), and
\(\ell=4ac'(0)-2ap_1'(0)\). Hence
\(r=p_1'(0)-8ab_2=3c'(0)-12ab_2\).
We do not impose an extra vanishing of \(a b_2\) or use the converse
of their Theorem 2. This local calculation does not decide whether
other global constraints force \(a b_2=0\).
The Laurent example in their Section 3.1 has \(A(0)=1\) where
\(-a^2=-1\), so it fails the polynomial boundary condition.

## Exactness and variation of the parameter

**Proposition (no loss in testing rational exactness).**
Fix \(Q\) as in (1), with \(u(0)=a,\ \deg h=2d\), and the bounds
above. Rational exactness of \(\omega\) over the generic fibre is
equivalent to a polynomial primitive of the form (1) with the stated
degree bounds and endpoints.

*Proof.* The generic \(g\) is squarefree. A repeated nonzero root
would be a root of the fixed nonzero \(K\), and then \(g=0\) would
make \(t\) algebraic over the constant field. A root at zero is
simple. Work over an algebraically closed constant field of
characteristic zero. The two projections of a rational primitive
are rational primitives for the two projected differentials.

For the invariant part, after multiplication by \(2x^3/dx\) the
prescribed numerator is \((4u-2a)g+4u^3-6au^2+2nxu-\ell x^2\).
Its \(x^2\) coefficient must vanish identically in \(t\) by the
residue test. The coefficient of \(t\) first gives \(u'(0)=0\).
Solve for \(D\) in (2), and subtract the derivative of \(Dg/x^2\).
The remaining residue is zero, so the right side for \(E\) has
zero coefficient at \(x^2\). Thus a polynomial \(E\) exists. Choose the free
coefficients \(D_1,E_2\) zero. Equations (2) give \(E_0=a^3\) and
\(E_1=-na\), using subscripts for coefficients.

Subtract \(w^3/x^2\) from the anti-invariant primitive. The remainder
has the form \(wL(x,t)/x^2\), with \(L\) rational. It must satisfy
\[
 (2xL'-3L+3K+6u^2-6au+nx)g+K L+F=0.                                \tag{7}
\]
This tests reduction modulo exact forms directly. At a nonzero
finite pole of \(L\) away from \(g=0\), the derivative has an unmatched
pole. At a simple nonzero root \(\xi\) of \(g\), a negative order
\(s\) gives leading multiplier \((2s+1)\xi g'(\xi)\ne0\).
At zero with \(a\ne0\) the multiplier is \((2s-4)a^2\).
For \(a=0\), \(K=O(x^2)\), \(g\) has order one and the multiplier
at order \(s+1\) is \((2s-3)g'(0)\), while the inhomogeneous terms
vanish at zero. Thus \(L\) is polynomial in \(x\) over the field of
rational functions in \(t\). Degree \(m>2d\) would give an unmatched
term with multiplier \((2m+2d-4)[x^{2d}]h\).

A finite pole in \(t\) at \(t_0\) would give a nonzero leading Laurent
coefficient \(L_0(x)\) with
\[
 (2xL_0'-3L_0)g_0+K L_0=0,\qquad g_0=h+xt_0 .
\]
Equivalently \(g_0L_0^2/x^4\) is a nonzero constant. The only possible
case is \(d=2,\ g_0=Cx^4\) and constant \(L_0\). Then \(a=0\),
\(u=O(x^2)\), \(K=3Cx^4\). In the next Laurent coefficient of (7)
the coefficient of \(x\) is \(-3L_0\), impossible even for a simple
pole since \(F=O(x^3)\). Finally a positive degree in \(t\) would
give \(2xL_{\rm top}'-3L_{\rm top}=0\) with a nonzero polynomial
solution. Consequently \(L=A(x)\), and comparing \(t^1,t^0\) in
(7) gives exactly (3). Comparing \(x^0,x^1\) in its first equation
gives \(A(0)=-a^2,\ A'(0)=n\).

Now \(3u^2+2Du+A\) vanishes at zero and
\(u^3+Du^2+Au+E\) vanishes to order at least two. Substituting
\(w=xy+u\) therefore gives a polynomial \(P\), with \(p_2(0)=2a\).
The degree bounds follow from \(\deg D\le d,\ \deg E\le3d\).
To check both pure endpoints, write \(p(Y),q(Y)\) for the leading
polynomials in \(Y=y/x^j\). Their equation is
\((3j+1)pq'-(2j+1)p'q=-Y^4\).
Write their orders at zero as \(i,s\) respectively. If
\(i+s>0\), the left side has order \(i+s-1\). Indeed
\((3j+1)s-(2j+1)i\ne0\) by coprimality and the degree bounds.
Order four would require \(i=3,s=2\), contradicting \(\deg u=d\)
from (3) and \(\deg h=2d\) (if \(\deg u<d\), the same degree
contradiction as before applies). This proves the proposition.
\(\square\)

Conversely, from (5) with the stated degrees and (4), define \(K\)
by (3). Its linear coefficient vanishes, so \(xh'-h=K\) has a
polynomial solution with \(h(0)=a^2\) and arbitrary linear coefficient.
Then \(c=(u^2-h)/x\) is polynomial. The invariant equations and the
same divisibility check reconstruct \(P\). Thus (5) retains the
polynomial boundary data without assuming any geometric realization.

On the function field the lift of \(\partial_t\) fixing \(x\) sends
\(w\) to \(x/(2w)\). It commutes with the derivative at fixed \(t\),
as one sees on \(x,t,w\). In particular the Gauss–Manin derivatives
of this zero class vanish, with primitives obtained by differentiating
the displayed one. Merely differentiating exactness supplies no
further condition once (2) and (3) hold. This leaves open the use of
other constraints on the family.

## Free boundary values and the triple component

**Proposition (the relaxed chart).**
Keep the support, endpoints and prescribed determinant of (1). Leave
\(p_2(0)\) and \(2u(0)\) free. Write \(b=u(0)\). The two discrepancies
from \(2a\) are necessarily
\[
             p_2(0)-2a=b-a,\qquad 2u(0)-2a=2(b-a).
\]
Thus one can introduce two parameters, but only one is independent
even before using the constant term. Modulo adding a multiple of \(Q\)
and a constant to \(P\), the equations are (3) with
\[
 u=b+v x^2+w_3 x^3+\cdots,\qquad
 A=b(b-2a)+nx+rx^2+t_3x^3+\cdots ,
\]
and the invariant residue and the cubic coefficient give
\[
 \begin{split}
 \ell&=4a(b-a)v+\tfrac23(a-2b)r,\\
 k&=nr/3+2(a-b)\{b(2aw_3-t_3)-nv\}.
 \end{split}                                                     \tag{R}
\]
As before, \(K=xh'-h,\ h=u^2-xc\). One may instead solve just
\(AK+F=0\) with \(K\) given by the first equation of (3), the displayed
jets and (R), and degrees \(d,2d\) for \(u,A\). In this description
\(Q\) is determined up to translation.

*Proof.* The split (2)–(3) did not use the boundary values.
The first equation of (2) gives \(u_1=0,\ D_0=a-2b\), hence the
discrepancies. With \(D_1=0\), polynomiality and (3) give the stated
constant and linear terms of \(A\). Now
\(D_2=2v,\ K_2=2(a-2b)v-r/3,\ K_3=2(a-2b)w_3-t_3\).
Taking degree two in the equation for \(E\) and degree three in
\(AK+F=0\) gives (R), without dividing by any boundary parameter.

Conversely \(K_0=-b^2,\ K_1=0\) allow \(h\) and then \(c\) to be
recovered. Equations (2) are soluble coefficient by coefficient
because their only resonances are removed. They give
\(E_0=ab^2,\ E_1=-bn\). Thus \(3u^2+2Du+A\) vanishes at zero and
\(u^3+Du^2+Au+E\) vanishes to order at least two. These are precisely
the divisions needed for polynomiality. The degree and endpoint
arguments following (5) and (7) are unchanged. The rational exactness
proof above also applies with \(b\) replacing the initial value
of \(u\), keeping \(a\) in the determinant. At zero its pole tests
use \(g(0)=b^2\), and in the exceptional finite-parameter pole case
\(b=0\) still gives \(F=O(x^3)\). The constant equation for \(A\)
then gives \(b(b-2a)\). \(\square\)

**Corollary (multiplicity and the index-two example).**
For all \(j\) and \(k\ne0\), a component of multiplicity at least
three in any determinant fibre is equivalent to
\[
 n=0,\qquad 6a(b-a)v+(a-2b)r=0.
\]
It occurs only in \(J+k\), along \(y=0\), with multiplicity three
for \(a\ne0\) and four for \(a=0\). In particular
\(k=2b(a-b)(2aw_3-t_3)\ne0\). At \(j=2\) the triple case consists
of just the example above up to scaling, translations of the target
and adding a multiple of \(Q\) to \(P\).

*Proof.* Any repeated component divides \(J_x=-y^4\), so the test
is exactly \(n=\ell=0\). Apply (R). For the classification at \(d=3\),
work over the algebraic closure and scale \(u\) to be monic. The
scalings \(u(x)\mapsto u(sx)/v_0,\ A(x)\mapsto A(sx)/v_0^2\)
come from substituting \((sx,v_0 y/s)\) and dividing \(P,Q\)
by \(v_0^3/s^2,v_0^2/s\), respectively. In
\[
 2xAA'-3(A-u^2)(A-u^2+2au)=3kx^3                            \tag{T}
\]
use \(u=b+vx^2+x^3\) and \(A=b(b-2a)+rx^2+t_3x^3+A_4x^4+
A_5x^5+\alpha x^6\). Equation (6) gives \(\alpha=-1,1/3\).
Rows 11 through 8 solve successively for \(A_5,A_4,t_3,r\), with
nonzero constant pivots. If \(v\ne0\), the scaling
\(u(x)\mapsto u(sx)/s^3,\ A(x)\mapsto A(sx)/s^6\) sets \(v=1\).
In both branches rows 7, 6, 5, 4 then generate the unit ideal in
\(\mathbb Q[a,b]\), as checked by [exact elimination](verify_ggv_differential.py).
For \(v=0\), row 6 requires \(b(b-a)=0\) on the first branch and
\((3a-b)(3a-11b)=0\) on the second. The first branch and \(3a=b\)
give \(k=0\). Hence \(3a=11b\), and scaling sets \(b=3\).
The four pivots and reconstruction give uniqueness, and the preceding
pair verifies existence. \(\square\)

This classifies the multiplicity condition on solutions for every
degree. Existence of relaxed triple pairs in general degrees is a
separate problem. In particular the multiple component can never
occur with the GGV data and \(k\ne0\).

## A finite scalar test at all four offsets

**Proposition (residue criterion for fixed \(Q\)).**
Work over the algebraic closure in characteristic zero. Take \(Q\)
as in the relaxed chart with \(\deg c=2j+1,\ \deg h=2j+2\). Put
\(m=3j+1,\ l=2j+1,\ L=4j+1,\ s=1/x,\ Y=y/x^j\), and write
\[
 q(s,Y)=x^{-l}Q(x,x^jY),\quad q_0=q(0,Y),\qquad
 R=Y^4+2as^{j+1}Y^3+ns^{2j+1}Y^2+\ell s^{3j+1}Y+ks^{4j+1}.
\]
Thus \(J=-x^L R\) and \(q_0\) has distinct roots. For each
\(0\le i\le L\) set
\[
 \alpha_i=1+(m-i)/l,\qquad \omega_i=[s^i]R q^{-\alpha_i}\,dY.       \tag{S}
\]
A polynomial \(P\) of the stated support and leading coefficient
exists **if and only if** the following tests all vanish.

* At \(i=j,m\) take the two ordinary residues of \(\omega_i\)
  at the roots of \(q_0\).
* At every other index take one scalar. Write
  \(\omega_i=q_0^{-\alpha_i}F\,dY\), with
  \(F\in K[Y,1/q_0]\). Reduce \(F\) modulo the image of
  \(f\mapsto q_0 f'+(1-\alpha_i)q_0'f\) to a constant and take
  that constant.

For (1) impose \(b=a\) as well. This eliminates every coefficient
row of \(P\), leaving equations in \(Q\) and the four determinant
coefficients. The scalar at the last offset has coefficient one on
\(k\). No independence of the intervening \(Q\) rows is assumed.

*Proof.* This uses the Laurent residue from the
[Orevkov series argument](OREVKOV_SERIES_JACOBIAN_OBSTRUCTIONS.md#necessary-conditions-from-a-differential).
Apply \(d(PQ^{-\alpha_i}dQ)=JQ^{-\alpha_i}dx\wedge dy\)
formally at \(x=\infty\). The powers of \(x\) are integral and
\(L+j-l\alpha_i=i-1\). The \(x^{-1}\) coefficient is a
\(Y\)-derivative since an \(x\)-derivative contributes zero.
The primitive has the form \(q_0^{1-\alpha_i}f\) with the indicated
localization. For nonintegral \(\alpha_i\), a pole of order \(r>0\)
in \(f\) gives the same order in the image with multiplier
\((1-\alpha_i-r)q_0'(\beta)\ne0\) at either root \(\beta\).
Remove these poles successively. On a polynomial of degree \(h'\)
the leading multiplier is \(h'+2-2\alpha_i\) in degree \(h'+1\).
It never vanishes since \(l\) is odd. This proves existence and
uniqueness of the scalar. The integral indices are exactly \(j,m\)
with exponents two and one. Partial fractions give the two-residue
criterion there. In either integral case a polynomial numerator
after factoring out \(q_0^{-\alpha_i}\) requires only polynomial
\(f\), by the same pole multiplier.

For sufficiency, construct \(P=\sum_i x^{m-i}p_i(Y)\) in increasing
order of \(i\). Subtract from the requested determinant the Jacobian
of the rows already constructed. All their scalar tests vanish by
necessity and linearity. With the earlier residual rows zero, test
\(i\) sees only the present residual \(B_i(Y)\) times
\(q_0^{-\alpha_i}\), up to sign. It therefore supplies a polynomial
solution of
\[
 (m-i)p_i q_0'-l p_i' q_0=B_i .
\]
Indeed this operator is \(-l\) times the one above. The residual
has degree at most \(\lfloor(L-i)/j\rfloor\) by polynomial support.
Except for a leading resonance, \(p_i\) has degree at most
\(\lfloor(m-i)/j\rfloor\), so gives a polynomial row, or zero for
\(i>m\). At a resonance subtract the matching multiple of
\(q_0^{(m-i)/l}\) from the solution, a kernel element. These are
exactly the two integral cases. At zero the cubic coefficient is
one by \(2m-3l=-1\) and the prescribed \(-Y^4\). At \(i=1\)
a cubic term could still fit the support, but the
quartic residual vanishes there because \(q-q_0\) has \(Y\)-degree
at most one. This proves the claimed leading coefficient \(x\).
All possible weights have now been exhausted. The leading face
argument following (7) gives the endpoint of \(P\), and any common
face root would have to be zero, impossible since \(q_0(0)\ne0\).
\(\square\)

## A uniform obstruction at 3

**Lemma (indices divisible by three).**
If \(d\equiv1\pmod3,\ d\ge 2\), (5) has no solution of degrees
\(2d,d\) with \(nr\ne0\).

*Proof.* The equations and nonvanishings are defined over the
rationals. A solution over any characteristic-zero field would give
one over a number field by the weak Nullstellensatz, adjoining an
inverse of the product of the required nonzero coefficients. Work
over \(\overline{\mathbb Q}_3\) with \(|3|=1/3\), and take
\(\pi^4=3\). For a polynomial \(f\) put
\[
 |f|_\rho=\max_i |f_i|\rho^i,\qquad M=|A|_\rho,\qquad
 A_*=\sum_{i\not\equiv2\ (3)} A_i x^i .
\]
We follow the largest terms from large radius toward zero. Take the
largest radius \(\rho\) at which at least one of
\[
 |A_*|_\rho<M,\qquad |ar/\pi|\rho^2<M^{3/2}                        \tag{8}
\]
fails. Both are strict for large radius since \(2d\equiv2\pmod3\).
For small radius the constant or linear term dominates, since
\(n\ne0\). By continuity both weak inequalities hold at the chosen
radius, with equality in at least one. This radius is in the value
group. Indeed each norm is piecewise a single monomial with coefficient
in \(3^{\mathbb Q}\), and an endpoint is a crossing of such powers
(allowing half-integer exponents).

Choose \(s,v\) with \(|s|=\rho,\ |v|^2=M\). Replace
\[
 A(x),u(x),a,n,r\quad\text{by}\quad
 A(sx)/v^2,\ u(sx)/v,\ a/v,\ ns/v^2,\ rs^2/v^2 .
\]
Equation (5) is preserved. Use the same letters for the scaled
quantities and take the coefficient norm at one. Then
\[
 |A|=1,\quad |a|,|n|,|r|\le1,\quad |ar/\pi|\le1 .
\]
The coefficient norm is multiplicative by reduction after scaling
each factor to norm one. The operator \(x\,d/dx\) does not increase
this norm. Write bars for reduction. The degree \(m=\deg\bar A\) is
\(2\bmod 3\). In fact the largest exponent attaining the norm at
the chosen radius dominates immediately to its right, where (8)
is strict.

Set \(U=\pi u\). We have \(|U|\le1\), since if \(|U|>1\) the term
\(3u^4=U^4\) strictly dominates all other terms of (5). For example
\(6au^3=2\pi aU^3,\ 6Au^2=2\pi^2 A U^2\), and
\(2ar x^2u=2(ar/\pi)x^2 U\). Now put \(H=\bar A,\ V=\bar U\),
\(N=\bar n,\ R=\bar r,\ \gamma=\overline{ar/\pi}\).
Reduction of (5) gives
\[
 xH(H'-N)=-V^4+\gamma x^2 V-NR x^3 .                               \tag{9}
\]
The left has degree \(2m\) since \(m\ge2\) is prime to three.
Thus \(V=0\) is impossible, as the right side would have degree at
most three. The constant and linear terms of \(V\) vanish, since
\(u(0)=a\) is integral and \(u'(0)=0\). Therefore \(V^4\) has strictly
higher degree than the other terms on the right. Comparison gives \(m=2e,\ e=\deg V\equiv1\bmod3\),
so \(e\ge4\).

For any polynomial \(T\) in the residue field, let \(T_i\) denote its
part with exponents congruent to \(i\) modulo three.
Project (9) to the exponents divisible by three. The term
\(xHH'=(x/2)(H^2)'\) contributes zero, and \(V^4=V^3 V\)
contributes \(V^3 V_0\). Thus
\[
 V^3 V_0=N(xH)_0+\gamma x^2 V_1-NR x^3 .                            \tag{10}
\]
The right has degree at most \(2e+1<3e\). Hence \(V_0=0\).
The term of degree \(2e+1\) of \(xH\) survives projection and has
degree greater than \(e+2\), so \(N=0\). The leading term of \(V\)
belongs to \(V_1\), giving \(\gamma=0\) as well.

We are left with \(xHH'=-V^4\). A nonzero root of \(H\) of
multiplicity \(b\) prime to three would have odd multiplicity
\(2b-1\) on the left. Therefore all nonzero roots have multiplicity
divisible by three, and \(H=x^q L^3\) over an algebraic closure of
the residue field, with \(q\equiv m\equiv2\bmod3\).
Every surviving exponent of \(H\) is consequently \(2\bmod3\).
This gives \(|A_*|_\rho<M\) in the original coordinates.
Also \(\gamma=0\) gives the second strict inequality in (8).
This contradicts the choice of radius. \(\square\)

Tracking a residue class in (8) matters. The last equation of the
proof permits repeated factors in characteristic three. A tie between
two terms in the same class would give no contradiction.

## Finite calculation

**Lemma (indices one through seven).**
For \(2\le d\le8\), (5) has no characteristic-zero solution of the
indicated degrees with \(nr\ne0\).

*Proof by exact calculation.* Scale \(u\) by a constant and \(A\)
by its square as above to make \(u\) monic. Then \([x^{2d}]A=\alpha\)
as in (6). Keep the variables
\[
 a,\ n,\ r,\ (A_i)_{3\le i<2d},\ (u_i)_{2\le i<d}
\]
of weights \(d,2d-1,2d-2,2d-i,d-i\), respectively.
The coefficient of \(x^i\) of the difference in (5) is homogeneous
of weight \(4d-i\). The coefficients at orders zero through three and
at \(4d\) vanish identically. The [checker](verify_ggv_differential.py)
uses all other coefficients in a single ideal, with \(4d-4\)
equations in \(3d-2\) variables.

For \(d=3\) both roots are rational. Over \(\mathbb Q\) the
normal form of \(nr\) modulo the standard basis is zero in both
cases. The dimensions are one for \(\alpha=-1\) and zero for
\(\alpha=1/3\). In particular the calculation retains the
positive-dimensional family with zero constant term.

Otherwise \(12d\) is nonsquare and (6) is irreducible over
\(\mathbb Q\). The table gives a good prime \(p\), a root of (6)
modulo \(p\) and the vector space dimension of the quotient by the
reduced ideal over \(\mathbb F_p\).

| \(j\) | \(p\) | reduced \(\alpha\) | dimension as a vector space |
|---:|---:|---:|---:|
| 1 | 31991 | 14430 | 2 |
| 3 | 32003 | 9769 | 66 |
| 4 | 31991 | 11150 | 338 |
| 5 | 31991 | 11872 | 1709 |
| 6 | 32003 | 14569 | 8621 |
| 7 | 31991 | 20396 | 43133 |

Here is the transfer argument. Each listed root is simple and the
leading coefficient is a unit. It lifts by Hensel's lemma, defining
an embedding of the quadratic coefficient field into
\(\overline{\mathbb Q}_p\) with this reduction. One choice suffices
since (6) is irreducible. As in the previous lemma, any proposed
solution can be taken over a number field and this embedding extends
to that field. If some variable is nonzero, rescale each variable
of weight \(w\) by \(\lambda^w\), choosing
\(|\lambda|=(\max |z|^{1/w})^{-1}\) over the variables \(z\).
This preserves all equations, makes all coordinates integral and
leaves at least one unit. Reduction gives a nonzero geometric point.
But a finite-dimensional quotient has only finitely many geometric
points, whereas a single nonzero point gives infinitely many under
the positive-weight scaling over \(\overline{\mathbb F}_p\).
This contradiction proves the assertion. \(\square\)

Equations (1)–(5) and the two lemmas prove the restricted exclusion.
The cases \(j=3,4\) both have the same finite-dimensional quotient
obstruction for the stricter initial data, and \(j=3\) also falls
under the uniform argument. This does not reprove the stronger
ruled-chart calculations with the two coefficient equalities dropped.

Run from the repository root with Python 3.12.3, SymPy 1.14.0 and
Singular 4.3.2 on the path.

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_ggv_differential.py
~~~

The checker verifies the ruled example and its resultant, expands the
split differential, tests the low coefficients in both charts, classifies the triple case
at index two and checks the scalar tests on the example and a changed
constant. It tests a known zero-constant solution and a failed jet,
then generates each
ideal and checks the outcomes above. It uses a 900 second timeout per
case. The computations are local internal checks. No independent replay,
formal verification or external review is claimed.

**Open question (remaining indices).**
Can (5) have polynomial solutions with \(nr\ne0\) at \(d=j+1\)
for \(j\ge8,\ 3\nmid j\)? If \(d\equiv0\bmod3\), the derivative
of the leading term can vanish on reduction. If \(d\equiv2\bmod3\),
the degree \(2e+1\) term used in (10) would no longer survive the
projection for \(e\equiv2\bmod3\). The [dyadic argument](GGV_DYADIC.md) forces
denominators after normalizing both parameters to one. It classifies
the first reductions, forces a degree drop for \(d\equiv2\bmod4\)
and fixes one binary digit of all dominant degrees on the outer
interval. The recentered test there bounds the parameters at an odd
cluster. For zero cubic coefficient the
[transport argument](GGV_DYADIC.md#transport-of-the-odd-coefficients)
first forces \(d\equiv80\bmod96\) if full degree occurs before
balance. The [next even equation](GGV_FREE_BOUNDARY.md#reaching-full-degree-with-two-small-boundary-values)
then excludes full degree up to and including balance. The
[descending recurrence](GGV_FREE_BOUNDARY.md#descending-from-the-leading-coefficient)
also requires an index strictly between \((d+1)/3\) and \(d\) in
\(u\) for \(d\ge10\), with arbitrary cubic coefficient.
The direct transition from four at first contact to twelve is
excluded for \(a=0\). Other paths remain open. There is no
conclusion here that \(B>20\).
