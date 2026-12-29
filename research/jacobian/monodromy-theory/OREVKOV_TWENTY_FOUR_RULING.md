# A ruling for the marked profile at twenty-four sheets

**Theorem (the profile at twenty-four sheets).** No complex plane Orevkov map
has the label below as its actual boundary data.
\[
\begin{aligned}
 &(n,m,d_H,n_1,m_1,n_2,m_2)=(2,1,1,2,12,1,8),\\
 &(d_R,d_D,d_2,d_Q,p_2)=(4,11,7,100,208),\\
 &(i_D,k_R,k_D,i_Q,k_Q,i_2,k_2,i_\Lambda)=(1,3,1,4,8,1,1,2),\\
 &(t_1,t_D,t_2,t_Q,L)=(2,11,7,25,1).
\end{aligned}
\]

This is the label of the [open question at twenty-four sheets](OREVKOV_SMALL_BOUNDARY_DATA.md#the-new-counts).
Suppose a map has it. After contracting most of the boundary, the
first curve of one arm at the lift of \(L_1\) is a fibre of a ruling.
In its coordinates \(P,Q\) are polynomials of weighted degrees 14
and 5. The branch of the dicritical curve at that fibre and the
contracted lift of \(L_1\) determine \(P,Q\) up to one parameter and
a fifth root. The reducible fibre of the ruling has three possible
shapes. None is compatible with these polynomials.

The geometric reduction is a written argument. The identification of
the polynomials is an exact computer calculation, and the last step
is checked by hand and by machine. This is an internal result, with
no independent replay or external review.

## Input

Use [Adachi I, Definitions 2.10 and 5.17](sources/adachi-2612.00809v3.pdf)
and the notation of the [integer calculation](OREVKOV_SMALL_BOUNDARY_DATA.md#finite-calculation).
The unique lift \(T\) of \(L_1\) has degree 12 and transverse index
two, with partitions \((4^3)\), \((1,11)\) and \((4,1^8)\) over
\(p_R,p_D,p_Q\). The marked lift \(V\) of \(L_2\) has degree 8 and
transverse index one, with partitions \((8)\), \((1,7)\) and
\((2,1^6)\) at the connector, the outer twig and the branch curve.
The dicritical curve \(B\) has degree one over the branch curve and
transverse index two. The affine tail is empty. These are hypotheses
on actual data, including the incidences. Write \(P,Q\) for the
pulled-back target coordinates.

The label has the indices of [profile C at twelve sheets](OREVKOV_TWO_SMALL_PENCILS.md#input-and-local-calculations):
\(n=2,\ m=d_H=1,\ n_1=2,\ k_R=3,\ k_D=1,\ i_Q=4,\ m_2=8,\ d_2=7\)
and \(d_D=3d_R-1\). There \(d_R=2\), here \(d_R=4\). We use the fan
conventions and lattices of that section. Its arguments use only one
dicritical curve, the two characteristic pairs and the local cover
indices. The proof for C used a fibration of genus one by \(Q\). Here
we use a ruling instead, as [at twenty-one sheets](OREVKOV_TWENTY_ONE_RULINGS.md).

## Fans and retained curves

Record a ray by the pole orders \((\alpha,\beta)\) of \(P,Q\). The
first fan has the ray \(n_1(d_D,d_R)=(22,8)\) of \(T\) and the outer
rays \(c=(-1,0)\), \(b=(0,-1)\) of \(P=0\) and \(Q=0\). In the second
fan a vector \((i,j)\) has pole orders \((11i,4i)\). It has \((2,0)\)
for \(T\), \(W=(7,100)\) for \(V\) and a transverse germ \((0,1)\).

Over \(p_R\) the local index is \(n_1d_R=8=|c\wedge(22,8)|\). The
cone is regular and nothing is retained. Three branches of \(P=0\)
cross \(T\) there. Toward \(b\) the two lattices are \(I\mid\alpha\)
with \(I=2\) at the point of index one over \(p_D\) and \(I=22\) at
the point of index eleven. The second cone is regular, but then
\(Q=0\) would pass through a base point of \(Q\) on \(T\). As for
C we resolve the base points and subdivide both arms down to the
ray with \(\beta=0\). At the marked
connector the lattice has \(4\mid j\) and \(i\equiv j/4\bmod 2\). It
has index 8, its projection to \(j\) is \(4\mathbb Z\) and it contains
\((7,100)\). The other eight connectors contribute no retained curve,
by the argument for C: a lattice of index two containing \((2,0)\)
does not contain \(W\). At the outer twig of \(V\) the point of index
one has the full lattice and the point of index seven a regular cone.
The curve \(B\) meets \(V\) transversely away from the other curves.

| Chain | Curves | Pole orders of \(P,Q\) | Squares |
|---|---|---|---|
| \(T\) to \(b\), index 2 | \(A_0,A_1,A_2,O\) | \((14,5),(6,2),(4,1),(2,0)\) | \(-2,-3,-2,-2\) |
| \(T\) to \(b\), index 22 | \(S_7,\dots,S_1,S\) | \((22,k)\) for \(k=7,\dots,0\) | \(-2\) seven times, \(-1\) |
| \(T\) to \(V\) | \(R,U_1,U_2\), vectors \((1,4),(1,12),(4,56)\) | \((11,4),(11,4),(44,16)\) | \(-3,-5,-2\) |
| \(V\) to \((0,1)\) | \(E_3,E_2,E_1\), vectors \((3,43),(2,29),(1,15)\) | \((33,12),(22,8),(11,4)\) | \(-3,-2,-2\) |

The pole orders on \(T,V\) are \((22,8)\) and \((77,28)\). One branch
of \(Q=0\) crosses \(O\) and one crosses \(S\). No other zero curve
of \(P\) or \(Q\) meets a retained curve. Intersecting the divisor of
\(Q\) with \(T\) and \(V\) gives \(8T^2+5+7+4=0\) and
\(28V^2+16+12=0\), so
\[
 T^2=-2,\qquad V^2=-1 .
\]
The divisors of \(P\) and \(Q\) are orthogonal to every retained curve.

## The surface with five boundary curves

Contract \(S,S_1,\dots,S_7\), then \(T\), then
\(V,U_2,E_3,E_2,E_1,U_1,R\). Each curve has square \(-1\) at its
turn. The curve \(B\) does not meet the first nine. Its intersection
numbers with the last seven, at their turns, are \(1,1,2,2,2,7,7\).

Call the resulting smooth projective surface \(Z\). Its boundary is
\(A_0\cup A_1\cup A_2\cup O\cup B\) with
\[
 A_0^2=0,\quad A_1^2=-3,\quad A_2^2=O^2=-2,\quad
 A_0A_1=A_1A_2=A_2O=1,\quad BA_0=7,\quad BA_1=BA_2=BO=0 .
\]
All contracted curves go to one point \(r\) of \(A_0\), not on
\(A_1\). The image of \(B\) has one branch there, of multiplicities
\(7,7,2,2,2,1,1\) at \(r\) and its infinitely near points. Since
\(BA_0=7\) the branch is not tangent to \(A_0\). By the
[reading of the characteristic pair](OREVKOV_TWENTY_ONE_RULINGS.md#the-surface-with-five-boundary-curves)
there is one pair, \((\mu,\nu)=(7,16)\).

Read backwards, the first blow-up at \(r\) produces \(R\). The curve
\(T\) is the exceptional curve of the point where \(R\) meets
\(A_0\). That point is not on the branch of \(B\). So \(T\) is the
divisor of the monomial valuation with
\[
 \operatorname{ord}_T(s)=2,\qquad \operatorname{ord}_T(Y)=1          \tag{1}
\]
for a local equation \(s\) of \(A_0\) and any coordinate \(Y\) on
\(A_0\) with \(Y(r)=0\). The curves \(S_7,\dots,S\) lie over one point
of \(T\) off \(A_0\) and \(R\).

The boundary classes freely generate \(\operatorname{Pic}Z\), so the
rank is five and \(K_Z^2=5\). The form \(dP\wedge dQ\) has order one
on \(B\), no zero or pole on the plane and pole order
\(\alpha+\beta+1\) on a retained ray. Here \((\alpha,\beta)\) are
the actual pole orders on the source, and
\(dP\wedge dQ/(PQ)\) pulls back to a form with a simple pole on
each such curve, also where the transverse index is two. Hence
\[
 K_Z\sim B-20A_0-9A_1-6A_2-3O .
\]
Adjunction holds on the four curves of the arm. Now \(K_Z^2=5\) gives
\(K_ZB=-26\) and \(B^2=114\). Undoing the contractions subtracts
\(49+49+4+4+4+1+1\), so \(B^2=2\) on the surface with normal
crossings. This is \(-d_A\) of [I, Proposition 6.1(d)](sources/adachi-2612.00809v3.pdf),
where \(d_A=-t_2-n_2(d_Q-d_2(d_R+d_D))=-2\). It is an independent
check of the bookkeeping. The arithmetic genus of \(B\) on \(Z\) is
45, the delta invariant of the branch at \(r\). So \(B\) is rational
and smooth away from \(r\).

## The ruling

As [at twenty-one sheets](OREVKOV_TWENTY_ONE_RULINGS.md#the-ruling),
\(|A_0|\) is a base point free pencil of rational curves with section
\(A_1\). The curves \(A_2,O\) lie in one fibre \(F_0\), in which
\(A_2\) has multiplicity one. All other fibres are irreducible and
\(F_0\) has four components. The same three trees occur, with
\(A_2,O\) in the roles of \(A_2,A_3\) there.

| Tree | Multiplicities of \(A_2,O,E,E'\) | Squares of \(E,E'\) |
|---|---|---|
| I: chain \(E,A_2,O,E'\) | \(1,1,1,1\) | \(-1,-1\) |
| II: chain \(A_2,O,E,E'\) | \(1,2,3,1\) | \(-1,-3\) |
| III: \(O\) meets \(A_2,E,E'\) | \(1,2,2,1\) | \(-1,-2\) |

Contract \(E',O,A_2\) in tree I and \(E,O,A_2\) in the other two.
The result is the Hirzebruch surface \(\mathbb F_2\) with negative
section \(A_1\). The contracted curves go to the point \(q\) where
\(A_1\) meets the remaining fibre. That fibre minus \(q\), and the
interiors of \(E,E'\), lie in the plane or in \(B\).

Take coordinates \(x,y\) on \(\mathbb F_2\setminus(A_1\cup A_0)\),
with \(x=\infty\) on \(A_0\), \(x=0\) on the fibre through \(q\), and
\(y\) a fibre coordinate with pole on \(A_1\). The freedom is
\(x\mapsto\lambda x\) and \(y\mapsto\lambda'y+h(x)\) with
\(\deg h\le2\). Give \(x,y\) the weights \(1,2\).

## The polynomial shape

The functions \(P,Q\) are regular on the chart, of weighted degrees
14 and 5 and of degrees 6 and 2 in \(y\). Their top coefficients in
\(y\) vanish only at \(x=0\), since no zero curve of \(P\) or \(Q\)
meets \(A_1\) elsewhere. On \(\mathbb F_2\) we get
\(B\sim7A_1+16A_0\) and \(BA_1=2\). So \(J(P,Q)=\gamma\,b\) with
\(b\) the equation of \(B\), of degree 7 in \(y\) and weighted degree
16, and with top coefficient of degree exactly two. As at twenty-one
sheets this gives, after scaling \(P,Q\),
\[
 P=x^2y^6+\cdots,\qquad Q=xy^2+\cdots,\qquad J(P,Q)=-2x^2y^7+\cdots .
\]

### The branch at infinity

Put \(s=1/x\) and \(Y=y/x^2\). The branch
of \(B\) at \(r\) is \(Y=\rho+c_1s+c_2s^2+c\,s^{16/7}+\cdots\) with
\(c\ne0\). The change \(y\mapsto y-\rho x^2-c_1x-c_2\) removes the
integral part and uses all of \(h\). After it \(r\) is the point
\(Y=0\), and the [Newton condition](OREVKOV_TWENTY_ONE_RULINGS.md#the-branch-at-infinity)
for \((7,16)\) says that \(J\) contains only monomials \(x^iy^j\)
with \(7i\le2j\), and has a nonzero constant term:
\[
 J=-2x^2y^7+x\,(e_6y^6+e_5y^5+e_4y^4)+r_6y^6+\cdots+r_1y+r_0,
 \qquad r_0\ne0 .                                              \tag{2}
\]

### The contracted lift

By (1) the order on \(T\) of a
monomial is \(\operatorname{ord}_T(x^ay^b)=-2a-3b\), and the order of
a polynomial is the least order of its monomials. The pole orders
22 and 8 on \(T\) therefore say
\[
 2a+3b\le22\ \text{in } P,\qquad 2a+3b\le8\ \text{in } Q .       \tag{3}
\]
In particular the top weighted forms are the monomials \(x^2y^6\)
and \(xy^2\). The terms of \(Q\) with equality are \(xy^2+e\,x^4\).
With \(\tau=s/Y^2\) as coordinate on \(T\), the function \(QY^8\)
restricts to \(\tau^{-5}(1+e\tau)\). It has order \(-7+8=1\) on
\(S_7\), so it vanishes where \(S_7\) meets \(T\). That point is off
\(A_0\) and \(R\), which are \(\tau=0,\infty\). Hence \(e\ne0\).

### Normalization

The scalings \(x\mapsto\lambda x\),
\(y\mapsto\lambda'y\), with the rescaling of \(P,Q\) that keeps the
leading coefficients, multiply \(e\) by \(\lambda^3\lambda'^{-2}\)
and \(r_0\) by \(\lambda^{-2}\lambda'^{-7}\). So we may take
\(e=-1,\ r_0=1\). Replacing \(P\) by \(P-c'Q^2-cQ\) and adding
constants changes neither \(J\) nor (3) nor regularity anywhere. Use
it to remove the terms \(x^2y^4\) and \(xy^2\) and the constant
terms.

## The solutions at infinity

**Lemma (the solutions at infinity).** Let \(P,Q\) be complex polynomials as follows.
They have the forms \(P=x^2y^6+\cdots\) and \(Q=xy^2-x^4+\cdots\),
weighted degrees 14 and 5 and degrees 6 and 2 in \(y\). The
coefficients of \(y^6\) in \(P\) and of \(y^2\) in \(Q\) are exactly
\(x^2\) and \(x\). They satisfy
(3) and have no constant terms, and \(P\) has no terms
\(x^2y^4,\ xy^2\). The Jacobian \(J(P,Q)\) has the shape (2) with
\(r_0=1\). Then for some \(\theta\) with \(\theta^5=-2\) and some
\(t\in\mathbb C\)
\[
\begin{aligned}
 Q&=xy^2-\tfrac{\theta^4}{2}\,y-x^4-\tfrac{\theta^3t}{3}\,x^3,\\
 P&=x^2y^6-\tfrac{3\theta^4}{2}\,xy^5
   -\Bigl(4x^5+\tfrac{3\theta^3t}{2}x^4+\tfrac{5\theta^3}{4}\Bigr)y^4
   +\bigl(4\theta^4x^4-3\theta^2t\,x^3\bigr)y^3\\
  &\quad+\Bigl(\tfrac{32}{7}x^8+\tfrac{10\theta^3t}{3}x^7-\tfrac{6\theta t^2}{5}x^6
        +\theta^3x^3-\tfrac{\theta t}{2}x^2\Bigr)y^2\\
  &\quad+\Bigl(-\tfrac{16\theta^4}{7}x^7+\tfrac{10\theta^2t}{3}x^6-\tfrac{6t^2}{5}x^5
        -\theta^2x^2+t\,x\Bigr)y\\
  &\quad-\tfrac{128}{77}x^{11}-\tfrac{188\theta^3t}{105}x^{10}+\tfrac{172\theta t^2}{135}x^9
        +\tfrac{3\theta^4t^3}{20}x^8+\tfrac{2\theta^3}{3}x^6-\tfrac{6\theta t}{5}x^5
        -\tfrac{\theta^4t^2}{4}x^4+\theta x .
\end{aligned}
\]
Conversely each such pair satisfies the hypotheses, with
\[
 J(P,Q)=-2x^2y^7+\tfrac{7\theta^4}{2}\,xy^6+\tfrac{7\theta^3}{2}\,y^5
        -\tfrac{\theta^4t}{2}\,y+1 .
\]

*Proof by exact calculation.* The vanishing in (2) is 51 polynomial
equations in the 51 remaining coefficients of \(P,Q\). Add the
equation \(r_0=1\). Here \(\theta\) is the coefficient of \(x\) and
\(t\) that of \(xy\) in \(P\). A Gröbner basis of the ideal over
\(\mathbb Q\) reduces to zero the polynomial \(\theta^5+2\) and, for
each coefficient, its difference with the displayed polynomial in
\(\theta,t\). So every solution is in the family. The converse is a
direct substitution. \(\square\)

The lemma shows that the conditions at infinity alone do not exclude
the profile, unlike at twenty-one sheets. These pairs are not Keller
pairs, and the lemma asserts nothing about their fibre at zero.

## The fibre at zero

Let \(P,Q\) come from a map. They are as in the lemma. Near \(q\) use
the coordinates \(x\) and \(w=1/y\). The fibre is \(x=0\) and \(A_1\)
is \(w=0\). The functions \(P,Q\) are regular on the interiors of
\(E\) and \(E'\). The multiplicity of an exceptional curve in the
fibre is the sum of the multiplicities of the components through its
centre.

*Tree I.* The centres are \(q\), a point of \(A_2\) off \(A_1\) and
the fibre, and a point of \(O\) off \(A_2\). So \(E'\) is \(x=0\) in
a chart \((x,z)\) with
\[
 y=\frac{c}{x}+\beta+xz,\qquad c\ne0 .
\]
The coefficient of \(x^{-1}\) in \(Q\) is \(c\,(c-\theta^4/2)\), so
\(c=\theta^4/2\). The coefficient of \(x^{-4}\) in \(P\) is then
\[
 c^4\Bigl(c^2-\tfrac{3\theta^4}{2}c-\tfrac{5\theta^3}{4}\Bigr)
 =\tfrac{\theta^{16}}{16}\cdot\theta^3\Bigl(-\tfrac{\theta^5}{2}-\tfrac54\Bigr)
 =-\tfrac{\theta^{19}}{64}=\tfrac{\theta^4}{8}\ne0 .
\]
So \(P\) has a pole on \(E'\), a contradiction.

*Tree II.* The centres are \(q\), the point of \(A_2\) on the fibre,
and the point of \(O\) on the fibre. So \(E\) is the divisor of the
monomial valuation with \(\operatorname{ord}(x)=3\),
\(\operatorname{ord}(w)=1\), and a regular function on its interior
has only monomials \(x^ay^b\) with \(b\le3a\). Then \(P,Q\) have no
term \(y\), and \(r_0=P_xQ_y-P_yQ_x\) at the origin is zero. This
contradicts (2) and does not use the lemma.

*Tree III.* The centres are \(q\), the point of \(A_2\) on the
fibre, and a point of \(O\) off \(A_2\) and the fibre. So \(E\) is
\(w=0\) in a chart \((w,u)\) with \(x=w^2(c+uw)\), \(c\ne0\). There
\(Q=c+q_{01}/w+\cdots\) with \(q_{01}\) the coefficient of \(y\).
Regularity gives \(q_{01}=0\). But \(q_{01}=-\theta^4/2\).

*Proof of the theorem.* An actual map with this profile gives
\(P,Q\) as in the lemma and one of the three trees. Each is
impossible. \(\square\)

## Scope

The theorem concerns actual data of a map of the class of I. It uses
none of the conditional inputs of the bounds. Its consequence for the
[conditional floor](OREVKOV_SMALL_BOUNDARY_DATA.md#the-new-counts)
is \(N\ge25\) under the hypotheses stated there.

We did not examine whether the labels with the indices of C and of
this row form a family, nor other rows of the enumeration.

We found no earlier treatment of this profile. Its total degrees
\(308,112\) have greatest common divisor 28. A search that finds
nothing does not establish novelty.

## Calculation

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_orevkov_twenty_four_ruling.py
~~~

The [checker](verify_orevkov_twenty_four_ruling.py) takes a few
seconds. It recomputes the subdivisions and squares in the table, the
squares of \(T,V\), orthogonality of the two divisors, the
contractions with the multiplicities of \(B\), the centre of \(T\),
adjunction, \(B^2=-d_A\), unimodularity of the boundary of \(Z\), the
class of \(B\) and the top exponents. It lists the labels from 24
through 27 sheets left by the chain, coprimality, simple pole and
differential tests: this one, two at 25 and one at 27. It derives
the equations of the lemma from (2) and (3), substitutes the
displayed family, and runs Singular for the ideal membership, with a
negative control.

The charts of the three trees, the order \(\operatorname{ord}_T(Y)=1\)
and the valuation in tree II are hand derivations. The checker takes
them from the text. Given the charts, the last step is done twice.
For the family the checker recomputes the two coefficients of tree I
and the coefficient of \(y\) in \(Q\) used in tree III. Separately,
without the family, it adds to the equations at infinity the
regularity conditions of \(P,Q\) on \(E'\) for tree I, respectively
\(q_{01}=0\) for tree III, and obtains the unit ideal in both cases.
Without these additions the ideal is proper. The tests of the list
from 24 through 27 are restated in the checker.
