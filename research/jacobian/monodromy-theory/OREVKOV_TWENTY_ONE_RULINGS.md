# Rulings for the two profiles at twenty-one sheets

**Theorem (two profile exclusions).** No complex plane Orevkov map
has G or H of the [table at twenty-one sheets](OREVKOV_SMALL_BOUNDARY_DATA.md#at-twenty-one-sheets)
as its actual boundary data.

Suppose such a map exists. After contracting the boundary, the lift
of \(L_1\) is a fibre of a ruling. In its coordinates \(P,Q\) are
polynomials of small degree. Their Jacobian cuts out the dicritical
curve. The branch at infinity prescribes a Newton segment with a
nonzero endpoint coefficient. For coprime leading polynomials the
equations below this segment force that coefficient to vanish.

The geometric reduction is a written argument. The polynomial lemma
is an exact computer calculation. This is an internal result, with no
independent replay or external review.

## Input

Use [Adachi I, Definitions 2.10 and 5.17](sources/adachi-2612.00809v3.pdf).
Both rows have \(n=2,\ m=1,\ d_H=1,\ n_1=n_2=1,\ \iota_D=\iota_2=1,\
k_2=1,\ \iota_\Lambda=2,\ d_\Lambda=1\).

| Profile | \(d_R,d_D\) | \(d_2,d_Q\) | \(k_R,k_D\) | \(\iota_Q,k_Q\) | \(m_2\) | \(\tilde d_D,\tilde d_Q,\tilde d_2\) | \(d_A\) |
|---|---|---|---|---|---:|---|---:|
| G | 7,10 | 4,65 | 3,2 | 5,16 | 5 | 10,13,4 | −1 |
| H | 7,4 | 7,72 | 3,5 | 8,13 | 8 | 4,9,7 | −2 |

Thus the unique lift \(T\) of \(L_1\) has degree 21 and transverse
index one, with partitions \((7^3)\), \((1,d_D^{k_D})\) and
\((\iota_Q,1^{k_Q})\) over \(p_R,p_D,p_Q\). The marked lift \(V\) of
\(L_2\) has degree \(m_2\) and transverse index one, with partitions
\((m_2)\), \((1,d_2)\) and \((2,1^{m_2-2})\) at the connector, the
outer twig and the branch curve. The dicritical curve \(B\) has degree
one over the branch curve and transverse index two. The affine tail is
empty. These are hypotheses on actual data, including the incidences.
Write \(P,Q\) for the pulled-back target coordinates of I, Section 2.2.

We use the [affine description, target coordinates and covering
lattices](OREVKOV_BOUNDARY_REDUCTION.md#the-affine-part) in the form
already used [at eighteen sheets](OREVKOV_EIGHTEEN_RULED_SURFACE.md#contracting-the-boundary).
The arguments there use only one dicritical curve, the two
characteristic pairs and the local cover indices, which have the same
pattern here: \(n_1=n_2=1\), index two and degree one on \(B\), and an
empty affine tail.

## Fans and retained curves

Record a ray by the pole orders \((\alpha,\beta)\) of \(P,Q\). In
the coordinates \((i,j)\) of the [target description](OREVKOV_BOUNDARY_REDUCTION.md#coordinates-on-the-target)
this is \((i,i-j)\) for G. For H the two target coordinates exchange
their roles, since \(d_D<d_R\). In pole orders both cases read the
same way: the first fan has the ray \(w=(d_D,d_R)\) of \(L_1\) and the
outer rays \(c=(-1,0)\) and \(b=(0,-1)\) of the affine lines \(P=0\)
and \(Q=0\), with \(|c\wedge w|=d_R\) and \(|w\wedge b|=d_D\). The
second fan has \((1,0)\) for \(L_1\), \(W=(d_2,d_Q)\) for \(L_2\) and
a transverse germ \((0,1)\), and the pole orders on \((i,j)\) are
\(d_D i,\ d_R i\).

The lattices follow as at eighteen sheets. Over \(p_R\) and at the
\(k_D\) full points over \(p_D\) the lattice is spanned by \(w\) and
the unramified outer ray, the cone is regular and nothing is retained.
The closures of \(k_R\) branches of \(P=0\) and of \(k_D\) branches of
\(Q=0\) cross \(T\) at these points. At the point of index one over
\(p_D\) the lattice is \(\mathbb Z^2\). At the marked connector it is
\(\iota_Q\mid j\). The \(k_Q\) connectors of index one carry copies
of the second modification and are removed. At the outer twig of \(V\)
the point of index one has the full lattice and the point of index
\(d_2\) has a regular cone. At the branch crossing the lattice has
basis \((1,0),(0,2)\), so \(B\) meets \(V\) transversely, away from the
other curves.

| Profile | Chain | Interior rays | Pole orders of \(P,Q\) | Squares |
|---|---|---|---|---|
| G | \(w\) to \(b\), arm \(A_1,A_2,A_3\) | \((3,2),(2,1),(1,0)\) | the same | \(-4,-2,-2\) |
| G | \((1,0)\) to \(W\), \(C_1,C_2,C_3\) | \((1,5),(1,10),(1,15)\) | \((10,7)\) each | \(-2,-2,-5\) |
| G | \(W\) to \((0,1)\), \(U_3,U_2,U_1\) | \((3,49),(2,33),(1,17)\) | \((30,21),(20,14),(10,7)\) | \(-2,-2,-2\) |
| H | \(w\) to \(b\), arm \(A_1,A_2,A_3\) | \((3,5),(2,3),(1,1)\) | the same | \(-2,-2,-2\) |
| H | \((1,0)\) to \(W\), \(C_1,C_2\) | \((1,8),(4,40)\) | \((4,7),(16,28)\) | \(-5,-2\) |
| H | \(W\) to \((0,1)\), \(U_3,U_2,U_1\) | \((3,31),(2,21),(1,11)\) | \((12,21),(8,14),(4,7)\) | \(-3,-2,-2\) |

The pole orders on \(T,V\) are \((10,7),(40,28)\) in G and
\((4,7),(28,49)\) in H. One branch of \(Q=0\) crosses \(A_3\), and no
zero curve of \(P\) or \(Q\) meets any other retained curve except
\(T\). Indeed the closure of \(P=0\) in the target meets the boundary
only at the end of the twig toward \(c\), and that of \(Q=0\) only at
the end of the twig toward \(b\). Intersecting the divisor of \(P\)
with \(T\) and \(V\) gives
\[
 T^2=-1,\qquad V^2=-1
\]
in both profiles. For G these are \(-10T^2-3-10+3=0\) and
\(-40V^2-10-30=0\). The divisors of \(P\) and \(Q\) are orthogonal to
every retained curve. The branch at \(T\) toward \(V\) has determinant
one and the tree without \(B\) has determinant \(-3\). These are
\(\tilde d_1'\) and \(d_\infty\) of I, (Or10) and (Or15).

## The surface with five boundary curves

Contract \(V\), the connector and the outer twig. In G the order is
\(V,U_3,U_2,U_1,C_3,C_2,C_1\) and in H it is \(V,C_2,U_3,U_2,U_1,C_1\).
Each curve has square \(-1\) at its turn. The intersection numbers of
\(B\) with the contracted curves, at their turns, are
\(1,1,1,1,4,4,4\) in G and \(1,1,2,2,2,7\) in H.

Call the resulting smooth projective surface \(Z\). Its boundary is
\(T\cup A_1\cup A_2\cup A_3\cup B\) with
\[
 T^2=0,\qquad TA_1=1,\qquad BT=\mu,\qquad BA_i=0,
 \qquad \mu=4\ \text{in G},\quad \mu=7\ \text{in H}.
\]
The image of \(B\) meets \(T\) at one point \(r\), which is not on
\(A_1\). It has one branch there, since \(B\) met the contracted tree
at one point. Reading the contractions backwards, the multiplicities
of that branch at \(r\) and its infinitely near points are
\[
 4,4,4,1,1,1,1\quad\text{in G},\qquad 7,2,2,2,1,1\quad\text{in H}.
\]
The centres in H include satellite points. In reverse order the
first blow-up produces \(C_1\). The next produces \(U_1\) on \(C_1\),
then \(U_2\) is inserted between \(C_1\) and \(U_1\), and \(U_3\)
between \(C_1\) and \(U_2\). Thus the last two centres of multiplicity
two lie on two exceptional curves. In G the centres producing
\(C_2,C_3\) are free.

Here is a direct way to read the characteristic pair without a
freeness assumption. Take \(s=0\) defining \(T\). Since the intersection
number equals the multiplicity, write \(s=t^\mu\) in a primitive
parametrization. Subtract the integral powers of \(s\) in the other
coordinate up to the first exponent \(h\) in \(t\) not divisible by
\(\mu\). Then \(h>\mu\). Each blow-up while the other order exceeds
\(\mu\) subtracts \(\mu\) from that order, by dividing the other
coordinate by \(s\). Thus the number of initial multiplicities
\(\mu\) is \(\lfloor h/\mu\rfloor\) and the next is the remainder.
This gives \(h=3\cdot4+1=13\) in G and \(h=7+2=9\) in H.
In each case \(\gcd(\mu,h)=1\), so there is just one characteristic
pair \((\mu,\nu)=(4,13)\) or \((7,9)\), respectively.

The boundary classes freely generate \(\operatorname{Pic}Z\), by
localization at the affine plane and its constant units. So the rank
is five and \(K_Z^2=5\) by the [rational surface formulas](OREVKOV_BOUNDARY_REDUCTION.md#surface-facts).
The form \(dP\wedge dQ\) has order one on \(B\), no zero or pole on the
plane and pole order \(\alpha+\beta+1\) on a retained ray, as all
transverse indices are one. Hence
\[
 K_Z\sim B-18T-6A_1-4A_2-2A_3\ \text{(G)},\qquad
 K_Z\sim B-12T-9A_1-6A_2-3A_3\ \text{(H)} .
\]
Adjunction holds on \(T\) and the arm. Now \(K_Z^2=5\) gives
\(B^2=53\) and \(65\). Undoing the contractions subtracts the squares
of the multiplicities, so \(B^2=1\) and \(2\) on the surface with
normal crossings. This is \(-d_A\) of [I, Proposition 6.1(d)](sources/adachi-2612.00809v3.pdf),
an independent check of the whole bookkeeping. The arithmetic genus of
\(B\) on \(Z\) is \(18\) and \(24\), the delta invariant of the branch
at \(r\). So \(B\) is rational and smooth away from \(r\).

## The ruling

Since \(T\) is a smooth rational curve of square zero on a rational
surface, \(|T|\) is a base point free pencil with connected fibres and
general fibre a smooth rational curve, by the restriction sequence and
\(H^1(\mathcal O_Z)=0\). The curve \(A_1\) is a section. The curves
\(A_2,A_3\) lie in one fibre \(F_0\), and \(A_1\) meets \(F_0\) on
\(A_2\), so \(A_2\) has multiplicity one in it. The curve \(B\) is
horizontal. This is the pencil of [Adachi IV, Theorems 1.2 and 4.9](sources/adachi-2612.01169v1.pdf)
in its case of genus zero, where \(\tilde d_1'=1\) and \(d_\Lambda=1\).
Indeed \(d_H+n=3<\tilde d_D\) in both rows.
The pole orders \((k_R,k_D)\) of \(P,Q\) on the section and the
\(\tilde d_2\) points of a fibre on \(B\) agree with that theorem.

Contracting vertical exceptional curves to a relatively minimal
rational ruling expresses each reducible fibre as the result of point
blow-ups of a smooth fibre. Its reduced components form a transverse
tree of smooth rational curves, and the Picard rank is two plus the
number of extra fibre components.
All fibres other than \(T\) have their components off the boundary,
except for \(A_2,A_3\). So \(F_0\) has at most four components. Two
\((-2)\)-curves are not a fibre. With one more curve \(E\) the fibre
would be the chain \(A_2,A_3,E\) with multiplicities \(1,2,3\) and
\(2+3E^2=0\). So \(F_0=A_2+aA_3+eE+e'E'\) and all other fibres are
irreducible. The conditions \(F_0C=0\) leave three trees.

| Tree | Multiplicities of \(A_2,A_3,E,E'\) | Squares of \(E,E'\) |
|---|---|---|
| chain \(E,A_2,A_3,E'\) | \(1,1,1,1\) | \(-1,-1\) |
| chain \(A_2,A_3,E,E'\) | \(1,2,3,1\) | \(-1,-3\) |
| \(A_3\) meets \(A_2,E,E'\) | \(1,2,2,1\) | \(-1,-2\) |

If \(A_3\) were an end meeting only \(A_2\), then \(1-2a=0\). This
removes the other two trees on four vertices. Contract in the first
tree \(E',A_3,A_2\) and in the other two \(E,A_3,A_2\). Each curve has
square \(-1\) at its turn. The last one raises \(A_1^2\) by one. The
result is a Hirzebruch surface \(\mathbb F_n\) with negative section
\(A_1\), where
\[
 n=3\ \text{in G},\qquad n=1\ \text{in H}.
\]
The contracted curves go to the point \(q\) where \(A_1\) meets the
remaining fibre, and that fibre minus \(q\) lies in the plane or in
\(B\).

Take coordinates \(x,y\) on \(\mathbb F_n\setminus(A_1\cup T)\), with
\(x\) on the base, \(x=\infty\) on \(T\), \(x=0\) on the fibre through
\(q\), and \(y\) a fibre coordinate with pole on \(A_1\). Then \(y\)
has pole order \(n\) on \(T\). The freedom is \(x\mapsto\lambda x\)
and \(y\mapsto\lambda' y+h(x)\) with \(\deg h\le n\). A regular
function on the chart with pole orders at most \(a\) on \(T\) and
\(e\) on \(A_1\) is a polynomial in the monomials \(x^iy^k\) with
\(k\le e\) and \(i+nk\le a\).

## The polynomial shape

The functions \(P,Q\) are regular on the chart. So
\[
 \begin{aligned}
 &\text{G:}& P&=A y^3+\cdots,& Q&=D y^2+\cdots,&&
        \text{weighted degrees } 10,7,\ \operatorname{wt}(x,y)=(1,3),\\
 &\text{H:}& P&=A y^3+\cdots,& Q&=D y^5+\cdots,&&
        \text{degrees } 4,7,\ \operatorname{wt}(x,y)=(1,1).
 \end{aligned}
\]
A zero of \(A\) or \(D\) at \(x_0\ne0\) would put a zero curve of
\(P\) or \(Q\) through a point of \(A_1\) other than \(q\) and
\(A_1\cap T\). There is none by the fan description. So
\(A=ax^k\) and \(D=dx^l\) with \(k\le1\), and \(l\le1\) in G,
\(l\le2\) in H.

On \(\mathbb F_n\) the form \(dP\wedge dQ\) has divisor
\(B-18T-6A_1\) or \(B-12T-9A_1\), since the fibre through \(q\) is
generically in the plane. With \(K\sim-2A_1-(n+2)T\) this gives
\[
 B\sim 4A_1+13T\ \text{(G)},\qquad B\sim7A_1+9T\ \text{(H)},
 \qquad BA_1=1,\ 2 .
\]
Thus \(J(P,Q)=\gamma\,b\) with \(\gamma\ne0\) and \(b\) the equation
of \(B\), of degree \(\mu\) in \(y\) and weighted degree \(\nu\). Its
top coefficient in \(y\) has degree \(BA_1\) exactly, since \(B\)
does not pass through \(A_1\cap T\). That coefficient is
\((e_Qk-e_Pl)\,ad\,x^{k+l-1}\) with \(e_P,e_Q\) the degrees in \(y\).
So \((k,l)=(1,1)\) in G and \((1,2)\) in H. Scale \(P,Q\) to get
\[
 \text{G:}\ P=xy^3+\cdots,\ Q=xy^2+\cdots,\qquad
 \text{H:}\ P=xy^3+\cdots,\ Q=x^2y^5+\cdots .
\]

### The branch at infinity

Put \(s=1/x\) and \(Y=y/x^n\), coordinates near \(T\setminus A_1\),
and write
\[
 J(P,Q)=\sum_m x^m\beta_m(Y),\qquad
 \beta_m=\sum_{k+l=m+n+1}\bigl(k\,p_kq_l'-l\,p_k'q_l\bigr),
\]
where \(P=\sum x^kp_k(Y)\) and \(Q=\sum x^lq_l(Y)\) are the weighted
homogeneous parts. Then \(s^{\nu}J=\sum_m s^{\nu-m}\beta_m(Y)\) is a
local equation of \(B\) along \(T\). Since \(B\) meets \(T\) only at
\(r\), with intersection \(\mu\), \(\beta_\nu\) is a constant times
\((Y-\rho)^\mu\). The branch is not tangent to \(T\) and has the
characteristic pair \((\mu,\nu)\). In G it is
\(Y=\rho+c_1s+c_2s^2+c_3s^3+c\,s^{13/4}+\cdots\) and in H it is
\(Y=\rho+c_1s+c\,s^{9/7}+\cdots\), with \(c\ne0\). The integral
part is removed by \(y\mapsto y-\rho x^n-c_1x^{n-1}-\cdots\), a
coordinate change of the chart. After it the equation has the Newton
polygon of \(Y^\mu=s^\nu\):
\[
 \text{the coefficient of } s^iY^j \text{ vanishes if }
 \nu j+\mu i<\mu\nu,\qquad \beta_0\ne0 .                  \tag{1}
\]
A unit factor does not change these conditions.

In G the conditions say \(J=-x y^4+r_3y^3+r_2y^2+r_1y+r_0\) with
constants \(r_i\) and \(r_0\ne0\).

## The polynomial lemma

**Lemma (no constant term).** Over \(\mathbb C\), let \(P,Q\) be
polynomials of the shape above for G or for H, with the weighted
degrees and top coefficients stated there, and whose top weighted
forms \(x^{10}p(Y),x^7q(Y)\), respectively \(x^4p(Y),x^7q(Y)\), have
coprime \(p,q\). If the coefficients of \(J(P,Q)\) below the Newton
segment vanish as in (1), then \(\beta_0=0\).

The leading polynomials \(p,q\) in \(Y\) are coprime for an actual map. On \(T\) the function
\(P^{d_R}/Q^{d_D}\) is \(p^{d_R}/q^{d_D}\) in the coordinate \(Y\),
and it is the degree 21 map from \(T\) to \(L_1\). A common root
would lower the degree, as \(3d_R=21\).

*Proof by exact calculation.* The conditions and the conclusion are
unchanged by \(y\mapsto\lambda y\) with rescaling of \(P,Q\), by adding
constants, and by \(P\mapsto P-\mu Q\) in G, \(Q\mapsto Q-\mu P\) in
H. Use the last to remove the term \(xy^2\) of \(P\) in G and \(xy^3\)
of \(Q\) in H. Write \(p=Y^3+p_2Y^2+\cdots\).

The top conditions are \(\mu\) equations in the coefficients of
\(p,q\). If \(p_2=0\) their only solution is \(p=Y^3\) and \(q=Y^2\)
or \(Y^5\), which is not coprime. Otherwise scale to \(p_2=1\). The
solutions are then conjugate over a number field \(\mathbb Q(\theta)\),
of degree two in G and seven in H, with all coefficients of \(p,q\)
polynomials in \(\theta\). For G the minimal polynomial comes from
\(49q_0^2-1008q_0+4752\) in the scaling \(p_2=11\).

The remaining conditions are 30 equations in 29 unknowns for G and
32 equations in 31 unknowns for H, over \(\mathbb Q(\theta)\). In
each weighted degree they are linear in the new unknowns with constant
coefficients. Adjoining \(1-z\beta_0\) gives the unit ideal in both
cases. Without that generator the ideal is proper. This proves the
lemma. \(\square\)

For G a family of solutions with zero constant term is, in the scaling \(p_2=11\) and with
\(\epsilon=\pm\sqrt3\), the family
\[
 \begin{aligned}
 P&=xy^3+\Bigl(11x^4+\tfrac{21-2\epsilon}{26}t\Bigr)y^2
    +\Bigl(\tfrac{480+36\epsilon}{13}x^7+\tfrac{80+6\epsilon}{13}tx^3\Bigr)y
    +\tfrac{2988+696\epsilon}{65}x^{10}+\tfrac{498+116\epsilon}{39}tx^6,\\
 Q&=xy^2+(6x^4+t)y+\tfrac{72+12\epsilon}{7}x^7+\tfrac{12+2\epsilon}{3}tx^3,
 \qquad
 J(P,Q)=-y^3\Bigl(xy+\tfrac{8-2\epsilon}{13}t\Bigr).
 \end{aligned}
\]
This Jacobian curve is nonreduced. In H the weighted homogeneous
solution has \(J=-x^2y^7\). No classification of the solutions
with zero constant term is needed for either exclusion.

*Proof of the theorem.* An actual map with either profile gives
\(P,Q\) as in the lemma satisfying (1) with \(\beta_0\ne0\). \(\square\)

## Relation to the literature

Profile G is the member \(j=3\) of the family with
\(N=6j+3,\ (d_R,d_D)=(2j+1,3j+1),\ d_2=4\) of
[Adachi IV, Section 6.4](sources/adachi-2612.01169v1.pdf). Its
degrees \(16(3j+1),16(2j+1)\) are those of a possible counterexample
with \(\gcd(\deg P,\deg Q)=16\).
[Guccione, Guccione and Valqui,
Theorem 8.12](https://arxiv.org/abs/1401.1784v3) assume that the
least gcd over all counterexamples is 16. For a pair as in their
Corollary 7.13 they get \(m=3j+1,\ n=2j+1\) and a polynomial
pair \(P_6,Q_6\) by operations in rings of Laurent polynomials.
In their coordinates \(X,Y\), the Jacobian is
\(X^4Y+\mu_0+\mu_1X+\mu_2X^2+\mu_3X^3\) with \(\mu_0\ne0\).
The leading forms for weight \((1,-1)\) are
\(X^3Y+\mu_3 X^2,\ X^2Y+\mu_3 X\). The \((j,1)\)-faces run
from \((3,1),(2,1)\) to \((0,3j+1),(0,2j+1)\), respectively.

**Corollary (the normal form at \(j=3\)).** Over the complex numbers
no pair has these prescribed faces, leading forms and Jacobian at
\(j=3\). This polynomial implication uses no Orevkov geometry.

*Proof.* Set \(x=Y,\ y=X\). The face bounds give weighted degrees
10 and 7 for weights \((1,3)\), hence degrees in \(y\) at most 3
and 2. The \((1,-1)\)-forms in the original coordinates forbid the
pure terms \(y^3\) and \(y^2\) in the respective polynomials and
force the normalized leading terms \(xy^3,xy^2\). The endpoints
give \(p(0)q(0)\ne0\). The Jacobian changes sign on exchange and
satisfies the G segment conditions. Its top piece is
\[
  10p\,q'-7p'\,q=-Y_0^4,\qquad Y_0=y/x^3,
\]
where the derivative is in \(Y_0\). Thus a common root would be
zero, which the endpoints exclude. The polynomial lemma now forces
\(\mu_0=0\). \(\square\)

The comparison runs in one direction. The ruling alone does not
impose the two extra coefficient equalities in the \((1,-1)\)-forms.
For example the displayed G control with \(t\ne0\) has coefficients
\((21-2\epsilon)t/26\) and \(t\) in those two positions, which are
different. Thus its zero constant term is consistent with the earlier
low-degree report, but the control is outside that normalization.
The comparison neither identifies the pencil variable in general nor
excludes other \(j\) or all Keller pairs with gcd 16.

[Valqui, Guccione and Guccione, Section 3.5](https://arxiv.org/abs/1310.8249)
report solving (3.8) with (3.9) for monic \(q_1\) of degrees 2, 3
and 4. Their solutions have \(\mu_0=\mu_1=\mu_2=0\).
They state the conjecture \(\mu_1=\mu_2=0\) in general.
The checker uses their degree-three example as a control.
The exclusion above does not depend on their computer search.

We found no earlier treatment of H. Its degrees \(112,196\) have
greatest common divisor 28. A search that finds nothing does not
establish novelty.

## Consequence for the floor

After the degree test the rows at twenty-one sheets were G, H and J. Row J fails the
minimum test of Adachi IV. So, under the hypotheses of the
[conditional bound at twenty-one sheets](OREVKOV_SMALL_BOUNDARY_DATA.md#the-partial-degree-filter)
together with that pencil minimum, every complex plane Orevkov map has
\(N\ge22\). The theorem above uses none of the conditional inputs.
It concerns actual data of a map of the class of I.
The [simple pole argument](OREVKOV_SIMPLE_POLE_AND_DIFFERENTIAL.md#a-pencil-with-one-simple-pole)
also excludes J without the minimum. The
[updated bound](OREVKOV_SMALL_BOUNDARY_DATA.md#the-new-counts)
includes the separate exclusion at 22.

## Calculation

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_orevkov_twenty_one_rulings.py
~~~

The [checker](verify_orevkov_twenty_one_rulings.py) recomputes the
subdivisions and squares in the table, the squares of \(T,V\), the
two determinants of I, the contractions, the centres of multiplicity greater than one on
\(B\), adjunction, \(B^2=-d_A\), unimodularity of the boundary of
\(Z\), the three fibre types, the class of \(B\) and the exponents
\((k,l)\). It derives the equations from the weighted parts, solves
the top degree in both charts, and runs Singular for the two unit
ideals and the two proper ideals. Three controls are included: the
weighted parts add up to the Jacobian for random coefficients, the
displayed family for G has the displayed Jacobian, and the published
pair for \(j=2\) satisfies the conditions of its own member of the
family with zero constant term. An earlier staged elimination in
SymPy, written separately, reached the same ideals for the free
parameters and the same radical. It is not part of the checker.

## Open

* Which further genus-zero profiles admit such a contraction and
  polynomial test? One must verify the fibre types and the orders
  at the dicritical branch for each profile.
* For the family of G, can the obstruction to \(\mu_0\ne0\) be
  proved uniformly in \(j\)? This checker treats \(j=3\) and uses
  a single published example at \(j=2\) as a control.
