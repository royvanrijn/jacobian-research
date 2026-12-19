# Higher powers in a mod 2 Hecke block

At level 38519 the class above 2 has order 32 in the quadratic
2-class group. In the Hecke block **every** element of the maximal
ideal detected by the even twist has nonzero 32nd power. Its 64th
power vanishes. The field hypotheses determine the entire
multiplication law. Two arithmetic witnesses give a second check
of the decisive products. The [prediction](hecke-slice-profiles/data/pilot/prediction_38519.json)
was committed as `2e122dddc` before the witness search.

The mechanism works with several level primes. After removing the
square-zero directions, the kernel of the dihedral quotient has at
most eight dimensions, independently of the order of the class above
2. The local equations alone leave three possibilities. Freeness
for a group of level involutions forces the square of the invariant
kernel to have dimension two. This [determines the presentation](#which-presentation-occurs)
without any extra test on the Hecke algebra.

## A test for higher powers

Use the [graded local algebra](HECKE_GENUS_AND_SLICES.md#the-square-zero-coordinates-detected-by-twists)
over a perfect field \(k\) of characteristic two, with residue field
\(k\), degree group \(G=\mathbb F_2^d\), degree-zero ring \(B\) and
units \(v_g\) of residue 1 in every degree. Put
\(A_j=\{a^{2^j}:a\in A\}\), \(B_j=\{b^{2^j}:b\in B\}\).
Write \(\mathfrak m_R\) for the maximal ideal of \(R\).
The map \(\pi\) takes the first derivatives for the twists at the
residue field. In particular \(\pi(v_g-1)=g\).

**Lemma (Relative cotangent test for powers).**
For \(V_j=\pi\{y\in\mathfrak m_A:y^{2^j}=0\}\) there is a surjection
\[
 k\otimes G\longrightarrow
 \mathfrak m_{A_j}/(\mathfrak m_{A_j}^2+\mathfrak m_{B_j}),
 \qquad g\longmapsto (v_g-1)^{2^j}.
\]
Its kernel is \(V_j^{[2^j]}\), with the power applied to coefficients.

*Proof.* The map is \(k\)-linear on extending the displayed rule.
Products give addition modulo the square, and changing a homogeneous
unit only adds a class from the base. The kernel of \(\pi\) on
\(\mathfrak m_A\) is \(\mathfrak m_A^2+\mathfrak m_B\), by the
relative presentation. Frobenius to the power \(j\) maps this sum
onto the denominator and \(\mathfrak m_A\) onto the numerator.
Thus if a lift has power in the denominator one can subtract an element
of \(\ker\pi\) with that very power. This proves both assertions. ∎

## One cyclic factor of order greater than two

Retain the [arithmetic setting and notation](HECKE_GENUS_AND_SLICES.md#the-arithmetic-calculation).
In particular \(K_3\) has negative odd squarefree discriminant \(-N\)
and 2 splits completely. Let \(A\) be the full ordinary mod 2
weight-two \(\Gamma_0(N)\) block of its natural residual representation,
\(B=A_0\) the invariants for the even quadratic twists,
\(d=\omega(N)-1\), \(P=\operatorname{Cl}(\mathbb Q(\sqrt{-N}))[2^\infty]\)
and \(G=P/P^2\). Put \(E_i=\mathbb F_2[t_1,\ldots,t_i]/(t_1^2,\ldots,t_i^2)\).
Use the following field tests.

1. \(P\simeq C_m\times C_2^{d-1}\), \(m=2^f\ge4\), and the class
   \(c\) in \(P\) of a prime above 2 has order \(m\). Set \(n=m/2\).
2. The cubic class number is odd. The residues at 2 of a fundamental
   unit \(\eta\) of norm \(-1\) are \(1,1,7\) modulo 8, up to order.
3. The \(d+1\) level rows in the [residue-symbol calculation](HECKE_SLICE_PROFILES.md#ordinary-descent-at-2)
   are independent. In the basis \((-1,\eta,p_1,\ldots,p_{d+1})\),
   the row at \(p_i\mid N\) consists of nonsquare bits at its ramified
   prime in \(K_3\). Use \(-N/p_i\) for the entry at \(p_i\) itself
   since \(-N\) is locally a square there.

**Theorem (Three possible presentations).**
Under these tests the block is
\[
 A\simeq E_{d-1}\otimes B[X]/(X^2+W+W^2).
\]
Here \(B\) is generated over \(\mathbb F_2\) by \(W,Z,a,b\), subject to
\[
 W^{n+1}=W^n Z=0,\qquad Z^2=WZ+W^2,\qquad
 Wa=Wb=Za=Zb=0,\qquad a^2=b^2=W^n .
\]
Write \(q=W^n,\ p=ab\). Exactly one row completes the presentation.
The number \(i\) is \(\dim\langle q,p\rangle\).

| \(i\) | Additional relations | \(\dim A\) | \(V_f\) |
|---:|---|---:|---|
| 0 | \(q=p=0\) | \(2^d(m+2)\) | \(G\) |
| 1 | \(p=q\) | \(2^d(m+3)\) | \(\operatorname{im}(P[2]\to G)\) |
| 2 | none | \(2^d(m+4)\) | \(\operatorname{im}(P[2]\to G)\) |

In all three cases the embedding dimension is \(d+3\), the type is
3 and the multiplicity on \(J_1(N)\) is 2. Over every field extension,
the maximum slice rank is \(2^d(m+i)\) and the deficit from the type
bound is \(2(2^d-1)\). For \(1\le j<f\) we have
\(V_j=\operatorname{im}(P[2]\to G)\), and \(V_{f+1}=G\).
The Hilbert series in the maximal-ideal filtration is
\[
 (1+z)^{d-1}\left((1+z)\sum_{j=0}^{m-1}z^j+
 (1+z)(2z+[i>0]z^m+[i=2]z^2)\right).
\]
This intermediate result uses the local equations and the socle
bound. The [global argument](#which-presentation-occurs) below excludes
the first two rows.

*Proof.* **Remove the elementary directions.** Use the [class-group
and twist theorem](HECKE_GENUS_AND_SLICES.md#the-arithmetic-calculation),
including its proof of the modular inputs. Write \(C\subset A\) for
the subalgebra generated by the good odd traces. We use its descended
determinant-one representation \(\rho\), the level scalars
\(U_p\in C,\ U_p^2=1\), the ordered ordinary identities, and
\(A=C[T_2]\). These steps use no hypothesis about an injective map
from the formal rows into a cotangent space.

The dihedral quotient, after extending scalars to \(\mathbb F_4\),
maps \(C\) onto \(\mathbb F_4[P]\) and \(A\) onto the free quadratic
extension with \(T_2\) mapping to \(Y\) and
\((Y-c)(Y-c^{-1})=0\). Denote the map by \(\theta\), reserving
\(\pi\) for the twist derivatives. The maps are graded on both
rings by the good traces. Ramified classes generate \(P[2]\) and
their product is 1, by the ideal of \(\sqrt{-N}\). Choose \(d-1\)
of them independent modulo \(P^2\), with corresponding
\(u_i=U_{p_i}-1\). Their images span \(L=\operatorname{im}(P[2]\to G)\),
complementary to the line of \(c\). The degrees of \(C\) contain
units in every degree by graded surjectivity on the group algebra
and descent of the nonzero residue functional.

Project the grading onto \(L\) along \(c\). Write \(C',A'\) for the
degree-zero subalgebras for this projection. The square-zero splitting
applies simultaneously to \(C,A\), with the same \(u_i\). Indeed their
residue derivatives are the chosen independent columns in either
algebra. Killing the \(u_i\) identifies the quotients with \(C',A'\)
by restriction to those subalgebras. Thus \(A=E_{d-1}\otimes A'\)
and similarly for \(C\). In the group the chosen classes generate
a complement to \(\langle c\rangle\), by independence and order.
On the target, killing their differences from 1 identifies the
quotient with the corresponding degree-zero subalgebra as well.
Hence the two remaining level scalars map to \(c^n\) in the cyclic
group ring, since their classes agree and generate its 2-torsion.
Call their shifts in \(C'\) \(u,v_0\). We have used no degree rule
for a level operator at a ramified twist. The grading still available
on \(A'\) is its intrinsic grading by the line of \(c\). Write
\(\partial\) for projection to its odd part, a derivation.

**Three trace coordinates.** Apply the quotient to the matrices of
\(\rho\) and keep the same notation. In the formal row space of
dimension \(d+2\) use the rows \(h_0,b_0,z_0\) denoted \(h,b,z_0\)
in the [elementary case](HECKE_GENUS_AND_SLICES.md#a-complete-presentation-with-more-level-primes).
The first two span the kernel of restriction to the even genus
characters. Indeed those \(d\) independent rational classes have
annihilator of dimension two, and both rows vanish on them.
The level rows restrict to the ramified columns, and \(z_0\) restricts
to the class of \(c\) by the symbol at 2. Thus the level rows together
with \(z_0\) form a basis, and modulo the chosen \(d-1\) rows the
remaining two span the plane of \(h_0,b_0\).

Put \(\mathfrak n=\mathfrak m_{C'}\). Take the inertia element
\(\tau\) and Frobenius lift \(\sigma\) at 2 from the ordinary
calculation. After numbering the places with the exceptional residue
second, the three inertia rows are \(h_0,h_0+b_0,h_0\) and all three
Frobenius rows are \(z_0\). Consequently in a residual basis as
[at 5447](HECKE_SLICE_PROFILES.md#full-reconstruction-at-5447) we have
\[
 H=\rho(\tau)-1=\begin{pmatrix}h&k\\j&h\end{pmatrix},\qquad
 F=\rho(\sigma)=1+\begin{pmatrix}z&l\\g&z+s\end{pmatrix},
 \qquad s=\operatorname{tr}F=T_2+T_2^{-1}.
\]
The first-order rows of \(h,j\) are \(h_0,b_0\), that of \(z\) is
\(z_0\), and \(k,l,g,s\in\mathfrak n^2\). These are assertions
about images of rows. The trace-ring cotangent calculation applies
before the quotient, then passes to it.

Choose a matrix \(R\) of order three lifting a residual element of
order three, by raising a lift to an appropriate power of two in the
finite image. It comes from the quadratic subgroup and has trivial
genus degree, taking the power even before projecting. Its trace is 1
by \(R^2+R+1=0\) and determinant one. Set
\[
       v=\operatorname{tr}(FR),\qquad w=v+1,\qquad E=T_2+v .
\]
Both \(v,T_2\) are odd. Indeed traces in a given genus degree are
homogeneous by Chebotarev in the joint finite representation and
character quotient, and both traces here have degrees in the line
of \(c\) before projection. We have \(w\equiv z\bmod\mathfrak n^2\).

In the cyclic target over \(\mathbb F_4\) put \(x=c-1\).
There \(F,R\) commute, \(F\) has trace \(c+c^{-1}\), and \(H\)
vanishes. This follows by [trace comparison with the induced
representation](HECKE_SLICE_PROFILES.md#the-kernel-of-the-dihedral-quotient)
using the perfect matrix trace pairing. More explicitly the group
matrices in the two representations correspond under the algebra
isomorphism given by matching four residual basis matrices. Traces
of products and triple products give the coordinates and the
multiplication constants. The order-three element has eigenvalues
\(\zeta,\zeta^2\), so \(\theta(v)=\zeta c+\zeta^2 c^{-1}\) up to
interchanging them. Thus \(\theta(w)\equiv x\bmod x^2\). Powers
through \(m-1\) give a basis of the descended target by scalar extension.

Take \(a,b\) lifting the remaining two level rows and killing their
images in the dihedral quotient by subtracting combinations of
\(w^2,\ldots,w^{m-1}\), possible since \(\theta(u)=\theta(v_0)=x^n\).
For instance start with \(u,v_0\) themselves. The row bound gives
\(\mathfrak n=(w,a,b)\). For \(J=(a,b)\subset C'\) we have
\[
  u+a=w^n r+P_1,\qquad v_0+b=w^n r'+P_2,
  \qquad r,r'\in1+\mathfrak n,\quad P_i\in\mathfrak nJ .
\]
Indeed our specific subtractions have leading coefficient 1 at
degree \(n\), and one may take \(P_i=0\) for these choices.
Squaring the first equation gives \(w^m\in J^2\). Thus
\(C'/J\) has length at most \(m\), forcing equality and
\(J=\ker(\theta|_{C'})\). In particular \(\partial J\subset J\).
Moreover \(J\cap\mathfrak n^2=\mathfrak nJ\), by reducing the
pure polynomial in \(w\) modulo \(w^m\). Consequently \(J=(h,j)\)
by Nakayama and \(k\in\mathfrak nJ\).

**Annihilate the kernel.** In the cyclic target the entries off the
diagonal of \(R\) have residue 1. Commuting \(F\) with \(R\)
there shows that the images of \(l,g\) are the corresponding
off-diagonal entries of \(R\) times \(c+c^{-1}\), since
\(\operatorname{tr}R=1\). This gives
\(l,g\equiv w^2\bmod(\mathfrak nJ+\mathfrak n^3)\).
Also \((1+z)s=z^2+lg\), so \(s\equiv w^2\bmod\mathfrak n^3\).

For clarity we give the ideal argument since it is important that
the exponent in this bound stays **two** as \(m\) grows. With
\(e=T_2+1+z\), the ordinary identities
\(H(F-1)=(T_2+1)H\), \(HF+FH=sH\) give
\[
 eh=kg,\quad ej=hg,\quad hl=(e+s)k,\quad jl+kg=sh .
\]
Hence \(eJ,EJ\subset\mathfrak n^2J\) and \(hl\in\mathfrak n^3J\).
Replacing \(l\) first in \(hl\) and then in \(jl\) gives
\[
 w^2J\subset\mathfrak nJ^2+\mathfrak n^3J
      \subset\mathfrak nJ^2+\mathfrak n(w^2J).
\]
By Nakayama \(w^2J\subset\mathfrak nJ^2\), whence also
\(EJ\subset\mathfrak nJ^2\). Now \(I=w^2J+EJ\) is a
\(\partial\)-stable ideal of \(C'\) since \(\partial E=E\).
For \(wq_0+q_1\in I\) with \(q_0\in J^2,q_1\in J^3\),
differentiate modulo \(\mathfrak nJ^2\). As
\(\partial w=1+w\), this gives \(q_0\in\mathfrak nJ^2\).
Consequently \(I\subset w^2J^2+J^3\subset JI+J^3\), giving
\(I\subset J^3\). The two square-zero comparisons now give
\[
 J^3=(a^2,b^2)J\subset w^m J+\mathfrak n^2 J^3
 \subset\mathfrak n^2 J^3,
\]
because \(m\ge4\). It follows that
\[
 J^3=w^2J=EJ=0,\qquad w^{m+2}=0,\qquad a^2=b^2=w^m .
\]
For the last equalities use \(\mathfrak n^2J^2=w^m\mathfrak n^2=0\).
The ideal \(J\) is now a full ideal of \(A'\), with \(A'/J\)
exactly the free quadratic dihedral quotient. Indeed the ordinary
equation gives rank at most two over \(C'/J\) and \(1,Y\) are free
in the target.

**An exact equation for Frobenius.** Diagonalise \(R\) over
\(\mathbb F_4\), using its two distinct constant eigenvalues.
Both off-diagonal entries of \(F\) are in \(J\) by commutation
modulo \(J\), and in \(\mathfrak n^2\) by its scalar first order.
Thus their product lies in \(\mathfrak n^2J^2=0\). Its diagonal
entries \(d_1,d_2\) satisfy \(d_1d_2=1\). From
\(s=d_1+d_2,\ v=\zeta d_1+\zeta^2 d_2\) we obtain over \(\mathbb F_2\)
\[
                     v^2+vs+s^2=1 .
\]
This choice of the trace \(v\) avoids a separate expansion at each
new class-group order. Set
\[
 W=s/v,\quad Z=1+T_2/v,\quad X=1+1/v .
\]
The first two are invariant. The equations give
\(X^2=W+W^2,\ Z^2=WZ+W^2\). In particular \(W\) is a polynomial
in \(X^2\), by iterating \(W=X^2+W^2\) until the last power vanishes.
It follows that \(WJ=ZJ=0\) and \(W^n=X^m=w^m\).

Replace \(a,b\) by invariant lifts in \(J\). For \(a=a_0+a_1\)
in even and odd parts take \(a_0+a_1/v\). This changes \(a\)
by an element of \(wJ\) and preserves its square. Likewise for \(b\).
They still generate \(J\), and \(C'\) is generated by \(w,a,b\)
by the cotangent bound. Let \(K=J\cap B\). The span of \(a,b,q,p\)
is \(K\), since \(J^3=w^2J=0\) and \(1,v\) give the two degrees.
More explicitly, \(J\) is spanned by these four elements and their
products with \(v\), and the latter are odd. Modulo \(K\), the invariant
algebra has basis \(W^j,W^jZ\) for \(0\le j<n\). In fact their
independence follows from the orders \(2j\) in \(x\) and the free
\(Y\)-coefficient, and each degree has dimension \(m\) modulo \(J\).
This quotient has socle dimension one by the displayed basis, or by
its two monic complete intersection equations.

**Where completeness enters.** The socle of \(B\) maps to that
one-dimensional socle. Inside \(K\) it is
\(\operatorname{Ann}_K(K)\), since \(W,Z\) kill \(K\).
The lower bound \(t(B)=2M-1\ge3\) from the twist theorem uses
[Wiese, Corollaries 4.2 and 4.4](https://arxiv.org/pdf/math/0612318),
including the weight-one form and scalar Frobenius hypotheses.
Hence \(\dim\operatorname{Ann}_K(K)\ge2\).
If \(K/K^2\) had dimension at most one then \(K\) would be generated
as a nilpotent algebra by at most one element, giving annihilator
dimension at most one. Thus \(a,b\) are independent modulo \(K^2\).
If \(K^2=0\) its annihilator has dimension two. If \(K^2\) has
dimension two, multiplication by \(a\) already detects both linear
coefficients and the annihilator is \(K^2\). In dimension one the
pairing on \(K/K^2\) has matrix
\[
                    \begin{pmatrix}q&p\\p&q\end{pmatrix}.
\]
It must be singular, so \(q=p\ne0\). Its radical is then a line.
This exhausts the possibilities and gives \(t(B)=3\) throughout.
The displayed relations span at most the \(m\) quotient words,
\(a,b\) and the \(i\) independent products just proved. Thus they
are complete for \(B\), and \(1,X\) are free over \(B\) by the
grading. This proves the claimed presentations.

**Powers and lengths.** To see the filtration explicitly, in \(A'\)
use \(1,X,\ldots,X^{m-1}\) and their products with \(Z\), then
\(a,b\) and their products with \(X\). Include \(X^m,X^{m+1}\) if
\(q\ne0\) and \(ab,Xab\) if \(i=2\). These span by the relations,
and the lengths just proved give independence. Reduction never lowers
total degree in \(X,Z,a,b\). In particular replacing \(Z^2\) uses
\(W=X^2+X^4+\cdots\) and \(X^mZ=0\). This proves the Hilbert formula
after tensoring with \(E_{d-1}\). The variables \(Z,a,b\) have
vanishing \(m\)-th powers, using \(Z^3=W^3\) and \(n\ge2\).
Only \(X\) contributes to the \(m\)-th power of a radical element,
since every product of two radical elements has zero \(m\)-th power.
Its twist direction spans the complement of \(L\). This proves the
claims on \(V_f,V_{f+1}\), and smaller powers follow from the
dihedral quotient and the square-zero coordinates.

For the maximum rank in \(B\) the type bound is \(m+i\).
If \(i=0\), use the quotient by \(K\). If \(i=2\), take the
functional extracting \(W^{n-1}Z\) and \(p\) with coefficient 1 on
each, zero on the other basis elements. On the quotient words the
pairing is the complete intersection pairing since it ignores \(q\).
The pair \(a,b\) contributes an orthogonal nonsingular plane. If
\(i=1\), extract \(q\). On \(1,W,\ldots,W^n\) and on
\(Z,WZ,\ldots,W^{n-2}Z\) this gives orthogonal reverse identity
matrices, and \(a\) contributes one more rank. Thus all three maxima
are attained over \(\mathbb F_2\). Apply the [length theorem](HECKE_GENUS_AND_SLICES.md#lengths-of-quotients-under-a-free-extension)
to \(A/B\) of rank \(2^d\). ∎

## Which presentation occurs

**Theorem (Completeness with one cyclic factor).**
Under the three field tests above, \(i=2\) always. Thus the displayed
presentation requires no additional relations,
\[
 \dim A=2^d(m+4),\qquad \max\operatorname{rank}=2^d(m+2).
\]
Every direction outside the elementary subspace \(L\) first admits
a lift killed by a power of two at \(2m\). In fact every radical lift
of such a direction has nonzero \(m\)-th power and zero \(2m\)-th
power. No hypothesis on any measured Hecke dimension or on a
theta-series witness is needed.

*Proof.* Take the \(d-1\) level primes used to form \(A'\), together
with the first of the two remaining primes, whose shift in \(A'\)
is \(u\). These generate an order-\(2^d\) subgroup of the
Atkin–Lehner group missing the Fricke involution. By the
[freeness theorem](HECKE_ATKIN_LEHNER_FREENESS.md#freeness-and-sign-multiplicities),
taking coinvariants gives
\[
           \dim A'/(u)=2^{-d}\dim A=m+2+i.
\]

We show that this quotient still has at least \(m+4\) dimensions.
Use the invariant lifts in the presentation. Since \(a\) lifts
the level row of \(u\), in \(C'\) one has
\[
       u=a+X^n R+P_1,\qquad P_1\in\mathfrak n J .
\]
Indeed \(w=X/(1+X)\), and the replacement by invariant lifts
changed the generators by elements of \(wJ\). Here \(C'\) is
generated by \(X,a,b\), \(\mathfrak n=(X,a,b)\), \(J=(a,b)\).
In particular, for suitable polynomials in these three variables
one can write
\[
       u=a(1+F)+bG+X^n R,\qquad F,G\in\mathfrak n .
\]

First quotient \(A'\) by \(X^{n+2}\) and \(X^n Z\), so
\(q=X^m=0\) since \(n\ge2\). Also set \(ab=0\). In this quotient
\(J^2=0\), \(X^2J=ZJ=0\). Thus the equation \(u=0\) reduces to
\[
          a(1+\alpha X)=\beta Xb+X^n R(X,0,0),
                     \qquad \alpha,\beta\in\mathbb F_2 .
\]
Eliminate \(a\). The right side divided by \(1+\alpha X\) is
annihilated by \(X^2,Z,b\) and its square is zero. Hence the
elimination imposes no further relation. We have constructed a
quotient of \(A'/(u)\) with basis
\[
  1,X,\ldots,X^{n+1},\qquad Z,XZ,\ldots,X^{n-1}Z,\qquad b,Xb .
\]
To see independence, start with the monic \(Z\)-equation over
\(\mathbb F_2[X]/X^{n+2}\), where \(W=X^2+X^4+\cdots\).
The multiples of \(X^nZ\) span just \(X^nZ,X^{n+1}Z\), since
\(X^n Z^2=0\). Adjoin the square-zero module
\(\mathbb F_2[X]b/(X^2b)\) with \(Z\) acting by zero. This is
exactly the remaining presentation, including \(W^{n+1}=W^nZ=0\).
Its length is \(2n+4=m+4\). Comparing with \(m+2+i\) forces
\(i=2\), as claimed. ∎

This resolves the independence problem uniformly. In the invariant
kernel the products \(a^2=b^2\) and \(ab\) are independent. In
\(A'\) the two socle classes \(X^{m+1}\) and \(Xab\) are independent
by freeness on \(1,X\) over \(B\). For \(m=4\) this gives the two
products in the earlier kernel test, in the coordinates of the
presentation theorem.

## The field tests and a reconstruction at 38519

The [checker](hecke-slice-profiles/replay/check_one_cyclic_factor.py)
certifies these fields with PARI/GP, including the projection of
the class above 2, the unit residues, and all level rows. The
quadratic class groups are given by invariant factors. The middle
example tests the removal of one elementary direction.

| \(N\) | Cubic polynomial | \(h(K_3)\) | Quadratic class group | Length | Maximum rank | First power outside \(L\) |
|---:|---|---:|---|---:|---:|---:|
| 12599 | \(x^3+23x-8\) | 1 | \(144\) | 40 | 36 | 32 |
| 23991 | \(x^3-x^2+28x+96\) | 13 | \(48,2\) | 80 | 72 | 32 |
| 38519 | \(x^3-x^2+18x+64\) | 7 | \(288\) | 72 | 68 | 64 |

**Theorem (Full arithmetic reconstruction at 38519).**
At \(N=13\cdot2963\) the last row of the presentation theorem
applies, with \(d=1,m=32,n=16,i=2\). The block has length 72,
type 3, multiplicity 2 and maximum slice rank 68. Its Hilbert function
is \(1,4,5,3\), then 29 entries equal to 2, then 1. In particular
\(V_5=0,\ V_6=G\).

*Proof.* The [frozen prediction](hecke-slice-profiles/data/pilot/prediction_38519.json)
chose the largest case by analogy with 5447 and 8759. The completeness
theorem now implies this choice. We give the separate finite witness
argument using only the three-case bound. In the basis
\((-1,-9x^2-5x+41,2963,13)\) the rows at \(2963,13\) are
\(1110,0100\). The odd rows are as follows.

| Prime | Degree used | Row | Shifted trace |
|---:|---:|---|---|
| 3 | 3 | \(1110\) | \(a'=T_3+1\) |
| 5 | 3 | \(0011\) | \(w'=T_5+1\) |
| 37 | 2 | \(0100\) | \(b'=T_{37}\) |

In the trace ring \(w',a',b'\) agree with \(w,a,b\) modulo
\(\mathfrak n^2\). Also \(b'\in J\) since 37 is inert in the
quadratic field. Consequently
\[
   (w')^{33}=w^{33}=Xq,\qquad w'a'b'=wab=Xp .
\]
Indeed \(\mathfrak n^{34}=0\), \(\mathfrak n^2J^2=0\),
\(w\mathfrak n^2J=0\) and \(b'+b\in\mathfrak nJ\). Finally
\(X=w/(1+w)\) agrees with \(w\) on \(J\).
Independence of these two images forces \(i=2\).

**An arithmetic certificate.** Let \(F_0\) be the normalised mod 2
weight-two eigenform from the cubic theta character as in the
[norm-count construction](HECKE_SLICE_PROFILES.md#an-arithmetic-lower-bound-from-norm-counts).
The cyclic class group has a unique pair of inverse cubic characters,
and the splitting field supplies such a character by the discriminant
and splitting conditions. Its theta reduction gives \(F_0\) by the
weight-two construction there. The cubic power basis has index two.
Thus at good odd primes the coefficient is 1 precisely for no root
modulo the prime. At \(2,13,2963\) it is 1. This specifies the target
by the weight-two recursions.

Use the same quaternary form as at 5447 with parameters
\((p_*,q_*,m_*,h)=(13,2963,2,1)\) in the notation of that construction.
Explicitly take the lattice with rows
\((4,0,0,0),(0,4,0,0),(2,2,2,0),(2,1,0,1)\)
and norm \((a_0^2+2b_0^2+13c_0^2+26d_0^2)/16\).
Use \(t=400\), a root of \(-2\bmod2963\). For each \(k=2,3\)
and projective line \(D\) over \(\mathbb F_{2963}\) impose
\[
 (-k,1)
 \begin{pmatrix}a_0+tb_0&-13(c_0+td_0)\\c_0-td_0&a_0-tb_0\end{pmatrix}
 D=0\pmod{2963}.
\]
The two left rows are important. The first alone did not give the
two target columns in the search. With both, the checker verifies
every kernel basis, the even Gram and scaled inverse conditions and
determinant \(N^2\). The [even-lattice transformation law, Rouse §2](https://arxiv.org/pdf/1802.03437v1)
gives weight two and trivial character. Apply the squarefree cusp
operation \((T_3-4)/2\) to each theta series. The constant term
calculation and integrality are exactly those in the norm-count proof.
Its integer substitutions for the good operators \(T_3,T_5,T_{37}\)
are checked again at these primes. They transport the matrix on the
right by right multiplication, so the proof by isotropic planes
works for both fixed left rows. This allows powering without increasing
the norm cutoff.

Take \(f_1,f_2\) to be the sums selected by `MASKS`, reading low bits
first in the order \(k=2,3\), with columns \(D=(1,j)^t\) for increasing
\(0\le j<2963\), then \((0,1)^t\) in each group. They can be found
by binary elimination on the two operator images stacked vertically.
Direct enumeration of one sign of every nonzero vector certifies
\[
 \begin{pmatrix}
 (w')^{33}f_1&(w')^{33}f_2\\
 w'a'b'f_1&w'a'b'f_2
 \end{pmatrix}=
 \begin{pmatrix}F_0&0\\0&F_0\end{pmatrix}
\]
through \(6916=(13+1)(2963+1)/6\), with 1843 odd coefficients in
\(F_0\). All constants vanish. This is the weight-two index bound
of [Sturm's theorem, Stein Theorem 9.18](https://wstein.org/books/modform/modform/newforms.html)
at 2. Hence the identities hold in all degrees. The idempotent for
our full block fixes \(F_0\), so projecting the two cusp forms proves
the required independence. ∎

Run from the repository root with Python 3.12 and PARI/GP 2.15.4.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_one_cyclic_factor.py
```

The checker imports [the integer lattice routines](hecke-slice-profiles/replay/check_arithmetic_lower_bound.py).
The prediction is a record of the choice before this computation.
Its numerical invariants and rows are compared in the checker. The
identification of the relations uses the written proof. No modular
symbols enter the reconstruction. This is an internal calculation,
with no independent replay, formal verification or priority claim.

The [mixed-product theorem at 26855](HECKE_MIXED_PRODUCT.md)
handles the first mixed power for two cyclic factors of order at
least four. The same freeness theorem still computes the length
ratio after killing all but one level shift. At 26855 the
[sextic field calculation](HECKE_MIXED_PRODUCT.md#multiplication-on-the-dihedral-kernel)
gives the complete presentation. A [two-factor theorem](HECKE_TWO_CYCLIC_FACTORS.md)
now covers a family with a direct cyclic factor generated by the
class above 2 and explicit unit hypotheses.
