# Reconstruction with two cyclic factors

[Series guide](../../unpublished/hecke-algebras-and-arithmetic-at-2/README.md) · [Volume I, paper 3, §§2–4 and Appendix C](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/products.pdf) · [Field checker](hecke-slice-profiles/replay/check_two_factors.py)

At [26855](HECKE_MIXED_PRODUCT.md#multiplication-on-the-dihedral-kernel)
the first cyclic parameter squared annihilates the dihedral kernel.
At 165783 its action has rank eight. The distinction comes from a
relative norm over the cubic field. We give the field hypotheses,
the general reconstruction and the smaller norm calculation separately.

## Hypotheses and coordinates

Let \(K\) be a cubic field of negative odd squarefree discriminant
\(-N\) with three prime divisors. Suppose 2 splits completely, the
cubic class number is odd and a norm \(-1\) fundamental unit \(\eta\)
has dyadic residues \(1,7,1\) in the chosen order. Suppose
\[
 P=\operatorname{Cl}(\mathbb Q(\sqrt{-N}))[2^\infty]
   =\langle c\rangle\times\langle d\rangle,\qquad
 |c|=m\ge4,\quad |d|=n\ge4
\]
where \(c\) is the projected class above 2. Denote by \(p,r\) the
level primes with projected classes \(c^{m/2},d^{n/2}\). Assume
\(\eta\) is nonsquare at the ramified cubic place at \(p\).
Choose a good odd prime \(\ell\) inert in \(K\) with class \(d\)
up to inversion, possible by Chebotarev in the class group quotient.

Use the [ordinary matrices and field rows](HECKE_SLICE_PROFILES.md)
and [genus grading](HECKE_GENUS_AND_SLICES.md) in the full ordinary
weight-two mod 2 block \(A\). Let \(C\) be the good odd trace algebra,
\(J\) its dihedral kernel, \(\mathfrak n\) its maximal ideal.
Write \(H=\rho(\tau)-I=(\begin{smallmatrix}h&k\\j&h\end{smallmatrix})\)
and \(F=\rho(\sigma)\) for local elements corresponding to \(-1,2\).
Orient a three-cycle lift of order three in the finite image so that
its constant matrix is \(R=(\begin{smallmatrix}1&1\\1&0\end{smallmatrix})\).
Use the normalisation below. Put
\[
 V=\operatorname{tr}(FR),\quad X=1+1/V,\quad Y=T_\ell+1,\quad
 q=Y^2,\quad Z=1+T_2/V,\qquad L=\mathbb F_2[X,Y]/(X^2,Y^n).
\]

## The two layers and the finite reconstruction

**Theorem (Two cyclic factors).**
Under these hypotheses \(JA=J,\ J^3=0\) and
\[
 M=J/J^2=Lh\oplus Lj,\qquad J^2=Lhj\oplus Lj^2
\]
freely. The lengths of \(C,A\) are \(mn+8n,2mn+8n\) and the
type of \(A\) is three. The following finite linear system and
relations determine both presentations from arithmetic.

*Proof.* The [dihedral quotient](HECKE_SLICE_PROFILES.md#the-dihedral-quotient)
gives \(C/J=\mathbb F_2[X,Y]/(X^m,Y^n)\) by the traces on the two
cyclic factors. The elements \(b_p=U_p+(1+X)^{m/2}\) and
\(b_r=U_r+(1+Y)^{n/2}\) are in \(J\), so \(X^m,Y^n\in J^2\).
The rows of \(h,j\) span the annihilator of the two positive genus
directions, distinguished by \(X,Y\). Thus \(\mathfrak n=(X,Y,h,j)\).
Pure parameter words in the kernel belong to \((X^m,Y^n)\), giving
\(J=(h,j)\) by Nakayama and \(J\cap\mathfrak n^2=\mathfrak nJ\).

As in the [ordered equations at 26855](HECKE_MIXED_PRODUCT.md#the-equality-from-the-ordinary-equations),
\(k\in\mathfrak nJ\) and the off-diagonal entries and trace of
\(F\) are \(X^2\) times units modulo \(\mathfrak nJ\).
Thus \(X^2J\subset\mathfrak nJ^2,\ T_2J\subset J\) and
\(X^4J\subset\mathfrak n^2J^3\). The level row gives
\(b_p=j+\sigma_p h\bmod\mathfrak nJ\), where
\(\sigma_v=[v\equiv3\bmod4]\), by the nonsquare hypothesis and
\(P[2]\subset P^2\). Hence \(h^2=kj\in\mathfrak nJ^2\),
\(j^2\in X^m+\mathfrak nJ^2\), forcing
\(J^3=(h^2,j^2)J=0\) by Nakayama. In particular \(X^2J^2=Y^nJ=0\).

The [two-sign section](HECKE_MIXED_PRODUCT.md#nonvanishing-by-two-level-signs)
applies because the full dihedral quotient has a free basis of
coset representatives times \(1,T_2\) over the sign ring at \(p,r\).
Therefore [sign freeness](HECKE_ATKIN_LEHNER_FREENESS.md) gives
freeness of \(J\). For \(u=U_p+1\) the inclusions
\(uJ\subset J^2\subset\ker(u|_J)=uJ\) hold even at \(m=4\).
The second sign shift acts on \(J^2\) by \(Y^{n/2}\). Its free
action over the dual numbers restricts to the invariant component,
a direct summand. In a Jordan block of length \(b\le n/2\) for
\(q\), the rank of \(q^{n/4}\) is \(\max(0,b-n/4)\). Equality
with half the length forces \(b=n/2\). Thus the invariant
component is free over \(\mathbb F_2[q]/q^{n/2}\). Multiplication
by the four graded units \(1,1+X,1+Y,(1+X)(1+Y)\) gives freeness
over \(L\) on the whole layer. The generators \(hj,j^2\) and the
socle argument at 26855 force rank two and type three. The first
layer is isomorphic by \(u\). This gives both lengths.

### Uniqueness of the arithmetic lift

The section using \(X,Y\) identifies \(C/(X^2,J^2)=L\oplus M\)
with square-zero kernel. For complex conjugation \(D_c\) write
\(a_0=\operatorname{tr}(RD_c)\), \(D_*=(D_c+a_0 I)/(1+a_0)\).
This is an involution exchanging the eigenlines of \(R\).
The basis \(I,R,D_*,RD_*\) has constant multiplication table
and normalises \(R,D_*\) to the residual pair. All entries of a
group matrix have its genus degree by the trace pairing.

Start with the known induced model \(\rho_0\) over \(L\) in this
basis. Solve for \((1+\phi)\rho_0\), with \(\phi\) a trace-zero
adjoint cocycle valued in \(M\). Fix \(R,D_*\), the traces on
\(\sigma R,\operatorname{Frob}_\ell\) to \(1/(1+X),1+Y\), and
the upper left and lower left inertia differences to \(h,j\).
Require unramifiedness outside \(2N\), trivial wild inertia and
trivial inertia squares at level primes, and unit Kummer classes on all
binary coefficients at 2. The last condition holds by the finite
flat argument after unramified quadratic base change killing the
scalar at 2. These linear equations are consistent by the Hecke
representation. Over the field cut out by \(\rho_0\) the cocycle
is additive, so adjoining square roots of all classes with even
valuations outside \(2N\) gives a sufficient finite Galois group.

At the first nonzero \((X,Y)\)-layer of a difference of solutions,
each binary coordinate gives a residual cocycle. The inertia squares
and unit condition put its cubic square class in the allowed classes of
Volume I, paper 1, §3. Fixing the two inertia entries kills the unit and
sign rows. Only the positive genus divisors remain modulo the
discriminant, and the two trace readings kill these independently.
The resulting matrix coboundary is zero since any infinitesimal
conjugation preserving \(R,D_*\) is scalar. This proves uniqueness.

### Relations returned by the lift

Read \(k,b_p,b_r\) in \(M\) using inertia coinvariants for the
level scalars. Products in the layers follow from \(h^2=kj\).
Set \(W=\operatorname{tr}(F)/V\) and \(D_F=F/V-I-WR^2\) in
the full trace ring. It vanishes modulo \(J\). Read its upper
and lower off-diagonal entries \(l_*,g_*\) in \(M\). In the
eigenbasis of \(R\) their counterparts have product
\(\Delta_F\in J^2\). The determinant gives
\(W=\Delta_F+\sum_{i\ge1}X^{2^i}\), stopping before exponent
\(m+2\). In particular \(W\) acts by \(X^2\) on \(J\).
For \(P_0,E_0\) the actions of \(X^2,(T_2+F_{11})/V\), solve
\[
\begin{aligned}
 E_0(h)&=P_0(k)+k g_*, & E_0(j)&=P_0(h)+h g_*,\\
 P_0(h)+h l_*&=E_0(k)+P_0(k),&
 P_0(j)+j l_*+P_0(k)+kg_*&=P_0(h).
\end{aligned}
\]
These are the ordered ordinary equations. The system is invertible
modulo the maximal ideal since \(k\) vanishes there, hence over
\(L\). The action of \(Z\) is \(Z_0(v)=E_0(v)+(l_*+g_*)v\).

In \(C\) use \(X,Y,h,j\) with \(J=(h,j)\),
\(J^3=X^2J^2=Y^nJ=0,\ h^2=kj,\ X^m=b_p^2,\ Y^n=b_r^2\)
and the two columns of \(P_0\) for \(X^2h,X^2j\). In \(A\)
add \(Z\), its columns \(Z_0\), \(ZJ^2=0\) and
\(Z^2=WZ+W+X^2\). These relations bound the two layers by
\(8n\) dimensions together and the quotient by \(mn,2mn\),
respectively. The lengths prove completeness. ∎

## The first coefficient by a relative norm

Let \(F_0\) be the real quadratic genus field for the character
\(\chi(c)=0,\chi(d)=1\) and put \(K'=KF_0\). At the three places
above one fixed dyadic place of \(F_0\), read the unit bits
\(\varepsilon_i=[u_i\equiv3\bmod4]\) and
\(\gamma_i=[u_i\equiv3,5\bmod8]\).

**Theorem (Relative norm formula).**
There exists a class \(\delta\) in \(K'^\times/K'^{\times2}\)
with even finite valuations and relative norm \([-\eta]\) to \(K\).
The three bits
\[
  \kappa=\varepsilon_1+\varepsilon_3,\quad
  \alpha=\gamma_1+\gamma_3,\quad \beta=\gamma_2+\gamma_3
\]
are independent of the choice of class and of dyadic place of
\(F_0\). Modulo \(Y^4\) on the two layers in the displayed bases,
\[
 h^2=\kappa qj^2,\quad [X^2]=\alpha q B_0,\quad
 [Z]=(\alpha+\beta)qB_0,\qquad
 B_0=\begin{pmatrix}1&1\\0&1\end{pmatrix}.
\]
For \(n=4\) these give the entire actions, \(\Delta_F=0\) and
\[
 b_v^2=(\epsilon_v+\lambda_v q)j^2,\qquad
 \lambda_v=\sigma_v\kappa+(\epsilon_v+\sigma_v)\chi(\tau_v)
 \quad(v=p,r),
\]
where \(\epsilon_v\) tests \(\eta\) for nonsquareness at the
ramified cubic prime over \(v\).

*Proof.* Reduce the system modulo \(Y^4\). Then \(c^2=1\),
\(d^2=1+q\) and over \(G_{F_0}\) the base is a scalar twist of
the residual representation. The cocycle is invariant for the
genus grading by homogeneity of both matrices. Its coefficients
on \(h,j,qh,qj\) give four Kummer classes over \(K'\) by Shapiro,
say \(a_h,a_j,b_h,b_j\) in additive notation. Let \(\Pi\) remove
the scalar component of trace-zero matrices, retaining the two
off-diagonal entries in the eigenbasis of \(R\). In permutation
coordinates this adds the sum to all three entries, hence on
classes adds the pullback of the norm to \(F_0\).

For \(\iota\) the involution of \(K'/K\), one has
\((1+\iota)b_u=\Pi a_u\) for \(u=h,j\). Indeed outside
\(G_{F_0}\) the two class factors have ratio \(1+q\), so the
adjoint action differs from the residual action by \(1+q\Pi\).
Conjugation by a lift of \(\iota\) in \(G_K\) with the full
action fixes the restricted cocycle class by the cocycle identity.
Using the residual action instead therefore acts by \(1+q\Pi\),
which squares to one. The Shapiro coordinate fixed by \(G_K\)
then gives the stated identity.

Setting \(X=Y=0\) shows that the two \(a_u\) come from \(K\).
The lower left dyadic inertia entry reads exactly the \(\eta\)
coefficient. The other basis classes are rational, so
\(\Pi a_h,\Pi a_j\) are restrictions of \(0,[-\eta]\).
Consequently the norms to \(K\) of \(\Pi b_h,\Pi b_j\) are
\(0,[-\eta]\) already before restriction. The only possible
ambiguity is the defining class of \(F_0\). It has nonsquare
norm to the rationals, whereas projected classes have square
norm to \(F_0\) and \(-\eta\) has norm one.

The [local parity argument](HECKE_MIXED_PRODUCT.md#arithmetic-in-the-sextic-field)
allows odd valuations only over simple cubic places at level
primes unramified in \(F_0\). Projection preserves this bound
since on the other branch the ramification index is two.
For \(\Pi b_j\), the two parities over a split simple place
agree by the relative norm. At an inert place there is only one
parity. Multiplication by the rational prime corrects either
case and preserves the relative norm class and the three bits.

A class with square relative norm descends from \(K\).
Divide a representative by a square root of its norm to get
\(t\) of norm one, then \(t=v/\iota v\) with \(v=1+t\) unless
\(t=-1\), when a trace-zero element works. Modulo squares this
is a base class. Under the parity bound it can have odd valuations
only at simple level primes of \(K\), since \(K'/K\) is unramified
on the ramified cubic branches. The cubic basis then makes all
three bit differences zero. This applies both to \(\Pi b_h\)
and to the difference of two norm solutions. Changing the dyadic
place adds the bits of \(-\eta\), also invisible.

We conclude \(k=\kappa qj,\ l_*=\alpha qj,\ g_*=\beta qj\)
modulo \(Y^4M\) by evaluating the two local matrices. In the
linear system all unknowns vanish modulo \(q\), so substituting
gives the claimed matrices. For \(n=4\) the product \(\Delta_F\)
vanishes since both entries are in \(qJ+J^2\). The level row of
\(b_v\) is \(\sigma_v h+\epsilon_v j\). Only the \(Y\) coefficient
of its error can affect the square. The [ramified derivative](HECKE_MIXED_PRODUCT.md#the-character-at-41-distinguishes-the-powers)
reads this coefficient as \(\chi(\tau_v)(\epsilon_v+\sigma_v)j\).
Indeed the genus character is trivial on a residual-trivial
Frobenius lift since the ramified class is a square. The difference
of the simple and ramified evaluations kills rational classes and
on \(\eta\) gives \(\sigma_v+\epsilon_v\) by norm \(-1\).
Squaring gives the formula. ∎

## Field examples and limits

| Level | Cubic polynomial | \(m,n\) | \(\ell,p,r\) | \(\kappa,\alpha,\beta\) | \(\dim C,\dim A\) |
|---|---|---|---|---|---|
| 26855 | \(x^3-x^2-30x-80\) | 16,4 | 3,41,131 | 1,0,1 | 96,160 |
| 165783 | \(x^3-x^2-48x-624\) | 4,4 | 31,73,3 | 1,1,1 | 48,64 |
| 231519 | \(x^3-x^2+58x-96\) | 16,8 | 11,337,3 | 1,0,1 | 192,320 |
| 67802599 | \(x^3-x^2+210x-3016\) | 4,4 | 5,113,4027 | 1,0,0 | 48,64 |

In each case \(\chi\) has conductor \(p\). The checker verifies
the hypotheses and supplies a sextic unit. Multiplying its two
dyadic triples gives \(7,1,7\), detecting the norm uniquely since
\(-1,\eta\) have independent cubic unit residues.

At 165783 take \(w=T_{71}+1,\ Y=T_{31}+1,\ a=U_3+T_{31}^2\),
\(b=U_{73}+T_{71}^2,\ B=(1+w)(1+Y)\). The class at 71 is
\(c^{\pm1}\), so \(w-X\in(X^2,J)\). For the characters at 757
and 73 the degrees of \(1+w,1+Y\) are \((1,0),(1,1)\).
The derivative at 73 and the other trivial local characters give
\(a=h,\ b=Bj\) modulo \(qM\) by the four genus components, as
in Volume I, paper 3, §3.3.1. Hence
\[
 w^2a=qB ab,\qquad w^2b=q(ab+B b^2),\qquad ZJ=0 .
\]
Here \(B\) is a unit. The matrix at 165783 is
\(Y^2\left(\begin{smallmatrix}B&1\\0&B\end{smallmatrix}\right)\),
so its image is exactly \(Y^2L^2\) of dimension eight. At 26855
the image is zero. The two examples have equal layer dimensions
and different class groups. At 231519 the first norm gives
**zero modulo \(Y^4\)**, meaning \(X^2J\subset Y^4J^2\).
The exact result at that level needs the calculation below.

## Lifting the zero at 231519

**Theorem (A lift through degree seven).**
For the third field above, with \(Y=T_{11}+1,\ q=Y^2\),
\(X^2J=0\) in the full block. The coefficients in degrees
4 through 7 all vanish. The finite system and a further norm
calculation give the same answer. After scalar projection the
normalised local readings in fixed coordinates are independent
of both norm choices.

*Proof.* See [Theorem I.3.C.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/reciprocity.tex)
for the full argument and the [exact unit inputs and both calculations](hecke-slice-profiles/replay/check_lift_231519.py).
Put \(S=\mathbb F_2[q]/q^4\) and
\[
 F_0=\mathbb Q(\sqrt{337}),\quad K'=KF_0,\quad
 F_1=\mathbb Q(z),\quad z^2=849+48\sqrt{337},\quad E=KF_1.
\]
The norm of the radicand is \(-687\cdot9^2\).
[Stevenhagen, Lemma 5.1(1)](https://arxiv.org/pdf/1806.06250)
gives the dihedral closure, cyclic of order four over the
imaginary quadratic field. The discriminant of \(F_1\) is
\(-687\cdot337^2\). Tame inertia acts by a transposition at 3 and
229 and by two transpositions at 337. At 337 it exchanges the two
pairs since \(F_0\) ramifies, excluding the central half-turn.
These are all reflections, so the cyclic extension is unramified.
The four dyadic roots show it kills \(c\), identifying the quotient
of \(\langle d\rangle\) of order four up to inversion.

### Solving the relevant part of the finite system

Project off scalars in the two cocycles on \(h,j\). The projected
adjoint plane over \(S\) identifies over the binary field with the
residual plane tensored with the four vertices. For the shift
\(U\) of the vertices and \(R_*(x,y)=(x+y,x)\), multiplication by
\(q\) is
\[
 Q=1+R_* U+R_*^{-1}U^{-1},\qquad Q^2=1+U^2 .
\]
Indeed in the eigenbasis of \(R\) send a vector at vertex \(i\)
to \((v_+t^i,v_-t^{-i})\) with \(t=d^2\). The ratio of class
characters gives the shift and complex conjugation reverses it.
Use \(q=1+\zeta^2t+\zeta t^{-1}\). This identifies \(S^2\) by
putting constant vectors at vertex zero and applying \(Q\).

For projected classes satisfying the local conditions, the lower
left inertia reading injects into \(S\). Modulo \(q\) only the
projected unit class \([-\eta]\) survives the cubic row bound,
detected by that reading. A class with zero reading can therefore
be represented by a cocycle divisible by \(q\), by subtracting
a lifted coboundary. Divide by \(q\) and repeat, using triviality
of the dyadic action and the level inertia squares on the module
to preserve the conditions. Thus the \(h\) class is zero and
the \(j\) class has lower reading one.

By Shapiro, an everywhere even finite valuation class of \(E\)
gives a permitted projected class. The three letters and four
vertices index its twelve embeddings. Level inertia squares
fix all of them and give zero on the unramified local characters
at odd places. The three dyadic letters are ordered \(46,112,99\)
modulo 256. At each vertex apply
\((b_1,b_2,b_3)\mapsto(b_1+b_3,b_2+b_3)\) to the inertia and
Frobenius bits. Write \(e=(a,b), f=(l,g)\) in \(S^2\) for the
resulting two four-tuples. Here \(a,b\) are local coefficients.
The following columns encode a polynomial by its binary mask,
with constant term first in the low bit. A prime sends \(z\) to
\(-z\). The columns headed by roots give triples of residues
modulo 8.

| Unit | 129 | 81 | 383 | 431 | \(a\) | \(b\) | \(l\) | \(g\) |
|---|---|---|---|---|---|---|---|---|
| \(u\) | 551 | 557 | 133 | 733 | 10 | 3 | 4 | 14 |
| \(u'\) | 133 | 733 | 551 | 557 | 2 | 15 | 4 | 6 |
| \(v\) | 531 | 511 | 551 | 317 | 12 | 2 | 8 | 4 |
| \(v'\) | 551 | 317 | 531 | 511 | 12 | 10 | 8 | 4 |

The four lower readings are independent. The unique solution
for the \(j\) class is \(uv\), without a class-number assumption
on \(E\). In the displayed auxiliary order this gives
\[
 k=K_1j,\quad l_*=L_1j,\quad g_*=G_1j,\qquad
 (K_1,L_1,G_1)=(q+q^2,q^2+q^3,q+q^3).
\]
Eliminating \(E_0\) in the ordinary equations yields
\[
 [X^2]=\frac{L_1+K_1G_1}{1+K_1+K_1^2}
       \begin{pmatrix}1+K_1&1\\K_1&1+K_1\end{pmatrix}.
\]
Thus two nonzero contributions cancel in both degrees four and
six. The genus grading excludes odd degrees. The checker solves
the equations for all eight cyclic orders.

### One more norm and the lifting rule

For any first solution \(\delta\), put
\(\widehat\delta=\delta N_{K'/F_0}\delta\) to remove scalars.
Solve \(N_{E/K'}\lambda=\widehat\delta\) in square classes with
even finite valuations. Projection on \(E\) multiplies by the
norm to \(F_1\) and commutes with the relative norm.

The norm of \(u\) gives triples \(573,375\) at the two places
of \(F_0\), multiplying to \(717\). This gives a first solution.
Another one differs by a class of square relative norm descending
from \(K\). Odd valuations downstairs are possible only at the
simple prime above 337 and can be removed by 337, a square in
\(K'\). By the odd cubic class number, after projection the
difference is zero or \([-\eta]\). Both lift. The norm of \(v\)
has triples \(171,717\) and total norm class \([-1]\). After
projection this gives a class of square relative norm with
triples \(717,717\), hence \([-\eta]\) by the same descent.
Thus use the projection of \(u\) or of \(uv\).

For any permitted second solution, summing over the four vertices
reads the total norm. This is reduction modulo \(q\), since \(Q\)
has zero augmentation. Hence \(b\equiv1\bmod q\), and dividing
by \(b\) gives the unique class with lower inertia reading one.
Consequently \((a,l,g)/b\) is fixed in the chosen coordinates,
including when the first solution changes.

The first norm gives \(f+Qe\in q^2 S^2\). Compute
\[
 \det(e,f+Qe)=d_2 q^2+d_3 q^3 .
\]
This is \(b^2(L_1+K_1G_1)=L_1+K_1G_1\) since
\(b^2\equiv1\bmod q^2\). The two new coefficients give
\[
 [X^2]=q^2d_2 B_0+
 q^3\left(d_3 B_0+d_2\begin{pmatrix}0&1\\1&0\end{pmatrix}\right).
\]
The first new term needs only the new vector coefficient at
\(q^2\) and \(e\bmod q\). Here the single unit \(u\) gives
\(f+Qe=(01,01,01,01)=Q^3e\). Hence \(d_2=d_3=0\) without
the four-column solve. Cyclic shifts commute with \(Q\) and
reversal replaces it by \(Q+Q^2+Q^3\), preserving the dependence.
This proves the claimed vanishing. ∎

## Reciprocity at 231519

**Theorem (Reciprocity at 231519).**
For the projected \(j\) class with readings
\(e=(a,1)=(K_1,1)\) and \(f=(l,g)=(L_1,G_1)\), the first
norm and one Hilbert reciprocity test imply
\[
  l_2=1,\qquad l_3=a_2+g_2,\qquad L_1=K_1G_1\quad\text{in } S.
\]
Subscripts on \(a,l,g\) read coefficients of \(q\). In particular
\(X^2J=0\) without solving the norm equation in \(E/K'\).

*Proof.* Use the [four-vertex identification](#solving-the-relevant-part-of-the-finite-system)
and injectivity through the definition of the readings, stopping
before the unit table. The existence of the projected class comes
from the actual representation in Corollary I.3.2.2. The proof of the
relative norm formula with the sextic bits \((1,0,1)\) gives
\((a,l,g)\equiv(q,0,q)\bmod q^2\). Thus
\[
 l+ag=(l_2+1)q^2+(l_3+a_2+g_2)q^3 .
\]
Both unknown bits are now affine linear in the readings.

Embed the plane into the three letters by \((x,y)\mapsto(y,x,x+y)\).
Shapiro on the twelve embeddings gives a square class \(\Lambda\)
in \(E\). Its norm to \(F_1\) is square by the zero sum in the
letters. Hence it is positive at the real places, since the
cubic algebra there is \(\mathbb R\times\mathbb C\). Valuations
are even at 2 by the unit condition and away from \(2N\) by
unramifiedness. At each level prime let \(s\) generate tame
inertia. On length-two orbits the character reads the cocycle
on \(s^2\), which is zero. At a fixed vertex the value on \(s\)
is fixed by the cubic transposition since the value on \(s^2\)
is zero. Its exchanged entries agree, so the fixed entry
vanishes by the zero sum. This handles the fixed pairs as well.
Wild inertia is trivial. All these conditions also hold after
multiplying the cocycle by \(q\).

The [argument in Volume I, paper 3, Appendix C](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/reciprocity.tex) uses the single element constructed in [the search below](#solving-for-the-two-rows-at-231519). The following [separate certificate](hecke-slice-profiles/replay/check_reciprocity_231519.py) gives an alternative test of the same two constraints.
The test element \(\omega\) was found by pairing short algebraic
integers with matching valuation parities away from 2 and
screening the resulting rows on the unknown coefficients.
Its integral characteristic polynomial, absolute norm
\(2^{38}3^{14}7^4\), valuations \(2,2,4,6\) above 3 and \(4\)
above 7 (omitting zeroes) certify even valuations away from 2.
Over 2 the four triples of valuations and odd parts modulo 8
in the order \(129,81,383,431\) are
\[
 (246,515),\quad (640,115),\quad (253,171),\quad (510,757).
\]
In particular \(\omega\) cannot serve as the even-valuation
second norm solution.

By [Hilbert reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf)
(Milne, III §4 and V Example 5.4) the dyadic exponents for
\((\Lambda,\omega)\) sum to zero. At \(\omega=2^m u\) the exponent
is \(\varepsilon(\Lambda)\varepsilon(u)+m\gamma(\Lambda)\)
on a local unit representative. In the displayed order this gives
\[
 0=r(e,f)=e_{2,x}+e_{3,x}+f_{2,y}+f_{3,x}+f_{3,y}
          =a_2+b_1+l_1+l_3+g_2,
\]
numbering vertices from zero and writing \(b=1\). For the
last equality expand \(e=\sum_i Q^i((a_i,b_i),0,0,0)\), and
similarly for \(f\). For all eight orders the same expansion
gives, up to \(a_0,l_0,l_1,g_0\),
\[
 r=a_2+b_1+l_3+g_2+A a_1+B g_1+C l_2,\qquad A+B+C=0 .
\]
The checker gives the full table of masks.
The omitted terms vanish for both tests. First
\(0=r(Qe,Qf)=1+l_2\). Then \(a_1=g_1=l_2=1\) gives
\(0=r(e,f)=a_2+l_3+g_2\). The ordered equations now give
\(X^2J=0\) since \(1+a+a^2\) is a unit. ∎

Of the 64 formal readings allowed by the first norm, 16 pass
both tests. This is a count of local possibilities only.
The new input is the global product formula with the displayed
test, verifiable by field arithmetic and local data. The argument
does not determine the individual higher readings.

## Completeness of the reciprocity tests

**Theorem (Completeness of the reciprocity tests).**
Let \(E/F\) be cubic, \([F:\mathbb Q]=t\), with 2 split
completely in \(E\) and cubic algebra \(\mathbb R\times\mathbb C\)
over each real place of \(F\). Use square classes throughout.

* \(\mathcal H\) consists of the classes of square norm to \(F\)
  with even valuations at **all** finite places.
* \(\mathcal T\) consists of all classes with even valuations
  **away from 2** at finite places. No norm or sign restriction
  is needed for these tests.
* \(W\) is the space of formal dyadic unit readings. At each
  of the \(t\) places use two sum-zero triples, one each for
  inertia and Frobenius. Let \(C\) be the image of \(\mathcal H\)
  in this \(4t\)-dimensional space.

In general let \(a\) be the difference of the ordinary class
group 2-ranks of \(E,F\), and \(a_S\) the difference after
inverting 2. Then
\[
  \dim C=t+a-a_S,\qquad
  \{r_\omega:\omega\in\mathcal T\}=C^\perp .
\]
On \(U\subset W\) precisely the functionals killing \(U\cap C\)
can be tested. For the stronger conclusion about 2-units let
\(b:W\to\mathbb F_2^t\) be linear and read only inertia.
Assume the composite
\[
  \mathcal H \xrightarrow{\operatorname{loc}_2} W
             \xrightarrow{b} \mathbb F_2^t
\]
is injective on global square classes.
Then \(\dim C=t\) and the rows of \(\mathcal T\) give exactly
\(C^\perp\subset W^\vee\). Already the 2-units of \(E\) with
square norm, modulo squares, map isomorphically to this annihilator.

*Proof.* The row of \(\omega\) pairs each triple entry
\((e_v,f_v)\) against \((\varepsilon(u_v),m_v\bmod2)\) for
\(\omega_v=2^{m_v}u_v\), then sums. The square norm of the
tested class forces positivity at every real place. Both classes
have even valuations at odd places. Thus Hilbert reciprocity
gives the inclusion, using the same local formula as above.

For the general count restrict tests to the square-norm subgroup
by adding the base norm, which leaves the row unchanged. The source
and test dimensions are \(t+a,3t+a_S\) by halving divisors and the
unit counts below. The zero-row kernel consists of everywhere
unramified classes split at infinity in the norm kernel. Its
dimension is \(a\) by the Hilbert class field theorem. Requiring
splitting at the dyadic places gives the localisation kernel
of dimension \(a_S\), by killing their ideal classes. Norm preserves
these requirements and is split by inclusion. This gives
\(3t+a_S-a\) independent rows, exactly the codimension of \(C\).
Restriction to \(U\) follows by linear extension.

For ordinary units and then for 2-units modulo squares the norm
is split by inclusion, since the degree is odd. The ranks of the
two norm kernels modulo squares are \(t,3t\) by
[Milne, Algebraic Number Theory, Theorem 5.11](https://www.jmilne.org/math/CourseNotes/ANT.pdf).
The difference in archimedean place counts is \(t\). Inverting 2
adds another \(2t\). The roots of unity contribute one bit on
both sides. These unit quotients embed into field square classes
by valuations. The ordinary kernel lies in \(\mathcal H\), so
injectivity gives \(\dim C=\dim\mathcal H=t\).

If an element of the 2-unit kernel has zero row on \(W\), then
each coefficient triple is constant by orthogonality to the
sum-zero plane. Its sum is zero by the norm, so each entry
vanishes. Thus \([\omega]\) belongs to \(\mathcal H\) and
\(b(\operatorname{loc}_2[\omega])=0\). Injectivity of the composite
makes \(\omega\) a global square. Injectivity of \(b|_C\) alone
would leave \(\ker(\operatorname{loc}_2)\) undetected. The \(3t\)
independent test rows exhaust the annihilator of dimension \(4t-t\). ∎

[Dummit and Voight, Theorem 6.1](https://arxiv.org/pdf/1702.00092)
gives maximal isotropy for 2-Selmer signatures. Here we retain
both dyadic unit bits and use tests with possibly odd dyadic
valuations to detect the Frobenius bits. The extra hypothesis
on \(b\) is essential to the dimension argument given here.

### Targeting a linear combination

For known data \(p_0\) write the true reading as \(p=p_0+u\in C\).
If \(u\in U\subset\ker b\), any linear form on \(U\) extends
to a row annihilating \(C\), since \(U\cap C=0\). A certificate
for that form needs only its restriction to \(U\). Its value on
\(p_0\) gives the answer. This is equivalent to working modulo
all rows fixed by the known data.

In coordinates \(W=S^4\), \(S=\mathbb F_2[q]/q^t\), assume
\(qC\subset C\). Take \(p=(a,1,l,g)\), known through \(q^{h-1}\),
with \(h<t\le2h\). Put \(U=q^h(S\times0\times S\times S)\).
For \(D=l+ag\), the difference from \(D(p_0)\) is
\(\lambda(u)=u_l+g(p_0)u_a+a(p_0)u_g\), since \(u_a u_g=0\).
Choose a test restricting to \([q^{t-1}]\lambda\). Then
\[
 [q^{t-1-j}]D(p)=[q^{t-1-j}]D(p_0)+r_\omega(q^j p_0),
 \qquad 0\le j<t-h.
\]
Indeed \(r_\omega(q^j p)=0\) and \(\lambda\) is \(S\)-linear.
For \(2h<t\) the quadratic error can survive. No general
claim about nonlinear constraints or small representatives follows.

### Solving for the two rows at 231519

Here \(F=F_1,\ t=4\). The [projection and injection](#solving-the-relevant-part-of-the-finite-system)
apply because Shapiro identifies the norm kernel with the sum-zero
summand, and even valuations give the required local conditions.
The [fixed-pair argument](#reciprocity-at-231519) gives the converse
and stability under \(q\). These inputs precede any lifted unit table.

The [search](hecke-slice-profiles/replay/synthesize_reciprocity_231519.py)
uses only \(p_0=(q,1,0,q)\). Order the unknowns as
\(a_2,a_3,l_2,l_3,g_2,g_3\). The target corrections to the two
coefficients of \(D(p_0)=q^2\) are the binary rows
\[
 \lambda_2=(0,0,1,0,0,0),\qquad \lambda_3=(1,0,0,1,1,0).
\]
In the reduced integral basis take constant term in \([-2,2]\),
one to four other coefficients in \(\{\pm1\}\) and all others zero,
with first nonconstant coefficient positive. Of 17105 candidates
12 pass the odd valuation test and have nonconstant dyadic
valuation parity on some cubic triple. Only these enter the
dyadic unit calculation. This box was selected after exploring
a larger set of short integers. The example is retrospective.

For each element take the two restricted rows \(r,rQ\). The binary
system has rank six. In search order starting at zero, for vertices
\(129,81,383,431\) elimination gives
\(\lambda_2=r_2+r_3+r_8\) and
\(\lambda_3=r_0+r_1+r_2+r_{10}\). Only then minimise the number
of elements, counting the shift as free. A single element works
in all eight orders. Its PARI/GP 2.15.4 vector is
\((2,0,0,1,0,0,0,1,1,0,-1,0)\).
The [worked example in Volume I, paper 3, Appendix C](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/reciprocity.tex) gives the two restricted rows for the first order of vertices. The checker supplies the exact polynomial in a fixed power basis.
It is integral of absolute norm \(2^{29}3^2\), with valuation
two at one prime over 3 and zero at all other odd primes.

| Starting vertex | Restricted rows | Values on \(p_0\) |
|---|---|---|
| 129 or 383 | \(\lambda_3+\lambda_2,\ \lambda_2\) | \(1,1\) |
| 81 or 431 | \(\lambda_3,\ \lambda_2\) | \(0,1\) |

Thus the corrections are \(1,0\), cancelling both coefficients.
Only the two selected rows need to be evaluated on the known data.
The search never solves for any of the six higher readings.

## The presentation at 231519

**Theorem (Complete presentation at 231519).**
Take the coordinates of [Volume I, paper 3, §4.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/higher-products.tex),
with \(Y=T_{11}+1,\ q=Y^2\) and vertex zero at 129. Put
\(K_1=q+q^3,\ L_1=q^2+q^3,\ G_1=q+q^2\).
Use \(J=(h,j)\). The trace algebra of length 192 on \(X,Y,h,j\)
has defining relations
\[
 J^3=X^2J=Y^8J=0,\qquad h^2=Y^8=K_1j^2,\qquad
 X^{16}=(1+q+q^2+q^3)j^2 .
\]
For the length-320 ordinary block put
\(W=X^2+X^4+X^8+X^{16}+L_1j^2\) and adjoin \(Z\) with
\[
 ZJ^2=0,\quad Zh=K_1hj+L_1j^2,\quad Zj=G_1hj+K_1j^2,\quad
 Z^2=WZ+W+X^2 .
\]

The [power checker](hecke-slice-profiles/replay/check_powers_231519.py)
reuses the two units of the lift checker. The four-vertex calculation
above allowed either orientation to test vanishing. To read individual
coefficients for the named \(Y\), orient by Frobenius at 11 in the
degree-24 splitting field. In the initial lists of cubic letters and
vertices, it cycles both lists forward or both backward. The forward
cubic cycle acts by \(R_*^{-1}\), so the shift in \(Q\) must run
through \(129,431,383,81\). This replaces the earlier auxiliary
variable by \(q+q^2+q^3\). The normalised unit is still \(uv\).

For residual-trivial Frobenius at a level prime \(v\) the scalar
component of the cocycle is \([v\equiv3\bmod4](h+(1+K_1)j)\).
The proof in Theorem I.3.4.4 uses the vanishing of the positive genus
characters on the ramified classes. On the projected plane take
the two differences of the three nonsquare bits of \(uv\)
at each vertex. The determinant \(x^2+xy+y^2\) of the resulting
matrix gives the square of its coinvariant value by the transvection
centraliser. The determinants at 337 and 3 are respectively
\(1+q+q^2+q^3\) and \(1+q^2\) at all twelve choices of prime above
each. At 3 the scalar square adds \(K_1+(1+K_1)^2\) to the second
coefficient. The ordered equations and the length calculation give
the remaining relations and completeness. The reciprocity argument
alone proves the vanishing of the kernel action. The full presentation
also uses the global unit calculation.

## Recovering the dyadic restrictions

**Theorem (Recovering the dyadic restrictions).**
In the setting of [the relative norm](#the-first-coefficient-by-a-relative-norm),
let \(b=[-\eta]\) and take a solution \(\delta\) in \(K'=KF_0\).
In additive square classes put
\[
 u=\delta+\operatorname{res}_{K'/F_0}N_{K'/F_0}\delta,\qquad
 D=K'(\sqrt b,\sqrt u).
\]
Then \(D/K\) is dihedral of order eight and independent of the
solution. Mark \(K'\), the character of \(b\), and the ordered
dyadic places. The restrictions of the remaining character over
one place of \(F_0\), modulo adding \(b\) simultaneously, are
equivalent to \(h^2,X^2h,Zh\) in \(J^2/Y^4J^2\) in the marked bases.

**Proof.** The projection removes classes from \(F_0\).
The norm to \(K\) is \(b\), and the ambiguity from the parity
argument in Theorem I.3.3.3 projects into \(\{0,b\}\). Conjugation
adds the nonzero class \(b\), giving the nontrivial action on the
Klein subgroup. The two triples of \(u\) are
\[
 (i,\kappa,i+\kappa),\qquad(\beta,\alpha,\alpha+\beta).
\]
Only \(i\) changes. Read the coefficients of \(Y^2j^2\) in
\(h^2\) and of \(Y^2hj\) in \(X^2h,Zh\). They give respectively
\(\kappa,\alpha,\alpha+\beta\). Conversely Theorem I.3.3.3 gives
all three products from these bits.

With \(P_0=k[X,Y,Z,h,j]\), \(I=(X^2,Y^n,Z,h,j)\),
\(M=J/J^2\) and \(L=P_0/I\), the boundary on the two layers is
\[
 \operatorname{Tor}_1^{P_0}(L,M)=(I/I^2)\otimes_L M
 \longrightarrow J^2,\qquad [a]\otimes v\longmapsto a\tilde v .
\]
Both layers are killed by \(I\), so this is independent of the lift.
Taking \(a=h,X^2,Z\), \(v=h\) gives the three readings. Compare the
[scalar descent test](HECKE_DYADIC_CLASS.md#limits-of-the-comparison).
This is a connecting map for modules over a polynomial presentation.
No derived automorphic action is assumed.

At 165783 and 67802599 mark \(P=C_4\times C_4\), \(c,d\),
the level classes \(c^2,d^2,c^2d^2\), the residues \(1,3,5\)
of their rational primes, the ramified unit bits \(1,0,1\)
and the dyadic unit triple \(1,7,1\). These marks agree. They
omit the odd class groups. The [field checker](hecke-slice-profiles/replay/check_two_factors.py)
gives distinct triples \(111,100\), hence ranks 8 and 0 for
multiplication by \(X^2\) on the first layer. Choose \(v=71,11\)
respectively. Both primes read \(c^{\pm1}\), so
\((T_v+1)^2(U_r+T_\ell^2)\) is nonzero in the first block and
zero in the second, since the level shift reads \(h\) and
\(X^4J=J^3=0\). See [Theorem I.3.3.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/units.tex).
This distinguishes dyadic data of a marked extension with possible
ramification at 2 and infinity. It does not reconstruct the unramified tower.

## Reproduction and limits

The two-factor result assumes that the projected class above 2
generates a direct factor and the indicated unit tests. It gives
no assertion for all class groups of 4-rank two. At 231519 the projected system and the level-prime calculation give both presentations.

Run from the root with Python 3.12 and PARI/GP 2.15.4.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_reciprocity_231519.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_lift_231519.py
python3 research/arithmetic/hecke-slice-profiles/replay/synthesize_reciprocity_231519.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_powers_231519.py
```

The first and fourth commands verify the field inputs and systematic
test used in Volume I, paper 3, Appendix C. The second gives the separate certificate
above. The third and fifth use the first command's field inputs to
check the projected calculation and the two powers respectively.

The arithmetic calculations and proof review are internal.
The field checks use no Hecke matrices. No independent replay,
formal verification or external review is claimed.
