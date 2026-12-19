# Reconstruction with two cyclic factors

[Paper, §10](../../unpublished/hecke-blocks/main.tex) · [PDF](../../unpublished/hecke-blocks/hecke-blocks.pdf) · [Field checker](hecke-slice-profiles/replay/check_two_factors.py)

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
§5 of the paper. Fixing the two inertia entries kills the unit and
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
in §9 of the paper. Hence
\[
 w^2a=qB ab,\qquad w^2b=q(ab+B b^2),\qquad ZJ=0 .
\]
This action of \(w^2\) has binary rank eight. At 231519 the
small norm calculation gives \(X^2J\subset Y^4J^2\).
The larger finite system for the higher coefficients has not
been run. The two-factor result assumes that the projected class
above 2 generates a direct factor and the indicated unit tests.
It gives no assertion for all class groups of 4-rank two.

Run from the root with Python 3.12 and PARI/GP 2.15.4.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py
```

This is an internal field calculation. The presentation and the
lengths use the written proof. No independent replay, formal
verification or external review is claimed.
