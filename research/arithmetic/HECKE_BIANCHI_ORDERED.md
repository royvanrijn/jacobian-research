# Ordered traces at Bianchi level 431 and discriminant −31

Write \(F=\mathbb Q(\sqrt{-31})\), \(o=(1+\sqrt{-31})/2\),
\(W=\mathbb Z_2\), \(k=\mathbb F_2\). Use the
[full image and its local tests](HECKE_BIANCHI_MARKS.md#the-full-image-and-the-local-tests).
Thus \(T\) has a distinguished strict class \(\rho\) with cyclotomic
determinant and the specified good traces. Write \(D(g)=\operatorname{tr}\rho(g)\).
The question is whether this class has the remaining spherical trace
at 31, the prescribed local types and the Hecke marks. Let
\(\mathfrak o\) cut out the largest such quotient. Put
\(J_i=2\mathfrak m_T^i T_{\rm tors}\) and use the
[pairing quotients](HECKE_BIANCHI_MARKS.md#six-small-quotients-for-the-integral-test)
\(A_{i,n}\). By the [length-six comparison](HECKE_BIANCHI_SIX.md),
\(\mathfrak o\subseteq J_2\), of length eight.

**Theorem (Ordered traces and the three integral tests).**
The following are equivalent.

1. The marked comparison \(R\to T\) exists.
2. The trace tests (1)–(3) below hold on
   \(A_{1,6},A_{2,5},A_{3,4}\), of lengths \(23,30,16\).
3. There is a marked isomorphism
   \[
                   R/(32\widetilde Y_0^2)\ \simeq\ T
   \]
   respecting the spherical traces. Here the ideal is a binary
   socle line and the first failure of equality is modulo 64.

For a marked map to \(T/J_3\) the corresponding necessary and
sufficient tests on the layer \(J_2/J_3\) are \(A_{1,4},A_{2,3},A_{3,4}\), of lengths \(9,18,16\).
In both lists test both places above two and both above 431.
The fourth test \(A_{4,3}\) of length 18 follows by conjugation.
Three is minimal for separating *arbitrary conjugation-stable ideals*
inside \(J_2\) by cyclic additive characters and their conjugates.

On \(A_{1,4}\) **all** the ordered ordinary trace and product identities
hold at both dyadic places for the actual good-trace class. The ideal
generated in \(T\) by these dyadic identities alone has length at most
seven. On each of the four layer quotients there is no invariant
rank-one direct summand at either dyadic place. Even allowing every
ordered product, the identities miss a separate three-coordinate test
at each place. On the length-nine ring, among the \(128\) global strict
lifts of the given lower class with the right determinant, ramification
support and readings at 31 and 431, exactly two pass the remaining
tests. All \(128\) satisfy the ordered identities.

The count allows variation of the good traces. Identifying the lift
with **the prescribed** good traces remains essential. We do not
establish condition 2. In particular the bound on \(\ell(\mathfrak o)\)
itself remains eight.

## Which ordinary argument transfers

Compare the [Watkins subline argument](HECKE_WATKINS_ADDITIVE.md#modularity-at-the-coefficient-points)
and [Pan, Definition 5.3.2 and Lemma 5.3.3](https://arxiv.org/pdf/1901.07166v2#page=75).
The matrix pairing works integrally. The step recovering a line
from separated eigenvalues at a field point has no such consequence
here. We use no approximation of Bianchi cohomology by the smooth
vectors in the definite calculation.

[Hevesi–McDonald, Theorem 3.6](https://arxiv.org/pdf/2612.01671#page=26)
requires, among other hypotheses on the CM field, level, weight and
maximal ideal, \(2[F_v^+:\mathbb Q_p]<[F^+:\mathbb Q]\) for every
\(v\mid p\). Here this would read \(2<1\). See also
[Remark 1.2](https://arxiv.org/pdf/2612.01671#page=3).
The conclusion there gives integral factorisation through a torsion
semistable quotient for a range of weights. The tests here include
an individual unramified unit and its order in the local representation.
We use neither that factorisation nor an extension of it to \(F\).

## The integral trace tests

Choose \(g_0=1,g_1,g_2,g_3\) globally with residual matrices
\(I,I+E_{12},I+E_{21},(I+E_{12})(I+E_{21})\). These exist by
the residual \(S_3\) image. Over any of our quotients the four
matrices form a basis, since they do so modulo the maximal ideal.
Write \([B]_i=\operatorname{tr}(B\rho(g_i))\). This pairing detects
every matrix by the matrix units, including in characteristic two.

Use the local generators and arithmetic Frobenius conventions of the
[linear corrections](HECKE_BIANCHI_MARKS.md#linear-corrections-for-every-small-step).
At 31 use a tame generator \(\tau\) of the pro-two part and a Frobenius
\(\Phi\) fixing a square root of \(2o-1\). At each level prime use
\(N=\rho(\tau)-I\) and the prescribed quotient sign \(u\). Test
\[
 \begin{array}{ll}
 31 & D(\tau g_i)=D(g_i),\qquad D(\Phi)=T_{(31,16)},\\
 431& D(\tau)=2,\qquad
       [\,\operatorname{adj}(N)(\rho(\Phi)-uI)\,]_i=0
 \end{array}\qquad (0\le i\le3).                              \tag{1}
\]
Indeed at 431 the trace condition gives \(N^2=0\) and
\(\operatorname{adj}(N)=-N\). The basis \((Ny,y)\) from the
residual transvection makes \(\ker N=\operatorname{im} N\) a
summand, giving exactly the coinvariant condition. At 31 the
four traces give trivial inertia.

At a dyadic place let \(\tau,\Phi\) lie over \(-1,2\), with
cyclotomic values \(-1,1\). Write \(\beta\) for the specified
ordinary unit, \(\psi\) for the unramified character with
\(\psi(\Phi)=\beta\), \(a=\chi_{\rm cyc}\psi^{-1}\), \(b=\psi\),
\(H=\rho(\tau)-I,\ J=\rho(\Phi)-\beta I\). Test
\[
 D(\tau)=0,\qquad D(\Phi)=\beta+\beta^{-1},\qquad
 [\,\operatorname{adj}(H)J\,]_i=0\quad(0\le i\le3).             \tag{2}
\]
There is a choice of \(\sigma_*\) over 5, fixed independently
of the quotient, for which the rest of the test is
\[
        D(\sigma_*g_i)+2D(\tau g_i)-3D(g_i)=0
                         \qquad(1\le i\le3).                   \tag{3}
\]
All the adjugates can be expanded by
\(\operatorname{adj}(B)=\operatorname{tr}(B)I-B\).
In particular, after the scalar trace tests the mixed part of (2)
is the case \(g=\tau,h=\Phi\) of the ordinary four traces
\[
 D(ghg_i)-b(h)D(gg_i)-a(g)D(hg_i)+a(g)b(h)D(g_i)=0.            \tag{4}
\]
By the pairing, (4) for all \(i\) says exactly
\((\rho(g)-a(g)I)(\rho(h)-b(h)I)=0\).

### Choosing the third generator

By the determinant, (2) is equivalent to the six minors of
\([H\ J]\). By [P10.1, proof of the three socle classes theorem](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex)
these specify a unique framed ordered finite flat point on the pair
\(\tau,\Phi\) with that mark. We explain how to read its third matrix
integrally.

Take any initial \(\sigma\) over 5 with cyclotomic value 5.
In the injective triangular family of P10.1 the two blocks have
upper rows \((-2,u'),(d,v')\), where \(d=\beta^{-1}-\beta\),
and zero lower rows, before common conjugation. By the
[third-generator formula before truncation](HECKE_BIANCHI_CUBIC.md#a-formula-for-the-third-dyadic-generator),
the universal framed point satisfies
\[
 \rho_{\rm ff}(\sigma)=I-2H+b'(dH+2J),\qquad
 b'=\beta b_0(\beta^2-1),\quad b_0\in W[[X]] .
\]
Indeed homogeneity gives an upper entry \(Au'+Bv'\) and shear
gives \(-2A+dB=4\). Since \(d\ne0\bmod2\) in the parameter
domain, \(B=2b'\). The unramified sign twist makes \(b'\) odd
under \(\beta\mapsto-\beta\), giving the asserted expansion in
the basis \(1,\beta\) over \(W[[\beta^2-1]]\).

Put \(C=dH+2J\). This is strictly upper triangular in that family.
The commutator \(\tau\Phi\tau^{-1}\Phi^{-1}\) has matrix
\(I-\beta^{-1}C\), and conjugating by \(\Phi^{-1}\) multiplies
its off-diagonal part by \(\beta^2\). Products and powers thus
give \(I-\beta^{-1}p(\beta^2)C\) for integer polynomials \(p\).
Take the limit \(p(\beta^2)\to\beta^2 b_0(\beta^2-1)\) in the
maximal ideal topology. The image of the closed commutator subgroup
is compact, hence contains \(I-b'C\). Choose a preimage and multiply
\(\sigma\) on the left by it. The resulting \(\sigma_*\) has the same
reciprocity image, and \(C\rho_{\rm ff}(\sigma)=C\). This proves
\(\rho_{\rm ff}(\sigma_*)=I-2H\) on the whole framed ring by
injectivity. The next argument gives a finite replacement for this choice.

Both the actual and predicted third matrices have determinant 5
and reduce to \(I\). In the first nonzero maximal-ideal grade of
their difference the determinant equality gives trace zero.
Together with (3) this would annihilate the entire residual matrix
basis, a contradiction. Thus (3) is exactly equality of the matrices.
The three generators generate the maximal pro-two quotient by their
images modulo squares under local reciprocity. This suffices since
the residual local representation is trivial. This proves the
integral local criterion.

### A finite choice using roots of one unit

There is a way to use (3) on each ring without finding the power
series \(b_0\) or taking a limit of commutators. At precision \(2^n\)
put \(N'=2^n\), and take the unramified extension of \(\mathbb Q_2\)
of degree \(m\) in the table. The degrees suffice at **either**
dyadic place.

| Ring | \(N'\) | \(m\) |
|---|---:|---:|
| \(A_{1,4}\) | 16 | 1 |
| \(A_{2,3}\) | 8 | 2 |
| \(A_{3,4}\) | 16 | 1 |
| \(A_{4,3}\) | 8 | 1 |
| \(A_{1,6}\) | 64 | 8 |
| \(A_{2,5}\) | 32 | 8 |

Choose an integer \(w\) of this extension of absolute residue
trace one, taking \(w=1\) if \(m=1\). Choose \(N'\)-th roots of
all \(m\) Frobenius translates of \(1+4w\). For \(g\) in inertia
write \(f(g)\) for the vector of their exponents, with a fixed
primitive \(N'\)-th root of unity. In (3) one may use **any**
\(\sigma\) over 5 with
\[
                        f(\sigma)=-2 f(\tau).
\]
Changing any root adds cancelling terms since
\(\chi(\sigma)-1=4,\ \chi(\tau)-1=-2\). In particular at
length nine, fix \(R_5\) with \(R_5^8=5\). If \(\tau\) fixes
\(R_5\), it suffices that \(\sigma\) fix a square root of **that
same** \(R_5\).

Here is the proof. In the local group algebra
\(B=(\mathbb Z/N')[x]/(x^m-1)\) let \(x\) shift the indices
by Frobenius. Taking exponents at destination indices extends
\(f\) to a cocycle with action \(\chi x^{\deg(g)}\), where
\(\deg(\Phi)=1\) is the unramified exponent. The square roots of
the units generate unramified quadratic extensions over the
degree-\(m\) field by the residue trace test on \(X^2-X-w\).
Consequently \(f(\tau)\in2B\) and \(f(\Phi)\) is a unit.
Indeed \(f(\Phi^m)\bmod2\) is all ones, so the augmentation of
\(f(\Phi)\) is odd. The residue field of \(B\) is \(k\)
since \(m\) is a power of two.

Adjoin \(\alpha\) with \(\alpha^2=x^{-1}\), then a variable
\(v\) with \(v^2=0\). Over this finite local ring use the
upper triangular point
\[
 \psi(g)
 \begin{pmatrix}
 \chi(g)x^{\deg(g)} & vf(g)\\0&1
 \end{pmatrix},
 \qquad \psi(\Phi)=\alpha
\]
with \(\psi\) unramified. It has determinant \(\chi\), trivial
residual image and the ordered identities. It is finite flat in
the [underlying module sense](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex).
In fact after the unramified extension of degree \(2m\) the
diagonal becomes cyclotomic and trivial. In additive bases the
extensions are a matrix of Kummer cocycles of units, since entries
are integer combinations of the exponent coordinates. Each single
extension has the finite flat model with components
\(X^{N'}=u^i,\ 0\le i<N'\), for the unit \(u\), multiplying
coordinates and dividing by \(u\) on a carry. For a matrix of
units take one such coordinate per target row with right side
the product of the units to the source exponents, using one
carry per source column. This gives the entire module. Descent
of finite flatness follows by embedding the original generic module
diagonally into the induced restriction. The latter has a finite
flat model by restriction of scalars along the unramified extension
(as seen after splitting it), and the schematic closure of the
subgroup is finite flat over the DVR.

Apply the universal formula with this mark and read the coefficient
of \(v\). For an arbitrary initial \(\sigma\) it gives
\[
 f(\sigma)+2 f(\tau)=
 b'(\alpha)\alpha\big((x-1)f(\tau)+2f(\Phi)\big).
\]
Here \(b'(\alpha)=\alpha b_0(\alpha^2-1)\) refers to that
\(\sigma\). In particular the previously constructed \(\sigma_*\)
satisfies the required vector condition, proving existence.
Conversely the parenthesis is twice a unit. Thus vanishing
forces \(2b'(\alpha)=0\), so \(b'(\alpha)\) belongs to
\(2^{n-1}B[\alpha]\) by freeness over \(\mathbb Z/N'\).
The presentation after eliminating \(x\) is just
\(\alpha^{2m}=1\). It follows that \(b'(\beta)C=0\) whenever
\[
                 2^{n-1}C=(\beta^{2m}-1)C=0,\qquad
                   C=(\beta^{-1}-\beta)H+2J .                 \tag{4a}
\]
Indeed \(b'\) is then evaluated modulo the annihilator of the
entries of \(C\). In particular the power series converges there.

For the table the replay tests (4a) on the containing ideal
\((2,\beta^2-1)\mathfrak m\) by multiplying its generators
against every column of the pairing. For \(A_{1,4}\) this gives
\(m=2\) a priori. In the last display of the length-nine
calculation below \(C\) has entries in \((2t)\). Its constant
part vanishes, its \(l\) coefficient vanishes and its \(t\)
coefficient is even. Since \(\beta^2-1\in(8,t)\) this gives
\(m=1\) there. This last sharpening concerns the actual prescribed
class and also any lift of its reduction modulo \(Q\), since the
coefficients of \(H,J\) in \(C\) kill \(Q\).

## What is invisible on all four quotients

In the order \(A_{1,4}, A_{2,3}, A_{3,4}, A_{4,3}\) the
[checker](hecke-slice-profiles/replay/check_bianchi_ordered.py)
exhibits specialisations to \(k[\epsilon]/(\epsilon^2)\).
In the [special fibre coordinates](HECKE_BIANCHI_MARKS.md#removing-a-possible-cubic-relation-at-minus-thirty-one)
the coefficients of \(\epsilon\) on
\((a,b,x,y,\beta_1-1,\beta_2-1)\) are
\[
             000111,\quad 000100,\quad 000100,\quad 000100 .
\]
For reproducibility, solve for a binary functional on the Smith basis
killing \(1,2T,\mathfrak m_T^2\) with the six required values.
At modulus \(n'=2^n\) the functional multiplied by \(n'/2\)
belongs to the integer row lattice of \((\lambda_i(e_j e_k))\)
augmented by \(n'I_{18}\). Hence it kills the pairing kernel,
and adding \(\epsilon\) times the functional to the residue
map gives a ring map. The binary comparison and (10) of the
special fibre calculation give at **both** places
\[
       \rho(\tau)=I+\epsilon E_{21},\qquad
       \rho(\Phi)=I+\epsilon(I+E_{12}).
\]
An invariant summand would give a common residual eigenline of the
two coefficients. Their only eigenlines are distinct, even over
an extension of \(k\). In particular even a marked specialisation
can fail to have the line.

On each of these four rings the image \(Q\) of \(J_2\) is a binary
socle line. Modulo \(Q\) the class is marked. All factors of every
ordered product in (4) are in the maximal ideal locally at two.
Thus the products depend only on the matrices modulo \(Q\).
If (2) passes, compare with the finite flat point on the pair.
It agrees modulo \(Q\) by uniqueness, so all ordered products
vanish. The determinant also forces every local scalar trace to
agree, since the corresponding matrix differences on \(Q\) are
traceless. Conversely the scalar traces and (4) give (2).

The [thirteen corrections](HECKE_BIANCHI_MARKS.md#linear-corrections-for-every-small-step)
apply to the global lifts of this lower class. Their fourteen
detector changes run bijectively through \(Q^{14}\). The first
seven rows have rank seven. Once they are solved, the last six
are still onto, with kernel spanned in detector order by
`00000110000011`. On the lower class the predicted point is
fixed, and its third matrix \(I-2H\) is unchanged by varying
\(H\) on \(Q\). Replacing a generator over 5 by one with the same
abelianisation does not change the linear rows, since the dyadic
residual action is trivial. Thus if (2) passes at both places,
the \(2^7\) lifts solving (1) all satisfy (4) and the ordinary
scalar traces, and exactly two solve (3). If (2) fails there
is no marked lift. This proves the claimed loss of information
without assuming a marked lift at the upper step.

## Separating the obstruction with field conjugation

Write \(\iota\) for the action of the nonidentity automorphism
of \(F\) on \(T\). The good-trace class is carried to its conjugate
by uniqueness. The requirements are exchanged in pairs, so
\(\mathfrak o\) is stable, as is the ideal of dyadic ordinary
identities alone. Work in the [Smith basis of the layers](HECKE_BIANCHI_MARKS.md#the-first-two-torsion-layers-at-minus-thirty-one).
On \(J_2\) use the additive coordinates
\[
 d=(\lambda_1/8,\lambda_2/4,\lambda_3/8,\lambda_4/4)
                 \in\mathbb Z/8\oplus\mathbb Z/8\oplus k\oplus k .
\]
The following table gives their values and proves divisibility.
Each string lists four digits.

| Generator | Order | \(d\) | \(d\circ\iota\) |
|---|---:|---|---|
| \(8e_4\) | 8 | 1200 | 7200 |
| \(4(e_5+e_6)\) | 8 | 4311 | 0301 |
| \(8e_6\) | 2 | 0010 | 0010 |
| \(4e_7\) | 2 | 0401 | 4411 |

To compute \(\iota\), use the traces at 3, the two over 19,
the two over 101, the two ordinary units and the trace at 31.
Monomials through degree three after residue centring span
\(T/2T\). Invert a basis matrix at the stored precision and
interchange the split pairs in its words. The replay verifies
orders, multiplication, the two level signs and the involution.
The coordinates separate all 256 elements and give
\[
      d(\iota z)=(-d_1+4d_4,\ d_2,\ d_3+d_4,\ d_4)(z).         \tag{5}
\]
Thus on a stable ideal vanishing of the first three readings
forces the fourth to vanish. The same holds modulo two, where
the joint kernel of all four readings is \(2J_2=J_3\).
For an ideal, vanishing of an additive character is equivalent
to vanishing in its pairing quotient, since all multiples remain
in the ideal. This proves the two reductions to three tests.
The [conditional kernel theorem](HECKE_BIANCHI_MARKS.md#one-missing-binary-class-conditional-on-existence)
gives the equivalence with assertion 3, with \(\widetilde Y_0\)
the lift of the trace at \(101_{38}\) minus its rational projection
onto the basis at \(1,3,19_{14},31\).

The subgroup \(J_2[2]\) is killed by \(\mathfrak m_T\), checked on
the generators of the radical. By (5) its fixed subspace has
dimension three. Every line in it is a stable ideal. A character
into a cyclic group and its conjugate see at most one bit on this
subspace, proving the stated minimality.

For the specified good traces there is a further economy at length
nine. On \(J_2\) the reading \(d_1\bmod2\) is invariant. Choose
conjugate local generators and compatible residual bases, using
the rational residual curve to transport the bases. The errors in
(1) and the matrix error \(\rho(\sigma_*)-I+2H\) lie in \(J_2\).
A strict change of frame acts trivially on these errors after
projection to \(Q\). At 431 one can equally use the normalised
basis \((Ny,y)\) in the correction test, transporting the choice
of \(y\). Thus after (2) the thirteen defects on \(A_{1,4}\) have
the form
\[
               abc\mid de\mid de\mid fgh\mid fgh.              \tag{6}
\]
This pairing uses the action on the errors. It requires no action
of \(\iota\) on the quotient ring itself.

## Length nine

Here is the arithmetic verification of (2). The ring is
\[
 A_{1,4}=(\mathbb Z/16)[t,l]/(2l,t^2,tl,l^2-8t),\qquad Q=(8t).
\]
Indeed the images of \(e_0,\ldots,e_6\) are
\[
     1,\quad 4+t+l,\quad 10+8t,\quad 6+9t+l,\quad
     5t,\quad 8t+l,\quad l,
\]
with zero tail. The product table verifies this surjection, the
first character is five times the \(t\) coefficient and the
length is nine. The units in even, odd order and the signs in
\(206,226\) order are
\[
         (13+13t+l,13+11t+l),\qquad(-1+4t+l,-1).
\]
Write \(M\) for the action on \(E[16]\), \(E=[1,0,0,0,-1]\).
Modulo \(Q\) the representation can be written
\[
           (I+tX+l\chi_\pi I)M,\qquad \pi=19+2o ,              \tag{7}
\]
where \(X\) is the traceless cocycle modulo eight of the
[length-six calculation](HECKE_BIANCHI_SIX.md#the-common-coefficient)
and \(\chi_\pi\) is a binary character. Indeed \(t,l\) multiply
to zero and square to zero modulo \(Q\). The constant projection
of the fourteen traces agrees with the elliptic traces, the
\(t\) coefficient agrees with that calculation, and the \(l\)
coefficient is the residual trace times the nonsquare bit of
\(\pi\). For the inert prime 3 use its norm 431. Hence (7)
follows directly by the fourteen-trace criterion. We may align
the frame separately at each dyadic place.

### Constant entries one power higher

Use the [linear frame](HECKE_BIANCHI_EIGHT.md#coefficients-and-local-conventions),
ordering the roots of \(r^3-r-8\) by \(0,5,3\bmod8\). Write
\(a_i=(r_i^2-1)/4\) and use the completed square model
\(y^2=x^3+x^2/4-1\). Choose \(P,Q'\) of order eight as in
the replay, \(p_1=2P,\ p_2=2Q'\),
\(D_i=x(p_i)-a_i\) with \(p_3=p_1+p_2\).
The first point \(P\) is connected by negative valuation of its
abscissa. Choose a connected half of \(P\) and a half \(R'\)
of \(Q'\) for the order-sixteen basis. The unramified elliptic
unit is \(5\bmod16\) by the unit root of \(X^2+X+2\).
In this basis
\[
       M(\tau)=\begin{pmatrix}-1&8\\0&1\end{pmatrix},\qquad
       M(\Phi)=\begin{pmatrix}13&8\\0&5\end{pmatrix}.           \tag{8}
\]

Here are details determining both upper entries. Put \(g_5=\sqrt5\)
and \(K_0=\mathbb Q_2(g_5)\). All three \(x(p_2)-a_i\) are
squares in \(K_0\), so the halving formula gives \(Q'\) over
\(K_0\). Thus \(\tau\) fixes \(Q'\) and \(\Phi\) acts by 5
modulo eight by the earlier scalar calculation.
The replay finds \(x(Q')-a_2=-d^2\) in \(K_0\) with
\(-d\Phi(d)=D_2\). The latter sign is determined by squaring
using \(5Q'=Q'+(a_2,0)\) and then checking the leading unit.
For a variable point \(R''\) put
\[
 S(R'')=\frac{(x(R'')-a_2)^2-D_2^2}{2y(R'')}.
\]
Duplication gives \(S(R'')^2=x(2R'')-a_2\). Translation by
\((a_2,0)\) fixes \(S\) and by \((a_1,0)\) negates it, by
substitution in the addition law. Also
\(S(R''+p_2)S(R'')=-D_2\). Its square is \(D_2^2\) by
translation on the double. At the origin, with parameter
\(u=x/y\), the two factors have leading terms \(-2D_2u\)
and \(1/(2u)\). Now \(S(R')=\pm j d\), \(j^2=-1\).
Inertia \(\tau\) negates it, while
\(\Phi(S(R'))S(R')=D_2\) has opposite sign to the product
at \(5R'=R'+p_2\). Thus each action contributes the first
two-torsion point, giving (8).

### Orienting the scalar calculation outside the quartic subgroup

We need \(X(\tau),X(\Phi)\) modulo eight. Neither element fixes
the triple of square roots used for the scalar computation in
[the second layer](HECKE_BIANCHI_SIX.md#two-norms-and-a-square-root-fixing-the-signs).
We give the extension of that computation. Use its \(v_i,A_i,C_i,w_i\),
\(V_i^2=v_i,\ \prod V_i=31,\ Q_i^4=V_iw_i,\ W_i=\zeta_{16}Q_i\),
\(H_i^2=A_i+jV_i\), and its norm pairs, \(B,Z,Y_0,Y_i,\xi\).
Write \(\beta_{\rm rad}\) for the element called \(\beta\) in
its (3), to distinguish it from the mark. In particular
\[
 \begin{split}
 z&=e_8(P,Q'),\quad j=z^2,\quad \zeta_{16}^2=z,\quad
 s=4\prod_i D_i,\quad Z^2=zB\prod_i H_i,\\
 y_i&=U_i+E_{1,i}D_i=Y_i^2,\qquad
 \mathcal R= ZY_0\sqrt{\xi}\prod_i Y_i .
 \end{split}
\]
Use destination indices. If \(g\) carries index \(a\) to \(h\),
write \(gQ_a=z^{b_h}Q_h\), so the exponent on \(W_a\) is
\(k_h=b_h+(\chi_{\rm cyc}(g)-1)/2\) modulo eight.
Put
\[
 P_0(X)=3(X_{12}-X_{21}-X_{22}),\quad
 A(g)=P_0(X(g))-3\sum b_h(g),\qquad
 \Delta(g)=\frac{g\mathcal R}{\mathcal R}\,z^{-A(g)} .
\]

On the subgroup fixing \(E[8]\) and \(\zeta_{16}\), \(A\)
is additive. There \(\Delta\) is a multiplicative crossed
homomorphism, trivial on elements also fixing every \(V_i\)
by (4)–(5) of the second layer. Indeed \(b_h=2l_h\) in its
notation and all offset and parity bits vanish. Thus \(\Delta\)
depends on this subgroup only on the even sign change of \(V\).
All three nontrivial changes occur by the
[prime 83921 argument](HECKE_BIANCHI_SIX.md#transport-of-the-unknown-constant).
Write \(V^{(i)}\) for the change fixing index \(i\) and reversing
the other two, and \(\Delta_i\) for the corresponding value.

Put \(B^\dagger=B\xi\prod_a y_a\), with quantities evaluated at
the indicated triple. Then
\[
 \Delta_i^2=
 \frac{B^\dagger(V^{(i)})}{B^\dagger(V)}
          \prod_{a\ne i}\frac{C_aD_a}{A_a+jV_a}.              \tag{9}
\]
In fact the signs \(f_a\) on replacing \(H_a\) by \(C_aD_a/H_a\)
at a changed index, or by itself elsewhere, give
\(A(g)=2\sum f_a\bmod4\) by (17) of the
[mod-four construction](HECKE_BIANCHI_MARKS.md#the-lifts-and-their-determinant)
using \(W_a^8=-v_aw_a^2\). Thus \(z^{2A(g)}\) cancels
exactly their product in the square of the ratio.

To recover the signs of (9) set
\[
 R_a=\tfrac12(x(P_a)+x(3P_a))-a_a-D_a,\qquad
             (P_1,P_2,P_3)=(P,Q',P+Q').
\]
Here \(R_a^2=D_a(2D_a+3a_a+1/4)\) by the earlier halving
identity. For \(i=1\) divide (9) by \(R_2^2R_3^2\). Take a
square root \(c_1\) in the following tower over \(F(r_1)\)
in order
\[
             j,\quad s,\quad V_1,\quad V_2,\quad D_2,\quad D_3.
\]
Use \(r_2=(-r_1-2js/(3r_1^2-1))/2,\ r_3=-r_1-r_2\) and
\(V_3=31/(V_1 V_2)\). The sign follows from the Vandermonde
\((r_1-r_2)(r_2-r_3)(r_3-r_1)=2js\) in the chosen frame.
The GP block `TOWER` in the replay constructs this root and
checks the square exactly. At a quadratic step with input
\(a+b\sqrt c\) and \(b\ne0\) take a square root of
\(a^2-cb^2\) downstairs, try both signs in the half-sum
with \(a\), then recover the other coefficient by division.
For \(b=0\) try the input and the input divided by \(c\)
downstairs. The bottom step uses polynomial roots in the sextic.
Only the resulting square identity is needed.

Rotate the *same* expression to define \(c_2,c_3\) and put
\(L_i=c_i\prod_{a\ne i}R_a\). The three signs relating
\(\Delta_i\) to \(L_i\) are the same. To see this take a global
element \(r_*\) acting by
\(P\mapsto Q'\mapsto-P-Q'\mapsto P\), fixing \(\zeta_{16}\)
and cycling the \(V_i\) without signs. Inertia at 431 supplies
all shears on one axis with cyclotomic value one, by the Tate
parameter of valuation one. Conjugate to an independent residual
axis using the residual image. In a basis on these axes the two
sets of shears generate \({\rm SL}_2(\mathbb Z/8)\) by elementary
elimination. The even flips above then adjust the signs on \(V\).
The rotation preserves \(P_0\) since it permutes the \(N_i\).
Conjugating an element fixing \(E[8],\zeta_{16}\) by this
rotation preserves \(A\) by the cocycle law. Also
\(r_*\mathcal R/\mathcal R=z^{A(r_*)}\) by (4)–(5) of the
second layer, since the offset and parity bits vanish.
Consequently the rotation carries the \(\Delta_i\) cyclically,
as it does the \(L_i\). Finally the crossed law for the first
two flips gives the common sign explicitly,
\[
           \Delta_i=L_i\frac{L_1(V)L_2(V^{(1)})}{L_3(V)} .    \tag{10}
\]

### Evaluation at two

Take the generators of the [earlier dyadic calculation](HECKE_BIANCHI_EIGHT.md#coefficients-and-local-conventions)
with exponents \(0,1\) on the eighth root \(R_5\) of 5 for
\(\tau,\Phi\), respectively. They fix the indices and change
\(V\) by \(V^{(i)}\) with \(i=2,1\), respectively. Put
\(h_a=[a\ne i]\). The offset signs \(d_a\) are \(001,000\)
by the action on the halves. Put \(c=1,0\) respectively.
Then
\[
 z^{A(g)}=
 \frac{g\mathcal R}{\mathcal R}
 \frac{z^c}{\Delta_i\, (g(Z^2))^c}
 \prod_{a:d_a=1}
   (-1)^{(b_a-h_a)/2}z^{-2h_a}
                  \frac{y_a(V^{(i)})}{Q_a^2}.                \tag{11}
\]
For verification factor \(g=\rho' g_0\) with \(\rho'\) a flip
fixing \(E[8],\zeta_{16}\), so \(g_0\) fixes \(V\).
Then \(A(g)=A(\rho')+A(g_0)\). In (4)–(5) of the second
layer applied to \(g_0\), permutation parity is zero and
\(\epsilon=(-1)^c\). For \(c=1\) the \(Z\) contribution to
\(z^{n_0}\) is \(1/(g_0 Z\cdot Z)\), giving the denominator
\(g_0(Z^2)\) when starting from \(g_0Z/Z\). The substitution
on \(Y_0\) uses \((z+z^{-1})/(1+j)=z^{-1}\). At a changed
offset the sign on \(Y_a\) requires the correction
\(y_a/Q_a^2\) and the additional bit \(l_a(g_0)\).
Apply \(\rho'\) to this formula. If
\(\rho'Q_a=z^{h_a+2m_a}Q_a\), then
\(l_a(g_0)=(b_a-h_a)/2-m_a\bmod4\), cancelling the sign from
\(2m_a\) in the denominator. This proves (11).

Here are details for reproducing the local square root choices.
Write \(e=[o\text{ even}]\), \(o'=(1+g_5)/2,\ \eta=1+4o'\).
Take \(R_5^4=g_5\). For \(jV_i\) use the choices of the
[length-six calculation](HECKE_BIANCHI_SIX.md#the-dyadic-generator).
Choose
\[
  W_i=\zeta_{16}^{s_i} R_5^{n_i} c'_i z^{w'_i},\quad
  (s_i)=(0,1,0),\qquad w'_i=[w_i=3\bmod4],
\]
where \(-v_iw_i^2=(-1)^{s_i}5^{n_i}(c'_i)^8\),
\(0\le n_i<8\), \((c'_i)^2=1\bmod8\). The replay verifies
\(W_i^4=j V_i w_i\). The exponents are
\(-s_i-2w'_i,n_i\) in the two cases. Compute the signs on
\(H_i\) by writing its square as a square in \(K_0(j)\)
times \(j^a g_5^m\eta^n\) for bits \(a,m,n\), and using
\(z,R_5^2,E'\) respectively for the roots of these factors,
where \(E'\) is defined next.

Take \(\nu^2-\nu=o',\ E'=2\nu-1,\ \eta_8=1+4o'\nu,\ E_8^2=\eta_8\).
These two successive quadratic extensions of \(K_0\) are unramified
by the absolute binary traces of \(o'\) and \(o'\nu\), both one.
For the second use \((1+E_8)/2\). Frobenius has
\(\Phi(E')/E'=b_0 g_5/\eta\) where \(b_0^2=-11/5\) and
\((b_0g_5-1)/2=o'\bmod2\). Indeed the product \(E'\Phi(E')\)
has square \(-11\), and reducing its half-difference from one
uses \(\nu^2+\nu=o'\bmod2\). Similarly the square root of
\(\Phi(\eta_8)/\eta_8\) for \(\Phi(E_8)/E_8\) has half-difference
from one equal to \(o'\nu\bmod2\).

Take \(R_0^2=\beta_{\rm rad}/(g_5\eta)\) in \(K_0(j)\).
In (11) use \(Z=\zeta_{16} R_5\sqrt{E'R_0}\).
This has the right fourth power. Multiplying \(Z\) by \(j\)
does not affect the combination of its ratio and \(g(Z^2)^c\)
for these two \(g\). Keep (10) as computed with the original
normalisation. Put
\[
 y_*=\frac{j(1+j)R_0\xi\prod y_i}{(1+j)^4},\qquad
 B_*^2=E' y_* g_5^e\eta_8 .
\]
The replay finds \(B_*\) in \(K_0(j,E')\) by quadratic descent.
Thus up to an irrelevant sign
\[
         \mathcal R=\frac{\zeta_{16}R_5(1+j)^2 B_*}
                           {z(R_5^2)^e E_8}.
\]
In (11) the remaining \(R_5^2\) in \(g(Z^2)\) for inertia
combines with that in \(Q_3^2\), since \(n_3\) is odd. This
leaves arithmetic in \(K_0(z,E')\). In the replay the local
fields start at 180 binary digits. The sign comparisons distinguish
opposites to valuation above 30, and the final eighth roots to
valuation above 80, with \(v(2)\le4\) in the fields used for
the comparisons. The square tests use exact local squareclasses
or relative errors of valuation greater than \(2v(2)\), so
Hensel correction preserves the indicated choices.

For the projective correction use the
[even-plane calculation](HECKE_BIANCHI_EIGHT.md#the-dual-numbers).
Solve its fourteen detector rows with right side `00000001111110`
on the fifteen sextic units. On their local odd parts modulo eight,
use membership in \(\{3,7\}\) on \(\tau\), in \(\{3,5\}\)
on \(\Phi\), by quadratic reciprocity at two. These readings
kill the kernel of the detector matrix. The resulting even triple
\(R_{\rm pr}\) and the other intermediate values are as follows.
Entries of a matrix are listed row by row.

| \(o\) | \(g\) | \(k_i\) | \(f_i\) | \(R_{\rm pr}\) | \(A(g)\) | \(P_0(X)\) | \(X\) |
|---|---|---|---|---|---:|---:|---|
| even | \(\tau\) | 070 | 011 | 011 | 7 | 5 | 0010 |
| even | \(\Phi\) | 231 | 110 | 011 | 0 | 2 | 3305 |
| odd | \(\tau\) | 050 | 011 | 110 | 7 | 7 | 4074 |
| odd | \(\Phi\) | 613 | 110 | 000 | 0 | 6 | 5503 |

In detail (11) gives the \(A\) column. Add \(3\sum b_i\)
to get \(P_0(X)\). With \(S_0=\sum N_i\) the projective representative
is \(\sum_i(k_i+4f_i+4R_{{\rm pr},i})N_i+2\sum_i f_i S_0\).
In each case add \(4I\) to give the indicated \(P_0\).

### The six minors

The local values of \(\chi_\pi\) are \(e,1\) since
\(\pi=3,5\bmod8\) at the even and odd embeddings. Use (7)–(8)
and the table. The three coefficient matrices in \(1,t,l\)
are as follows, with the middle ones needed only modulo eight.
\[
 \begin{array}{c|ccc}
 &1&t&l\\ \hline
 H&\left(\begin{smallmatrix}-2&8\\0&0\end{smallmatrix}\right)&
     X(\tau)\operatorname{diag}(-1,1)&eI\\
 J&\left(\begin{smallmatrix}0&8\\0&-8\end{smallmatrix}\right)&
     5X(\Phi)-(3+2e)I&0
 \end{array}
\]
Multiply using \(l^2=8t\). Both determinants and all four
mixed minors vanish at both places. As sensitivity checks, adding
\(4tI\) to either block separately at either place makes a minor
nonzero. These perturbations test the arithmetic, with no assertion
that they arise from global lifts. This proves (2).

In this frame the remaining test (3) has especially small targets.
With \(\sigma\) fixing a square root of the \(R_5\) used above,
the two required matrices, in even and odd order, are
\[
     \begin{pmatrix}5&0\\2t&1\end{pmatrix},\qquad
     \begin{pmatrix}5+8t&0\\14t&1+8t\end{pmatrix}.
\]
Indeed these are \(I-2H\) and doubling removes every ambiguity
in lifting (7). The actual matrices agree with the displayed ones
modulo \(8t\). The three bits of their possible difference at one
place are precisely the final triple in (6).

The dyadic ordinary identities therefore generate an ideal in \(J_2\) killed
by projection to \(A_{1,4}\). This projection has length-one
image on \(J_2\), giving the bound seven. \(\square\)

## Replay and scope

With the [symbol prerequisites](hecke-slice-profiles/replay/check_bianchi_31.py),
run from the [replay directory](hecke-slice-profiles/replay/check_bianchi_ordered.py)
using Sage 10.9 and PARI/GP 2.15.4.

    OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_ordered.py

This rebuilds the symbol projections, checks the Smith products,
conjugation, tangent maps and (4a), replays the linear correction matrix,
constructs the square root in (9) after division, and evaluates
(8)–(11) and the minors. The calibration of the third generator,
the interpretation of the signs, the trace criterion and the
lifting argument are written proofs. The comparison still needs
the absolute readings (6), the tests on \(A_{2,3},A_{3,4}\)
and the higher precisions in columns one and two. The derived
action is a separate question.
