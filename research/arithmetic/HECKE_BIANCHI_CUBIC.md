# A single possible discrepancy in the marked comparison modulo four

Use the [split Bianchi problem at level 431](HECKE_BIANCHI_MARKS.md#the-four-rings)
over \(F=\mathbb Q(\sqrt{-31})\), with
\(o=(1+\sqrt{-31})/2,\ \delta=2o-1,\ \pi=19+2o\).
Write \(\chi_d\) for the binary bit on a square root and
\(\chi\) for the cyclotomic character. We use the notation and
equation numbers of [the comparison](HECKE_BIANCHI_MARKS.md).
In particular \(x,y,a,b\) are the binary coordinates of (8).
When a lift matters we use the same formulas with the indicated
operators, with \(1+f=T_{19_{14}}\) and \(1+b=T_{(3)}\).
Write \(u_1=\beta_1-1\) on the Hecke side and use the corresponding
ordinary mark on the Galois side.

**Theorem (Comparison through length 27 and local isomorphisms through 28).**
Put \(\lambda=2x^2\) in each ring modulo four. Then
\[
 R/(4,\lambda)\simeq T/(4,\lambda)
\]
has length 27 and matches all spherical traces away from \(2,431\),
both tame signs and both ordered ordinary units. The obstruction
ideal \(\mathfrak o\) has integral length at most **11**.
Modulo four it is either zero or the line
\[
 \mathbb F_2\lambda,\qquad
 \lambda=2ab+2ax+2ay+2au_1=2y^2\ne0 .
\]
Consequently the four individual tests retaining one product at a
time in (15) have the **same answer**.

There are exactly two isomorphisms \(R/4R\to T/4T\) reducing to
the displayed comparison and preserving the data at \(2,31,431\).
Their trace lists differ on the fourteen detectors by
\(\lambda\) times the string
\(\mathtt{00000110000011}\). In particular one can prescribe
the Hecke trace at \(101_{38}\) as well, uniquely. We do not
know whether this choice gives the Hecke traces on the other
thirteen detectors. That equality would settle all four tests.

## How to separate the products

**Proof.** The [length and product calculation](HECKE_BIANCHI_MARKS.md#a-marked-comparison-modulo-four)
gives the four-dimensional socle subspace \(2\mathfrak m^2\) in
each reduction modulo four and identifies them by doubling lifts
of binary products. In its ordered basis
\((2ab,2ax,2ay,2au_1)\), the [mixed product](HECKE_BIANCHI_MARKS.md#the-first-two-torsion-layers-at-minus-thirty-one)
already tests the functional \(1001\). We will test \(0101\)
and \(0011\). The common kernel is the line of \(1111\).
Indeed \(x^2=y^2\) in the binary ring and the bits of \(x^2\)
at Smith indices 4 through 9 are \(011100\), the sum of the four
vectors in (15). For the remaining functional \(0001\) we will
check both sets of dyadic minors on lower entries.

Here are the three coefficient maps \(T\to D\). Each target is
additively free of rank six over \(\mathbb Z/4\). The entries
are the images of the successive Smith generators starting with
\(e_0\), in the bases below. Omitted rows vanish.
The labels on the first two targets name the variable with
**nonzero cube**.

| Index | \(D_y\) | \(D_x\) | \(D_*\) |
|---|---|---|---|
|0|100000|100000|100000|
|1|200030|200030|000030|
|2|031311|013311|211312|
|3|232302|212303|210302|
|4|000100|000100|000100|
|5|020220|002000|002221|
|6|022000|002000|000000|
|7|000000|000000|000000|
|8|000000|000001|000000|
|9|002003|000001|000000|
|10|000200|000020|000000|

The first four basis elements are \(1,a,x,y\). The fifth is
\(T_{2_0}-1\) in the first two cases and \(T_{2_0}-3\) in the
last. The last elements are \(ax,ay,x^2\), respectively.
Define products using these representatives in the Smith table.
The [checker](hecke-slice-profiles/replay/check_bianchi_cubic.py)
verifies the basis images, additive orders and products of every
pair of Smith generators, hence associativity and the maps.
The three functional readings are those just specified, in order.
They take values in twice the last basis vector, denoted by \(q\).

In \(D_t\), \(t=x,y\), we have \(xy=0,\ 2t^2=0,\ t^3=q\),
and the other variable squares to zero. In \(D_*/(q)\) we have
\(xy=2x^2=2y^2=x^3=y^3=0\). Throughout, \(a^2=2a\).
These reductions explain the choice of coefficient rings.
A first-order matrix cocycle over \(\mathbb Z/4\) needs only
binary corrections in degrees two and three.

## A third-order binary lift

The classical vanishing result of
[Mináč and Tân, Theorem 1.2](https://arxiv.org/pdf/1307.6624#page=3)
concerns defined triple products of three binary Kummer characters
of an absolute Galois group in characteristic different from two.
Here the coefficients have a permutation action and specific
ramification and trace readings are required. We construct the
matrices directly. The second coefficient comes from a signed
quaternion lift. Fourth roots provide the additional projective
coefficient in degree three.

Take \(r^3-r-8=0,\ K=F(r)\) and
\[
 u=13-6r,\qquad v=69r^2+149r+255 .
\]
Use either \((t,d)=(x,u)\) or \((y,v)\), and let
\(\iota=[t=x]\). Number the roots and write \(m_i=I+\bar N_i\)
as in (13), \(C=m_1m_2\). Let \(j^2=-1\) and choose \(W_i^4=d_i\)
so that \(\prod W_i^2=1,31\) respectively. Let \(D\) have rows
\((1,r_i,(r_i+r_i^2)/2)\), \(l_i=r_i^2-1\), and \(l\) the
column of the \(l_i\). Then \(l^tl=1\). Put
\[
 P=\tfrac12\begin{pmatrix}14&-357&-173\\20&191&113\\16&-29&-3\end{pmatrix},
 \qquad P_x=P,\quad P_y=P_0P ,
\]
where \(P_0\) is the isometry of (13). If \(M_0=D^tD\) and
\(h=(-1,-1,2)^t\), then \(Dh=l\) and
\[
 P_t^tD^t\operatorname{diag}(d_i)DP_t
       =2M_0hh^tM_0-M_0.
\]
Thus
\[
 O=-\operatorname{diag}(W_i^2)DP_tD^{-1}
                  \big(ll^t-j(I-ll^t)\big)
\]
is orthogonal of determinant one. The initial minus sign is
needed for the determinant. Take a unit quaternion \(p\) over
the algebraic closure inducing \(O\), as in (13). Denote by
\(i_l=\sum l_i i_i\) the pure unit with that axis.

Let \(g\) induce \(\sigma\), let \(c=\chi_{-1}(g)\), and put
\(gW_i=j^{k_{\sigma i}}W_{\sigma i}\), \(k_i\in\{0,1,2,3\}\).
Set \(e_i=k_i\bmod2\). The triple is even. Put \(B(e)=1\) for
zero and \(B(e)=i_i\) for the nonzero pattern with zero at \(i\).
With the signed permutation action on quaternions of (13), define
\(\epsilon\) by
\[
       \sigma_*g(p)=(-1)^\epsilon B(e)^{-1}p\, i_l^c .
\]
The two rotations agree since changing \(j\) to \(-j\) on the
right factor of \(O\) multiplies it by \(2ll^t-I\).
Define binary matrices
\[
 V=\sum e_i\bar N_i,\quad U=\sum\lfloor k_i/2\rfloor m_i,\quad
 L=([e\ne0]+c)C+\epsilon I,\qquad K_1=cI+V .
\]
For \(e\ne0\) the matrix \(V\) is the transposition on its
nonzero indices. The required coefficients are
\[
 B_t=L+cV+\iota K_1,\qquad
 C_t=cL+U+cV+LV .
\]

Here is a verification of the group law. Identify the binary
plane with \(\mathbb F_4\), so the algebra generated by \(C\)
acts by multiplication and \(m_1\) acts by conjugation. Write
\(V\) as \(z\mapsto v_g\bar z\) in this paragraph. At a product
\(gg'\) transport the primed quantities by the residual action,
denoting their transported values by primes. For a formal binary
variable \(T\) modulo \(T^4\), consider the matrix
\[
     (1+T)^c(1+T^2 L)\big(I+T V+T^3(U+cV)\big).
\]
Its determinant is one. The three factors contribute
\(1+T^2c,\ 1+T^2([e\ne0]+c),\ 1+T^2[e\ne0]\).
For the multiplication part of the matrix, the needed identity is
\[
           L(gg')=L+L'+VV'+cc'I .
\]
Indeed the lift \(B(e)\mapsto I+TV+T^2[e\ne0]C\bmod T^3\)
sends \(-1\) to \(1+T^2\) and is equivariant for the signed
permutations by the quaternion multiplication table of (13).
The additional central bit in composing the two equations for
\(p\) is \(cc'+[\sigma\text{ odd}]c'\) since \(i_l^2=-1\)
and the transported \(i_l\) gains the permutation sign.
The term \(cC\) in \(L\) cancels the second bit.

For the other coefficient, write a matrix as \(A(I+r\,\mathrm{conj})\)
with \(A\) a multiplication operator. In a product its new ratio is
\[
       \frac{r'+r\,\bar A'/A'}{1+r\,(\bar A'/A')\bar r'} .
\]
In degree three the extra numerator and denominator terms together
give \(c'v_g+(v_g v')^2\), using
\(\bar A'/A'=1+T^2(c'+[e'\ne0])\).
The coordinate product \(e_i e'_i\) paired with \(m_i\)
represents precisely \((v_gv')^2\). For identical nonzero
patterns it gives the same axis, and for distinct ones the
third axis. The carries in
\(k(gg')=k+(-1)^c k'\bmod4\) give this product plus \(cV'\)
in \(U\). Adding \(cV\) to \(U\) changes that last cross term
to \(c'V\), proving the formula. Finally substitute
\(T+\iota T^2\) for \(T\). The coefficients are
\(K_1,B_t,C_t\) as claimed.

The construction permits local choices of the radicals. For
clarity the product calculation is an identity of the data
\((\sigma,c,k,(-1)^\epsilon B(e))\) with the composition just
given. Changing the fourth roots by \(j^{n_i}\) with even sum
changes the orthogonal frame on the left by the sign pattern of
\(n\), and the quaternion by its lift. Thus it changes the
cocycle by the frame with these data and trivial permutation
and \(c=0\), by composing the change and its inverse. A reversal
of the ordering changes \(C\) to \(C+I\) and the signed axis
convention changes \(\epsilon\) by \([e\ne0]+c\). Replacing
\(j\) by \(-j\) replaces \(p\) by \(p i_l\) up to sign. Then
\(U\) changes by \(V\) and \(\epsilon\) by the permutation
sign bit, exactly conjugation by \(I+T^2 C\).

## From binary matrices to mixed characteristic

Use \(M\) on \(E[4]\) and the binary permutation cocycle
\(\theta\) from [the two mixed characteristic directions](HECKE_BIANCHI_MARKS.md#the-lifts-and-their-determinant).
Write \(Z_d\) for the traceless mod-four cocycle of (17) with
radicand \(-d\). For \(v\) use the formula there. For \(u\)
use
\[
  A=r^2-16r+30,\qquad C_*=-5r^2+9r+4,\qquad
  A^2+u=C_*^2(3a_r^2+a_r/2),\quad a_r=(r^2-1)/4.
\]
Use \(j=e_4(P_1,P_2)\) and take the square roots of \(-d_i\)
in (17) to be \(j W_i^2\). This makes \(Z_d\bmod2=K_1\).
Set
\[
 X=Z_u+2\theta_{2\pi u},\qquad Y=Z_v+2\theta_{-w},
 \qquad h_0=\pi u(r-1),
\]
where \(w\) is the sextic integer in (17). For \(D_*/(q)\)
replace \(2\pi u\) by \(2u\) in \(X\).

In \(D_y,D_x\) respectively put
\[
 (d_a,h_3)=(-2\pi,h_0w),\quad(-2,h_0).
\]
With \(c=\chi_{-1}(g)\), use
\[
 \begin{split}
 \rho(g)={}&(1+a)^c(1+2a\chi_{d_a})
  (1+y^2\chi_{\pi\delta})\\
 &{}\cdot\left(I+xX+yY+t^2 B_t+
              t^3(C_t+\theta_{h_3})\right)M(g).                  \tag{1}
 \end{split}
\]
On \(D_*/(q)\) use \(d_a=-2\), both \(x^2B_x,y^2B_y\)
and no cubic term. The scalar factors square to one. The
cocycle identities at first order hold modulo four. In every
higher product with the same variable we use the binary
calculation since 2 kills each square in the indicated target.
The cross products vanish by \(xy=0\). This proves the group
law and determinant of (1). A change of roots in the linear
cocycle (17) gives a frame change whose first binary coefficient
is the same sign-pattern matrix as in the binary change of
frame, up to a scalar. Indeed changing a fourth root by \(j^n\)
changes the Kummer exponent by a coboundary on \(n\), and
\(\sum(n_i\bmod2)\bar N_i\) is its first coefficient.
Thus the binary frame change can be lifted with the required
linear coefficient modulo four, with any scalar discrepancy
removed by a scalar frame. The two variables do not interfere.
This justifies using the local choices also in (1).

## Unramified primes and the discriminant

Away from \(2,31,431\) all linear terms are unramified by the
norm argument of (17), also for \(-u\). The isometries have
integral entries there and \(D\) is invertible. The unit
quaternion can be read using any nonvanishing squared coordinate
as in (13). This proves the assertion for the remaining terms.

At 31 the \(u\) construction is unramified even over the rational
field. For \(v\), a rational tame generator has one nonzero
even pattern, \(c=0\) and trivial permutation. Squaring its
quaternion lift gives \(-1\), so over \(F\) inertia contributes
\(I\) to \(B_y\), cancelled by \(\chi_{\pi\delta}\).
The degree-two orbit has \(k_i=2\) on this square and the simple
orbit has \(k_i=0\). Thus the cubic term from \(U\) is the
transposition fixing the simple index. This equals the
contribution of \(\theta_{h_0w}\) since the two valuations have
parities \(0,1\). The terms of \(Y\) cancel on inertia as in
(17). All remaining twists are unramified at 31.

For a detector of norm \(Q'\), use the \(Q'\)-power on the
halves, fourth roots and quaternion. The replay uses finite
fields of degrees 24 and 8 over the prime field for the
three-cycle and transposition cases. It computes the
linear derivatives as in (17). For the quaternion take
the square root of one nonzero squared coordinate and recover
the others by their products, keeping the **same** lift on
the two sides of the action. Multiply the resulting \(B_t,C_t\)
by the residual permutation matrix and take traces.
The scalar twists in (1) apply to the entire trace, including
the terms linear in \(x,y\).

At 31 choose Frobenius fixing a fourth root of \(-31\) as in
(17). For the exchanged orbit of \(v\) replace the radicand
by \(v/(-31)\), reducing to \(220r+1305\). The product of
the three new square roots is \(-1\). For \(v\) here the
residual Frobenius and its product with \(V\) both have trace
zero. This kills the unknown \(\epsilon I\) in the two trace
formulas including its product with \(V\). It also kills the
possible change from the uniformiser twist. In particular there
is no need to reduce the nonintegral isometry at 31.

In this way the checker compares all fifteen operators with (1)
on the first two targets and modulo \(q\) on the last.
The [fourteen-trace argument](HECKE_BIANCHI_MARKS.md#which-traces-suffice)
now identifies these classes with the fixed good-trace class
over the respective targets. The next two sections check the
absolute local conditions on \(D_y,D_x\). On the last target
only the minors will be needed.

## The level signs

Use the Tate basis, inertia \(\tau\) and Frobenius \(\Phi\)
of [the mod-four calculation](HECKE_BIANCHI_MARKS.md#coinvariants-at-431).
Put \(e=1,0\) at \(o=206,226\bmod431\) respectively.
On the exchanged orbit the residues of \(u,v\) are
\(b'=85,214\). Put \(n=1,31\) respectively. Take the three
residues of \(W_i^2\) to be \(n/b',h,h\), choosing \(h\) by
\[
           h^2=b',\qquad h^{215}=j(n/b')^{215}.
\]
Thus on \(\Phi\) the pattern has axis one and the three high
bits of \(k_i\) agree. On inertia the roots on the exchanged
pair are transported without signs.

We give details of the quaternion sign because the cubic
correction depends on it. Put \(\gamma=1+\operatorname{tr}O\).
For these choices it is a unit. Its residue follows from the
diagonal of \(O\), reducing the cubic polynomials **after**
simplification. Hence inertia preserves the scalar coordinate,
giving \(\epsilon(\tau)=0\). For \(\Phi\), compare the scalar
of \(-i_1p i_l\) to that of \(p\). Their ratio reduces to
\[
     144+143(O_{12}+O_{13}-O_{21}-O_{31})/\gamma
      =\gamma^{215}.
\]
In this calculation the first row and column of \(O\) are
integral. Indeed \(D^{-1}=M_0^{-1}D^t\) has integral first
column by simple-root interpolation. The numerator of
\(M_0^{-1}\) with denominator 431 maps into the radical of
the unweighted form modulo 431. The isometry sends this
radical to that of the weighted form, which is killed by the
simple evaluation row since the two distinct evaluations
are independent and both weights are units. This proves first
row integrality as well. For the sums use the simple row
lifted modulo \(431^2\), and subtract it from \((3,0,1)\)
to get the sum of the other rows. The constant 144 is
\(24^2-1\) modulo 431 and \(143=(-12)^2-1\).
The ratio proves \(\epsilon(\Phi)=0\).

On inertia the linear Kummer exponents and the associated
auxiliary signs in (17) vanish by taking compatible roots
on the exchanged pair. At the double root the values of
\(A\) for the two norm equations are \(366,367\), nonzero.
Choose the square root of the radicand there reducing to
\(A\) for this calculation, so the second radical is a unit.
This choice does not affect the linear cocycle calculation
up to a frame. More precisely changing those paired signs
affects the linear frame modulo two by a multiple of \(m_1\),
which commutes with the residual inertia and with \(V(\Phi)\).
Any resulting change of the coinvariant row by a multiple
of twice a linear variable contributes zero since both squares
are killed by two and the cross product vanishes.
The paired high bits in the **binary** computation above are
always taken with the indicated \(h\).
The correction squareclasses \(2\pi u,-w,\pi\delta,h_0w,h_0\)
all have even valuation on the ramified prime of \(K\).
Hence all non-scalar inertia corrections are upper unipotent.
The scalar inertia factor in (1) is \(1+e(2a+y^2)\) for
\(D_y\), and 1 for \(D_x\). Its double is 2. Thus the tame
trace is correct. In the first case the normalised coinvariant
row \((r_0,1)\) has
\(r_0=e(2a+y^2)\) up to multiplication by a unit. This
annihilates the Frobenius upper right entry. Indeed that entry
is \(x+y\) to first order, and
\((2a+y^2)(x+y)=2ax+y^3=0\). Products with higher terms vanish
by the table. In the other case \(r_0=0\).

On \(\Phi\) the lower right corrections in \(X,Y\) are \(2e,2\).
For \(Z_u,Z_v\) the ramified exponents use the square characters
of \(366,367\) and the simple auxiliary signs read
\(2(222+357\cdot108),2(89+115\cdot108)\), respectively.
The paired auxiliary bits cancel. The last two columns in the
following table give the cubic adjustment and the scalar
adjustment on the same Frobenius.
\[
 \begin{array}{c|cc}
     &(\theta_{h_3})_{22}&\chi_{d_a}\\\hline
 D_y&e&1-e\\
 D_x&1-e&1
 \end{array}
\]
Here \(\chi_{\pi\delta}(\Phi)=0\). In both cases \(V=m_1,c=1\)
so \(B_t,C_t\) have lower right entry 1. The replay checks the
two signs from
\[
  -(1+a)(1+2a\chi_{d_a})
     (1+2ex+2y+t^2+t^3(1+(\theta_{h_3})_{22})).
\]

## A formula for the third dyadic generator

At a dyadic place choose lifts \(\tau,\Phi,\sigma\) over
\(-1,2,5\) as in the local tests, with
\(\chi(\tau)=-1,\chi(\Phi)=1\). Choose the fourth-root
exponents on 5 to be \(0,1,0\) respectively with respect to
\(j\). Indeed their parities are forced by the unramified
quadratic extension and a commutator of the first two changes
the exponent by two without changing reciprocity. Write
\(H=\rho(\tau)-I,\ G=\rho(\Phi),\ J'=G-\alpha I\).

On the framed ordered finite flat ring, **whenever \(4=0\)
and \(\alpha^2=1\bmod2\)** the third matrix is
\[
                    \rho(\sigma)=I+2H .                       \tag{2}
\]
To prove this use the injective triangular parametrisation
in [P10.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex).
Before the common conjugation the upper rows of \(H,J'\) are
\((-2,u'),(d',v')\), with \(d'=\alpha^{-1}-\alpha\), and
both lower rows vanish. The two ordered identities with \(\tau\)
force every matrix to be upper triangular with the prescribed
diagonal, by cancelling 2 in the power series domain. On this
family the upper right entry at \(\sigma\) is \(Au'+Bv'\),
where the coefficients depend only on \(\alpha\). Indeed
conjugation by \(\operatorname{diag}(1+z,1)\) scales both
parameters, so uniqueness and comparison of coefficients force
homogeneity of degree one. Conjugating a split point by an
upper shear gives
\[
         -2A+d'B=\chi(\sigma)-1 .
\]
Thus \(B=2b'\) since \(d'\) is nonzero modulo two, and
\(A=(1-\chi(\sigma))/2+d'b'\). It follows on the whole
universal ring that \(\rho(\sigma)-I=AH+BJ'\), by injectivity
and covariance under the common conjugation.

Twisting by the unramified sign sends \(\alpha,v'\) to
\(-\alpha,-v'\) and fixes \(u'\) and the value on \(\sigma\).
It preserves finite flatness by unramified descent. Hence
\(b'(-\alpha)=-b'(\alpha)\). Expanding in the basis \(1,\alpha\)
over \(\mathbb Z_2[[\alpha^2-1]]\) gives
\(b'=\alpha b_0(\alpha^2-1)\). At \(\alpha=1\) take the upper
unit Kummer extension for 5 modulo four. Its parameters are
\(u'=0,v'=1\) and its value at \(\sigma\) is trivial by the
choice of lift. Thus \(b_0(0)\) is even. Under the hypotheses
of (2), \(b'\) and \(d'\) belong to \(2D\), so \(d'b'=2b'=0\).
Finally \((1-\chi(\sigma))/2\equiv2\bmod4\). This proves (2),
including for nonreduced coefficients.

## Computing the dyadic matrices

We give details of the radical calculation fixing the frame and
the signs. Use roots \(0,5,3\bmod8\) in order, and the halves
of (17). Choose the differences at the first root with square
roots \(j\sqrt{-(a_1-a_i)}\) and those at the second root with
rational square roots. The resulting Weil pairing is checked
in the replay, using its chosen roots. We have
\(M=\operatorname{diag}(\chi,1)\bmod4\) on this group. Put
\(g=\sqrt5=2o'-1\), where \(o'^2-o'-1=0\) in the unramified
quadratic extension. In \(L_0=\mathbb Q_2(g,j)\) write
\[
 -d_i=(-1)^{s_i}5^{l_i}c_i^4,\qquad c_i\in\mathbb Z_2^\times .
\]
For \(x,y\) respectively the pairs \((s_i,l_i)\) are
\((1,3),(0,0),(0,1)\) and \((0,2),(1,3),(0,3)\).
Take the square roots \(j^{s_i}g^{l_i}c_i^2\), changing the
third sign for \(x\). Dividing them by \(j\) gives the
product-normalised roots of \(d_i\).

For (17) let \(k^-\) denote the exponent triple for \(-d\)
and \(f\) the sum of its three auxiliary bits. For the spin
calculation use \(\epsilon\) as above. The exact readings are

| Variable | Generator | \(k^-\) | \(f\) | \(\epsilon\) |
|---|---|---|---:|---:|
| \(x\) | \(\tau\) | 302 | 0 | 1 |
| \(x\) | \(\Phi\) | 301 | 1 | 0 |
| \(x\) | \(\sigma\) | 200 | 1 | 0 |
| \(y\) | \(\tau\) | 030 | 0 | 0 |
| \(y\) | \(\Phi\) | 233 | 0 | 1 |
| \(y\) | \(\sigma\) | 020 | 0 | 0 |

For reproducibility, each auxiliary radicand and \(\gamma\)
is checked to be a square times \(j^l g^m\eta^n\) with binary
exponents and \(\eta=1+4o'\). The square root of \(\eta\)
gives the unramified quadratic extension of \(L_0\) by the
separable reduction of \(X^2+X-o'\). Its Frobenius ratio is
\(b g/\eta\) where \(b^2=-11/5\) and
\((bg-1)/2\equiv o'\bmod2\). Indeed the norm of \(\eta\) is
\(-11\), and squaring the residue of \((\sqrt\eta-1)/2\)
adds the residue of \(o'\). Inertia fixes this root. The
ratios for the square roots of \(j,g\) are
\((j^{-1},1,-1)\) and \((1,j,1)\), in generator order.
These determine the signs by the displayed radical equations.
For the quaternion calculation the scalar ratios before the
sign, in order, are the appropriate axis component of
\(l+p_{\rm pure}/p_0\times l\), the other axis component of
\(p_{\rm pure}/p_0\), and 1. The first two axes for \(x\)
are one and two, interchanged for \(y\).

The precision check here is local. The replay starts with 85
binary digits and verifies the relative square errors at
valuation greater than 40 in \(L_0\), where 2 has valuation 2.
Hensel lifting the relative error at 1 changes the root ratio
by a term of valuation greater than 38. The final ratios to
distinguish \(1,-1\) are checked with absolute precision above
30 and distance valuation above 12 to the selected sign.
Only congruences with these margins are used. The auxiliary
linear Kummer factors are read by valuation and odd part in
the sextic field, using the same generators as in (16).

To spell out the matrix test, put \(e=1\) for even \(o\) and
0 otherwise. For \(X,Y\) the three odd parts of the correcting
classes \(2\pi u,-w\) are
\[
 \begin{array}{c|cc}
     &2\pi u&-w\\\hline
 e=1&(7,5,1)&(7,7,3)\\
 e=0&(1,3,7)&(7,5,7)
 \end{array}
\]
and \(2u\) has parts \(5,7,3\). On \(\tau\) read 3 and 7
as one and on \(\Phi\) read 3 and 5 as one. Before adding
twice these corrections, the two linear matrices are
\[
 \begin{array}{c|cc}
       &Z_u&Z_v\\\hline
 \tau  &3N_1+2N_3&3N_2\\
 \Phi  &3N_1+N_3+2I&2N_1+3N_2+3N_3
 \end{array}
\]
where \(N_1=E_{12},N_2=-E_{21},N_3=\left(\begin{smallmatrix}
-1&1\\-1&1\end{smallmatrix}\right)\).
Including the \(\pi\delta\) twist in the quadratic terms,
the \(x,y\) corrections at \(\tau\) are
\(I+m_1+\bar N_1,m_2\), and at \(\Phi\) are \(C+m_2,C\).
Use the corresponding one in each \(D_t\) and both in the
last quotient. The omitted cubic or mixed terms are in the
socle. In particular for the last quotient we may lift these
lower entries arbitrarily to \(D_*\), because **every factor
of a minor lies in the radical**.

For both embeddings and each of the three targets the replay
multiplies the matrices in the Smith algebra and finds
\[
 \operatorname{adj}(H)H=\operatorname{adj}(J')J'
                =\operatorname{adj}(H)J'=0
\]
using the actual projected root \(\alpha=\beta_i\). All three
equalities on the last quotient hold in \(D_*\) itself. By
the determinant these give the individual trace equations
and all the mixed minors. In particular the unique good-trace
class has zero minor defects in \(T/4T\): the three projections
and (19) jointly separate the remaining socle, and (15)
already gives the lower point.

On \(D_t\) we must also verify the third matrix on the lift
itself. The projected \(\beta_i^2\) is one modulo two. At
\(\sigma\) the linear matrices after the corrections are
\(2\bar N_1,2\bar N_2\), respectively. The quadratic term
is zero. The fourth-root high bits for \(d\) give \(m_1\)
for \(x\) and \(m_2\) for \(y\) since division by \(j\)
shifts all three high bits together. The adjustment by
\(h_3\) adds \(\bar N_3\) in both cases, since the valuation
parities are \(0,0,1\). Thus the actual matrix on \(\sigma\) is
\[
  I+2aI+2x\bar N_1+2y\bar N_2+
       t^3\begin{cases}\bar N_2&t=x,\\ \bar N_1&t=y.\end{cases}
\]
This is \(I+2H\) by the basis products, as the checker also
verifies. Now (2), uniqueness in the framed theorem and
generation by the three lifts give finite flatness and both
ordered conditions on each \(D_t\).

## The one remaining line

Intersect the kernels on \(T/4T\) of (15), (19) and the two
new solutions. By the [largest marked quotient criterion](HECKE_BIANCHI_MARKS.md#the-full-image-and-the-local-tests)
the good-trace class passes the full marked test modulo
\(\lambda\). The resulting map is surjective by generation
and identifies the doubled products by (18), hence gives the
stated length-27 isomorphism. The integral bound follows from
\(\mathfrak o\subseteq 2L\), \(\ell(2L)=16\) and
\(\dim(2L/4L)=6\), since only one dimension remains in the
latter. Here \(L=T_{\rm tors}\) and \(4T\cap L=4L\).

For the last lift start with the actual good-trace class over
\(T/4T\). The minors pass as just proved. Its other thirteen
defects take values in the socle line. Now the
[rank-thirteen correction calculation](HECKE_BIANCHI_MARKS.md#linear-corrections-for-every-small-step)
shows that a change in the fourteen readings can cancel **any**
such list of defects. The solutions are an affine line over
\(\mathbb F_2\) with the direction given in the theorem.
Every such change is realised by a trace-zero cocycle with
coefficients in \(\mathbb F_2\lambda\). Each resulting map is
surjective since the image already generates modulo two,
and hence an isomorphism by (18). Conversely every isomorphism
with the stated reductions and local data gives one of these
lifts, and the fourteen readings determine it by strict
uniqueness. This proves the theorem. \(\square\)

The unresolved calculation is the **absolute** list of thirteen
defects on \(D_*\), or equivalently on \(T/4T\), for the class
with the Hecke traces. The rank calculation proves existence
after changing traces. It gives no reason for the required change
to be zero. In (1) the obstruction to using the same formula
directly on \(D_*\) is explicit: \(2x^2=2y^2=q\ne0\).
A binary choice of the degree-two coefficients there leaves
an undetermined contribution on the line. In terms of the
[six integral tests](HECKE_BIANCHI_MARKS.md#six-small-quotients-for-the-integral-test),
the two functional readings \(0101,0011\) already settle the
last two columns at precision four by intersection with (19).
The second column detects the remaining line.

## Replay

From the [replay directory](hecke-slice-profiles/replay/check_bianchi_cubic.py)
with the prerequisites of the [mod-four check](HECKE_BIANCHI_MARKS.md#a-marked-comparison-modulo-four)
run

    OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_cubic.py

The checker reconstructs the projected symbols and compares the
Smith products with the stored table. Its labels \(10,12,8\)
encode the three binary functionals with the first bit least
significant. The last label checks traces only on the quotient
by \(q\), and the dyadic minors on the full coefficient ring.
The global cocycle identities, the local implications and the
argument passing from these calculations to ring maps are written
proofs.
