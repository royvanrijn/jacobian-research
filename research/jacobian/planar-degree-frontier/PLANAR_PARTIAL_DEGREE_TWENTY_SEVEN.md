# Common partial degrees through twenty-seven

**Theorem PlanarCommonPartialDegreeTwentySeven.**
Let \(P,Q\) be polynomials over a field of characteristic zero
with \(P_xQ_y-P_yQ_x\) a nonzero constant. If their degrees in
one common variable are both at most \(27\), they generate the
polynomial ring in two variables. No degree bound in the other
variable is needed.

The [degree-26 reduction](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#finishing-the-partial-degree-bound)
leaves just \((18,27)\). Two different appearances of
the corner with first coordinate nine matter here.

* At \((9,24)\) the trace of \(Q^2\) bounds the number of roots
  of the leading factor and forces the degree pair \((72,108)\).
  We verify admission to the polynomial system of Guccione,
  Guccione, Horruitiner and Valqui (GGHV), Theorem 5.1, and give
  the coefficient proof for the case used.
* At \((9,36)\) an opposite chart and the scalar edge give
  exactly the finite system of Niedbala Giraudin for the
  single-root degree-135 shape. We check that system directly.

There is no appeal here to completeness of a list of total degrees
or of complete chains. In particular we need neither minimality
nor the enumeration step in the [separate degree-135 chain
argument](sources/niedbala-giraudin-2611.00944v1.pdf).

## The two scalar edges

**Proposition PlanarEighteenTwentySevenCorners.**
For a hypothetical noninvertible pair of \(x\)-degrees \(18,27\),
normalize the leading coefficients to \(h(y)^2,h(y)^3\) with
\(h\) monic. In the frame below one of the following holds.

1. Every root of \(h\) has multiplicity \(3,6\) or \(24\),
   with at least one of multiplicity \(24\). At each root of
   multiplicity \(24\), translated to zero, the primitive face
   has direction \((3,-1)\) with common base proportional to
   \(x(xy^3-c)^8,\ c\ne0\).
2. We have \(h=y^{36}\) after translation, and the face of
   direction \((9,-2)\) has common base proportional to
   \(x(x^2y^9-c)^4,\ c\ne0\).

Work over an algebraic closure. Use the same
[standardization as for partial degrees sixteen and twenty-four](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#standard-corners).
The simultaneous shear gives total degrees \(2(9+d),3(9+d)\)
for \(d=\deg h\). By the degree-100 bound used in the
[proof through twenty-three](PLANAR_PARTIAL_DEGREE_TWENTY_THREE.md#reduction-to-three-primitive-corners),
\(d\ge25\). The axial equation
\(B_0'-(h'/9h)B_0=1\) gives a root of multiplicity \(>9\)
and forbids multiplicity nine. Translate any such high root to
zero. We use the [standard-corner argument](SMALL_PARTIAL_GCD_STANDARD_CORNERS.md#planar-pairs)
of Guccione, Guccione and Valqui (GGV) with this choice.
Here and below the numbers for GGV refer to
[arXiv:1401.1784v3](https://arxiv.org/pdf/1401.1784v3).

Let \((i,j)\) be the primitive corner and \((u,v)\) its mate
endpoint. We have \(4\le i\le9,\ i<j\le i(i-1)\) and
\(\gcd(i,j)>2\). The reduced mate denominator
\(q=i/\gcd(i,u)>2\) divides nine, trivially for \(i=9\)
and by propagation to the last corner when \(i<9\).
This leaves \(i=6,9\), so by GGV Theorem 7.11 the sum is
greater than twenty. If \(q=9\), then \(i=9\) and
Corollary 7.10 forces \(d=j\) with one root.
For each \(2\le u<i\), require \(v=ju/i\) integral,
reduce \((v-1,1-u)\) to the primitive direction
\((\rho,-b)\) with \(\rho\le i\), and solve
\(\rho k-bk'=\rho i-bj\) for \(0\le k'<k<i\)
by Proposition 6.4. The table gives all rows. Its last column
bounds the maximum multiplicity at a nonzero root on that face.

| \((i,j)\) | \(u\) | \((\rho,-b)\) | \((k,k')\) | Lower bound |
|---|---:|---|---|---:|
| \((6,15)\) | 4 | \((3,-1)\) | \((1,0)\) | 2 |
| \((9,12)\) | 3 | \((3,-2)\) | \((1,0)\) | 4 |
| \((9,15)\) | 3 | \((2,-1)\) | \((2,1)\) | 4 |
| \((9,21)\) | 3 | \((3,-1)\) | \((2,0)\) | 4 |
| \((9,24)\) | 6 | \((3,-1)\) | \((1,0)\) | 2 |
| \((9,27)\) | 2 | \((5,-1)\) | \((4,2)\) | 5 |
| \((9,36)\) | 2 | \((7,-1)\) | \((4,1)\) | 5 |
| \((9,36)\) | 4 | \((5,-1)\) | \((2,1)\) | 3 |
| \((9,36)\) | 7 | \((9,-2)\) | \((1,0)\) | 2 |
| \((9,45)\) | 2 | \((9,-1)\) | \((4,0)\) | 5 |
| \((9,63)\) | 4 | \((9,-1)\) | \((2,0)\) | 3 |
| \((9,72)\) | 8 | \((9,-1)\) | \((1,0)\) | 2 |

Put \(\lambda=\rho/b,\ L=\lambda i-j,\ t=xy^\lambda\).
Work in Laurent polynomials in \(y^{1/b}\) with polynomial
variable \(t\), using \(y\) as the differentiation variable.
The common base is \(y^{-L} f(t)\) with \(\deg f=i\) and
\(f=t^k H(t^b), H(0)\ne0\), by the two endpoints.
In every row \(\gcd(i,k)=1\). Thus the
[local identity and first scalar edge](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-polynomial-identity-local-to-the-primitive-edge)
apply with \(\lambda\) in place of its integer parameter.
Here are the details concerning the fractional lattice.

Normalize the face powers to \(2,3\) with common base as above.
Subtract lower abstract powers from \(Q^2-P^3\) until its
weight is \(L+\lambda-1\). Indeed any higher top
\(y^{-w}V(t)\) commutes and requires \(V\) proportional to
\(f^{w/L}\). The orders at zero and infinity force \(w/L\)
integral, hence in \(\{2,3,4,5\}\), removable by \(P,Q,P^2,PQ\).
A smaller weight cannot produce the leading bracket with \(P\).
The resulting top is \(y^{-(L+\lambda-1)}fB\), where
\[
             L B'-(\lambda-1)(f'/f)B=\text{nonzero constant}.
\]
It has polynomial \(B\) with simple zeros at each root of
\(f\), by comparing orders in this equation. Thus
\(\deg B=i(\lambda-1)/L=u\), giving the last column
\(\lceil(i-k)/(u-1)\rceil\). The maximum multiplicity \(m\)
is at most \((i-k)/b\) by the \(b\)-fold symmetry.

In each row \(L/m<\lambda-1\) even at the lower bound.
Around a maximal nonzero root write \(t=c_0+\tau\).
At slope \(s\) the first two weights are \(2E,3E\) with
\(E=L-ms\), until a tie, and the third polynomial has the
term of weight \(E+\lambda-1-s\) of \(\tau\)-degree \(m+1\).
The same order comparison as in the
[scalar test](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#double-roots-and-the-family-f2)
applies. At a commuting tie the third weight cannot be higher,
since \(E(m+1)/m<E+\lambda-1-s\). The degree-\(m\)
common polynomial must have only one root since the third
coefficient has degree at most \(m+1\) and vanishes at each
root to at least its multiplicity plus one. Translation removes
the tie, with \(bs\) integral by adjacent powers. There are
only finitely many such slopes before \(L/m\), where the
bracket would be impossible. Hence there is a scalar tie at
\[
        s=\frac{5L-\lambda+1}{5m-1},\qquad
        E(2p q'-3p'q)=J(P,Q)
\]
for the coefficient polynomials of degrees \(2m,3m\) in
\(\xi=\tau/y^s\), after the translations. The reduced
denominator of \(bs\) divides \(2m\) or \(3m\), since both
polynomials cannot vanish at zero.

The [arithmetic check](verify_partial_twenty_seven.py)
leaves just
\[
          (j,\rho,b,m,s)=(24,3,1,8,1/3),\quad (36,9,2,4,1).
\]
In each case \(m=\deg H\). In the second case \(q=9\).
In the first case \(q=3\). If the vertical face has positive
length, GGV Theorem 7.6 propagates this divisor to the last
power, so all multiplicities in \(h\) are divisible by three.
Repeating at any other high root proves the proposition.

## The trace at multiplicity twenty-four

**Proposition PlanarEighteenTwentySevenTrace.**
In the first case \(h\) must have exactly two roots with
multiplicities \(24,3\).

Write \(r\) for the number of roots of multiplicity \(24\).
There are at least two distinct roots since \(d\ge25\).
The axial equation gives \(D=\deg B_0=d/9\) by comparison
at infinity. For the flipped variables \(X=y,Y=x\) the
vertical mate is a scalar multiple of \(Y B_0(X)\).
A difference would involve \(h^{1/9}\), impossible in the
Laurent ring by multiplicity \(24\). The normalized start
\((d,9)\) has \(d>9\) and the mate starts at \((D,1)\).
The total and \(Y\)-degree ratios are \(2:3\).
Thus the [opposite chart argument](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#the-remaining-cover-and-the-degree)
applies with denominator nine in GGV Corollary 7.4.
In detail, every first tie at weights \((1,-s)\) from ordinary
degree up to \(s<D\) has commuting tops since \(5(d-9s)>1-s\).
The monomial of exponent \((2d,18)\) has positive weight on
the entire interval from \((0,1)\) to that direction.
An eighteenth power with \(Y\)-degree eighteen is a translated
monomial. The corresponding integral shift in \(Y\) preserves the
vertical forms, their mate and both degree ratios, and the next
slope is larger. Thus \(x=v^D z+g(v),\,y=1/v\) gives regular
outputs with full degree for the first at zero. We can apply the
[fibre trace bound](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#a-trace-bound)
to \(R=\operatorname{Tr}_{P=p_0\,/\,y}(Q^2)\).

### Low roots give no poles

Translate a root of multiplicity \(k=3\) or \(6\) to \(y=0\).
At weight \((1,-s)\) the initial exponents are
\(2(9,k),3(9,k)\) for small positive \(s\).
There can be no first tie for \(0<s<1\). Otherwise the
tops commute by \(5(9-ks)>1-s\) and have a common base
\(x^{9-ks} f(x^sy)\) with \(\deg f=k\). It has at least
two distinct roots, since a translated pure power with a tie
would force integral \(s\). The
[rational primitive test](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side)
requires \(B'-\lambda(f'/f)B=1\) for a rational \(B\), where
\(0<\lambda=(1-s)/(9-ks)<1/k\). No finite pole is possible,
and \(B\) has at least two zeros, forcing \(\deg B=k\lambda\),
a contradiction. In particular at \(s=1\) the weights are at
most \(2(9-k),3(9-k)\).

Consider any sheet at this point on the generic fibre.
If \(x\) is bounded then \(Q\) is regular. Otherwise expand
\(y\) as a Puiseux series in \(1/x\) over the algebraic closure
of the generic level field. Its order is at least one, since a
smaller positive order would give a tie in \(P-p_0\) while the
anchor has positive weight. Differentiating the series in \(p_0\)
at fixed \(x\) gives \(1/P_y=O(x^{-1})\). Indeed the coefficient
derivation extends uniquely to the algebraic closure in
characteristic zero and preserves the bound termwise.
At fixed \(p_0\) we therefore have
\(dQ/dx=-J(P,Q)/P_y=O(x^{-1})\). A pole of \(Q\) would give
a nonzero leading term with exponent greater than \(-1\)
in this derivative. This rules out every low-root contribution.

### High roots give poles of order two

At a root of multiplicity \(24\), translated to zero, write
\(t=xy^3,\ y=w^3,\ t=c+w\xi\). There is no intervening shift.
The reduction of \(y^6(P-p_0)\) is proportional to
\(t^2(t-c)^{16}\). Two sheets have bounded \(x\) since
\(P(x,0)\) is quadratic. On the other sixteen,
\(w^2(P-p_0),w^3 Q\) reduce to the scalar pair \(p,q\).
The powers of \(\xi\) in them are \(1,0\bmod3\), respectively.
Thus \(p=\xi E(\xi^3),\ q=F(\xi^3)\) of degrees \(16,24\)
with
\[
           2tEF'-(E+3tE')F\in k^\times .
\]
Here \(t\) inside this equation is the argument of \(E,F\).
The scalar bracket gives simple roots of \(p\), so \(E(0)\ne0\).
Scale the argument and outputs for the nonvanishing test so
that \(E,F\) are monic and \(E(0)=1\).

We claim
\[
   \sum_{p(\beta)=0} q(\beta)^2
    = F(0)^2+3[t^4]\big(F^2 E'\bmod E\big)\ne0 .              \tag{2}
\]
The equality follows by interpolation at the five roots of \(E\).
For a certificate put \(E=1+at+bt^2+ct^3+dt^4+t^5\).
For \(j=7,\ldots,0\) the coefficient in degree \(5+j\) of
the bracket equation determines \(F_j\) with multiplier
\(2j-16\). The top coefficient cancels. The four remaining
coefficients of positive degree and the proposed zero value
in (2) generate the unit ideal over \(\mathbb Q[a,b,c,d]\)
by the exact calculation below. This tests all possible
scalar pairs without an assumption about their conjugacy.

Every root lifts separately, so \(y^2 R\) is regular and
nonzero at this point, by (2) before the harmless scalings.
Thus the total pole order is \(2r\). The trace lemma yields
\[
                 2r\ge d/9-1,\qquad d\ge24r .
\]
Consequently \(r\le1\) since \(6r\le9\), and \(r=1\).
We have \(25\le d\le27\) and \(9\mid d\), so \(d=27\),
leaving exactly one further root of multiplicity three.

## The equality case of the trace bound

**Proposition PlanarEighteenTwentySevenEqualityExclusion.**
The multiplicities \(24,3\) cannot occur.

Put the first root at zero, the second at \(a\ne0\).
Use the opposite chart just proved with \(D=3\). Write
\[
 v=1/y,\qquad x=v^3(Z+c)+g(v),\qquad X=v-1/a,\quad Y=Z
\]
where \(g\) has largest exponent at most two and \(c\)
is the primitive nonzero root at zero. The outputs in \(X,Y\)
are polynomial and the bracket is a nonzero constant times
\(X+1/a\). For the member of ratio \(m=2,3\) every monomial
\(X^iY^j\) satisfies
\[
              i\le3m,\qquad 3i-j\le m,\qquad j-i\le6m.       \tag{3}
\]
Indeed \(t=xy^3=Y+c+g(v)/v^3\) with correction of order
at least one in \(y\). Before translating \(v\), the first
bound is the primitive weight and the second is the scalar
weight at \(t=c\), with slope \(1/3\). Both survive translation.
For the third bound use the low-root weight at \(s=1\)
proved above for \(k=3\). In the \(x^j\) coefficient this
requires order at least \(j-6m\) in \(y-a\). Here \(X\) is
a local parameter, and substituting an affine function of \(Y\)
with regular coefficients for \(x\) preserves the bound.

The \(X^{3m}\) coefficient is proportional to
\((Y+c)^m Y^{8m}\) by the primitive face. Rescale \(Y\)
and the two outputs to take \(c=1\) and these coefficients
monic. We have entered the system of
[GGHV, Theorem 5.1](https://arxiv.org/pdf/2204.14178v1)
with bracket \(\kappa X+\kappa_0,\ \kappa\ne0\).
Here is a self-contained verification of the needed obstruction
following Section 5, with the centering and negative-coefficient
elimination made explicit.

### The first Laurent remainder

Let \(h=Y^8(Y+1)\) in this section and let \(C=P^{1/2}\)
with leading term \(hX^3\), in the Laurent field at \(X=\infty\)
over \(k(Y)\). In \(Q-C^3\), any highest exponent \(j>-4\)
must have coefficient proportional to \(h^{j/3}\), by the
bracket with \(P\) in degree \(j+5>1\). Hence \(3\mid j\)
by the simple zero of \(h\) at \(-1\). Subtract the corresponding
multiple of \(C^{j/3}\) and repeat. We can subtract a multiple
of \(P\) and a constant from \(Q\), and absorb a term
\(\alpha C\) by replacing \(P\) by \(P+2\alpha/3\)
and taking its new square root. Indeed this changes \(C^3\)
by \(\alpha C+O(C^{-1})\), with the next term proportional
to \(C^{-1}\). These operations preserve (3) and the bracket.
We obtain
\[
           Q=C^3+\lambda C^{-1}+F X^{-4}+O(X^{-5}).
\]
The coefficient of \(X\) in the bracket gives, for \(f=h^2F\),
\[
           6 f'-4(h'/h)f=\kappa .
\]
The homogeneous solution is proportional to \(h^{2/3}\)
and hence is not rational unless zero. Substitution gives
\[
 f=Y(Y+1)g_1,\qquad
 g_1=-\frac{\kappa}{910}
       (35-42Y+54Y^2-81Y^3+243Y^4).
\]
The quartic is squarefree and nonzero at \(0,-1\).

### Centering and elimination

Put \(D=h^5 C(X/h^2,Y)\), monic of degree three in \(X\)
as a Laurent series. Its square is polynomial since
\(D^2=h^{10}P(X/h^2,Y)\) and the leading coefficient of \(P\)
is \(h^2\). Thus every coefficient of \(D\) is polynomial in \(Y\)
by monic square-root recursion. If \(D_2=[X^2]D\), center by
\(X\mapsto X-D_2/3\). The factor \(1/3\) is necessary for
the monic cubic, correcting the translation printed after
(5.8) in GGHV v1. Denote the centered series by
\[
         T=X^3+AX+B+C_1 X^{-1}+D_1 X^{-2}+E_1 X^{-3}+\cdots .
\]
For \(k\ge0\), the coefficient of \(X^{3-k}\) in \(T\)
has order at zero at least \(13k\) and degree at most \(17k\)
in \(Y\). To see this, (3) gives bounds \(16-3k,18-k\)
on the order and degree of \([X^{6-k}]P\). Multiplying by
\(h^{2k-2}\) in \(D^2\) gives \(13k,17k\).
The bounds add under products, so they pass to the monic
square root and the centering, since \(D_2\) has bounds
\(13,17\).

Substitute \(X/h^2\) in \(Q\), multiply by \(h^{15}\)
and apply the same translation. The result is polynomial
in \(X\), so the negative powers through \(X^{-4}\) of
\[
          T^3+\lambda h^{20}T^{-1}+K X^{-4},
          \qquad K=h^{23}F=h^{21}f
\]
vanish. The inverse term contributes only at \(X^{-3}\)
in that range, by centering. Eliminating the coefficients
of \(X^{-4},\ldots,X^{-10}\) in \(T\) by the zero coefficients
of \(T^2\) in degrees \(-1,\ldots,-7\), set
\[
        p=AC_1^2+2C_1E_1+D_1^2,\qquad q=BC_1^2-2D_1E_1 .
\]
The coefficients of \(T^3\) in degrees \(-1,-2,-4\)
are respectively \(3p/2,-3q/2,-3(C_1^2D_1+Bp-Aq)/2\).
Thus \(p=q=0,\ 2K=3C_1^2D_1\).
Multiplying \(D_1p+C_1q=0\) by \(27 C_1^6\) gives
\[
             8K^3+18AK C_1^6+27BC_1^9=0.
\]
Write \(A=Y^{26}a_1,\ B=Y^{39}b_1,\ C_1=Y^{52}c_1\).
Since \(K=Y^{169}(Y+1)^{22}g_1\), cancel \(Y^{507}\) to get
\[
  8(Y+1)^{66}g_1^3+18a_1(Y+1)^{22}g_1 c_1^6+27b_1 c_1^9=0 .
\]
Hence \(c_1\ne0\) and \(c_1^6\) divides \((Y+1)^{66}g_1^3\).
Squarefreeness implies \(c_1\) is a scalar times \((Y+1)^k\).
If \(k\ge8\), the first term alone has lowest order at \(-1\).
If \(k\le7\), the other two degrees are at most \(76,75\)
since \(\deg a_1\le8,\ \deg b_1\le12\), while the first has
degree \(78\). This proves the exclusion.

## The single-root degree-135 system

**Proposition PlanarEighteenTwentySevenSingleExclusion.**
The second case of the corner proposition cannot occur.

The opposite edge again admits the full chart, now with \(D=4\).
In the flipped variables \(X=y,Y=x\) use the primitive direction
\((-2,9)\) with normalized start \((36,9)\). Its mate is given
up to a scalar by \(y^{-7/2}B(t)\) from the corner proof with
\(t=xy^{9/2}\). It belongs to the Laurent ring in \(X\) with
polynomial \(Y\) since \(B\) is odd. Indeed \(f\) is odd, the
inhomogeneous equation is preserved by \(B(t)\mapsto-B(-t)\),
and a difference proportional to \(f^{7/9}\) is impossible at
zero. Thus this is the unique mate after scaling. It starts at
\((28,7)\) since \(\deg B=7\). The denominator in GGV
Corollary 7.4 is nine. The degree ratios are \(2:3\), and
preceding integral translations up to slope three leave this
primitive edge unchanged. Exactly as for the opposite chart
above, the exponent \((72,18)\) has positive weight on the
interval to each prospective tie at \((1,-s)\), \(-1\le s<4\),
and \(5(36-9s)>1-s\). Therefore the substitutions
\[
             x=v^4 z+g(v),\qquad y=1/v
\]
make the outputs polynomial in \(z,v\), with \(g\) Laurent
of highest exponent at most three.

Here the two sides can be combined without additional
normalization. In the weight with \(z,v\) of weights \(1,2\),
the member of ratio \(m\) has top proportional to
\(z^m(z^2-cv)^{4m}\), by the primitive face and the strict
bound on \(g\). Near either root \(\alpha^2=c\) of the
primitive factor in \(t\), put \(y=w^2\). The scalar test
gave slope one with at most an intervening half-integral
translation, so for a constant \(d_1\) use
\[
 t=\alpha+d_1 w+w^2\xi,\qquad
 z=\alpha/w+d_1+w\xi+O(w^2),\qquad
 \zeta=(z-d_1)^2-cv=2\alpha\xi+O(w).
\]
The output has pole order at most \(m\) in \(w\) coefficientwise
in \(\xi\), because \(L-4s=1/2\). In the polynomial ring
\(k[z,\zeta]=k[z,v]\), the highest power \(z^i\) of a nonzero
polynomial has coefficient reducing to a nonzero polynomial
in \(2\alpha\xi\). Hence its pole order is exactly \(i\).
The \(z\)-degree of the output in this ring is at most \(m\),
and its weighted top is proportional to \(z^m\zeta^{4m}\).

Shift \(z\) by \(d_1\) to center the square. The bracket in
\(z,v\) before the shift was \(-J(P,Q)v^2\).
Use \(x\) now for \(\zeta\), and order the outputs by ratios
three and two, writing them as \(U,V\). We have reached
the following system, allowing a constant \(\delta\) to
accommodate subsequent translations of \(x\).
\[
 \begin{aligned}
 U&=u_3 z^3+u_2 z^2+u_1 z+u_0,&
    (\deg u_i)_{i=3,2,1,0}&\le(12,12,12,13),\\
 V&=v_2 z^2+v_1 z+v_0,&
    (\deg v_i)_{i=2,1,0}&\le(8,8,8),\\
 U_zV_x-U_xV_z&=J(z^2-x-\delta)^2,& J&\ne0 .
 \end{aligned}
\]
The degrees of \(u_3,v_2\) are exactly \(12,8\).
The strict exclusions of \(x^{13}z\) and \(x^9\) in the two
respective members follow from the single weighted top.
These are (S1) and (S2) of [Niedbala Giraudin, Section 5](sources/niedbala-giraudin-2611.00733v2.pdf).
The argument above does not use a prescribed successor direction.

### The two exact ideal calculations

Scale both outputs to make \(u_3,v_2\) monic. Translate \(x\)
to remove the degree-seven term in \(v_2\). The \(z^4\) equation
is \(3u_3 v_2'-2u_3'v_2=J\).
For \(J=1\) the nineteen coefficient equations in the nineteen
free coefficients give a quotient of dimension nineteen as a
rational vector space. Thus there are at most nineteen geometric
solutions. In the gauge of Lemma 5.1 of the same preprint, take
\[
 v_* = x^8+21x^6+22x^5+\tfrac{1183}8 x^4+423x^3
        +\tfrac{6721}{16}x^2+\tfrac{13679}8x+\tfrac{268777}{256}.
\]
The monic \(u_*\) obtained by cancelling the coefficients of
degrees \(18\) down through \(7\) has constant bracket
\(J_*=2^{19}\cdot27\cdot19\). The coefficient of \(x^i\)
in \(u_*\) enters degree \(i+7\) with multiplier \(24-2i\).
Replacing \(x\) by \(\nu x\) and restoring monicity multiplies
\(J\) by \(\nu^{-19}\). The nineteen choices
\(\nu^{19}=J_*\) yield distinct degree-six coefficients
\(21\nu^{-2}\) in the second member and exhaust the solutions.
Consequently any nonzero \(J\) is covered by this one orbit.
The rescaling is realized on the full system by
\((z,x)\mapsto(\mu z,\mu^2x)\), \(\mu^2=\nu\), and monic
rescaling of the outputs.

Fix this representative. Subtract a multiple of \(V\) from
\(U\) to remove degree eight in \(u_2\) and add constants to
kill \(u_0(0),v_0(0)\). The remaining bracket identity gives
82 equations in 56 variables including \(\delta\).
The [checker](verify_partial_twenty_seven.py) forms them all
by differentiation and compares the reduced Gröbner basis
over the rationals with \(\{1\}\). This is the simultaneous
system check in Section 5, with no choice of pivots or use of
the alternative elimination in five variables. Hence the
normalized system is impossible in characteristic zero.

## Conclusion and scope

The two exclusions and the trace proposition exhaust the
corner proposition. This gives PlanarCommonPartialDegreeTwentySeven
by the previous reduction, descending generation by faithful
flatness.

**Corollary PlanarTwoDegree135Shapes.**
The degree-135 exclusions in [Hexagon 2611.00733v2](sources/niedbala-giraudin-2611.00733v2.pdf)
and [Hexagon 2611.00944v1](sources/niedbala-giraudin-2611.00944v1.pdf)
follow under their respective Standing Data 1.1.

For the first, the face bound \(9i-2j\le9m\) and
\(i+j\le45m\) imply \(i\le9m\), with equality attained.
The same applies for the other ratio \(n\). In the second,
the starting point of the actual complete chain is
\(A_0=(9,36)\). By [GGHV, Theorem 2.20(6)](https://arxiv.org/pdf/1708.07936v1)
it is \(\operatorname{en}_{1,0}(P)/m\).
Thus \(\deg_x P=9m\). The degree ratio in GGV Definition 4.3
gives \(\deg_x Q=9n\). Both pairs would therefore be invertible
by the theorem, impossible since the total degrees \(90,135\)
do not divide one another, by the [Division Lemma, Section 2](../monodromy-theory/sources/chau-jung-theorem-math-0408077.pdf).
For this last step embed the field generated over the rationals
by the finitely many map and inverse coefficients into the complex
numbers. This route to the second exclusion needs no list of
possible successor chains. The first coordinates used here
belong to actual normalized pairs. The argument does not turn
the numerical total degrees alone into a common partial bound.

**Corollary WeylCommonDifferentialOrderTwentySeven.**
Two elements of the first Weyl algebra in characteristic zero
with nonzero scalar commutator generate if their differential
orders are both at most \(27\). As in the
[order-26 transfer](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#transfers),
power subtraction reduces a proper pair to nondividing orders
and the center transfer gives an impossible noninvertible
planar pair.

**Corollary HessianDirectionalDegreeTwentySeven.**
Under Tang's retained complex structural alternative, a
complex polynomial in four variables with nonzero constant
Hessian determinant has invertible gradient if its derivatives
of order \(28\) in three independent constant directions
are constant. The same [cotangent argument](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#transfers)
bounds both planar partial degrees by \(27\) in a nonzero
projected direction.

## Arithmetic replay

Run `python3 verify_partial_twenty_seven.py` here with SymPy
and Singular on the search path. The internal run used Python
3.12.3, SymPy 1.14.0 and Singular 4.3.2. The checker enumerates
the corner rows and scalar denominators, verifies the unit
ideal for (2), expands the centered series and tests the quartic,
then checks the leading dimension and unit ideal for the
degree-135 system. It uses exact rational coefficients with
degree reverse lexicographic order in Singular. These arithmetic
checks do not verify the written normalization arguments.
The result concerns bounded partial degrees and does not
establish an unrestricted Jacobian conjecture.
