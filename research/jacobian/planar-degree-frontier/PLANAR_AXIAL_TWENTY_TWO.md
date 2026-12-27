# Five coefficients at infinity exclude twenty-two axial roots

**Theorem PlanarAxialTwentyTwoExclusion.**
For a hypothetical noninvertible characteristic-zero planar
Keller pair of partial degrees \(16,24\), the squarefree factor
\(A\) in \(h=A^{28}\) cannot have \(22\) roots. Consequently
its degree \(r\) is even and at least \(26\), and the geometric
degree \(21r\) is at least \(546\).

**Corollary PlanarPartialTwentyFourCutoffTwentyOneEightyFour.**
Over a field of characteristic zero a planar Keller pair with
both partial degrees at most \(24\) in one variable is invertible
if the leading coefficient of every member of partial degree
\(24\) has degree strictly below \(2184\) in the other variable.
The same numerical criterion using differential orders implies
generation by a first Weyl algebra pair with nonzero scalar
commutator.

The main difficulty is a group of seventeen roots in residue
characteristic seventeen. The first sixteen moments of a constant
vector can vanish on the reduced group. The five coefficients at
infinity in degrees \(72\) through \(76\) determine a distance
valuation whose denominator contains \(29\). This separates all
seventeen terms needed to test an arbitrary vector.

## Reduction and proper discs

Work with \(r=2s=22\). Use the
[compulsory collision and contact bounds](PLANAR_AXIAL_SEVENTEEN.md)
with the same notation. In particular take a place over seventeen
where a collision occurs, write \(v(17)=1\), and make the two
axial factors monic in each coordinate. We have
\[
  2AU'-5A'U=t,\qquad
  \sum_{A(x_i)=0} g(x_i)d_i^{-6/5}V_i=0
        \quad(\deg g\le9),\qquad d_i=A'(x_i).
\]
Here \(t\ne0\) and \(\deg U=55\). The scalar entries \(V_i\)
are units after common rescaling. They belong to the scalar
field \(\mathcal L\) of the collision proposition together
with the allowed fifth roots of unity. Its local degree divides
\(4\cdot4\cdot16\) times a power of seventeen.

Descend through balanced groups as in
[the partition proof](PLANAR_AXIAL_SEVENTEEN.md#following-the-contact-through-smaller-groups).
For a terminal proper group \(B\) of size \(7k\), the strict contact
bound forces one of the six earlier rows, with \(k=7,9\).
If the descent stops at the entire group instead, the bound
\(17\min(l-1,\sum_{\ell_i>0}\ell_i)\ge76\) gives the following
five rows. Here \((a,u)\) counts the roots of \(A,U\) in a
child, and exponents indicate repetition.

| Row | Pairs \((a,u)\) |
|---:|---|
| 1 | \((11,2),(5,4)^2,(1,11),(0,17)^2\) |
| 2 | \((8,3)^2,(5,4),(1,11),(0,17)^2\) |
| 3 | \((14,1),(5,4),(1,11)^3,(0,17)\) |
| 4 | \((11,2),(8,3),(1,11)^3,(0,17)\) |
| 5 | \((17,0),(1,11)^5\) |

The [checker](verify_axial_twenty_two.py) uses the same exhaustive
enumeration with \(k=11\). In all rows every child has size
\(m\le17\). Thus the
[distance proof](PLANAR_AXIAL_SEVENTEEN.md#distances-and-the-first-five-rows)
applies. In the coordinate of \(B\) the denominator factors
outside \(B\) are normalized at zero and the numerator of the
logarithmic derivative is \(t_B\), with \(0<\nu=v(t_B)\le1\).
All pairwise differences within a child have valuation
\(\nu/(m-1)\). After removal of the common derivative scale
from outside \(B\), the weight valuation there is
\(-6(a-1)\nu/(5(m-1))\) for \(a>0\).

For proper \(B\) the previous argument needs one more test
degree than is available if all outside roots of \(A\) are
removed. We can retain one term. Put
\[
 L_A=\sum_{x_i\notin B,\ A(x_i)=0}-v(x_i),
 \qquad L_U=\sum_{x_i\notin B,\ U(x_i)=0}-v(x_i).
\]
Let \(\alpha>0\) be the smallest \(-v(x_i)\) outside \(B\).
There is a root \(b\) of \(A\) at this distance because the
siblings of \(B\) in its parent are balanced. Use tests
\[
     g(X)=H(X)\prod_{x_i\notin B,\ A(x_i)=0,\ x_i\ne b}
                          (1-X/x_i)
\]
where \(H\) is integral of degree at most \(j=2k-12\), equal
to two or six. The product reduces to one. The monic equation
has \(v(t)=\nu-L_A-L_U\), and \(v(U(b))\ge-5k\alpha-L_U\).
Thus \(v(d_b)\le\nu-L_A+5k\alpha\) by evaluation at \(b\).
The product in \(g(b)\) has valuation
\(v(d_b)+2k\alpha+L_A-\alpha\), by the factorization of \(d_b\).
Since \(v(H(b))\ge-j\alpha\), the outside term after subtraction
of the common valuation \(6L_A/5\) has valuation at least
\[
                   -\nu/5+(k-1-j)\alpha\ \ge\ -\nu/5.
\]
The two earlier leading tests for the children \((8,3),(11,2)\)
use valuations at most \((-21/25+2/10)\nu\) and
\((-1+2/12)\nu\), respectively. Even the test with the extra
cubic factor for the second \((8,3)\) fits the degree allowance
when \(k=9\). The higher moment proof for \((14,1)\) detects
a valuation at most \((-39/35+10/14)\nu=-2\nu/5\).
All are strictly below the outside bound. The substituted
outside product still reduces to one in the power series there,
so all six earlier contradictions persist.

## The first four top rows

In the five new rows the whole group is used, so \(t_B=t\).
For rows 1 and 2 use the previous
[eleven- and eight-root tests](PLANAR_AXIAL_SEVENTEEN.md#eleven-roots-of-the-first-factor)
through degree two, multiplying also by a cubic vanishing at
one root of the other eight-root child in row 2. The largest
competing magnitudes in units of \(\nu\) are \(3/5\) in both
rows after this multiplication where needed. In row 4 only
powers through degree one are needed for \((11,2)\), since the
two-point groups there are already separated by these powers.
The competing magnitude \(21/25\) is less than \(1-1/12\).

In row 3 normalize the single \(U\)-root of the \((14,1)\)
child to zero and one root of the \((5,4)\) child to one.
The reduced signed product with exponents divided by seventeen
has denominator \(p(X)=X^4(X-1)\), and its numerator has three
simple roots and a double root. Contact at least
\(\lceil76/17\rceil=5\) forces the numerator to be \(p\)
plus a constant. The double root must be \(4/5=11\) modulo
seventeen. Hence
\[
      p(X)-p(11)=(X-11)^2 g(X),\qquad g=X^3+4X^2+X+14.
\]
The exterior factors for \(A\) and \(AU\), normalized at zero,
reduce respectively to
\[
 B=(1-X)^5(g/14),\qquad
 D_e=(1-X)^9(g/14)^{12}(1-X/11)^{17}.
\]
Test with \(X^j(1-X)^2\) for \(0\le j\le7\).
On the \((5,4)\) child this raises the valuations to at least
\((-3/5+2/8)\nu=-7\nu/20\), strictly above \(-2\nu/5\).
The other competitors have valuation at least zero.

Apply the earlier
[fourteen-root coordinate and weight expansion](PLANAR_AXIAL_SEVENTEEN.md#internal-coordinates)
using \(D_e^{-1}\) in the reduced residue equations in place
of \(B_0^{-12}\), exterior \(A\)-factor \(B\), and test multiplier
\((1-X)^2\). The triangular equations for \(\theta/X\) have
the same diagonal since \(D_e(0)=1\). For clarity, if \(F\)
inverts the reduced \(\theta\), the new reduced columns are
the coefficients of
\[
   W_j(Y)=F(Y)^j(1-F(Y))^2
       \left(\frac{F'(Y)}{B(F(Y))(F(Y)/Y)^{14}}\right)^{6/5}.
\]
The checker solves the reduced equations in descending order,
reverts the series, and finds \([Y^{10}]W_6=9\).
Thus column ten is independent of columns zero through five,
which are triangular. The
[frequency argument](PLANAR_AXIAL_SEVENTEEN.md#separation-of-the-first-surviving-terms)
is unchanged and gives the claimed valuation at most
\(-2\nu/5\). This excludes row 3.

## Five coefficients in the last row

**Proposition PlanarAxialTwentyTwoValuation.**
Let monic \(A,U\) of degrees \(22,55\) over a finite extension
of \(\mathbb Q_{17}\) satisfy \(2AU'-5A'U=t\ne0\). Suppose
all roots are integral and their residue classes have counts
\((17,0),(1,11)^5\). Then
\[
                         v(t)=4913/5220.
\]
Here \(v(17)=1\). This assertion uses only the axial equation.

Translate one of the seventeen roots to zero. The same contact
argument gives five outside centers forming a scaled set of
fifth roots of unity, since the reduced product after dividing
the exponents has denominator \(X^5\) and contact at least five.
Scale by a unit so the product of the five outside roots of
\(A\) is one, adjoining a fifth root if necessary. Under unit
scaling the valuation of \(t\) is unchanged. The reduced full
denominator is \(X^{17}(X^5-1)^{12}\). The residue at zero of
its reciprocal differential is zero by the exponents modulo
five. By the
[separated-group residue formula](PLANAR_AXIAL_CLUSTERS.md#a-logarithmic-differential-at-its-conductor-prime)
this is the
reduction of \(-85/t\), so \(v(t)<1\). The collision
gives \(v(t)>0\) by evaluating the axial equation at zero.
Write \(\nu=v(t)\).

Write the reversed polynomial of \(A\) as
\[
 Z^{22}A(1/Z)=a(Z)B(Z),\qquad
 a=1+\sum_{i=1}^{16}a_iZ^i,\qquad
 B=1-Z^5+\sum_{i=1}^4 b_iZ^i.
\]
Here \(a\) comes from the seventeen roots including zero and
\(v(b_i)>0\). Each \(v(a_i)\ge\nu\). Indeed for \(1\le j\le16\)
the power sum on that child times \(-5/t\) is an integral sum
of residues of \(X^j dX/(AU)\). Newton's identities have unit
divisors for these indices.

Put \(c_j=[Z^j](aB)^{5/2}\), using the branch with constant
term one. Differentiating \(U/A^{5/2}\) gives \(t/(2A^{7/2})\).
The first correction to one at infinity is therefore
\(-t X^{-76}/152\). Because \(U\) has degree \(55\), we have
\[
                c_{72}=c_{73}=c_{74}=c_{75}=0,\qquad
                         c_{76}=t/152.                        \tag{1}
\]
Here \(152\) is a unit.

Let \(m=\min_i v(b_i)\), with \(v(0)=+\infty\), and put
\(\rho=\min(\nu,17m)\). For \(72\le j\le76\),
\[
 c_j=c_j^0-\frac12\sum_{i=1}^4 b_i^{17}[Z^{j-17i}] B^{11}
                      +R_j,\qquad
 v(R_j)\ge\min(2\rho,1+m),                                   \tag{2}
\]
where \(c_j^0=[Z^j](1-Z^5)^{5/2}\). The only nonzero \(c_j^0\)
in these rows is \(c_{75}^0\equiv238\bmod289\), of valuation one.

To see (2), truncate after degree \(76\) and write
\((aB)^{5/2}=a^{5/2} B^{11}(B^{17})^{-1/2}\).
The series for both half-integral powers have integral coefficients
at seventeen, by taking a square root of an integral unit series
with constant term one and inverting as necessary. In \(B^{17}\)
the term \(-Z^{85}\) drops out and the terms beyond
\(1+\sum b_i^{17} Z^{17i}\) are divisible by seventeen.
All of the latter terms that depend on the \(b_i\) have
valuation at least \(1+m\). The terms independent of them,
after setting \(a=1\) and \(B=1-Z^5\) throughout, give \(c_j^0\).
The errors in making this replacement on multiples of seventeen
have valuation at least \(\min(1+m,1+\nu)\).
Products of two perturbations of valuation at least \(\rho\)
can be discarded. The linear term from \(a-1\) times \(B^{11}\)
has degree at most \(16+55=71\). This proves the claimed error
bound since \(1+\nu\ge2\rho\).

The coefficients \([Z^{j-17i}]B^{11}\) have the following
constant and linear terms modulo seventeen. A dash means the
coefficient is identically zero by degree.

| \(j\) | \(i=1\) | \(i=2\) | \(i=3\) | \(i=4\) |
|---:|---:|---:|---:|---:|
| 72 | 16 | \(6b_3\) | \(15b_1\) | \(11b_4\) |
| 73 | — | \(6b_4\) | \(15b_2\) | 6 |
| 74 | — | 12 | \(15b_3\) | \(9b_1\) |
| 75 | — | \(2b_1\) | \(15b_4\) | \(9b_2\) |
| 76 | — | \(2b_2\) | 14 | \(9b_3\) |

At valuation \(\rho\) only the four constant entries can
contribute on the right of (2). They occur in separate rows.
If \(17m<\nu\), one would contribute alone against (1).
If \(17m>\nu\), row 76 is impossible. Thus
\[
       m=v(b_3)=\nu/17,\qquad v(b_1),v(b_2),v(b_4)>m.
\]
Row 75 first gives \(1\ge\nu+m\), since all terms besides
\(c_{75}^0\) have valuation at least \(\nu+m\). Hence errors
in (2) and all quadratic and higher terms from the table
have valuation at least \(\nu+2m\) after multiplication by
the appropriate seventeenth powers.

In row 74 the \(b_3^{17}\) term has valuation \(\nu+m\)
and the \(b_4^{17}\) term has strictly larger valuation. Hence
\(17v(b_2)=\nu+m\). In row 73 the \(b_3^{17}\) term has
valuation \(\nu+v(b_2)<\nu+2m\), while the \(b_2^{17}\)
term has valuation at least \(\nu+2m\). Thus
\(17v(b_4)=\nu+v(b_2)\). In row 75 the \(b_3^{17}\) term
now has valuation \(\nu+v(b_4)<\nu+2m\), and both other
terms have valuation at least \(\nu+2m\). It must balance
the constant term of valuation one. Substitution gives
\[
       v(b_2)=\frac{18}{289}\nu,\quad
       v(b_4)=\frac{307}{4913}\nu,\quad
       1=\nu+v(b_4)=\frac{5220}{4913}\nu .
\]
This proves the proposition.

## Seventeen separated terms

Work in the coordinate of the proposition. Write \(I\) for the
seventeen indices at zero, including the root zero itself.
As in the
[fourteen-root argument](PLANAR_AXIAL_SEVENTEEN.md#internal-coordinates),
choose
\[
      \theta(X)=X+q_2 X^2+\cdots+q_{16}X^{16},\qquad
      \sum_{i\in I}\theta(x_i)^j=0\quad(1\le j\le15)
\]
with integral coefficients. Indeed after multiplication by
\(-5/t\) the equations are sums of residues of
\(\theta^j dX/(AU)\) on the child. These integral equations
reduce to
\[
         [X^{16-j}](\theta/X)^j(1-X^5)^{-12}=0 .
\]
In descending \(j\) the coefficient of the new unknown
\(q_{17-j}\) is the unit \(j\), so the triangular solution
lifts by successive linear solves. Since \(\theta\) is an
isometry on the open unit disc, the sixteen nonzero images
are distinct. Their first fifteen power sums vanish, so
Newton's identities give
\[
       \theta(x_i)=\lambda z_i,\qquad
       \{z_i:i\in I\}=\{0\}\cup\mu_{16},\qquad
       v(\lambda)=\nu/16 .
\]
All \(z_i\) lie in \(\mathbb Q_{17}\) by simple lifting, with
distinct reductions. Let \(F\) be the integral compositional
inverse of \(\theta\), and put
\[
    R(Y)=\prod_{i\in I}\frac{F(Y)-F(\lambda z_i)}{Y-\lambda z_i}.
\]
The divided differences converge on the open unit disc and
reduce coefficientwise to \(F(Y)/Y\). Write \(A_e\) for the
product of the five outside factors normalized at zero, so
\(\bar A_e=1-X^5\). Up to a common unit, differentiation
at the roots gives
\[
 d_i=\lambda^{16}(17z_i^{16}-1)
                   A_e(x_i) R(\lambda z_i)/F'(\lambda z_i).
\]
Here the extra factor, from differentiating \(Z^{17}-Z\),
is \(-1\) at zero and \(16\) elsewhere. After removal of
the common \(-1\), the two possible factors \(1,-16\)
have fifth roots in \(\mathbb Q_{17}\) reducing to one.

Consequently, upon removing a common factor of valuation
\(-6\nu/5\), the vector of the child sums for \(g=X^j\),
\(0\le j\le9\), takes the form
\[
   \sum_{n\ge0}\lambda^n S_n L_n,\qquad
   S_n=\sum_{i\in I}v_i z_i^n,\qquad
   L_n=([Y^n]W_j)_{j=0}^9,\qquad
   W_j=F^j\left(\frac{F'}{A_e(F)R}\right)^{6/5}.
\]
The exponent zero gives \(z_i^0=1\) everywhere. Use the
integral fifth-root branch reducing to constant term one, as
in the [weight expansion](PLANAR_AXIAL_SEVENTEEN.md#the-weight-expansion).
The units \(v_i\) absorb the preceding scalar factors and all
choices of fifth root of unity. Thus all \(S_n\) belong to
the completion of \(\mathcal L\). Outside the child the five
\(A\)-roots have unit derivatives. After the same division their
terms have valuation at least \(6\nu/5\).

Each column \(L_n\) for \(0\le n\le16\) has at least one unit
entry. For \(n\le9\) take \(j=n\). For the rest the checker
gives the following entries on reduction, using
\(\bar R=(\bar F/Y)^{17}\) and the displayed reduced equations
for \(\theta\).

| \(n\) | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| \(j\) | 5 | 6 | 2 | 8 | 9 | 5 | 6 |
| \([Y^n]W_j\) | 4 | 2 | 4 | 15 | 13 | 16 | 11 |

All listed entries require coefficients of \(F\) only through
degree sixteen. In particular no reduced equation with row
index seventeen is used. To evaluate the \(6/5\) power on
the reduced unit series through degree fifteen, the checker
uses the integer exponent congruent to \(6/5\) modulo seventeen.
This works because the seventeenth power of the unit series
is one through degree sixteen and fifth roots with constant
term one are unique.

The reduced Vandermonde matrix on the \(z_i\) is invertible,
so some \(S_n\) with \(0\le n\le16\) is a unit. The smallest
valuation of the corresponding vector terms is at most \(\nu\).
Higher indices cannot attain it. Among the first seventeen
indices the nonzero terms have pairwise distinct valuations.
Indeed, for a tie the difference of two scalar valuations
would be
\[
                     (n-m)\frac{4913}{16\cdot5220}.
\]
Its reduced denominator contains \(29\) for \(0<|n-m|\le16\).
The local degree of \(\mathcal L\) is prime to \(29\), so
this is impossible. The unique minimizing column has a unit
entry, and the five exterior terms have strictly higher valuation.
This contradicts the residue equations and excludes row 5.

## Consequences and replay

The [earlier collision theorem](PLANAR_AXIAL_SEVENTEEN.md)
gives even \(r\ge22\), and the
[prime conductor theorem](PLANAR_AXIAL_CLUSTERS.md) already
excludes \(24\) and \(28\). With the exclusion just proved this
gives \(r\ge26\). The [leading-root theorem](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md)
gives geometric degree \(21r\) and leading coefficient degree
\(84r\) for the degree-\(24\) member. Thus \(84\cdot26=2184\)
gives the corollary by the
[partial-degree reduction](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md)
and [numerical Weyl transfer](PARTIAL_DEGREE_FOURTEEN_AND_WEYL_TRANSFER.md#the-weyl-to-plane-transfer-with-partial-degrees).
The [forced split](PLANAR_AXIAL_TWENTY_SIX.md) and
[large-group exclusion](PLANAR_AXIAL_LARGE_GROUP.md) treat
\(r=26\). Unrestricted partial degree 24 remains open.

Run `python3 verify_axial_twenty_two.py` here with python-flint.
The checker imports the preceding partition enumeration and
checks the new finite lists, the coefficient table, the rational
arithmetic and the reduced series. The valuation estimates
and the passage from these calculations to the theorem are
written proofs. Internal replay used Python 3.12.3 and
python-flint 0.9.0.
