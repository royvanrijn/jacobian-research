# Common partial degrees through twenty-nine

**Theorem PlanarCommonPartialDegreeTwentyNine.**
Over any characteristic-zero field \(K\), let \(P,Q\in K[x,y]\)
have nonzero constant Jacobian. If both degrees in one common
source variable are at most \(29\), then \(K[P,Q]=K[x,y]\).
There is no bound on the degrees in the other variable.

After the [bound through twenty-seven](PLANAR_PARTIAL_DEGREE_TWENTY_SEVEN.md),
the two partial-degree gcds to consider are four and seven.
At gcd seven, the leading equations suffice. At gcd four we
derive the polynomial normal form of Guccione, Guccione and
Valqui (GGV) directly from a partial-degree pair. A local
regularity constraint on the transformed pair is essential.
We give an explicit family that passes the bracket test and
fails this constraint.

## A scalar test for general quotient degrees

**Lemma PlanarCoprimeScalarEdge.**
Work over an algebraically closed characteristic-zero field.
Let a Keller pair have highest forms at the primitive direction
\((\rho,-h)\), \(\rho>h>0\), proportional to the coprime
powers \(a,b\), \(2\le a<b\), of
\[
       y^{-L} f(t),\qquad \lambda=\rho/h,\quad t=xy^\lambda,
       \qquad f=t^k H(t^h),\quad H(0)\ne0.
\]
Assume \(0<k<i=\deg f,\ \gcd(i,k)=1,\ L>0\).
Put \(N=a+b,\ M=ab-a-b,\ g=\lambda-1\).
Then \(u=ig/L\) is an integer at least two.
At every nonzero root of \(f\) of multiplicity \(m\) with
\(L/m<g\), the reduced denominator of
\[
                       h s=h\frac{NL-g}{Nm-1}                \tag{1}
\]
divides \(am\) or \(bm\). In particular one may test the
largest such multiplicity using
\[
                \left\lceil\frac{i-k}{u-1}\right\rceil
                  \le m\le(i-k)/h
\]
when the lower bound guarantees \(L/m<g\).

Here are the changes needed to combine the
[polynomial subtraction for coprime degrees](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md)
with the [fractional scalar test](PLANAR_PARTIAL_DEGREE_TWENTY_SEVEN.md#the-two-scalar-edges).
Normalize the outputs to have the indicated powers. In the
Laurent ring in \(y^{1/h}\), polynomial in \(t\), give \(y\)
pole weight one. From \(W=Q^a-P^b\) subtract monomials in \(P,Q\)
while its weight exceeds \(ML+g\). Indeed the bracket with \(P\)
has top proportional to the top of \(Q^{a-1}\) throughout.
Above that threshold, the top \(y^{-w}V(t)\) must commute,
so \(V\) is proportional to \(f^{w/L}\). The orders at zero
and infinity force \(w/L\) integral by coprimality of \(i,k\).
This integer lies strictly between \(M\) and \(ab\) and hence
is a nonnegative combination of \(a,b\) by reduction modulo
\(a\). This gives the subtraction and preserves the top bracket.

The weight lattice is discrete, and anything below the threshold
cannot give the bracket. At equality the polynomial coefficient
\(W_0\) satisfies \(Lf W_0'-(ML+g)f'W_0=C f^{M+1}\)
with \(C\ne0\). At each root of multiplicity \(l\) the order
of \(W_0\) is \(Ml+1\), by the order comparison in the
coprime-degree calculation. Thus \(B=W_0/f^M\) satisfies
\(LB'-g(f'/f)B=C\) and vanishes simply at every root of \(f\).
Comparing at infinity gives \(\deg B=u\). Counting roots and
using the \(h\)-fold symmetry gives the two bounds.

At the chosen nonzero root put \(t=c+\tau\) and give \(\tau\)
pole weight \(-s\). Until the first tie for either output the
weights are \(aE,bE\), \(E=L-ms\), and \(W\) has a term
of weight \(\omega=ME+g-s\) and \(\tau\)-degree \(Mm+1\).
There must be a tie before \(L/m\), since \(NE\ge g-s\)
is necessary. If \(NE>g-s\), the commuting tops use powers
of a degree-\(m\) polynomial \(A\) in \(\xi=\tau/y^s\).
A higher weight in \(W\) would force its top to commute,
but its degree in \(\xi\) is at most \(Mm+1\), giving
weight at most \(E(Mm+1)/m<\omega\). At equality with
\(\omega\) the coefficient \(V\) satisfies
\[
            V'-(\omega/E)(A'/A)V=C_1 A^M,\quad C_1\ne0 .
\]
Since \(\omega/E>M\), at a root of multiplicity \(l\)
the order is at least \(Ml+1\), forcing a single root by degree.
The adjacent powers give \(hs\) integral. Translating this root
out preserves all three leading monomials and increases the
slope, with only finitely many such steps below \(L/m\).

At the scalar tie \(NE=g-s\), the coefficient polynomials
\(p,q\) in \(\xi\) have degrees \(am,bm\) and satisfy
\(E(apq'-bp'q)=J(P,Q)\). At least one has constant term
nonzero. Comparing that term to the highest power on its
face gives (1), since all coefficients involve only powers
of \(y^{1/h}\).

## Gcd seven at degree twenty-eight

**Proposition PlanarTwentyOneTwentyEightExclusion.**
There is no noninvertible Keller pair with partial degrees
\(21,28\) in the same variable.

Use the [standardization for gcd seven](PLANAR_PARTIAL_DEGREE_TWENTY_THREE.md#reduction-to-three-primitive-corners)
with quotients \(3,4\). The leading factor has degree \(d\)
with \(4(7+d)>100\) by the degree-100 theorem. Thus \(d>7\),
so a high root gives the standard frame. The primitive mate
denominator divides seven and the first coordinate of the primitive corner. Indeed, for a
smaller first coordinate the denominator divides seven by
propagation to the last corner. As the denominator exceeds one,
the first coordinate and the denominator are both seven. GGV Corollary
7.10 forces a single root. Thus \(7\mid d,\ d\le42\), leaving
\(21,28,35,42\).

For each mate endpoint \((u,du/7)\), \(2\le u<7\), reduce
\((du/7-1,1-u)\) to the primitive direction
\((\rho,-h)\) with \(\rho\le7\) and require the other endpoint
\((k,k')\) to have equal weight with \(0\le k'<k<7\),
as in [GGV, Proposition 6.4](https://arxiv.org/pdf/1401.1784v3).
The common base has the form in the lemma with \(i=7\)
and \(L=7\rho/h-d\). Each row has \(7g/L=u\).
The table gives all rows, with denominators in order of
increasing \(m\) between the two inclusive bounds.

| \(d\) | \(u\) | Direction | Other endpoint | \(m\) | Denominators in (1) |
|---:|---:|---|---|---|---|
| 21 | 2 | \((5,-1)\) | \((3,1)\) | 4 | 27 |
| 21 | 3 | \((4,-1)\) | \((2,1)\) | 3 to 5 | 10, 27, 17 |
| 21 | 5 | \((7,-2)\) | \((1,0)\) | 2 to 3 | 13, 5 |
| 28 | 2 | \((7,-1)\) | \((3,0)\) | 4 | 9 |
| 35 | 3 | \((7,-1)\) | \((2,0)\) | 3 to 5 | 5, 27, 17 |
| 42 | 6 | \((7,-1)\) | \((1,0)\) | 2 to 6 | 13, 20, 27, 34, 41 |

Every entry has \(L/m<g\). No denominator divides \(3m\)
or \(4m\), proving the exclusion.

## Gcd four and recovery of the original source

**Theorem PlanarFourNormalForm.**
For a hypothetical noninvertible pair of positive nondividing
partial degrees with gcd four, the two degrees in increasing
order must be
\[
                        4(2j+1),\quad 4(3j+1)
\]
for a positive integer \(j\). There must exist polynomials
\(U,V\) over the algebraic closure, of weighted degrees
\(3j+1,2j+1\) for weights \((j,1)\) on \(X,Y\), with nonzero
pure \(Y\) terms at these weights, and with
\[
 \begin{aligned}
 U&=X^3Y+X^2 A(Y)+X B(Y)+C(Y),\\
 V&=X^2Y+X D(Y)+E(Y),\\
 J_{X,Y}(U,V)&=X^4Y+\mu_3 X^3+\mu_2 X^2+\mu_1 X+\mu_0,
       \qquad \mu_0\ne0,\\
                       A(0)&=D(0)=\mu_3 .                    \tag{2}
 \end{aligned}
\]
This is the polynomial normal form in
[GGV, Theorem 8.12](https://arxiv.org/pdf/1401.1784v3).
We derive it from the two partial degrees, including the
regularity constraint in the last line.

Use the [gcd-four corner](SMALL_PARTIAL_GCD_STANDARD_CORNERS.md#planar-pairs).
After normalization the leading factor is \(y^{12}\), the
total degrees are \(16a,16b\), and the primitive direction is
\((4,-1)\) with normalized endpoints \((1,0),(4,12)\).
Here \(f=tH(t)\) with \(\deg H=3,\ H(0)\ne0,\ t=xy^4\).
The lemma gives \(L=4,\ g=3,\ u=3\), so the maximum
multiplicity is two or three. For two the denominator is
\(2N-1\) since \(4N-3=2(2N-1)-1\), too large.
For three it is \(3N-1\) divided by a divisor of five.
It is coprime to three and must divide \(a\) or \(b\).
The only possibility is \((3N-1)/5>N/2\), so
\(b=(3N-1)/5\). Thus \(a=2j+1,\ b=3j+1\) as stated.
The common base is proportional to \(x(xy^4-c)^3\)
and the scalar slope is \(s=1+j/b\) with \(L-3s=1/b\).
Only a shift by \(\delta y\) can precede this tie.

As in the [opposite chart at the fifth corner](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#double-roots-and-the-family-f2),
in flipped axes use the primitive direction \((-1,4)\).
The normalized start is \((12,4)\) and the mate starts at
\((9,3)\), since it is proportional to \(y^{-3}B(t)\) for
the polynomial \(B\) of the scalar lemma, with no possible
difference proportional to \(f^{3/4}\). The total and
second-variable degree ratios are \(a:b\).
GGV Corollary 7.4 applies with denominator four. Indeed the
first monomial of exponent \((12a,4a)\) stays positive
on the interval to any tie at \((1,-r)\), \(-1\le r<3\),
and \(4N(3-r)>1-r\). The tops commute and a \(4a\)-th
power in degree \(4a\) in the second variable uses a linear
base. Successive integral translations preserve the starting
face and the ratios. Thus the outputs are polynomials in
\(v,z\) after
\[
        y=1/v,\qquad x=v^3(z+cv+\delta)+g_0(v),
\]
where the largest exponent of the Laurent polynomial \(g_0\)
is at most two. The translation by \(cv+\delta\) is included
after reaching the full chart. Since \(t=c+(z+\delta)/v+
g_0(v)/v^4\), the ordinary top in \(v,z\) of the member of
ratio \(m=a,b\) is proportional to \((z+cv)^m z^{3m}\).

In the scalar chart \(y=w^b,\ t=c+\delta y+w^{b+j}\xi\)
we have \(v=w^{-b},\ z=w^j\xi+O(w^b)\).
Every monomial \(v^i z^l\) in the corresponding member satisfies
\[
                  i+l\le4m,\qquad bi-jl\le m .                \tag{3}
\]
Indeed at equal weight distinct monomials have distinct
\(\xi\)-powers at their leading order. Thus the scalar pole
bound applies termwise. In particular \((b+j)i\le(4j+1)m\)
gives \(i\le m\). The scalar polynomials have degrees
\(3a=2b+1,\ 3b\) and powers congruent to \(1,0\bmod b\)
respectively. The constant scalar bracket forces the linear
coefficient in the first and the constant coefficient in the
second both nonzero. These are precisely the contributions
of \(vz\) and \(v\).

### The polynomial change on the open chart

Choose \(H_0(z)\) of degree four with zero constant term as
follows. For large \(z\) solve
\[
              v^3(z+cv+\delta)+g_0(v)=0
\]
formally with \(v=v_0(z)\sim-z/c\). After putting \(v=zT\)
and dividing by \(z^4\), the root \(-1/c\) of \(T^3(1+cT)\)
is simple and all Laurent coefficients are regular there.
Take \(H_0\) to be the strictly positive powers of \(-z^3v_0(z)\).
Set
\[
                    X=1/z,\qquad Y=z^3v+H_0(z).
\]
The two outputs, Laurent polynomials in \(X\) with polynomial
\(Y\), have no negative \(X\)-powers. Indeed with \(Y\) fixed
as an indeterminate,
\(v=(Y-H_0)/z^3=v_0+O(z^{-3})\). Thus the original \(x\)
is bounded, since the difference quotient of its defining
expression in \(v\) has growth at most \(z^3\) along these
two series. The original \(y=1/v\) is also bounded.
This proves polynomiality directly at \(X=0\).

Call the outputs of ratios \(b,a\) respectively \(U,V\).
A term \(v^iz^l\) becomes \(X^{3i-l}(Y-H_0(1/X))^i\).
Its largest \((j,1)\)-weight is \(j(3i-l)+i=bi-jl\).
For \(i\ge1\) the largest possible \(X\)-exponent is three
for \(U\), two for \(V\), and equality requires \(i=1\).
For \(i=0\) there is no positive exponent. The nonzero terms
\(v,vz\) found above therefore give leading coefficients
proportional to \(Y\), with no constant correction since
\(H_0(0)=0\). The ordinary top in (3) gives \(v^m z^{3m}\)
with nonzero coefficient, and no other term with \(i=m\)
is possible by (3). Hence the pure \(Y^m\) terms are present.

Make the \(X\)-leading coefficients monic multiples of \(Y\)
by scaling the outputs. The original chart bracket is a
nonzero multiple of \(v\) and \(J_{z,v}(X,Y)=-z\).
The new bracket is therefore proportional to
\(X^4(Y-H_0(1/X))\), with nonzero constant term.
The \(X^4\) coefficient fixes the factor at one.

Finally return to \(z=0\) with \(v\) fixed. Both outputs
are regular there as polynomials in \(z,v\). Substituting
\(X=1/z,\ Y=H_0(z)+z^3v\), the coefficients of \(z^{-2}\)
in \(U\) and \(z^{-1}\) in \(V\) give
\[
                  A(0)=D(0)=-[z]H_0=\mu_3 .
\]
This proves (2). The map to \(X,Y\) is a change on the open
chart. Its boundary is precisely where these equalities enter.

## Two leading possibilities and their extensions

**Proposition PlanarFourSecondExclusion.**
There is no pair in (2) at \(j=2\).

[Valqui, Guccione and Guccione, Section 3.5](https://arxiv.org/pdf/1310.8249v3)
report low-degree calculations using an Abel equation with
initial conditions. Here we retain the two-variable bracket
and impose the boundary equality directly. We do not assume
that the cubic coefficient polynomial \(D\) is monic.

With weights \((2,1)\) the highest forms are
\[
  X^3Y+uX^2Y^3+vXY^5+wY^7,\qquad
  X^2Y+dXY^3+eY^5,\qquad we\ne0.
\]
At weight nine the bracket gives
\[
 8d-4u=3du+15e-9v=-2dv+10eu-14w=-7dw+5ev=0 .
\]
Substitution from the first three leaves
\((d^2-5e)(2d^2-5e)=0\), so \(d\ne0\).
Scale \(X,Y\) by \(\alpha,\beta\) and divide \(U,V\) by
\(\alpha^3\beta,\alpha^2\beta\) respectively. This sends
\(d\) to \(d\beta^2/\alpha\) and \(\mu_0\) to
\(\mu_0/(\alpha^4\beta)\). All of \(A(0),D(0),\mu_3\)
are divided by \(\alpha\beta\). Choose
\(\beta^9=\mu_0/d^4,\ \alpha=d\beta^2\). The new parameters
are
\[
 d=\mu_0=1,\quad e\in\{1/5,2/5\},\quad
 u=2,\quad v=(2+5e)/3,\quad w=(10e-v)/7 .
\]
Subtract a scalar multiple of \(V\) from \(U\) to kill
\([Y]A\), preserving \(A(0)\). Remove the two output constants.

In each case use all remaining coefficients as indeterminates.
For \(A,B,C,D,E\) the free exponents of \(Y\) are respectively
\[
 \{0,2\},\quad 0,\ldots,4,\quad 1,\ldots,6,\quad
 0,\ldots,2,\quad 1,\ldots,4 .
\]
Set every coefficient of \(J(U,V)-X^4Y-1\) except those of
\(X,X^2,X^3\) to zero. Append \(A(0)-D(0)=0\), since the
coefficient of \(X^3\) is \(2A(0)-D(0)\).
The [exact computation](verify_partial_twenty_nine.py) forms
these 22 equations in 20 unknowns. In both cases the reduced
standard basis over the rationals in degree reverse lexicographic
order is \(\{1\}\). The same contradiction holds after every
extension in characteristic zero.

**Control without the boundary equality.**
For \(t\ne0\) put
\[
\begin{aligned}
 U&=X^3Y+(2Y^3+t)X^2+(4Y^5/3+8tY^2/7)X\\
   &\hspace{25mm}+8Y^7/21+2tY^4/7-24t^2Y/49,\\
 V&=X^2Y+(Y^3+3t/7)X+2Y^5/5 .
\end{aligned}
\]
Direct differentiation gives
\[
             J(U,V)=X^4Y+(11t/7)X^3+72t^3/343 .
\]
The two endpoints are present and \(A(0)-D(0)=4t/7\).
No linear coefficient of \(H_0\) can remove both poles in
the original chart. This example satisfies the relaxed
bracket conditions and cannot arise by our construction.

## Consequences for partial degrees

**Corollary PlanarFourQuotientFloor.**
For a noninvertible characteristic-zero plane Keller pair with positive
nondividing partial degrees in one variable of gcd four, the integer
\(j\) in (2) satisfies \(j\ge8\) and \(3\nmid j\). Thus the degrees
in increasing order are at least \(68,100\), respectively.

*Proof.* Apply PlanarFourNormalForm and set \((X,Y)=(y,x)\),
\((P,Q)=(U,V)\) with these arguments. The Jacobian changes sign.
The weight bounds give degrees at most \(j+1,2j+1,3j+1,j+1,2j+1\)
for the five coefficient polynomials, with equality for the two
pure endpoints. In the [differential formulation](../monodromy-theory/GGV_DIFFERENTIAL.md#splitting-the-fibre-differential)
we have \(d=j+1,\ p_2(0)=2u(0)=\mu_3=2a\), and (4) gives
\(nr=3\mu_0\ne0\). Thus the [restricted exclusion](../monodromy-theory/GGV_DIFFERENTIAL.md#exact-differentials-in-the-degree-gcd-16-normal-form)
applies over the algebraic closure, excluding all positive multiples
of three and every index through seven. Substitution of eight in
\(4(2j+1),4(3j+1)\) gives the bounds. This implication uses no
minimality or ruling assumption. \(\square\)

**Proof of PlanarCommonPartialDegreeTwentyNine.**
Extend scalars to an algebraic closure. As in the
[power reduction](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#finishing-the-partial-degree-bound),
subtract powers on the target whenever one positive partial
degree divides the other. Degree zero gives a triangular pair.
Otherwise the reduced pair has positive nondividing degrees
\(ar,br\) with \(2\le a<b\) coprime. A noninvertible pair
requires \(r\ge4\), and \(br\ge28\) by the bound through
twenty-seven. Under the cap twenty-nine this leaves
\[
             (r,b,a)=(7,4,3)\quad\text{or}\quad
                    (4,7,a),\quad 2\le a\le6.
\]
The first case is the gcd-seven exclusion. For the second,
(2) forces \(j=2\), excluded by the two unit ideals.
Generation descends by faithful flatness. This proves the
theorem without a bound in the other variable.

## Transfers

**Corollary WeylCommonDifferentialOrderTwentyNine.**
Over any characteristic-zero field two elements of the first
Weyl algebra with nonzero scalar commutator and differential
orders at most \(29\) generate the algebra.

Use the [order reduction and center transfer](PLANAR_PARTIAL_DEGREE_TWENTY_SEVEN.md#conclusion-and-scope).
If generation fails, after target power subtractions there is
a noninvertible planar pair with the same nondividing partial
degrees as the two orders. This contradicts the theorem.

**Corollary SexticQuinticGenericFibreChart.**
Let \((P,Q,R)\) be a characteristic-zero Keller triple.
Suppose the generic fibre \(R=t\) admits an everywhere
geometric rank-two polynomial map \(Z\) from the affine
plane over \(K(t)\). If \(P(Z),Q(Z)\) have degree at most
\(29\) in a common parameter \(s\), the triple is invertible.
In particular, for a sextic triple it suffices to have
\(\deg_s Z_i\le5\) for each \(i\) and
\[
             P_6(A)=Q_6(A)=0,\qquad A=[s^5]Z ,
\]
where the subscript denotes the homogeneous part of degree six.

Indeed these evaluations are precisely the coefficients at
\(s^{30}\). By the
[generic-fibre criterion](PARTIAL_DEGREE_SLICES_AND_HESSIAN_TRANSFER.md#a-three-variable-generic-fibre-criterion)
the restrictions give a Keller pair over \(K(t)\).
Apply the theorem, then the denominator-clearing argument
of that criterion. The existence and rank of \(Z\) remain
hypotheses.

**Corollary HessianDirectionalDegreeTwentyNine.**
Assume Tang's retained complex structural alternative. For
a four-variable complex polynomial \(H\) of nonzero constant
Hessian determinant, its gradient is invertible if
\(D_w^{30}H\) is constant for three independent constant
directions \(w\).

In the cotangent case the
[directional argument](PLANAR_PARTIAL_DEGREE_TWENTY.md#consequences)
gives a nonzero projected base direction with both planar
partial degrees at most \(29\). Apply the theorem in that
frame and use the cotangent inverse formula.

## Verification scope

Run `python3 verify_partial_twenty_nine.py` in this directory.
The internal replay used Python 3.12.3, SymPy 1.14.0 and
Singular 4.3.2, with the Singular interface from the
[degree-27 checker](verify_partial_twenty_seven.py).
It checks the degree list, the six gcd-seven rows, the top
equations, the two extension ideals and the control.
The scalar test, the chart changes, the admission argument
and the transfers are written proofs. These are internal
results. The unrestricted planar conjecture and the general
sextic problem in dimension three remain open here.
