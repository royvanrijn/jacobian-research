# Plane inversion through total degree 167

**Theorem PlanarTotalDegree167.**
Let \(K\) be any field of characteristic zero. If \(P,Q\in K[x,y]\)
have nonzero constant Jacobian and both total degrees are at most
167, then \(K[P,Q]=K[x,y]\).

Beyond [degree 164](PLANAR_TOTAL_DEGREE_164.md) there are five
normalized rows. Two methods do most of the work.

* At degrees \(110,165\) a trace forces a sum of local moments
  to vanish. A differential equation on the first face forbids
  the required cancellation, even for four contributing roots.
* At degrees \(99,165\) the opposite Newton boundary gives one
  polynomiality condition covering three possible behaviors.
  It determines coefficients from earlier layers. We impose it
  along with the bracket through twelve layers and check a
  homogeneous system over a finite field.

All exact calculations are in [the checker](verify_total_degree_167.py).
The arguments below specify why the reductions suffice over
characteristic zero. We work first over an algebraically closed
field \(k\) of characteristic zero.

## Initial rows

**Proposition PlanarDegree165Rows.**
A counterexample of maximum degree at most 167 would have a
normalized representative of maximum degree 165, in one of the
following three cases.

| Ratio \(m,n\) | Vertex \(a,b\) | Required face |
|---|---|---|
| \(2,3\) | \(11,44\) | slope zero with multiplicity 33, then slope \(1/4\) |
| \(2,3\) | \(10,45\) | slope \(1/5\) with double or triple roots |
| \(3,5\) | \(9,24\) | slope \(1/3\) with partition \(7,1\) |

Indeed apply the [total-degree normalization and all-root recursion](PLANAR_TOTAL_DEGREE_134.md#coverage-by-total-degree).
The outputs have rectangular supports with vertices \(u(a,b)\)
for \(u=m,n\) respectively. Use \(2\le m<n\) coprime, \(0<a<b\),
\(na\ge30\), \(165\le n(a+b)\le167\). This gives 201 initial
states, all at 165. The recursion leaves the three rows above
with 67, 15 and 1 options before scalar tests and the two
additional rows \((2,3,15,40),(4,5,9,24)\) with 2 and 1.

For positive slope \(s\) and zero multiplicity \(j\) in the
recursion the common base is proportional to \(y^{-L} f(t)\),
where
\[
 t=xy^{1/s},\qquad f=t^{a-(b-j)s}H(t^h),\quad
 h=\operatorname{num}(s),\quad L=a/s-b,\quad g=1/s-1 .
\]
The partition describes the multiplicities in \(H\).
Use the [scalar test](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
with [all multiplicities including zero](PLANAR_TOTAL_DEGREE_143.md#the-two-cube-faces).
Each gcd is one. For a multiplicity \(r\) with \(rg>L\)
the denominator of \(h((m+n)L-g)/((m+n)r-1)\) must divide
\(mr\) or \(nr\). The failures are as follows.

| \(m,n\) | \(a,b\) | \(s\) | \(r\) | Fraction |
|---|---|---:|---:|---:|
| \(2,3\) | \(10,45\) | \(1/5\) | 5 | \(7/8\) |
| \(2,3\) | \(10,45\) | \(1/8\) | 7 | \(84/17\) |
| \(2,3\) | \(11,44\) | \(1/7\) | 9 | \(159/44\) |
| \(2,3\) | \(11,44\) | \(2/11\) | 9 | \(39/11\) |
| \(2,3\) | \(15,40\) | \(1/3\) | 10 | \(23/49\) |
| \(4,5\) | \(9,24\) | \(1/3\) | 6 | \(25/53\) |

At \((11,44)\) each of the 65 slope-zero options has a root
of multiplicity 33, all others of multiplicity at most ten.
Centering at that root gives the sole continuation
\((s,j,\text{partition})=(1/4,1,(8))\) starting from \((11,33)\).
At \((10,45)\) the remaining ten options have \(j=0\) and
the partitions specified below. This proves the proposition.

## The slope-zero row

**Proposition PlanarDegree165SlopeZero.**
The row at \((11,44)\) is impossible.

We use the [fibre trace](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#a-trace-bound)
over the roots in \(x\) of \(P-p_0\) for \(p_0\) transcendental.
At \(y=\infty\) the [regular group lemma](PLANAR_TOTAL_DEGREE_164.md#a-regular-group-at-infinity)
applies to the roots of the top base in \(x\), of degree 11
with exponent 44 in \(y\). Thus the trace of \(Q^2\) is
constant up to \(O(y^{-3})\). Every finite pole must be a
root of the leading coefficient of \(P\) in \(x\). At every
such root other than the one just centered at zero, unbounded
\(x\) gives regular groups with initial exponent 11 and
height at most ten. Hence \(Q\) is bounded there too.

At zero the continuation gives \(t=xy^4\) and base
\(y^{-11}t^3(t-C)^8\), \(C\ne0\). The zero root gives six
bounded values of \(Q\), since \(11/3>3\). At \(C\) the
scalar slope is \(4/3\), allowing a prior integral shift.
The remaining exponent is \(11-8(4/3)=1/3\). The reductions
of \(y^{2/3}(P-p_0),yQ\) therefore have the same forms
\(\xi a(\xi^3),h(\xi^3)\) of degrees 16 and 24 and the
same scalar equation as in the
[16-sheet moment calculation](PLANAR_TOTAL_DEGREE_164.md#the-two-positive-splits-at-degree-162).
All 16 roots lift simply and the second moment is nonzero
for both normalized solutions. These are all 22 sheets.
The trace has a unique double pole, contradicting the order
at infinity.

## Multiple roots at the fifth slope

**Lemma PlanarFifthSlopeMoments.**
In the \((10,45)\) row write the base as
\(y^{-5}f(t)\), \(t=xy^5\), with \(f\) monic of degree ten.
Scale the two outputs to have leading factors \(f^2,f^3\)
and write \(J=J(P,Q)\). Let \(k_2,k_3\) count the double and
triple roots of \(f\). The others are simple, including zero.
The possibilities are
\[
 (k_2,k_3)=(2,0),(3,0),(4,0),(0,1),(1,1),(2,1),(3,1),
                     (0,2),(1,2),(0,3).
\]
For a repeated root \(c\) let \(U_c\) denote the first nonzero
Taylor coefficient of \(f\) there.

* If \(k_3>0\), there must be nonzero numbers \(M_c\) for
  the triple roots with \(\sum M_c=0\) and
  \(M_c^7 U_c^3\) independent of \(c\).
* If \(k_3=0\), there must be nonzero numbers \(G_c\) for
  the double roots with \(\sum G_c^2=\sum G_c^3=0\) and
  \(G_c^3 U_c\) independent of \(c\).

This uses the idea of combining a local equation with a
global sum from [Niedbala Giraudin, Sections 4–6](sources/niedbala-giraudin-f2-2611.00685v1.pdf).
His family has vertex \((5,20)\). Here the vertex doubles
in its first coordinate and the calculation also requires
triple roots.

**Proof.**
The trace \(R_i(y)\) of \(Q^i\) on a general first level
has only zero as possible finite pole. Indeed the positive
first slope and the rectangle force the \(x\)-leading
coefficient to be a monomial in \(y\). At infinity the
regular groups have final slopes at least \(45/10\).
Every sheet has \(Q\) constant up to order at least \(7/2\)
in \(1/y\), so rationality gives \(R_i(y)=R_i(\infty)+O(y^{-4})\).
A pole at zero of order at most three is impossible.

At zero each simple root gives two bounded values, since
\(5>4\). At a repeated root of multiplicity \(r\), after
the translations of the scalar lemma, put
\(t=c+\cdots+y^\sigma\xi\). With \(E=5-r\sigma\) the
leading polynomials of \(y^{2E}(P-p_0),y^{3E}Q\) have
degrees \(2r,3r\) and satisfy
\[
              E(2p q'-3p'q)=J .                                \tag{1}
\]
Their leading coefficients are \(U_c^2,U_c^3\). All roots
of \(p\) are simple by (1), hence lift. The counts exhaust
the degree twenty.

At a double root \((\sigma,E)=(7/3,1/3)\). The
[double-root calculation](PLANAR_TOTAL_DEGREE_143.md#a-single-orbit-of-double-roots)
gives \(p=B\xi+U_c^2\xi^4\) and
\[
       q=G_c(1+4T+8T^2/3),\quad T=U_c^2\xi^3/B,\quad
       BG_c=-J,\quad G_c^3 U_c=3J^2/8 .
\]
In fact the first identity on the constants is (1) at zero,
and the second follows using the \(\xi^6\) coefficient.
The values on the four roots are \(G_c,-G_c/3,-G_c/3,-G_c/3\).
Thus when all repeated roots are double the leading coefficients
of \(y^iR_i\) for \(i=2,3\) give the asserted vanishing sums.

At a triple root \((\sigma,E)=(3/2,1/2)\). The integral
lattice before the scalar slope makes \(p\) even and \(q\)
odd. After making both monic, write
\(p_*=x^6+a x^4+b x^2+d\). Necessarily \(d\ne0\) and
\(q_*=[p_*^{3/2}]_+\) by (1), as in the
[consecutive-degree calculation](PLANAR_TOTAL_DEGREE_164.md#the-cubic-obstruction).
Setting the coefficients in degrees four and two of the
bracket to zero excludes \(a=0\) after adjoining \(1/d\).
Rescale the argument to make \(a=1\). The same equations
then give \(b=5/8,d=3/32\). Direct reduction gives
\[
    2p_*q_*'-3p_*'q_*=\frac{189}{8192},\qquad
    M_*=\sum_{p_*(x)=0}q_*(x)^2=-\frac{189}{131072}.
\]
The checker uses the coefficient of degree five in
\(q_*^2p_*'\bmod p_*\), by interpolation.

Thus for some \(\lambda_c\ne0\),
\(p(\xi)=U_c^2\lambda_c^6p_*(\xi/\lambda_c)\) and
\(q(\xi)=U_c^3\lambda_c^9q_*(\xi/\lambda_c)\).
By (1), \(U_c^5\lambda_c^{14}\) is fixed. Each triple root
contributes \(M_c=U_c^6\lambda_c^{18}M_*\) to the constant
term of \(y^3R_2\). This gives \(M_c^7U_c^3\) fixed and
nonzero. Double roots contribute zero at this order.
The pole bound forces the stated sum to vanish.

## Compatibility with the first face

**Proposition PlanarDegree165MomentExclusion.**
The row at \((10,45)\) is impossible.

A single triple root contradicts the preceding lemma.
Two double roots with no triples would have a ratio of
\(G_c\)'s with both square and cube equal to \(-1\), also
impossible. For all remaining cases we now impose the
equation on \(f\) along with the moment constraint.

Write \(f=A B^2 C^3\) for the three monic products on
simple, double and triple roots. The mate equation from
the scalar lemma gives a degree-eight polynomial \(R\)
with \(5R'-4(f'/f)R\) nonzero constant. It vanishes simply
at all roots of \(f\). Scale \(R\) to \(ABCD\) for \(D\)
monic of degree \(k_2+2k_3-2\). Thus
\[
           A'BCD-3AB'CD-7ABC'D+5ABCD'=\text{nonzero constant}.      \tag{2}
\]
Choose the first two repeated roots as zero and one by
affine change, ordering triple roots first. This change
preserves (2) up to scale and multiplies the \(U_c\)'s
of a given multiplicity by a common nonzero factor. The
original simple root at zero can move freely.

The checker labels the remaining repeated roots and takes
coefficients of \(A,D\) as unknowns. The degree-seven
coefficient in (2) cancels. In descending order starting
at degree six, solve for the lower coefficients of the
higher degree member of \(A,D\). Each step divides by
a nonzero rational constant. Retain all other positive-degree
equations and invert the constant term by one extra variable.
For each repeated root \(c\) compute
\[
              U_c=A(c)\prod_{b\ne c}(c-b)^{r_b}
\]
over the other repeated roots \(b\) of multiplicities \(r_b\).

Use the triple roots when present, otherwise the double
roots. Write \(h\) for the size of this selected set and
use \((N,e)=(7,3)\) or \((3,2)\) respectively. Put
\(X_i=\prod_{j\ne i}U_j^e\) over that set.
There must be \(V_i\) with \(V_i^N=X_i\) and
\(\sum_i V_i=0\). Indeed the \(M_i\), or the \(G_i^2\),
have the required powers up to one common scalar. All
\(X_i\ne0\) in the intended solutions.

The following polynomials must therefore vanish.

* For \(h=2\) take \(X_1+X_2\).
* For \(h=3\) take the homogenization with \(X_3\) of the
  resultant of \(u^N-X_1\) and \((-1-u)^N-X_2\) in \(u\).
  This follows by dividing the three values by \(V_3\).
* For \(h=4\) necessarily \(N=3\). Define
  \(C(t,a,b)=(t-a-b)^3-27abt\). Then
  \((V_1+V_2)^3\) is a common root of
  \(C(t,X_1,X_2)\) and \(C(-t,X_3,X_4)\).
  Take the determinant of multiplication by the negative
  of the second polynomial modulo the first monic cubic.

The table gives the dimension of the rational algebra for
(2) and the dimension after reduction and adjoining the
necessary vanishing condition.

| \(k_2\) | \(k_3\) | Over \(\mathbb Q\) | After adjoining the obstruction modulo \(1000003\) |
|---:|---:|---:|---:|
| 3 | 0 | 12 | 0 |
| 4 | 0 | 72 | 0 |
| 0 | 2 | 6 | 0 |
| 1 | 2 | 42 | 0 |
| 0 | 3 | 30 | 0 |

Here is the lifting justification. The checker first takes
a reduced Gröbner basis over \(\mathbb Q\). It checks
that all leading coefficients survive modulo the displayed
prime and the same finite dimensions hold before adjoining
the obstruction. Thus the monic basis is defined over the
localization of \(\mathbb Z\) at this prime. Its standard
monomials are a free basis there, by monic division for
spanning and independence over \(\mathbb Q\). Multiplication
by the obstruction is invertible on the reduction, so its
determinant is nonzero over \(\mathbb Q\). This contradicts
vanishing at any characteristic-zero point. This proves the
proposition.

## Opposite charts at degrees 99 and 165

**Lemma PlanarDegree165Opposite.**
In the remaining row \((m,n,a,b)=(3,5,9,24)\) there is a
chart \(y=1/v,\ x=v^3(z+C)+g(v)\), with \(C\ne0\) and
\(\deg g\le2\), in which the two outputs \(U,V\) are
polynomials in \(z,v\). They have Jacobian a nonzero
multiple of \(v\). For \(u=3,5\) respectively their
monomials \(z^iv^j\) satisfy
\[
              i\le9u,\quad j\le3u,\quad 5j-2i\le u.              \tag{3}
\]
The coefficient of \(v^{3u}\) is proportional to
\((z^7H(z))^u\) with \(H(0)=1\) and \(H\) quadratic.
For some \(\rho,\tau\in k\) both outputs are polynomials
in \(w,t\) after
\[
                 z=1/w,\qquad v=\rho w+\tau w^2+t w^3 .            \tag{4}
\]

**Proof.**
The first base at \((3,-1)\) is
\(y^{-3}f(xy^3)\) with \(f(T)=T(T-C)^7(T-D)\),
\(CD(C-D)\ne0\). The scalar test at \(C\) gives
\(\sigma=2/5\) and \(E=1/5\), with no preceding positive
integral translation. The correction \(g(v)/v^3\) is
\(O(1/v)\) as \(v\) tends to infinity. Thus the original
\(x\)-degrees, the first face and the scalar face give (3)
and the stated highest row. Differentiation gives the
bracket. It remains to justify the shift \(g\) and the
two polynomiality claims at \(v=0\).

Use flipped axes \(X=y,Y=x\). The primitive start
at \((-1,3)\) is \((24,9)\) after division by \(u\).
The homogeneous mate is \(X^{-2}B(YX^3)\) with
\(3B'-2(f'/f)B\) nonzero constant and \(\deg B=6\).
The simple roots exclude a homogeneous ambiguity and
the degree follows by comparison at infinity. Its start
is \((16,6)\), with proportionality denominator three.
The ordinary and \(Y\)-degree ratios are \(3:5\).

As in the [opposite chart at degree 135](PLANAR_TOTAL_DEGREE_139.md#the-degree-135-chart),
[GGV Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
forces powers \(3u\) at a first tie for \((1,-s)\)
before \(8/3\), with base of degree three in \(X^sY\)
and exponent \(8-3s\) in \(X\). Indeed the anchor is
positive throughout the required interval and
\(24(8-3s)>1-s\) gives commutation, so a tie of either
member is simultaneous. Remove pure shifts of slopes
\(0,1,2\) as needed, preserving both degree ratios and
the primitive tops.

For a genuine split apply the [rational primitive test](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side).
For \(s<1\) the required polynomial on the roots has
degree \(3(1-s)/(8-3s)<1\), and \(s=1\) fails the
slope-one residue test since all earlier shifts were
constant. For \(s>1\) a multiplicity \(d\) must give
\(d(s-1)/(8-3s)\) a positive integral value. A nonzero
root orbit has size the denominator of \(s\).
Among \(4/3,3/2,5/3,2,7/3,5/2\) only the following remain.

1. At two, one double and one simple root.
2. At \(5/2\), a simple zero and two opposite simple roots.

After centering at a root the same power corollary
applies while the new anchor has positive weight.
Indeed the previous anchors cover the interval up to
the split and the new one covers the rest. The bracket
inequality is automatic at positive weights for \(s>1\).
All shifts preserve both degree ratios. A shift at slope
three translates the argument of \(f\) and of its mate,
preserving their degrees and the start ratio. The corollary
also applies in the half-integral Laurent lattice after
centering a nonzero root at \(5/2\).

In case 1 center at the double root, including that shift
in \(g(v)\). The new base anchor is \((6,2)\), so a split
before three could occur only at \(5/2\). Its two simple
roots would require pole order \(3/2\), impossible.
There is no intermediate integral shift. Thus weight at
three is zero by continuity and the \(z,v\) outputs are
polynomial. For the other root the anchor is \((4,1)\).
A linear base permits only a shift at three before four.
At four the weight is zero. In the first chart this means
both outputs are regular under \(z=\rho/v+\theta+vZ\)
with \(\rho\ne0\), for the difference \(\rho\) of the two
centers at slope two and a constant \(\theta\).
Taking \(\tau=\rho\theta\) in (4) makes
\((w^{-1}-\rho/v-\theta)/v\) regular at \(w=0\).
The outputs after (4) are Laurent polynomials in \(w\)
with polynomial coefficients in \(t\), hence polynomial.

In case 2 choose the zero root for the first chart.
At each of the three roots the anchor is \((3,1)\).
There is no allowed shift strictly between \(5/2\)
and three, even in the half lattice. Thus the outputs
are polynomial in \(z,v\) and are regular also under
\(z=\alpha v^{-1/2}+Z\) for one nonzero root \(\alpha\).
Use \(\rho=0,\tau=\alpha^2\) and the square root starting
with \(\alpha w\) in (4). Then \(w^{-1}-\alpha v^{-1/2}\)
is regular as required.

Finally, without a split the weight at \(8/3\) is zero.
In the first chart this gives \(i\le3j\), also after
translation by \(C\). Thus the outputs are polynomial
and (4) works with \(\rho=\tau=0\). This proves the lemma.

## Nine leading possibilities and two boundary choices

**Lemma PlanarDegree165Leading.**
After scaling, the coefficients of the scalar faces and the
quadratic \(H\) lie in one field of degree eighteen. All
choices are conjugate, with a simultaneous specialization
to \(\mathbb F_{191}\) as given below.

Indeed the highest parts for \(5j-2i\) are
\[
     zv\sum_{i=0}^4 a_i(z^5v^2)^i,\qquad
       v\sum_{j=0}^7 b_j(z^5v^2)^j .
\]
The end coefficients \(a_4,b_7\) are nonzero, and the
bracket coefficient at \(v\) gives \(a_0b_0\ne0\).
Scale both to one, so \(J_{z,v}(U,V)=v\). The other
coefficients of the top bracket give
\[
          \sum_{i+j=k}(8i-3k+1)a_i b_j=0,\quad 1\le k\le10.       \tag{5}
\]
The equation at eleven is automatic. Eliminate
\(b_1,\ldots,b_7\) in order, dividing by \(3k-1\).
Adjoin \(T a_4-1=0\) to the last three equations.
Setting \(a_1=0\) gives the unit ideal over \(\mathbb Q\).

For the quadratic write \(H=1+c z+d z^2\). The mate
at \(z+C\) is proportional to \(z H D_0\) with \(D_0\)
cubic, \(D_0(0)=1\). Its equation becomes
\[
       3zH D_0'+(zH'-11H)D_0=-11 .
\]
Eliminating the three coefficients in order gives
\(35c^4-126c^2 d+54d^2=0\), so \(c\ne0\).
Rescaling \(z,v\) by \(r,s\) and renormalizing the outputs
multiplies \(c,a_1\) by \(r,r^5s^2\) respectively.
Thus normalize \(c=a_1=1\). Condition (4) persists with
rescaled parameters, by rescaling \(w,t\) too.

For \(a_1=1\) the rational algebra from (5) with \(T a_4=1\)
has dimension nine. In lexicographic order eliminating
\(a_1,a_2,a_3,a_4\) before \(T\), its basis gives an
irreducible nonic in \(T\) and one linear formula for
each eliminated variable over \(\mathbb Q[T]\).
The checker constructs the basis directly from (5).
The quadratic \(35-126d+54d^2\) is irreducible too.
The degrees are coprime, so adjoining \(d\) gives a
field of degree eighteen. All embeddings therefore give
one orbit of possibilities. The following reduction
satisfies the triangular basis and the quadratic, with
all leading coefficients units at 191 after clearing
denominators as checked in the calculation.
\[
      (a_1,a_2,a_3,a_4,T,d)=(1,15,175,124,57,8)
                                       \pmod {191}.              \tag{6}
\]
In particular the ring over \(\mathbb Z_{(191)}\)
generated by these algebraic coefficients admits this
specialization. Indeed the monic nonic and quadratic give
a free algebra of rank eighteen there, embedded in its
rational field, and the linear formulas use only units
as denominators. The \(b_j\) also belong to this ring.

## The degree-21 passport

**Corollary PlanarDegreeTwentyOnePassport.**
There are exactly nine degree-21 rational maps from the
projective line to itself, up to change of source coordinate,
with the following three marked fibres. Exponents denote
numbers of points of each indicated multiplicity.

| Value | Partition |
|---|---|
| \(0\) | \(3^7\) |
| \(\infty\) | \(5^4,1\) |
| \(1\) | \(11,1^{10}\) |

They form one Galois orbit over \(\mathbb Q\). They are
precisely the covers associated with (5). This gives a
Davenport–Zannier interpretation of the leading calculation.
Compare [Niedbala Giraudin's degree-147 argument](sources/niedbala-giraudin-dz147-2611.00897v1.pdf)
for a different passport.

**Proof.**
Put \(A(t)=\sum a_i t^i,\ B(t)=\sum b_j t^j\).
Equation (5) with the normalizations says
\[
           (A+5tA')B-3tAB'=1 .
\]
This forces \(A,B\) squarefree and coprime. Since
\(\deg A=4\), comparison in highest degree forces
\(\deg B=7\). Set
\[
        F=\lambda B^3/(t A^5),\qquad \lambda=a_4^5/b_7^3 .
\]
The two first fibres follow, and
\(F'=-\lambda B^2/(t^2A^6)\) has leading order \(t^{-12}\)
at infinity. Thus \(F-1\) has order eleven there, and all
other points over one are simple. In particular the
difference of the degree-21 numerator and denominator
has degree ten.

Conversely put the unique simple pole at zero and the
unique point of index eleven over one at infinity.
Factoring the numerator and denominator gives this form
with \(A(0)=B(0)=1\). The derivative has order twelve
in \(1/t\), so the polynomial \((A+5tA')B-3tAB'\)
in its numerator after removing \(B^2\) must be constant,
necessarily one. This recovers (5). The only remaining
coordinate changes are scalings of \(t\), and \(a_1=1\)
fixes this freedom uniquely since \(a_1\ne0\).
The irreducible nonic from the lemma proves the count
and transitivity. The lower equations will exclude all
nine leading possibilities.

## Polynomiality and homogeneous compatibility

**Lemma PlanarHomogeneousSpecialization.**
Let \(R\) be a domain with a map to a field \(F\).
Let \(I\) be generated by weighted homogeneous polynomials
over \(R\) in finitely many variables of strictly positive
integral weights. If the specialized quotient over \(F\)
is finite dimensional, then the original equations have
no nonzero solution over any extension of the fraction
field of \(R\).

Indeed in every sufficiently large weighted degree the
specialized quotient vanishes. The coefficient matrix of
the corresponding monomial multiples of the generators,
with monomials as rows, has full row rank over \(F\).
A nonzero maximal minor remains nonzero over the fraction
field, giving the same spanning conclusion there. Thus
the ideal over the fraction field contains some power
of each variable.

**Proposition PlanarDegree165LayerExclusion.**
There are no \(U,V\) with the two chart conditions and leading
data above.

Subtract constants and subtract a multiple of \(U\) from \(V\)
to make \([z^{21}v^9]V=0\). This is possible by \(a_4\ne0\)
and preserves (3), (4) and all leading data.
Index a coefficient \(p^{(u)}_{ij}\) by its deficit
\[
                          k=u-5j+2i .
\]
For \(i>3j\), polynomiality in (4) determines the coefficient
from strictly earlier layers. Indeed the coefficient of
\(t^j w^{3j-i}\) must vanish, giving
\[
 p^{(u)}_{ij}=-\sum_{d'\ge1}\sum_{r=0}^{d'}
 \binom{j+d'}j\binom{d'}r
       \rho^r\tau^{d'-r}p^{(u)}_{i+2d'-r,j+d'} .               \tag{7}
\]
Indices outside (3) give zero. Each deficit on the right
is \(k-d'-2r\). This is the use of the second chart,
in the spirit of [Niedbala Giraudin's two-sided support
argument](sources/niedbala-giraudin-2611.00896v1.pdf).
Here the same formula also covers both parameters zero.

Give each coefficient weight \(k\), and \(\rho,\tau\)
weights three and one. For the known row at \(j=3u\)
multiply each coefficient by \(h^k\) with a new variable
\(h\) of weight one. Explicitly these coefficients come
from \(a_4 z^{21}H^3,b_7 z^{35}H^5\) before homogenization.
They have \(i\le3j\), so this prescription does not overlap
(7). The original system has \(h=1\).

At total deficit \(k>0\) the bracket equations have zero
right side. A pair of indices \((i,j),(i',j')\) contributes
\(ij'-ji'\) times the product of coefficients at
\((i+i'-1,j+j'-1)\). The second index determines the first
at fixed deficit. The equations are homogeneous for the
indicated weights and linear in the unknowns of the new
layer, with coefficients from (5). Use (7), the prescribed
row and the normalizations first.

Compute now in the specialization (6). The checker reduces
the constant matrix augmented with the identity to track
row operations on the polynomial right side. The counts
include only nonzero compatibility equations in the last
column.

| Deficit | Unknowns | Rows | Free columns | Conditions |
|---:|---:|---:|---:|---:|
| 1 | 11 | 11 | 1 | 0 |
| 2 | 10 | 12 | 0 | 0 |
| 3 | 11 | 11 | 1 | 0 |
| 4 | 11 | 12 | 1 | 0 |
| 5 | 11 | 12 | 1 | 1 |
| 6 | 10 | 12 | 0 | 0 |
| 7 | 10 | 12 | 0 | 1 |
| 8 | 8 | 12 | 0 | 3 |
| 9 | 8 | 12 | 0 | 4 |
| 10 | 6 | 12 | 0 | 5 |
| 11 | 6 | 12 | 0 | 6 |
| 12 | 4 | 12 | 0 | 7 |

The four free columns all belong to \(V\), at \((j,k)\)
equal to \((14,1),(14,3),(13,4),(14,5)\) in order.
Together with \(\tau,\rho,h\) this gives seven variables
of weights \(1,3,4,5,1,3,1\). For the 27 homogeneous
conditions the quotient over \(\mathbb F_{191}\) has
dimension 2216 as a vector space. Its only geometric point
is the origin.

Here is why this finite-field calculation suffices.
Consider the full weighted homogeneous system through
layer twelve, before pivot choices. In the special fibre
the elimination above expresses every successive coefficient
as a homogeneous polynomial in the seven variables.
Thus the full quotient too is finite dimensional.
Apply PlanarHomogeneousSpecialization to the full system
over the ring admitting (6). In particular a sufficiently
large power of \(h\) belongs to its ideal over the fraction
field. This rules out \(h=1\) over any extension and for every
conjugate choice. No assertion about equality of pivot
ranks in the two characteristics is needed. This proves
the proposition.

## Conclusion and checks

The three exclusions together with PlanarDegree165Rows
give PlanarTotalDegree167 over the algebraic closure.
Generation descends by faithful flatness. This concerns
maximum ordinary total degree. Unrestricted plane
inversion remains open here.

Run `python3 verify_total_degree_167.py` in this directory
with Singular on the path. The internal run used Python
3.12.3, SymPy 1.14.0, python-flint 0.9.0 and Singular 4.3.2.
The checker imports [the all-root recursion](verify_total_degree_134.py).
The local 16-sheet calculation retains its
[degree-164 checker](verify_total_degree_164.py).
The normalization, trace and chart arguments and the lifting
justifications are written proofs. Review is internal only.
