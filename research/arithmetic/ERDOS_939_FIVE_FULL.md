# Three 5-full summands in Erdős #939

Let \(R_5(X)\) count ordered triples of positive 5-full integers \(a,b,c\)
with \(\gcd(a,b,c)=1\) whose sum \(d=a+b+c\le X\) is 5-full. We
allow repeats. As usual 1 is 5-full. The [existence classification](ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md#existence-for-each-exponent)
already gives examples with distinct entries. The question here is whether
the count stays bounded.

**Theorem (Counting primitive 5-full sums).**
Using [OpenAI's truncated Vojta theorem A](sources/openai-vojta-2026-12-11.pdf#page=2),
\[
                         R_5(X)\ll X^{1/8}.
\]
An infinite family must supply infinitely many points on a single plane
curve over \(\mathbb Q\) of degree at least eight and geometric genus
zero or one. In genus one each intersection with each of the four
coordinate lines must have order at least five on the normalization.
In genus zero the contact restrictions are given below. In particular
if base-point-free binary forms over \(\mathbb Q\) give a nonlinear
parametrized image with all contact orders at least five, the common
degree of the forms is at least 16.

The truncated height inequality is used as an imported result. The calculations
below were checked internally and are separate from the Lean proof at
\(r=4\). The bound does not decide finiteness. It gives a finite list
of possible supporting curves in principle, without computing their
equations.

## The exceptional curves

View \([a:b:c:d]\) in the plane \(a+b+c=d\). Its height is \(\log d\),
and joint primitivity gives exactly one positive integral representative
of gcd one. Let \(D\) be the four coordinate lines. They have simple
normal crossings and \(K+D\) has degree one as a line bundle on the
plane. The truncated count over \(\mathbb Q\) is at most
\(\log\operatorname{rad}(abcd)\le(4/5)\log d\).
In Theorem A take the hyperplane bundle, rational points, and
\(\varepsilon=1/10\). Outside a proper closed subset the height is
bounded. Discard its isolated points and the curves in the boundary.
An irreducible component over the algebraic closure containing infinitely
many rational points is defined over \(\mathbb Q\), by intersection
with its conjugates. Discard the finitely many singular points as well.

On the smooth projective normalization \(C\) of such a curve, let
\(F_1,\ldots,F_4\) be the four pulled-back coordinate sections.
At each point \(P\) of the union of their zero sets record the row
\((m_1,\ldots,m_4)=(\operatorname{ord}_P F_i)_i\).
At most two entries are positive. Call a point weak if a positive
entry is below five. Put
\[
 e_P=\max_{m_i>0}\lceil5/m_i\rceil,\qquad
 b_P=1-1/e_P .
\]
An infinite family on \(C\) requires
\[
                      2g(C)-2+\sum_P b_P\le0.                  \tag{1}
\]
Indeed, let \(B\) be the reduced divisor of weak points.
After a fixed splitting field extension, off a finite set of places the
sections, map and distinct boundary points have good reduction.
This follows by spreading the smooth curve, the sections with their
divisors and the base-point-free presentation over the localized ring
of integers, also removing the ramified primes. At a contact of depth
\(v>0\) with \(P\), the nonzero vanishing orders give valuations
\(m_i v\) in primitive coordinates. Locally each section is a unit
times the designated power of a parameter, and at least one section is
a unit. Thus \(v\ge e_P\). With absolute normalization the truncated
count of \(B\) is at most \(\sum_{P\in B}h_P/e_P+O(1)\), by the local
height formula, with the sum of omitted local terms bounded below.
Apply Theorem A on \(C\) to \(B\) with any ample height and arbitrarily
small rational tolerance. The difference divisor
\(K_C+\sum b_P P\) cannot have positive degree, since then it remains
ample after subtracting a sufficiently small multiple of the chosen
ample divisor and would have bounded height outside finitely many points.
This proves (1), including the case \(B=0\).

It follows that \(g\le1\) and that in genus one there are no weak
points. In genus zero a rational point identifies \(C\) with
\(\mathbb P^1\). If the image is a line then all contacts have order
one, so (1) permits at most two support points. The four sections
would be two proportional pairs, each cancelling separately in
\(F_1+F_2+F_3-F_4=0\). This is incompatible with positive entries.

## Rational curves and the Wronskian

On \(\mathbb P^1\) the sections are binary forms of degree \(n\), the
plane degree. The same calculation works for any base-point-free
parametrization of degree \(n\) with nonlinear image. The span has
dimension three, any three are independent, and none are proportional.
The Wronskian of a basis is a nonzero section of
\(\mathcal O(3n)\otimes K^{\otimes3}\), of degree \(3n-6\).
Indeed the determinant of derivatives of orders \(0,1,2\) changes by
the cube of the frame factor and the cube of the coordinate derivative,
by triangular row operations. Taking a basis with distinct leading
orders gives a nonzero Vandermonde coefficient.

At a single contact of order \(m\) the Wronskian has order at least
\(\max(0,m-2)\). At a double contact of orders \(m,l\) it has order
at least \(m+l-3+\mathbf1_{m=l}\), using the two vanishing sections
and cancelling the leading term of one if the orders agree. Summing,
subtracting from the total order \(4n\), we obtain
\[
 \sum_P s_P\ge n+6,\quad
 s_P=\begin{cases}
 \min(m,2)&\text{one contact},\\
 3-\mathbf1_{m=l}&\text{two contacts}.
 \end{cases}                                                     \tag{2}
\]
In particular a row contributes at most the sum of the separate
contributions. With no weak points this yields
\(8\lfloor n/5\rfloor\ge n+6\), excluding \(n<15\) except 10.

### Degrees through seven

The [exact checker](verify_erdos939_five.py) lists the row multisets with
column sums \(n\), one or two positive entries per row, satisfying (1)
and (2). It subtracts rows in decreasing lexicographic order, always
using the first unfinished column, and identifies column permutations.
All costs \(30b_P\) are integers. The prune by remaining total degree
is valid since \(s_P\le\sum_i m_i\).
The counts in degrees one through seven are \(0,0,0,0,5,18,66\).

In each case fix the first three points at infinity, zero and one.
The remaining points have coordinates \(p_i\). A column determines a
form up to scalar by multiplying its linear factors with the given
multiplicities. All order-four minors of the coefficient matrix must
vanish. Saturate their ideal successively by the differences between
finite coordinates, including differences from 0 and 1, to discard
collisions. This is a necessary test even over the algebraic closure.
Exact Gröbner bases over \(\mathbb Q\) give the unit ideal in 87 cases.
The two others both have degree six.

* The rows \(0005,0050,0500,5000,0011,1100\), in the order
  \(\infty,0,1,p_0,p_1,p_2\), require \(p_2^2+3p_2+1=0\).
  Each row is unique, so Galois fixes every point. The normalization
  uses rational coordinates, giving a contradiction.
* The other case has two sixth powers of linear forms and two cubes
  of squarefree quadratics. The sixth-power roots are rational. Taking
  these as the axes, the sum of
  \((x^2+bxy+cy^2)^3\) and \(\lambda(x^2+uxy+vy^2)^3\) must have
  only \(x^6,y^6\) terms, both nonzero. All quadratic roots are off
  the axes. Here \(\lambda\ne0,-1\). The odd outer coefficients give
  \(u=-b/\lambda\) and, if \(b\ne0\), \(v=\pm c\).
  If \(b=0\), the even mixed coefficients imply \(c=v\) and
  \(\lambda=-1\). If \(v=-c\), the two even mixed coefficients require
  \(b^2/c=\lambda(\lambda-1)/(\lambda+1)
      =\lambda(\lambda+1)/(1-\lambda)\), impossible over the reals
  (at \(\lambda=1\) the first forces \(b=0\)).
  For \(v=c\) the cubic middle coefficient forces \(\lambda=1\)
  and the even ones give \(c=-b^2\). Rescale \(y\) by \(b\) to obtain
  \[
   (x^2+xy-y^2)^3+(x^2-xy-y^2)^3=2x^6-2y^6 .
  \]
  The relation is unique up to scaling. At coprime integers \(x,y\)
  the quadratics are odd, and the four values have gcd one since
  \(\gcd(2x^6,2y^6)=2\). At least one of the last two values has
  order one at 2. Thus no admissible primitive point arises.

### The two degree-ten tests

With no weak point at degree ten, equality in (2) forces each form to
be a scalar times the fifth power of a quadratic with distinct roots.
[Reznick, Theorem 1.7 and (1.8)](sources/reznick-quadratics-1903.11569v1.pdf#page=5)
classifies four pairwise nonproportional binary quadratics with dependent
fifth powers. Up to complex linear substitution and individual scalings
they are \(i^j x^2+\sqrt{-2}xy+i^{-j}y^2\), \(0\le j<4\).
For the bilinear form polarizing \(B(q,q)=b^2-4ac\) on
\(q=ax^2+bxy+cy^2\), these have diagonal \(-6\) and off-diagonal
entries \(\pm2\). The ratios
\(B(q_i,q_j)^2/(B(q_i,q_i)B(q_j,q_j))=1/9\)
are invariant since substitution multiplies the discriminant by the
squared determinant. Real representatives would have all discriminants
of the same sign. Normalize their absolute values to one. Any three
then give a definite Gram matrix by strict diagonal dominance, impossible
for signature \((2,1)\). Rational forms would give real quadratics
by taking the distinct factors. This excludes degree ten without weak points.

If exactly one point is weak, it is rational. To account for a sum
of savings at least 16, an affected column with positive order \(m<5\)
at this point contributes at most \(2+\min(m,2)\), the other columns
at most four each. Sharing this point between two affected columns
would lower their combined maximum to seven. Sharing with order at
least five also loses at least one when \(m\ge2\).
Consequently one form is \(x^m y^{10-m}\) up to scalar, \(m=2,3,4\),
and the other three are fifth powers of quadratics up to scalar.
Use a chart with the higher order \(j=10-m\) at zero. The three
quadratics can be written \(1+a_i t+b_i t^2\).
Cancellation of degrees zero and one forces either three distinct
\(a_i\) or all equal. In the equal case coefficients at degrees
\(0,2,4\) give a nonsingular Vandermonde system in the distinct \(b_i\).
In the distinct case degree two gives \(b_i=A+B a_i-2a_i^2\).

Let \(g(a)=a^3-u a^2+v a-w\) have roots \(a_i\).
Reduce \((1+at+(A+Ba-2a^2)t^2)^5\) modulo \(g\).
In its coefficient of \(a^2\) all powers of \(t\) except \(t^j\)
must vanish, since the nontrivial relation annihilates \(1,a\) on
the three points and cannot annihilate \(a^2\). For \(j=6,7,8\)
the checker reduces the discriminant of \(g\) to zero modulo these
coefficient equations over \(\mathbb Q\), contradicting distinctness.

### Degree fifteen with no weak point

Each column has at most three roots. By (2) we need total saving at
least 21. Hence there are at least eleven roots counted across the four
columns. At least three columns have type \((5,5,5)\) and the last
has either this type or two roots. The latter possibilities are
\((5,10),(6,9),(7,8)\).

First suppose every column is a rational constant times the fifth power
of a rational cubic. This includes \((5,10)\), since the multiplicities
are divisible by five and the divisor is rational. Absorb the signs of
the relation and the real fifth roots of the constants into cubics
\(U_i\), so \(\sum U_i^5=0\). No two cubics share a root. Otherwise
the remaining two are nonzero there and the sum of their fifth powers
vanishes to order at least five. Of the five linear combinations
factoring that sum only one vanishes, so this cubic vanishes identically.
This contradicts independence.

Put \(K\) equal to the real field obtained by adjoining the four real
fifth roots to \(\mathbb Q\). Its degree is a power of five. Indeed
over a real field a real fifth root of a nonzero element is either
already in the field or of degree five. A proper factor of its binomial
would give a product of \(j\) roots in the field, \(1\le j<5\), which
by reality is the \(j\)th power of the real root. As \((j,5)=1\) this
recovers the root itself. Thus a primitive fifth root of unity \(\zeta\)
has degree four over \(K\), by coprimality with the cyclotomic degree.

For any partition \(ij\mid kl\), a zero of \(U_i+U_j\) is defined
over an extension of \(K\) of degree at most three. At that zero
\(-U_k/U_l\) is a fifth root of unity, necessarily one. Multiplicities
match since exactly one factor vanishes on each side. Thus the cubics
\(U_i+U_j\) and \(U_k+U_l\) are proportional. Apply this to two different
partitions. Two independent relations would put the \(U_i\) in a span
of dimension at most two, impossible because fifth powers of four
nonproportional linear forms in two independent variables are linearly
independent by Vandermonde. Here two nonproportional cubics have
nonconstant ratio, so substitution preserves homogeneous identities.
The two relations must therefore coincide up to scale, forcing
\(\sum U_i=0\). Real numbers with zero sum and zero fifth-power sum
cancel in opposite pairs. Indeed the three-against-one case is excluded
by strict superadditivity, and for fixed positive pair sum \(s\) the
function \(z^5+(s-z)^5\) is strictly decreasing on \([0,s/2]\).
Evaluating away from all zeros gives pair cancellation on infinitely
many real parameters for a fixed pairing, again contradicting independence.

Now suppose the two orders are \(j,15-j\), \(j=8,9\). The roots are
rational by their unequal multiplicities. At either root the other three
forms are nonzero. If another form vanished, the remaining two fifth
powers would cancel to order at least five, again forcing proportionality.
Choose zero for the root of order \(j\), infinity for the other. We need
a linear combination with all weights nonzero of
\[
             (1+a_i t+b_i t^2+c_i t^3)^5,\qquad i=1,2,3,
\]
equal to a nonzero multiple of \(t^j\). Degrees zero and one again
require all slopes equal or all distinct. If all slopes are equal,
degrees two and three annihilate the vectors of \(b_i,c_i\) as well.
Degree four then annihilates the squares of the \(b_i\), forcing
them all equal by Vandermonde and nonzero weights. Degree six now
annihilates the squares of the \(c_i\), giving the same contradiction.

For distinct slopes use the same cubic \(g(a)\) as at degree ten.
Interpolate \(b_i=A+B a_i-2a_i^2\) by the degree-two equation and
\(c_i=C+D a_i+E a_i^2\). In
\[
 \tfrac15(1+at+(A+Ba-2a^2)t^2+(C+Da+Ea^2)t^3)^5\bmod g(a)
\]
the coefficient of \(a^2t^i\) must vanish for \(i\ne j\). At
\(i=3,4,5\) these equations successively determine \(E,D,C\)
linearly with coefficients \(1,4,-2\). For each \(j\) the checker
takes the ideal of the remaining equations at \(6\le i\le15,\ i\ne j\)
in \(\mathbb Q[w,A,v,u,B]\), saturates by the discriminant of \(g\)
and obtains the unit ideal. This finishes degree fifteen.

## Elliptic components of low degree

In genus one every positive order is at least five by (1). Thus \(n\ge5\).
For \(n<10\) each section vanishes at just one point \(P_i\), of order
\(n\), so all four points are rational and distinct. Take one as origin
\(O\). Then \(nP_i=O\) since the divisors are linearly equivalent.
The Wronskian now has degree \(3n\), so \(4(n-2)\le3n\), excluding 9.

For \(n=5,7\) the rational \(n\)-torsion is cyclic. Indeed the real
elliptic group has at most two components and identity component a
circle. For a generator \(T\), translation acts on the space of
sections of \(nO\) via a rational linear map \(U\), using the linear
equivalence of the translated divisor. Then \(U^n\) is a nonzero
scalar. The translates of the section with divisor \(nO\) have distinct
zero points and form an orbit of \(n\) projective sections.
The minimal annihilating polynomial on the cyclic vector divides
\(z^n-c\), where \(U^n=cI\). If \(c\) is not an \(n\)th power,
that binomial is irreducible over \(\mathbb Q\) since some prime
valuation of \(c\) is prime to \(n\) and all roots have that valuation
divided by \(n\). Otherwise rescale to \(c=1\), where the factors are
\(z-1\) and \(1+\cdots+z^{n-1}\), the latter irreducible by Eisenstein
after translation. Dimension one is impossible. The only possible
relation on the orbit therefore uses all \(n\) translates. This
excludes a relation on four.

At \(n=6\), if all four points are killed by 2, the sections are
\(1,(x-e_i)^3\) for the three distinct roots of the Weierstrass
cubic. These are independent by Vandermonde. Otherwise there is a
rational point \(P\) of order three and every rational point killed by
6 belongs to \(\langle P\rangle+E[2]\), by cyclicity at 3. Complete
the square, translate \(x(P)\) to zero and use the flex tangent to
write
\[
 y^2=x^3+(ax+b)^2,\quad P=(0,b),\quad b\ne0.
\]
Write the three nonzero 2-torsion points as \(T_i=(-t_i^2,0)\), where
\(t_i^3+a t_i^2-b=0\). Indeed the inverse formula is
\(t_i=-(a x(T_i)+b)/x(T_i)\). The roots have pairwise product sum
zero. Up to scaling they are \(1+u,u(1+u),-u\), using \(u=t_2/t_1\).
Exclude zero or repeated roots.

For \(A=y-ax-b,\ B=y+ax+b\), sections as functions with poles of
order at most six at \(O\) are as follows.
\[
 \begin{array}{c|c}
 O&1\\
 T_i&(x+t_i^2)^3\\
 P&A^2\\
 P+T_i&C_i=A^2+6r x A+12r^2x^2+8r^3B,\quad r=t_i+a
 \end{array}
\]
For negatives use \(y\mapsto-y\). The line through \(P,T_i\) has slope
\(r\), giving \(x(P+T_i)=2t_i r\). The tangent at \(P+T_i\) passes
through \(P\) and has equation \(A+2rx=0\). Cubing it and dividing
by \(A\) gives \(C_i\) since \(AB=x^3\), with divisor
\(6(P+T_i)-6(O)\) in point notation.

Modulo constants take the coefficient vectors on \(x,x^2,x^3,y,xy\).
For each of the \(\binom{11}3=165\) triples the checker takes the gcd
of its three-row minors in \(\mathbb Q[u]\) and removes factors
supported on excluded parameters. Only \(T_i,\pm P,\pm(P+T_i)\)
with matching signs survive, and \(2a=t_i\). Here \(T_i\) is rational,
so rescale by \(t_i\) over \(\mathbb Q\). Now \(a=1/2,\ b=3/2\),
and the unique relation is
\[
              8A^2+C_i=72+9(x+1)^3 .
\]
The real curve is connected since the cubic is
\((x+1)(x^2-3x/4+9/4)\). The function \(C_i\) is positive near
infinity and has only even orders of zeros and poles. All four terms
are positive off their zeros and poles. The relation has two terms
on each side and cannot represent a positive three-term sum. The
same argument applies after negation. This proves the degree restriction
in genus one.

## Counting the remaining points

A fixed elliptic component contributes at most a power of \(\log(2X)\)
by [Mordell–Weil and the height pairing, Gross, Lecture 1 §4](sources/gross-bsd-lectures-pcmi.pdf).
Indeed the \(x\)-coordinate is a fixed rational function on a plane
chart, so its logarithmic height is \(O(\log(2X))\) by substitution.
The canonical height differs by a bounded amount in the normalization
there. A positive definite quadratic form on the free part of rank
\(r\) gives \(O((1+\log X)^{r/2})\) points including torsion.

On a fixed rational curve the primitive parameter pair has size
\(O(H)\) for \(H=X^{1/n}\) by functoriality of height for base-point-free
forms of degree \(n\). For \(n\ge16\) count all \(O(H^2)\) pairs.
For \(8\le n\le15\), (2) and the tests at ten and fifteen require
a weak point. Each Galois orbit of weak points of size \(q\) determines a
primitive integral binary form \(F\) of degree \(q\) irreducible over
\(\mathbb Q\). At the primitive pair \((x,y)\), its nonzero value is
\(e_P\)-full away from fixed primes. Indeed, after excluding discriminants,
content and denominators, distinct roots reduce distinctly and a
positive valuation of \(F\) is exactly the contact depth at one root,
as in (1). There are \(O(H^{q/e_P})\) possible values. To see this,
pull out the finitely many possible factors at excluded primes with
exponent below \(e_P\). An \(e\)-full number is a product of powers of
exponents \(e,\ldots,2e-1\), by reducing each exponent modulo \(e\).
Sum the bound for the first variable over the convergent series for
each of the higher exponents, allowing both signs for the value.

Two rational weak points suffice, since each gives \(O(H^{1/2})\)
linear values and the two linear forms determine the pair. A single
rational point of weight \(e_P\) gives \(O(H^{1+1/e_P})\) pairs by
allowing one free coordinate.

For \(q=2,3\) each fixed value gives \(O_\varepsilon(H^\varepsilon)\)
pairs. Indeed, after multiplying by a fixed integer the form is a
field norm of \(c x+\theta y\), where \(c\ne0\) is an integer and
\(\theta\) an algebraic integer of degree \(q\). This follows by
factoring \(F(t,1)\) over the field of a root and clearing denominators
(allow a fixed rational multiplier). A principal ideal with given
absolute norm \(m\ll H^q\) divides \((m)\). The ordinary divisor bound
and at most \(q\) prime ideals above each prime give
\(O_\varepsilon(H^\varepsilon)\) ideals for every \(\varepsilon>0\).
For a fixed ideal, compare each generator in the box with one such
generator. All its conjugate absolute values lie between
\(\gg H^{1-q}\) and \(O(H)\) by the norm. The quotients are units
whose logarithmic absolute values lie in a box of side \(O(\log(2H))\).
The unit logarithms are discrete with finite kernel, since only finitely
many algebraic integers in a fixed field have all conjugates bounded.
Packing in the sum-zero hyperplane gives \(O((1+\log H)^{q-1})\)
choices. Absorb this by starting with smaller \(\varepsilon\).
In particular a quadratic orbit gives \(O_\varepsilon(H^{1+\varepsilon})\).

For a cubic orbit with \(e_P=2\) we can remove the small exponent loss
and count \(O(H^{3/2})\) pairs. For \(|F(x,y)|\le H^2\) use the
preceding norm argument and the \(O(H)\) possible values. Otherwise
put \(d_0=\prod p^{\lfloor v_p(F)/2\rfloor}\). Then
\(H^{2/3}\ll d_0\ll H^{3/2}\), since \(\lfloor v/2\rfloor\ge v/3\)
for \(v\ge2\) and the simple factors come from a fixed set.
Choose a divisor \(d\) of \(d_0\) as follows. If there is a prime
factor at least \(H^{3/5}\), take that prime. Otherwise multiply
successive factors until \(H^{3/5}\le d\le H^{6/5}\). This works
for all sufficiently large \(H\).

Modulo \(d^2\) a primitive zero lies in one of \(O_F(3^{\omega(d)})\)
projective classes, where \(\omega\) counts distinct primes.
At a prime of good reduction there are at most three simple roots,
each lifting uniquely. For each fixed bad prime \(p\), use the two
affine charts. The chart polynomial and derivative have an integral
polynomial linear combination equal to a nonzero constant of valuation
\(h\), by separability. At a root modulo \(p^m\) with \(m>2h+1\)
the derivative has valuation at most \(h\). Two such roots agreeing
modulo \(p^{h+1}\) agree modulo \(p^{m-h}\) by Taylor expansion.
Thus the number of roots is bounded independently of \(m\).

In one class the determinant of two distinct projective pairs is
nonzero and divisible by \(d^2\). Their angles modulo \(\pi\) are
therefore separated by \(\gg d^2/H^2\), giving \(O(1+H^2/d^2)\)
pairs per class. For primes \(d\) the sum is
\(O(H^{3/2}+H^{2-3/5})\), even summing over all integers in that range
with the same constant. For composite \(d\) the upper endpoint is
\(H^{6/5}\), so using \(3^{\omega(d)}\ll d^{1/100}\) gives
\(O(H^{(6/5)/100}(H^{6/5}+H^{2-3/5}))\). Both suffice.

### Remaining orbit sizes

With no quadratic orbit and at most one rational weak point, (1) allows
only the four orbit lists below since each point costs at least \(1/2\).
The entries list possible values of \(e_P\), in orbit order, after
a necessary degree test. A dash means no possibility.

| \(n\) | \(1\) | \(3\) | \(4\) | \(3,1\) |
|---|---|---|---|---|
| 8 | – | – | – | – |
| 9 | – | – | – | \((2,2)\) |
| 10 | 2 or 3 | – | – | – |
| 11 | 5 | 3 | – | – |
| 12 | 3 or 5 | 2 or 3 | 2 | \((2,2)\) |
| 13 | 3 or 5 | 3 | – | \((2,2)\) |
| 14 | – | 2 or 3 | – | \((2,2)\) |
| 15 | 2, 3 or 5 | 2 or 3 | – | \((2,2)\) |

For each orbit of size \(l\) keep the row \(r\) of orders from 1 to 4,
replacing larger orders by zero. The row is constant on the orbit.
Enumerate one or two positive entries per row, requiring
\(\sum l b(r)\le2\). The leftover column degrees
\(h_i=n-\sum l r_i\) must each be zero or at least five. Keep only
\[
           \sum l s(r)+2\sum_i\lfloor h_i/5\rfloor\ge n+6.
\]
This follows from (2) because separating the strong contacts can
only increase the upper bound. These loops are in the checker.
At \(n=8\) it also checks the lists \((2),(2,1),(2,2)\), all empty.
Thus at degree eight at least two weak points are rational and the
bound is \(O(H)\) without a loss.

The second degree-ten test eliminates the single weak point at ten.
The other single rational entries give \(O(H^{4/3})\) at degrees
eleven through fourteen and \(O(H^{3/2})\) at fifteen.
A lone cubic orbit gives \(O_\varepsilon(H^{1+\varepsilon})\) at
eleven and \(O(H^{3/2})\) above eleven.

### Four weak points

For the remaining four-point cases \(n\ge9\), let \(F\) be the product
of their orbit forms, a separable binary quartic. Write
\(Z=\max(|x|,|y|)\ll H\). Apply Theorem A on \(\mathbb P^1\) to the
reduced degree-four divisor of roots, with tolerance \(1/200\).
Absorbing finitely many exceptional parameters gives
\[
       \log\operatorname{rad}|F(x,y)|\ge (2-1/200)\log Z-O(1).
\]
Here the good primes in the truncated count are exactly the prime
divisors away from a fixed finite set. Write \(F(x,y)=t z^2\) with
signed squarefree \(t\). Outside that set all positive valuations
are at least two. An odd such valuation \(v\) has \(v-2\ge1\), so
\[
 |t|\ll |F(x,y)|/\operatorname{rad}(|F(x,y)|)^2\ll H^{1/100}.
\]

Fix \(t\). For good odd primes \(p\nmid t\) of separable reduction the
allowed classes in \(\mathbb P^1(\mathbb F_p)\) number at most
\(\nu(p)=(p+1+2\sqrt p+4)/2\). Indeed the smooth double cover
\(tz^2=F\), with \(z\) of weight two, has genus one by Riemann–Hurwitz.
It has an \(\mathbb F_p\)-point. After choosing a geometric origin,
Frobenius is a group endomorphism followed by a translation, by the
group law for morphisms of elliptic curves fixing the origin. The
endomorphism minus the identity has differential \(-1\), hence is
surjective, yielding a fixed point of Frobenius. Now apply
[Hasse's bound, Gross, Theorem 2.1](sources/gross-bsd-lectures-pcmi.pdf).
Each allowed class has two points above it except at most four branch
classes.

Take \(N\) distinct projective parameters for this \(t\). By Cauchy,
at least \(N^2/\nu(p)-N\) ordered distinct pairs agree modulo \(p\).
For each pair the product of primes of agreement divides its nonzero
determinant, of size \(O(H^2)\). Thus for \(P=H^{11/10}\), summing
only over the indicated good primes,
\[
 N^2\sum_{p\le P}\frac{\log p}{\nu(p)}-N\sum_{p\le P}\log p
 \le N(N-1)(2\log H+O(1)).
\]
The first sum is at least \(2\log P-2\log|t|-O(1)\), hence at least
\(2.18\log H-O(1)\). Indeed \(1/\nu(p)=2/p+O(p^{-3/2})\).
Over all primes \(\sum_{p\le P}\log p=O(P)\) by bounding the product
in each dyadic interval via the central binomial coefficient.
Expanding \(\log(\lfloor P\rfloor!)\) then gives
\(\sum_{p\le P}(\log p)/p=\log P+O(1)\), since higher prime powers
cost \(O(P)\). We obtain \(N\ll P\), and summing over \(t\) gives
\(O(H^{1.11})\).

All bounds through degree fifteen are \(O(X^{1/8})\), for example
taking \(\varepsilon=1/100\) in the norm estimates. There are finitely
many components, so this proves the theorem.

## Replay and remaining question

Run `.venv/bin/python research/arithmetic/verify_erdos939_five.py` from
the repository root. The internal run used Python 3.12, SymPy 1.14
and Singular 4.3.2 on the command path. The script checks the rational
contact enumeration and saturated ideals, the degree-ten discriminants,
the degree-fifteen mixed columns, the orbit table and the elliptic minors.
It does not check the analytic
or geometric arguments, construct the exceptional set in Theorem A,
or establish boundedness of \(R_5(X)\). To prove finiteness by this
route one must still exclude infinite admissible subsets on the
remaining curves. Conversely a single such family would disprove it.
