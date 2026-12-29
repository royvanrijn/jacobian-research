# Three-term factorial moments arbitrarily close to a common zero

For the ordinary functional \(\Lambda(X^\alpha)=\prod_i\alpha_i!\), a
counterexample with three distinct monomials needs three consecutive
zeros. Consider orders \(2,3,4\). Even in three variables, two exact
zeros can accompany an arbitrarily small fourth moment **of either
sign** relative to the fourth moment of a fixed term's monomial.
The monomials remain separated in their second moments. With 27
variables one can simultaneously make the reduced quartic divisible
by the reduced cubic to any prescribed precision at any finite set
of primes. All these examples have **nonzero** characteristic-zero
resultant.

There is an exact failure if one allows real exponents and replaces
factorials by Gamma values. In a simple three-variable family the
first such height lies between \(8.9999\) and \(8.99999\). The
ordinary integer-height problem is different. We exclude every
height for gaps 1 through 16 in this family, and give a density
argument for the remaining gaps. The
[integer-height theorem](SFC_TERNARY_INTEGER_HEIGHTS.md) now
excludes all gaps, also after fixing the first pair at height
9 and gap 1 and allowing a second arbitrary pair.

[Edo and van den Essen, Definition 2.7 and Conjecture 2.8](https://arxiv.org/pdf/1304.3956)
specify the actual term count. Their Theorem 3.2 concerns two
monomials in two variables. The powers in [Rocks, Theorems 3.3 and
3.10](https://people.math.sc.edu/rocks/BradyRocksSFC2015.pdf)
start from linear forms or sums of own-variable powers with
exponents powers of a common prime. Here the terms overlap and
have two different degrees. We use the symmetry reduction of the
[correlated row calculation](SFC_PHYSICAL_ROW_MERGE_INTERIOR_COLLISION.md)
directly on ordinary moments and the pole construction of the
[simultaneous factorial records](SFC_SIMULTANEOUS_MULTIORDER_FACTORIAL_RECORDS.md).
The arguments below include the required specializations.

## A test on integer heights

Use a row \((10,10,8)\) and one or more pairs of rows
\[
           (h+g,h-g,h),\qquad (h-g,h+g,h),\qquad h\ge g\ge1 .
\]
Each pair can have its own integer parameters. The columns give
monomials \(U,V,W\). With one pair the candidate polynomial is
\[
 z^8(xy)^{h-g}\big((1+is)x^{2g}z^2+(1-is)y^{2g}z^2+t(xy)^g\big).
\]
Write \(E\) for the moment at order \(m\) divided by
\((10m)!\prod_{\rm pairs}(mh)!^2\). For \(i+j+k=m\) its entry is
\[
 w_{ijk}=E[U^i V^j W^k]=
 \frac{(10m-2k)!}{(10m)!}
 \prod_{\rm pairs}\prod_{\ell=1}^{g|i-j|}
                   \frac{mh+\ell}{mh-\ell+1}.                         \tag{1}
\]
The product-exponential integral gives the same formula at real
\(h\ge g\) with integer \(g\), using \(\Gamma(x+1)\) for \(x!\).
All denominators are positive. Separate positive row scalings at
each order do not affect common zeros.

Set \(B=U-V,\ R=U+V+tW,\ v=E[B^2],\ S=E[R^2]\).
The joint law is invariant under exchanging \(U,V\).
Odd powers of \(B\) disappear. For a general phase \(R+bB\),
the second moment forces \(b^2=-S/v\), with \(v>0\). The
remaining two equations are
\[
 C=vE[R^3]-3S E[RB^2]=0,\qquad
 D=v^2E[R^4]-6vS E[R^2B^2]+E[B^4]S^2=0.                          \tag{2}
\]
These are binary forms of degrees three and four when homogenized
by replacing \(U+V\) in \(R\) by \(r(U+V)\). The case \(r=t=0\)
gives no projective solution. Hence the fixed-degree Sylvester
determinant \(P=\operatorname{Res}_{3,4}(C,D)\) vanishes exactly
at projective failure for the three columns, including the chart
\(r=0\). For a real finite root of \(C\), choose \(s=\sqrt{S/v}\)
and \(b=is\). Then \(E[(R+isB)^4]=D/v^2\). Both \(S\) and \(v\)
are strictly positive by full positive support and independence of
distinct monomials as functions.

For a new pair let \(H=h-g\). To keep integer polynomials clear
the denominators in (1) by the full falling product of length \(mg\)
at each order. The new factor becomes
\[
 \prod_{\ell=1}^{d}(mh+\ell)\prod_{\ell=d}^{mg-1}(mh-\ell),
 \qquad d=g|i-j|.
\]
For \(1\le g\le16\) with just one pair, the checker finds \(P(0)>0\)
in the variable \(H\), negative leading coefficient and exactly
one sign variation. Thus the one positive root is simple.
Strict signs bracket its height \(h\) between consecutive integers.
The upper ends in order are
\[
 9,35,78,138,215,309,420,549,694,857,1036,1233,1447,1678,1926,2192.
\]
At \(g=1\) the sharper bracket above has opposite signs and both
the constant and cubic coefficients of \(C\) stay negative. At a
simple determinant zero the Sylvester matrix has corank one, since
all cofactors would otherwise vanish. Thus there is a unique
common projective root (two distinct roots give two independent
evaluation vectors in the kernel). Conjugation fixes it. It is
finite and nonzero by the two coefficients of \(C\). This proves
the claimed three-term failure for the **real-exponent extension**.

## An ordinary example with 207 places of cancellation

Starting with the row \((10,10,8)\), at each step append a pair
of gap \(g=1\) at the first integer height above the real root.
The checker certifies the same one-variation test and strict
brackets at each of the first **seven** steps. In particular no
choice of one last integral height works after any of the first
zero through six choices. This statement concerns those prefixes.

At each of the first six upper endpoints take the unique root of
\(C\) in \((-672,-671)\). The checker verifies opposite endpoint
signs, positive derivative and \(1<S/v<3\) at the root. The first
cubic, up to scale, is
\[
 11412t^3+35712845t^2+29432697840t+7117109193600 .
\]
For example, the first two heights are \(9,1495523\). The
deterministic integer bisections in the checker specify every
height without rounding a floating-point root. For the polynomial
\(F=R+isB\) the following values are rounded for display.

| Pairs | Variables | \(\Lambda(F^4)/\Lambda(U^4)\) |
|---:|---:|---:|
| 1 | 3 | \(2.758\cdot10^{-6}\) |
| 2 | 5 | \(1.230\cdot10^{-12}\) |
| 3 | 7 | \(1.358\cdot10^{-25}\) |
| 4 | 9 | \(2.273\cdot10^{-51}\) |
| 5 | 11 | \(1.157\cdot10^{-103}\) |
| 6 | 13 | \(6.895\cdot10^{-208}\) |

In the last row the ratio is strictly between \(6\cdot10^{-208}\)
and \(7\cdot10^{-208}\). The checker isolates the cubic root by
rational bisection. On an interval of width \(\delta\) the error
in evaluating \(\sum a_jt^j\) at the left endpoint is at most
\(\delta\sum_{j\ge1}j|a_j|672^{j-1}\). The rational gcd of
\(C,D\) is one in every row. The second and third moments vanish
exactly throughout.

## One pair with a growing gap

We now let \(g\) tend to infinity through integers, with a single
real height \(h\ge g\). Put \(\tau=g^2/h\). At bounded positive
\(\tau\) the limiting table is
\[
 w^*_{ijk}(q)=\frac{(10m-2k)!}{(10m)!}q^{12(i-j)^2/m},
 \qquad q=e^{\tau/12}.                                            \tag{3}
\]
All exponents of \(q\) here are integers. The checker computes
the fixed-degree determinant for (3). It has degree 384, a zero
of order 10 at 1, and exactly one sign variation in powers of
\(q-1\). Its unique real root \(q_*>1\) is simple and lies in
\(I=[1.009785,1.009786]\). On \(I\) the cubic has strictly
positive derivative in \([-680,-670]\) and opposite endpoint
signs there, with \(S,v>0\). At this real cubic root \(D\)
is positive at the lower end of \(I\) and negative at the upper
end. The checker proves the endpoint tests by bisection and
bounds the derivatives by interval arithmetic. Thus the root
of the determinant corresponds to this branch.

Let \(A_m(d)\) denote the product over \(\ell\) in (1)
with upper limit \(d\), and set \(n=mh,\ d=g|i-j|\). Expansion
of the two logarithms gives
\[
 \log A_m(d)=\frac{d^2}{n}-\frac{d^2}{2n^2}
           +\frac{d^2(d^2+1)}{6n^3}+O(g^{-3}) .                 \tag{4}
\]
Indeed the linear, quadratic and cubic sums use respectively
\(\ell+(\ell-1),\ \ell^2-(\ell-1)^2,\ \ell^3+(\ell-1)^3\).
For bounded complex \(\tau\), each argument \(\ell/n\) is
\(O(1/g)\) and the remaining sum is \(O(g/g^4)\).
The series also gives the differentiated estimate on smaller
disks. Consequently the actual determinant with entries (1)
is \(P_*(e^{\tau/12})+g^{-2}P_1(\tau)+O(g^{-3})\) locally in
\(C^1\), where \(P_*\) uses (3) and \(P_1\) is fixed. Near
\(\tau_*=12\log q_*\) there is exactly one zero for all sufficiently
large \(g\), by the derivative and endpoint signs. Its height is
\[
                h_g=\alpha g^2+\beta+O(1/g),\qquad
                  \alpha=1/\tau_*                              \tag{5}
\]
for a fixed real \(\beta\), by Taylor expansion at the simple root.
The real cubic branch and the fourth-moment sign change persist.
Choosing \(\lfloor h_g\rfloor-1\) or \(\lceil h_g\rceil+1\)
gives ordinary nonzero residuals of opposite signs tending to
zero. Indeed the tables converge to (3) at \(q_*\), where the
cubic root is simple and the fourth moment vanishes. The two
terms \(U,V\) remain distinct even after second-moment
normalization since \(E[UV]/E[U^2]\to q_*^{-24}<1\).
All three normalized second-moment Gram eigenvalues stay positive.
For instance (3) at order two is represented, up to a common
factor, by \(z^{10}e^T,z^{10}e^{-T},z^8\) with independent
unit exponential \(z\) and centered normal \(T\) of variance
\(\tau_*\).

### Excluding escape from the crossing

Compact positive \(\tau\)-intervals away from \(\tau_*\) are
excluded by convergence. At \(\tau\to0\), \(v=O(\tau)\), and
each mixed moment with \(B^2\) is \(O(\tau)\). Also
\(E[B^4]=O(\tau^2)\) because the term linear in \(\tau\)
takes a fourth difference of a quadratic in \(i-j\). Thus
\(C=O(\tau), D=O(\tau^2)\) as polynomial families at zero.
Their determinant is divisible there by \(\tau^{4+6}\).
Uniform convergence on a complex circle about zero therefore
gives uniform convergence after division on a smaller disk,
by the maximum modulus principle. The limiting quotient is
nonzero at zero by the order-10 test.

For \(\tau\to\infty\) put \(A_m=A_m(mg)\). Rescale \(W\) by
\(\sqrt{A_2}\) and divide order \(m\) by \(A_m\). A mixed
entry with \(d<mg\) tends to zero. To see this,
\[
 \log A_m(d)\le (d/(mg))^2 \log A_m .
\]
Indeed the log of the \(\ell\)-th factor is
\(2\operatorname{arctanh}((\ell-1/2)/(mh+1/2))\).
Its ratio to \(\ell-1/2\) increases, and these weights sum
to \(d^2/2\). The same formula gives
\(\log A_m\ge (mg)^2/(mh+1/2)\to\infty\).
For \(k<m\) the exponent
\((1-k/m)^2+k/m-1\) is negative when \(k>0\), and when
\(k=0\) a mixed entry has \(d<mg\). This proves the assertion
once \(A_2^{m/2}/A_m\) is bounded.

In fact along a subsequence \(g/h\to u\in[0,1]\), Stirling's
formula gives \(A_2^{m/2}/A_m\to b^{m-2}\) for \(m=3,4\),
where \(b=(1-u^2)^{1/4}\). When \(h-g\to\infty\), the common
exponential in \(A_m\) is
\(\exp(m[(h+g)\log(h+g)+(h-g)\log(h-g)-2h\log h])\)
and its prefactor is asymptotic to \(\sqrt{1-(g/h)^2}\).
If \(h-g\) stays bounded, use the same exponential with
\(0\log0=0\). The remaining factor is comparable to
\(h^{-1/2}\) since \(\Gamma(1+m(h-g))\) stays bounded above
and away from zero. These cases cover further subsequences.
Thus the limit has just the three pure entries
\(1,1,b^{m-2}(8m)!/(10m)!\), taking the power as 1 at \(m=2\).
The checker finds a determinant of degree six in \(b\) with
positive constant and nonnegative coefficients. There is no
failure even at \(b=0\).

### Integer incidence

It follows that for all sufficiently large \(g\), any failing
integer height must equal (5). The number \(\alpha\) is irrational.
Otherwise \(q_*\), already algebraic, would be \(e\) to a nonzero
rational power. Recall the short transcendence argument. Given
\(\sum_{j=0}^n a_j e^j=0\) with integral coefficients and
\(a_0\ne0\), choose a large prime \(p>n\) not dividing \(a_0\).
Put \(f(x)=x^{p-1}\prod_{j=1}^n(x-j)^p/(p-1)!\) and
\(L=\sum_{r\ge0}f^{(r)}\). At \(0,\ldots,n\) the derivative
sums are integers by Taylor expansion, all divisible by \(p\)
except \(L(0)\equiv(-1)^{np}(n!)^p\pmod p\). Yet
\(\sum a_j\int_0^j e^{j-x}f(x)\,dx=-\sum a_j L(j)\)
is a nonzero integer tending to zero, since the factorial
dominates a fixed exponential in \(p\).

If the offending gaps had positive upper density, a fixed
block length would give infinitely many blocks with at least
three such gaps. Thus fixed \(0<a<b\) recur at \(g,g+a,g+b\)
infinitely often. The integer
\((b-a)h_g-bh_{g+a}+ah_{g+b}\) would tend to
\(\alpha ab(b-a)\), impossible. This proves density zero,
without an effective last exceptional gap.

## Arbitrary finite prime precision on the same polynomial

Fix finitely many primes, arbitrary positive precisions \(N_p\),
a real tolerance \(\epsilon>0\) and a sign. There are fully shared
ordinary supports in **27 variables**, with column degrees
\(d,d,d-2\), and algebraic \(t,s\) on the real branch above, such that

* \(\Lambda(F^2)=\Lambda(F^3)=0\), and
  \(0<|\Lambda(F^4)/\Lambda(U^4)|<\epsilon\) with the chosen sign.
* Use entries normalized by \(\Lambda(W^m)\) in (2). Every
  coefficient of the remainder of \(D\) by \(C\) has valuation
  at least \(N_p\) at each specified prime. The same holds for
  the ratio \(\Lambda(F^4)/\Lambda(U^4)\) at **every** place above
  each such \(p\), using \(v_p(p)=1\).
* The characteristic-zero projective system has no common zero.

Here the extra variables preserve the symmetry. Their exponent
differences are bounded by 48, independently of precision and
the number of primes. The conclusion concerns arbitrarily small
local errors. It gives no single profile with exact vanishing.

### Three independently adjustable fourth moments

Start with one of the ordinary three-variable supports just
constructed, sufficiently close to (3) at \(q_*\) on the chosen
side. Use \(W\) as the normalizing column. For each cut
\[
             \ell\in\{11,13,25,27,35,37\}
\]
append two rows \(A_\ell+(48,8,0)\), \(B_\ell+(0,40,48)\),
where adding a scalar means adding to every component. Append
also the two rows obtained by swapping the first two columns.
All bases will be positive integers. Within each pair the total
addition is equal across columns.

Put \(z=48i+8j\), \(m=i+j+k\). Before the swap the multiplier
in the \(W\)-normalized table is
\[
 \prod_{a=1}^z\frac{mA_\ell+a}{m(B_\ell+48)-a+1}.                 \tag{6}
\]
At a fixed prime take \(A_\ell+\ell\) and \(B_\ell+48-\ell\)
tending to zero with ratio tending to a given nonzero rational
\(\lambda_\ell\). No \(z/m\) equals a cut. For \(z<m\ell\)
the limiting product telescopes to \(1-z/(m\ell)\), since
\(z\) is even. For \(z>m\ell\) the vanishing factors at
\(a=m\ell,m\ell+1\) give the prescribed ratio, and the remaining
factors give \(z/(m\ell)-1\). This is an identity of rational
limits in every \(\mathbb Q_p\), including at 2 and 3. Thus
each cut multiplies by
\[
 |1-z/(m\ell)|\ \lambda_\ell^{\mathbf1_{z/m>\ell}}
\]
with the ordinary real absolute value on the rational prefactor,
and we include the swapped multiplier as well.

Call the table with every \(\lambda_\ell=1\) the reference table.
In each consecutive pair of cuts take reciprocal ratios.
The open intervals \((11,13),(25,27),(35,37)\) contain
respectively just the indices \(103,211,301\) by the value
of \(z/m\) through orders 2, 3 and 4. Here \(103\) means
\((1,0,3)\), and similarly elsewhere. Hence we can replace
these three reference entries and their swaps by any three
nonzero rational values, leaving every other entry unchanged.

### Making the whole cubic divide the quartic locally

In the reference table set \(301,211,103\) and their swaps
temporarily to zero, obtaining \(D_0\). The lower orders do not
change. Restoring those entries with values \(x,y,z'\) adds
\[
      8t v^2(x+3y)+24t v S(y-x)+8t^3 v^2 z'                     \tag{7}
\]
to \(D_0\) by expansion of (2). Since \(S_1=[t]S\ne0\) and
\(v\ne0\), these three directions span \(t,t^2,t^3\). Take
\(a=D_0(0)/C(0)\), \(b=[t^4]D_0/[t^3]C\). Equate (7)
to \((a+bt)C-D_0\). This has a unique rational solution.

For the limiting tables (3) throughout \(I\), first rescale
by \((10m)!/(8m)!\) to normalize by \(W^m\) and then apply
the reference multipliers. The interval check gives \(v>0\),
\(S_1>0,\ C(0)<0<[t^3]C\) and all three replacement values
strictly positive. These strict inequalities persist on our
sufficiently close ordinary core. The specified rational ratios
therefore exist. The target table has all entries nonzero,
\(v\ne0\), a cubic of full degree, and \(D=(a+bt)C\).

Write each \(\lambda_\ell=u_\ell/v_\ell\) with positive integers
and take \(M=n!\). Use the same \(M\) at all six cuts and put
\[
 A_\ell=M^2+u_\ell M-\ell,\qquad
 B_\ell=M^2+v_\ell M+\ell-48 .
\]
The two small quantities in (6) tend to zero at every fixed
prime and their ratio tends to \(\lambda_\ell\). Polynomial
division is continuous at the target
because the cubic leading coefficient is nonzero. Its roots are
uniformly bounded locally as precision increases, by the monic
equation and the ultrametric inequality. Both \(v\) and the
normalized pure entry \(w_{400}\) tend to nonzero local limits.
Consequently \(D(t)/(v^2 w_{400})\) at **every** cubic root
is as small locally as required, by taking the remainder small
enough. This includes every embedding of the chosen algebraic
point. One may also first make the forms primitive at each prime,
since their coefficient norms have finite nonzero limits.

In the real topology both bases are asymptotic to \(M^2\)
and each factor (6) tends to one. The real cubic branch, the prescribed strict
fourth-moment inequalities and the nonzero projective determinant
persist by continuity. The local and real choices thus apply to
the same ordinary polynomial. Taking the first \(j\) primes at
precision \(j\) and real tolerance \(1/j\) gives one sequence
whose nonzero normalized fourth moments tend to zero both in the
chosen complex embedding and above every fixed prime. This excludes a uniform positive
separation test using just the displayed real and finitely many
local errors.

## Replay and remaining question

Run the [checker](verify_sfc_ternary_near_zeros.py) from the
repository root with Python 3.12.3, python-flint 0.9.0 and
FLINT 3.6.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_sfc_ternary_near_zeros.py
~~~

The internal run passed the determinant signs, brackets and
rational gcd tests. It checks the first ordinary table directly
against factorials, a common-root control and a coprime control.
The polynomial determinants use fraction-free elimination over
the integers with exact divisions. The interval tests use Arb at
192 bits, with 64 subintervals of \(I\) and unit subintervals in
the cubic root chart. The replacement identity is also checked
over the rationals at both endpoints. As a finite check on (6), the
six cuts with ratio \(6/35\) and \(M=210^{24}\) agree with
their local limits to at least 12 places at 2, 3, 5 and 7
and with 1 to within \(10^{-40}\) over the reals. The infinite conclusions
use the arguments above. No independent replay or formal
verification is claimed.

The [integer-height theorem](SFC_TERNARY_INTEGER_HEIGHTS.md)
settles the one-pair question at orders 2, 3 and 4 and also
excludes finishing with an arbitrary pair after the first
rounding to height 9. For [two independently varying pairs](SFC_TERNARY_TWO_PAIRS.md)
both gaps through 10 are excluded at every height. Any infinite
sequence of exceptions would require a height growing faster
than every fixed power of the larger gap. Neither small real
residuals nor arbitrarily precise local divisibility settle the
ordinary Strong Factorial Conjecture.
