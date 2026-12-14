# Counting all failed labels by a Riccati equation

Write \(D_m(x+x^{-1})=x^m+x^{-m}\). For every \(m\ge3\) and
\(p\nmid 2m\), among the parameters \(z\in\mathbf F_p\) at most
\[
                            O(m p^{2/3})
\]
give a singular curve \(Y^2=D_m(X)+2-4z\) or a nonordinary Jacobian.
The constant is absolute. For \(m=7\) this counts even a **single**
failed real-cubic label, including on the split class. For example
at 13 the parameter 2 fails only the middle label. The same estimate
with an absolute constant counts failures of either of the two
[quotient quintics](CM_NEWTON_PADE_TERMINATION.md) at any place
over \(p\).

The common input is an elementary estimate for roots in the prime
field of polynomial solutions to second-order differential equations.
It is uniform even in the two upper parameters of a terminating Gauss
series with lower parameter 1. The proof uses the reciprocal logarithmic
derivative. Its differential equation admits just one solution of
small algebraic degree over a rational function field, because a
second one would integrate a differential with nonzero residue.

For rational parameters of height at most \(B\), the estimate gives
simultaneous ordinary reduction for almost all primes through \(X\)
on almost all parameters whenever \(X\to\infty\) and \(X=o(B^3)\).
One can require this for all growing prime prefixes in that range and
restrict to a positive proportion of parameters with three independent
derived factors. The order of quantifiers matters. The density problem
for the fixed threefold at 2 remains open.

## A uniform prime-field estimate

Work over \(k=\overline{\mathbf F}_p\) for \(p\) odd. Let
\(A,B_1,C\in k[x]\) have degrees at most \(d\ge1\), with \(A\ne0\).
Suppose \(H\in k[x]\) is nonzero of degree less than \(p\) and
\[
 AH''+B_1H'+CH=0,\qquad
 \frac{B_1}{A}=\frac{\mu'}{\mu},\qquad \mu\in k(x)^\times .
\]
Require that \(dx/(\mu H^2)\) have nonzero residue somewhere.
A sufficient condition is \(\operatorname{ord}_0\mu=1\) and
\(H(0)\ne0\). There is no degree restriction on \(\mu\).

**Theorem (root count).** For any fractional linear transformation
\(\phi\in\mathrm{PGL}_2(k)\),
\[
 \#\{\xi\in k:H(\xi)=0,\ \xi^p=\phi(\xi)\}\ll_d p^{2/3}.
 \tag{1}
\]
Taking \(\phi(x)=x\) counts roots in \(\mathbf F_p\), including for
coefficients in extension fields. The residue hypothesis has content.
For \(H=x^{p-1}-1\), the equation \(xH''+2H'=0\) holds and all
nonzero elements of \(\mathbf F_p\) are roots. With \(\mu=x^2\)
the differential is exact, with primitive \(1/(x^p-x)\).

Assume \(H\) nonconstant, put \(R=H/H'\), and let \(h\) be the
maximum of the degrees of its numerator and denominator in lowest
terms. Each distinct root of \(H\) is a zero of \(R\), since every
multiplicity is strictly less than \(p\). Define the derivation
\[
 \mathcal D=A\partial_x+(A+B_1 T+C T^2)\partial_T
 \quad\text{on } k[x,y,T].
\]
Under \((y,T)=(x^p,R)\) it acts by \(A\,d/dx\), since
\(A R'=A+B_1 R+C R^2\).

**Lemma (nonvanishing).** Suppose \(0\le a<h,\ 0\le c<p\) and
\[
                         (2a+d)c+a<p .                    \tag{2}
\]
Then every nonzero \(F\in k[x,y,T]\) of \(x,T\) degrees at most
\(a,c\) has \(F(x,x^p,R)\ne0\) in \(k(x)\). The degree in \(y\)
is unrestricted.

**Proof.** Otherwise choose an irreducible factor \(f\) vanishing
after substitution. It depends on \(T\), since monomials \(x^iy^j\)
with \(0\le i<p\) give distinct powers of \(x\). Both \(f\) and
\(\mathcal D f\) vanish after substitution. If \(\mathcal D f\ne0\),
their resultant in \(T\) has \(x\)-degree at most
\(c(a+d)+(c+1)a\). It vanishes on \(y=x^p\), so (2) forces it to
be the zero polynomial. By primitivity and irreducibility,
\(f\mid\mathcal D f\) over \(K=k(y)(x)\), also true when
\(\mathcal D f=0\).

Give \(K\) the derivative in \(x\) fixing \(y\). A root \(r\) of
\(f\) generates a separable extension of degree at most \(c<p\).
Differentiate \(f(x,y,r)=0\) there and compare with
\((\mathcal D f)(x,y,r)=0\). Since \(f_T(x,y,r)\ne0\), this gives
\(Ar'=A+B_1r+Cr^2\). In particular \(r\ne0\). If \(r\ne R\), then
\(u=1/r\) and \(u_0=H'/H\) are distinct solutions of
\(u'=-u^2-(B_1/A)u-C/A\). Consequently
\[
 v=\frac1{u-u_0},\qquad
 v'=1+(2u_0+B_1/A)v,\qquad
 \left(\frac{v}{\mu H^2}\right)'=\frac1{\mu H^2}.
\]
Taking the field trace divided by the extension degree supplies a
primitive in \(K\). Indeed the derivative extends uniquely to separable
extensions and commutes with the embeddings computing the trace.
This is impossible, since a rational derivative has zero residue at
every point, also after extending constants from \(k\) to \(k(y)\).
Thus \(r=R\). Writing \(R=P/Q\) in lowest terms, \(QT-P\) divides
\(f\) in \(k(y)[x,T]\) by Gauss's lemma. This requires \(x\)-degree
at least \(h\), a contradiction. \(\square\)

**Proof of (1).** Choose positive integers \(a,b,c,t\) satisfying
(2), \(c,t<p\), and
\[
 t(a+b+1)+d\,t(t-1)/2 < (a+1)(b+1)(c+1).                 \tag{3}
\]
When \(h\le a\) there are at most \(a\) distinct roots. Otherwise
take an auxiliary polynomial \(F\) of tridegree at most \((a,b,c)\)
and impose the identities
\[
                 (\mathcal D^iF)(x,\phi(x),0)=0,\qquad 0\le i<t.
\]
At step \(i\) the \(x\)-degree is at most \(a+di\) and the
\(y\)-degree at most \(b\). Clearing the \(b\)-th power of the
linear denominator costs at most \(b\) degrees in total for the
substitution. Thus (3) gives a nonzero solution by linear algebra.

By the lemma \(G=Q^cF(x,x^p,R)\) is a nonzero polynomial of degree
at most \(a+pb+hc\). At each counted root with \(A(\xi)\ne0\),
\(Q(\xi)\ne0\) and \(R(\xi)=0\). The first \(t\) iterates starting
at order zero of \(A\,d/dx\) on \(F(x,x^p,R)\) vanish there.
Triangularity with diagonal \(A(\xi)^i\) and \(i! \ne 0\) for
\(i<t\) give multiplicity at least \(t\). Hence for nonconstant \(H\)
the bound is
\[
               \max\{a,\ d+\lfloor(a+pb+hc)/t\rfloor\}.   \tag{4}
\]
For large \(p\) take \(n=\lfloor(p/(d+4))^{1/3}\rfloor\),
\(a=n^2,\ b=c=n,\ t=\lfloor n^2/(d+3)\rfloor\).
The left side of (2) is at most \((d+3)n^3\). The left side of
(3) divided by \(n^4\) tends to
\(1/(d+3)+d/(2(d+3)^2)<1\). Since \(h<p\), (4) proves (1).
The degree bound suffices at the finitely many smaller primes and
a constant has no roots. \(\square\)

## Terminating Gauss series

**Corollary (uniform in both parameters).** For every
\(\alpha,\beta\in\mathbf F_p\) the polynomial
\[
 H(x)=\sum_{j=0}^{p-1}
       \frac{(\alpha)_j(\beta)_j}{(j!)^2}x^j
\]
satisfies (1) with an absolute constant. Here \((\alpha)_j\) is the
rising factorial. In particular this counts the prime-field zeros
of every \(P_n(1-2x)\) for \(0\le n\le(p-1)/2\), with \(P_n\)
the Legendre polynomial.

**Proof.** Write \(k_0\) for the smaller of the representatives of
\(-\alpha,-\beta\) in \([0,p-1]\). The last nonzero term has index
\(k_0\). The coefficient recurrence, including
\((k_0+\alpha)(k_0+\beta)=0\), gives
\[
 x(1-x)H''+(1-(1+\alpha+\beta)x)H'-\alpha\beta H=0.
\]
Use \(\mu=x(1-x)^s\) with \(s\) an integer representing
\(\alpha+\beta\) and \(H(0)=1\). For \(\alpha=-n,\ \beta=n+1\)
this is the Legendre expansion, obtained by extracting degree \(n\)
in \(((1-t)^2+4xt)^{-1/2}\). \(\square\)

The auxiliary polynomial and multiplicity count follow the Stepanov
method described by [Ghosh and Ward, pp. 2–3](https://arxiv.org/pdf/1210.1893).
Their [later preprint, v3, Theorem 1.1 and §5](https://arxiv.org/pdf/1601.06765v3)
attempted an \(O(p^{11/12})\) estimate including upper parameters in
extension fields, with nonzero parameters and nonzero sum.
[The authors' withdrawal notice](https://arxiv.org/abs/1601.06765)
reports uncorrected errors. No estimate or independence assertion
from that preprint is used here. When neither upper parameter is in
the prime field, the top coefficient of the differential equation
need not vanish. Our Gauss corollary asserts nothing in that case.
The additional applications below with extension-field coefficients
come with exact homogeneous equations. Priority remains unchecked.

## Dickson curves in growing genus

Use the smooth projective models. Put \(M=(p-1)/2\) and define
\[
 C_{m,z}:\ Y^2=D_m(X)+2-4z,\qquad
 R_m=\{r:0<r<m,\ r\equiv m\bmod 2\}.
\]

**Theorem (all labels).** For \(m\ge3,\ p\nmid 2m\) and
\(z\in\mathbf F_p\setminus\{0,1\}\), \(C_{m,z}\) is smooth of
genus \(\lfloor(m-1)/2\rfloor\) after completion, with ordinary
Jacobian precisely when
\[
             \prod_{r\in R_m} P_{\lfloor rp/(2m)\rfloor}(2z-1)
                     \ne 0\pmod p.                         \tag{5}
\]
In particular the number of excluded or nonordinary parameters is
\(O(m p^{2/3})\). Thus a proportion tending to one works for any
one \(m=o(p^{1/3})\) with \(p\nmid m\).
Simultaneously for all \(3\le m\le L=o(p^{1/6})\) the same conclusion
holds, with exceptional proportion \(O(L^2p^{-1/3})\).

**Proof.** Set \(a_0=2z-1,\ e=m\bmod 2\) with \(e\in\{0,1\}\).
Use the cover
\[
 y^2=x^e Q(x^m),\qquad Q(t)=1-2a_0t+t^2,\qquad
 X=x+x^{-1},\quad Y=y/x^{(m+e)/2}.
\]
It is smooth after completion since \(Q\) has distinct nonzero roots
and \(p\nmid 2m\). The roots downstairs are the images of the \(2m\)
roots upstairs away from zero, paired without fixed points under
inversion. Thus there are \(m\) distinct roots downstairs. The
extension of function fields is separable quadratic.

Write \(E_j=x^{j-1}dx/y\), \(1\le j\le m+e-1\).
For \(r=m-2i\in R_m\), set \(h=(r+e)/2\) and \(h'=m+e-h\).
The differences \(E_{h'}-E_h\) are the pullbacks of a basis, since
\[
 E_{h'}-E_h=(x^i-x^{-i})\,dx/(xY)
      =\frac{x^i-x^{-i}}{x-x^{-1}}\,dX/Y
\]
and the multiplier is a monic polynomial in \(X\) of degree \(i-1\).

By [Achter–Howe, corrected v5, §§2.2, 2.5 and 3.1](https://arxiv.org/pdf/1710.10726v5)
the Cartier entry on the cover in row \(h\), column \(j\) is
\[
                   [t^{(hp-j-eM)/m}]\,Q(t)^M
\]
with a nonintegral exponent giving zero. For \(e=1\) compare
[Novoselov, Theorem 4, with constant parameter \(b=1\)](https://arxiv.org/pdf/1902.05992v1).
Write \(rp=2mk+v\), \(0<v<2m\). The remainder is neither 0 nor
\(m\) since \(p\) is a unit modulo \(2m\). The unique possible
column is \(j=(v+e)/2\), with exponent \(k\). The paired indices
\(h',m+e-j\) give the complementary exponent \(p-1-k\) with the
same coefficient by reciprocity. Multiplication by \(p\) permutes
the residue pairs modulo sign, including for composite \(m\).
The middle index when present is fixed. On the differences this
gives a permutation matrix with row weights up to sign
\[
              [t^k]Q(t)^M=P_k(a_0),
\]
since \(k\le M\) and the binomial exponent agrees with \(-1/2\)
to this order. Cartier commutes with separable pullback by using a
common separating variable. Its invertibility is equivalent to
ordinarity by the Frobenius congruence in §2.5 of Achter–Howe.
This proves (5). Now use the Gauss corollary at \(x=1-z\) and sum
the bounds first over the labels and then over \(m\). \(\square\)

A related estimate applies to the covers with arbitrary twist.
For \(p\nmid2m\), \(b_0\in\mathbf F_p^\times\), and either
\(e=0,1\), at most \(O(m p^{2/3})\) values of \(a\in\mathbf F_p\)
make
\[
                     y^2=x^e(x^{2m}+a x^m+b_0)
\]
singular or nonordinary. Exclude \(a^2=4b_0\) and rescale \(x\) by an
\(m\)-th root of \(\sqrt{b_0}\) over \(k\), absorbing the scalar
into \(y\). In the preceding row calculation now use **all** indices
\(1\le h\le m+e-1\) with \(r=2h-e\), pairing \(r\) with \(2m-r\)
and allowing \(r=m\) when present. Its exponent is then \(M\).
The same permutation and Legendre calculation applies with
\(a_0=-a/(2\sqrt{b_0})\). The distinct arguments
\(\xi=(1-a_0)/2\) satisfy \(\xi^p=\xi\) or \(\xi^p=1-\xi\)
according as \(b_0\) is a square or a nonsquare. Apply (1) in each
case.

## Two quotient quintics

**Corollary (all places).** For \(p\ge5\) outside \(7,13,17\),
at most \(O(p^{2/3})\) parameters \(z\in\mathbf F_p\) give a
singular or nonordinary reduction of either quotient at **any**
place above \(p\). One may include all singularities of the two
differential equations for each family in this bound.

**Proof.** Take \(u=z\) in the [quotient operators and one supported
row lemma](CM_NEWTON_PADE_TERMINATION.md). At each place the ordinary
test is nonvanishing of both normalized polynomials \(H_j\).
Each has \(H_j(0)=1\), degree less than \(p\) and a homogeneous
equation of coefficient degrees at most four. In the notation
\(U=u(1-4u)(1-Lu),\ V=1-Mu\) of that calculation, the respective
integrating factors are \(U\) and \(U/V\), since the second
logarithmic derivative is \(U'/U+M/V\). Both have order one at zero.
Apply (1) with the identity transformation even at the inert places,
where the coefficients lie in \(\mathbf F_{p^2}\). The singularities
cost only a bounded number of extra points by the quotient
discriminant and leading coefficients. \(\square\)

## Prime prefixes for rational parameters

Write \(z=s/t\) in lowest terms with \(t>0\). Sample uniformly
from \(|s|,t\le B\), optionally requiring \((s,t)\equiv(s_0,t_0)\)
modulo a **fixed** \(N\) with \(\gcd(s_0,t_0,N)=1\). Use \(N=1\)
for no restriction. Count a prime as a failure if it divides \(2m\),
is below 5 or in \(\{7,13,17\}\), if \(z\) reduces to infinity,
or if any test in (5) or the two quotient families fails, including
the excluded or singular parameters above. Thus success means good
ordinary reduction simultaneously. Let \(E_z(x)\) count such failures
through \(x\) for the chosen \(m\).

**Theorem (uniform prefixes).** For \(2\le Y\le X\) and sufficiently
large \(B\) depending on \(N\),
\[
 \mathbf E_B\sup_{Y\le x\le X}\frac{E_z(x)}{\pi(x)}
       \ll_N m\left(Y^{-1/3}+\frac{X^{2/3}}{B^2}\right).       \tag{6}
\]
For \(m=7\), \(Y\to\infty\), \(X=o(B^3)\), the supremum tends to
zero in probability. This holds also relative to the split primes
in the real seventh cyclotomic subfield and relative to their
complement. The simultaneous version for all \(3\le m\le L\) has
\(L^2\) in place of \(m\).

**Proof.** There are \(\asymp_N B^2\) choices. Indeed Möbius
inversion for the common divisor gives main term
\((2B^2/N^2)\prod_{q\nmid N}(1-q^{-2})\) over primes \(q\), with
error \(O_N(B\log(2B))\) by counting the two coordinates separately.
Over any one point of \(\mathbf P^1(\mathbf F_p)\) there are
\(O(1+B^2/p)\) primitive pairs in the box. In fact two distinct
pairs have nonzero determinant divisible by \(p\). Their lengths
are at most \(\sqrt2 B\), so their angles in the upper half-plane
are separated by at least \(p/(2B^2)\).

From the local counts and this spacing, a given prime fails with
probability
\[
                        \ll_N m(p^{-1/3}+p^{2/3}/B^2).
\]
This covers the automatically excluded primes as well, since
\(p\mid m\) implies \(m\ge p\). Summing over primes through \(x\)
and dividing by \(\pi(x)\) gives the right side of (6) with \(Y,X\)
both replaced by \(x\), by the elementary Chebyshev bounds and
dyadic summation. On each interval \([w,2w]\) the fraction is at
most \(E_z(2w)/\pi(w)\). Sum the expectations for \(w=2^jY\le X\).
Both geometric series are controlled by their respective endpoints.
Markov's inequality gives the probability statement. The two prime
classes have positive natural density by the prime number theorem in
progressions, so their denominators stay comparable to \(\pi(x)\)
for all sufficiently large \(x\). Sum over \(m\) for the last claim.
\(\square\)

For \(m=7\) one may take \(N=13\cdot127189\) and
\((s_0,t_0)=(2,1)\). Every such parameter retains the two smooth
reductions of [the independent fiber](CM_NEWTON_FRACTIONAL_TERMINATION.md#the-three-failure-tests-and-independence).
The real multiplication correspondences on the cover exist throughout
the smooth family. The same two incompatible quadratic Frobenius fields
therefore force geometric endomorphism algebra
\(\mathbf Q(\zeta_7+\zeta_7^{-1})\) and the same three independent
derived factors by the cited argument. This restriction **forces**
two failures and still gives (6).

In particular, for fixed \(m=7\), taking \(Y=X=B^2\) shows that
at most \(O_N(B^{4/3}/\eta)\) parameters have failure fraction at
least \(\eta>0\) through \(B^2\). This allows any particular
rational parameter to stay exceptional. Controlling split primes
at a fixed center still requires an argument beyond this estimate.

## A finite certificate and checks

At the split prime \(127189\) use \(d=2\), the Legendre degree
\(k=\lfloor rp/14\rfloor\) as an upper bound on \(h\) and these
choices in (2)–(4).

| \(r\) | \(k\) | \(a\) | \(b\) | \(c\) | \(t\) | upper bound |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 9084 | 701 | 11 | 90 | 589 | 3766 |
| 3 | 27254 | 1000 | 25 | 63 | 876 | 5593 |
| 5 | 45424 | 1187 | 36 | 53 | 1046 | 6682 |

After also discarding 0 and 1 this leaves **at least 111146**
ordinary parameters. The entries bound the sizes of the individual
zero sets, without assuming disjointness. In fact there are exactly **127183** smooth ordinary
parameters. Computing the monic gcd of each
\(P_k(1-2z)\) with \(z^p-z\) gives the full sets
\(\{2,127188\},\ \varnothing,\ \{12964,114226\}\), respectively.
Changing the sign of the argument only multiplies by \((-1)^k\).

Run [the checker](verify_cm_newton_riccati_ordinary.py) with
`sage -python verify_cm_newton_riccati_ordinary.py` in SageMath 10.9.
Besides the certificate and the three exact gcds it checks all 3354
pairs of Gauss parameters over the odd primes through 31 and compares
the ordinary tests with direct Cartier determinants on 1483 Dickson
quotients and 6336 covers. It uses \(3\le m\le13,\ p\nmid m\),
all smooth finite parameters away from the listed exclusions and
both \(b_0=1\) and a generator of \(\mathbf F_p^\times\) for each
cover type. These are internal finite checks. The uniform estimates
rest on the written proofs.
