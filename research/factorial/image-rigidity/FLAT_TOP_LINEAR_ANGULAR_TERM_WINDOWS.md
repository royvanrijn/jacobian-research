# Moment windows for a flat top with a linear angular term

Let \(K\) be a field of characteristic zero and let \(\Lambda_n\) be the
factorial functional on \(K[x_1,\dots,x_n]\), with
\(\Lambda_n(x_1^{e_1}\cdots x_n^{e_n})=e_1!\cdots e_n!\). Put
\(S=x_1+\dots+x_n\), let \(n\ge2\) and \(D\ge2\), and consider
\[
 f=S^D+c\,x_1S^{D-2},\qquad c\in K .
\]
For \(D=2\) this is the family of the
[note on a squared sum plus one linear term](SQUARED_SUM_ONE_LINEAR_TERM_BESSEL_WINDOWS.md),
where the moments are tails of Bessel polynomials. The target is the
statement that no two consecutive positive moments \(\Lambda_n(f^m)\),
\(\Lambda_n(f^{m+1})\) vanish, for every \(D\), every order \(m\) and every
\(c\). It is proved there for \(D=2\) and \(n=2,3\). This note treats
\(D\ge3\), and adds orders for \(D=2\) and \(n\ge4\). The
[note on the two-moment window](FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md)
builds on this one and proves the target at every order for \(D\le23\) in
two variables.

- The moment of order \(m\) is a positive constant times a monic integer
  polynomial \(P_m(c)\) of degree \(m\). Two consecutive moments have a common
  zero in \(K\) if and only if \(\gcd(P_m,P_{m+1})\ne1\).
- In every dimension and degree: \(P_m\) never divides \(P_{m+1}\), and a
  common factor of \(P_m\) and \(P_{m+1}\) has even degree. So the target
  follows if the polynomials \(P_m\) of one parity are all irreducible.
- A prime above the order gives the target at the orders \(m\) for which a
  prime \(p>m+\max(n,D-1)\) divides one of four explicit integers near
  \((D-1)m\). For \(D=3\) and \(n=2\) these are the orders with \(2m+3\) or
  \(2m+5\) prime. The same primes make \(P_m\) irreducible at infinitely many
  orders. For \(D=2\) this gives the target in every dimension at the orders
  next to a prime \(m+n\).
- In two variables and for odd \(D\), the moment polynomial of order \(2^K\)
  is irreducible, by its Newton polygon at the prime 2. So the target holds
  at the pairs \((2^K-1,2^K)\) and \((2^K,2^K+1)\).
- In two variables and for \(D\ge3\), the primes dividing \((m+1)(m+2)\) give
  the target when \(m+1\) or \(m+2\) is a prime or twice a prime, with small
  exceptions, and on a set of orders of lower density at least
  \(2\ln2-1>0.38\). Together the criteria cover between 92 and 97 percent of
  the orders up to 20000 for \(D=3,\dots,8\).
- In two variables the moments satisfy a three-term recurrence. It shows that
  no three consecutive positive moments vanish for \(D=3\), and no four for
  \(3\le D\le10\). The second statement contains the Strong Factorial
  Conjecture for \(f\) in two variables for these \(D\), because \(f\) has
  \(2D\) monomials. Both use exact symbolic computations.
- The criteria of this note do not reach every order for any \(D\ge3\). The
  note on the two-moment window does, for \(D\le23\) in two variables. The
  target is open for \(D\ge24\). An experiment with Newton polygons at all
  primes found no obstruction for \(D\le6\) and \(m\le150\).
- Nothing here was reviewed outside this project, and no novelty is claimed.

## The moment polynomials

For an integer \(q\) and \(k\ge0\) write \((q)_k=q(q+1)\cdots(q+k-1)\). Put
\[
 q_m=(D-1)m+n,\qquad
 P_m(c)=\sum_{k=0}^m\binom{m+n-1}{k}\,(q_m)_k\,c^{m-k}.
\]
So \(P_m\) is monic of degree \(m\) with positive integer coefficients, and
\(q_{m+1}=q_m+D-1\).

**Lemma (The moment polynomials).**

\(\Lambda_n(x_1^iS^k)=\dfrac{i!\,(i+k+n-1)!}{(i+n-1)!}\), and for \(m\ge0\)
\[
 \Lambda_n(f^m)=\frac{m!\,(q_m-1)!}{(m+n-1)!}\;P_m(c).
\]

*Proof.* Write \(S=x_1+S'\). Each of the \(\binom{l+n-2}{n-2}\) monomials of
degree \(l\) in \(x_2,\dots,x_n\) contributes \(l!\) to
\(\Lambda_{n-1}(S'^{\,l})\). So
\[
 \Lambda_n(x_1^iS^k)=\sum_{j=0}^k\binom kj(i+j)!\,(k-j)!\binom{k-j+n-2}{n-2}
 =k!\,i!\sum_{j=0}^k\binom{i+j}{i}\binom{k-j+n-2}{n-2}.
\]
The last sum is the coefficient of \(t^k\) in
\((1-t)^{-(i+1)}(1-t)^{-(n-1)}=(1-t)^{-(i+n)}\), which is
\(\binom{i+k+n-1}{k}\). This gives the first formula. Now
\(f^m=\sum_i\binom mi c^i x_1^iS^{Dm-2i}\), so
\[
 \Lambda_n(f^m)=\sum_{i=0}^m\binom mi\frac{i!\,(Dm-i+n-1)!}{(i+n-1)!}\,c^i .
\]
Put \(k=m-i\). Then
\(\binom mk\frac{(m-k)!}{(m-k+n-1)!}=\frac{m!}{(m+n-1)!}\binom{m+n-1}{k}\) and
\((Dm-m+k+n-1)!=(q_m-1)!\,(q_m)_k\). \(\square\)

The constant in front of \(P_m\) is not zero. So \(\Lambda_n(f^m)\) and
\(\Lambda_n(f^{m+1})\) vanish at the same \(c\in K\) if and only if \(c\) is a
common zero of \(P_m\) and \(P_{m+1}\). Such a \(c\) is algebraic over
\(\mathbb Q\), and it exists in some \(K\) if and only if
\(\gcd(P_m,P_{m+1})\ne1\) in \(\mathbb Q[c]\).

Hajir studies the polynomials
\(\mathcal L^{\langle r\rangle}_N(x)=\sum_{j=0}^N\binom Nj(r+1)(r+2)\cdots(r+N-j)\,x^j\),
which are generalized Laguerre polynomials with a negative integral
parameter ([arXiv:math/0406307](https://arxiv.org/abs/math/0406307)). With
\(N=m+n-1\) and \(r=q_m-1\) the coefficient of \(x^j\) is
\(\binom{N}{N-j}(q_m)_{N-j}\). So \(P_m\) is the tail of
\(\mathcal L^{\langle r\rangle}_N\) that keeps the terms of degree at least
\(n-1\), divided by \(x^{n-1}\):
\[
 c^{\,n-1}P_m(c)=\mathcal L^{\langle q_m-1\rangle}_{m+n-1}(c)-\bigl(\text{terms of degree below }n-1\bigr).
\]
For \(D=2\) one has \(r=N\), the Bessel case. For \(D\ge3\) the parameter is
\(r=(D-1)m+n-1\), which grows like \((D-1)N\).

**Lemma (Positivity).**

Let \(m\) be even. Then \(P_m\) has no real zero. Consequently, for every
\(m\ge1\) a common divisor of \(P_m\) and \(P_{m+1}\) in \(\mathbb Q[c]\) has
even degree, and for even \(m\) every divisor of \(P_m\) in \(\mathbb Q[c]\)
has even degree.

*Proof.* Since \(\int_0^\infty x^ee^{-x}\,dx=e!\), the functional is
\(\Lambda_n(P)=\int_{[0,\infty)^n}P\,e^{-S}\,dx\) on real polynomials. For real
\(c\) the polynomial \(f\) is real and not zero, so \(f^m\) is nonnegative and
positive on a dense open set. Hence \(\Lambda_n(f^m)>0\), and \(P_m(c)\ne0\).
A real polynomial without real zeros has even degree. A common divisor of
\(P_m\) and \(P_{m+1}\) divides the one with even index. \(\square\)

**Lemma (No divisibility between consecutive moment polynomials).**

For \(m\ge1\), \(P_m\) does not divide \(P_{m+1}\) in \(\mathbb Q[c]\). Hence
\(\gcd(P_m,P_{m+1})=1\) whenever \(P_m\) or \(P_{m+1}\) is irreducible over
\(\mathbb Q\).

*Proof.* Put \(A=Dm+n-1=q_m+m-1\). Dividing \(P_m\) by its constant term gives
\[
 1+\frac{m}{nA}\,c+\frac{m(m-1)}{n(n+1)A(A-1)}\,c^2+\cdots ,
\]
because the ratio of the terms with \(k=m-1\) and \(k=m\) is
\(\frac mn\cdot\frac1{q_m+m-1}\), and the next ratio is
\(\frac{m-1}{n+1}\cdot\frac1{q_m+m-2}\). For \(m+1\) replace \(m\) by \(m+1\)
and \(A\) by \(A+D\). If \(P_m\) divides \(P_{m+1}\), the quotient of the
normalised polynomials is \(1+ac\). The linear coefficients give
\[
 a=\frac{m+1}{n(A+D)}-\frac{m}{nA}=\frac{n-1}{nA(A+D)},
\]
since \(A-Dm=n-1\). The quadratic coefficients then require
\[
 \frac{(m+1)m}{n(n+1)(A+D)(A+D-1)}=\frac{m(m-1)}{n(n+1)A(A-1)}+\frac{(n-1)m}{n^2A^2(A+D)} .
\]
Multiply by \(n^2(n+1)A^2(A-1)(A+D)(A+D-1)/m\) and insert \(m=(A-n+1)/D\).
The difference of the two sides becomes
\[
 (n^2+nD-3n+1)A^2+\bigl(n^2+n(D-1)^2+D-2\bigr)A+(n^2-1)(D-1),
\]
a polynomial identity that the script checks (check B1). All three
coefficients are positive for \(n\ge2\) and \(D\ge2\), and \(A>0\). So the
two sides differ. If \(P_{m+1}\) is irreducible, the gcd is 1 because
\(\deg P_m<\deg P_{m+1}\). If \(P_m\) is irreducible, the gcd is 1 or
\(P_m\), and the second case was excluded. \(\square\)

So the target holds for all orders as soon as \(P_m\) is irreducible for all
even \(m\), or for all odd \(m\). For \(n=2\) the proof of this lemma and
this consequence were proposed by the repository owner on 25 December 2026.
The lemma does not use irreducibility.

## Primes above the order

Let \(p\) be a prime and \(v\) the \(p\)-adic valuation, extended to an
algebraic closure of \(\mathbb Q_p\). The valuations of the roots of a
polynomial \(g=\sum_ka_kX^k\) with \(a_0\ne0\) are read off the lower convex
hull of the points \((k,v(a_k))\): a side of slope \(s\) and horizontal
length \(\ell\) gives exactly \(\ell\) roots of valuation \(-s\). This is the
theorem on Newton polygons. Apply it to the reversed polynomial
\[
 R_m(X)=X^mP_m(1/X)=\sum_{k=0}^m\binom{m+n-1}{k}(q_m)_kX^k .
\]
The roots of \(P_m\) are the inverses of the roots of \(R_m\), so a side of
slope \(s\) and length \(\ell\) gives \(\ell\) roots of \(P_m\) of valuation
\(s\). Two more facts are used. A common divisor of \(P_m\) and \(P_{m+1}\)
has only common roots. And for a monic \(g\in\mathbb Q[c]\) with
\(g(0)\ne0\), the valuations of the roots of \(g\) add up to the integer
\(v(g(0))\).

**Lemma (Root valuations at a prime above the order).**

Let \(m\ge1\) and let \(p>m+\max(n,D-1)\) be a prime. Let \(j\ge0\) be least
with \(p\mid q_m+j\), and \(e=v(q_m+j)\).

1. \(P_m\) has \(\min(j,m)\) roots that are \(p\)-adic units. If \(j<m\), its
   other \(m-j\) roots have valuation \(e/(m-j)\).
2. If \(j\le D-2\), all roots of \(P_{m+1}\) are units. If \(j\ge D-1\), then
   \(P_{m+1}\) has \(\min(j-D+1,m+1)\) unit roots, and if \(j<m+D\) its other
   \(m+D-j\) roots have valuation \(e/(m+D-j)\).

*Proof.* The binomial coefficients \(\binom{m+n-1}{k}\) and
\(\binom{m+n}{k}\) are units, because \(p>m+n\). Since \(p\ge m+D\), the
\(m+D\) consecutive integers \(q_m,\dots,q_m+m+D-1\) contain at most one
multiple of \(p\), namely \(q_m+j\) if \(j\le m+D-1\). The coefficient of
\(X^k\) in \(R_m\) contains the factors \(q_m,\dots,q_m+k-1\). Its valuation
is \(0\) for \(k\le j\) and \(e\) for \(j<k\le m\). So the polygon is
horizontal up to \(k=\min(j,m)\), and for \(j<m\) it has one more side, from
\((j,0)\) to \((m,e)\). The coefficient of \(X^k\) in \(R_{m+1}\) contains
the factors \(q_m+D-1,\dots,q_m+D-2+k\) with \(k\le m+1\). The factor
\(q_m+j\) occurs when \(D-1\le j\le D-2+k\). So the valuation is \(0\) for
\(k\le j-D+1\) and \(e\) beyond, and it is \(0\) throughout if \(j\le D-2\).
\(\square\)

Put \(b(j)=j\) for \(j\le D-2\) and \(b(j)=j-D+1\) for \(j\ge D-1\).

**Proposition (Coprimality at a prime above the order).**

In the situation of the lemma, \(\gcd(P_m,P_{m+1})\) has degree at most
\(b(j)\). If \(j\in\{0,1,D-1,D\}\), that is, if \(p\) divides one of
\[
 (D-1)m+n,\quad(D-1)m+n+1,\quad(D-1)(m+1)+n,\quad(D-1)(m+1)+n+1,
\]
then \(\Lambda_n(f^m)\) and \(\Lambda_n(f^{m+1})\) have no common zero in
\(K\).

*Proof.* A common root that is not a unit would have the valuation
\(e/(m-j)\) and also \(e/(m+D-j)\), which is impossible. So all roots of the
gcd are units, and their number is at most the number of unit roots of each
polynomial. This is at most \(j\) when \(j\le D-2\), and at most \(j-D+1\)
when \(j\ge D-1\). For \(j\in\{0,1,D-1,D\}\) the bound is at most 1, and the
degree is even by the lemma on positivity. \(\square\)

The case \(j=0\) in two variables is the prime criterion of the earlier
note. The case \(j=1\) in two variables, and its use for \(D=3\), were
proposed by the repository owner on 25 December 2026. For \(n=2\) and
\(D=3\) the four integers are \(2(m+1)\), \(2m+3\), \(2(m+2)\) and \(2m+5\),
and the condition is \(p>m+2\). So the target holds at every order \(m\) for
which \(2m+3\) or \(2m+5\) is prime. For \(p=2m+3\) the valuations of the
coefficients of \(R_m\) are \(0,0,1,\dots,1\) and those of \(R_{m+1}\) are
all zero.

**Proposition (Irreducible moment polynomials).**

Let \(m\ge1\) and let \(p>m+n-1\) be a prime.

1. If \(p\) divides \(q_m\) exactly once, then \(P_m\) is an Eisenstein
   polynomial at \(p\) and is irreducible over \(\mathbb Q\).
2. If \(m\) is even and \(p\) divides \(q_m+1\) exactly once, then \(P_m\) is
   irreducible over \(\mathbb Q\).

In both cases \(P_m\) is coprime to \(P_{m-1}\) (for \(m\ge2\)) and to
\(P_{m+1}\).

*Proof.* The binomial coefficients \(\binom{m+n-1}{k}\) are units, and
\(q_m,\dots,q_m+m-1\) contain at most one multiple of \(p\). In case 1 every
coefficient of \(P_m\) below the leading one contains the factor \(q_m\), and
the constant term has valuation 1. In case 2 the coefficients of \(R_m\) have
valuations \(0,0,1,\dots,1\). So \(P_m\) has one unit root and \(m-1\) roots
of valuation \(1/(m-1)\). Let \(g\) be a monic divisor of \(P_m\) in
\(\mathbb Q[c]\) and let \(r\) be the number of its roots of valuation
\(1/(m-1)\). The valuations of the roots of \(g\) add up to an integer, so
\(r=0\) or \(r=m-1\). Then \(g\) or \(P_m/g\) has degree at most 1. A linear
factor is a rational zero, which the lemma on positivity excludes. The last
statement is the lemma on divisibility. \(\square\)

For \(D=2\) one has \(q_m=m+n\). So for \(f=S^2+c\,x_1\) in \(n\) variables
the moment polynomial of order \(m\) is irreducible whenever \(m+n\) is
prime, and the target holds for the pairs \((m-1,m)\) and \((m,m+1)\). By
the proposition on coprimality it also holds for the pair \((m,m+1)\) when
\(m+n+1\) or \(m+n+2\) is prime. For \(n\ge4\) the earlier note left the
length two open at all orders.

## The prime two for odd top degree

For an integer \(N\ge0\) let \(s(N)\) be the number of ones in its binary
expansion. Then \(v_2(N!)=N-s(N)\) and
\(v_2\binom{N}{k}=s(k)+s(N-k)-s(N)\).

**Proposition (Orders that are powers of two for odd top degree).**

Let \(n=2\), let \(D\ge3\) be odd and \(M=2^K\) with \(K\ge1\). Then every
root of \(P_M\) has 2-adic valuation \((M-1)/M\), and \(P_M\) is irreducible
over \(\mathbb Q\). Hence \(P_M\) is coprime to \(P_{M-1}\) and to
\(P_{M+1}\).

*Proof.* Write \(D-1=2g\). The coefficient of \(X^k\) in \(R_M\) is
\(a_k=\binom{M+1}{k}(q_M)_k\) with \(q_M-1=2gM+1\) and
\((q_M)_k=(q_M-1+k)!/(q_M-1)!\). For \(0\le k\le M\) one has \(k+1<2M\), so
\(s(2gM+k+1)=s(g)+s(k+1)\). Hence
\[
 v_2\bigl((q_M)_k\bigr)=k-s(2gM+k+1)+s(2gM+1)=k+1-s(k+1),
\]
which does not depend on \(g\). For \(k=M\) the binomial coefficient is
\(M+1\), which is odd, and \(v_2(a_M)=M+1-s(M+1)=M-1\). The claim is
\(v_2(a_k)\ge k\) for \(1\le k\le M-1\), that is,
\[
 s(k)+s(M+1-k)-1\ \ge\ s(k+1).
\]
For \(k=1\) both sides are 1. Let \(k\ge2\). Then
\(M+1-k=(2^K-1)-(k-2)\) and \(s(M+1-k)=K-s(k-2)\). If \(k\) is even, then
\(s(k+1)=s(k)+1\), and the claim reads \(s(k-2)\le K-2\). It holds because
\(k-2\) is even and at most \(M-3\), while the only even number below \(2^K\)
with \(K-1\) ones is \(M-2\). If \(k=2y+1\) is odd, then \(s(k)=s(y)+1\),
\(s(k-2)=s(y-1)+1\) and \(s(k+1)=s(y+1)\). With \(s(y)-s(y-1)=1-v_2(y)\) and
\(s(y+1)=s(y)+1-v_2(y+1)\), the claim reads
\[
 s(y)+v_2(y)\le K-1+v_2(y+1).
\]
It holds because \(y<2^{K-1}\), and the ones and the trailing zeros of \(y\)
occupy different places among its \(K-1\) lowest binary digits.

So the points \((k,v_2(a_k))\) with \(0<k<M\) lie above the segment from
\((0,0)\) to \((M,M-1)\), which is the whole polygon. Every root of \(P_M\)
has valuation \((M-1)/M\). The valuations of the roots of a monic divisor of
degree \(d\) in \(\mathbb Q[c]\) add up to the integer \(d(M-1)/M\), so \(M\)
divides \(d\). The last statement is the lemma on divisibility. \(\square\)

So for odd \(D\) the target holds at the pairs \((2^K-1,2^K)\) and
\((2^K,2^K+1)\). For even \(D\) the polygon at 2 has a different shape, for
example the root valuations \(1\) (six times) and \(3/2\) (twice) for
\(D=4\), \(M=8\).

## Primes dividing the order plus one or plus two

In this section \(n=2\) and \(D\ge3\). Then \(q_m=(D-1)m+2\), and the
coefficient of \(X^k\) in \(R_m\) is \(\binom{m+1}{k}(q_m)_k\). For a prime
\(p\) and \(1\le a<p\) the binomial coefficients have the valuations
\[
 v\binom{ap-1}{k}=0,\qquad
 v\binom{ap}{k}=\begin{cases}0,&p\mid k\\1,&p\nmid k\end{cases}\quad(0<k<ap),\qquad
 v\binom{ap+1}{k}=\begin{cases}0,&k\equiv0,1\\1,&\text{otherwise}\end{cases}
\]
with the congruence modulo \(p\). The first is Lucas' theorem. The second
and third follow from \(\binom{N}{k}=\frac Nk\binom{N-1}{k-1}\).

**Lemma (Root valuations at a prime dividing the order plus one).**

Let \(m+1=ap\) with a prime \(p\ge2D-3\) and \(Da\le p-1\). Then

1. \(P_m\) has \((a-1)p\) roots of valuation \(1/p\) and \(p-1\) roots of
   valuation \(2/(p-1)\);
2. \(P_{m+1}\) has one unit root, \((a-1)p\) roots of valuation \(1/p\) and
   \(p-1\) roots of valuation \(1/(p-1)\).

*Proof.* Note \(p\ge D+1\ge5\). The integers \(q_m,\dots,q_{m+1}+m\) run from
\((D-1)ap-(D-3)\) to \(Dap+1\). The multiples of \(p\) among them are
\(((D-1)a+t)p\) with \(0\le t\le a\). None is divisible by \(p^2\), because
\((D-1)a+t\le Da<p\).

For \(R_m\): the factor \(q_m+i\) is divisible by \(p\) exactly when
\(i\equiv D-3\) modulo \(p\). Write \(k=tp+s\) with \(0\le s<p\). The number
of such \(i<k\) is \(t+1\) if \(s\ge D-2\) and \(t\) if \(s<D-2\). With the
binomial coefficient, the valuation of the coefficient of \(X^k\) is \(t\)
for \(s=0\), \(t+1\) for \(0<s<D-2\), and \(t+2\) for \(s\ge D-2\). The
points \((tp,t)\), \(0\le t\le a-1\), lie on the line of slope \(1/p\)
through the origin, and all other points lie above it. The last point is
\((ap-1,a+1)\). The segment from \(((a-1)p,a-1)\) to it has slope
\(2/(p-1)\). The points between have height \(a\) for \(0<s<D-2\) and
\(a+1\) otherwise. They are not below the segment, because
\(2(D-3)\le p-1\). Since \(1/p<2/(p-1)\), these are the sides.

For \(R_{m+1}\): the coefficient is \(\binom{ap+1}{k}(q_{m+1})_k\) with
\(k\le ap\), and \(q_{m+1}+i\equiv i+2\). The number of \(i<k\) with
\(i\equiv p-2\) is \(\lfloor(k+1)/p\rfloor\). So the valuation is \(t\) for
\(s=0,1\), it is \(t+1\) for \(2\le s\le p-2\), and \(t+2\) for \(s=p-1\).
The polygon has the horizontal side from \((0,0)\) to \((1,0)\). The points
\((tp+1,t)\), \(0\le t\le a-1\), lie on a line of slope \(1/p\), and the
other points with \(k\ge1\) lie above it. The last point is \((ap,a)\), and
the segment from \(((a-1)p+1,a-1)\) to it has slope \(1/(p-1)\), with the
points between not below it. \(\square\)

**Lemma (Root valuations at a prime dividing the order plus two).**

Let \(m+2=ap\) with a prime \(p\ge2D-1\) and \(Da\le p-1\). Then

1. \(P_m\) has \(2D-4\) unit roots, \((a-1)p\) roots of valuation \(1/p\)
   and \(p-2D+2\) roots of valuation \(1/(p-2D+2)\);
2. \(P_{m+1}\) has \((a-1)p\) roots of valuation \(1/p\) and \(p-1\) roots of
   valuation \(2/(p-1)\).

*Proof.* Statement 2 is statement 1 of the previous lemma for the order
\(m+1\). For \(R_m\) the coefficient is \(\binom{ap-1}{k}(q_m)_k\) with
\(k\le ap-2\) and \(q_m=(D-1)ap-(2D-4)\). The binomial coefficients are
units. The factor \(q_m+i\) is divisible by \(p\) exactly when
\(i\equiv2D-4\), and never by \(p^2\), as before. So the valuation of the
coefficient of \(X^k\) is \(0\) for \(k\le2D-4\), and it is \(t+1\) for
\(k=2D-4+tp+s\) with \(1\le s\le p\). The polygon is horizontal up to
\(k=2D-4\). The points \((2D-4+tp,t)\), \(0\le t\le a-1\), lie on a line of
slope \(1/p\), and the other points are not below it. The last index is
\(ap-2=2D-4+(a-1)p+(p-2D+2)\) with height \(a\). So the last side has
length \(p-2D+2\) and slope \(1/(p-2D+2)\). \(\square\)

Call a prime \(p\) *admissible for \(m+1\)* if it satisfies the hypotheses of
the first lemma, and *admissible for \(m+2\)* if it satisfies those of the
second lemma and \(p\ne4D-5\). An admissible prime exceeds the square root
of \(D\) times the integer it divides, so there is at most one for each of
\(m+1\) and \(m+2\).

**Theorem (Orders at which two consecutive moments have no common zero).**

Let \(n=2\), \(D\ge3\), \(m\ge1\), and let \(d\) be the degree of
\(\gcd(P_m,P_{m+1})\).

1. \(d\) is even.
2. If \(p\) is admissible for \(m+1\), then \(p\mid d\) and \(d\le m+1-p\).
3. If \(p\) is admissible for \(m+2\), then \(p\mid d\) and \(d\le m+2-p\).
4. If a prime \(\ell>m+D-1\) divides \((D-1)m+2+j\) with \(j\ge0\), then
   \(d\le b(j)\).

Consequently \(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) have no common
zero in \(K\) in each of the following cases:

- \(m+1\) is a prime \(p\ge\max(D+1,2D-3)\);
- \(m+2\) is a prime \(p\ge2D-1\) with \(p\ne4D-5\);
- \(m+1=2p\), or \(m+2=2p\) with \(p\ne4D-5\), for a prime \(p\ge2D+1\);
- there are admissible primes for \(m+1\) and for \(m+2\);
- an admissible prime \(p\) exists and a prime \(\ell\) as in 4 has
  \(b(j)<2p\);
- \(\ell\) as in 4 exists with \(j\in\{0,1,D-1,D\}\).

*Proof.* Statement 1 is the lemma on positivity. Statement 4 is the
proposition on coprimality when \(j\) is the least such index; otherwise
\(j\ge\ell\) and \(b(j)>m\ge d\). For 2, the two polynomials have the common
valuation \(1/p\) with multiplicity \((a-1)p=m+1-p\), and no other, because
\(2/(p-1)\) differs from \(0\), \(1/p\) and \(1/(p-1)\). So the roots of the
gcd all have valuation \(1/p\). Their valuations add up to an integer, so
\(p\mid d\). For 3 the common valuation is again \(1/p\) alone, with
multiplicity \((a-1)p=m+2-p\): the values \(0\), \(1/p\) and \(1/(p-2D+2)\)
differ from \(2/(p-1)\), the last because \(p\ne4D-5\).

In the first two cases \(d\) is a multiple of \(p\) and \(d\le0\). In the
third \(d\) is \(0\) or \(p\), and \(p\) is odd. In the fourth \(d\) is a
multiple of the product of the two primes, which exceeds \(D(m+1)>m\). In
the fifth \(d\) is an even multiple of the odd prime \(p\) below \(2p\). The
sixth is the proposition. \(\square\)

**Corollary (A set of orders of positive density).**

For every \(D\ge3\), the set of orders \(m\) at which the moments of orders
\(m\) and \(m+1\) of \(S^D+c\,xS^{D-2}\) in two variables have no common
zero has lower density at least \(2\ln2-1\).

*Proof.* Fix \(C\ge1\). An integer \(N\) has at most one prime factor \(p\)
with \(p(p-1)\ge CN\). The number of \(N\le x\) that have one with
\(p>\sqrt{Cx}+1\) is \(\sum_p\lfloor x/p\rfloor\) over the primes
\(\sqrt{Cx}+1<p\le x\). By Mertens' theorem on \(\sum1/p\) this is
\(x\ln2+o(x)\). The primes \(p\le\sqrt{Cx}+1\) contribute at most
\(\sum_pp/C=o(x)\). So the set of such \(N\) has density \(\ln2\). Take
\(C=D\). Up to finitely many exceptions, \(m+1\) has an admissible prime
exactly when \(m+1\) lies in this set, and likewise \(m+2\). Two sets of
density \(\ln2\) meet in a set of lower density at least \(2\ln2-1\).
\(\square\)

## A three-term recurrence in two variables

Let \(n=2\) and \(D\ge2\). For integers \(a,b\ge0\) put
\[
 I(a,b)=\Lambda_1\bigl(X^a(X+c)^b\bigr)=\sum_{k=0}^b\binom bk c^k\,(a+b-k)! .
\]
Put \(A_m=(D-1)m+1\), \(E_m=I(A_m,m+1)\), \(F_m=I(A_m+1,m+1)\) and
\(e_m=(Dm+2)!=E_m(0)\). The lemma on moments gives
\(\Lambda_2(f^m)=\sum_i\binom mi c^i\frac{(Dm-i+1)!}{i+1}\), and
\((m+1)\binom mi/(i+1)=\binom{m+1}{i+1}\). Hence
\[
 (m+1)\,c\,\Lambda_2(f^m)=E_m(c)-e_m .
\]

**Lemma (Contiguity relations).**

\(I(a,b+1)=I(a+1,b)+c\,I(a,b)\), and \(I(a,b)=a\,I(a-1,b)+b\,I(a,b-1)\) for
\(a\ge1\). With
\[
 T_b(a,b)=\begin{pmatrix}c&1\\(a+1)c&a+b+2\end{pmatrix},\qquad
 T_a(a,b)=\begin{pmatrix}0&1\\(a+1)c&a+b+2-c\end{pmatrix}
\]
and \(V(a,b)=(I(a,b),I(a+1,b))^{\mathsf T}\), one has
\(V(a,b+1)=T_b(a,b)V(a,b)\) and \(V(a+1,b)=T_a(a,b)V(a,b)\).

*Proof.* The first relation is \(X^a(X+c)^{b+1}=X^{a+1}(X+c)^b+cX^a(X+c)^b\).
On monomials \(\Lambda_1(P')=\Lambda_1(P)-P(0)\); apply this to
\(P=X^a(X+c)^b\) for the second. Then
\(I(a+1,b+1)=(a+1)I(a,b+1)+(b+1)I(a+1,b)\), and with the first relation this
is the second row of \(T_b\). The first relation for \((a+1,b)\) gives
\(I(a+2,b)=I(a+1,b+1)-c\,I(a+1,b)\), the second row of \(T_a\). \(\square\)

Put
\[
 \Phi_m=T_a(A_m+D-2,m+2)\cdots T_a(A_m+1,m+2)\,T_a(A_m,m+2)\,T_b(A_m,m+1)
 =\begin{pmatrix}\alpha_m&\beta_m\\\gamma_m&\delta_m\end{pmatrix},
\]
with \(D-1\) factors \(T_a\). Then
\((E_{m+1},F_{m+1})^{\mathsf T}=\Phi_m(E_m,F_m)^{\mathsf T}\), and
\(\Delta_m=\det\Phi_m=(-1)^{D-1}(m+2)\,c^D\prod_{i=1}^{D-1}(A_m+i)\).

**Proposition (A three-term recurrence for the moments).**

For \(m\ge1\),
\[
 \beta_{m-1}E_{m+1}=(\alpha_m\beta_{m-1}+\beta_m\delta_{m-1})E_m-\beta_m\Delta_{m-1}E_{m-1}.
\]
Put
\(T_m(c)=\beta_{m-1}e_{m+1}-(\alpha_m\beta_{m-1}+\beta_m\delta_{m-1})e_m+\beta_m\Delta_{m-1}e_{m-1}\).
If the moments of orders \(m-1\), \(m\) and \(m+1\) of \(f\) vanish at \(c\),
with \(m\ge2\), then \(c\ne0\) and \(T_m(c)=0\).

*Proof.* The first row of \(\Phi_m\) gives
\(E_{m+1}=\alpha_mE_m+\beta_mF_m\). Multiplying
\((E_m,F_m)^{\mathsf T}=\Phi_{m-1}(E_{m-1},F_{m-1})^{\mathsf T}\) by the
adjugate of \(\Phi_{m-1}\) gives
\(\delta_{m-1}E_m-\beta_{m-1}F_m=\Delta_{m-1}E_{m-1}\). Eliminate \(F_m\).
At \(c=0\) the moments are \((Dm+1)!\). If three consecutive moments vanish
at \(c\), then \(E_i(c)=e_i\) for \(i=m-1,m,m+1\), and the recurrence becomes
\(T_m(c)=0\). \(\square\)

For \(D=2\) a direct computation gives
\(\Phi_m=\begin{pmatrix}(m+2)c&2(m+2)\\(m+2)(2m+5)c&(m+2)(4m+10-c)\end{pmatrix}\)
and \(T_m=-2(m+1)^2(m+2)\,(2m)!\,c^2\). So three consecutive positive moments
of \(S^2+c\,x\) never vanish. This is the length three of the earlier note,
without Bessel polynomials.

For \(3\le D\le10\) the polynomial \(T_m\) was computed with \(m\) as a
symbol. In each case
\[
 T_m(c)=\lambda\,e_{m-1}\,m(m+1)\,c\,\widetilde T_m(c)
\]
with a nonzero rational \(\lambda\) and a polynomial
\(\widetilde T_m\in\mathbb Q[m][c]\) of degree \(2D-3\) in \(c\) whose
leading coefficient has no rational zero \(m\ge1\). This shape was not
proved for general \(D\). For \(D=3\), up to sign,
\[
\begin{aligned}
 \widetilde T_m={}&-2(2m+1)(m+2)\,c^3+(63m^3+207m^2+194m+52)\,c^2\\
 &-27(m+1)(m+2)(3m+1)(3m+2)\,c+9(3m+1)^2(3m+2)(3m+4).
\end{aligned}
\]
So for \(3\le D\le10\), three consecutive zero moments can occur only at a
zero \(c\) of \(\widetilde T_m\), which is algebraic over \(\mathbb Q\) of
degree at most \(2D-3\).

**Theorem (No four consecutive zero moments for top degree three to ten).**

Let \(n=2\), \(3\le D\le10\) and \(c\in K\). No four consecutive positive
moments of \(f=S^D+c\,xS^{D-2}\) vanish. Since \(f\) has \(2D\) monomials for
\(c\ne0\), the Strong Factorial Conjecture holds for \(f\).

*Proof.* Four zero moments at the orders \(m-1,\dots,m+2\) with \(m\ge2\)
give a common zero of \(\widetilde T_m\) and \(\widetilde T_{m+1}\). Both
have degree \(2D-3\) in \(c\) at this \(m\). So the resultant
\(\rho_D(m)\in\mathbb Q[m]\) of \(\widetilde T_m\) and \(\widetilde T_{m+1}\)
with respect to \(c\), computed with \(m\) as a symbol, vanishes at the
integer \(m\). The script computes \(\rho_D\), which is not zero, and all its
rational zeros. They are negative for each \(D\) (check F6). \(\square\)

**Theorem (No three consecutive zero moments for top degree three).**

Let \(n=2\), \(D=3\) and \(c\in K\). No three consecutive positive moments
of \(f=S^3+c\,xS\) vanish.

*Proof.* The discriminant of the cubic \(\widetilde T_m\) with respect to
\(c\) is a polynomial in \(m\) of degree 14. After the substitution
\(m\to m+1\) all its coefficients are positive (check F4, where it is
computed in two ways). So it is positive for real \(m\ge1\), and the cubic
has three real zeros. Suppose the moments of orders \(m-1,m,m+1\) vanish at
\(c\), with \(m\ge2\). Then \(c\) is algebraic and every complex embedding
sends it to a zero of \(\widetilde T_m\), which is real. One of the three
orders is even and positive. This contradicts the lemma on positivity.
\(\square\)

For \(D=5,7,9\) the polynomial \(\widetilde T_m\) has three real zeros at
each \(2\le m\le40\), and for \(D=4,6,8,10\) it has one (F7). Its degree is
\(2D-3\),
so the argument for \(D=3\) does not extend.

## Computations

**Computation (Exact checks and a Newton polygon experiment).**

The script
[`flat_top_linear_angular_windows.gp`](flat_top_linear_angular_windows.gp)
ran in 23 seconds on one core with PARI/GP 2.15.4. Its output is
[`flat_top_linear_angular_windows.txt`](flat_top_linear_angular_windows.txt).
All arithmetic is exact. No check failed.

*Computations that are part of a proof.*

- The polynomial identity in the lemma on divisibility (B1).
- For \(D=3\): the cubic \(\widetilde T_m\), its discriminant from PARI and
  from the classical formula, and the sign of the coefficients (F4).
- For \(3\le D\le10\): the shape of \(T_m\), the resultants \(\rho_D\) of
  degrees 16, 48, 96, 160, 240, 336, 448 and 576 in \(m\), their rational
  zeros and those of the leading coefficients (F3, F6). The rational zeros
  come from the PARI routine `nfroots`. There is no second implementation.

*Checks of proved statements.*

- The moment formula against direct expansion, the two-variable relation
  with \(E_m\), and the first coefficients, for \(n\le6\), \(D\le8\),
  \(m\le30\) (A1 to A4). \(P_{m+1}\) modulo \(P_m\) is not zero for
  \(m\le60\) (B2). No real zero at even orders up to 40 (C1).
- The root valuations at 8365 primes above the order, for \(n\le4\),
  \(D\le8\), \(m\le80\) and \(j\le2D+2\), with the bound on the gcd (D1).
  The valuations for \(D=3\), \(p=2m+3\) (D2). Irreducibility at 482 and 262
  orders named by the proposition (D3, D4). The 2-adic valuations and the
  single root valuation for odd \(D\le11\) and \(M=2^K\le512\), with
  irreducibility for \(M\le64\) (D5).
- The root valuations at 815 and 817 admissible primes for \(D\le8\) and
  \(m\le300\) (E1, E2), and coprimality at the 1758 pairs with \(m\le300\)
  that the theorem certifies (E3).
- The transfer matrices and the recurrence for \(D\le8\) (F1, F2). Three
  real zeros of the cubic for \(2\le m\le3000\) (F5). Coprimality of
  \(\widetilde T_m\) and \(\widetilde T_{m+1}\) at each \(m\le300\) (F8).
- Six inputs built to fail were rejected.

*Counts.* Of the orders \(m\le20000\) the theorem certifies 18677, 18480,
19229, 19140, 18930 and 19127 for \(D=3,\dots,8\) (E4). The admissible
primes alone certify between 9222 and 10690, and the primes above the order
alone between 7811 and 15085. The first orders not certified are 23, 31, 79,
48, 2 and 258. These counts do not include the orders next to a power of two
for odd \(D\).

*Experiment with Newton polygons.* For each prime \(p\) the valuations of
the roots restrict the possible degrees of a common factor, and of a factor
of \(P_m\). Two predictions were written before the first run:

- Q1. For \(D=3,\dots,6\) and \(m\le150\), the polygons at all primes
  together with the even degree certify \(\gcd(P_m,P_{m+1})=1\) at every
  order. Held at all 600 pairs.
- Q2, with low confidence. They certify irreducibility of \(P_m\) for at
  least 90 percent of these orders, and leave only small degrees otherwise.
  Certified at 134, 150, 150 and 148 of the 150 orders. At the others the
  degrees \(1\) and \(m-1\) remain possible. For \(D=3\) these are 16 odd
  orders, among them all \(m\le150\) with \(m+1\) a power of two from 4 on.

Two further statements were formulated from the output of that run:

- H2. The primes dividing \((m+1)(m+2)\) alone, with the even degree,
  certify \(\gcd=1\). A scratch run for \(D\le8\) and \(m\le240\) found the
  two exceptions \((D,m)=(6,2)\) and \((7,6)\). The prediction that it holds
  for \(241\le m\le400\) was written before those orders were computed, and
  it held.
- H1. For a prime \(p>4D-5\) with \(p^e\) exactly dividing \(N=m+1\) or
  \(N=m+2\), every degree admissible at \(p\) is a multiple of \(p^e\). This
  is false: there are 30, 16 and 7 exceptions for \(D=3,4,5\) and
  \(m\le400\), and none for \(D=6,7,8\). The prediction that every exception
  with \(301\le m\le400\) has \(N/p^e>p\) was written before those orders
  were computed, and it held; it also holds for \(m\le300\).

These are finite tests. They prove nothing about other orders or degrees.

## Related work

- Hajir, Algebraic properties of a family of generalized Laguerre
  polynomials, cited above by its arXiv number. He conjectures that every
  \(\mathcal L^{\langle r\rangle}_N\) is irreducible, and proves it for each
  fixed \(r\) and all large \(N\), for \(r\le8\), and when \(N\) is prime to
  \(r!\) or to \(\binom{N+r}{r}\). The abstract, the introduction and
  Section 2 were read in an HTML rendering of the arXiv source on 25
  December 2026; the later sections only through an automated summary. The
  results there concern the full polynomials. No statement on their tails
  was found, and the parameter range \(r\approx(D-1)N\) with \(D\ge3\) is not
  covered by the statements read. The repository owner pointed to this
  paper.
- The methods here are the ones of that paper and of Filaseta and Trifonov,
  in a simpler setting: Newton polygons at primes dividing the degree and
  at primes dividing a rising factorial.
- The earlier note of this repository treats \(D=2\) and contains the case
  \(j=0\) of the proposition on coprimality for \(n=2\). A pattern search of
  the result records of the factorial topic for this family with \(D\ge3\)
  found only that criterion. The search was not exhaustive.
- No search for the three-term recurrence or for the theorems on three and
  four consecutive moments was made beyond this. No novelty is claimed.

## What remains open

- The target at all orders for \(D\ge24\), and in more than two variables
  for \(D\ge4\). For \(D\le23\) in two variables it is proved in the
  [note on the two-moment window](FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md),
  which bounds the degree of a common factor by \(D-2\) at a prime above
  the order. With the criteria of this note alone, the orders not reached in
  two variables are those where \(m+1\) and \(m+2\) have no admissible
  prime, or only one together with no suitable prime above the order. The
  first for \(D=3\) is \(m=23\), with \(m+1=24\), \(m+2=25\), \(2m+3=49\)
  and \(2m+5=51\).
- A statement at the primes that are not admissible. The experiment suggests
  that the primes dividing \((m+1)(m+2)\) nearly suffice, and that a prime
  power \(p^e\) exactly dividing \(m+1\) or \(m+2\) divides the degree of the
  gcd when the cofactor is at most \(p\) and \(p>4D-5\). The lemmas prove
  this only for \(e=1\) and cofactor below \(p/D\). Small primes, and primes
  with a large cofactor, need a different statement. The proposition on
  powers of two is one such statement, for the prime 2 and odd \(D\). An
  order such as \(m=23\) for \(D=3\) needs the polygons at 2 and 3 for
  \(m+1=2^3\cdot3\).
- Irreducibility of \(P_m\) for all even \(m\). For \(D=3\) the polygons
  leave a possible linear factor at some odd orders, which the positivity
  argument cannot exclude.
- Three consecutive moments for \(D\ge4\), and the shape of \(T_m\) for
  general \(D\). For \(D\le10\) three consecutive zeros force \(c\) to have
  degree at most \(2D-3\) over \(\mathbb Q\).
- More than two variables for \(D\ge3\): only the criteria at primes above
  the order are proved there. Several perturbation terms are not treated.
- The computations were not replayed independently, and there is no review
  of this note.
