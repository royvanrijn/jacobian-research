# The two-moment window for a flat top with a linear angular term

Let \(K\) be a field of characteristic zero and \(\Lambda_n\) the factorial
functional on \(K[x_1,\dots,x_n]\), with
\(\Lambda_n(x_1^{e_1}\cdots x_n^{e_n})=e_1!\cdots e_n!\). Put
\(S=x_1+\dots+x_n\), let \(n\ge2\) and \(D\ge2\), and
\[
 f=S^D+c\,x_1S^{D-2},\qquad c\in K .
\]
The target is that no two consecutive positive moments \(\Lambda_n(f^m)\),
\(\Lambda_n(f^{m+1})\) vanish, for every order \(m\) and every \(c\). The
[note on moment windows for this family](FLAT_TOP_LINEAR_ANGULAR_TERM_WINDOWS.md)
reduces it to the coprimality of two integer polynomials \(P_m\), \(P_{m+1}\)
and proves it on a set of orders. This note proves it in two variables: for
every integer \(D\ge2\), every order and every \(c\). The proof has four
parts. For \(2\le D\le23\) it goes through primes in a window and lists
of divisors. For every \(D\) the orders \(m\le200\) are settled by one
prime for each order. For \(D\ge63\) and \(m\ge200\) the root circles of
two consecutive orders are compared through the traces of a tridiagonal
matrix. For \(24\le D\le99\) and \(m\ge200\) these traces, which are
polynomials in the order, are computed exactly for the first sixteen
powers, and a derivative along a chord decides, with one exact certificate
for each \(D\). The proof rests on the computations of
the script named below. It was not reviewed outside this project. In more
variables the note proves the target for \(D=2,3\) in up to twelve
variables, at the orders \(m\le10\) in every dimension, and at the orders
\(n-1\le m\le p_D-n-1\), where \(p_D\) is the largest prime factor of
\(D\). For a real \(D\) it proves that \(P_m\) and \(P_{m+1}\) have no
common root in four ranges of \((D,m)\): \(D\ge128(m+1)\); \(D\ge105\) and \(m\ge4\);
\(D\ge65\) and \(m\ge30\); \(D\ge63\) and \(m\ge200\). With the orders up
to 30 the third range gives every order for every real \(D\ge65\).

- At a prime \(p\) above the order, the roots of \(P_m\) and of \(P_{m+1}\)
  that are \(p\)-adic units reduce to the roots of two polynomials of one
  hypergeometric family, of degrees \(j\) and \(j-D+1\) and with parameters
  differing by one. These are the residual polynomials on the horizontal
  sides of the two Newton polygons. A contiguous relation between them
  confines their common roots to the zeros of an explicit polynomial \(b\) of
  degree \(D-2\). So a common factor of \(P_m\) and \(P_{m+1}\) has degree at
  most \(D-2\), in every dimension, at every order that has such a prime.
- For \(D=2\) the polynomial \(b\) is a nonzero constant. This gives the
  target without the irreducibility of the Bessel polynomials, and in every
  dimension at the orders with a prime in \((m+n,2m+n]\).
- For \(D=3\) a common factor has degree at most one, and its degree is even.
  This gives the target for \(D=3\) at every order with such a prime, and at
  every order in up to twelve variables.
- In two variables the contiguous relation lifts to an exact identity between
  \(P_{m+1}\), \(P_m\) and \(P_m'\) with a second explicit polynomial
  \(\tilde\gamma\). A common factor that divides \(b\) also divides
  \(\tilde\gamma\). If \(b\) and \(\tilde\gamma\) are coprime, a common factor
  \(g\) has a nonzero resultant with \(b\) which is divisible by many primes
  above the order and is small. This is a contradiction once the order has
  \(3D-4\) such primes. For \(4\le D\le10\) the coprimality of \(b\) and
  \(\tilde\gamma\) at every order is an exact computation.
- The supply of primes comes from the bounds of Rosser and Schoenfeld for
  the Chebyshev function. The finitely many remaining orders are settled by
  an exact computation.
- For every \(D\ge3\) the target holds in two variables on a set of orders
  of lower density at least \(\ln2\).
- The polynomials \(b\) and \(\tilde\gamma\) satisfy a three-term recurrence
  in \(D\). Its Casoratian is a monomial and descends to the constant of the
  case \(D=2\). It shows that \(b\) and \(\tilde\gamma\) are coprime unless
  \(Dm+3\) divides an explicit integer \(Q_D\). So for every \(D\ge4\) the
  target holds in two variables at all orders \(m\ge Q_D\).
- The coefficients of \(b\) have a closed form. With it, a prime
  \(p\ge D^2\) dividing any of the shifted integers \(Dm+3+i\) with
  \(D/2<i\le D-1\), \(i\ne D-3\), also makes \(b\) and \(\tilde\gamma\)
  coprime. So an exceptional order needs about \(D/2\) consecutive integers
  without a prime factor above \(D^2\), besides \(Dm+3\) dividing \(Q_D\).
- The same argument with all valuations kept bounds the exponent of every
  prime in these shifted integers. So at an exceptional order each
  \(Dm+3+i\) divides an explicit integer \(Q_{D,i}\), and the exceptional
  orders of a given \(D\) can be listed without a resultant. The list is
  empty for \(D\le12\) and \(D=14\). With a count of primes and a finite
  computation this gives the target at every order for \(D=11\) and
  \(D=12\).
- At one prime the valuations of the shifted integers are bounded by the
  valuations of differences of shifts, except at one shift. This bounds the
  product of the shifted integers at an exceptional order, and it gives a
  short list of divisors that contains every exceptional order. The lists
  were computed for \(D\le23\) and contain no exceptional order. For every
  \(D\ge13\) the interval of the criterion has enough primes once
  \((D-1)m+D\ge e^D\). With a finite computation this gives the target at
  every order for \(13\le D\le23\).
- The divisor conditions are satisfied at the order \(m=1\) whenever
  \(2D+1\) is composite, for \(7\le D\le120\), and at some orders
  \(m=2,3,4\). So they do not by themselves give a proof for all \(D\).
- For a fixed order the resultant of \(P_m\) and \(P_{m+1}\) is a
  polynomial in \(D\). For real \(D>1-n/(m+1)\) it is nonnegative, and its
  zeros there have even multiplicity. With an exact computation of the resultant this
  gives the target for every \(D\) at the orders \(m\le30\) in two
  variables and at the orders \(m\le10\) in every dimension. The
  coefficients of the resultant in \(D-2\) are positive for \(m\le30\)
  except at \(m=25\), where three are negative. So their positivity is not
  a statement about all orders.
- At \(D=0\) both polynomials are divisible by \(c^n\), and the cofactors
  are two consecutive Laguerre polynomials. So the lowest term of the
  resultant in \(D\) is \(\pm E_{n,m}D^n\) with an explicit integer
  \(E_{n,m}\) whose prime factors are at most \(m+n\). A common root at a
  nonzero integer \(D\) forces \(D\mid E_{n,m}\). This gives the target in
  every dimension at the orders \(n-1\le m\le p_D-n-1\), where \(p_D\) is
  the largest prime factor of \(D\).
- In two variables one prime \(p>m+2\) settles an order for all nonzero
  integers \(D\) at once, without a resultant: it is enough that \(P_m\) and
  \(P_{m+1}\) are coprime modulo \(p\) at the residues \(D=1,\dots,p-1\).
  Such primes were computed for every order \(m\le200\). For
  \(2\le m\le30\) the resultant divided by \(D^2\) and by its content is
  irreducible.
- The criterion uses the product of all window primes, and not only the
  primes inside the interval. For \(D\ge24\) and \(m\ge16D\) this product
  is large enough, by an elementary bound for products of consecutive
  integers and the bounds of Rosser and Schoenfeld. So for \(D\ge24\) the
  target holds at every order \(m\ge16D\) at which \(b\) and
  \(\tilde\gamma\) are coprime. For \(24\le D\le100\) an exact computation
  gives it at every order below \(16D\).
- For a real \(D\ge128m\) the roots of \(P_m\), divided by \(D\), lie
  close to the circle \(|u+m|=m\): \(|u+m|^2\) differs from \(m^2\) by at
  most \(27|u|^2/D\). The circles of two consecutive orders meet only at
  0. So
  \(P_m\) and \(P_{m+1}\) have no common root for real \(D\ge128(m+1)\).
  The lemma and its proof are due to the repository owner. They use no
  primes and no computation.
- The primes above \(m+D-1\) that divide \(q_m+j\) with \(j\le D-2\) can be
  added to the product in the criterion. Measured at four values of \(D\),
  the product then suffices from about \(9D\) on, in place of \(10D\).
- In two variables every root of \(P_m\) lies in the disc
  \(|c|\le2Dm+4\). The polynomial \(c\,P_m+K_m\) is a constant multiple of
  a Laguerre polynomial with a negative parameter, its zeros are the
  eigenvalues of a complex tridiagonal matrix, and they lie in the disc of
  radius \(Dm+2\). The lemma and its proof are due to the repository
  owner. With this disc and with the primes below the window, the product
  of the primes exceeds the bound of the criterion from \(6D\) on for
  every \(D\ge24\) and from \(4D\) on for \(D\ge100\), by an estimate that
  uses no computation. So the target holds there at every order at which
  \(b\) and \(\tilde\gamma\) are coprime. Measured for \(24\le D\le100\),
  the last order at which the product is below the bound lies between
  \(2.33\,D\) and \(2.65\,D\). For a fixed \(t>2\) the estimate works from
  \(tD\) on once \(D\) is large, and no criterion that bounds \(b\) on a
  disc works at \(tD\) for a fixed \(t<2\) and large \(D\).
- For a real \(D\ge24\) and an order \(m\ge4\) the polynomial
  \(c\,P_m+K_m\) is \((mD)^{m+1}\det(z-A_m)\) with \(z=1+c/(mD)\) and a
  tridiagonal matrix \(A_m\) of norm about \(2/\sqrt D\). At a root of
  \(P_m\) the logarithm of \(|z|\) is the real part of
  \(L_m(1)-L_m(1/z)\), where \((m+1)L_m(s)\) is the logarithm of
  \(\det(1-sA_m)\). The coefficients of \(L_m\) are traces of powers of
  \(A_m\). Those of \(L_{m+1}-L_m\) are of the order \(1/m\) at every
  order, by a bound for traces with the trace norm of \(A_{m+1}-A_m\). So
  the radial errors of the circles of two consecutive orders nearly cancel,
  and \(P_m\) and \(P_{m+1}\) have no common root for every real
  \(D\ge105\) at the orders \(m\ge4\), for every real \(D\ge65\) at the
  orders \(m\ge30\) and for every real \(D\ge63\) at the orders
  \(m\ge200\). The comparison of the two radial errors, the trace
  norm and a first set of constants, for \(D\ge10000\), are due to the
  repository owner. The proof uses no primes; its last step is the exact
  evaluation of an upper bound below 1 for an explicit number \(X\). With
  the orders up to 200 this gives the target in two variables at every
  order for every integer \(D\ge63\).
- The trace of the \(k\)-th power of the matrix \(mD\,A_m\) is \(m+1\)
  times a polynomial in \(m\) of degree at most \(k\). So the coefficients
  of \(L_m\) are polynomials in \(1/m\). For the integers \(24\le D\le99\)
  and \(k\le16\) these polynomials were computed, and for \(m\ge200\) the
  coefficients and their changes from one order to the next are bounded by
  the absolute values of the coefficients of the polynomials. For
  \(k\ge17\) the bounds of the section on the circles are used. With these
  bounds the roots lie in an annulus, by the theorem of Rouché, and the logarithm of \(|\det(\zeta-A_{m+1})/\det(1-A_{m+1})|\)
  grows along the chord from \(z'\) to \(z\) by more than its value at
  \(z\) allows when both orders have the root. So \(P_m\) and \(P_{m+1}\)
  have no common root for \(m\ge200\). The argument and its numbers were
  proposed by another agent and passed on by the repository owner; the
  numbers were computed again here. With the other parts this gives the
  target in two variables for every integer \(D\ge2\) at every order.
- Open: more than two variables for \(D\ge4\), and thirteen or more
  variables for \(D=2,3\); other perturbation terms; a proof in two
  variables for all \(D\) at once, without the separate ranges and their
  finite computations; real \(D\) that are not integers, for \(D<63\) at
  the orders above 30 and for \(63<D<65\) at the orders \(30<m<200\). Nothing here was reviewed
  outside this project, the computations were not replayed independently,
  and no novelty is claimed.

## Notation and what is used from the earlier note

Write \((q)_k=q(q+1)\cdots(q+k-1)\). For an order \(m\ge1\) put
\[
 M=m+n-1,\qquad q_m=(D-1)m+n,\qquad
 P_m(c)=\sum_{k=0}^m\binom Mk\,(q_m)_k\,c^{m-k}.
\]
So \(P_m\) is monic of degree \(m\) with positive integer coefficients, and
for \(m+1\) the pair \((M,q_m)\) becomes \((M+1,q_m+D-1)\). Three statements
of the earlier note are used.

- Its lemma on the moment polynomials: \(\Lambda_n(f^m)\) is a positive
  rational number times \(P_m(c)\). So \(\Lambda_n(f^m)\) and
  \(\Lambda_n(f^{m+1})\) have a common zero in some \(K\) if and only if
  \(\gcd(P_m,P_{m+1})\ne1\) in \(\mathbb Q[c]\).
- Its lemma on positivity: a common divisor of \(P_m\) and \(P_{m+1}\) in
  \(\mathbb Q[c]\) has even degree.
- Its lemma on root valuations at a prime above the order: let
  \(p>m+\max(n,D-1)\) be a prime, \(j\ge0\) least with \(p\mid q_m+j\), and
  \(e\) the exponent of \(p\) in \(q_m+j\). If \(D-1\le j\le m\), then \(P_m\)
  has \(j\) roots that are \(p\)-adic units, and its other \(m-j\) roots, if
  any, have valuation \(e/(m-j)\). And \(P_{m+1}\) has \(j-D+1\) unit roots
  and \(m+D-j\) roots of valuation \(e/(m+D-j)\).

A *window prime* of \((n,D,m)\) is a prime \(p>m+\max(n,D-1)\) for which the
least \(j\ge0\) with \(p\mid q_m+j\) satisfies \(D-1\le j\le m\). The number
\(j\) is its *index*. Every prime in the interval \([q_m+D-1,\;q_m+m]\) is a
window prime, because \(q_m+D-1>m+\max(n,D-1)\) and \(m<p\). In two variables
this interval is \([(D-1)m+D+1,\;Dm+2]\).

For an integer \(N\ge0\) put
\[
 G(N,y)(c)=\sum_{k=0}^N\binom Nk\,(y)_k\,c^{N-k}\in\mathbb Z[y][c].
\]
It is monic of degree \(N\) in \(c\). By the explicit formula for the
Laguerre polynomials, \(G(N,y)=(-1)^NN!\,L_N^{(-N-y)}\). A prime denotes
\(d/dc\).

## Contiguous relations

**Lemma (Contiguous relations for the polynomials G).**

For \(N\ge1\) and \(G=G(N,y)\):

1. \(G'=N\,G(N-1,y)\);
2. \(G(N,y)-G(N,y-1)=N\,G(N-1,y)\);
3. \(c\,G''-(c+y+N-1)\,G'+N\,G=0\).

*Proof.* Let \(g_k=\binom Nk(y)_k\) be the coefficient of \(c^{N-k}\). Then
1 is \((N-k)\binom Nk=N\binom{N-1}k\). For 2 use
\((y)_k-(y-1)_k=k\,(y)_{k-1}\) and \(k\binom Nk=N\binom{N-1}{k-1}\). For 3
the coefficient of \(c^{N}\) is \(-Ng_0+Ng_0=0\), and the coefficient of
\(c^{N-k-1}\) is
\[
 (N-k)(N-k-1)g_k-(y+N-1)(N-k)g_k-(N-k-1)g_{k+1}+Ng_{k+1}
 =-(N-k)(y+k)\,g_k+(k+1)\,g_{k+1},
\]
which is zero because \(g_{k+1}=g_k\,(N-k)(y+k)/(k+1)\). \(\square\)

Let \(N\) be an indeterminate and define \(A_k,B_k\in\mathbb Z[N,y][c]\) by
\[
 (A_1,B_1)=(0,1),\qquad(A_2,B_2)=(-N,\;c+y+N-1),
\]
\[
 (A_{k+2},B_{k+2})=(c+y+N-1-k)\,(A_{k+1},B_{k+1})-(N-k)\,c\,(A_k,B_k)
 \qquad(k\ge1),
\]
and for \(r\ge1\) put
\[
 \alpha_r=c\,A_r-A_{r+1},\qquad\beta_r=c\,B_r-B_{r+1}.
\]

**Lemma (The shift by r in the degree and by one in the parameter).**

Let \(r\ge1\). For every integer \(N\ge r\), with \(G=G(N,y)\),
\[
 c^{\,r}\,N(N-1)\cdots(N-r+1)\;G(N-r,\,y-1)=\alpha_r\,G+\beta_r\,G' .
\]
Moreover \(\beta_1=-(y+N-1)\). For \(r\ge2\) the polynomial \(\beta_r\) has
degree \(r-1\) in \(c\) with leading coefficient \(1-y\). For all \(r\),
\(\beta_r(0)=-\prod_{i=1}^r(y+N-i)\).

*Proof.* Differentiating relation 3 \(k\) times gives
\(c\,G^{(k+2)}=(c+y+N-1-k)\,G^{(k+1)}-(N-k)\,G^{(k)}\). By induction on \(k\)
this yields \(c^{\,k-1}G^{(k)}=A_kG+B_kG'\) for \(k\ge1\): the cases \(k=1,2\)
are trivial and relation 3, and the step is the recursion defining \(A_k\)
and \(B_k\). By relations 2 and 1, \(G(N,y-1)=G-G'\), and by relation 1
applied \(r\) times
\(N(N-1)\cdots(N-r+1)\,G(N-r,y-1)=G^{(r)}-G^{(r+1)}\). Multiply by \(c^r\).

By induction \(B_k\) is monic of degree \(k-1\) in \(c\). For \(r\ge2\) the
recursion gives \(\beta_r=-(y+N-r)B_r+(N-r+1)\,c\,B_{r-1}\), whose
coefficient of \(c^{r-1}\) is \(-(y+N-r)+(N-r+1)=1-y\). Also
\(B_{k+2}(0)=(y+N-1-k)B_{k+1}(0)\), so \(B_{r+1}(0)=\prod_{i=1}^r(y+N-i)\)
and \(\beta_r(0)=-B_{r+1}(0)\). \(\square\)

**Lemma (Simple roots modulo a prime).**

Let \(p\) be a prime, \(y\) an integer and \(0\le N<p\). Then the reduction
of \(G(N,y)\) modulo \(p\) has no repeated root other than possibly zero.

*Proof.* Let \(\theta\ne0\) in an algebraic closure of \(\mathbb F_p\) be a
root of \(G\) and of \(G'\). The differentiated relation above, read modulo
\(p\), gives \(G^{(k)}(\theta)=0\) for all \(k\) by induction. But
\(G^{(N)}=N!\) is not zero modulo \(p\). \(\square\)

## The common factor at a window prime

For given \(n\), \(D\), \(m\) let
\[
 b(c)=\beta_{D-1}\big|_{N=-q_m,\;y=-M}\in\mathbb Z[c].
\]
By the lemma on the shift: for \(D=2\), \(b=M+q_m+1=2(m+n)\). For
\(D\ge3\), \(b\) has degree \(D-2\) and leading coefficient \(M+1=m+n\). In
two variables
\[
 D=3:\quad b=(m+2)\,c-(3m+4)(3m+5),
\]
\[
 D=4:\quad b=(m+2)\,c^2-2(m+2)(4m+5)\,c+(4m+4)(4m+5)(4m+6).
\]

**Theorem (Degree of a common factor at a window prime).**

Let \(n\ge2\), \(D\ge2\), \(m\ge1\), and let \(p\) be a window prime of
\((n,D,m)\) with index \(j\). Let \(g\in\mathbb Z[c]\) be a monic common
divisor of \(P_m\) and \(P_{m+1}\).

1. Modulo \(p\),
   \(P_m\equiv c^{\,m-j}\,G(j,-M)\) and
   \(P_{m+1}\equiv c^{\,m+D-j}\,G(j-D+1,-M-1)\). Both polynomials \(G\) have
   a constant term prime to \(p\) and no repeated root modulo \(p\).
2. All roots of \(g\) are \(p\)-adic units. The reduction of \(g\) modulo
   \(p\) has no repeated root and divides the reduction of \(b\).
3. If \(D=2\), then \(g=1\). If \(D\ge3\), then \(\deg g\le D-2\).

*Proof.* 1. Let \(k\le m\). Then \(k<p\), and
\(\binom Mk=(-1)^k(-M)_k/k!\). Modulo \(p\) one has \(q_m\equiv-j\), so
\((q_m)_k\equiv(-j)_k\), which is \((-1)^kj!/(j-k)!\) for \(k\le j\) and
\(0\) for \(k>j\). Hence \(\binom Mk(q_m)_k\equiv\binom jk(-M)_k\) for
\(k\le j\), and \(\equiv0\) for \(j<k\le m\). This is the first congruence.
For \(m+1\) replace \(M\) by \(M+1\), \(q_m\) by \(q_m+D-1\equiv-(j-D+1)\)
and \(m\) by \(m+1<p\). The constant terms are \((-M)_j\) and
\((-M-1)_{j-D+1}\). Up to sign they are products of integers between \(1\)
and \(M+1=m+n<p\), because \(j\le m\). The roots are simple by the lemma,
since \(j<p\).

2. A root of \(g\) is a root of \(P_m\) and of \(P_{m+1}\). If it were not a
unit, its valuation would be \(e/(m-j)\) and also \(e/(m+D-j)\), by the lemma
on root valuations. So all roots of \(g\) are units, and \(g(0)\) is a unit.
Write \(\bar g\) for the reduction. Then \(\bar g\) divides
\(c^{\,m-j}\,\overline{G(j,-M)}\) and is prime to \(c\), so it divides
\(\overline{G(j,-M)}\), and likewise \(\overline{G(j-D+1,-M-1)}\). In
particular \(\bar g\) has no repeated root. Apply the lemma on the shift
with \(r=D-1\), \(N=j\ge r\) and \(y=-M\). It is an identity in
\(\mathbb Z[c]\). At a root \(\theta\) of \(\bar g\) the left side and
\(G(j,-M)\) vanish, so \(\beta_r(\theta)\,G(j,-M)'(\theta)=0\), and the
second factor is not zero because \(\theta\) is a simple root. Here
\(\beta_r\) is taken at \(N=j\), \(y=-M\). It is a polynomial in \(N\) with
integer coefficients and \(j\equiv-q_m\) modulo \(p\), so its reduction is
that of \(b\). Hence every root of \(\bar g\) is a root of \(\bar b\).

3. For \(D=2\), \(b=2(m+n)\) is prime to \(p\), because \(p>m+n\) and \(p\)
is odd. So \(\bar g\) has no root, and \(\deg g=\deg\bar g=0\). For
\(D\ge3\) the leading coefficient \(m+n\) of \(b\) is prime to \(p\), so
\(\bar b\) has degree \(D-2\), and \(\bar g\) divides it because \(\bar g\)
has no repeated root. \(\square\)

The two reductions do share roots at some primes. In the range of part B1
of the computation below, the part of their gcd prime to \(c\) has degree 1
at 225 of 22685 window primes, and degree 0 at the others. Outside that
range the degree 2 occurs, for example at \(n=8\), \(D=5\), \(m=17\),
\(p=29\). So for \(D=3\) the bound is attained modulo single primes, and the
common root is then the residue of \((3m+4)(3m+5)/(m+2)\) when \(n=2\). A
common factor over \(\mathbb Q\)
would have to reduce into the zeros of \(b\) at every window prime at once.
This is what the criterion below exploits.

**Lemma (Primes in the windows).**

1. For \(2\le n\le12\) and \(m\ge281\) there is a prime in
   \((m+n,\;2m+n]\).
2. For \(2\le n\le12\) and \(m\ge187\) there is a prime in
   \([2m+n+2,\;3m+n]\).
3. For \(4\le D\le10\) and \(m\ge25000\) there are at least 270 primes in
   \([(D-1)m+D+1,\;Dm+2]\).

*Proof.* Let \(\vartheta(x)\) be the sum of \(\ln p\) over the primes
\(p\le x\). By Theorem 4 of Rosser and Schoenfeld,
\(\vartheta(x)>x\,(1-1/(2\ln x))\) for \(x\ge563\) and
\(\vartheta(x)<x\,(1+1/(2\ln x))\) for \(x>1\)
([doi:10.1215/ijm/1255631807](https://doi.org/10.1215/ijm/1255631807),
formulas (3.14) and (3.15)).

1. Here \(2m+n\ge564\) and \(\ln(m+n)\ge\ln283>5.6\). So
\(\vartheta(2m+n)-\vartheta(m+n)>m-\dfrac{3m+2n}{2\ln(m+n)}
>m-\dfrac{3m+24}{11.2}>0\).

2. Here \(3m+n\ge563\) and \(\ln(2m+n+1)\ge\ln377>5.9\). So
\(\vartheta(3m+n)-\vartheta(2m+n+1)>(m-1)-\dfrac{5m+2n+1}{2\ln(2m+n+1)}
>(m-1)-\dfrac{5m+25}{11.8}>0\).

3. Put \(U=Dm+2\) and \(V=(D-1)m+D\). Then \(V\ge3m\ge75000>e^{11}\), so
both logarithms exceed 11 and
\[
 \vartheta(U)-\vartheta(V)>(U-V)-\frac{U+V}{22}
 =(m-D+2)-\frac{(2D-1)m+D+2}{22}\ge\frac{3m-188}{22}.
\]
Each prime in \((V,U]\) contributes at most \(\ln(10m+2)\). So their number
is at least \((3m-188)/(22\ln(10m+2))\). This function increases for
\(m\ge25000\), and at \(m=25000\) it exceeds 273. \(\square\)

**Corollary (Top degree two).**

Let \(D=2\), so \(f=S^2+c\,x_1\). If there is a prime \(p\) with
\(m+n<p\le2m+n\), then \(\Lambda_n(f^m)\) and \(\Lambda_n(f^{m+1})\) have no
common zero in \(K\). For \(2\le n\le12\) this holds at every order
\(m\ge1\).

*Proof.* Here \(q_m=m+n\), and \(p\) lies in \([q_m+1,q_m+m]\), so it is a
window prime, and the theorem gives \(\gcd(P_m,P_{m+1})=1\). For \(n\le12\)
and \(m\ge281\) such a prime exists by the lemma. For \(m\le280\) part B2 of
the computation finds one, except at the listed pairs \((n,m)\) with
\(m\le3\). At those it finds a prime \(\ell\) modulo which \(P_m\) and
\(P_{m+1}\) are coprime. Monic integer polynomials that are coprime modulo
\(\ell\) are coprime over \(\mathbb Q\), because a monic common divisor has
integer coefficients and keeps its degree modulo \(\ell\). \(\square\)

This proves again the theorem of the
[note on a squared sum plus one linear term](SQUARED_SUM_ONE_LINEAR_TERM_BESSEL_WINDOWS.md)
for two and three variables, now without the theorem of Filaseta and
Trifonov on Bessel polynomials, and it extends it to \(4\le n\le12\).

**Corollary (Top degree three).**

Let \(D=3\), so \(f=S^3+c\,x_1S\). If \((n,3,m)\) has a window prime, in
particular if there is a prime in \([2m+n+2,\;3m+n]\), then
\(\Lambda_n(f^m)\) and \(\Lambda_n(f^{m+1})\) have no common zero in \(K\).
For \(2\le n\le12\) this holds at every order \(m\ge1\).

*Proof.* By the theorem a common divisor has degree at most one, and by the
lemma on positivity its degree is even. For \(n\le12\) and \(m\ge187\) the
lemma gives a prime in the interval. For \(m\le186\) part B2 of the
computation finds one, or a prime \(\ell\) modulo which the two polynomials
are coprime. \(\square\)

In two variables this is the statement that for every \(c\in K\) the
polynomial \((x+y)^3+c\,x(x+y)\) has no two consecutive vanishing positive
factorial moments.

## An exact identity in two variables

From here on \(n=2\). Put \(r=D-1\), \(M=m+1\), \(q=q_m=(D-1)m+2\),
\(\sigma=q+M=Dm+3\) and \(K_m=(q)_{m+1}\). Let \(a(c)\) and \(b(c)\) be
\(\alpha_r\) and \(\beta_r\) at \(N=-q\), \(y=-M\), and
\[
 \gamma(c)=(-1)^r(\sigma)_{r+1}-c\,a(c)+\sigma\,b(c).
\]

**Theorem (An exact contiguity identity for the moment polynomials).**

Let \(n=2\), \(D\ge2\) and \(m\ge1\). Then \(\gamma(0)=0\), and with
\(\tilde\gamma=\gamma/c\in\mathbb Z[c]\),
\[
 (-1)^r(q)_r\,P_{m+1}=\bigl(c\,a+(1-\sigma)\,b\bigr)P_m+c\,b\,P_m'-K_m\,\tilde\gamma .
\]
In particular \(\theta\,b(\theta)\,P_m'(\theta)=K_m\,\tilde\gamma(\theta)\)
at every common zero \(\theta\) of \(P_m\) and \(P_{m+1}\).

*Proof.* Let \(\Phi(u,y;X)=\sum_{k\ge0}(u)_k(y)_kX^k/k!\), a power series in
\(X\) whose coefficients are polynomials in \(u\) and \(y\). It is symmetric
in \(u\) and \(y\), and \(G(N,y)(c)=c^N\Phi(-N,y;X)\) with \(X=-1/c\), for
every integer \(N\ge0\). Since \(dX/dc=X^2\),
\(G(N,y)'=c^N\bigl(Nc^{-1}\Phi+X^2\Phi_X\bigr)\), where \(\Phi_X\) is the
derivative in \(X\). Divide the identity of the lemma on the shift by
\(c^N\):
\[
 N(N-1)\cdots(N-r+1)\,\Phi(-N+r,y-1;X)
 =\alpha_r\,\Phi(-N,y;X)+\beta_r\bigl(Nc^{-1}\Phi(-N,y;X)+X^2\Phi_X(-N,y;X)\bigr).
\]
Here \(y\) is an indeterminate, and \(\alpha_r\), \(\beta_r\) are
polynomials in \(c=-1/X\) of degree less than \(r\) with coefficients in
\(\mathbb Z[N,y]\). So both sides are Laurent series in \(X\) with finitely
many negative powers, and each coefficient is a polynomial in \(N\) and
\(y\). The two sides agree for all integers \(N\ge r\). A polynomial in
\(N\) that vanishes at infinitely many integers is zero, so they agree
identically in \(N\). Put \(N=-q\) and \(y=-M\). The left factor becomes
\((-1)^r(q)_r\). By symmetry \(\Phi(q,-M;X)=c^{-M}H\) with \(H=G(M,q)\),
and \(\Phi(q+r,-M-1;X)=c^{-M-1}G(M+1,q+r)\). Also
\(X^2\Phi_X(q,-M;X)=(c^{-M}H)'=c^{-M}H'-Mc^{-M-1}H\). Multiplying by
\(c^{M+1}\) gives
\[
 (-1)^r(q)_r\,G(M+1,q+r)=(c\,a-\sigma\,b)\,H+c\,b\,H'.
\]
This holds for all integers \(M\ge0\) and \(q\ge1\). In two variables
\(H=c\,P_m+K_m\), because the term \(k=M\) of \(H\) is \((q)_{m+1}\), and
\(G(M+1,q+r)=c\,P_{m+1}+K_{m+1}\) with \(K_{m+1}=(q+r)_{m+2}\). Since
\((q)_rK_{m+1}=(q)_{m+r+2}=K_m\,(\sigma)_{r+1}\), substitution gives
\[
 (-1)^r(q)_r\,c\,P_{m+1}=c\bigl(c\,a+(1-\sigma)b\bigr)P_m+c^2\,b\,P_m'-K_m\,\gamma .
\]
At \(c=0\) this shows \(\gamma(0)=0\). Divide by \(c\). \(\square\)

For \(D=3\), \(\tilde\gamma=-(m+1)(3m+4)\). For \(D=4\),
\(\tilde\gamma=(m+1)\bigl((m+2)\,c+4m(4m+5)\bigr)\).

**Lemma (A bound for the roots).**

Every complex root \(\theta\) of \(P_m\) satisfies \(|\theta|\le M\,q_m\).

*Proof.* Let \(u_k=\binom Mk(q_m)_k\) for \(0\le k\le m\) be the
coefficients of \(P_m\), and \(\rho=u_1=Mq_m\). The ratio
\(u_{k+1}/u_k=(M-k)(q_m+k)/(k+1)\) decreases with \(k\): the numerator
changes by \(M-q_m-2k-1<0\), since \(q_m>M\). So
\(s_k=\rho u_k-u_{k+1}\ge0\) for \(0\le k\le m-1\). Put \(s_m=\rho u_m>0\).
Then \((c-\rho)P_m=c^{m+1}-\sum_{k=0}^ms_kc^{m-k}\). For \(|c|=R>\rho\) the
sum has absolute value at most
\(\sum_ks_kR^{m-k}=R^{m+1}-(R-\rho)P_m(R)<R^{m+1}\). So \(P_m(c)\ne0\).
\(\square\)

**Theorem (A criterion in two variables).**

Let \(n=2\), \(D\ge3\), \(m\ge1\). Let \(W\) be the product of the window
primes of \((2,D,m)\), let \(\|b\|_1\) be the sum of the absolute values of
the coefficients of \(b\), and \(\rho=(m+1)q_m\). If \(b\) and
\(\tilde\gamma\) are coprime in \(\mathbb Q[c]\) and
\[
 W>\|b\|_1\,\rho^{\,D-2},
\]
then \(\gcd(P_m,P_{m+1})=1\).

*Proof.* Suppose not. Let \(g\in\mathbb Z[c]\) be a monic irreducible
common divisor, of degree \(d\ge1\), with roots
\(\theta_1,\dots,\theta_d\).

If \(b(\theta_1)=0\), then \(g\) divides \(b\), so \(b(\theta_i)=0\) for all
\(i\). By the identity \(K_m\tilde\gamma(\theta_i)=0\), so \(g\) divides
\(\tilde\gamma\) as well, against the hypothesis. Hence the integer
\(R=\prod_ib(\theta_i)\), the resultant of \(g\) and \(b\), is not zero.

Let \(p\) be a window prime. By the theorem on the degree of a common
factor, the reduction of \(g\) divides the reduction of \(b\). Divide \(b\)
by the monic polynomial \(g\) in \(\mathbb Z[c]\): \(b=g\,u+s\) with
\(\deg s<d\). Modulo \(p\) the remainder is zero, so \(s=p\,w\) with
\(w\in\mathbb Z[c]\). Then \(R=\prod_is(\theta_i)=p^d\prod_iw(\theta_i)\),
and the last product is the resultant of \(g\) and \(w\), an integer. So
\(p^d\) divides \(R\) for every window prime, and \(W^d\le|R|\).

By the lemma on the roots, \(|b(\theta_i)|\le\|b\|_1\rho^{D-2}\), since
\(b\) has degree \(D-2\) and \(\rho\ge1\). So
\(W^d\le(\|b\|_1\rho^{D-2})^d\), against the hypothesis. \(\square\)

**Corollary (Every order for top degree at most ten in two variables).**

Let \(2\le D\le10\) and \(f=(x+y)^D+c\,x(x+y)^{D-2}\). For every \(m\ge1\)
the moments \(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) have no common zero
\(c\in K\). So for every \(c\in K\) no two consecutive positive factorial
moments of \(f\) vanish.

*Proof.* For \(D=2,3\) this is contained in the two corollaries above. Let
\(4\le D\le10\).

- By part D1 of the computation, \(b\) has degree \(D-2\) in \(c\) with
  leading coefficient \(m+2\), and \(\tilde\gamma\) has degree \(D-3\) with
  leading coefficient \((m+1)(m+2)\). Neither vanishes at an order
  \(m\ge1\), so the resultant in \(c\) of \(b\) and \(\tilde\gamma\), a
  polynomial in \(m\), specializes to the resultant of the specialized
  polynomials. By D1 it is not zero, and after the substitution \(m\to m+1\)
  all its coefficients have the same sign. So it has no real root
  \(m\ge1\), and \(b\) and \(\tilde\gamma\) are coprime at every order. For
  \(D=4\) this step is not needed: a common factor dividing the linear
  polynomial \(\tilde\gamma\) would have degree one, and common factors have
  even degree.
- Let \(\hat b(m)\) be the sum over the coefficients of \(b\), which are
  polynomials in \(m\), of the polynomials with the absolute values of their
  coefficients. Then \(\|b\|_1\le\hat b(m)\) for \(m\ge0\). By part E1,
  \(\bigl((D-1)m+D+1\bigr)^{3D-4}>\hat b(m)\,\rho^{D-2}\) for all \(m\ge1\).
  So the criterion applies at every order with at least \(3D-4\) primes in
  \([(D-1)m+D+1,\;Dm+2]\).
- For \(m\ge25000\) there are at least 270 such primes by the lemma, and
  \(3D-4\le26\). For \(250<m<25000\) there are at least \(3D-4\) by part F1.
- For \(m\le250\) part G1 exhibits a prime modulo which \(P_m\) and
  \(P_{m+1}\) are coprime. \(\square\)

**Corollary (A set of orders of density at least ln 2 for every top degree).**

For every \(D\ge3\), the set of orders \(m\) at which the moments of orders
\(m\) and \(m+1\) of \((x+y)^D+c\,x(x+y)^{D-2}\) have no common zero has
lower density at least \(\ln2>0.69\).

*Proof.* Let \(m+1=tp\) with a prime \(p\) admissible for \(m+1\) in the
sense of the earlier note, that is \(p\ge2D-3\) and \(Dt\le p-1\). By the
theorem of that note on the orders with no common zero, \(p\) divides the
degree \(d\) of \(\gcd(P_m,P_{m+1})\). If \(m\) also has a window prime, then
\(d\le D-2<p\), so \(d=0\). The same holds for a prime admissible for
\(m+2\). The orders \(m\) for which \(m+1\) has an
admissible prime have density \(\ln2\), by the proof of the corollary on
density in that note. All large \(m\) have a window prime: by the bounds
quoted in the lemma on primes, \(\vartheta(Dm+2)-\vartheta((D-1)m+D)\) is at
least \((m-D+2)-\dfrac{(2D-1)m+D+2}{2\ln((D-1)m)}\), which is positive for
large \(m\). \(\square\)

## The coprimality of b and its companion: a recurrence in the top degree

In this section \(q\ge1\), \(M\ge0\) and \(r\ge1\) are arbitrary integers
and \(\sigma=q+M\). Let \(a_r\), \(b_r\in\mathbb Z[c]\) be \(\alpha_r\),
\(\beta_r\) at \(N=-q\), \(y=-M\), and put \(a_0=1\), \(b_0=-1\),
\[
 \kappa_r=(-1)^r(\sigma)_{r+1},\qquad
 \tilde\gamma_r=\bigl(\kappa_r-c\,a_r+\sigma\,b_r\bigr)/c .
\]
The polynomials \(b\) and \(\tilde\gamma\) of the last section are \(b_r\)
and \(\tilde\gamma_r\) at \(r=D-1\), \(M=m+1\), \(q=(D-1)m+2\). The proof of
the exact identity shows \(\tilde\gamma_r\in\mathbb Z[c]\) for all
\(q\ge1\), \(M\ge0\); it also follows from the constant terms below.

**Lemma (A recurrence in the shift and its Casoratian).**

1. For \(r\ge1\), with \(N\) and \(y\) indeterminates and
   \((\alpha_0,\beta_0)=(1,-1)\),
   \[
    (\alpha_{r+1},\beta_{r+1})=(c+y+N-r-1)\,(\alpha_r,\beta_r)-c\,(N-r+1)\,(\alpha_{r-1},\beta_{r-1}).
   \]
   So \(x_{r+1}=(c-\sigma-r-1)\,x_r+c\,(q+r-1)\,x_{r-1}\) for \(x=a\) and for
   \(x=b\), with \(a_1=-q\) and \(b_1=\sigma+1\).
2. \(a_r\,b_{r-1}-a_{r-1}\,b_r=(-1)^r(M+1)\,(q)_{r-1}\,c^{\,r-1}\).
3. \(a_r(0)=(-1)^r q\,(\sigma+2)(\sigma+3)\cdots(\sigma+r)\) and
   \(b_r(0)=(-1)^{r+1}(\sigma+1)_r\). For \(r\ge2\) the polynomial \(b_r\)
   has degree \(r-1\) and leading coefficient \(M+1\).
4. \(\|b_r\|_1\le\bigl(2(\sigma+r)\bigr)^r\).
5. If \(\theta\) is a common root of \(b_r\) and \(\tilde\gamma_r\), then
   \(\theta\ne0\), \(\theta\,a_r(\theta)=\kappa_r\) and
   \[
    \kappa_r\,b_{r-1}(\theta)=(-1)^r(M+1)\,(q)_{r-1}\,\theta^{\,r}.
   \]

*Proof.* (1) Put \(s=y+N\). For \(r\ge2\) use
\(\alpha_r=cA_r-A_{r+1}\) and the recurrence
\(A_{k+2}=(c+s-1-k)A_{k+1}-(N-k)cA_k\) at \(k=r\) and at \(k=r-1\). The
second gives \(c^2(N-r+1)A_{r-1}=c(c+s-r)A_r-cA_{r+1}\). So the right side
of the claim is
\[
 (c+s-r-1)(cA_r-A_{r+1})-c(c+s-r)A_r+cA_{r+1}+c(N-r+1)A_r
 =c(N-r)A_r+cA_{r+1}-(c+s-r-1)A_{r+1},
\]
which is \(cA_{r+1}-A_{r+2}\) by the recurrence at \(k=r\). The same
computation holds for \(B\). For \(r=1\): \(\alpha_1=N\), \(\beta_1=1-s\),
\(A_3=-N(c+s-2)\), \(B_3=(c+s-2)(c+s-1)-(N-1)c\), so
\(\alpha_2=N(s-2)=(c+s-2)N-cN\) and
\(\beta_2=(c+s-1)(2-s)+(N-1)c=(c+s-2)(1-s)+cN\). At \(N=-q\), \(y=-M\) one
has \(s=-\sigma\).

(2) Let \(w_r\) be the left side. By (1),
\(w_{r+1}=c(q+r-1)(a_{r-1}b_r-a_rb_{r-1})=-c\,(q+r-1)\,w_r\), and
\(w_1=a_1b_0-a_0b_1=q-\sigma-1=-(M+1)\).

(3) At \(c=0\) the recurrence is \(x_{r+1}(0)=-(\sigma+r+1)x_r(0)\). The
polynomial \(b_2=(M+1)c-(\sigma+1)(\sigma+2)\) has degree 1. If \(b_r\) has
degree \(r-1\) and leading coefficient \(M+1\) and \(b_{r-1}\) has degree at
most \(r-2\), the recurrence gives the same for \(b_{r+1}\).

(4) \(\|b_0\|_1=1\) and \(\|b_1\|_1=\sigma+1\). By (1),
\(\|b_{r+1}\|_1\le(\sigma+r+2)\|b_r\|_1+(q+r-1)\|b_{r-1}\|_1\). With the
bound for \(r\) and \(r-1\), and \(\sigma+r+2\le\tfrac32(\sigma+r+1)\),
\(q+r-1\le\sigma+r\), this is at most
\(\bigl(\tfrac32+\tfrac12\bigr)(\sigma+r+1)\bigl(2(\sigma+r+1)\bigr)^r\).

(5) \(b_r(0)\ne0\) by (3), so \(\theta\ne0\). Then
\(\theta\tilde\gamma_r(\theta)=\kappa_r-\theta a_r(\theta)=0\). By (2) at
\(\theta\), \(a_r(\theta)b_{r-1}(\theta)=(-1)^r(M+1)(q)_{r-1}\theta^{r-1}\).
Multiply by \(\theta\). \(\square\)

So there is a recurrence in the top degree, but a common root does not
propagate along it: by (2) two consecutive \(b_r\) have no common root. What
descends to the constant case \(D=2\) is the Casoratian, whose value there
is \(-(M+1)\). Part (5) is the form in which it is used.

**Theorem (A prime-power criterion for the coprimality of b and its companion).**

Let \(q\ge1\), \(M\ge0\), \(r\ge2\) be integers and \(p\) a prime. If
\[
 v_p(\sigma)>(r-1)\,v_p\bigl((\sigma+1)_r\bigr)+(r-1)\,v_p(M+1)+v_p\bigl((q)_{r-1}\bigr),\tag{$*$}
\]
then \(b_r\) and \(\tilde\gamma_r\) have no common root. In particular this
holds if \(p>r\) divides \(\sigma\) and does not divide \((M+1)(q)_{r-1}\).

*Proof.* Write \(e\), \(s\), \(w\), \(u\) for the four valuations in
\((*)\), in this order. Let \(\theta\) be a common root and \(v\) an
extension of \(v_p\) to \(\mathbb Q(\theta)\). Since \(b_r\) has integer
coefficients and leading coefficient \(M+1\), the number \((M+1)\theta\) is
an algebraic integer, so \(v(\theta)\ge-w\). As \(b_{r-1}\) has degree at
most \(r-2\), \(v(b_{r-1}(\theta))\ge-(r-2)w\). Also
\(v(\kappa_r)=e+s\). By part (5) of the lemma,
\[
 r\,v(\theta)=v(\kappa_r)+v(b_{r-1}(\theta))-w-u\ \ge\ e+s-(r-1)w-u\ >\ r\,s .
\]
So \(v(\theta)>s\ge0\). Now \(b_r(0)=-\theta\,h(\theta)\) with
\(h=(b_r-b_r(0))/c\in\mathbb Z[c]\), and \(v(h(\theta))\ge0\). Hence
\(s=v(b_r(0))\ge v(\theta)>s\), a contradiction. If \(p>r\) divides
\(\sigma\), then \(\sigma+i\equiv i\) is prime to \(p\) for \(1\le i\le r\),
so \(s=0\). \(\square\)

The hypothesis is needed: \(\tilde\gamma_2=(M-q)(\sigma+1)\) vanishes at
\(q=M\).

For \(D\ge4\) put \(r=D-1\) and, for each prime \(p\),
\[
 E_p(D)=(r-1)\,v_p(r!)+(r-1)\,v_p(2D-3)+\sum_{i=0}^{D-3}v_p\bigl(D(i-1)+3\bigr),
 \qquad Q_D=\prod_pp^{E_p(D)} .
\]
The integers \(D(i-1)+3\) are not zero, since \(D\ge4\). The exponent
\(E_p(D)\) is zero for every prime \(p\ge D^2\), because
\(|D(i-1)+3|\le D^2-4D+3\).

**Corollary (The exceptional orders divide a fixed integer).**

Let \(n=2\), \(D\ge4\) and \(m\ge1\). If \(Dm+3\) does not divide \(Q_D\),
then \(b\) and \(\tilde\gamma\) are coprime. This holds for every
\(m\ge Q_D\), and whenever \(Dm+3\) has a prime factor \(p\ge D^2\).

*Proof.* Here \(\sigma=Dm+3\), \(M+1=m+2\) and \(q+i=(D-1)m+2+i\). There is
a prime \(p\) with \(e=v_p(\sigma)>E_p(D)\). Since
\(D(m+2)-\sigma=2D-3\) and \(e>v_p(2D-3)\), one has
\(v_p(m+2)\le v_p(2D-3)\). Since \(D(q+i)-(D-1)\sigma=D(i-1)+3\), in the
same way \(v_p(q+i)\le v_p(D(i-1)+3)\) for \(0\le i\le D-3\). For
\(1\le i\le r\), \(e>v_p(i)\): this is clear if \(p>r\), and otherwise
\(e>(r-1)v_p(r!)\ge v_p(i)\). So \(v_p(\sigma+i)=v_p(i)\) and
\(v_p((\sigma+1)_r)=v_p(r!)\). These three bounds give \((*)\).
\(\square\)

**Corollary (All large orders for every top degree).**

Let \(D\ge4\) and \(f=(x+y)^D+c\,x(x+y)^{D-2}\). Let \(m\ge1\) be an order
such that \(Dm+3\) does not divide \(Q_D\) and the interval
\([(D-1)m+D+1,\;Dm+2]\) contains at least \(4D-6\) primes. Then
\(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) have no common zero. For
\(D\ge11\) this holds for every \(m\ge Q_D\). So for every top degree the
two-moment window holds at all orders beyond an explicit bound.

*Proof.* By the last corollary \(b\) and \(\tilde\gamma\) are coprime. Every
prime of the interval is a window prime and is at least
\(p_0=(D-1)m+D+1\ge2D\ge8\). Now
\(\rho=(m+1)q_m<p_0^2\), and
\(2(\sigma+r)=2(Dm+D+2)\le8p_0\le p_0^2\). By part (4) of the lemma,
\(\|b\|_1\rho^{D-2}<p_0^{2(D-1)+2(D-2)}=p_0^{4D-6}\le W\). The criterion in
two variables applies.

Let \(D\ge11\) and \(m\ge Q_D\). Then \(Dm+3>Q_D\), and
\(\ln m\ge(D-2)\ln((D-1)!)\ge15(D-2)\ge2D\). Put \(x=Dm+2\) and
\(x'=(D-1)m+D\). By the bounds quoted in the lemma on primes,
\[
 \vartheta(x)-\vartheta(x')>(m-D+2)-\frac{x+x'}{2\ln x'}\ge m-D-\frac{2Dm}{4D}\ge\frac m3 ,
\]
because \(x+x'\le2Dm\) and \(m\ge6D\). So the interval contains more than
\(m/(3\ln(Dm+2))\ge m/(6\ln m)\) primes. Since \(m/\ln m\) increases and
\(m\ge e^{2D}\), this is at least \(e^{2D}/(12D)\ge4D\). \(\square\)

For each \(D\ge11\) this leaves a finite set of orders: the \(m\) with
\(Dm+3\) a divisor of \(Q_D\), and the \(m<Q_D\) with fewer than \(4D-6\)
primes in the interval. The section on exponent bounds below settles them
for \(D=11\) and \(D=12\), and the section on the product bound for
\(13\le D\le23\). The integer \(Q_{11}\) has 84 digits and 66675840 divisors.

## Large primes in the shifted factors

The integer \(\kappa_r=(-1)^r\sigma(\sigma+1)\cdots(\sigma+r)\) is a product
of \(r+1\) consecutive integers, and the criterion \((*)\) uses only the
primes dividing its first factor \(\sigma\). This section uses the primes
dividing \(\sigma+i\) for \((r+1)/2<i\le r\). A prime dividing \(\sigma+i\)
with \(i\ge1\) divides the constant term of \(b_r\), so \(b_r\) has roots of
positive valuation, and their valuation is read from the lower coefficients
of \(b_r\). The setting is that of the last section: integers \(q\ge1\),
\(M\ge0\), \(\sigma=q+M\), and \((x)_n=x(x+1)\cdots(x+n-1)\).

For integers \(r\ge1\) and \(k\ge1\) put
\[
 V_{r,k}=\sum_{j\ge0}(-1)^j\binom{k-1}{j}\binom{r-1-j}{k}\,(q)_j\,(\sigma+2+j)_{r-k-1-j}.
\]
The product of binomial coefficients is zero unless
\(0\le j\le\min(k-1,\,r-k-1)\), so the sum is finite, every factor
\((\sigma+2+j)_{r-k-1-j}\) in it has a length at least zero, and
\(V_{r,k}=0\) for \(k\ge r\).

**Lemma (The coefficients of b in closed form).**

For \(r\ge1\) and \(k\ge1\) the coefficient of \(c^k\) in \(b_r\) is
\((-1)^{r-k+1}(M+1)\,V_{r,k}\). In particular
\(b_r'(0)=(-1)^r(r-1)(M+1)(\sigma+2)(\sigma+3)\cdots(\sigma+r-1)\).

*Proof.* Let \(u_{r,k}\) be the coefficient of \(c^k\) in \(b_r\). The
recurrence of the lemma on the shift gives, for \(r\ge1\) and \(k\ge1\),
\[
 u_{r+1,k}=u_{r,k-1}-(\sigma+r+1)\,u_{r,k}+(q+r-1)\,u_{r-1,k-1}.
\]
The claim holds for \(r=1\) and \(r=2\), because \(b_1=\sigma+1\) and
\(b_2=(M+1)c-(\sigma+1)(\sigma+2)\), while \(V_{1,k}=0\), \(V_{2,1}=1\) and
\(V_{2,k}=0\) for \(k\ge2\). Let \(r\ge2\) and assume the claim for \(r\)
and \(r-1\).

For \(k=1\), \(V_{r,1}=(r-1)(\sigma+2)_{r-2}\) and
\(u_{r,0}=(-1)^{r+1}(\sigma+1)_r\). So
\(u_{r,0}+(q+r-1)u_{r-1,0}=(-1)^r(\sigma+1)_{r-1}\bigl(-(\sigma+r)+(q+r-1)\bigr)=(-1)^{r+1}(M+1)(\sigma+1)_{r-1}\),
and
\[
 u_{r+1,1}=(-1)^{r+1}(M+1)(\sigma+2)_{r-2}\bigl((\sigma+1)+(r-1)(\sigma+r+1)\bigr)
 =(-1)^{r+1}(M+1)\,r\,(\sigma+2)_{r-1},
\]
because \((\sigma+1)+(r-1)(\sigma+r+1)=r(\sigma+r)\).

For \(k\ge2\) the recurrence reads, after division by
\((-1)^{r-k}(M+1)\),
\[
 V_{r+1,k}=V_{r,k-1}+(\sigma+r+1)\,V_{r,k}-(q+r-1)\,V_{r-1,k-1}. \tag{**}
\]
Put \(N=r-k\) and \(E^n_j=(q)_j(\sigma+2+j)_{n-j}\). Then
\(V_{r+1,k}\) and \(V_{r,k-1}\) are combinations of the \(E^N_j\), and
\(V_{r,k}\) and \(V_{r-1,k-1}\) of the \(E^{N-1}_j\). Three elementary
identities bring the right side of \((**)\) to the same shape:
\[
 (\sigma+r+1)E^{N-1}_j=E^N_j+k\,E^{N-1}_j,\qquad
 (q+r-1)E^{N-1}_j=(r-1-j)E^{N-1}_j+(q)_{j+1}(\sigma+2+j)_{N-1-j},
\]
\[
 (q)_{j+1}(\sigma+2+j)_{N-1-j}=E^N_{j+1}-(N-1-j)\,E^{N-1}_{j+1}.
\]
The first holds because \(\sigma+r+1=(\sigma+N+1)+k\) and \(\sigma+N+1\) is
the next factor of \((\sigma+2+j)_{N-1-j}\); the second because
\(q+r-1=(q+j)+(r-1-j)\); the third because
\((x)_L=(x+1)_L-L\,(x+1)_{L-1}\). After these substitutions the coefficient
of \(E^N_j\) on the right of \((**)\) is \((-1)^j\) times
\[
 \Bigl(\tbinom{k-2}{j}+\tbinom{k-2}{j-1}\Bigr)\tbinom{r-1-j}{k-1}+\tbinom{k-1}{j}\tbinom{r-1-j}{k}
 =\tbinom{k-1}{j}\tbinom{r-j}{k},
\]
which is its coefficient in \(V_{r+1,k}\). The coefficient of
\(E^{N-1}_j\) on the right is \((-1)^j\) times
\[
 k\tbinom{k-1}{j}\tbinom{r-1-j}{k}-(r-1-j)\tbinom{k-2}{j}\tbinom{r-2-j}{k-1}-(N-j)\tbinom{k-2}{j-1}\tbinom{r-1-j}{k-1}.
\]
Since \((r-1-j)\binom{r-2-j}{k-1}=k\binom{r-1-j}{k}\) and
\((r-k-j)\binom{r-1-j}{k-1}=k\binom{r-1-j}{k}\), this is
\(k\binom{r-1-j}{k}\bigl(\binom{k-1}{j}-\binom{k-2}{j}-\binom{k-2}{j-1}\bigr)=0\).
This proves \((**)\). \(\square\)

So for \(1\le k\le r/2\) the coefficient of \(c^k\) in \(b_r\) is divisible
by \((M+1)(\sigma+k+1)(\sigma+k+2)\cdots(\sigma+r-k)\): every term of
\(V_{r,k}\) contains these factors.

**Theorem (Large primes in the upper shifted factors).**

Let \(r\ge2\) and let \(i\) be an integer with \((r+1)/2<i\le r\). Let
\(p>r\) be a prime that divides \(\sigma+i\) and does not divide
\((q)_r=q(q+1)\cdots(q+r-1)\). Then \(b_r\) and \(\tilde\gamma_r\) have no
common root.

*Proof.* Put \(e=v_p(\sigma+i)\ge1\) and \(\mu=r-i+1\), so that
\(1\le\mu\) and \(2\mu\le r\). Since \(p>r\), no \(\sigma+j\) with
\(0\le j\le r\), \(j\ne i\), is divisible by \(p\). So
\(v_p(\kappa_r)=e\). Also \(M+1=\sigma+1-q\equiv-(q+i-1)\) modulo \(p\), so
\(M+1\) is a unit at \(p\), and so is \((q)_{r-1}\).

*The coefficients of \(b_r\).* The constant term \((-1)^{r+1}(\sigma+1)_r\)
has valuation \(e\). For \(1\le k\le\mu-1\) every term of \(V_{r,k}\) has
the factor \((\sigma+2+j)_{r-k-1-j}\), which runs over \(\sigma+t\) for
\(2+j\le t\le r-k\). It contains \(\sigma+i\), because
\(2+j\le k+1\le\mu\le i\) and \(k\le\mu-1=r-i\). So these coefficients have
valuation at least \(e\). For \(k=\mu\) reduce modulo \(p\) by
\(\sigma\equiv-i\): the factor \((\sigma+2+j)_{i-2-j}\) becomes
\((-1)^{i-j}(i-2-j)!\), and
\(\binom{r-1-j}{\mu}(i-2-j)!=\frac{(i-1)!}{\mu!}(i)_{\mu-1-j}\) because
\(r-1-j=i+\mu-2-j\). So
\[
 V_{r,\mu}\equiv(-1)^i\frac{(i-1)!}{\mu!}\sum_{j=0}^{\mu-1}\binom{\mu-1}{j}(q)_j(i)_{\mu-1-j}
 =(-1)^i\frac{(i-1)!}{\mu!}\,(q+i)_{\mu-1}\pmod p
\]
by the binomial theorem for rising factorials. The integer
\((i-1)!/\mu!\) is prime to \(p\), and \((q+i)_{\mu-1}\) is the product of
\(q+t\) for \(i\le t\le r-1\), which is prime to \(p\) by hypothesis. So the
coefficient of \(c^\mu\) in \(b_r\) is a unit. The leading coefficient
\(M+1\) is a unit as well. So the Newton polygon of \(b_r\) at \(p\) has one
side of slope \(-e/\mu\) from \((0,e)\) to \((\mu,0)\) and is horizontal
after it: \(b_r\) has \(\mu\) roots of valuation \(e/\mu\), and its other
roots are units.

*The value of \(b_{r-1}\) at a root of positive valuation.* Let
\(b_r(\theta)=0\) with \(v_p(\theta)=e/\mu\). If \(\mu=1\) the constant
term \(\pm(\sigma+1)_{r-1}\) of \(b_{r-1}\) is a unit and
\(v_p(b_{r-1}(\theta))=0\). Let \(\mu\ge2\), so \(i\le r-1\). The same
computation with \(r-1\) and \(\mu-1\) in place of \(r\) and \(\mu\), and
the same \(i\), shows: the constant term of \(b_{r-1}\) has valuation
\(e\), its coefficients of \(c^k\) for \(1\le k\le\mu-2\) have valuation at
least \(e\), and its coefficient of \(c^{\mu-1}\) is a unit. In
\(b_{r-1}(\theta)\) the term of degree \(\mu-1\) has valuation
\((\mu-1)e/\mu<e\), and every other term has valuation at least \(e\). So in
both cases
\[
 v_p\bigl(b_{r-1}(\theta)\bigr)=\frac{(\mu-1)e}{\mu}.
\]

*Conclusion.* Let \(\theta\) be a common root of \(b_r\) and
\(\tilde\gamma_r\). It is integral at \(p\). By part (5) of the lemma on
the recurrence,
\(\kappa_r\,b_{r-1}(\theta)=(-1)^r(M+1)(q)_{r-1}\theta^r\). If \(\theta\)
were a unit, the right side would be a unit and the left side would have
valuation at least \(e\). So \(v_p(\theta)=e/\mu\), and the valuations of
the two sides are \(e+(\mu-1)e/\mu\) and \(re/\mu\). They are equal only if
\(2\mu-1=r\), which contradicts \(2\mu\le r\). \(\square\)

The argument stops at the middle shift: for \(i=(r+1)/2\) the two
valuations agree. For \(i\le r/2\) the terms of degree \(0\) and \(i\) of
\(b_{r-1}(\theta)\) have the same valuation and the first-order computation
decides nothing. A scratch computation for \(3\le r\le6\) restricted the
nonlinear factor of the resultant of \(b_r\) and \(\tilde\gamma_r\) to the
line \(\sigma=-i\). For \(i=0\), for \(i\ge r-2\) with \(r\ge4\), and for
\(r=3\), \(i\ge2\), it is a product of factors \(q+t\) with
\(0\le t\le r-1\), as the two theorems predict where they apply. For
\(1\le i\le r-3\), and for \(r=3\), \(i=1\), it has a further factor: at
\(i=1\) a linear factor proportional to \((r+1)q+r-1\); at \(i=2\) the squares of
\(2q+3\) for \(r=5\) and of \(7q+11\) for \(r=6\); at \(r=6\), \(i=3\) the
cubes of \(2q+5\) and of \(q^2+2q+3\). So the lower shifts carry genuine
further conditions, which were not derived.

**Corollary (Large primes in the upper shifted factors, in two variables).**

Let \(n=2\), \(D\ge4\) and \(m\ge1\), and let \(I_D\) be the set of integers
\(i\) with \(D/2<i\le D-1\) and \(i\ne D-3\). If for some \(i\in I_D\) the
integer \(Dm+3+i\) has a prime factor \(p\ge D^2\), then \(b\) and
\(\tilde\gamma\) are coprime. So at an order where \(b\) and
\(\tilde\gamma\) have a common root, \(Dm+3\) divides \(Q_D\), and each of
the integers \(Dm+3+i\) with \(i\in I_D\) has only prime factors below
\(D^2\). These include \(Dm+D+2\), and \(Dm+D+1\) for \(D\ge5\).

*Proof.* Here \(r=D-1\), \(\sigma=Dm+3\) and \(q+j=(D-1)m+2+j\). Suppose
\(p\) divides \(\sigma+i\) and \(q+j\) for some \(0\le j\le D-2\). Their
difference is \(m+1+i-j\), so \(m\equiv j-i-1\) and \(p\) divides
\(N=D(j-i-1)+i+3\). If \(N=0\) then \(D\) divides \(i+3\), and
\(D/2+3<i+3\le D+2<2D\) gives \(i=D-3\). So \(N\ne0\). If \(j\ge i+1\)
then \(0<N\le D(D-3-i)+i+3<D^2\). If \(j\le i\) then
\(-N=D(i+1-j)-i-3\le D(i+1)-i-3<D^2\). So \(p<D^2\). Hence a prime
\(p\ge D^2\) dividing \(\sigma+i\) does not divide \((q)_r\), and the
theorem applies. \(\square\)

For \(i=D-3\) the corollary has no analogue at the primes dividing \(m+1\):
\(\sigma+D-3=D(m+1)\) and \(q+D-3=(D-1)(m+1)\). The prime \(p=D\) is
different when \(D\ge7\) is prime. Then \(D-3\) is an upper shift, \(D\)
exceeds \(r\) and divides \(\sigma+D-3\), and \(q+j\equiv2-m+j\) modulo
\(D\), so \(D\) divides \((q)_r\) unless \(m\equiv1\) modulo \(D\). So for a
prime \(D\ge7\) the theorem gives the coprimality of \(b\) and
\(\tilde\gamma\) at every order \(m\equiv1\) modulo \(D\). In the corollary on all
large orders the hypothesis that \(Dm+3\) does not divide \(Q_D\) is used
only for the coprimality of \(b\) and \(\tilde\gamma\), so it may be
replaced by the hypothesis of the present corollary.

The corollary does not lower the bound \(Q_D\), and it does not by itself
make the set of exceptional orders finite, since it puts no bound on the
exponents of the small primes. In the range of part K4 of the computation
it leaves almost nothing: for \(4\le D\le12\), of the orders \(m\le200000\)
with \(Dm+3\) dividing \(Q_D\), the theorem excludes all but \(m=3,6\) for
\(D=4\) and \(m=1\) for \(D=10\) and \(D=12\). A heuristic count suggests
that runs of about \(D/2\) consecutive integers without a prime factor
above \(D^2\) stop soon after \(D^2\); nothing of this kind is proved here.

## Exponent bounds at the upper shifted factors

The last theorem excludes a prime \(p>r\) of \(\sigma+i\) that does not
divide \((q)_r\). The same Newton polygons, kept with all their valuations,
bound the exponent of every prime in \(\sigma+i\). The lemma on the
coefficients is used in this form: \(V_{r,k}\) is a polynomial in \(q\) and
\(\sigma\) with integer coefficients, so for integers \(q\), \(\sigma\),
\[
 V_{r,k}(q,\sigma)\equiv V_{r,k}(q,-i)\pmod{\sigma+i},
\]
and by the proof of the last theorem, for \((r+1)/2<i\le r\) and
\(\mu=r-i+1\),
\[
 V_{r,k}(q,-i)=0\ \ (1\le k<\mu),\qquad
 V_{r,\mu}(q,-i)=(-1)^i\frac{(i-1)!}{\mu!}(q+i)_{\mu-1},
\]
and for \(\mu\ge2\) the same with \(r-1\) and \(\mu-1\) in place of \(r\)
and \(\mu\).

Fix \(r\ge2\), an integer \(i\) with \((r+1)/2<i\le r\), \(\mu=r-i+1\), and
a prime \(p\). All valuations are at \(p\). Put
\[
 e=v(\sigma+i),\quad w=v(M+1),\quad H=v\bigl((q)_{r-1}\bigr),\quad
 L=\max_{1\le t\le i}v(t),
\]
\[
 g=v\Bigl(\tfrac{(i-1)!}{\mu!}(q+i)_{\mu-1}\Bigr),\qquad
 K_B=v\bigl((i-1)!\,(r-i)!\bigr),\qquad K_\kappa=v\bigl(i!\,(r-i)!\bigr),
\]
and \(x=w+g\). If \(\mu\ge2\) put
\(g'=v\bigl(\tfrac{(i-1)!}{(\mu-1)!}(q+i)_{\mu-2}\bigr)\),
\(K_B'=v((i-1)!\,(r-1-i)!)\) and \(x'=w+g'\). If \(\mu=1\) put \(g'=0\) and
\(x'=v((r-1)!)\). Let \(G=\max(g,g',K_B)\) and
\[
 R=i\,(x-K_B)+\mu\,(K_\kappa+x'-w-H).
\]

**Theorem (Exponent bounds at the upper shifted factors).**

Suppose that
\[
 e>\max\bigl(L,\ g,\ g',\ w,\ rG+w+H-K_\kappa\bigr),
\]
that \(e>\mu(x'-K_B')+(\mu-1)(K_B-x)\) if \(\mu\ge2\), and that
\((i-\mu)\,e\ne R\). Then \(b_r\) and \(\tilde\gamma_r\) have no common
root. Here \(i-\mu=2i-r-1\ge1\), so the conclusion holds for every
\(e\) above an explicit bound in \(L,w,H,g,g'\) and the factorials.

For \(p>r\) not dividing \((q)_r\) all these quantities are zero and the
statement is the last theorem.

*Proof.* Since \(e>L\), \(v(\sigma+j)=v(j-i)\) for \(0\le j\le r\),
\(j\ne i\). So the constant term of \(b_r\) has valuation \(e+K_B\), and
\(v(\kappa_r)=e+K_\kappa\). By the congruence above the coefficient of
\(c^k\) in \(b_r\) has valuation at least \(w+e\) for \(1\le k<\mu\),
valuation \(x=w+g\) for \(k=\mu\) because \(e>g\), and valuation at least
\(w\) for \(k>\mu\). The leading coefficient is \(M+1\), and
\(e+K_B\ge w\), so \(b_r/(M+1)\) is monic with coefficients integral at
\(p\). Let \(\theta\) be a common root of \(b_r\) and \(\tilde\gamma_r\).
It is integral, and so is \(b_{r-1}(\theta)\). Put \(\rho=v(\theta)\). By
part (5) of the lemma on the recurrence,
\[
 e+K_\kappa+v\bigl(b_{r-1}(\theta)\bigr)=w+H+r\rho, \tag{1}
\]
so \(r\rho\ge e+K_\kappa-w-H>rG\) and \(\rho>G\).

In \(b_r(\theta)=0\) the constant term has valuation \(e+K_B\); a term of
degree \(1\le k<\mu\) has valuation at least \(w+e+k\rho>e+K_B\), because
\(\rho>K_B\); the term of degree \(\mu\) has valuation \(x+\mu\rho\); a term
of degree \(k>\mu\) has valuation at least \(w+k\rho>x+\mu\rho\), because
\(\rho>g\). The least valuation is attained twice, so
\[
 e+K_B=x+\mu\rho. \tag{2}
\]

If \(\mu=1\), the constant term of \(b_{r-1}\) is \(\pm(\sigma+1)_{r-1}\),
of valuation \(x'=v((r-1)!)=K_B\), and every other term of
\(b_{r-1}(\theta)\) has valuation at least \(w+\rho>x'\). If \(\mu\ge2\),
then in \(b_{r-1}(\theta)\) the constant term has valuation \(e+K_B'\), a
term of degree \(1\le k\le\mu-2\) has valuation at least
\(w+e+k\rho>e+K_B'\), the term of degree \(\mu-1\) has valuation
\(x'+(\mu-1)\rho\) because \(e>g'\), and a term of degree \(k\ge\mu\) has
valuation at least \(w+k\rho>x'+(\mu-1)\rho\) because \(\rho>g'\). By (2)
the inequality \(x'+(\mu-1)\rho<e+K_B'\) is the second hypothesis on \(e\).
So in both cases
\[
 v\bigl(b_{r-1}(\theta)\bigr)=x'+(\mu-1)\rho .
\]
With (1) this gives \(i\rho=e+K_\kappa+x'-w-H\), and with (2), after
multiplication by \(\mu\), \((i-\mu)\,e=R\). \(\square\)

In two variables \(r=D-1\), \(\sigma=Dm+3\), \(M+1=m+2\) and
\(q+j=(D-1)m+2+j\), and
\[
 D(m+2)=(\sigma+i)+(2D-3-i),\qquad D(q+j)=(D-1)(\sigma+i)+N_{i,j},\quad
 N_{i,j}=D(j-i-1)+i+3 .
\]
For \(i\in I_D\) the integers \(2D-3-i\) and \(N_{i,j}\), \(0\le j\le D-2\),
are not zero. Let \(A\) be the largest of their valuations. If \(e>A\) then
\(w=v(2D-3-i)-v(D)\) and \(v(q+j)=v(N_{i,j})-v(D)\), so \(w\), \(H\),
\(g\), \(g'\) depend only on \(D\), \(i\) and \(p\). With these values let
\(T\) be the largest of the lower bounds for \(e\) in the theorem, and
define
\[
 T_p(D,i)=\max\bigl(A,\ T,\ \lfloor R/(i-\mu)\rfloor\bigr),\qquad
 Q_{D,i}=\prod_pp^{T_p(D,i)} .
\]
If one of the values \(v(2D-3-i)-v(D)\), \(v(N_{i,j})-v(D)\) is negative,
then \(e>A\) is impossible, and \(T_p(D,i)=A\). For \(p\ge D^2\) all the
quantities are zero, so \(T_p(D,i)=0\) and the product is finite.

**Corollary (The exceptional orders divide a fixed integer at each upper shift).**

Let \(n=2\), \(D\ge4\) and \(m\ge1\). If \(b\) and \(\tilde\gamma\) have a
common root, then \(Dm+3+i\) divides \(Q_{D,i}\) for every \(i\in I_D\), and
\(Dm+3\) divides \(Q_D\).

*Proof.* If \(Dm+3+i\) does not divide \(Q_{D,i}\), some prime has
\(e>T_p(D,i)\). Then \(e>A\), the quantities of the theorem have the values
used in the definition, \(e>T\), and \((i-\mu)e>R\). The theorem applies.
The last assertion is the corollary on the exceptional orders. \(\square\)

So the exceptional orders lie in an intersection of finite sets of
divisors of nearby integers, and for a given \(D\) they can be listed
without a resultant: list the divisors \(d\) of one \(Q_{D,i}\) with
\(d\equiv3+i\) modulo \(D\), keep the orders \(m=(d-3-i)/D\) that meet the
other conditions, and compute \(\gcd(b,\tilde\gamma)\) at these.

**Corollary (Coprimality of b and its companion at every order for top degree at most twelve and for fourteen).**

Let \(n=2\) and \(D\in\{4,5,\dots,12,14\}\). Then \(b\) and
\(\tilde\gamma\) are coprime at every order \(m\ge1\).

*Proof.* By part L3 of the computation. For each of these \(D\) it lists
every order \(m\ge1\) with \(Dm+3+i\) dividing \(Q_{D,i}\) for all
\(i\in I_D\). There are 2, 0, 1, 5, 5, 0, 1, 0, 1, 0 of them. Those with
\(Dm+3\) dividing \(Q_D\) are \(m=6\) for \(D=4\) and \(m=1\) for
\(D=7,10,12\), and at these four \(\gcd(b,\tilde\gamma)=1\). \(\square\)

For \(4\le D\le10\) this is a second proof of the step that the corollary
for \(D\le10\) takes from the resultant in part D1. The integers
\(Q_{D,i}\) grow quickly: the smallest one has 57 digits and 4461600
divisors for \(D=11\), and 76 digits and 9216000 divisors for \(D=14\). For
\(D=13\) the smallest has 93 digits and 69312000 divisors; for
\(D=15,16\) the least numbers of divisors are 74680320 and 532021248. These
three cases were not run in this way. The section on the product bound
finds the exceptional orders for them, and up to \(D=23\), from much
shorter lists.

**Corollary (Every order for top degrees eleven and twelve in two variables).**

Let \(D\in\{11,12\}\) and \(f=(x+y)^D+c\,x(x+y)^{D-2}\). For every
\(m\ge1\) the moments \(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) have no
common zero \(c\in K\).

*Proof.* By the last corollary \(b\) and \(\tilde\gamma\) are coprime at
every order. The first part of the proof of the corollary on all large
orders uses only this coprimality and the number of primes. So the moments
have no common zero at every order with at least \(4D-6\) primes in
\([(D-1)m+D+1,\;Dm+2]\); here \(4D-6\le42\).

Let \(m\ge25000\). Put \(U=Dm+2\) and \(V=(D-1)m+D\ge250011\), so
\(2\ln V>24.85\). By the bounds quoted in the lemma on primes,
\[
 \vartheta(U)-\vartheta(V)>(m-D+2)-\frac{(2D-1)m+D+2}{2\ln V}
 \ge m-10-\frac{23m+14}{24.85}\ge0.074\,m-11 .
\]
Each prime in \((V,U]\) contributes at most \(\ln(12m+2)\), so there are at
least \((0.074m-11)/\ln(12m+2)\) of them. This function increases for
\(m\ge25000\) and exceeds 145 at \(m=25000\). For \(400<m<25000\) there are
at least \(4D-6\) primes by part L4 of the computation. For \(m\le400\)
part L4 exhibits a prime modulo which \(P_m\) and \(P_{m+1}\) are coprime.
\(\square\)

## The product bound and the exceptional orders up to top degree twenty-three

In this section \(n=2\) and \(D\ge4\). Put \(J_D=\{0\}\cup I_D\) and
\(x_i=Dm+3+i\) for \(i\in J_D\). For a prime \(p\) let \(t_p(0)=E_p(D)\) and
\(t_p(i)=T_p(D,i)\) for \(i\in I_D\), and replace \(t_p(i)\) by
\(\min(t_p(i),v_p(3+i))\) whenever \(v_p(3+i)<v_p(D)\). At an order where
\(b\) and \(\tilde\gamma\) have a common root,
\[
 v_p(x_i)\le t_p(i)\qquad\text{for every prime }p\text{ and every }i\in J_D, \tag{3}
\]
by the corollary on the exceptional orders at each upper shift, and because
\(v_p(Dm+3+i)=v_p(3+i)\) when \(v_p(3+i)<v_p(D)\). All \(t_p(i)\) are zero
for \(p\ge D^2\). The conditions (3) are called the divisor conditions.

**Lemma (Valuations along a set of shifts).**

Let \(x\) be an integer, \(J\) a finite set of integers with \(x+i\ne0\) for
\(i\in J\), and \(p\) a prime. Let \(i_0\in J\) be such that \(v_p(x+i_0)\)
is largest. Then \(v_p(x+i)\le v_p(i-i_0)\) for every \(i\in J\),
\(i\ne i_0\).

*Proof.* \(v_p(i-i_0)=v_p\bigl((x+i)-(x+i_0)\bigr)\ge
\min\bigl(v_p(x+i),v_p(x+i_0)\bigr)=v_p(x+i)\). \(\square\)

**Proposition (The product bound for the shifted integers).**

Let \(m\ge1\) be an order at which \(b\) and \(\tilde\gamma\) have a common
root, and let \(S\) be a nonempty subset of \(J_D\). Put
\[
 B_p(S)=\max_{i_0\in S}\Bigl(t_p(i_0)+\sum_{i\in S,\ i\ne i_0}
 \min\bigl(t_p(i),\,v_p(i-i_0)\bigr)\Bigr),\qquad \Pi_S=\prod_pp^{B_p(S)} .
\]
Then \(\prod_{i\in S}(Dm+3+i)\) divides \(\Pi_S\), the integer \(\Pi_S\)
divides \((D-1)!\,\operatorname{lcm}_{i\in S}\prod_pp^{t_p(i)}\), and
\[
 Dm+3+\min S\le\Pi_S^{1/|S|} .
\]

*Proof.* Fix a prime \(p\) and choose \(i_0\in S\) with \(v_p(x_{i_0})\)
largest. By (3), \(v_p(x_{i_0})\le t_p(i_0)\), and by (3) and the lemma
\(v_p(x_i)\le\min(t_p(i),v_p(i-i_0))\) for the other \(i\in S\). So the sum
of the \(v_p(x_i)\) over \(S\) is at most \(B_p(S)\). This is the first
assertion. For a fixed \(i_0\) the integers \(i_0-i\) with \(i\in S\),
\(i<i_0\), are distinct and lie between 1 and \(a=i_0-\min S\), so their
product divides \(a!\). In the same way the product of the \(i-i_0\) with
\(i>i_0\) divides \(b!\), where \(b=\max S-i_0\). Now \(a!\,b!\) divides
\((a+b)!\), which divides \((D-1)!\) because \(S\subseteq[0,D-1]\). So the
sum in \(B_p(S)\) is at most \(v_p((D-1)!)\), and
\(B_p(S)\le\max_{i\in S}t_p(i)+v_p((D-1)!)\). This is the second assertion.
The least of the \(|S|\) positive integers \(x_i\), \(i\in S\), is at most
the \(|S|\)-th root of their product. \(\square\)

The bound can be minimized over \(S\). For \(D=13\) the best subset is all
of \(J_{13}\) and gives \(Dm+3<10^{32}\), while the six integers
\(\prod_pp^{t_p(i)}\) have between 93 and 128 digits. For \(D=23\) the
bound has 98 digits. It is used below only to discard divisors.

**Corollary (A shift free of chosen primes).**

Let \(m\) be as in the proposition and let \(H\) be a set of fewer than
\(|J_D|\) primes. For \(a\in J_D\) put
\(\lambda_p(a)=\max\{v_p(a-i):i\in J_D,\ i\ne a\}\) and
\[
 Q^H_a=\prod_{p\in H}p^{\min(t_p(a),\,\lambda_p(a))}\prod_{p\notin H}p^{t_p(a)} .
\]
Then \(Dm+3+a\) divides \(Q^H_a\) for at least one \(a\in J_D\).

*Proof.* For each \(p\in H\) choose \(i_p\in J_D\) with \(v_p(x_{i_p})\)
largest. There are fewer than \(|J_D|\) of these shifts, so some
\(a\in J_D\) is none of them. By the lemma
\(v_p(x_a)\le v_p(a-i_p)\le\lambda_p(a)\) for every \(p\in H\), and
\(v_p(x_a)\le t_p(a)\) for every \(p\) by (3). \(\square\)

So every exceptional order is among the \(m=(d-3-a)/D\) with \(a\in J_D\)
and \(d\) a divisor of \(Q^H_a\). A small prime can have a large exponent
\(t_p(a)\): for \(D=13\) the exponent of 2 at the shift 0 is 122. In
\(Q^H_a\) a prime of \(H\) has exponent at most \(\log_pD\). For \(D=13\)
and \(H=\{2,3,5,7,11\}\) the six integers \(Q^H_a\) have 13856 divisors
together, while the smallest \(Q_{13,i}\) has 69312000.

**Corollary (Coprimality of b and its companion at every order for top degree at most twenty-three).**

Let \(n=2\) and \(4\le D\le23\). Then \(b\) and \(\tilde\gamma\) are coprime
at every order \(m\ge1\).

*Proof.* By part M2 of the computation. For each \(D\) it fixes a set \(H\)
of \(|J_D|-1\) primes and a subset \(S\) with the least bound in the
proposition. It lists the divisors \(d\) of the integers \(Q^H_a\),
\(a\in J_D\), discards those above \(\Pi_S^{1/|S|}+D+1\), and keeps the
orders \(m=(d-3-a)/D\ge1\) that meet (3) at every shift. By (3), the
proposition and the last corollary every order with a common root is kept.
The orders kept are \(m=6\) for \(D=4\) and \(m=1\) for
\(D=7,10,12,13,16,17,19,22\), and at these nine
\(\gcd(b,\tilde\gamma)=1\). \(\square\)

**Lemma (Primes in the window at large orders).**

Let \(D\ge13\) and \(m\ge1\) with \((D-1)m+D\ge e^D\). Then the interval
\([(D-1)m+D+1,\;Dm+2]\) contains at least \(4D-6\) primes.

*Proof.* Put \(U=Dm+2\) and \(V=(D-1)m+D\). Here \(m\ge D-2\), so
\(U\ge V\), \(\ln U\ge\ln V\ge D\) and \(U\ge563\). By the bounds quoted in
the lemma on primes in the windows,
\[
 \vartheta(U)-\vartheta(V)>(U-V)-\frac{U+V}{2\ln V}
 \ge(m-D+2)-\frac{(2D-1)m+D+2}{2D}>\frac m{2D}-D .
\]
Each prime in \((V,U]\) contributes at most \(\ln U\), so their number
exceeds \(F(m)=(m/(2D)-D)/\ln(Dm+2)\). The derivative of \(F\) has the sign
of \(\ln(Dm+2)-(m-2D^2)D/(Dm+2)\), which exceeds \(\ln(Dm+2)-1>0\). So
\(F\) increases. Let \(m_*=(e^D-D)/(D-1)\); then \(m\ge m_*\). Now
\(Dm_*+2<2e^D+2<e^{D+1}\), so \(\ln(Dm_*+2)<D+1\). The inequality
\(m_*/(2D)-D\ge(4D-6)(D+1)\) is the same as
\(e^D\ge D+2D(D-1)(4D^2-D-6)\). The right side equals
\(8D^4-10D^3-10D^2+13D\le8D^4\). And \(e^D\ge8D^4\) for \(D\ge13\): at
\(D=13\) one has \(e^{13}>442413\) and \(8\cdot13^4=228488\), and from
\(D\) to \(D+1\) the right side grows by the factor \((1+1/D)^4<1.35<e\).
So the number of primes exceeds \(F(m)\ge F(m_*)>4D-6\). \(\square\)

**Corollary (Every order for top degrees thirteen to twenty-three in two variables).**

Let \(13\le D\le23\) and \(f=(x+y)^D+c\,x(x+y)^{D-2}\). For every \(m\ge1\)
the moments \(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) have no common
zero \(c\in K\).

*Proof.* By the corollary on coprimality for \(D\le23\), and as in the
corollary for \(D=11,12\), the moments have no common zero at every order
with at least \(4D-6\) primes in \([(D-1)m+D+1,\;Dm+2]\). Put
\(M_0=\lfloor e^D/(D-1)\rfloor+1\). For \(m\ge M_0\) the last lemma gives
these primes. Part N2 of the computation covers the other orders. It
covers the orders \(20000\le m<M_0\) by consecutive blocks
\(m_k\le m<m_k+s_k\) with
\(s_k=\lfloor m_k/(2D)\rfloor\), and for each block it finds \(4D-6\)
primes in \(((D-1)(m_k+s_k-1)+D,\;Dm_k+2]\). This interval is contained in
the interval of every order of the block. For \(m<20000\) it counts the
primes of the interval at each order. The count is below \(4D-6\) only at
orders up to \(m_s(D)=421\), 453, 505, 542, 596, 663, 657, 738, 923, 885,
867 for \(D=13,\dots,23\). For every \(m\le m_s(D)\) it exhibits a prime
modulo which \(P_m\) and \(P_{m+1}\) are coprime. \(\square\)

For every \(D\ge13\) the lemma also sharpens the corollary on all large
orders: the moments have no common zero at every order with
\((D-1)m+D\ge e^D\) at which \(b\) and \(\tilde\gamma\) are coprime, hence
at every such order above the bound of the proposition.

The primes above \(D\) that the divisor conditions allow can be described
simply. Let
\(i\in I_D\) and let \(p>D\) be a prime dividing \(x_i\). Since
\(x_i-(q+j)=m+1+i-j\), the prime \(p\) divides \((q)_r\) exactly when it
divides one of the \(D-1\) consecutive integers \(m+k\),
\(i+3-D\le k\le i+1\). Then it divides \(D(m+k)-x_i=Dk-3-i\), which is
\(-N_{i,j}\) for \(j=i+1-k\), a nonzero integer below \(D^2\) in absolute
value. Let \(A_i\) be the set of the primes above \(D\) that divide one of
these \(D-1\) integers \(Dk-3-i\). Each of them has at most one prime
factor above \(D\), so \(A_i\) has at most \(D-1\) elements, and it depends
only on \(D\) and \(i\). By the theorem on large primes, at an order with a
common root every prime factor of \(Dm+3+i\) is at most \(D\) or lies in
\(A_i\), for every \(i\in I_D\). The exponent that (3) allows at a prime of
\(A_i\) can exceed one; for example \(T_{17}(9,5)=8\).

These conditions are satisfied at some small orders. If \(m\le D-3-i\),
then \(k=-m\) is in the range, and \(x_i=q+(m+i+1)\) is itself a factor of
\((q)_r\): the theorem on large primes says nothing at the shift \(i\). At
\(m=1\) this covers every \(i\in I_D\) below \(D-2\). The top shift gives
\(x_{D-1}=2(D+1)\), whose prime factors are below \(D\) or equal to
\(D+1=q\). The remaining shift gives \(x_{D-2}=2D+1\). If \(2D+1\) is
composite, its prime factors are at most \((2D+1)/3\le D-1\). If it is
prime, it exceeds every factor of \((q)_r\). So for \(D\ge5\) the theorem
on large primes applies at \(m=1\) at a shift of \(I_D\) exactly when
\(2D+1\) is prime. The shift \(D-3\) is not in \(I_D\); by the remark after
the corollary on large primes in two variables, the theorem applies there
at \(m=1\) when \(D\ge7\) is prime. Part M3
of the computation shows more, with the exponents and the shift 0
included: for \(7\le D\le120\) the order \(m=1\) meets the divisor
conditions exactly when \(2D+1\) is composite, which happens at 67 of
these 114 degrees. The order \(m=2\) meets them at ten of these degrees,
first at \(D=51\); the order \(m=3\) at seven, first at \(D=47\); the order
\(m=4\) at three, first at \(D=95\). At such an order the coprimality of
\(b\) and \(\tilde\gamma\) does not follow from the divisor conditions. For
\(D\le23\) the computation takes it from the exact gcd; for a prime \(D\)
the shift \(D-3\) also gives it at \(m=1\). At \(m=1\) and composite \(D\)
with \(2D+1\) composite, such as \(D=10,12,16,22\), no statement of this
note gives it for all such \(D\). No order with \(D/2\le m\le2D\) meets the conditions for
\(7\le D\le120\), and for \(D\le23\) the complete lists contain no order
above 1 except \(m=6\) for \(D=4\).

## Fixed orders: the resultant as a polynomial in the top degree

The sections above fix \(D\) and let the order vary. Here the order \(m\)
is fixed and \(D\) varies. The coefficient \(\binom Mk(q_m)_k\) of
\(c^{m-k}\) in \(P_m\) is a polynomial in \(D\) of degree \(k\), and a
polynomial in \(D\) and \(n\) of total degree \(2k\). So \(P_m\) and
\(P_{m+1}\) are defined for every real \(D\), and
\[
 R_{n,m}=\operatorname{Res}_c(P_m,P_{m+1})=\prod_{P_m(\alpha)=0}P_{m+1}(\alpha)
\]
is a polynomial in \(D\) and \(n\) with rational coefficients. The product
runs over the complex roots of the monic polynomial \(P_m\), with
multiplicity. For an integer \(n\) the coefficients are integers. The two
polynomials have a common root exactly where \(R_{n,m}\) vanishes.

**Lemma (The degree of the resultant in the top degree).**

As a polynomial in \(D\) and \(n\), \(R_{n,m}\) has total degree at most
\(2m(m+1)\), and degree at most \(m(m+1)\) in \(D\).

*Proof.* Let \(u_k\) and \(v_k\) be the coefficients of \(c^{m-k}\) in
\(P_m\) and of \(c^{m+1-k}\) in \(P_{m+1}\). The resultant is a polynomial
in them. Replacing \(u_k\), \(v_k\) by \(\lambda^ku_k\), \(\lambda^kv_k\)
multiplies every root by \(\lambda\), and the resultant
\(\prod_{i,j}(\beta_j-\alpha_i)\) of the two monic polynomials by
\(\lambda^{m(m+1)}\). So in every monomial of the resultant the indices
\(k\) add up to \(m(m+1)\). Since \(u_k\) and \(v_k\) have degree \(k\) in
\(D\) and total degree \(2k\), the claim follows. \(\square\)

So for a fixed \(n\) the polynomial \(R_{n,m}\) is determined by its values
at \(m(m+1)+1\) values of \(D\), and as a polynomial in both by its values
on a grid of \(m(m+1)+1\) values of \(D\) and \(2m(m+1)+1\) values of
\(n\).

**Lemma (Even orders at a real top degree).**

Let \(n\ge2\) be an integer, \(m\ge1\), and let \(D\) be real with
\(q_m=(D-1)m+n>0\). For real \(c\) put \(f=S^D+c\,x_1S^{D-2}\) on
\((0,\infty)^n\). Then
\[
 \int_{(0,\infty)^n}f^m\,e^{-S}\,dx=\frac{m!\,\Gamma(q_m)}{(m+n-1)!}\,P_m(c).
\]
If \(m\) is even, \(P_m\) has no real zero.

*Proof.* Let \(i\ge0\) be an integer and \(k\) real with \(i+k+n>0\). Write
\(x=s\,y\) with \(s=S\) and \(y\) on the simplex \(y_1+\dots+y_n=1\). Then
\[
 \int_{(0,\infty)^n}x_1^iS^k\,e^{-S}\,dx
 =C_i\int_0^\infty s^{\,i+k+n-1}e^{-s}\,ds=C_i\,\Gamma(i+k+n),
\]
where \(C_i\) is the integral of \(y_1^i\) over the simplex. It does not
depend on \(k\). For \(k=0\) the left side is \(\Lambda_n(x_1^i)=i!\), so
\(C_i=i!/(i+n-1)!\). Now \(f^m=\sum_i\binom mi c^i\,x_1^iS^{Dm-2i}\), and
\(i+(Dm-2i)+n=q_m+(m-i)>0\). So the integral of \(f^me^{-S}\) is
\(\sum_i\binom mi c^i\,i!\,\Gamma(q_m+m-i)/(i+n-1)!\). Put \(k=m-i\). Then
\(\Gamma(q_m+k)=\Gamma(q_m)\,(q_m)_k\) and
\(\binom mi\,i!/(i+n-1)!=\frac{m!}{(m+n-1)!}\binom{m+n-1}k\). This gives the
formula. For even \(m\) the integrand is nonnegative, and it vanishes only
where \(S^2+c\,x_1=0\), a set of measure zero. So the integral is positive.
\(\square\)

For an integer \(D\ge2\) this is the lemma on the moment polynomials and
the lemma on positivity of the earlier note.

**Proposition (The resultant is nonnegative at real top degrees).**

Let \(n\ge2\) be an integer, \(m\ge1\), and let \(D\) be real with
\(D>1-\frac n{m+1}\). Then \(R_{n,m}(D)\ge0\). It is zero exactly when
\(P_m\) and \(P_{m+1}\) have a common root, and a common root is not real.
Every zero of the polynomial \(R_{n,m}\) in this interval has even
multiplicity.

*Proof.* Here \(q_{m+1}=(D-1)(m+1)+n>0\). Also \(q_m>0\): for \(D\ge1\) it
is at least \(n\), and for \(D<1\) it exceeds \(q_{m+1}\). Let \(e\) be the
even one of \(m\) and \(m+1\). By the lemma \(P_e\) has no real zero. It is
monic, so it is positive on the real line. The roots of \(P_m\) that are
not real come in conjugate pairs \(\alpha\), \(\bar\alpha\) of equal
multiplicity, and
\(P_{m+1}(\alpha)\,P_{m+1}(\bar\alpha)=|P_{m+1}(\alpha)|^2\). The polynomial
\(P_m\) has real roots only if \(m\) is odd, and then \(P_{m+1}\) is
positive at them. So the product \(R_{n,m}(D)\) is nonnegative, and it is
zero exactly when \(P_{m+1}\) vanishes at a root of \(P_m\). Such a root is
a zero of \(P_e\), so it is not real. The polynomial \(R_{n,m}\) is not
zero: at \(D=1-\frac n{m+1}\) one has \(q_{m+1}=0\), so \(P_{m+1}=c^{m+1}\)
and \(R_{n,m}=P_m(0)^{m+1}\), and \(P_m(0)=\binom Mm(q_m)_m>0\) because
\(q_m=\frac n{m+1}\). A nonzero real polynomial that is nonnegative on an
open interval has only zeros of even multiplicity there. \(\square\)

**Corollary (Orders up to thirty for every top degree in two variables).**

Let \(n=2\) and \(1\le m\le30\). For every real \(D>1-\frac2{m+1}\) the
polynomials \(P_m\) and \(P_{m+1}\) have no common root. In particular, for
every integer \(D\ge2\) and every \(c\in K\) the moments \(\Lambda_2(f^m)\)
and \(\Lambda_2(f^{m+1})\) of \(f=(x+y)^D+c\,x(x+y)^{D-2}\) are not both
zero.

*Proof.* Part O2 of the computation finds \(R_{2,m}\) from its values at
\(D=2,3,\dots,m(m+1)+2\), by the lemma on the degree. The greatest common
divisor of \(R_{2,m}\) and its derivative is 1 for \(m=1\) and \(D\) for
\(2\le m\le30\). So the only multiple zero of \(R_{2,m}\) is \(D=0\), which
is outside the interval. By the proposition \(R_{2,m}\) has no zero in the
interval. \(\square\)

**Corollary (Orders up to ten in every dimension and for every top degree).**

Let \(1\le m\le10\). For every integer \(n\ge2\) and every real \(D\ge2\)
the polynomials \(P_m\) and \(P_{m+1}\) have no common root. In particular,
for all integers \(n\ge2\) and \(D\ge2\) and every \(c\in K\) the moments
\(\Lambda_n(f^m)\) and \(\Lambda_n(f^{m+1})\) of \(f=S^D+c\,x_1S^{D-2}\)
are not both zero.

*Proof.* Part O3 of the computation finds \(R_{n,m}\) as a polynomial in
\(D-2\) and \(n-2\) from its values at \(D-2=0,\dots,m(m+1)\) and
\(n-2=0,\dots,2m(m+1)\), by the lemma on the degree. It has no negative
coefficient, and its constant term is positive. So it is positive for
\(D\ge2\) and \(n\ge2\). \(\square\)

The first corollary covers every order found so far at which the divisor
conditions (3) hold: \(m=6\) for \(D=4\) and \(m=1\) for eight degrees in
the complete lists for \(D\le23\), and the orders \(m\le4\) that M3 finds
for \(7\le D\le120\) among the orders \(m\le2D\). For
\(n\ge3\) and \(D\ge4\) the earlier note gives the target only at orders
with a suitable prime, and the second corollary gives the orders up to ten
without a condition. Both corollaries rest on a computation for one order
at a time. The absence of a common root is not proved for all orders in
this section.

The signs of the coefficients do not give more. By O2, for \(n=2\) every
coefficient of \(R_{2,m}\) as a polynomial in \(D-2\) is positive for
\(m\le30\), except at \(m=25\). There the coefficients of \((D-2)^{24}\),
\((D-2)^{25}\) and \((D-2)^{26}\) are negative, and \(R_{2,25}\) has the
pair of roots \(D\approx2.0611\pm0.0120\,i\). In \(D-2.1\) and in \(D-3\)
all its coefficients are positive. As a polynomial in \(D-1\) the resultant
has a nonpositive coefficient at \(m=8,11,13,14,17,19,20,21\) and at every
\(23\le m\le30\). So the positivity of all coefficients in \(D-2\) is not a
statement about all orders, and \(R_{2,25}\) cannot be built from \(D-2\)
and positive numbers by additions and multiplications alone. The same
holds with two parameters. Put \(q_m=m+2+u\) and \(q_{m+1}=q_m+1+w\) with
\(u\) and \(w\) free. By O4 the resultant has no negative coefficient in
\(u\) and \(w\) for \(m\le5\). On \(u=m(D-2)\), \(w=D-2\) it is
\(R_{2,m}\), so at \(m=25\) it has a negative coefficient.

The proposition says what to expect instead. For real \(D\) in the
interval the resultant does not change sign, and it vanishes only at a
zero of even multiplicity, where \(P_m\) and \(P_{m+1}\) share a pair of
conjugate roots. There the resultant and its derivative both vanish, which
are two conditions on the one real parameter \(D\). So a real zero is not
expected at a given order, but zeros of \(R_{n,m}\) may lie close to the
real axis, and at \(m=25\) one lies at the distance 0.012. A proof for all
orders along these lines would have to show that no integer \(D\ge2\) is a
zero of \(R_{n,m}\). The signs of the coefficients do not decide that.
For odd \(5\le m\le15\) the interval is nearly sharp: in a scratch
computation the largest real zero of \(R_{2,m}\) lies below
\(1-\frac2{m+1}\) by 0.034 at \(m=5\) and by 0.003 at \(m=15\), where it is
\(D=0.8721\) and the endpoint is \(0.875\).

## Integer top degrees: the lowest term of the resultant and one prime for an order

The proposition of the last section concerns real \(D\). The target only
needs the integers \(D\ge2\), and for them congruences are available. At
\(D=0\) the two polynomials degenerate: for \(m\ge n\) both are divisible by
\(c^n\), and the cofactors are two consecutive Laguerre polynomials. This
gives the lowest term of \(R_{n,m}\) at \(D=0\) in closed form.

**Lemma (The lowest term of a resultant at a common root of multiplicity n).**

Let \(\mathbb F\) be a field, \(\mathcal O=\mathbb F[[\varepsilon]]\) and
\(n\ge1\). Let \(P,Q\in\mathcal O[c]\) be monic in \(c\) with
\[
 P\equiv c^nA+\varepsilon\,U,\qquad Q\equiv c^nB+\varepsilon\,V
 \pmod{\varepsilon^2},
\]
where \(A,B,U,V\in\mathbb F[c]\), \(A\) and \(B\) are monic and
\(A(0)\ne0\). Then
\[
 \operatorname{Res}_c(P,Q)\equiv(-1)^{n\deg A}\,
 \bigl(A(0)V(0)-B(0)U(0)\bigr)^n\,\operatorname{Res}_c(A,B)\;\varepsilon^n
 \pmod{\varepsilon^{n+1}}.
\]

*Proof.* For a monic polynomial \(F\) the resultant
\(\operatorname{Res}(F,G)\) is the product of \(G\) over the roots of \(F\),
with multiplicity, as above. It is multiplicative in \(F\), it depends only
on \(G\) modulo \(F\), and for monic polynomials it commutes with the
reduction modulo \(\varepsilon\). Modulo \(\varepsilon\) the polynomial
\(P\) is \(c^nA\), a product of two coprime factors. By Hensel's lemma
\(P=P_0P_1\) with monic \(P_0,P_1\in\mathcal O[c]\), \(P_0\equiv c^n\) and
\(P_1\equiv A\) modulo \(\varepsilon\).

First, modulo \(\varepsilon\),
\(\operatorname{Res}(P_1,Q)\equiv\operatorname{Res}(A,c^nB)
=\bigl((-1)^{\deg A}A(0)\bigr)^n\operatorname{Res}(A,B)\), because the
product of the roots of \(A\) is \((-1)^{\deg A}A(0)\).

Second, divide \(Q\) by \(P_0\): \(Q=P_0S+T\) with \(S,T\in\mathcal O[c]\)
and \(\deg T<n\). Modulo \(\varepsilon\) this is the division of \(c^nB\)
by \(c^n\), so \(S\equiv B\) and \(T\equiv0\). Write \(T=\varepsilon\,T_1\).
The \(n\) roots of \(P_0\) lie in an algebraic closure of the field of
fractions of \(\mathcal O\), and they have positive valuation because
\(P_0\equiv c^n\). So at each root \(\alpha\) the value \(T_1(\alpha)\)
differs from \(T_1(0)\) by an element of positive valuation. The product
\(\prod_\alpha T_1(\alpha)=\operatorname{Res}(P_0,T_1)\) lies in
\(\mathcal O\), so it is congruent to \(T_1(0)^n\) modulo \(\varepsilon\),
and \(\operatorname{Res}(P_0,Q)=\varepsilon^n\prod_\alpha T_1(\alpha)\equiv
\varepsilon^n\,T_1(0)^n\) modulo \(\varepsilon^{n+1}\). To find \(T_1(0)\)
modulo \(\varepsilon\), put \(c=0\) in the division:
\(T(0)=Q(0)-P_0(0)S(0)\). Here \(Q(0)\equiv\varepsilon V(0)\) modulo
\(\varepsilon^2\). From \(P(0)=P_0(0)P_1(0)\), with
\(P(0)\equiv\varepsilon U(0)\) modulo \(\varepsilon^2\),
\(P_0(0)\equiv0\) and \(P_1(0)\equiv A(0)\) modulo \(\varepsilon\), one
gets \(P_0(0)\equiv\varepsilon\,U(0)/A(0)\) modulo \(\varepsilon^2\). So
\(T_1(0)\equiv\bigl(A(0)V(0)-B(0)U(0)\bigr)/A(0)\) modulo \(\varepsilon\).
Multiply the two resultants. \(\square\)

**Lemma (The resultant of consecutive Laguerre polynomials).**

For integers \(N\ge0\) and \(\tau\ge0\) put
\[
 \ell_N(c)=\sum_{k=0}^N(-1)^k\binom{N+\tau}k\frac{N!}{(N-k)!}\,c^{N-k}.
\]
Then \(\ell_{N+1}=(c-2N-\tau-1)\,\ell_N-N(N+\tau)\,\ell_{N-1}\) for
\(N\ge1\), and for \(N\ge0\)
\[
 \operatorname{Res}_c(\ell_N,\ell_{N+1})
 =(-1)^{N(N+1)/2}\prod_{k=1}^N\bigl(k(k+\tau)\bigr)^k .
\]

*Proof.* Let \(u(N,k)\) be the coefficient of \(c^{N-k}\) in \(\ell_N\).
Fix \(N\ge1\) and \(0\le k\le N+1\), and put
\(T=(-1)^k\,\dfrac{(N+\tau)!\,N!}{k!\,(N+\tau+1-k)!\,(N+1-k)!}\). Then
\[
 u(N+1,k)=T\,(N+\tau+1)(N+1),\qquad u(N,k)=T\,(N+\tau+1-k)(N+1-k),
\]
\[
 u(N,k-1)=-T\,k,\qquad N(N+\tau)\,u(N-1,k-2)=T\,k(k-1).
\]
A coefficient with an index out of range is zero, and so is the right side
in that case. The coefficient of \(c^{N+1-k}\) in the recurrence is
\(u(N+1,k)=u(N,k)-(2N+\tau+1)\,u(N,k-1)-N(N+\tau)\,u(N-1,k-2)\). After
division by \(T\) this is the identity
\((N+\tau+1)(N+1)=(N+\tau+1-k)(N+1-k)+(2N+\tau+1)k-k(k-1)\).

At a root \(\xi\) of \(\ell_N\) the recurrence gives
\(\ell_{N+1}(\xi)=-N(N+\tau)\,\ell_{N-1}(\xi)\). So
\(\operatorname{Res}(\ell_N,\ell_{N+1})
=\bigl(-N(N+\tau)\bigr)^N\operatorname{Res}(\ell_N,\ell_{N-1})\), and
\(\operatorname{Res}(\ell_N,\ell_{N-1})=\operatorname{Res}(\ell_{N-1},\ell_N)\)
because \(N(N-1)\) is even. Since \(\operatorname{Res}(\ell_0,\ell_1)=1\),
the formula follows by induction. \(\square\)

Here \(\ell_N=(-1)^NN!\,L_N^{(\tau)}\) is the monic Laguerre polynomial,
and the recurrence is the classical one.

**Theorem (The lowest term of the resultant in the top degree).**

Let \(n\ge2\) and \(m\ge n\) be integers, and \(N=m-n\). Then \(R_{n,m}\)
is divisible by \(D^n\) in \(\mathbb Z[D]\), and
\[
 R_{n,m}\equiv(-1)^{nN+N(N+1)/2}\,E_{n,m}\,D^n\pmod{D^{n+1}},
\]
\[
 E_{n,m}=\Bigl((N!)^2\,(n-1)!\,(n-1)\binom{m+n-1}{2n-1}\binom{m+n-1}{n-1}(m+n)\Bigr)^{n}\;
 \prod_{k=1}^{N}\bigl(k(k+2n-1)\bigr)^k .
\]
The integer \(E_{n,m}\) is positive and all its prime factors are at most
\(m+n\). For \(m=n-1\) one has
\(R_{n,n-1}(0)=\bigl(\binom{2n-2}{n-1}(n-1)!\bigr)^n\).

*Proof.* Here \(q_m=-N+mD\) and \(q_{m+1}=-(N+1)+(m+1)D\). At \(D=0\) one
has \((-N)_k=(-1)^kN!/(N-k)!\) for \(k\le N\) and \((-N)_k=0\) for \(k>N\).
Since \(M=N+2n-1\), this gives \(P_m=c^n\ell_N\) at \(D=0\), with
\(\tau=2n-1\), and in the same way \(P_{m+1}=c^n\ell_{N+1}\). So the first
lemma applies with \(\mathbb F=\mathbb Q\), \(\varepsilon=D\),
\(A=\ell_N\), \(B=\ell_{N+1}\), and with \(U\) and \(V\) the derivatives of
\(P_m\) and \(P_{m+1}\) in \(D\) at \(D=0\). The constant terms are
\[
 A(0)=(-1)^N\binom{m+n-1}{N}N!,\qquad
 B(0)=(-1)^{N+1}\binom{m+n}{N+1}(N+1)! ,
\]
and \(A(0)\ne0\). The constant term of \(P_m\) is \(\binom Mm(q_m)_m\).
Among the factors \(q_m+i=i-N+mD\) with \(0\le i\le m-1\) only \(i=N\)
vanishes at \(D=0\). So the derivative of \((q_m)_m\) at \(D=0\) is
\(m\prod_{i\ne N}(i-N)=m\,(-1)^NN!\,(n-1)!\). In the same way for
\(P_{m+1}\),
\[
 U(0)=\binom{m+n-1}{m}\,m\,(-1)^NN!\,(n-1)!,\qquad
 V(0)=\binom{m+n}{m+1}\,(m+1)\,(-1)^{N+1}(N+1)!\,(n-1)! .
\]
Hence
\[
 A(0)V(0)-B(0)U(0)=-N!\,(N+1)!\,(n-1)!\,
 \Bigl[\tbinom{m+n-1}{N}\tbinom{m+n}{m+1}(m+1)-\tbinom{m+n}{N+1}\tbinom{m+n-1}{m}\,m\Bigr].
\]
Now \(\binom{m+n-1}N=\binom{m+n-1}{2n-1}\),
\(\binom{m+n-1}m=\binom{m+n-1}{n-1}\),
\(\binom{m+n}{m+1}=\binom{m+n-1}{n-1}\frac{m+n}{m+1}\) and
\(\binom{m+n}{N+1}=\binom{m+n-1}{2n-1}\frac{m+n}{N+1}\). So the bracket is
\(\binom{m+n-1}{2n-1}\binom{m+n-1}{n-1}(m+n)\bigl(1-\frac m{N+1}\bigr)\),
and \(1-\frac m{N+1}=-\frac{n-1}{N+1}\). Therefore
\[
 A(0)V(0)-B(0)U(0)=(N!)^2\,(n-1)!\,(n-1)\binom{m+n-1}{2n-1}\binom{m+n-1}{n-1}(m+n)>0 .
\]
By the second lemma
\(\operatorname{Res}(A,B)=(-1)^{N(N+1)/2}\prod_{k=1}^N(k(k+2n-1))^k\). The
first lemma gives the congruence in \(\mathbb Q[[D]]\), and \(R_{n,m}\) is
a polynomial with integer coefficients. Every factor of \(E_{n,m}\) is a
product of integers up to \(m+n\) or a binomial coefficient
\(\binom{m+n-1}j\); note \(k+2n-1\le m+n-1\).

For \(m=n-1\) one has \(q_m=1\) and \(q_{m+1}=0\) at \(D=0\). So
\(P_n=c^n\) there, and \(R_{n,n-1}(0)\) is the \(n\)-th power of the
product of the roots of \(P_{n-1}\), which is
\((-1)^{n-1}\binom{2n-2}{n-1}(n-1)!\). \(\square\)

For \(n=2\),
\[
 E_{2,m}=\Bigl(\frac{(m-2)!\,(m-1)!\,m\,(m+1)^2(m+2)}6\Bigr)^2\prod_{k=1}^{m-2}\bigl(k(k+3)\bigr)^k ,
\]
which is 144, 25600 and 576000000 for \(m=2,3,4\). Part P2 of the
computation compares the theorem with the resultants of O2 for \(m\le30\),
and with resultants found by interpolation for \(n=3,4\). So the factor
\(D\) that O2 finds in the greatest common divisor of \(R_{2,m}\) and its
derivative is explained at every order: at \(D=0\) the root \(c=0\) is
common with multiplicity \(n\), and \(R_{n,m}\) vanishes there to the order
exactly \(n\).

**Corollary (Orders below the largest prime factor of the top degree).**

Let \(n\ge2\) and \(m\ge n-1\), and let \(D\) be a nonzero integer at which
\(P_m\) and \(P_{m+1}\) have a common root. Then \(D\) divides \(E_{n,m}\),
or \(R_{n,n-1}(0)\) if \(m=n-1\), and every prime factor of \(D\) is at
most \(m+n\). So let \(D\ge2\) be an integer with largest prime factor
\(p_D\), and \(f=S^D+c\,x_1S^{D-2}\). For every order
\(n-1\le m\le p_D-n-1\) the moments \(\Lambda_n(f^m)\) and
\(\Lambda_n(f^{m+1})\) have no common zero \(c\in K\). In two variables
these are the orders \(1\le m\le p_D-3\), and for a prime \(D\) all the
orders \(m\le D-3\).

*Proof.* Write \(R_{n,m}=\sum_{j\ge j_0}r_jD^j\) with integers \(r_j\),
where \(j_0=n\) and \(r_n=\pm E_{n,m}\) if \(m\ge n\), and \(j_0=0\) and
\(r_0=R_{n,n-1}(0)\) if \(m=n-1\). If \(R_{n,m}(D)=0\) at an integer
\(D\ne0\), then \(r_{j_0}=-D\sum_{j>j_0}r_jD^{\,j-j_0-1}\), so \(D\) divides
\(r_{j_0}\). By the theorem the prime factors of \(r_{j_0}\) are at most
\(m+n\); for \(m=n-1\) they are those of \(\binom{2n-2}{n-1}(n-1)!\), at
most \(2n-2\). If \(m\le p_D-n-1\), the prime factor \(p_D\) of \(D\) exceeds
\(m+n\). So there is no common root, and by the lemma on the moment
polynomials no common zero. \(\square\)

This is a range of orders that grows with the largest prime factor of
\(D\) and needs no computation, in every dimension. It is empty when
\(p_D\le2n-1\), for example for the powers of 2 and of 3 in two variables.

**Proposition (One prime for an order and all integer top degrees).**

Let \(n=2\) and \(m\ge2\), and let \(p>m+2\) be a prime. Suppose that for
every integer \(1\le D_0\le p-1\) the reductions modulo \(p\) of \(P_m\)
and \(P_{m+1}\) at \(D=D_0\) are coprime in \(\mathbb F_p[c]\). Then for
every nonzero integer \(D\) the polynomials \(P_m\) and \(P_{m+1}\) have no
common root. In particular, for every integer \(D\ge2\) the moments
\(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) of
\(f=(x+y)^D+c\,x(x+y)^{D-2}\) have no common zero \(c\in K\).

*Proof.* The coefficients of \(P_m\) and \(P_{m+1}\) are polynomials in
\(D\) with integer coefficients, both polynomials are monic, and the
resultant of monic polynomials commutes with the reduction modulo \(p\).
Let \(D\) be a nonzero integer. If \(p\nmid D\), let \(D_0\) be its
residue. The reductions at \(D\) and at \(D_0\) are equal, so
\(R_{2,m}(D)\) is not zero modulo \(p\). If \(p\mid D\), write
\(R_{2,m}=D^2\tilde R\) with \(\tilde R\in\mathbb Z[D]\) and
\(\tilde R(0)=\pm E_{2,m}\), by the theorem. Then
\(\tilde R(D)\equiv\pm E_{2,m}\) modulo \(p\), and this is not zero because
\(p>m+2\). So \(R_{2,m}(D)=D^2\tilde R(D)\ne0\). \(\square\)

**Corollary (Orders up to two hundred for every integer top degree in two variables).**

Let \(n=2\) and \(1\le m\le200\). For every integer \(D\ge2\) and every
\(c\in K\) the moments \(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) of
\(f=(x+y)^D+c\,x(x+y)^{D-2}\) are not both zero.

*Proof.* For \(m=1\), part P4 of the computation finds the reductions
modulo 7 coprime at every residue \(D_0\), zero included, so \(R_{2,1}\)
has no integer zero. For \(2\le m\le200\) it gives a prime \(p>m+2\) that
satisfies the hypothesis of the proposition. \(\square\)

The proposition needs no resultant. It asks for \(p-1\) greatest common
divisors of polynomials of degrees \(m\) and \(m+1\) over \(\mathbb F_p\). The
repository owner found such primes for \(m\le15\) from the resultants, as
the least primes at which \(R_{2,m}\), divided by \(D^2\) for \(m\ge2\) and
by its content, has no root in \(\mathbb F_p\): 7, 11, 23, 11, 19, 41, 59,
43, 47, 53, 109, 89, 67, 103, 107. The content divides \(E_{2,m}\), so for
\(p>m+2\) the owner's condition and the hypothesis of the proposition are
the same. The fifteen primes all exceed \(m+2\), and P4 finds the same
ones. For \(m\le200\) the least
prime is at most 3121, which occurs at \(m=173\), and at most \(19.1\,m\)
for \(20\le m\le200\).

Some residues are excluded in advance. The constant terms of \(P_m\) and
\(P_{m+1}\) are \((m+1)(q_m)_m\) and \((m+2)(q_{m+1})_{m+1}\). Let
\(p>m+2\). Both vanish modulo \(p\) at \(D_0\) exactly when
\(q_m\equiv-i\) and \(q_{m+1}\equiv-j\) for some \(0\le i\le m-1\) and
\(0\le j\le m\), that is when \(D_0\equiv i-j+1\) and \(p\) divides
\(i(m+1)-jm+2\). The pair \((i,j)=(m-2,m-1)\) gives \(D_0\equiv0\), the
common root of the theorem. Any other such pair gives a residue
\(D_0\not\equiv0\) at which \(c=0\) is a common root. The integers
\(i(m+1)-jm+2\) are at most \(m^2+1\) in absolute value and vanish only at
that pair, so a prime above \(m^2+1\) has no other pair. A prime
\(m+2<p\le2m-1\) always has one: the \(m\) residues \(i(m+1)+2\) are
distinct, and so are the \(m+1\) residues \(jm\), so at least
\(2m+1-p\ge2\) residues are common. So the least prime exceeds \(2m-1\). By
P4, of the first 20 primes above \(m^2+1\) for each \(5\le m\le40\), 291 of
720 satisfy the hypothesis. This is a proportion of 0.40, somewhat above the \(1/e\approx0.37\) that
\(p-1\) independent events of probability \(1/p\) would give. So a prime is
expected at every order, but this is not proved. The proposition says
nothing about a \(D\) that is not an integer.

The repository owner asked whether the two polynomials can have a common
root at a real \(D\) without a repeated factor of the resultant. In the
interval \(D>1-\frac n{m+1}\) they cannot. By the proposition on
nonnegativity a zero of \(R_{n,m}\) there has even multiplicity, so its
minimal polynomial over \(\mathbb Q\) divides \(R_{n,m}\) at least twice.
Equivalently, there is a common root at a real \(D\) of the interval
exactly when the greatest common divisor of \(R_{n,m}\) and its derivative
vanishes at \(D\). This does not mean that the curves \(P_m=0\) and
\(P_{m+1}=0\) in the plane of \(c\) and \(D\) are tangent: a common root
\(\theta\) is not real there and comes with \(\bar\theta\), and the
resultant is a product over the roots of \(P_m\), of which two then
contribute a factor vanishing at this \(D\). At complex \(D\) simple zeros
occur, such as the pair near \(2.0611\pm0.0120\,i\) at \(m=25\). The factor \(D^n\) is of another kind, a common root of
multiplicity \(n\) at \(c=0\), and by the theorem it is exactly \(D^n\).
So for real \(D\) and \(m\ge n\) the target is that \(R_{n,m}/D^n\) has no
repeated factor with a zero in the interval. More holds in the range
computed: by P3, for \(n=2\) and \(2\le m\le30\) the polynomial \(R_{2,m}\)
divided by \(D^2\) and by its content is irreducible over \(\mathbb Q\), of
degree \(m(m+1)-2\). If this held at every order, the target in two
variables would follow for every real \(D\) of the interval. It is not
proved, and no approach to it is known here.

## All window primes: the orders from sixteen times the top degree on

The corollary on all large orders counts the primes inside the interval
\([(D-1)m+D+1,\;Dm+2]\). The criterion in two variables allows more: \(W\)
is the product of all window primes, and a composite integer of the
interval contributes its prime factors above \(m+D-1\). These can carry most of
\(\ln W\): at \(D=40\) and \(m=1760\), an order discussed below, the primes
of the interval carry less than a quarter of it. In this section \(n=2\),
\(D\ge3\) and \(m\ge D-1\), and
\[
 p_0=(D-1)m+D+1,\qquad U=Dm+2,\qquad Y=m+D-1,\qquad L=U-p_0+1=m-D+2 .
\]
Write \(\vartheta(x)\) for the sum of \(\ln p\) over the primes \(p\le x\),
and \(\pi(x)\) for the number of these primes.

**Lemma (The product of all window primes).**

The window primes of \((2,D,m)\) are the primes \(p>Y\) that divide an
integer \(x\) with \(p_0\le x\le U\). Each of them divides exactly one such
\(x\), and \(p^2\) does not divide it. Their product \(W\) satisfies
\[
 \ln W\ge L\ln p_0-\ln L!-\vartheta(Y)-\pi(\sqrt U)\,\ln U .
\]

*Proof.* A window prime is a prime \(p>m+\max(2,D-1)=Y\) for which the
least \(j\ge0\) with \(p\mid q_m+j\) satisfies \(D-1\le j\le m\). Since
\(q_m+D-1=p_0\) and \(q_m+m=U\), it divides an integer of \([p_0,U]\).
Conversely let \(p>Y\) divide \(x=q_m+j\) with \(D-1\le j\le m\). Since
\(p>m+1\), it divides at most one of the \(m+1\) consecutive integers
\(q_m,\dots,q_m+m\). So \(j\) is the least index, and \(x\) is the only
multiple of \(p\) in the interval. Also
\(Y^2-U=m^2+(D-2)m+(D-1)^2-2>0\), so \(p^2>U\ge x\).

So every integer \(x\) of the interval is a product \(s(x)\,w(x)\), where
\(s(x)\) has only prime factors up to \(Y\) and \(w(x)\) is the product of
the window primes dividing \(x\), and \(W=\prod_xw(x)\). The product of the
\(L\) integers \(x\) is at least \(p_0^L\). For a prime \(p\le Y\) and
\(k\ge1\) with \(p^k\le U\), at most \(\lfloor L/p^k\rfloor+1\) of \(L\)
consecutive integers are divisible by \(p^k\). So the exponent of \(p\) in
\(\prod_xs(x)\) is at most \(v_p(L!)+\lfloor\ln U/\ln p\rfloor\). The power
\(p^{\lfloor\ln U/\ln p\rfloor}\) is at most \(U\), and it is \(p\) itself
when \(p>\sqrt U\). Hence
\(\prod_xs(x)\le L!\;U^{\pi(\sqrt U)}\,e^{\vartheta(Y)}\). \(\square\)

**Proposition (The product of all window primes from sixteen times the top degree on).**

Let \(D\ge24\) and \(m\ge16D\). Then the product \(W\) of the window primes
of \((2,D,m)\) exceeds \(p_0^{\,4D-6}\).

*Proof.* Three bounds are used. For \(L\ge1\),
\(\ln L!\le L\ln L-L+\tfrac12\ln L+1\): the ratio
\(L!\,/\bigl(\sqrt L\,(L/e)^L\bigr)\) is \(e\) at \(L=1\), and it decreases
because \((L+\tfrac12)\ln(1+\tfrac1L)\ge1\), which is
\(\ln\frac{1+t}{1-t}\ge2t\) at \(t=\frac1{2L+1}\). By Rosser and Schoenfeld,
\(\vartheta(x)<1.01624\,x\) for \(x>0\) and \(\pi(x)<1.25506\,x/\ln x\) for
\(x>1\) ([doi:10.1215/ijm/1255631807](https://doi.org/10.1215/ijm/1255631807),
formulas (3.32) and (3.6)). The second gives
\(\pi(\sqrt U)\ln U<2.51012\sqrt U\). With the lemma,
\(\ln W-(4D-6)\ln p_0>\Psi(D,m)\), where
\[
 \Psi(D,m)=(L-4D+6)\ln p_0-L\ln L+L-\tfrac12\ln L-1-1.01624\,Y-2.51012\sqrt U .
\]
The function \(\Psi\) increases with \(m\) on \(m\ge16D\). Its derivative
in \(m\) is
\[
 \ln\frac{p_0}L+\frac{(L-4D+6)(D-1)}{p_0}-\frac1{2L}-1.01624-\frac{1.25506\,D}{\sqrt U}.
\]
Here \(L-4D+6>0\), \(p_0\ge(D-1)L\), \(L\ge15D\) and \(\sqrt U>4D\). So the
derivative exceeds \(\ln23-0.01-1.02-0.32>0\).

It remains to show \(\Psi(D,16D)>0\). For \(24\le D\le29\) the six values
lie between 42 and 83, by part P5 of the computation. Let \(D\ge30\). At
\(m=16D\) one has \(L=15D+2\), \(L-4D+6=11D+8\), \(Y=17D-1\) and
\(U=16D^2+2\). Then \(p_0=16D^2-15D+1\ge15.5\,D^2\),
\(L\le(15+\tfrac1{15})D\) and \(\sqrt U\le4D+0.01\). So
\(\ln p_0\ge2\ln D+2.7408\) and \(\ln L\le\ln D+2.7125\), and
\[
 \Psi(D,16D)\ge(11D+8)(2\ln D+2.7408)-(15D+2)(\ln D+2.7125)+15D+2
 -\tfrac12\ln D-2.3563-1.01624\,(17D-1)-2.51012\,(4D+0.01).
\]
The right side is at least \(7D\ln D-22.9\,D+13.5\ln D+17\). This is
positive because \(7\ln30>23.8\). \(\square\)

**Corollary (Every order from sixteen times the top degree on at which b and its companion are coprime).**

Let \(D\ge24\) and \(f=(x+y)^D+c\,x(x+y)^{D-2}\). Let \(m\ge16D\) be an
order at which \(b\) and \(\tilde\gamma\) are coprime. This holds whenever
\(Dm+3\) does not divide \(Q_D\). Then \(\Lambda_2(f^m)\) and
\(\Lambda_2(f^{m+1})\) have no common zero \(c\in K\).

*Proof.* The proof of the corollary on all large orders shows
\(\|b\|_1\rho^{D-2}<p_0^{\,4D-6}\) for every \(D\ge4\) and \(m\ge1\). By the
proposition \(W>p_0^{\,4D-6}\). So the criterion in two variables applies.
The second sentence is the corollary on the exceptional orders.
\(\square\)

**Corollary (Top degrees twenty-four to one hundred in two variables).**

Let \(24\le D\le100\), \(f=(x+y)^D+c\,x(x+y)^{D-2}\) and \(m\ge1\). If
\(m<16D\), or if \(b\) and \(\tilde\gamma\) are coprime at the order \(m\),
then \(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) have no common zero
\(c\in K\).

*Proof.* For \(m\ge16D\) this is the last corollary. For every \(m<16D\),
part P5 of the computation exhibits a prime modulo which \(P_m\) and
\(P_{m+1}\) are coprime. \(\square\)

So for \(D\ge24\) the count of primes inside the interval is not needed
from \(16D\) on, and the condition \((D-1)m+D\ge e^D\) of the lemma on primes
at large orders is replaced by \(m\ge16D\). The order \(m=1760\) for \(D=40\) shows the
difference. The interval \([68681,70402]\) contains 151 primes, fewer than
\(4D-6=154\), as the repository owner observed. By P6 the count is below
154 at 1766 orders up to 20000, the largest being 1781. But the order 1760
has 766 window primes, and \(W\) has 3140 digits against the 745 digits of
\(p_0^{154}\). The constant 16 has some slack and not much: by P5, for
\(24\le D\le100\) the last order with \(W<p_0^{4D-6}\) lies between
\(9.9\,D\) and \(10.21\,D\). Orders \(m<D-1\) have no window prime. A
sharper bound for the roots lowers \(16D\) to \(6D\); see the section on a
disc for the roots.

The repository owner pointed out a theorem on primes in short intervals
that improves the count itself. Baker, Harman and Pintz prove that
\(\pi(x+x^{0.525})-\pi(x)\ge\frac9{100}\,x^{0.525}/\ln x\) for all large
\(x\) ([the last display of the paper, on its printed page 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31)).
Theorem 1 of the paper is stated for the interval \([x-x^{0.525},x]\); the
display is as quoted. Put \(x=(D-1)m+D\) and let \(m\ge4D^{21/19}\). Then
\(x^{21/40}\le(Dm)^{21/40}\le4^{-19/40}m<0.52\,m\), while the interval has
length \(m-D+2>\frac34m\). So \((x,x+x^{0.525}]\) lies inside it. Since
\(x\ge2D^{40/19}\) and \(x^{0.525}/\ln x\) increases, it contains at least
\(\frac9{100}\,2^{21/40}D^{21/19}/\ln(2D^{40/19})\) primes, which exceeds
\(4D\) for all large \(D\). The observation is correct, and for the count
it replaces the exponential bound on the order by a power of \(D\). It is
not used here.
The theorem holds from an unspecified \(x_0\) on, and the last inequality
itself fails at \(D=e^{81}\) and holds from \(D=e^{82}\) on, by P6. For
\(D\ge2^{19}\) the bound \(4D^{21/19}\) is above \(16D\), so the proposition
covers all these orders, with explicit constants and for every \(D\ge24\).

## Large top degrees: the roots lie near a circle

The repository owner stated the lemma of this section and its proof on 25
December 2026, as a candidate that had not been reviewed, with the
hypothesis \(D\ge128(m+1)\) and the constants 20, 30 and 60 in the places
of 18, 27 and 54 below. The proof was checked step by step and is written
out here. The annulus is obtained by a direct estimate, in place of
Rouché's theorem. The argument works with the roots in the variable \(c\),
for real \(D\), and uses no primes.

In this section \(n=2\), \(m\ge1\) is an integer and \(D\) is a real
number. The polynomial \(P_m\) is defined by the same formula, with
\(q=q_m=(D-1)m+2\). Put \(N=m+1\) and
\[
 H_m=c\,P_m+K_m=G(N,q),\qquad K_m=(q)_N ,
\]
as in the proof of the exact identity. Let \(q>0\) and let \(\xi\) be a
random variable with the gamma distribution of shape \(q\) and scale
\(1/D\), whose density is proportional to \(x^{q-1}e^{-Dx}\) on \(x>0\).
Then \(\mathbb E[\xi^k]=(q)_k/D^k\) for \(k\ge0\). So, with \(u=c/D\),
\[
 H_m(c)=\sum_{k=0}^N\binom Nk(q)_k\,c^{N-k}=D^N\,\mathbb E\bigl[(u+\xi)^N\bigr],
 \qquad K_m=D^N\,\mathbb E[\xi^N].
\]
Since \(P_m(0)=N\,(q)_m\ne0\), the roots of \(P_m\) are the numbers
\(c=Du\) with \(u\ne0\) and \(\mathbb E[(u+\xi)^N]=\mathbb E[\xi^N]\). For
\(D=\infty\) the variable \(\xi\) is the constant \(m\), and the equation is
\((u+m)^N=m^N\): the roots lie on the circle \(|u+m|=m\).

**Lemma (The roots of a moment polynomial near a circle).**

Let \(n=2\), let \(m\ge1\) be an integer and \(D\ge128m\) a real number.
Every complex root \(c\) of \(P_m\) satisfies, with \(u=c/D\),
\[
 \bigl|\,|u+m|^2-m^2\,\bigr|\le\frac{27}D\,|u|^2 .
\]

*Proof.* Put \(\eta=\xi-m\), \(z=1+u/m\) and
\[
 T(s)=\mathbb E\bigl[(1+s\eta/m)^N\bigr]=\sum_{k=0}^N\mu_ks^k,\qquad
 \mu_k=\binom Nk\frac{\mathbb E[\eta^k]}{m^k},\quad\mu_0=1 .
\]
Since \(u+\xi=mz+\eta\), one has
\(\mathbb E[(u+\xi)^N]=m^N\sum_k\mu_kz^{N-k}\) and
\(\mathbb E[\xi^N]=m^N\,T(1)\). So a root satisfies
\[
 \sum_{k=0}^N\mu_k\,z^{N-k}=T(1). \tag{4}
\]
For a polynomial or power series \(F=\sum_kF_ks^k\) put
\(\|F\|=\sum_k|F_k|2^k\). Then \(\|FG\|\le\|F\|\,\|G\|\), and
\(|F(s)|\le\|F\|\) for \(|s|\le2\).

*The moments.* The cumulants of \(\xi\) are \(q\,(k-1)!/D^k\). So those of
\(\eta\) are \(\kappa_1=(2-m)/D\) and \(\kappa_k=q\,(k-1)!/D^k\) for
\(k\ge2\). The moment \(\mathbb E[\eta^k]\) is the sum, over the partitions
of a set of \(k\) elements, of the products of the \(\kappa_{|B|}\) over
the blocks \(B\). With \(|\kappa_j|\) in place of \(\kappa_j\) this sum is
the coefficient of \(x^k/k!\) in
\(\exp\bigl(\sum_{j\ge1}|\kappa_j|x^j/j!\bigr)\). Hence for \(0\le x<D\)
\[
 \sum_{k\ge1}\bigl|\mathbb E[\eta^k]\bigr|\frac{x^k}{k!}\le e^{A(x)}-1,\qquad
 A(x)=\frac{|m-2|\,x}D+q\sum_{j\ge2}\frac{(x/D)^j}j .
\]
At \(x=4\): the last sum is at most \(\frac{(4/D)^2}{2(1-4/D)}=\frac8{D(D-4)}\),
and \(q\le(D+1)m\), \(|m-2|\le m\), \((D+1)/(D-4)\le129/124\). So
\(A(4)\le\bigl(4+8\cdot\tfrac{129}{124}\bigr)\frac mD\le\frac{13m}D\le\frac{13}{128}\).
The function \((e^a-1)/a\) increases, and at \(a=13/128\) it is below
\(14/13\). So
\[
 \sum_{k\ge1}\bigl|\mathbb E[\eta^k]\bigr|\frac{4^k}{k!}\le\alpha,\qquad
 \alpha=\frac{14m}D\le\frac{14}{128}.
\]

*The logarithm.* Since \(\binom Nk\le N^k/k!\) and \(N/m\le2\), one has
\(|\mu_k|2^k\le|\mathbb E[\eta^k]|\,4^k/k!\), so \(\|T-1\|\le\alpha\). Let
\(\ell=\sum_{j\ge1}(-1)^{j-1}(T-1)^j/j=\sum_{k\ge1}\ell_ks^k\). Its
coefficients are real, and
\(\|\ell\|\le-\ln(1-\alpha)\). The function \(-\ln(1-\alpha)/\alpha\)
increases, and at \(\alpha=14/128\) it is below \(8/7\). So
\[
 \|\ell\|\le\lambda,\qquad\lambda=\frac{16m}D\le\frac18 .
\]
Since \(\sum_j\|T-1\|^j/j\) is finite, the series \(\ell\) converges
absolutely for \(|s|\le2\) and may be rearranged there:
\(\ell(s)=\sum_{j\ge1}(-1)^{j-1}(T(s)-1)^j/j\). As \(|T(s)-1|\le\alpha<1\),
this is the principal logarithm of \(T(s)\), so \(e^{\ell(s)}=T(s)\) for
\(|s|\le2\). In particular \(T(1)=e^{\ell(1)}>0\), and
\(|T(1)-1|\le\sum_{k\ge1}|\mu_k|\le\alpha/2\).

*The annulus.* If \(|z|\le\frac12\), the left side of (4) is in absolute
value at most
\(\sum_k|\mu_k|2^{k-N}\le2^{-N}(1+\alpha)\le\frac14(1+\alpha)<1-\frac\alpha2\),
because \(N\ge2\). If \(|z|\ge2\), its absolute value is at least
\(|z|^N\bigl(1-\sum_{k\ge1}|\mu_k|2^{-k}\bigr)\ge4\,(1-\frac\alpha4)>1+\frac\alpha2\).
So \(\frac12<|z|<2\) at a root.

*The radius.* Write \(z=e^{t+i\varphi}\) with real \(t\) and \(\varphi\). The
left side of (4) is \(z^NT(1/z)=z^Ne^{\ell(1/z)}\). Taking absolute values
in (4) gives \(Nt+\operatorname{Re}\ell(e^{-t-i\varphi})=\ell(1)\), that is
\[
 N\,t=\sum_{k\ge1}\ell_k\bigl(1-e^{-kt}\cos k\varphi\bigr). \tag{5}
\]
First, \(|\ell(1)|\le\lambda/2\) and \(|\ell(1/z)|\le\lambda\), so
\(N|t|\le\frac32\lambda\) and \(|t|\le\frac18\). Next,
\[
 1-e^{-kt}\cos k\varphi=(1-\cos k\varphi)+(1-e^{-kt})\cos k\varphi .
\]
From \(|\sin kx|\le k|\sin x|\) one gets
\(1-\cos k\varphi\le k^2(1-\cos\varphi)\), and \(k^2\le\frac98\,2^k\) for
\(k\ge1\). So the first parts contribute at most
\(\frac98\lambda\,(1-\cos\varphi)=18m\,(1-\cos\varphi)/D\) to (5). For the
second parts, \(|1-e^{-kt}|\le k|t|e^{k|t|}\le k\,e^{k/8}|t|\le2^k|t|\), so
they contribute at most \(\lambda|t|\le|t|/8\). Hence
\((N-\frac18)|t|\le18m\,(1-\cos\varphi)/D\), and since \(N-\frac18\ge m\),
\[
 |t|\le\frac{18}D\,(1-\cos\varphi). \tag{6}
\]

*The conclusion.* One has \(|u+m|^2-m^2=m^2(e^{2t}-1)\) and
\[
 |u|^2=m^2|z-1|^2=m^2\bigl((e^t-1)^2+2e^t(1-\cos\varphi)\bigr)\ge2m^2e^t(1-\cos\varphi).
\]
With \(|e^{2t}-1|\le2|t|e^{2|t|}\) and (6),
\[
 \bigl|\,|u+m|^2-m^2\,\bigr|\le\frac{36}D\,m^2e^{2|t|}(1-\cos\varphi)
 \le\frac{18}D\,e^{3|t|}\,|u|^2\le\frac{18\,e^{3/8}}D\,|u|^2 ,
\]
and \(18\,e^{3/8}<27\). \(\square\)

**Theorem (Consecutive moment polynomials at a large real top degree).**

Let \(n=2\), let \(m\ge1\) be an integer and \(D\ge128(m+1)\) a real
number. Then \(P_m\) and \(P_{m+1}\) have no common complex root.

*Proof.* Let \(c\) be a common root and \(u=c/D\). Then \(u\ne0\), because
\(P_m(0)\ne0\). The lemma applies at the orders \(m\) and \(m+1\). Put
\(C_k=|u+k|^2-k^2=|u|^2+2k\operatorname{Re}u\). Then
\(2\operatorname{Re}u=C_{m+1}-C_m\), so
\(|2\operatorname{Re}u|\le54|u|^2/D\). And
\(2m\operatorname{Re}u=C_m-|u|^2\le-(1-27/D)|u|^2\), so
\(|2\operatorname{Re}u|\ge(1-27/D)|u|^2/m\). Hence \((1-27/D)/m\le54/D\),
that is \(D\le54m+27\). This contradicts \(D\ge128(m+1)\). \(\square\)

**Corollary (The orders up to D/128-1 for every top degree in two variables).**

Let \(D\ge256\) be an integer, \(f=(x+y)^D+c\,x(x+y)^{D-2}\), and
\(1\le m\le D/128-1\). Then \(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\)
have no common zero \(c\in K\).

*Proof.* A common factor of \(P_m\) and \(P_{m+1}\) in \(\mathbb Q[c]\) of
positive degree would have a complex root. By the theorem there is none.
The lemma of the earlier note on the moment polynomials gives the
statement. \(\square\)

The two circles \(|u+m|=m\) and \(|u+m+1|=m+1\) touch at 0 and nowhere
else, and the proof of the theorem is this fact with the error terms of the
lemma. Its last step needs only \(D>54m+27\); the hypothesis
\(D\ge128(m+1)\) is what the proof of the lemma uses at the order \(m+1\).
The theorem holds for real \(D\). So for every order \(m\) the resultant
\(R_{2,m}\) has no real zero \(D\ge128(m+1)\).

The constants are far from sharp. In part Q1 of the computation, at 32
pairs with \(D\ge128m\), the exponent \(A(4)\) is at most \(12.24\,m/D\),
the two norms are at most \(8.07\,m/D\) and \(8.20\,m/D\), and the ratios
\(|t|\,D/(1-\cos\varphi)\) and \(\bigl||u+m|^2-m^2\bigr|\,D/|u|^2\) are at
most 1.055 at every root. At six pairs outside the hypothesis, down to
\((D,m)=(5,40)\) and \((3,40)\), the second ratio is at most 1.212. If the
bound of the lemma held at the orders \(m\) and \(m+1\) with a constant
\(\kappa\) in place of 27 whenever \(D>\kappa(2m+1)\), the last step of the
theorem would give the orders \(m<D/(2\kappa)-\frac12\). This was not
proved. The proof above treats
\(T-1\), which is of size \(m/D\), as a perturbation of the case
\(D=\infty\), so it does not reach orders comparable to \(D\).

At a common root \(\theta\) of \(P_m\) and \(P_{m+1}\) one has
\(H_{m+1}(\theta)=K_{m+1}\). For \(D=\infty\) the roots of \(P_m\) lie on
the circle of the order \(m\) and are not 0, so they lie strictly inside
the circle of the order \(m+1\), which says
\(|H_{m+1}(\theta)|<K_{m+1}\). So the inequality
\[
 |H_{m+1}(\theta)|<K_{m+1}\qquad\text{at every root }\theta\text{ of }P_m \tag{7}
\]
would give \(\gcd(P_m,P_{m+1})=1\) wherever it holds. It is an observation
and not a theorem. By part Q3 it holds for \(D=3,4,10,100\) at every order
\(m\le30\), and for \(D=4\) at \(m=200\). For these four values of \(D\)
and \(m\le30\) the largest ratio is attained at the root nearest to 0, and
for \(10\le m\le30\) it is within 0.011 of
\(1-(1-\frac1D)\bigl(1-\cos\frac{2\pi}{m+1}\bigr)\); this is from scratch
runs and from the second reading, and is not in the script. It fails for
\(D=2\),
with a ratio 6.29 at \(m=30\), and for \(D=3\) at \(m=400\), with a ratio
1.43. In scratch it held for \(D=3\) at \(m=100,200,300\), and it failed
for \(D=\frac52\) at \(m=100\) and for \(D=\frac{11}4\) at \(m=200\). The
failure for \(D=3\) occurs at a root with \(|\theta|=1.48\,q_m\). There is
an explanation, which is a heuristic and was not proved. For fixed \(D\) and
large \(N\) a saddle-point estimate gives \(|H_m(Nw)|/K_m\) the size
\(e^{N\,h(w)}\) with an explicit function \(h\). Two saddle points coincide
at \(w=(2-D)\pm2i\sqrt{D-1}\), and there
\[
 h=g(D)=\tfrac{D-1}2\ln(D-1)-\tfrac D2\ln D+1 .
\]
One has \(g(2)=0.307\), \(g(3)=0.045\), \(g(4)=-0.125\) and
\(g(24)=-1.08\). In Q3 the measured rate is 0.048 for \(D=3\), \(m=400\)
and \(-0.119\) for \(D=4\), \(m=200\). Where \(g(D)>0\), the polynomial
\(H_m\) is exponentially larger than \(K_m\) near these two points, some
roots of \(P_m\) lie next to zeros of \(H_m\) there, and \(H_{m+1}\) is
large at them. The function \(g\) decreases and changes sign at
\(D\approx3.234\). So, by the heuristic only, (7) is a candidate for the
integers \(D\ge4\) and not for \(D\le3\). For \(D\ge4\) no failure was
found, in a finite and small range. A proof of (7) for
\(D\ge24\) and all \(m\) would settle the target in two variables. It
would need estimates of \(H_m\) that are uniform in \(m/D\). The
theorem on two variables settles the target without (7).

## The criterion with the primes below the window

A window prime has an index \(j\ge D-1\). The primes \(p>m+D-1\) that
divide \(q_m+j\) with \(0\le j\le D-2\) also restrict a common factor, and
they can be used in the criterion in the same way. Such primes can occur
at the orders \(m<D-1\) as well, where there is no window prime.

**Lemma (The polynomial b at an index below the window).**

Let \(r\ge1\) and \(0\le j\le r-1\) be integers. Then \(\beta_r\) at
\(N=j\) is divisible by \(G(j,y)\) in \(\mathbb Z[y][c]\). At \(j=r-1\) it
is \((1-y)\,G(r-1,y)\).

*Proof.* Let \(N\ge0\) be an integer and \(G=G(N,y)\). The proof of the
lemma on the shift gives \(c^{\,k-1}G^{(k)}=A_kG+B_kG'\) for every
\(k\ge1\); relation 3 also holds for \(N=0\), where \(G=1\). Hence
\[
 \alpha_r\,G+\beta_r\,G'=c^{\,r}\bigl(G^{(r)}-G^{(r+1)}\bigr).
\]
For \(N=j\le r-1\) the polynomial \(G(j,y)\) has degree \(j<r\) in \(c\),
so the right side is zero:
\[
 \alpha_r\,G(j,y)+\beta_r\,G(j,y)'=0\qquad\text{at }N=j .
\]
The polynomial \(G(j,y)\) is monic in \(c\). It has no repeated factor in
\(\mathbb Q(y)[c]\): such a factor could be taken monic in
\(\mathbb Z[y][c]\), and at \(y=1\) and modulo a prime \(p>j\) it would give
a repeated root, which is excluded by the lemma on simple roots, because
the constant term \((1)_j=j!\) is prime to \(p\). So \(G(j,y)\) is prime to
its derivative and divides \(\beta_r\) at \(N=j\) in \(\mathbb Q(y)[c]\).
Division by a monic polynomial stays in \(\mathbb Z[y][c]\). For \(r\ge2\)
the polynomial \(\beta_r\) has degree \(r-1\) and leading coefficient
\(1-y\), so the quotient at \(j=r-1\) is \(1-y\); and \(\beta_1=1-y\) at
\(N=0\). \(\square\)

**Theorem (A criterion with the primes below the window).**

Let \(n=2\), \(D\ge3\), \(m\ge1\). Let \(p>m+D-1\) be a prime that divides
\(K_m=(q_m)_{m+1}\), and let \(g\in\mathbb Z[c]\) be a monic common divisor
of \(P_m\) and \(P_{m+1}\).

1. All roots of \(g\) are \(p\)-adic units, and the reduction of \(g\)
   modulo \(p\) divides the reduction of \(b\). If \(p\) divides \(q_m\),
   then \(g=1\).
2. Let \(W^+\) be the product of all primes \(p>m+D-1\) that divide
   \(K_m\), and \(\rho=(m+1)q_m\). If \(b\) and \(\tilde\gamma\) are coprime
   in \(\mathbb Q[c]\) and \(W^+>\|b\|_1\,\rho^{\,D-2}\), then
   \(\gcd(P_m,P_{m+1})=1\).

The product \(W\) of the window primes divides \(W^+\).

*Proof.* 1. Since \(p>m+1\), it divides exactly one of the integers
\(q_m,\dots,q_m+m\), say \(q_m+j\). If \(j\ge D-1\), then \(p\) is a window
prime with index \(j\), and the statement is part 2 of the theorem on the
degree of a common factor. This also shows that \(W\) divides \(W^+\). Let
\(j\le D-2\). The proof of part 1 of that theorem gives, for every
\(0\le j\le m\) and \(p>m+1\), the congruence
\(P_m\equiv c^{\,m-j}G(j,-M)\) modulo \(p\), where \(G(j,-M)\) has a
constant term prime to \(p\) and no repeated root modulo \(p\). The
constant term of \(P_{m+1}\) is \((m+2)\,(q_m+D-1)_{m+1}\). Its factors
\(q_m+D-1+i\), \(0\le i\le m\), lie strictly between \(q_m+j\) and
\(q_m+j+p\), because \(j<D-1\) and \(D-1+m<p\), and \(m+2<p\). So it is
prime to \(p\).
As \(P_{m+1}\) is monic with integer coefficients, all its roots are
\(p\)-adic units, and so are those of \(g\). Hence the reduction
\(\bar g\) is prime to \(c\) and divides the reduction of \(G(j,-M)\). If
\(j=0\) this polynomial is 1, and \(g=1\). By the lemma with \(r=D-1\) the
polynomial \(\beta_r\) at \(N=j\), \(y=-M\) is \(G(j,-M)\) times a
polynomial with integer coefficients. It is a polynomial in \(N\) with
integer coefficients and \(j\equiv-q_m\) modulo \(p\), so its reduction is
that of \(b\). So the reduction of \(G(j,-M)\) divides that of \(b\), and
\(\bar g\) does.

2. This is the proof of the criterion in two variables, with part 1 in
place of the theorem on the degree of a common factor. For a monic
irreducible common divisor \(g\) of degree \(d\ge1\) the resultant \(R\) of
\(g\) and \(b\) is not zero, \(p^d\) divides \(R\) for every prime
\(p>m+D-1\) dividing \(K_m\), and \(|R|\le(\|b\|_1\rho^{D-2})^d\).
\(\square\)

At a prime with \(j\le D-2\) the divisibility of \(\bar b\) by \(\bar g\)
follows from that of \(G(j,-M)\) and is no further restriction: such a
prime confines the common roots modulo \(p\) to the roots of \(G(j,-M)\),
which is the bound \(j\) of the earlier note for the degree of the gcd.
What part 2 adds is that the one polynomial \(b\) serves at these primes
too, so that they count in the product. By part Q2 of the computation, for
\(D=24,40,60,100\) the last order up to \(12D\) with \(W<p_0^{4D-6}\) is
239, 405, 603, 1004, and with \(W^+<p_0^{4D-6}\) it is 219, 362, 540, 902:
about \(9.0\,D\) to \(9.1\,D\) in place of \(10.0\,D\) to \(10.1\,D\).
With the value of \(\|b\|_1\rho^{D-2}\) itself in place of \(p_0^{4D-6}\)
the last orders are 160, 272, 403, 668 for \(W\), about \(6.7\,D\) to
\(6.8\,D\), and 132, 225, 342, 565 for \(W^+\), about \(5.5\,D\) to
\(5.7\,D\).

This does not reach the orders below \(D-1\). At an order \(m\le D-2\)
every prime of the product is below the window, and
\[
 W^+\le K_m=(q_m)_{m+1}<(\sigma+1)_{D-1}=|b(0)|\le\|b\|_1 ,
\]
so the hypothesis of part 2 never holds there. By the lemma the polynomials
\(b_r\) with \(r<D-1\) have the property of part 1 at the primes dividing
\(q_m,\dots,q_m+r-1\). But the product of these primes is at most
\((q_m)_r<(\sigma+1)_r=|b_r(0)|\), so the analogous hypothesis never holds
either.

## A disc for the roots: the orders from six times the top degree on

The repository owner stated the first lemma of this section and its proof
on 25 December 2026, and proposed to substitute it into the estimate for
the product of the window primes. It replaces the bound \((m+1)q_m\) for
the roots of \(P_m\) by \(2Dm+4\). With the primes below the window, the
product of the primes then exceeds the bound of the criterion from \(6D\)
on, and from \(4D\) on for \(D\ge100\), in place of \(16D\).

In this section \(n=2\) and \(m\ge1\). Put \(Q=q_m+m=Dm+2\), so that
\(\sigma=Q+1\), and \(H_m=c\,P_m+K_m=G(m+1,q_m)\) as before. The functions
\(\vartheta\) and \(\pi\) are those of the section on all window primes.
The letter \(Q\) without an index is used only in this section. It is not
the integer \(Q_D\) of the corollary on the exceptional orders.

**Lemma (A disc for the zeros of H and for the roots of a moment polynomial).**

Let \(n=2\), let \(m\ge1\) be an integer and \(D\ge2\) a real number. Every
complex zero \(\lambda\) of \(H_m\) satisfies \(|\lambda|\le Q\) and
\(\operatorname{Re}\lambda\le m-q_m\). Every complex root \(c\) of \(P_m\)
satisfies \(|c|\le2Q=2Dm+4\).

*Proof.* For an integer \(k\ge1\),
\[
 G(k+1,y-1)=(c+y-k-1)\,G(k,y)+k\,y\,G(k-1,y+1). \tag{8}
\]
To see this compare the coefficients of \(c^{\,k+1-j}\), with binomial
coefficients outside their range read as zero. On the left it is
\(\binom{k+1}j(y-1)_j\), which is \(\binom{k+1}j(y-1)\,(y)_{j-1}\) for
\(j\ge1\) and 1 for \(j=0\). On the right it is
\[
 \binom kj(y)_j+(y-k-1)\binom k{j-1}(y)_{j-1}+k\,y\binom{k-1}{j-2}(y+1)_{j-2},
\]
which is 1 for \(j=0\). For \(j\ge1\) use \(y\,(y+1)_{j-2}=(y)_{j-1}\) and
\(k\binom{k-1}{j-2}=(j-1)\binom k{j-1}\): it is \((y)_{j-1}\) times
\[
 \binom kj(y+j-1)+(y-k+j-2)\binom k{j-1}.
\]
In this expression the coefficient of \(y\) is
\(\binom kj+\binom k{j-1}=\binom{k+1}j\), and the rest is
\((j-1)\binom{k+1}j-(k+1)\binom k{j-1}=(j-1)\binom{k+1}j-j\binom{k+1}j\).
So it equals \((y-1)\binom{k+1}j\).

Put \(\eta_k=G(k,\,Q+1-k)\) for \(0\le k\le m+1\). Then \(\eta_0=1\),
\(\eta_1=c+Q\) and \(\eta_{m+1}=G(m+1,q_m)=H_m\), and (8) with \(y=Q+1-k\)
reads
\[
 \eta_{k+1}=(c+Q-2k)\,\eta_k+k\,(Q+1-k)\,\eta_{k-1}\qquad(1\le k\le m).
\]
This is the three-term recurrence of the monic Laguerre polynomials with
the parameter \(-(Q+1)\). For \(1\le k\le m\) the number \(k(Q+1-k)\) is
positive, because \(Q+1-m=q_m+1\). Let \(s_k\) be its positive square root,
and let \(T\) be the symmetric tridiagonal matrix with rows and columns
\(0,\dots,m\), diagonal entries \(T_{kk}=2k-Q\) and
\(T_{k-1,k}=T_{k,k-1}=i\,s_k\). Let \(\delta_k\) be the determinant of
\(c-T\) restricted to the rows and columns \(0,\dots,k-1\), with
\(\delta_0=1\). Then \(\delta_1=c+Q\), and expansion along the last row
gives \(\delta_{k+1}=(c+Q-2k)\,\delta_k-(i\,s_k)^2\delta_{k-1}\), which is
the recurrence above. So \(H_m=\det(c-T)\), and the zeros of \(H_m\) are
the eigenvalues of \(T\).

Let \(\lambda\) be an eigenvalue of \(T\) and \(v=(v_0,\dots,v_m)\) an
eigenvector with \(\sum_k|v_k|^2=1\). Put \(\mu=\sum_kk\,|v_k|^2\), so
\(0\le\mu\le m\). Then
\[
 \lambda=\sum_{j,k}\bar v_j\,T_{jk}\,v_k
 =\sum_k(2k-Q)\,|v_k|^2+2i\sum_{k=1}^ms_k\operatorname{Re}(\bar v_{k-1}v_k),
\]
and both sums are real. So \(\operatorname{Re}\lambda=2\mu-Q\le2m-Q=m-q_m\).
By the Cauchy-Schwarz inequality
\[
 |\operatorname{Im}\lambda|\le2\sum_{k=1}^m\sqrt k\,|v_k|\cdot\sqrt{Q+1-k}\,|v_{k-1}|
 \le2\Bigl(\sum_{k=1}^mk\,|v_k|^2\Bigr)^{1/2}\Bigl(\sum_{k=0}^{m-1}(Q-k)\,|v_k|^2\Bigr)^{1/2}
 \le2\sqrt{\mu\,(Q-\mu)} .
\]
For the last step, \(\sum_{k=0}^m(Q-k)|v_k|^2=Q-\mu\), and the term
\(k=m\) that is missing in the second sum is \((Q-m)|v_m|^2=q_m|v_m|^2\ge0\).
Hence \(|\lambda|^2\le(2\mu-Q)^2+4\mu(Q-\mu)=Q^2\).

Let \(c\) be a root of \(P_m\), and let \(\lambda_0,\dots,\lambda_m\) be the
zeros of \(H_m\) with multiplicity. Then \(H_m(c)=K_m=H_m(0)\). If
\(|c|>2Q\), then \(|c-\lambda_i|>Q\ge|\lambda_i|\) for every \(i\), so
\(|H_m(c)|=\prod_i|c-\lambda_i|>\prod_i|\lambda_i|=|H_m(0)|\). This is
impossible. \(\square\)

The lemma on a bound for the roots gave \((m+1)q_m\). The zeros of \(H_m\)
lie in the half-plane \(\operatorname{Re}\lambda\le-(D-2)m-2\). For \(m=1\)
the root of \(P_1=c+2q_1\) is \(-2q_1\), and the radius of the lemma is
\(2q_1+2\). In part R1 of the computation the largest root of \(P_m\) found
is at 0.991 of the radius \(2Q\), and the largest zero of \(H_m\) at more
than 0.999 of the radius \(Q\). The largest root found is at
\(2.231\,q_m\), so \(2q_m\) is not a bound. By the second reading this
root belongs to \(D=2\), \(m=60\), and \(2q_m\) is exceeded at every \(D\)
of that grid, by little for large \(D\): the largest root is at
\(2.000053\,q_m\) for \(D=100\), \(m=5\).

**Lemma (The polynomial b on a disc).**

Let \(q\ge1\), \(M\ge0\) and \(r\ge0\) be integers, \(\sigma=q+M\), and let
\(c\) be a complex number with \(|c|\le2\sigma\). Then
\(|b_r(c)|\le\bigl(3.6\,(\sigma+r)\bigr)^r\).

*Proof.* One has \(b_0=-1\) and \(b_1=\sigma+1\). Let \(r\ge1\), and let the
bound hold for \(r\) and for \(r-1\). By the lemma on a recurrence in the
shift, \(b_{r+1}=(c-\sigma-r-1)\,b_r+c\,(q+r-1)\,b_{r-1}\). Here
\(|c-\sigma-r-1|\le3\sigma+r+1\le3(\sigma+r+1)\) and
\(|c|\,(q+r-1)\le2\sigma(\sigma+r)\le2(\sigma+r+1)^2\). So
\[
 |b_{r+1}(c)|\le\bigl(3\cdot3.6+2\bigr)\,3.6^{\,r-1}(\sigma+r+1)^{r+1}
 =12.8\cdot3.6^{\,r-1}(\sigma+r+1)^{r+1},
\]
and \(12.8<3.6^2\). \(\square\)

**Theorem (The criterion with the disc of radius 2Dm+4).**

Let \(n=2\), \(D\ge3\), \(m\ge1\), and let \(W^+\) be the product of all
primes \(p>m+D-1\) that divide \(K_m\). If \(b\) and \(\tilde\gamma\) are
coprime in \(\mathbb Q[c]\) and
\[
 W^+>\bigl(3.6\,(Dm+D+2)\bigr)^{D-1},
\]
then \(\gcd(P_m,P_{m+1})=1\). The same holds with the maximum of \(|b|\) on
the disc \(|c|\le2Dm+4\) in place of the right side.

*Proof.* Suppose not, and let \(g\in\mathbb Z[c]\) be a monic irreducible
common divisor, of degree \(d\ge1\), with roots \(\theta_1,\dots,\theta_d\).
By the proof of part 2 of the theorem on the primes below the window, the
resultant \(R=\prod_ib(\theta_i)\) of \(g\) and \(b\) is a nonzero integer,
and \(p^d\) divides it for every prime \(p\) of the product. So
\((W^+)^d\le|R|\). By the first lemma \(|\theta_i|\le2Dm+4=2\sigma-2\).
So \(|b(\theta_i)|\) is at most the maximum of \(|b|\) on that disc, and by
the second lemma with \(r=D-1\), \(q=q_m\), \(M=m+1\) it is at most
\(\bigl(3.6\,(\sigma+D-1)\bigr)^{D-1}\), where \(\sigma+D-1=Dm+D+2\). This
contradicts the hypothesis. \(\square\)

**Lemma (The product of all primes above m+D-1 dividing K).**

Let \(n=2\), \(D\ge3\), \(m\ge1\), \(U=Dm+2\) and \(Y=m+D-1\). The primes
\(p>Y\) that divide \(K_m\) are the primes \(p>Y\) that divide an integer
\(x\) with \(q_m\le x\le U\). Each of them divides exactly one such \(x\),
and \(p^2\) does not divide it. Their product \(W^+\) satisfies
\[
 \ln W^+\ge(m+1)\ln q_m-\ln(m+1)!-\vartheta(Y)-\pi(\sqrt U)\,\ln U .
\]

*Proof.* \(K_m\) is the product of the \(m+1\) integers of \([q_m,U]\). A
prime \(p>Y\ge m+1\) divides at most one of \(m+1\) consecutive integers,
and \(Y^2-U=m^2+(D-2)m+(D-1)^2-2>0\), so \(p^2>U\). The rest is the proof
of the lemma on the product of all window primes, with the \(m+1\) integers
of \([q_m,U]\) in place of the \(L\) integers of \([p_0,U]\): their product
is at least \(q_m^{\,m+1}\), and its part made of the primes up to \(Y\) is
at most \((m+1)!\;U^{\pi(\sqrt U)}e^{\vartheta(Y)}\). \(\square\)

**Proposition (The product of the primes above m+D-1 from six times the top degree on).**

Let \(D\ge24\) and \(m\ge6D\), or \(D\ge100\) and \(m\ge4D\). Then
\(W^+>\bigl(3.6\,(Dm+D+2)\bigr)^{D-1}\).

*Proof.* The three bounds of the proof of the proposition on the product
of all window primes are used: \(\ln L!\le L\ln L-L+\frac12\ln L+1\) at
\(L=m+1\), \(\vartheta(Y)<1.01624\,Y\) and
\(\pi(\sqrt U)\ln U<2.51012\sqrt U\). Also
\(q_m/(m+1)=(D-1)(1-x)\) with \(x=\frac{D-3}{(D-1)(m+1)}\), and
\(\ln(1-x)\ge-\frac x{1-x}=-\frac{D-3}{q_m}\), so
\[
 (m+1)\ln\frac{q_m}{m+1}\ge(m+1)\ln(D-1)-\frac{(m+1)(D-3)}{q_m}\ge(m+1)\ln(D-1)-2 ,
\]
because \((m+1)(D-3)\le2q_m\). With the lemma and \(Y=(m+1)+(D-2)\),
\[
 \ln W^+-(D-1)\ln\bigl(3.6(Dm+D+2)\bigr)>\Phi(D,m),
\]
where
\[
 \Phi(D,m)=(m+1)\bigl(\ln(D-1)-0.01624\bigr)-1.01624\,(D-2)-3-\tfrac12\ln(m+1)
 -2.51012\sqrt{Dm+2}-(D-1)\ln\bigl(3.6(Dm+D+2)\bigr).
\]
For \(D\ge24\) the function \(\Phi\) increases with \(m\) on \(m\ge2D\). Its
derivative in \(m\) is
\[
 \ln(D-1)-0.01624-\frac1{2(m+1)}-\frac{1.25506\,D}{\sqrt{Dm+2}}-\frac{(D-1)D}{Dm+D+2}.
\]
Here \(\sqrt{Dm+2}>\sqrt2\,D\) and
\(\frac{(D-1)D}{Dm+D+2}<\frac{D-1}{m+1}<\frac12\), so the derivative exceeds
\(\ln23-0.02-0.02-0.89-0.5>0\).

At \(m=6D\) and \(D\ge24\): \(\ln(D-1)\ge\ln D-\frac1{23}\),
\(\sqrt{6D^2+2}\le2.44949\,D+0.02\) and
\(\ln\bigl(3.6(6D^2+D+2)\bigr)\le2\ln D+3.0803\). So
\[
 \Phi(D,6D)\ge(6D+1)(\ln D-0.0598)-1.01624\,D-0.97-\tfrac12\ln(6D+1)
 -6.1486\,D-0.06-(D-1)(2\ln D+3.0803).
\]
The right side is \(4D\ln D-10.6040\,D+3\ln D-\frac12\ln(6D+1)+1.99\), which
is at least \(4D\ln D-10.61\,D\). This is positive because
\(4\ln24>12.7\).

At \(m=4D\) and \(D\ge100\): \(\ln(D-1)\ge\ln D-\frac1{99}\),
\(\sqrt{4D^2+2}\le2D+0.01\) and
\(\ln\bigl(3.6(4D^2+D+2)\bigr)\le2\ln D+2.6698\). So
\[
 \Phi(D,4D)\ge(4D+1)(\ln D-0.0264)-1.01624\,D-0.97-\tfrac12\ln(4D+1)
 -5.0203\,D-0.03-(D-1)(2\ln D+2.6698).
\]
The right side is \(2D\ln D-8.8120\,D+3\ln D-\frac12\ln(4D+1)+1.64\), which
is at least \(2D\ln D-8.82\,D\). This is positive because
\(2\ln100>9.2\). \(\square\)

**Corollary (Every order from six times the top degree on at which b and its companion are coprime).**

Let \(D\ge24\) and \(f=(x+y)^D+c\,x(x+y)^{D-2}\). Let \(m\ge6D\), or
\(D\ge100\) and \(m\ge4D\), be an order at which \(b\) and \(\tilde\gamma\)
are coprime. This holds whenever \(Dm+3\) does not divide \(Q_D\). Then
\(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) have no common zero
\(c\in K\).

*Proof.* By the proposition the theorem of this section applies. The
second sentence is the corollary on the exceptional orders. \(\square\)

The proposition uses no computation. Its constants 6 and 4 are not the
limit of the method. Since \(\Phi\) increases from \(2D\) on, the
inequality of the proposition holds at every order above the last one in
\([2D,6D]\) with \(\Phi\le0\). In floating point, by part R3, that order is
119 for \(D=24\), 385 for \(D=100\), 3148 for \(D=1000\), 8904 for
\(D=3000\) and 28249 for \(D=10000\), which is \(4.958\,D\), \(3.850\,D\),
\(3.148\,D\), \(2.968\,D\) and \(2.825\,D\). For a fixed real \(t>2\) one
has \(\Phi(D,tD)=(t-2)\,D\ln D+O(D)\), with a constant that depends on
\(t\): the primes give \(m\ln D\) and the bound for \(b\) takes
\(2D\ln D\). So for every fixed \(t>2\) the inequality holds for all
\(m\ge tD\) once \(D\) is large. This is slow and not uniform in \(t\):
with \(\Phi\) it needs \(D\) above about 2400 for \(t=3\) and above about
\(2\cdot10^6\) for \(t=2.5\). With the window primes alone there are
\(m-D+2\) integers in place of \(m+1\), the primes give \((m-D)\ln D\), and
the same count needs \(t>3\).

The exact products are larger than these estimates. By R3, for every
\(24\le D\le100\) the last order up to \(6D+40\) with
\(W^+\le\bigl(3.6(Dm+D+2)\bigr)^{D-1}\) lies between \(2.333\,D\) (at
\(D=72\)) and \(2.643\,D\) (at \(D=28\)). For \(D=24,40,60,100\) it is 61,
95, 142, 235, and with the maximum of \(|b|\) on the disc in place of the
bound it is 53, 89, 134, 224, about \(2.2\,D\). With the window primes
alone the two lists are 82, 138, 202, 339 and 79, 129, 198, 324. In these
computations the coefficients of \(b\) alternate in sign, so that the
maximum of \(|b|\) on the disc is \(|b(-2Q)|\). This was observed and not
proved.

A criterion that bounds \(|b|\) on a disc around 0 cannot apply much below
\(2D\). The product \(W^+\) divides \(K_m/(m+1)!=\binom{Dm+2}{m+1}\),
because its primes exceed \(m+1\), and
\(\binom{Dm+2}{m+1}<(eD)^{m+1}\). A bound for \(|b|\) on such a disc is at
least \(|b(0)|=(\sigma+1)_{D-1}>(Dm)^{D-1}\). So the hypothesis fails
wherever \((m+1)(1+\ln D)\le(D-1)\ln(Dm)\). By R3 this covers the orders up
to 36, 64, 99, 171 for \(D=24,40,60,100\), about \(1.5\,D\) to \(1.7\,D\).
At \(m=tD\) the condition reads \(t\,(1+\ln D)\le2\ln D+\ln t\) up to
terms of order \((\ln D)/D\). So for a fixed \(t<2\) no such criterion
applies at the order \(tD\) once \(D\) is large. The ratio tends to 2
slowly: it is about 1.82 at \(D=10^3\) and 1.91 at \(D=10^6\).

## The circles of two consecutive orders: every order from top degree sixty-three on

The repository owner proposed on 25 December 2026 to compare the radial
errors of the root circles of two consecutive orders, in place of bounding
each of them: the two errors have the same leading term, and it cancels in
the difference. The proposal had two forms. The first was for the orders
\(m\le CD\) with \(m\ge m_0(C)\), for a fixed \(C\), with error terms that
depend on \(C\). The second gave explicit estimates for \(D\ge10000\): the
logarithm of a determinant as a series in traces, a bound for the change of
the traces from one order to the next by a trace norm, and a constant for
each step. The owner asked for both to be checked, the trace norm and the
constants in particular. The second form needs no bound for \(m/D\): it
holds at every order \(m\ge4\). It is written out here with the tridiagonal
matrix of the lemma on the disc and with sharper constants. It gives every
real \(D\ge105\) at the orders \(m\ge4\), every real \(D\ge65\) at the
orders \(m\ge30\) and every real \(D\ge63\) at the orders \(m\ge200\). The
owner's constants for \(D\ge10000\) are compared after the proofs.

In this section \(n=2\), \(m\ge4\) is an integer and \(D\ge24\) is a real
number. The letters \(a\), \(e_1\), \(\varepsilon\), \(f\), \(r\), \(r'\),
\(\beta\), \(\gamma\), \(\omega\), \(\lambda\), \(\delta\), \(\nu\),
\(\tau\), \(\chi\), \(g\), \(U\) and \(X\) have the meaning given here in
this section only.

Let \(T_m\) be the matrix \(T\) of the lemma on the disc at the order
\(m\), with rows and columns \(0,\dots,m\), and put
\[
 A_m=1+\frac{T_m}{mD}.
\]
Since \(Q=Dm+2\), its diagonal entries are \(d_k=(2k-2)/(mD)\) for
\(0\le k\le m\), and its entries next to the diagonal are \(i\,b_k\) with
\[
 b_k=\frac{\sqrt{k\,(Dm+3-k)}}{mD}\qquad(1\le k\le m).
\]
By that lemma \(H_m(c)=\det(c-T_m)\). So, with \(z=1+c/(mD)\),
\[
 H_m(c)=(mD)^{m+1}\det(z-A_m),\qquad K_m=H_m(0)=(mD)^{m+1}\det(1-A_m). \tag{9}
\]
Since \(H_m=c\,P_m+K_m\) and \(P_m(0)=(m+1)(q)_m\ne0\), a number \(c\) is
a root of \(P_m\) exactly when \(c\ne0\) and
\(\det(z-A_m)=\det(1-A_m)\). With \(u=c/D\) as in the section on large top
degrees, \(z=1+u/m\).

For a complex square matrix \(Y\) let \(\|Y\|\) be its largest singular
value, \(\|Y\|_1\) the sum of its singular values, and \(\|Y\|_2^2\) the
sum of the squares of the absolute values of its entries. Three classical
facts are used. First, \(|\operatorname{tr}(YZ)|\le\|Y\|_1\,\|Z\|\): write
\(Y=\sum_j\sigma_j\,x_jy_j^{*}\) with the singular values \(\sigma_j\) and
unit vectors \(x_j\), \(y_j\); then
\(\operatorname{tr}(YZ)=\sum_j\sigma_j\,y_j^{*}Zx_j\). Second,
\(\|Y+Z\|_1\le\|Y\|_1+\|Z\|_1\): there is a matrix \(V\) with
\(\|V\|\le1\) and \(\operatorname{tr}((Y+Z)V)=\|Y+Z\|_1\), and the first
fact applies to \(\operatorname{tr}(YV)\) and \(\operatorname{tr}(ZV)\).
Third, the inequality of Schur: the sum of \(|\alpha|^2\) over the
eigenvalues \(\alpha\) of \(Y\), with multiplicity, is at most
\(\|Y\|_2^2\), because \(Y\) is unitarily similar to a triangular matrix
with the eigenvalues on its diagonal.

**Lemma (The size of the tridiagonal matrix of an order).**

Let \(m\ge4\) be an integer and \(D\ge24\) a real number. Put
\[
 a=\frac2D+\frac2{\sqrt D},\qquad e_1=\frac3D+\frac{2.81}{\sqrt D},\qquad
 \varepsilon=\frac{2\sqrt{D+\frac1{16}}}D,\qquad f=\frac{4D+3}{16D+1}.
\]

1. \(\|A_m\|\le a\).
2. Every eigenvalue \(\alpha\) of \(A_m\) satisfies \(|\alpha|\le\varepsilon\).
3. \(\|A_m\|_2^2\le(m+1)\bigl(\frac1D+\frac3{4D^2}\bigr)=(m+1)\,f\,\varepsilon^2\).
4. Let \(A_m\oplus0\) be the matrix \(A_m\) with a zero row and a zero
   column added at the index \(m+1\). Then
   \(\|A_{m+1}-(A_m\oplus0)\|_1\le e_1\).

*Proof.* 1. Write \(A_m=A'+iB\), where \(A'\) is diagonal and \(B\) is real
symmetric with zero diagonal and the entries \(b_k\) next to it. Then
\(|d_k|\le2/D\), so \(\|A'\|\le2/D\). The norm of a real symmetric matrix
is at most its largest row sum of absolute values, so
\(\|B\|\le2\max_kb_k\). The product \(k(Dm+3-k)\) increases with \(k\) for
\(k\le m\). So the largest entry is \(b_m=\sqrt{D-1+3/m}\,/D\le1/\sqrt D\).

2\. Let \(v\) be an eigenvector for \(\alpha\) with \(\sum_k|v_k|^2=1\), and
\(\mu=\sum_kk\,|v_k|^2\le m\). Then \(\alpha=1+\lambda/(mD)\) with the
eigenvalue \(\lambda\) of \(T_m\) for \(v\). The proof of the lemma on the
disc gives \(\operatorname{Re}\lambda=2\mu-Q\) and
\(|\operatorname{Im}\lambda|\le2\sqrt{\mu(Q-\mu)}\). So
\(\operatorname{Re}\alpha=(2\mu-2)/(mD)\), and
\[
 |\alpha|^2\le\frac{(2\mu-2)^2+4\mu\,(Dm+2-\mu)}{(mD)^2}=\frac{4+4\mu\,mD}{(mD)^2}
 \le\frac4D+\frac4{m^2D^2}\le\varepsilon^2 .
\]

3\. One has \(\|A_m\|_2^2=\sum_{k=0}^md_k^2+2\sum_{k=1}^mb_k^2\). Here
\(\sum_k(2k-2)^2=4+\frac23(m-1)m(2m-1)\) and
\(2\sum_kk\,(Dm+3-k)=(Dm+3)\,m(m+1)-\frac13m(m+1)(2m+1)\). The sum of the
two is \(Dm^2(m+1)+\frac23(m+1)(m^2-m+6)\). So
\[
 \|A_m\|_2^2=(m+1)\Bigl(\frac1D+\frac2{3D^2}\Bigl(1-\frac1m+\frac6{m^2}\Bigr)\Bigr).
\]
The inner bracket is at most \(\frac98\), because
\(m^2+8m-48=(m+12)(m-4)\ge0\). And \(f\,\varepsilon^2=(4D+3)/(4D^2)\).

4\. Put \(E=A_{m+1}-(A_m\oplus0)=E'+iE''\) with \(E'\) diagonal and \(E''\)
real symmetric with zero diagonal. The diagonal entries of \(E'\) are
\(-(2k-2)/(m(m+1)D)\) for \(0\le k\le m\) and \(2m/((m+1)D)\) at
\(k=m+1\). So
\[
 \|E'\|_1=\frac{2+m(m-1)+2m^2}{m(m+1)D}=\frac{3m^2-m+2}{m(m+1)D}\le\frac3D .
\]
The entries of \(E''\) next to the diagonal are
\(e_k=b_k^{(m+1)}-b_k^{(m)}\) for \(1\le k\le m\), where the upper index is
the order, and
\(e_{m+1}=b_{m+1}^{(m+1)}=\sqrt{D-1+3/(m+1)}\,/D\le1/\sqrt D\). The matrix
\(E''\) is the sum over \(k\) of the matrices with the two entries \(e_k\)
and zeros elsewhere, and such a matrix has the nonzero singular values
\(|e_k|\), \(|e_k|\). So \(\|E''\|_1\le2\sum_k|e_k|\). For \(1\le k\le m\)
and real \(x\) in \([m,m+1]\) put \(g_k(x)=\sqrt{k(Dx+3-k)}/(xD)\) and
\(v=Dx\). Then
\[
 -g_k'(x)=\frac{\sqrt k\,(v/2+3-k)}{x^2D\sqrt{v+3-k}}
 =\frac{\sqrt k}{2x^{3/2}\sqrt D}\cdot\frac{v+6-2k}{\sqrt v\,\sqrt{v+3-k}} .
\]
The last fraction is positive. For \(k\ge3\) it is at most 1, because then
\(v+6-2k\le v+3-k\le v\). For \(k=1\) it is \((v+4)/\sqrt{v(v+2)}\le1+4/v\),
and for \(k=2\) it is \((v+2)/\sqrt{v(v+1)}\le1+2/v\). Since \(x\ge m\) and
\(v\ge Dm\),
\[
 \sum_{k=1}^m|e_k|\le\frac1{2m^{3/2}\sqrt D}\Bigl(\sum_{k=1}^m\sqrt k+\frac{4+2\sqrt2}{Dm}\Bigr)
 \le\frac1{\sqrt D}\Bigl(\frac13+\frac1{4m}+\frac{3.42}{Dm^{5/2}}\Bigr)\le\frac{0.4003}{\sqrt D}.
\]
Here \(\sum_{k=1}^m\sqrt k\le\frac23m^{3/2}+\frac12\sqrt m\): the square
root is concave, so its integral over \([k-1,k]\) is at least
\(\frac12(\sqrt{k-1}+\sqrt k)\). The last step uses \(m\ge4\) and
\(D\ge24\). Hence \(\|E\|_1\le3/D+2\,(0.4003+1)/\sqrt D\le e_1\).
\(\square\)

Let \(\alpha_0,\dots,\alpha_m\) be the eigenvalues of \(A_m\) with
multiplicity. For \(|s|\,\varepsilon<1\) put
\[
 L_m(s)=\frac1{m+1}\sum_j\log(1-s\,\alpha_j)=\sum_{k\ge1}\ell_k\,s^k,\qquad
 \ell_k=\ell_k(m)=-\frac{\operatorname{tr}(A_m^k)}{k\,(m+1)},
\]
with the principal logarithm. Then
\(|\det(1-sA_m)|=\exp\bigl((m+1)\operatorname{Re}L_m(s)\bigr)\).

**Lemma (The coefficients of the logarithm of the determinant).**

Let \(m\ge4\) be an integer and \(D\ge24\) a real number. The numbers
\(\ell_k(m)\) are real, and:

1. \(\ell_1=-\frac1D+\frac2{mD}\) and
   \(\ell_2=\frac1{2D}-\frac{(m-1)(m-2)}{m^2D^2}\).
2. \(|\ell_k|\le f\,\varepsilon^k/k\) for \(k\ge2\).
3. \(\ell_1(m+1)-\ell_1(m)=-\frac2{m(m+1)D}\),
   \(|\ell_2(m+1)-\ell_2(m)|\le\frac3{m^2D^2}\), and for \(k\ge3\)
   \[
    |\ell_k(m+1)-\ell_k(m)|\le\frac1{m+2}\Bigl(e_1a^{k-1}+\frac{f\,\varepsilon^k}k\Bigr).
   \]

*Proof.* Conjugation by the diagonal matrix with the entries \(i^k\) turns
\(A_m\) into a real matrix. So the traces are real.

1\. \(\operatorname{tr}A_m=\sum_kd_k=(m+1)(m-2)/(mD)\). The diagonal entries
of \(A_m^2\) are \(d_k^2-b_k^2-b_{k+1}^2\), with \(b_0=b_{m+1}=0\). With the
two sums of the last proof,
\[
 (mD)^2\operatorname{tr}A_m^2=4+\tfrac23(m-1)m(2m-1)-(Dm+3)\,m(m+1)+\tfrac13m(m+1)(2m+1)
 =(m+1)\bigl(2(m-1)(m-2)-Dm^2\bigr).
\]

2\. By the inequality of Schur and parts 2 and 3 of the last lemma,
\(|\operatorname{tr}A_m^k|\le\sum_j|\alpha_j|^k\le\varepsilon^{k-2}\,\|A_m\|_2^2\le(m+1)\,f\,\varepsilon^k\).

3\. The first formula follows from part 1. Also by part 1,
\(\ell_2(m+1)-\ell_2(m)=-(m-1)(3m+2)/(m^2(m+1)^2D^2)\), and
\((m-1)(3m+2)\le3(m+1)^2\). For \(k\ge3\) put \(Y=A_{m+1}\) and
\(Z=A_m\oplus0\). Then \(\operatorname{tr}Z^k=\operatorname{tr}A_m^k\), and
\(\|Y\|\le a\), \(\|Z\|\le a\) by the last lemma at the orders \(m+1\) and
\(m\). Now
\[
 \operatorname{tr}Y^k-\operatorname{tr}Z^k=\sum_{j=0}^{k-1}\operatorname{tr}\bigl(Y^j\,(Y-Z)\,Z^{k-1-j}\bigr),
\]
and by the first fact each term is at most
\(\|Y-Z\|_1\,a^{k-1}\le e_1a^{k-1}\) in absolute value. Finally
\[
 \ell_k(m+1)-\ell_k(m)=-\frac{\operatorname{tr}Y^k-\operatorname{tr}Z^k}{k\,(m+2)}-\frac{\ell_k(m)}{m+2},
\]
and part 2 bounds the last term. \(\square\)

The estimate of part 3 is the one the owner called the trace-difference
estimate. It gives a difference of the order \(1/m\) at every order,
whatever \(m/D\) is. This is what makes the comparison of two orders
uniform in the order.

*The constants.* For \(0\le x<1\) put
\[
 U_1(x)=\sum_{k\ge3}x^k=\frac{x^3}{1-x},\qquad
 U_2(x)=\sum_{k\ge3}k\,x^k=\frac{x^3(3-2x)}{(1-x)^2},\qquad
 U_3(x)=\sum_{k\ge3}k^2x^k=\frac{x^3(9-11x+4x^2)}{(1-x)^3},
\]
and for a real number \(\rho\ge1\) with \(\varepsilon\rho<1\)
\[
 \lambda_2=\frac2{mD}+\frac4{D^2}+f\,U_2(\varepsilon),\qquad
 \lambda_1(\rho)=\frac2{mD}+\frac{2\rho}{D^2}+\frac{f\,U_1(\varepsilon\rho)}\rho,\qquad
 \tau(\rho)=\frac{(1+\rho)^2/(2D)+2\lambda_2}{1-\rho\,\lambda_1(\rho)} .
\]
Let \(r_0=1/(1-2\varepsilon)\), let
\(r_{i+1}=\min\bigl(r_i,e^{\tau(r_i)}\bigr)\) for \(i=0,1,2,3\), and
\(r=r_4\). Put
\[
 \beta=\frac{r^2/(2D)+r\lambda_2/2}{1-r\lambda_1(r)},\qquad\gamma=2\beta r^2,\qquad
 \omega=\frac12+\beta r,\qquad r'=\Bigl(\frac1r-\frac{1+r}{m+1}\Bigr)^{-1},
\]
\[
 \delta_2=\frac2{m(m+1)D}+\frac{12}{m^2D^2}+\frac1{m+2}\Bigl(\frac{e_1U_3(a)}a+f\,U_2(\varepsilon)\Bigr),\qquad
 \delta_1=\frac2{m(m+1)D}+\frac{6r}{m^2D^2}+\frac1{m+2}\Bigl(\frac{e_1U_2(ar)}{ar}+\frac{f\,U_1(\varepsilon r)}r\Bigr),
\]
\[
 \nu_1=\frac2{(m+1)D}+\frac2{D^2}+f\,U_1(\varepsilon),\qquad
 \nu_2=\frac{4r'^2}{(m+1)D}+\frac{6r'^3}{D^2}+f\,r'\bigl(U_2(\varepsilon r')+U_1(\varepsilon r')\bigr),
\]
\[
 \chi=\frac{r\,\delta_2}2+r\,\beta\,\delta_1+\frac1{m+1}\Bigl(\frac{r'^3}D+\nu_1\omega+\nu_2\Bigr),\qquad
 X=X(D,m)=\frac{2(m+1)^2}m\,\chi\,r^2+\Bigl(3+\frac1m\Bigr)\gamma .
\]
These numbers are defined when
\[
 \varepsilon<\tfrac13,\qquad r_0\,\lambda_1(r_0)<1,\qquad a\,r<1,\qquad
 \frac{1+r}{m+1}<\frac1r,\qquad\varepsilon\,r'<1. \tag{10}
\]
The first condition is \(\varepsilon r_0<1\). The function \(\lambda_1\)
increases and \(r_i\le r_0\), so (10) gives \(r_i\lambda_1(r_i)<1\) for
every \(i\).

**Lemma (The roots of a moment polynomial in the variable z).**

Let \(m\ge4\) be an integer and \(D\ge24\) a real number with (10). Let
\(c\) be a complex root of \(P_m\), \(z=1+c/(mD)\) and \(t=\log|z|\). Then:

1. \(1/r\le|z|\le r\), and
   \(t=\operatorname{Re}\bigl(L_m(1)-L_m(1/z)\bigr)\).
2. \(|t|\le\beta\,|z-1|^2\).
3. \(|e^{2t}-1|\le\gamma\,|z-1|^2\) and
   \(|\operatorname{Re}(z-1)|\le\omega\,|z-1|^2\).

*Proof.* By (9), \(\prod_j|z-\alpha_j|=\prod_j|1-\alpha_j|\), and
\(|\alpha_j|\le\varepsilon\). If \(|z|>1+2\varepsilon\), every factor on
the left exceeds \(1+\varepsilon\ge|1-\alpha_j|\). If
\(|z|<1-2\varepsilon\), every factor on the left is below
\(1-\varepsilon\le|1-\alpha_j|\). Both are impossible. So
\(1/r_0=1-2\varepsilon\le|z|\le1+2\varepsilon\le r_0\).

Let \(\rho\ge1\) be a number with \(\varepsilon\rho<1\),
\(\rho\,\lambda_1(\rho)<1\) and \(1/\rho\le|z|\le\rho\). Put \(w=1/z\).
Then \(|w\,\alpha_j|<1\), and (9) reads
\(|z|^{m+1}\,|\det(1-wA_m)|=|\det(1-A_m)|\), that is
\[
 t=\operatorname{Re}\bigl(L_m(1)-L_m(w)\bigr). \tag{11}
\]
Write \(z=e^{t+i\varphi}\) and \(L_m=L^0+\tilde L\) with
\(L^0(s)=(-s+\frac12s^2)/D\) and \(\tilde L(s)=\sum_k\tilde\ell_ks^k\). By
the lemma on the coefficients, \(\tilde\ell_1=2/(mD)\),
\(|\tilde\ell_2|\le1/D^2\), and \(|\tilde\ell_k|=|\ell_k|\le f\varepsilon^k/k\)
for \(k\ge3\). So
\[
 \sum_kk^2\,|\tilde\ell_k|\le\lambda_2,\qquad\sum_kk\,|\tilde\ell_k|\,\rho^{k-1}\le\lambda_1(\rho).
\]
One has \(L^0(1)-L^0(w)=-(1-w)^2/(2D)\) and \(|1-w|=|z-1|/|z|\). As in the
proof of the lemma on the circle,
\[
 \operatorname{Re}\bigl(\tilde L(1)-\tilde L(w)\bigr)
 =\sum_k\tilde\ell_k\,(1-\cos k\varphi)+\sum_k\tilde\ell_k\cos k\varphi\,(1-e^{-kt}),
\]
with \(1-\cos k\varphi\le k^2(1-\cos\varphi)\) and
\(|1-e^{-kt}|\le k\,|t|\,e^{k|t|}\le k\,|t|\,\rho^k\). Hence
\[
 |t|\le\frac{|z-1|^2}{2D\,|z|^2}+\lambda_2\,(1-\cos\varphi)+\rho\,\lambda_1(\rho)\,|t| . \tag{12}
\]
With \(|z-1|/|z|=|1-w|\le1+\rho\) and \(1-\cos\varphi\le2\) this gives
\(|t|\le\tau(\rho)\), so \(e^{-\tau(\rho)}\le|z|\le e^{\tau(\rho)}\). So
the number \(\min(\rho,e^{\tau(\rho)})\) has the three properties of
\(\rho\) again. By (10) the number \(r_0\) has them. Hence so do
\(r_1,\dots,r_4=r\). This is part 1, with (11).

For part 2 use (12) with \(\rho=r\), \(|z|^{-2}\le r^2\) and
\[
 |z-1|^2=(e^t-1)^2+2e^t(1-\cos\varphi)\ge2e^t(1-\cos\varphi),
\]
which gives \(1-\cos\varphi\le\frac r2|z-1|^2\). For part 3,
\(|e^{2t}-1|\le2|t|\max(1,e^{2t})\le2\beta r^2|z-1|^2\). And
\(\operatorname{Re}(z-1)=(e^t-1)-e^t(1-\cos\varphi)\), where
\(|e^t-1|\le|t|\max(1,e^t)\le\beta r\,|z-1|^2\) and
\(e^t(1-\cos\varphi)\le\frac12|z-1|^2\). \(\square\)

**Lemma (Two consecutive orders at one root).**

Let \(m\ge4\) be an integer and \(D\ge24\) a real number with (10). Let
\(c\) be a complex root of \(P_m\), \(z=1+c/(mD)\), \(t=\log|z|\) and
\(z'=1+c/((m+1)D)\). Then \(1/r'\le|z'|\le r\) and
\[
 \Bigl|\operatorname{Re}\bigl(L_{m+1}(1)-L_{m+1}(1/z')\bigr)-t\Bigr|\le\chi\,|z-1|^2 .
\]

*Proof.* Since \(z'-1=\frac m{m+1}(z-1)\), the point
\(z'=z-(z-1)/(m+1)\) lies on the segment from 1 to \(z\). So
\(|z'|\le\max(1,|z|)\le r\). Every point \(\zeta\) of the segment from
\(z'\) to \(z\) satisfies \(|\zeta-1|\le|z-1|\) and
\[
 |\zeta|\ge|z|-\frac{|z-1|}{m+1}\ge\frac1r-\frac{1+r}{m+1}=\frac1{r'} .
\]
For \(j=m\) and \(j=m+1\) put \(F_j(\zeta)=L_j(1)-L_j(1/\zeta)\) for
\(|\zeta|\ge1/r'\). The series converge because \(\varepsilon r'<1\); the
lemma on the size applies at both orders. By (11),
\(t=\operatorname{Re}F_m(z)\). So the number to bound is the real part of
\(\bigl(F_{m+1}(z)-F_m(z)\bigr)+\bigl(F_{m+1}(z')-F_{m+1}(z)\bigr)\).

*The change of the order.* Put \(g_k=\ell_k(m+1)-\ell_k(m)\) and \(w=1/z\).
The part \(L^0\) is the same at both orders, so
\(F_{m+1}(z)-F_m(z)=\sum_kg_k\,(1-w^k)\). By part 3 of the lemma on the
coefficients \(\sum_kk^2|g_k|\le\delta_2\) and
\(\sum_kk\,|g_k|\,r^{k-1}\le\delta_1\); the series converge because
\(a\,r<1\). As for (12), and with parts 1 and 2 of the last lemma,
\[
 \bigl|\operatorname{Re}\bigl(F_{m+1}(z)-F_m(z)\bigr)\bigr|\le\delta_2\,(1-\cos\varphi)+r\,\delta_1\,|t|
 \le\Bigl(\frac{r\,\delta_2}2+r\,\beta\,\delta_1\Bigr)|z-1|^2 .
\]

*The change of the point.* Write \(F_{m+1}=F^0+\tilde F\) with
\(F^0(\zeta)=-(1-1/\zeta)^2/(2D)\) and
\(\tilde F(\zeta)=\tilde L(1)-\tilde L(1/\zeta)\), where
\(\tilde L=\sum_k\tilde\ell_ks^k\) now belongs to the order \(m+1\):
\(\tilde\ell_1=2/((m+1)D)\), \(|\tilde\ell_2|\le1/D^2\) and
\(|\tilde\ell_k|\le f\varepsilon^k/k\) for \(k\ge3\). Let \(\zeta\) be on
the segment from \(z'\) to \(z\).

- \(F^{0\prime}(\zeta)=-(\zeta-1)/(D\zeta^3)\), so
  \(|F^{0\prime}(\zeta)|\le r'^3\,|z-1|/D\).
- \(\tilde F'(\zeta)=\sum_kk\,\tilde\ell_k\,\zeta^{-k-1}\). The number
  \(\tilde F'(1)=\sum_kk\,\tilde\ell_k\) is real, and
  \(|\tilde F'(1)|\le\nu_1\).
- Put \(\xi=1/\zeta\). Then \(|\xi|\le r'\),
  \(|\xi-1|=|\zeta-1|/|\zeta|\le r'\,|z-1|\) and
  \(|\xi^{k+1}-1|\le(k+1)\,r'^k\,|\xi-1|\). So
  \(|\tilde F'(\zeta)-\tilde F'(1)|\le|z-1|\sum_kk(k+1)\,|\tilde\ell_k|\,r'^{k+1}\le\nu_2\,|z-1|\).

Integrate \(F_{m+1}'\) along the segment from \(z\) to \(z'\), where
\(z'-z=-(z-1)/(m+1)\). The real number \(\tilde F'(1)\) multiplies
\(\operatorname{Re}(z'-z)\). So
\[
 \bigl|\operatorname{Re}\bigl(F_{m+1}(z')-F_{m+1}(z)\bigr)\bigr|
 \le\frac{|z-1|}{m+1}\cdot\frac{r'^3\,|z-1|}D+\frac{\nu_1\,|\operatorname{Re}(z-1)|}{m+1}+\frac{|z-1|}{m+1}\cdot\nu_2\,|z-1| ,
\]
and by part 3 of the last lemma this is at most
\((r'^3/D+\nu_1\omega+\nu_2)\,|z-1|^2/(m+1)\). \(\square\)

**Theorem (Consecutive moment polynomials when the number X is below one).**

Let \(n=2\), let \(m\ge4\) be an integer and \(D\ge24\) a real number with
(10) and \(X(D,m)<1\). Then \(P_m\) and \(P_{m+1}\) have no common complex
root.

*Proof.* Let \(c\) be a common root and \(u=c/D\). Then \(u\ne0\), because
\(P_m(0)\ne0\). Let \(z\), \(z'\) and \(t\) be as in the last lemma. Put \(t'=\log|z'|\). Since \(c\) is a root of
\(P_{m+1}\) and \(z'=1+c/((m+1)D)\), the identity (9) at the order \(m+1\)
gives \(|z'|^{m+2}\,|\det(1-A_{m+1}/z')|=|\det(1-A_{m+1})|\). The
eigenvalues of \(A_{m+1}\) are at most \(\varepsilon\) in absolute value
and \(\varepsilon/|z'|\le\varepsilon r'<1\). So
\(t'=\operatorname{Re}\bigl(L_{m+1}(1)-L_{m+1}(1/z')\bigr)\), and the last
lemma gives \(|t'-t|\le\chi\,|z-1|^2\).

Put \(C_k=|u+k|^2-k^2=|u|^2+2k\operatorname{Re}u\), as in the theorem on a
large real top degree. Then \(C_m=m^2(e^{2t}-1)\),
\(C_{m+1}=(m+1)^2(e^{2t'}-1)\) and
\[
 2\operatorname{Re}u=C_{m+1}-C_m=(m+1)^2\bigl(e^{2t'}-e^{2t}\bigr)+(2m+1)\bigl(e^{2t}-1\bigr).
\]
Since \(|z|\le r\) and \(|z'|\le r\), one has
\(|e^{2t'}-e^{2t}|\le2r^2|t'-t|\). With \(|z-1|=|u|/m\) and part 3 of the
lemma on the roots,
\[
 |2\operatorname{Re}u|\le\bigl(2(m+1)^2\chi\,r^2+(2m+1)\,\gamma\bigr)\frac{|u|^2}{m^2}.
\]
On the other hand \(2m\operatorname{Re}u=C_m-|u|^2\le-(1-\gamma)|u|^2\), so
\(|2\operatorname{Re}u|\ge(1-\gamma)|u|^2/m\). Dividing by \(|u|^2/m\)
gives \(1-\gamma\le2(m+1)^2\chi r^2/m+(2+1/m)\gamma\), that is \(X\ge1\).
\(\square\)

**Proposition (The number X at three pairs).**

1. If (10) holds at a pair \((D_0,m_0)\) with \(D_0\ge24\) and
   \(m_0\ge4\), then it holds at every pair \((D,m)\) with a real
   \(D\ge D_0\) and an integer \(m\ge m_0\), and \(X(D,m)\le X(D_0,m_0)\).
2. At the pairs \((105,4)\), \((65,30)\) and \((63,200)\) the conditions
   (10) hold, and \(X(105,4)<0.995\), \(X(65,30)<0.98\) and
   \(X(63,200)<0.989\).

*Proof.* 1. The numbers \(a\), \(e_1\), \(\varepsilon\) and
\(f=\frac14+\frac{11}{4(16D+1)}\) decrease as \(D\) grows. The functions
\(U_i\) are power series with nonnegative coefficients, and so are
\(U_1(\varepsilon\rho)/\rho\), \(U_3(a)/a\) and \(U_2(ar)/(ar)\) in their
arguments. So \(\lambda_2\) and \(\lambda_1(\rho)\) do not increase when
\(D\) or \(m\) grows, and \(\lambda_1(\rho)\) and \(\tau(\rho)\) increase
with \(\rho\). By induction on \(i\) the numbers \(r_i\) do not increase
when \(D\) or \(m\) grows. Each condition of (10) is an upper bound for a
number that does not increase, given the conditions before it, so (10)
holds at the larger pair, and \(\beta\) and \(r'\) are defined there. Then
\(\beta\), \(\gamma\), \(\omega\), \(r'\), \(\nu_1\) and \(\nu_2\) do not
increase either. In
\[
 X=\frac{(m+1)^2}m\bigl(r\,\delta_2+2r\beta\,\delta_1\bigr)r^2
 +\frac{2(m+1)}m\Bigl(\frac{r'^3}D+\nu_1\omega+\nu_2\Bigr)r^2+\Bigl(3+\frac1m\Bigr)\gamma
\]
the order enters the first term, apart from \(r\) and \(\beta\), through
the factors \((m+1)/m^2\), \((m+1)^2/m^3\) and \((m+1)^2/(m(m+2))\), which
decrease, and the other two terms through \((m+1)/m\), \(1/m\), \(r'\),
\(\nu_1\) and \(\nu_2\). So \(X\) does not increase when \(D\) or \(m\)
grows.

2\. As long as the conditions (10) hold, each of the numbers \(r_0\),
\(\lambda_2\), \(\lambda_1(r_i)\), \(\tau(r_i)\), \(r_{i+1}\), \(\beta\),
\(\gamma\), \(\omega\), \(r'\), \(\delta_2\), \(\delta_1\), \(\nu_1\),
\(\nu_2\), \(\chi\) and \(X\) is a non-decreasing function of \(a\),
\(e_1\), \(\varepsilon\) and of the numbers before it. If (10) holds with
upper bounds in the places of these numbers, it holds for the numbers
themselves. Part S4 of the computation evaluates the chain at the three
pairs in exact rational arithmetic. It starts from rational upper bounds
for \(a\), \(e_1\) and \(\varepsilon\), which come from rational bounds for
the two square roots, and \(f\) is exact. For a rational \(0\le x<1\) it
uses \(e^x\le\sum_{j\le24}x^j/j!+x^{25}/(25!\,(1-x))\). It rounds every
intermediate result up to 30 decimals. The conditions (10) hold for the
upper bounds, and the results are upper bounds for \(X\):
\[
 X(105,4)\le0.994520,\qquad X(65,30)\le0.979960,\qquad X(63,200)\le0.988800 .
\]
The values in floating point with 38 digits, rounded up to three decimals,
are:

| \(D\) | \(m\) | \(a\) | \(e_1\) | \(\varepsilon\) | \(f\) | \(r\) | \(\beta D\) | \(\gamma D\) | \(\omega\) | \(r'\) | \(\chi Dm\) | \(X\) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 105 | 4 | 0.215 | 0.303 | 0.196 | 0.252 | 1.047 | 1.254 | 2.748 | 0.513 | 1.832 | 27.893 | 0.995 |
| 65 | 30 | 0.279 | 0.395 | 0.249 | 0.253 | 1.075 | 1.254 | 2.896 | 0.521 | 1.158 | 22.273 | 0.980 |
| 63 | 200 | 0.284 | 0.402 | 0.253 | 0.253 | 1.076 | 1.241 | 2.872 | 0.522 | 1.089 | 22.947 | 0.989 |

\(\square\)

By S4 the three pairs are, in floating point, the least integers \(D\) with
(10) and \(X<1\) at the orders 4, 30 and 200. So the margins are small:
0.6, 2.1 and 1.2 per cent.

**Corollary (Every order for every top degree from sixty-three on in two variables).**

Let \(n=2\).

1. The polynomials \(P_m\) and \(P_{m+1}\) have no common complex root for
   every real \(D\ge105\) and every order \(m\ge4\), for every real
   \(D\ge65\) and every order \(m\ge1\), and for every real \(D\ge63\) and
   every order \(m\ge200\).
2. For every integer \(D\ge63\), every order \(m\ge1\) and every
   \(c\in K\), the moments \(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) of
   \(f=(x+y)^D+c\,x(x+y)^{D-2}\) are not both zero.

*Proof.* 1. By the theorem and the proposition this holds for \(D\ge105\)
and \(m\ge4\), for \(D\ge65\) and \(m\ge30\), and for \(D\ge63\) and
\(m\ge200\). For \(D\ge65\) and \(m\le30\) it is the corollary on the
orders up to thirty.

2\. For \(m\ge200\) part 1 shows that \(P_m\) and \(P_{m+1}\) have no
common factor of positive degree, and the lemma of the earlier note on the
moment polynomials gives the statement. For \(m\le200\) it is the corollary
on the orders up to two hundred. \(\square\)

With the earlier corollaries, the target in two variables now holds at
every order for the integers \(2\le D\le23\) and \(D\ge63\). For
\(24\le D\le62\) it holds at every order below \(16D\), and at every order
\(m\ge16D\) at which \(b\) and \(\tilde\gamma\) are coprime. The section on
the chord settles \(24\le D\le62\).

What the corollary rests on. The theorem and part 1 of the proposition use
no computation and no primes. Part 2 of the proposition rests on the exact
evaluation of S4. Part 2 of the corollary uses the bound at \((63,200)\)
and, for the orders up to 200, the computation P4. The statement for real
\(D\ge65\) uses the bound at \((65,30)\) and, for the orders up to 30, the
resultants of O2. For real \(D\ge512\) no computation beyond the bound at
\((105,4)\) is needed: the orders \(m\le3\) are covered by the theorem on a
large real top degree, since \(128\cdot4=512\).

*The owner's first form.* If \(m\le CD\) and \(m\ge\max(200,63\,C)\), then
\(D\ge63\) and \(m\ge200\). So the statement of the first form holds for
real \(D\) with \(m_0(C)=\max(200,63\,C)\), and \(m_0(5)=315\). For an
integer \(D\) nothing is left below \(16D\): every order \(m<16D\) is
settled for every integer \(D\ge2\), by this corollary for \(D\ge63\), by
the corollary for \(24\le D\le100\), and by the corollaries for \(D\le23\). The first
form rested on an expansion of \((m+1)L_m(s)\) with the main term
\(\frac mD(-s+\frac12s^2)\) and an error bounded in terms of \(C\) and
\(1/m\). Its outline was read and no error was found, but its error terms
were not made explicit, because the theorem covers its range. The terms of
degree one and two of that expansion are part 1 of the lemma on the
coefficients.

*The owner's constants for \(D\ge10000\).* They use \(3/\sqrt D\) as a
bound for \(\|A_m\|\), which holds by part 1 of the first lemma, the bound
\(|\ell_k|\le(3/\sqrt D)^k/k\), which follows from
\(|\operatorname{tr}A_m^k|\le(m+1)\|A_m\|^k\), and \(|\ell_1|\le1/D\). The
three weighted sums stated, \(\sum k^2|\ell_k|\le21/D\),
\(\sum k|\ell_k|2^k\le42/D\) and \(\sum k^2|\ell_k|2^k\le85/D\), follow:
the geometric series give at most \(19.9/D\), \(40.3/D\) and \(81.1/D\).
For the difference \(L_{m+1}-L_m\) the owner stated \(151/(Dm)\) and
\(302/(Dm)\) for the first two sums, by a trace-difference estimate that
was not written out. With part 3 of the lemma on the coefficients, in the
form \(|g_k|\le(e_1(3/\sqrt D)^{k-1}+(3/\sqrt D)^k/k)/(m+2)\) for
\(k\ge2\), the two sums are at most \(56/(Dm)\) and \(114/(Dm)\). So the
stated bounds hold. The further constants 84, 22, 23, 80, 42, 254, 296, 376
and 1300 were each derived again by hand from these, by the steps of the
proofs above. Inside the sums \(2^k\) takes the places of \(r^k\) and
\(r'^k\). Outside the sums the factors \(r\) and \(r^2\) are bounded with
\(|t|\le84/D\), so by \(e^{0.0084}\) and its square; with 2 in their
places the step for the constant 23 would give 176. Each constant holds:
for example \(254=2\,(85+42)\) is the bound \(\nu_2\) with \(r'=2\),
\(296=254+42\), \(376=80+296\), and the last step gives at most
\(1247\,|u|^2/(Dm)\) for \(m\ge4\). So the owner's estimates prove the
statement for every real \(D\ge10000\) at every order \(m\ge4\). The
constants of this section are smaller because the first two coefficients
are exact, and because the bound of part 2 of the lemma on the coefficients
has the factor \(f\), about \(\frac14\), and \(\varepsilon\) in the place
of the norm.

*How far the bounds are from the values.* In parts S2 and S3 of the
computation, in floating point: at 25 pairs \((D,m)\) the norm of \(A_m\),
the trace norm of part 4 and the largest \(|\alpha|\) are at most 0.908,
0.833 and 0.936 of their bounds, the coefficients \(|\ell_k|\) with
\(3\le k\le24\) at most 0.492 of the bound of part 2, and the differences
\(|\ell_k(m+1)-\ell_k(m)|\) at most 0.007 of the bound of part 3. At the
roots of \(P_m\) at 20 pairs with \(D\ge64\) the constants \(\beta\),
\(\gamma\), \(\omega\) and \(\chi\) are attained up to the factors 0.823,
0.819, 1.000 and 0.286, and the number
\(V=(m+1)^2(e^{2t^*}-1)-m^2(e^{2t}-1)\), with
\(t^*=\operatorname{Re}(L_{m+1}(1)-L_{m+1}(1/z'))\), is at most 0.078 of
\(|2\operatorname{Re}u|\). A common root would have \(V=2\operatorname{Re}u\).
The same ratio is at most 0.158 for \(D=24\) at \(m=4,60,120\) and 0.345
for \(D=10\), \(m=60\), and it is 1.297 for \(D=4\) and 3.121 for \(D=3\)
at \(m=60\). So for \(D=3\) and \(D=4\) a comparison of this kind at each
root of \(P_m\) fails at the order 60, and it cannot give all orders
there. The second reading found the ratio above 1 for \(D=4\) from about
\(m=20\) on, 0.827 for \(D=5\) at \(m=60\) and 129 for \(D=2\) at
\(m=60\); these values are not in the script. By S4 the least integer
\(D\) with (10) and \(X(D,m)<1\) is 105, 89, 74, 65, 63 for
\(m=4,5,8,30,200\), and 63 for \(m=16D\), in floating point.

The largest loss is in part 3 of the lemma on the coefficients. The trace
norm bounds the change of \(\operatorname{tr}A_m^k\) from one order to the
next, but not the change of \(\operatorname{tr}A_m^k/(m+1)\), which is much
smaller: in the bound the new row and the rescaling of the old entries
count separately, and in the trace they nearly cancel. A scratch run, not
in the script, put the coefficients \(\ell_k\) with \(k\le60\) at \(m=120\)
and their differences, computed in floating point, in the places of the
bounds of parts 2 and 3. A chain of the same form, started from the radius
1.6, which no lemma gives, cut off at \(k=60\) and with the factors that
depend on \(m\) at their limits, then gave \(X=0.13\), \(0.22\), \(0.33\),
\(0.62\) at \(D=70,50,40,30\) and \(X=1.16\) at \(D=24\); the part of \(X\)
that comes from the differences was below 0.003. So a version
of the theorem with exact traces may reach about \(D=30\), and for
\(D=24\) it would need a sharper bound for the radius \(r\) as well. This
is an estimate from one order, and nothing of it is proved.

A second scratch run left out the parts of \(\delta_1\) and \(\delta_2\)
with \(k\ge3\), which nothing justifies. It shows what a bound of the order
\(1/m^2\) for the differences could give at best with the rest of the chain
unchanged: \(X<1\) from \(D=42\) on at the orders \(m\ge30\), from \(D=55\)
on at \(m\ge8\) and from \(D=93\) on at \(m\ge4\). At \((64,200)\) these
parts contribute 0.685 to \(X=0.954\). For \(D\le40\) the conditions (10)
fail at every order: \(r_0\lambda_1(r_0)\ge1\) at \(D=40\), and
\(\varepsilon\ge\frac13\) for \(D\le36\). So below about 41 the first
annulus for \(|z|\) must be improved as well. The eigenvalues of \(A_m\)
lie in the strip \(-2/(mD)\le\operatorname{Re}\alpha\le2/D\), which the
disc of radius \(\varepsilon\) does not use. Four predictions were written
to a file before this run. Two held: a threshold between 34 and 42 at
\(m=200\), and the same within 1 at \(m=16D\). One was wrong: between 45
and 60 at \(m=4\). One was not decided, because the chain does not apply at
\(D=24\). The next section makes changes of these three kinds, by another
route.

## The chord between two consecutive orders: the top degrees from 24 to 99

The repository owner passed on, on 25 December 2026, a proposal of another
agent for the top degrees \(24\le D\le99\) at the orders \(m\ge200\). It
changes the argument of the last section in three places. The coefficients
\(\ell_k(m)\) with \(k\le16\) are computed exactly: the trace of the
\(k\)-th power of the matrix \(mD\,A_m\) is a polynomial in \(m\),
so \(\ell_k(m)\) is a polynomial in \(1/m\), and for \(m\ge200\) it is
bounded by the absolute values of its coefficients. The first annulus for
\(|z|\) comes from the theorem of Rouché with these bounds. And the two
orders are compared through the derivative of one function along the chord
from \(z'\) to \(z\), which has a sign, in place of absolute values. The
proposal gave eight sums for \(D=24\) and for the group \(25\le D\le99\),
and it asked for them to be computed again. Each step was checked and is
written out here, and part T of the computation computes the sums with code
written for it. The certificate below takes each \(D\) by itself.

In this section \(n=2\). The matrix \(A_m\), the series
\(L_m(s)=\sum_k\ell_k(m)s^k\) and the numbers \(a\), \(e_1\),
\(\varepsilon\), \(f\) are those of the last section. The letters \(W\),
\(q\), \(\lambda\), \(d\), \(w\), \(p\), \(g\), \(m_0\), \(\varrho\),
\(\varrho_*\), \(R\), \(h\), \(\mu\), \(\eta\), \(s_i\), \(\sigma\),
\(\kappa\), \(v_i\), \(G\), \(\zeta\), \(x\), \(\psi\) and \(C_k\) have
the meaning given here in this section only.

For a real \(D\ge24\) and an integer \(m\ge1\) let \(W_m=mD\,A_m=T_m+mD\).
It is tridiagonal with rows and columns \(0,\dots,m\). Its diagonal entries
are \(2j-2\), and the product of its two entries between the indices
\(j-1\) and \(j\) is \(-j\,(Dm+3-j)\). So \(W_m\) has the characteristic
polynomial, and the traces of powers, of the matrix with the same diagonal,
the entries 1 above it and the entries \(-j\,(Dm+3-j)\) below it, which is
an integer matrix when \(D\) is an integer. The computation works with that
matrix. Since
\(\ell_k(m)=-\operatorname{tr}A_m^k/(k\,(m+1))\),
\[
 \ell_k(m)=-\frac{\operatorname{tr}W_m^k}{k\,(m+1)\,(mD)^k}.
\]

**Lemma (The traces of the powers of the matrix of an order are polynomials in the order).**

Let \(D\ge24\) be a real number and \(k\ge1\) an integer.

1. There is a polynomial \(q_k\) of degree at most \(k\) with
   \(\operatorname{tr}W_m^k=(m+1)\,q_k(m)\) for every integer \(m\ge1\).
   So \(\ell_k(m)=\sum_{j=0}^k\lambda_{k,j}\,m^{-j}\) for every integer
   \(m\ge1\), where \(-k\,D^k\,\lambda_{k,j}\) is the coefficient of \(m^{k-j}\)
   in \(q_k\).
2. For integers \(m\ge m_0\ge1\),
   \[
    |\ell_k(m)|\le\sum_{j=0}^k\frac{|\lambda_{k,j}|}{m_0^{\,j}},\qquad
    m\,|\ell_k(m+1)-\ell_k(m)|\le\sum_{j=1}^k\frac{j\,|\lambda_{k,j}|}{m_0^{\,j}} .
   \]

*Proof.* 1. Put \(d_j=2j-2\) and \(w_j=-j\,(Dm+3-j)\) for every integer
\(j\). A walk of length \(k\) on the integers makes \(k\) steps, each by
\(-1\), 0 or 1. Give a step by 0 at \(j\) the weight \(d_j\), a step from
\(j-1\) to \(j\) the weight \(w_j\) and a step from \(j\) to \(j-1\) the
weight 1, and give a walk the product of the weights of its steps. A
closed walk makes as many steps from \(j-1\) to \(j\) as from \(j\) to
\(j-1\). So the product of the entries of \(W_m\) along a closed walk in
\(\{0,\dots,m\}\) is the weight of the walk, and the entry of \(W_m^k\) at
\((j,j)\) is the sum of the weights of the closed walks of length \(k\)
from \(j\) that stay in \(\{0,\dots,m\}\).

Let \(p_k(j,m)\) be the sum of the weights of all closed walks of length
\(k\) from \(j\) on the integers. A walk is given by \(j\) and by its
sequence of steps. Its weight is a polynomial in \(j\) and \(m\) of total
degree at most \(k\): a step by 0 gives a factor of degree 1, and a step
upward gives a factor of degree 2, while there is a step downward for each
step upward. So \(p_k\) is a polynomial of total degree at most \(k\). For
\(0\le i<k/2\) let \(g_{k,i}(m)\) be the sum of the weights of the closed
walks of length \(k\) from \(m-i\) that pass the edge \(\{m,m+1\}\). It is
a polynomial in \(m\) of degree at most \(k\), and each of its terms has
the factor \(w_{m+1}=-(m+1)\,((D-1)m+2)\). A closed walk of length \(k\)
from \(m-i\) with \(i\ge k/2\) does not reach \(m+1\).

Let \(m\ge0\) be an integer. Since \(w_0=0\), a closed walk that passes
the edge \(\{-1,0\}\) has weight 0. A closed walk from \(j\) with
\(0\le j\le m\) that leaves \(\{0,\dots,m\}\) passes \(\{-1,0\}\) or
\(\{m,m+1\}\). And if \(0\le m<i\), a walk from \(m-i<0\) that passes
\(\{m,m+1\}\) also passes \(\{-1,0\}\), so \(g_{k,i}(m)=0\). Hence
\[
 \operatorname{tr}W_m^k=\sum_{j=0}^mp_k(j,m)-\sum_{0\le i<k/2}g_{k,i}(m).
\]
For an integer \(\nu\ge0\) the sum \(\sum_{j=0}^mj^\nu\) is a polynomial
in \(m\) of degree \(\nu+1\) that vanishes at \(m=-1\). So the first sum is a
polynomial in \(m\) of degree at most \(k+1\) that vanishes at \(m=-1\),
and the second sum is a polynomial of degree at most \(k\) that is
divisible by \(m+1\). This gives \(q_k\). The formula for \(\ell_k(m)\)
follows from the one before the lemma. Of \(D\) the proof of this part
uses only that it is a number and, in the last formula, that it is not
zero.

2\. For \(m\ge m_0\) one has \(m^{-j}\le m_0^{-j}\) and
\(0\le m^{-j}-(m+1)^{-j}\le j\,m^{-j-1}\), because
\((1+1/m)^{-j}\ge1-j/m\). \(\square\)

A polynomial of degree at most \(k+1\) is determined by its values at
\(k+2\) points. Part T2 of the computation finds \(\operatorname{tr}W_m^k\)
for the integers \(24\le D\le99\) and \(k\le16\) by interpolation at the
orders \(16\le m\le17+k\), with the traces taken from the series of
\(\det(1-sW_m)\) in \(s\). The polynomial has the value of the trace at
every other order \(m\le60\) and at \(m=200,201,1000\), and the division
by \(m+1\) is exact, in all 1216 cases.

**Theorem (The chord criterion for two consecutive orders).**

Let \(D\ge24\) be a real number, \(m_0\ge4\) an integer,
\(\frac12\le\varrho_*<\varrho<1\), \(R=1/\varrho\) and \(0<h\le\log R\).
Let \(\mu_k\ge0\) and \(\eta_k\ge0\), for \(k\ge1\), be numbers with
\[
 D\,|\ell_k(m)|\le\mu_k,\qquad m\,D\,|\ell_k(m+1)-\ell_k(m)|\le\eta_k
 \qquad\text{for every integer }m\ge m_0 .
\]
Put
\[
 s_1=\sum_k\mu_k,\quad s_2=\sum_k\mu_kR^k,\quad s_3=\sum_kk^2\mu_k,\quad
 s_4=\sum_kk\,\mu_kR^k,
\]
\[
 s_5=\sum_kk\,\mu_k\,\varrho_*^{-k},\quad s_6=\sum_{k\ge2}k^2\mu_k\,\varrho_*^{-k},\quad
 s_7=\sum_kk^2\eta_k,\quad s_8=\sum_kk\,\eta_kR^k,
\]
and suppose that these sums are finite and that
\[
 \varrho_*\le\varrho-\frac{1+R}{m_0+1},\qquad s_1+s_2<D\,h,\qquad s_4<D,\qquad s_5<D. \tag{13}
\]
Put \(\sigma=s_3/(D-s_4)\), \(\kappa=(R^2-1)\,\sigma/(2h\varrho)\) and
\[
 v_1=\Bigl(\frac{1-\kappa}2-\frac1{m_0+1}\Bigr)\Bigl(1-\frac{s_5}D\Bigr)\frac1{R^2},\qquad
 v_2=\frac{\max\bigl(0,\,s_6-(1-\frac2{m_0+1})\,\varrho\bigr)}{D\,\varrho_*^3},\qquad
 v_3=\frac{s_7+\sigma\,s_8}{2\varrho D}.
\]
If \(\frac{1-\kappa}2>\frac1{m_0+1}\) and
\[
 \frac{m_0}{m_0+1}\,(v_1-v_2)>v_3, \tag{14}
\]
then \(P_m\) and \(P_{m+1}\) have no common complex root for every integer
\(m\ge m_0\).

*Proof.* Let \(m\ge m_0\). By part 2 of the lemma on the size the
eigenvalues of \(A_m\) and of \(A_{m+1}\) have absolute value at most
\(\varepsilon\), and \(\varepsilon\le2\sqrt{24+\frac1{16}}/24<\frac12\). So
\(L_m(1/\zeta)\) and \(L_{m+1}(1/\zeta)\) converge for \(|\zeta|\ge\frac12\),
and
\[
 \log\Bigl|\frac{\det(\zeta-A_m)}{\det(1-A_m)}\Bigr|
 =(m+1)\Bigl(\log|\zeta|-\operatorname{Re}\bigl(L_m(1)-L_m(1/\zeta)\bigr)\Bigr)
\]
there, and the same at the order \(m+1\). By (9) the number
\(\det(1-A_m)\) is positive.

*The annulus.* One has
\(|\operatorname{Re}(L_m(1)-L_m(1/\zeta))|\le\sum_k|\ell_k(m)|\,(1+|\zeta|^{-k})\).
On \(|\zeta|=R\) this is at most \(2s_1/D\le(s_1+s_2)/D<h\le\log R\), so
\(|\det(\zeta-A_m)|>\det(1-A_m)\) there. On \(|\zeta|=\varrho\) it is at
most \((s_1+s_2)/D<h\le-\log\varrho\), so
\(|\det(\zeta-A_m)|<\det(1-A_m)\) there. By the theorem of Rouché the
polynomial \(\det(\zeta-A_m)-\det(1-A_m)\) of degree \(m+1\) has \(m+1\)
zeros in \(|\zeta|<R\), as \(\det(\zeta-A_m)\) has, and no zero in
\(|\zeta|\le\varrho\), as a nonzero constant has none. So all its zeros lie
in \(\varrho<|\zeta|<R\).

Let \(c\) be a root of \(P_m\), \(z=1+c/(mD)\) and \(z=e^{t+i\varphi}\). By
(9), \(z\) is such a zero. So \(\varrho<|z|<R\), \(|t|<\log R\), and (11)
holds: \(t=\operatorname{Re}(L_m(1)-L_m(1/z))\).

*The number \(\sigma\).* Write \(\ell_k=\ell_k(m)\). As in the proof of the
lemma on the roots,
\[
 t=\sum_k\ell_k\,(1-\cos k\varphi)+\sum_k\ell_k\cos k\varphi\,(1-e^{-kt}),
\]
with \(0\le1-\cos k\varphi\le k^2(1-\cos\varphi)\) and
\(|1-e^{-kt}|\le k\,|t|\,e^{k|t|}\le k\,|t|\,R^k\). So
\(|t|\le(s_3/D)(1-\cos\varphi)+(s_4/D)\,|t|\), that is
\[
 |t|\le\sigma\,(1-\cos\varphi).
\]

*The number \(\kappa\).* The function \(y\mapsto(e^{2y}-1)/y\) increases,
so \(|e^{2t}-1|\le|t|\,(R^2-1)/\log R\le|t|\,(R^2-1)/h\). And
\(|z-1|^2=(e^t-1)^2+2e^t(1-\cos\varphi)\ge2\varrho\,(1-\cos\varphi)\). Hence
\[
 \bigl||z|^2-1\bigr|\le\kappa\,|z-1|^2,\qquad
 \operatorname{Re}(z-1)=\tfrac12\bigl(|z|^2-1-|z-1|^2\bigr)\ge-\frac{1+\kappa}2\,|z-1|^2 .
\]

*The function \(G\).* For \(|\zeta|\ge\frac12\) put
\[
 G(\zeta)=\log|\zeta|-\operatorname{Re}\bigl(L_{m+1}(1)-L_{m+1}(1/\zeta)\bigr)
 =\frac1{m+2}\log\Bigl|\frac{\det(\zeta-A_{m+1})}{\det(1-A_{m+1})}\Bigr| .
\]
Write \(\ell_k'=\ell_k(m+1)\). By (11),
\(G(z)=\operatorname{Re}\sum_k(\ell_k'-\ell_k)(z^{-k}-1)\), and
\[
 |\operatorname{Re}(z^{-k}-1)|\le(1-\cos k\varphi)+|1-e^{-kt}|\le(k^2+k\,R^k\sigma)\,(1-\cos\varphi).
\]
So
\[
 |G(z)|\le\frac{s_7+\sigma\,s_8}{mD}\,(1-\cos\varphi)\le\frac{v_3}m\,|z-1|^2 .
\]

*The chord.* Let \(\zeta(s)=1+s\,(z-1)\) for \(\frac m{m+1}\le s\le1\). Then
\(\zeta(1)=z\) and \(\zeta(\frac m{m+1})=z'\) with \(z'=1+c/((m+1)D)\). The
point \(\zeta(s)\) lies between 1 and \(z\), so \(|\zeta(s)|<R\). And
\(|\zeta(s)|\ge|z|-|z-1|/(m+1)>\varrho-(1+R)/(m_0+1)\ge\varrho_*\). Write
\(\zeta(s)=e^{x+i\psi}\). Then
\[
 G(\zeta(s))=x+\sum_k\ell_k'\,e^{-kx}\cos k\psi-L_{m+1}(1),
\]
and the series may be differentiated term by term, because \(s_5\) and
\(s_6\) are finite. One has
\[
 \frac{dx}{ds}=\operatorname{Re}\frac{z-1}{\zeta}=\frac{\operatorname{Re}(z-1)+s\,|z-1|^2}{|\zeta|^2}
 \ge\Bigl(\frac{1-\kappa}2-\frac1{m_0+1}\Bigr)\frac{|z-1|^2}{R^2}>0,
\]
since \(s\ge1-\frac1{m_0+1}\). With
\(\cos\psi=(1+s\operatorname{Re}(z-1))/|\zeta|\) and
\(|\zeta|^2=1+2s\operatorname{Re}(z-1)+s^2|z-1|^2\), a direct computation
gives
\[
 \frac{d\cos\psi}{ds}=-\frac{s\,(\operatorname{Im}z)^2}{|\zeta|^3}.
\]
Also \(\cos k\psi=C_k(\cos\psi)\) with the Chebyshev polynomial \(C_k\),
for which \(C_1'=1\) and \(|C_k'|\le k^2\) on \([-1,1]\). So
\[
 \frac{d}{ds}G(\zeta(s))=\frac{dx}{ds}\Bigl(1-\sum_kk\,\ell_k'\,e^{-kx}\cos k\psi\Bigr)
 -\frac{s\,(\operatorname{Im}z)^2}{|\zeta|^3}\sum_k\ell_k'\,e^{-kx}\,C_k'(\cos\psi).
\]
In the first term \(\sum_kk\,|\ell_k'|\,|\zeta|^{-k}\le s_5/D<1\), so the
term is at least \(v_1|z-1|^2\). In the second term the summand with
\(k=1\) is \(\ell_1'/|\zeta|\). By part 1 of the lemma on the coefficients
\(-D\,\ell_1'=1-\frac2{m+1}\ge1-\frac2{m_0+1}\), and \(1/|\zeta|>\varrho\).
The summands with \(k\ge2\) are together at most \(s_6/D\) in absolute
value. So the sum over \(k\) is at most
\((s_6-(1-\frac2{m_0+1})\varrho)/D\), and the second term is at least
\(-v_2|z-1|^2\), because \(s\le1\), \((\operatorname{Im}z)^2\le|z-1|^2\) and
\(|\zeta|>\varrho_*\). Hence
\[
 \frac{d}{ds}G(\zeta(s))\ge(v_1-v_2)\,|z-1|^2 .
\]

*The end.* Suppose that \(c\) is also a root of \(P_{m+1}\). Then
\(G(z')=0\), by (9) at the order \(m+1\), and \(z\ne1\) because
\(P_m(0)\ne0\). Integrating over the chord,
\(G(z)=G(z)-G(z')\ge(v_1-v_2)\,|z-1|^2/(m+1)\). With the bound for
\(|G(z)|\) this gives \(\frac m{m+1}(v_1-v_2)\le v_3\). By (14) the number
\(v_1-v_2\) is positive, and \(\frac m{m+1}\ge\frac{m_0}{m_0+1}\). This
contradicts (14). \(\square\)

**Proposition (The certificate for the top degrees from 24 to 99).**

Let \(D\) be an integer with \(24\le D\le99\). Let \(m_0=200\),
\(\varrho=\frac{43}{50}\), \(\varrho_*=\frac{849}{1000}\) and
\(h=\frac{14}{93}\). With the numbers \(\lambda_{k,j}\) of the lemma on the
traces put, for \(k\le16\),
\[
 \mu_k=D\sum_{j=0}^k\frac{|\lambda_{k,j}|}{200^j},\qquad\eta_k=D\sum_{j=1}^k\frac{j\,|\lambda_{k,j}|}{200^j}.
\]
Let \(\bar a\), \(\bar e_1\) and \(\bar\varepsilon\) be the values of
\(a\), \(e_1\) and \(\varepsilon\) with \(\sqrt D\) replaced by the largest
multiple of \(10^{-30}\) that is not above it, and \(\sqrt{D+\frac1{16}}\)
by the least multiple of \(10^{-30}\) above it. They are rational upper
bounds for \(a\), \(e_1\) and \(\varepsilon\). Put, for \(k\ge17\),
\[
 \mu_k=\frac{D f\,\bar\varepsilon^2\,\bar a^{k-2}}k,\qquad
 \eta_k=\Bigl(D\,\bar e_1\bar a+\frac{D f\,\bar\varepsilon^2}{17}\Bigr)\bar a^{k-2}.
\]
Then the hypotheses of the theorem on the chord hold. The left side of
(14) exceeds the right side by more than 0.0129 for \(D=24\) and by more
than 0.033 for \(25\le D\le99\).

*Proof.* For \(k\le16\) the numbers \(\mu_k\) and \(\eta_k\) are bounds as
the theorem asks, by the lemma on the traces with \(m_0=200\). For
\(k\ge17\) they are such bounds by parts 2 and 3 of the lemma on the
coefficients, because \(\varepsilon\le a\), \(1/k\le\frac1{17}\) and
\(m/(m+2)\le1\); here
\(a^2-\varepsilon^2=4/D^2+8/D^{3/2}-1/(4D^2)>0\).

Part T of the computation does the rest in exact rational arithmetic, for
each \(D\) by itself. T2 finds the polynomials \(q_k\) for \(k\le16\), as
described after the lemma on the traces. T8 forms the eight sums. It adds
the terms with \(k\le16\). It sums the terms with \(k\ge17\) in closed
form, with \(1/k\le\frac1{17}\) in \(s_1\) and \(s_2\) and with the sums of
\(y^k\), \(k\,y^k\) and \(k^2y^k\) over \(k\ge17\) for \(y=\bar a\),
\(\bar aR\) and \(\bar a/\varrho_*\), which are below 1. So it has upper
bounds for the eight sums. These suffice, because a larger value of a sum
makes each of the conditions harder to meet. T8 then checks (13),
\(\frac{1-\kappa}2>\frac1{201}\) and (14). T6 checks that
\(e^{14/93}<\frac{50}{43}\), by the bound for the exponential used in S4,
and that \(\varrho-(1+R)/201\ge\varrho_*\ge\frac12\). \(\square\)

The left side of (14) minus the right side is 0.012977 at \(D=24\),
0.033238 at \(D=25\), 0.051006 at \(D=26\), 0.258 at \(D=62\) and 0.301 at
\(D=99\), all truncated, and \(\sigma\le0.175551\), \(\kappa\le0.238711\)
at \(D=24\). It increases with \(D\) in this range.

*The numbers of the proposal.* The proposal took, for \(k\ge17\), the
bounds \(\mu_k\le1.168\cdot0.492^{k-2}/k\) and
\(\eta_k\le8.82\cdot0.492^{k-2}\), and for the group \(25\le D\le99\) the
largest \(\mu_k\) and the largest \(\eta_k\) of the group for each
\(k\le16\). By T7 these three constants are implied by the lemmas of this
note for \(24\le D\le99\): at \(D=24\) one has \(\bar a\le0.491582\),
\(D f\bar\varepsilon^2\le1.031251\) and
\(D\bar e_1\bar a+D f\bar\varepsilon^2/17\le8.302585\). By T5 the eight
sums, with \(1/k\le\frac1{17}\) in the tails of \(s_1\) and \(s_2\) and
rounded up to six decimals, are then the sixteen numbers of the proposal:

| | \(s_1\) | \(s_2\) | \(s_3\) | \(s_4\) | \(s_5\) | \(s_6\) | \(s_7\) | \(s_8\) |
|---|---|---|---|---|---|---|---|---|
| \(D=24\) | 1.542155 | 1.917472 | 3.714850 | 2.839654 | 2.907834 | 4.189292 | 0.153969 | 0.134039 |
| \(25\le D\le99\) | 1.570501 | 1.954851 | 3.804622 | 2.907069 | 2.976590 | 4.293753 | 0.153493 | 0.133796 |

The proposal took \(\sigma=0.176\) for \(D=24\) and \(\sigma=0.173\) for the
group, which are at least \(s_3/(D-s_4)\). By T6 the left side of (14)
minus the right side is then 0.012333 at \(D=24\), with \(v_1=0.243983\),
\(v_2=0.227265\) and \(v_3=0.004301\), and 0.016679 at \(D=25\) with the
sums of the group. With the sums of the group and the divisor \(D\) it is
not smaller for \(26\le D\le99\). The proposal stated margins above 0.012
and above 0.016. In the proposal \(v_2\) had no maximum with 0; the number
inside it is positive in all these cases.

*At the roots.* Part T9 computes, in floating point, each step of the proof
at every root of \(P_{200}\) for \(D=24\) and for \(D=99\). All roots lie in
the annulus. The numbers \(|t|\), \(||z|^2-1|\) and \(|G(z)|\) are at most
0.242, 0.178 and 0.058 of their bounds for \(D=24\), and 0.310, 0.228 and
0.717 for \(D=99\). The derivative of \(G\) along the chord is at least
\(0.474\,|z-1|^2\) for \(D=24\) and \(0.489\,|z-1|^2\) for \(D=99\), against
the bounds \(v_1-v_2=0.017\) and \(0.303\); the output prints the second
value rounded, as 0.490. So at \(D=24\) the bound keeps
a small part of the derivative, and the margin of the certificate is small
for that reason.

**Corollary (Every order for the top degrees from 24 to 99 in two variables).**

Let \(n=2\) and let \(D\) be an integer with \(24\le D\le99\).

1. The polynomials \(P_m\) and \(P_{m+1}\) have no common complex root for
   every order \(m\ge200\).
2. For every order \(m\ge1\) and every \(c\in K\), the moments
   \(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) of
   \(f=(x+y)^D+c\,x(x+y)^{D-2}\) are not both zero.

*Proof.* Part 1 is the theorem on the chord with the proposition. For
\(m\ge200\) part 1 shows that \(P_m\) and \(P_{m+1}\) have no common factor
of positive degree, and the lemma of the earlier note on the moment
polynomials gives part 2. For \(m\le200\) part 2 is the corollary on the
orders up to two hundred. \(\square\)

**Theorem (Two variables: every top degree and every order).**

Let \(n=2\). For every integer \(D\ge2\), every order \(m\ge1\) and every
\(c\in K\), the moments \(\Lambda_2(f^m)\) and \(\Lambda_2(f^{m+1})\) of
\(f=(x+y)^D+c\,x(x+y)^{D-2}\) are not both zero.

*Proof.* For \(2\le D\le10\) this is the corollary on top degree at most
ten. For \(D=11,12\) it is the corollary on top degrees eleven and twelve.
For \(13\le D\le23\) it is the corollary on top degrees thirteen to
twenty-three. For \(24\le D\le99\) it is the last corollary. For
\(D\ge100\) it is part 2 of the corollary on the top degrees from
sixty-three on. \(\square\)

This is the target of this note in two variables. For \(63\le D\le99\) at
the orders \(m\ge200\) two proofs apply, the one of this section and the
one of the last section.

What the theorem rests on. Besides the written proofs of this note and of
the earlier note, it rests on these parts of the computation: B2, D1, E1,
F1 and G1 for \(D\le10\); L3 and L4 for \(D=11,12\); M2 and N2 for
\(13\le D\le23\); P4 for the orders up to 200 when \(D\ge24\); T2, T6 and
T8 for \(24\le D\le99\) at the orders from 200 on; and S4, at the pair
\((63,200)\), for \(D\ge100\) at the orders from 200 on. The corollaries
for \(D\le23\) say what else they use. The proof was assembled on 25
December 2026. It was not reviewed outside this project, and the
computations were not replayed independently.

## Computations

**Computation (Exact checks of the identities, the reductions and the finite ranges).**

The script
[flat_top_linear_angular_two_window.gp](flat_top_linear_angular_two_window.gp)
was run with PARI/GP 2.15.4 on 25 December 2026. Its output is
[flat_top_linear_angular_two_window.txt](flat_top_linear_angular_two_window.txt).
All checks passed, and the negative controls of parts P7, Q4, R4, S5, T10
and Z were rejected.

- A1 to A4: the three contiguous relations for \(N\le12\); the formula
  \(c^{k-1}G^{(k)}=A_kG+B_kG'\) for \(k\le10\) and \(N\le12\); the identity of the lemma on
  the shift for \(r\le9\) and seven values of \(N\) each, with \(y\) a
  symbol; the degree, leading coefficient and constant term of \(\beta_r\)
  for \(r\le9\), with \(N\) and \(y\) symbols.
- B1: at all 22685 window primes with \(n\le5\), \(D\le10\), \(m\le60\): the
  two congruences of the theorem, the constant terms, the simple roots, the
  leading coefficient of \(b\), and that the unit part of the gcd of the two
  reductions divides \(\bar b\). Its degree is 0 at 22460 of these primes
  and 1 at 225.
- B2: for \(D=2,3\), \(n\le12\), \(m\le300\): a prime in
  \([q_m+D-1,q_m+m]\), or a prime \(\ell\) modulo which \(P_m\) and
  \(P_{m+1}\) are coprime. The orders without a prime in the interval are
  listed in the output; all are at most 6.
- B3: at \(n=8\), \(D=5\), \(m=17\) and the window prime 29 the part of the
  gcd of the two reductions prime to \(c\) has degree 2 and divides
  \(\bar b\).
- C1, C2: the identity for \(G(M+1,q+r)\) at 504 triples \((r,M,q)\), and
  the identity of the theorem for \(D\le10\) and \(m\le12\).
- D1: for \(3\le D\le10\), with \(m\) a symbol: the degrees \(D-2\) and
  \(D-3\) in \(c\) of \(b\) and \(\tilde\gamma\), their leading coefficients
  \(m+2\) and, for \(D\ge4\), \((m+1)(m+2)\), and the resultant in \(c\) of
  \(b\) and \(\tilde\gamma\). Its degrees in \(m\) are 2, 7, 14, 23, 34, 47,
  62, 79. Its rational roots, from `nfroots`, are all negative. After the
  substitution \(m\to m+1\) all its coefficients have the same sign.
- E1, E2: the inequality of the last corollary, by the sign of the
  coefficients after the substitution \(m\to m+1\); the monotonic ratios of
  the lemma on the roots for \(n\le4\), \(D\le10\), \(m\le40\).
- F1: for \(4\le D\le10\) and every \(m<25000\) the number of primes in
  \([(D-1)m+D+1,Dm+2]\). It is below \(3D-4\) only at orders \(m\le223\).
- G0, G1: for \(2\le D\le10\) and every \(m\le250\) a prime \(\ell\) with
  \(\gcd(P_m,P_{m+1})=1\) modulo \(\ell\). The first trial prime, 1000003,
  works in every case. The coefficients modulo \(\ell\) are built by a
  recurrence, which is compared with the exact polynomials for \(D\le6\) and
  \(m\le12\).
- H1: for \(D=3\) the roots of \(P_{23}\) have the 2-adic valuations
  \(15/16\), \(11/6\), \(2\) and those of \(P_{24}\) have \(7/8\), \(1\),
  \(16/15\).
- I, a numerical experiment in floating point that no proof uses: in two
  variables, for \(D\le10\) and \(m\le60\), every root of \(P_m\) has
  negative real part. For \(D=3,4,5\) every root of \(b\) has positive real
  part. For \(6\le D\le10\) the polynomial \(b\) has a root with real part
  at most zero at every \(m\le60\). For \(D=3\) in three and in four
  variables \(P_m\) has a root with real part at least zero at 42 and at 44
  of the orders \(m\le50\).
- J1: with \(q\) and \(M\) symbols and \(r\le9\): the recurrence in \(r\)
  against the definition of \(a_r\) and \(b_r\), the Casoratian, the
  constant and leading terms, and that \(\tilde\gamma_r\) is a polynomial.
- J2: for all integers \(|q|,|M|\le40\) and \(2\le r\le6\) with
  \(\sigma(M+1)(q)_{r-1}(\sigma+1)_r\ne0\), 29325 triples: at the 80 triples
  where \(b_r\) and \(\tilde\gamma_r\) have a common root, the inequality
  \((*)\) fails at every prime dividing \(\sigma\). The proof of the theorem
  does not use the signs of \(q\) and \(M\).
- J3: for \(4\le D\le12\): the integer \(Q_D\); for \(m\le3000\), that
  \((*)\) holds at some prime whenever \(Dm+3\) does not divide \(Q_D\); for
  \(m\le300\), that \(b\) and \(\tilde\gamma\) are coprime and that
  \(\|b\|_1\le(2(\sigma+r))^r\). The number of orders \(m\le3000\) with
  \(Dm+3\) dividing \(Q_D\) is 5, 34, 27, 82, 78, 78, 77, 135, 156.
- K1, K2: with \(q\) and \(M\) symbols, the closed form of the coefficients
  of \(b_r\) for \(r\le12\); for \(r\le14\) and every \(i\) with
  \((r+1)/2<i\le r\), the vanishing of \(V_{r,k}\) for \(k<\mu\) and the
  value of \(V_{r,\mu}\) on the line \(\sigma=-i\), and the same for
  \(r-1\) and \(\mu-1\).
- K3: for all integers \(|q|,|M|\le30\) and \(2\le r\le7\) with
  \((M+1)\kappa_r\ne0\), 20063 triples: the hypothesis of the theorem on the
  upper shifted factors holds at 11299 of them, \(b_r\) and
  \(\tilde\gamma_r\) have a common root at 60, and at no triple both.
- K4: for \(4\le D\le60\) the integers \(D(j-i-1)+i+3\) of the corollary are
  nonzero and below \(D^2\) in absolute value; for \(4\le D\le12\) and
  \(m\le200000\) no prime \(p\ge D^2\) dividing \(Dm+3+i\) with \(i\in I_D\)
  divides \((q)_r\). The orders \(m\le200000\) with \(Dm+3\) dividing
  \(Q_D\) number 5, 58, 50, 284, 272, 220, 268, 625, 641; those among them
  at which the theorem on the upper shifted factors does not apply are
  \(m=3,6\) for \(D=4\) and \(m=1\) for \(D=10\) and for \(D=12\).
- L1: for all integers \(|q|,|M|\le30\) and \(2\le r\le7\) with
  \((M+1)\kappa_r(q)_r\ne0\), 18582 triples: the hypothesis of the theorem
  on exponents holds at some upper shift and prime at 12524 of them,
  \(b_r\) and \(\tilde\gamma_r\) have a common root at 59, and at no triple
  both.
- L2: for \(4\le D\le12\), \(m\le20000\) and \(i\in I_D\): at every prime
  with \(v_p(Dm+3+i)>T_p(D,i)\) the hypothesis of the theorem on exponents
  holds for the actual integers \(q\) and \(M\); and \(T_p(D,i)=0\) at the
  primes between \(D^2\) and \(D^2+200\). Together 457180 cases.
- L3: for \(D=4,\dots,12\) and \(D=14\): the integers \(Q_{D,i}\), all
  divisors \(d\equiv3+i\) modulo \(D\) of the one with the fewest divisors,
  the orders that meet every divisor condition, and
  \(\gcd(b,\tilde\gamma)\) at those where also \(Dm+3\) divides \(Q_D\).
- L4: for \(D=11,12\) and every \(m<25000\) the number of primes in
  \([(D-1)m+D+1,Dm+2]\); it is below \(4D-6\) at 317 and 360 orders, the
  largest being 320 and 386. For every \(m\le400\) a prime \(\ell\) with
  \(\gcd(P_m,P_{m+1})=1\) modulo \(\ell\); the first trial prime works in
  every case.
- M1: for \(13\le D\le16\) and 500 random orders \(m\le10^{12}\) each, with
  the valuations of the \(x_i\) at the primes below \(D^2\) in place of the
  \(t_p(i)\): the divisibility of the proposition on the product bound for
  a random subset \(S\), and the shift of the corollary for a random set
  \(H\) of at most \(|J_D|-1\) primes below \(D^2\).
- M2: for \(4\le D\le23\): a set \(H\) of \(|J_D|-1\) primes found by a
  local search, the divisors of the integers \(Q^H_a\), the least bound of
  the proposition, the orders meeting (3) at every shift, and
  \(\gcd(b,\tilde\gamma)\) at these. The lists have 13856, 11592, 47844,
  35968, 332480, 598016, 529408, 423872, 1615328, 7056640 and 14434816
  divisors for \(D=13,\dots,23\), and the bound for the \(x_i\) has 32,
  34, 45, 43, 51, 48, 71, 62, 81, 82 and 98 digits. For \(D\le12\) and
  \(D=14\) the orders found agree with L3. For \(D=13\) the output also
  gives the exponents at the shift 0 and the digits of the six integers
  \(\prod_pp^{t_p(i)}\).
- M3: for \(7\le D\le120\) and \(m\le2D\), from the factorizations of the
  \(x_i\): the orders meeting (3) at every shift. They are \(m=1\) at the
  67 degrees with \(2D+1\) composite, and 20 pairs \((D,m)\) with
  \(2\le m\le4\), listed in the output. At \(m=1\) a prime as in the
  theorem on large primes exists at a shift of \(I_D\) exactly when
  \(2D+1\) is prime. For a prime \(D\) and \(m\le2D\) the prime \(D\) does
  not divide \((q)_r\) exactly when \(m\equiv1\) modulo \(D\). Where
  \(m=2\) occurs, \(3D-1\), \(3D+1\) and \(3D+2\) have no prime factor
  above \(D\). For \(D\le23\) the orders agree with M2.
- M4: for \(13\le D\le23\) and \(m\le3000\), the checks of J3 and L2 in the
  degrees that the corollaries of the section on the product bound add:
  where \(Dm+3\) does not divide \(Q_D\) the inequality \((*)\) holds at a
  prime; where \(v_p(Dm+3+i)>T_p(D,i)\) the hypothesis of the theorem on
  exponents holds for the actual integers \(q\) and \(M\); and
  \(T_p(D,i)=0\) at the primes between \(D^2\) and \(D^2+200\). Together
  253837 cases. The two computations of \(Q_D\) in the script agree for
  \(4\le D\le23\). For \(13\le D\le16\) the output gives the digits and the
  numbers of divisors of the integers \(Q_{D,i}\).
- N1: \(e^D\ge8D^4\ge D+2D(D-1)(4D^2-D-6)\) and \(2e^D+2<e^{D+1}\) for
  \(13\le D\le400\), in floating point. The proof of the lemma gives them
  for every \(D\ge13\).
- N2: for \(13\le D\le23\): the order \(M_0\), which is 36868 for \(D=13\)
  and 442945612 for \(D=23\), and the value \(F(M_0)\), at least 107;
  between 17 and 466 blocks of orders from 20000 to \(M_0\), each with
  \(4D-6\) primes common to its intervals; the number of primes in the
  interval at every \(m<20000\); and for every \(m\le m_s(D)\) a prime
  \(\ell\) with \(\gcd(P_m,P_{m+1})=1\) modulo \(\ell\). The first trial
  prime works in every case.
- O1: the interpolation of the resultant. For \(n=2\) and \(m\le7\) the
  polynomial found from the values at \(D-2=0,\dots,m(m+1)\) equals the
  symbolic resultant. For \(8\le m\le12\) it has the right values at seven
  further points, among them negative and fractional ones. With \(n\) a
  symbol the same holds for \(m\le3\), and for \(m=4\) at four further
  points.
- O2: for \(n=2\) and \(m\le30\): the degree \(m(m+1)\) of \(R_{2,m}\), its
  greatest common divisor with its derivative, the signs of its
  coefficients in \(D-2\) and in \(D-1\), and \(R_{2,m}(2)>0\). As a second
  certificate, the isolation of real roots by `polsturm` finds no real root
  \(D\ge1-\frac2{m+1}\). For \(m=25\): the three negative coefficients, the
  coefficients in \(D-2.1\) and \(D-3\), the resultant computed directly
  modulo two primes near \(10^{18}\), and the root near
  \(2.0611+0.0120\,i\) by Newton's iteration with 120 digits.
- O3: for \(m\le10\): \(R_{n,m}\) as a polynomial in \(D-2\) and \(n-2\).
  The coefficient of \((D-2)^i(n-2)^j\) is positive for \(i+j\le2m(m+1)\)
  and zero otherwise, and at \(n=2\) the polynomial is that of O2.
- O4: for \(n=2\) and \(m\le5\): the resultant with the two parameters
  \(u\), \(w\) has no negative coefficient, and it restricts to the
  polynomial of O2.
- P1: the recurrence of the polynomials \(\ell_N\) with the parameter
  \(\tau\) a symbol, for \(N\le40\); the resultant of \(\ell_N\) and
  \(\ell_{N+1}\) for \(\tau=3,5,7\) and \(N\le20\); and the lemma on the
  lowest term of a resultant on 24 random integer examples with
  \(n=1,\dots,4\), where \(\varepsilon\) is an indeterminate.
- P2: the theorem on the lowest term: for \(n=2\) and \(2\le m\le30\) with
  the resultants of O2, for \(n=3,4\) and \(n\le m\le7\) with resultants
  found by interpolation; the value \(R_{n,n-1}(0)\) for \(2\le n\le7\);
  and that no prime above \(m+n\) divides \(E_{n,m}\).
- P3: for \(n=2\) and \(2\le m\le30\): \(R_{2,m}\) divided by \(D^2\) and by
  its content has degree \(m(m+1)-2\) and is irreducible over
  \(\mathbb Q\).
- P4: for \(n=2\): at \(m=1\) the reductions modulo 7 are coprime at all
  seven residues. For \(2\le m\le200\) a prime \(p>m+2\), stored in the
  script, at which the reductions are coprime at \(D_0=1,\dots,p-1\) and
  have the greatest common divisor \(c^2\) at \(D_0=0\). For \(m\le40\)
  the script checks that these are the least such primes, and for
  \(m\le15\) that they are the owner's list. For \(m\le60\) no prime up to
  \(2m\) has the property. The output gives the largest prime, the largest
  ratio \(p/m\), and the count 291 of 720 quoted above.
- P5: the description of the window primes by divisibility at seven
  triples; the lower bound of the lemma for \(\ln W\), with exact values of
  \(\vartheta\) and \(\pi\), at six orders for each \(3\le D\le60\); the
  bound for \(\ln L!\) for \(L\le3000\); the values \(\Psi(D,16D)\) for
  \(24\le D\le29\), and \(\Psi(D,16D)\ge7D\ln D-22.9D+13.5\ln D+17>0\) for
  \(30\le D\le3000\); that \(\Psi\) grows from each order to the next for
  \(16D\le m\le40D\) and \(24\le D\le60\). These are in floating point.
  Then exactly, for \(24\le D\le100\): the product \(W\) at every order
  from \(D-1\) to \(16D+40\), which is at least \(p_0^{4D-6}\) from \(16D\)
  on; the counts at \(D=40\), \(m=1760\); and for every \(m<16D\) a prime
  \(\ell\) with \(\gcd(P_m,P_{m+1})=1\) modulo \(\ell\). The first trial
  prime works in every case.
- P6: for \(D=40\) the orders up to 20000 with fewer than 154 primes inside
  the interval; and in floating point \(4^{-19/40}<0.52\), the threshold
  \(e^{82}\) of the comparison with primes in short intervals, and
  \(4D^{21/19}\ge16D\) from \(D=2^{19}\) on.
- P7: four negative controls for Part P: a prime that does not satisfy the
  hypothesis of the proposition, a wrong lowest term, a wrong value in the
  lemma on the lowest term, and an order below \(10D\) at which \(W\) is
  too small.
- Q1: in floating point, the elementary inequalities of the proof of the
  lemma on the circle, with \(k^2\le\frac98\,2^k\) and \(k\,e^{k/8}\le2^k\)
  for \(k\le200\). At the 32 pairs \((D,m)\) with
  \(m\in\{1,2,3,5,8,13,21,34\}\) and \(D=128m\), \(128m+\frac13\),
  \(128(m+1)\), \(1000m\): every bound of the proof and its conclusions at
  every root, with the moments of \(\eta\) computed exactly up to the order
  60, the logarithm as a series with 80 terms, and the roots from
  `polroots`. Exactly: the resultant of \(P_m\) and \(P_{m+1}\) at
  \(D=128(m+1)\) is not zero for \(m\le12\). At the pairs
  \((64,16)\), \((40,20)\), \((20,20)\), \((10,30)\), \((5,40)\),
  \((3,40)\), outside the hypothesis, the bound of the lemma still holds.
  The maxima that the script prints are rounded up to three decimals.
- Q2: \(\beta_r\) at \(N=j\) is \(G(j,y)\) times a polynomial for
  \(2\le r\le9\) and \(0\le j<r\), with the quotient \(1-y\) at \(j=r-1\).
  For \(4\le D\le14\) and \(m\le40\), at each of the 1539 primes
  \(p>m+D-1\) dividing \(q_m+j\) with \(j\le\min(D-2,m)\): \(G(j,-M)\)
  divides \(b\) modulo \(p\); the part prime to \(c\) of the gcd of \(P_m\)
  and \(P_{m+1}\) modulo \(p\) has degree at most \(j\) and divides
  \(G(j,-M)\) and \(b\); and it has degree 0 when \(j=0\). For
  \(D=24,40,60,100\) and \(D-1\le m\le12D\): \(W\) divides \(W^+\),
  \(\|b\|_1\rho^{D-2}<p_0^{4D-6}\), and the last orders with \(W\) or
  \(W^+\) below either bound are those quoted above.
- Q3: the inequality (7) in floating point, an observation that no proof
  uses: it holds at every root of \(P_m\) for \(D=3,4,10,100\) and
  \(m\le30\), and for \(D=4\) at \(m=200\); it fails for \(D=2\) at some
  \(m\le30\) and for \(D=3\) at \(m=400\). The values of \(g(D)\) at
  \(D=2,3,4,24\), and the rate \(\frac1N\ln(|H_m|/K_m)\) at the point
  \(N\bigl((2-D)+2i\sqrt{D-1}\bigr)\) for \(D=3\), \(m=400\) and \(D=4\),
  \(m=200\), within 0.01 of \(g(D)\).
- Q4: four negative controls for Part Q: the bound of the lemma with the
  constant \(\frac12\) fails at \(D=640\), \(m=5\); \(\beta_4\) at \(N=4\)
  is not divisible by \(G(4,y)\); \(W^+\) at \(D=40\), \(m=100\) is below
  \(p_0^{154}\); and the resultant at \(D=0\) is zero.
- R1: the identity (8) for \(k\le30\) with \(y\) symbolic. The recurrence
  of the tridiagonal matrix gives \(H_m=c\,P_m+K_m\) exactly for
  \(2\le D\le12\) and \(D=\frac52,\frac73,\frac{129}4\), \(m\le30\). In
  floating point, at the 42 pairs with \(D\in\{2,3,4,10,40,100,\frac52\}\)
  and \(m\in\{1,2,5,12,30,60\}\): every zero of \(H_m\) has \(|\lambda|\le Q\)
  and \(\operatorname{Re}\lambda\le m-q_m\), and every root of \(P_m\) has
  \(|c|\le2Q\). The largest ratios, rounded up to three decimals, are 1.000
  for \(|\lambda|/Q\), 0.991 for \(|c|/(2Q)\) and 2.231 for \(|c|/q_m\).
- R2: for \(r\le9\), \(q\le30\), \(M\le30\) the sum of the absolute values
  of the terms of \(b_r\) at \(2\sigma\) is at most
  \(\bigl(3.6(\sigma+r)\bigr)^r\), exactly. An observation that no proof
  uses: the coefficients of \(b\) alternate in sign for \(3\le D\le40\) at
  the orders \(1,2,D,4D\).
- R3: the lemma on \(W^+\) with the exact values of \(\vartheta\) and
  \(\pi\), and \(\Phi\) below \(\ln W^+-(D-1)\ln(3.6(Dm+D+2))\), at the
  orders \(1,2,D,2D,6D,10D\) for each \(3\le D\le60\). In floating point:
  \(\Phi\) increases from \(2D\) to \(12D\) for \(24\le D\le100\);
  \(\Phi(D,6D)\) exceeds \(4D\ln D-10.61\,D\) and 0 for \(24\le D\le5000\),
  and \(\Phi(D,4D)\) exceeds \(2D\ln D-8.82\,D\) and 0 for
  \(100\le D\le5000\); the last order in \([2D,6D]\) with \(\Phi\le0\) for
  the five values of \(D\) quoted above. Exactly: for \(24\le D\le100\) the
  last order up to \(6D+40\) with \(W^+\) at most the bound, which is below
  \(6D\), and below \(4D\) for \(D=100\); for \(D=24,40,60,100\) and
  \(m\le8D\) the four lists quoted above, with \(|b(-2Q)|\) equal to the
  sum of the absolute values of the terms of \(b\) at \(2Q\), and the last
  order with \((m+1)(1+\ln D)\le(D-1)\ln(Dm)\).
- R4: four negative controls for Part R: a root of \(P_m\) outside the
  disc of radius \(Q\) at \(D=100\), \(m=30\); the recurrence with \(Q+1\)
  in place of \(Q\) does not give \(H_m\); the constant 1.5 in place of 3.6
  fails for \(b\) at \(D=24\), \(m=96\); and \(W^+\) is below the bound at
  \(D=24\), \(m=61\).
- S1: exactly, for \(D\in\{2,3,7,24,64,110,\frac52,\frac{129}4\}\) and
  \(m\le14\): the identity (9), through the characteristic polynomial of a
  real matrix similar to \(A_m\); the values of \(\ell_1\), \(\ell_2\) and
  of their differences from one order to the next; the formula for
  \(\|A_m\|_2^2\), and its bound for \(m\ge4\); the value of \(\|E'\|_1\).
- S2: in floating point with 60 digits, at the 25 pairs with
  \(D\in\{24,64,110,1000,\frac{129}4\}\) and \(m\in\{4,5,12,30,60\}\):
  parts 1, 2 and 4 of the lemma on the size, with the norms from the
  singular values and the eigenvalues from the zeros of \(H_m\); parts 2
  and 3 of the lemma on the coefficients for \(3\le k\le24\). The largest
  ratios to the bounds are those quoted above.
- S3: in floating point with 100 digits, at the 20 pairs with
  \(D\in\{64,110,1000,\frac{257}4\}\) and the same orders: at every root of
  \(P_m\) the bounds of the two lemmas on the roots, with \(t^*\) computed
  from \(H_{m+1}\); the bound \((X-\gamma)|u|^2/m\) for \(|V|\) and
  \(|2\operatorname{Re}u|\ge(1-\gamma)|u|^2/m\); and
  \(|V|<|2\operatorname{Re}u|\). The values at the roots at the six pairs
  with \(D\le24\) quoted above.
- S4: upper bounds for \(X\) at \((105,4)\), \((65,30)\), \((63,200)\) and
  \((512,4)\) in exact rational arithmetic, as in the proof of the
  proposition: 0.994520, 0.979960, 0.988800 and 0.080702. They exceed the
  values in floating point by at most \(10^{-20}\). In floating point with
  38 digits: the table of the proposition; the number \(X\) does not
  increase from \(m\) to \(m+1\) for \(D=64,110,1000\) and \(8\le m<600\),
  or from \(D\) to \(D+1\) for \(m=4,30,200\) and \(110\le D<3000\); the
  least integer \(D\ge40\) with (10) and \(X<1\) at \(m=4,5,8,30,200\) and
  at \(m=16D\).
- S5: five negative controls for Part S: \(X(60,960)\ge1\); the exact upper
  bound for \(X(62,200)\) is not below 1; the trace norm
  of part 4 exceeds \(e_1/2\) at \(D=110\), \(m=30\); a wrong sign in
  \(\ell_2\); and \(|V|\ge|2\operatorname{Re}u|\) at a root of \(P_m\) for
  \(D=3\), \(m=60\).
- T1: exactly, at five pairs \((D,m)\): \(\det(c+mD-W_m)=H_m(c)\), and the
  traces of \(W_m^k\) for \(k\le16\) from the series of \(\det(1-sW_m)\)
  are those of the matrix powers.
- T2: for the integers \(24\le D\le99\) and \(k\le16\), the polynomial of
  degree at most \(k+1\) through the values of \(\operatorname{tr}W_m^k\)
  at \(16\le m\le17+k\) has the value of the trace at every other order
  \(m\le60\) and at \(m=200,201,1000\), and it is divisible by \(m+1\):
  1216 polynomials.
- T3: for each of these \(D\), the coefficients \(\ell_1\) and \(\ell_2\)
  from the polynomials are those of part 1 of the lemma on the
  coefficients.
- T4: the closed forms of the sums of \(y^k\), \(k\,y^k\) and \(k^2y^k\)
  over \(k\ge N\): the step from \(N\) to \(N+1\) as an identity in \(y\)
  for \(15\le N\le30\), and one value against the series.
- T5: with the tail constants of the proposal, the eight sums for \(D=24\)
  and for the group \(25\le D\le99\), rounded up to six decimals, are the
  sixteen numbers of the proposal.
- T6: \(e^{14/93}<\frac{50}{43}\) and \(\varrho-(1+R)/201\ge\varrho_*\ge\frac12\);
  the inequality (14) with the numbers of the proposal, as quoted in the
  section on the chord.
- T7: for \(24\le D\le99\), \(\bar\varepsilon\le\bar a\le0.492\),
  \(D f\bar\varepsilon^2\le1.168\) and
  \(D\bar e_1\bar a+D f\bar\varepsilon^2/17\le8.82\).
- T8: the certificate of the proposition, for each \(D=24,\dots,99\) by
  itself in exact rational arithmetic: \(\bar a/\varrho_*<1\), (13),
  \(\frac{1-\kappa}2>\frac1{201}\) and (14), with the margins quoted after
  the proposition.
- T9: in floating point with 700 digits, at every root of \(P_{200}\) for
  \(D=24\) and \(D=99\): the annulus, the bounds with \(\sigma\) and
  \(\kappa\), the bound for \(G(z)\), the derivative along the chord at
  three points, and \(-G(z')\ge((v_1-v_2)/(m+1)-v_3/m)\,|z-1|^2\).
- T10: four negative controls for Part T: with the order bound 60 in place
  of 200 the inequality (14) fails at \(D=24\); with the divisor 12 and the
  sums of \(D=24\) the conditions fail; a polynomial interpolated from one
  wrong value differs from the trace at another order; and a number
  \(\sigma\) below \(s_3/(D-s_4)\) is not accepted.

Scratch runs had shown most of these facts in smaller ranges before the
script was written. The script header says which statements were predictions
written before its first run. They held: the wider range of B1 with unit gcd
of degree at most one, the small size of the exceptional orders in B2, the
first trial prime in G1, and the existence of a prime outside the window at
which the unit gcd does not divide \(\bar b\), namely \(p=13\) for \(D=6\),
\(m=8\). For part I the prediction was that the roots of \(P_m\) and of
\(b\) lie in opposite half-planes. It held for \(P_m\) in two variables and
was wrong for \(b\) from \(D=6\) on. Check B3, the leading coefficients and
the sign test in D1 were added after an internal second reading of this
note, which had found these facts with separate code; here they are replays.
Part J was added later the same day. The recurrence and the Casoratian were
derived by hand and then confirmed in a scratch run; a first hand-written
version of the recurrence had the index off by one and failed that run. The
prediction for J2, that \((*)\) never holds where a common root exists, was
written before it was run, with high confidence, and held. A prediction
made before the section was worked out, that \(b_r\) and \(\tilde\gamma_r\)
have no common root at any integer point \(q>M\ge1\), was given 60 percent;
no such point was found for \(q,M\le120\) and \(3\le r\le8\) in a scratch
run, and the statement is not proved.
Part K was added later again. The closed form of K1 was guessed from the
coefficients for \(r\le8\) and then proved; the theorem on the upper
shifted factors was found from the factorisation of the resultant on the
lines \(\sigma=-i\) and then proved. K1 to K3 had run in scratch before
they were run in the script, so they are replays and test no prediction.
Part L was added after that. The exponent bound was proposed by the
repository owner; the thresholds were written out and L1 and L3 run in
scratch before the script, with no prediction recorded beforehand. L2 and
L4 were first run in the script and passed. Before L3 the size of
\(Q_{D,D-1}\) had been estimated at 16 to 25 digits for \(D=11\); it has 66
digits, because the primes up to \(D\) get exponents of order \(D\).
Parts M and N were added after that. The product bound and its proof were
proposed by the repository owner, with a meet-in-the-middle search over
the divisors of the smallest \(Q_{D,i}\), filtered by residues. A scratch
count of the pairs of half-divisors below the product bound gave, at the
best shift, 10167829 pairs for \(D=13\), 3422820 for \(D=14\) and about
\(7\cdot10^9\) for \(D=17\), and more than \(10^{12}\) at each of the three
shifts counted for \(D=19\). The corollary on a free shift was found while
looking for a stronger filter, and the search was not implemented. M2 had
run in scratch before the script, with no prediction recorded; M1 was
first run in the script. Three predictions were written to a file before
M3 was run, for \(24\le D\le120\): that \(m=1\) meets the conditions
exactly when \(2D+1\) is composite; that \(m=2\) meets them only if
\(3D-1\), \(3D+1\), \(3D+2\) have no prime factor above \(D\), and does at
\(D=96\); and that no order \(D/2\le m\le2D\) meets them. All three held.
A search by hand had suggested \(D=96\) as the first degree with \(m=2\);
the first is \(D=51\). For N2 the counts had run in scratch for
\(D\le16\); the blocks were first run in the script and passed. M4 was
first run in the script and passed. An internal second reading of the
section on the product bound and of Parts M and N, by a separate agent
with its own code, reproduced the lists of M2 by a search over all
\(m\le400000\), with another set \(H\), and without the size bound, and
the counts of N2 with `primepi`. It found one wrong sentence: the first
version said that at \(m=1\) the theorem on large primes applies exactly
when \(2D+1\) is prime, and overlooked the prime \(D\) at the shift
\(D-3\). The sentence, the remark after the corollary on large primes and
the label of M3 were corrected, and a check was added to M3.
Part O was added after that. The repository owner proposed to treat the
small orders by the resultant as a polynomial in \(D-2\), and reported
that all its coefficients are positive for \(m\le15\), computed by integer
Bareiss determinants and exact interpolation, that its degree is
\(m(m+1)\), and that positivity in \(D-1\) fails at \(m=8\). A scratch run
with the symbolic resultant reproduced the three reports. The owner
proposed the positivity of the coefficients at every order as a target,
with a determinant without subtractions as a possible proof. In scratch
the roots of \(R_{2,m}\) in \(D-2\) all had negative real part for
\(m\le15\), with largest real part \(-0.24\), \(-0.13\), \(-0.05\) at
\(m=13,14,15\). Three predictions were then written to a file, before the
orders 16 to 26 were computed: that a root with positive real part appears
at \(m=16\) or 17; that the coefficients in \(D-2\) stop being all positive
at some order between 17 and 26, held with even odds; and that the
resultant has no real root \(D\ge1\) up to the order 26. The first was
wrong: the largest real part is \(-0.015\) and \(-0.011\) at \(m=16,17\).
The second and the third held, the second at \(m=25\). The proposition on
nonnegativity and the certificate from the repeated factor were found
after that. O1 to O4 had run in scratch before they were run in the
script. In scratch only: with \(n\) free as well and \(q_m=m+n+u\), the
resultant in \(u\), \(w\) and \(n-2\) has no negative coefficient for
\(m\le5\); the principal
subresultant coefficient of index one of \(P_m\) and \(P_{m+1}\) has
coefficients of both signs in \(u\) and \(w\) from \(m=3\) on; \(R_{2,m}\)
divided by \(D^2\) and by its content is irreducible for \(2\le m\le6\);
and the coefficients in \(D-2\) are positive for \(31\le m\le34\), where
`polsturm` again finds no real root \(D\ge1\). An internal second reading
of the section on fixed orders and of Part O, by a separate agent with its
own code, computed the resultants symbolically, without interpolation, for
\(n=2\) and \(m\le14\), \(m=20\), \(m=25\), and with \(n\) free for
\(m\le10\). It compared the polynomial at \(m=25\) with Sylvester
determinants at 651 other values of \(D\), found the same three negative
coefficients and the same zero, at which \(P_{25}\) and \(P_{26}\) share
the root \(c\approx-10.635+46.177\,i\), and found the same greatest common
divisors for \(m\le34\). It found no error in the proofs and one step not
written out, that \(R_{n,m}\) is not the zero polynomial. It found three
inaccurate sentences after the corollaries: the sharpness of the interval
was stated for \(m=1\) and \(m=3\), where it does not hold; the range of
M3 was misquoted; and one sentence said that nothing in the section is
proved for all orders. They were corrected.
Part P was added after that. The repository owner asked whether a common
root at a real \(D\) always gives a repeated factor of the resultant;
proposed, for integer \(D\), to strip the factor \(D\) and to study the
resultant modulo small primes; reported for \(m\le15\) the primes quoted
above; pointed to the theorem of Baker, Harman and Pintz with the range
\(m\ge4D^{21/19}\); and observed that the count of primes fails near
\(m=44D\), with the example \(D=40\), \(m=1760\). The lowest term at
\(D=0\) was derived by hand first. Seven predictions were then written to a
file, before any of the scratch runs. Six held: the least primes for
\(m\le15\), found without a resultant, are the owner's; the lowest term is
\(\pm E_{n,m}D^n\), tested first in 21 cases; of the primes above
\(m^2+1\) a proportion between 0.25 and 0.50 satisfies the hypothesis; the
count at \(D=40\), \(m=1760\) is 151; the cofactor of \(D^2\) is
irreducible for \(m\le12\); and the integers \(R_{2,m}(1)\) are not
products of small primes. One was wrong: that for every \(4\le m\le100\)
the least prime is below \(m^2\). It is 41 at \(m=6\) and 59 at \(m=7\),
and below \(m^2\) at the other 95 orders. An estimate made before the
runs, that the least primes would be near \(m^2/2\), was also wrong: they
are much smaller. The product of all window primes was tried after the
owner's example, with no prediction recorded beforehand. In a scratch run
the last order up to \(16D+40\) with \(W<p_0^{4D-6}\) was between \(7.7D\)
and \(10.3D\) for eighteen degrees from 4 to 60, and the bound
\(\Psi(D,16D)\) was positive from \(D=18\) on. P1 to P6 ran in a test harness before they were
run in the script. Its first run failed in two places, both errors of the
script: a greatest common divisor was compared with \(c^2\) without being
made monic, and an anonymous function took the rest of its block as its
body, so that P6 did not run. In scratch only: at the five pairs
\((D,m)=(5,50)\), \((13,100)\), \((40,100)\), \((40,400)\), \((100,300)\)
the largest root of \(P_m\) has absolute value between \(2.00004\,q_m\)
and \(2.03\,q_m\), and the smallest between \(6.2\,D\) and \(6.27\,D\); the
largest order up to 20000 with fewer than \(4D-6\) primes inside the
interval is 1054, 1300, 1781, 2963, 5495 for \(D=24,30,40,60,100\); and of
the 524 primes without a forced common root that were tried for
\(2\le m\le200\) up to the least qualifying one, 325 failed at some
residue. An internal second reading of the two sections on integer top
degrees and on all window primes, by a separate agent with its own code,
found no error in the ten statements or their proofs. It did not read the
script, and compared with the recorded output only afterwards. It computed
the resultants symbolically, without interpolation, and found the lowest
term as stated for \(n=2\), \(m\le30\) and for \(3\le n\le7\) with \(m\) up
to 9 to 12. It tested all primes above \(m+2\) in order and found the same
least primes for every \(m\le200\), so the stored primes are the least ones
at all these orders and not only for \(m\le40\); from its own resultants it
found the owner's primes for \(m\le15\). Exact greatest common divisors
over \(\mathbb Q\) for \(m\le8\) and \(|D|\le60\) were nontrivial only at
\(D=0\). It listed the window primes from the definition at 17 pairs and on
a grid of 3794 pairs, computed \(W\) at every order up to \(16D+40\) for
\(24\le D\le100\) with the same extremes, \(9.900\,D\) at \(D=30\) and
\(10.209\,D\) at \(D=43\), found the same six values \(\Psi(D,16D)\) and
the last inequality of the proposition for \(30\le D\le3000\), the
inequality \(\|b\|_1\rho^{D-2}<p_0^{4D-6}\) in 8100 cases, and the prime
modulus 1000000007 for every order below \(16D\) and \(24\le D\le100\). It
found inaccurate sentences in the commentary, which were corrected. One
said that the prime factors of the composite integers are most of the
window primes, measured by the product; this is false for \(D=3\) and
\(D=4\). One said that the range of the corollary on the largest prime
factor grows with \(D\) and is empty for \(p_D\le n+1\); it grows with
\(p_D\), and \(p_D\le2n-1\) is the exact condition. One quoted the
condition of the lemma on primes at large orders as a bound \(e^D\) for the
order. One spoke of simple real zeros outside the interval without support
here; the reading found one near \(D=0.6323\) at \(m=5\). The steps it
found not written out were added. It could not check the display of Baker,
Harman and Pintz and recalled Theorem 1 of that paper with the interval
\([x-x^{0.525},x]\); the display was then read again in an enlarged image
of the page, and is as quoted. Its code is not retained. This is not an
independent review.
Part Q was added after that. The repository owner stated the lemma on the
circle with its proof and asked for it to be checked. It was checked by
hand first, and the constants 18, 27 and 54 came out of that check. A
scratch run then confirmed each intermediate bound at pairs with
\(D=128m\) or \(128(m+1)\) and \(m\) up to 41, and showed the conclusion
with a constant near 1.1 down to \(D=5\), \(m=40\). No prediction was
written before these runs. The criterion with the primes below the window was found while the
orders below \(16D\) were examined. The divisibility of \(b\) by
\(G(j,-M)\) modulo these primes was seen in a scratch run, in 1314 cases,
before it was proved. The inequality (7) was first tested for nine values
\(2\le D\le400\) at the orders \(m\le30\) and at eight larger pairs with
\(m\) up to 120, where it held for every \(D\ge3\); the reverse inequality
\(|H_m|>K_m\) at the roots of \(P_{m+1}\) held there too. It was about to
be recorded for \(D\ge3\). A run at real \(D\) then showed failures for
\(D=\frac52\) at \(m=100\) and for \(D=\frac{11}4\) at \(m=200\). The
saddle-point estimate was made after that, it predicted a failure for
\(D=3\) at large orders, and a run found one at \(m=400\). Q1 to Q4 ran in
a test harness before they were run in the script. In scratch only: on the
level curve \(|H_m|=K_m\), sampled at 59 phases, \(|H_{m+1}|<K_{m+1}\) at
eight pairs with \(m\le20\), among them \(D=2\), \(m=10\); and with the
bound \((m+1)q_m\) for the roots replaced by \(2.1\,q_m\), which was not
proved and is not a bound, the last order with \(W^+\)
below the bound was near \(4.45\,D\) for the four values of \(D\) of Q2.
An internal second reading of the two new sections was made by a separate
agent with its own code, which did not read the script. It redid each step
and each constant of the proof of the lemma on the circle and found no
error in the five statements or their proofs. It reproduced the numbers of
Q1, Q2 and Q3, among them the 1539 primes, the four lists of last orders
and the failure of (7) for \(D=3\) at \(m=400\). It proposed the proof of
the lemma on the polynomial \(b\) that is given above; the first version
used the series \(\Phi\). It found seven inaccurate sentences, six in the
remarks of the two sections and one in the summary, which were corrected:
among them that primes below the window
exist at every order \(m<D-1\), which is false at \(D=4\), \(m=2\), and a
value 1.211 that the script had rounded down. The script was changed to
round up and was run again. This is not an independent review.
Part R was added after that. The repository owner stated the lemma on the
disc with its proof and proposed to use it in the estimate for the product
of primes. The proof was checked by hand; the bound for the real part came
out of that check. The identity (8), the bound for \(b\) on the disc and
the proposition were derived by hand. A scratch run then confirmed the
recurrence in 366 cases, found the largest root of \(P_m\) at 0.9902 of
the radius, and measured the last orders. The constants 6 and 4 of the
proposition were chosen after a scratch evaluation of \(\Phi\). No
prediction was written before these runs. R1 to R4 ran in a test harness
before they were run in the script.
An internal second reading of the section on the disc was made by a
separate agent with its own code, which did not read the script. It redid
each step and each constant of the six proofs and found no error. It
reproduced the numbers of R1, R2 and R3 that the section quotes and the
four controls of R4. It tested the lemma on the disc at about 700 further
pairs, with \(D\) up to \(10^{12}\) and \(m\) up to 130, and the bound for
\(b\) for all \(q,M,r\le40\) and at 400 random triples, and found no
counterexample. It found eight loose or inaccurate points, which were
corrected: among them that the criterion applies from \(6D\) on, where
only the hypothesis on the product of the primes is proved; that \(2q_m\)
fails as a bound only for small \(D\); that the statement for \(m\ge tD\)
is not uniform in \(t\); and a ratio rounded the wrong way. It did not
compare the two formulas of Rosser and Schoenfeld with the source. Its
code is not retained. This is not an independent review.
Part S was added after that. The repository owner proposed the comparison
of the radial errors of two consecutive orders and gave the estimates for
\(D\ge10000\). The argument was checked by hand and written out with the
matrix \(A_m\). The identity (9), the four parts of the lemma on the size
and the formulas for \(\ell_1\) and \(\ell_2\) were derived by hand. Scratch
runs then measured each bound at roots. The chain of constants was revised
after such runs: a first version with the norm of \(A_m\) alone gave
\(X<1\) from \(D=656\) on at the orders \(m\ge4\), a second with the exact
first two coefficients from \(D=333\) on, a third with the inequality of
Schur from \(D=149\) on, and the version above from \(D=105\) on. Between
the last two, a sum in \(\nu_2\) that was larger than needed was replaced,
the constants \(a\), \(e_1\) and \(\varepsilon\) were replaced by the ones
proved in the first lemma, and the factors that depend on \(m\) were kept
exact. No prediction was written before these runs. S1 to S5 ran in a test
harness before they were run in the script. The evaluation of \(X\) in
exact rational arithmetic and the fifth control were added after the first
run of Part S in the script; before that the proposition rested on the
values in floating point. In the first two runs the pairs of the
proposition were \((110,4)\), \((66,30)\) and \((64,200)\), with the exact
upper bounds 0.903676, 0.946613 and 0.953642 in the second run. The value
at \((64,200)\) had also been computed by hand to four digits, with the
result 0.9537. The outputs of those two runs are not retained.
An internal second reading of the section on the circles of two
consecutive orders was made by a separate agent with its own code, which
did not read the script or its output. It redid each step of the seven
proofs and found no error. It reproduced the table at the pairs the
proposition then had, the least integers \(D\) with \(X<1\), the numbers
quoted from S2 and S3 and each of the owner's constants, and its own upper
bounds with outward rounding agree with those of S4 at the three earlier
pairs and at \((63,200)\). In floating point it tested the bounds of the
first two lemmas at about 1700 pairs with \(24\le D\le10^6\), \(m\le300\)
and \(k\le40\), the bounds of the two lemmas on the roots at 44 pairs, and
that \(X\) does not increase at about 315000 pairs. It made 6510 exact
checks of the identities for \(m\le22\). It found no counterexample. It
pointed out that \(X<1\) already at \((63,200)\) and at \((65,30)\). The
pairs of the proposition were then changed to the least integers \(D\) at
the orders 4, 30 and 200, the statements for \(D\ge110\), \(66\) and \(64\)
became statements for \(D\ge105\), \(65\) and \(63\), and the script was
run again. It found seven loose or inaccurate points, which were
corrected: among them that the introduction named three ranges where the
conclusion needs a fourth; that the radius 2 in the places of \(r\) and
\(r'\) does not give the owner's constants 23, 80 and 1300; that the
statement on \(D\le4\) was drawn from one order; and that at most finitely
many pairs are left, with none known. It did not read the computations P4,
O2 and P5 or the proofs of the earlier corollaries beyond their
hypotheses, and its scans of matrices are in double precision. Of its code
the exact evaluation of \(X\) is retained, as described below. This is not
an independent review.
Part T was added after that. The repository owner passed on the proposal of
another agent, with its sixteen sums and its two margins, and asked for the
certificates to be computed again. Each step of the argument was derived by
hand before any computation: the count of zeros by the theorem of Rouché,
the bounds with \(\sigma\) and \(\kappa\), the derivative of \(\cos\psi\)
along the chord, the sign of the term with \(k=1\) and the integration over
the chord. A scratch script then computed the trace polynomials, from the
series of \(\det(1-sW_m)\), and the sums. Its first run gave the sixteen
numbers of the proposal to all six decimals and the margins 0.012333 and
0.016679. A second scratch run checked the steps at every root at five
pairs, \(D=24\) at \(m=200,201,320\) and \(D=25\), \(D=99\) at \(m=200\),
in floating point with 700 digits, and found no violation. The certificate
T8, with each \(D\) by itself and the tails from the lemmas of this note,
was written after these runs. No prediction was written beyond the numbers
of the proposal, which were to be reproduced. T1 to T10 ran in a test
harness before they were run in the script.
An internal second reading of the section on the chord was made by a
separate agent with its own code, which did not read the script or its
output. It redid each step of the five proofs and found no error. It
computed the 1216 trace polynomials by another route, from matrix powers
with other interpolation points, and compared them with the formula by
closed walks of the proof, evaluated in symbolic form, and with direct
traces at 58368 values. It reproduced the certificate for each \(D\) in
exact rational arithmetic, with a second implementation at five values of
\(D\), and the sixteen numbers of the proposal, the margins and the
numbers at the roots. In floating point it tested each inequality of the
proof at every root at 26 pairs with \(24\le D\le99\) and
\(200\le m\le800\) and found no failure. The nearest is the bound for
\(|G(z)|\), at 0.717 of its value for \(D=99\), \(m=200\). It found ten
loose or inaccurate points, which were corrected: among them that
\(mD\,A_m\) is not an integer matrix but has the characteristic polynomial
of one; that four numbers were rounded up where they serve as lower
bounds; that the table of the proposal needs \(1/k\le\frac1{17}\) in the
tails of \(s_1\) and \(s_2\); that the rule for the rational bounds
\(\bar a\), \(\bar e_1\), \(\bar\varepsilon\) was not stated; that letters
of the lemma on the traces collided with \(a\), \(e_1\) and \(c\); and
that the introduction spoke of four ranges of \(D\). The script was not
changed after it. It did not read the script or its output, so it does not
confirm that T1 to T10 do what is said here, only that the numbers agree.
It did not read the proofs of the earlier lemmas, or the proofs and
computations behind the five corollaries used in the theorem on two
variables. Of its code the exact recomputation and a second one in Python
are retained, as described below. Its scripts in floating point are not.
This is not an independent review.

Three scripts of the two last second readings are retained with their
outputs, as second implementations. Each was written by a separate agent
of this project that did not read the script above or its output. They are
not independent replays.

- [flat_top_linear_angular_two_window_chord_second.gp](flat_top_linear_angular_two_window_chord_second.gp),
  with the output
  [flat_top_linear_angular_two_window_chord_second.txt](flat_top_linear_angular_two_window_chord_second.txt):
  the exact part of Part T. It evaluates the formula by closed walks of the
  lemma on the traces in symbolic form in \(j\), \(m\) and \(D\). It
  computes the 1216 trace polynomials from products of the matrix with unit
  vectors, with interpolation at the orders \(20\le m\le21+k\), and
  compares them with that formula and with the traces at every order
  \(m\le45\) and at \(m=200,201,500\). It forms the eight sums and checks
  (13) and (14) for each \(D\) by itself, with the square roots bounded to
  40 decimals. It reproduces the sixteen numbers and the two margins of the
  proposal, and it checks \(e^{14/93}<\frac{50}{43}\).
- [flat_top_linear_angular_two_window_chord_second.py](flat_top_linear_angular_two_window_chord_second.py),
  with the output
  [flat_top_linear_angular_two_window_chord_second_py.txt](flat_top_linear_angular_two_window_chord_second_py.txt):
  the certificate at \(D=24,25,26,62,99\) in Python, with interpolation at
  the orders \(3\le m\le k+4\). The sums over \(k\le16\) are exact. The
  tails are summed term by term up to \(k=3000\) in decimals with 60
  digits, so this script is a comparison of numbers and not an exact
  check.
- [flat_top_linear_angular_two_window_circles_second.py](flat_top_linear_angular_two_window_circles_second.py),
  with the output
  [flat_top_linear_angular_two_window_circles_second.txt](flat_top_linear_angular_two_window_circles_second.txt):
  upper bounds for \(X\) in exact rational arithmetic with every step
  rounded up to 40 decimals, at ten pairs, among them the three pairs of
  the proposition.

The three scripts were run again in the repository on 25 December 2026,
with PARI/GP 2.15.4 and Python 3, after a header was added to each and a
block that wrote scratch data was removed from the first. Their numbers
agree with those of Parts S4, T5, T6 and T8 to the digits printed: the
margins 0.0129776 at \(D=24\), 0.0332389 at \(D=25\) and 0.3017078 at
\(D=99\), and the bounds 0.9945199, 0.9799598 and 0.9887997 for \(X\). No
second implementation is retained for the other parts of the computation,
in particular not for P4 and not for the parts behind the corollaries for
\(D\le23\).

The checks are finite. The statements proved at all orders use them only
where the proofs above say so: D1, E1, F1 and G1 in the corollary for
\(4\le D\le10\), B2 in the corollaries for \(D=2,3\), L3 in the corollary
on coprimality for \(D\le12\) and \(D=14\), L3 and L4 in the corollary
for \(D=11,12\), M2 in the corollary on coprimality for \(D\le23\), M2
and N2 in the corollary for \(13\le D\le23\), O2 in the corollary on the
orders up to thirty, O3 in the corollary on the orders up to ten, P4 in the
corollary on the orders up to two hundred, P5 in the proposition on the
product of all window primes, for the six values \(\Psi(D,16D)\) with
\(24\le D\le29\), and P5 in the corollary for \(24\le D\le100\). Part 2
of the proposition on the number \(X\) rests on the exact evaluation of
S4. The corollary on the top degrees from sixty-three on uses
it, with P4 for the orders up to 200 and O2 for the orders up to 30. The
proposition on the certificate rests on T2, T6 and T8, and the theorem on
two variables on the corollaries named in its proof. No statement rests on
Part Q, on Part R, on S1, S2, S3 and S5, or on T1, T3, T4, T5, T7, T9 and
T10. The
polynomial arithmetic, the factorisation behind `nfroots` and
`polisirreducible`, and the gcd modulo a prime are those of one PARI/GP
installation.

## Related work

- The reduction to \(\gcd(P_m,P_{m+1})\), the parity of a common factor and
  the root valuations at a prime above the order are in the earlier note of
  this repository. It bounds the degree of the gcd by the number \(j-D+1\)
  of common unit roots. The present bound \(D-2\) does not depend on \(j\).
- The repository owner proposed on 25 December 2026 to bound the degree of
  a common factor prime by prime, from the Newton slopes shared by \(P_m\)
  and \(P_{m+1}\) and from the residual polynomials on shared sides, and
  gave the example of part H1: at the prime 2 the polynomials \(P_{23}\) and
  \(P_{24}\) for \(D=3\) share no slope. The theorem above uses the residual
  polynomials on one kind of side, the horizontal side at a prime above the
  order.
- The repository owner proposed, also on 25 December 2026, to look for a
  recurrence in \(D\) for the pair \(b\), \(\tilde\gamma\) and to let a
  common root propagate back to the constant case \(D=2\). The recurrence
  exists. A common root does not propagate, but the Casoratian does. Three-
  term recurrences and Casoratians of contiguous confluent hypergeometric
  functions are classical; no source was consulted for this section.
- The repository owner proposed, on the same day, to use the large prime
  factors of the shifted integers \(\sigma+1,\dots,\sigma+r\) and not only
  those of \(\sigma\), and gave the argument for the last shift \(i=r\) and
  for the shift \(i=r-1\) with \(r\ge4\): the constant, linear and quadratic
  coefficients of \(b_r\), the valuation \(e\) or \(e/2\) of a small root,
  and the contradiction with the Casoratian. The owner's normalisation is
  \(B_r=(-1)^{r+1}b_r\). The theorem above is the same argument for every
  shift above \((r+1)/2\), with the closed form of the coefficients.
- The repository owner then proposed to bound the exponents in the shifted
  factors, so that the exceptional orders lie in an intersection of finite
  sets of divisors, and gave the argument: the valuations \(h\), \(h'\) of
  the first nonzero coefficients at \(\sigma=-i\), the relation
  \((i-\mu)e=ih+\mu(h'-H_R)\) for \(p>D\), and its form with the
  corrections \(K_B\), \(K_\kappa\) for \(p\le D\). The theorem on exponents
  is this argument with the congruence modulo \(\sigma+i\) in place of the
  rational specialization, and with the thresholds written out.
- The repository owner proposed, also on 25 December 2026, the product
  bound with its proof: at each prime take the shift of largest valuation,
  bound the other shifts by the valuations of the differences, whose
  product divides \((D-1)!\), and minimize over subsets of shifts. The
  owner also proposed a meet-in-the-middle search with residue filters over
  the divisors of the smallest \(Q_{D,i}\), as a generator of certificates.
  The lemma and the proposition of that section are the owner's argument,
  with the smaller of the two bounds at each shift. The corollary on a free
  shift applies the lemma to several primes at once. The search was not
  implemented. Removing a term of largest valuation at each prime is a
  classical device for products of consecutive integers; from memory it is
  the one in Erdős's proof of Sylvester's theorem. No source was consulted.
- The repository owner proposed, also on 25 December 2026, to study the
  resultant of \(P_m\) and \(P_{m+1}\) at a fixed order as a polynomial in
  \(D-2\), observed that positive coefficients settle every real
  \(D\ge2\) at that order, and computed it for \(m\le15\). The section on
  fixed orders follows this up to \(m=30\). The lemma on even orders at a
  real top degree is the positivity lemma of the earlier note with a real
  exponent. That the resultant of two real polynomials, one of them
  without real zeros, is a product of squared absolute values and of
  values of that polynomial is elementary. From memory, a real polynomial
  without a zero on \([0,\infty)\) gets positive coefficients after
  multiplication by a power of \(1+x\), a theorem of Pólya; so the signs
  at \(m=25\) do not exclude a certificate of another kind. This was not
  used. A web search on 25 December 2026 for resultants of Laguerre
  polynomials with different parameters, and for the positivity of
  resultants in a parameter, returned nothing on this resultant. The
  results were read only as titles and summaries.
- The repository owner then asked, still on 25 December 2026, whether a
  common root at a real \(D\) can occur without a repeated factor of the
  resultant, and proposed to exclude integer zeros by congruences after
  removing the factor \(D\). The owner computed, from the resultants for
  \(m\le15\), the least primes at which the cofactor has no root in the
  residue field. The section on integer top degrees answers the question
  inside the interval of the proposition, explains the factor \(D^n\), and
  turns the congruence test into a statement for all integers \(D\) that
  needs no resultant. The lemma on the lowest term of a resultant is an
  exercise with Hensel's lemma. The recurrence of the Laguerre polynomials
  and the resultant of two consecutive orthogonal polynomials from the
  recurrence are classical; from memory, Schur found the discriminants of
  the Laguerre polynomials in this way. No source was consulted for these
  two lemmas. A web search on 25 December 2026 for the resultant of
  consecutive Laguerre polynomials, and for the lowest term of a resultant
  in a parameter with certificates modulo a prime, returned no statement
  of the theorem on the lowest term or of the proposition. Among the
  titles were a paper of Gómez, Gutierrez, Ibeas and Sevilla on common
  factors of resultants modulo \(p\), Bull. Austral. Math. Soc. (2009),
  and a preprint on discriminants of classical quasi-orthogonal
  polynomials. They were read only as titles and summaries.
- The repository owner observed, in the same message, that the count of
  primes inside the interval follows for \(m\ge4D^{21/19}\) and large \(D\)
  from Baker, Harman and Pintz, The difference between consecutive primes,
  II, Proc. London Math. Soc. (3) 83 (2001), 532 to 562, and that the count
  fails at \(D=40\), \(m=1760\). The last display of that paper, on its
  printed page 562, and Theorem 1 on page 532 were read on 25 December
  2026 in a copy fetched from the address linked above, as extracted text
  and as an image of the page. The proof was not checked. The paper says
  that the point from which the theorem holds could be determined
  effectively and gives no value. The copy was not retained in this
  repository. The theorem is quoted for comparison and is not used in a
  proof here.
- The lower bound for the product of all window primes removes from a
  product of consecutive integers the part made of small primes, which is
  at most the factorial of their number times one prime power per prime.
  This is the classical estimate in the proofs of Sylvester's theorem on
  the largest prime factor of a product of consecutive integers; from
  memory, in the form given by Erdős. No source was consulted. A web
  search on the same day for lower bounds for the product of the large
  prime factors of consecutive integers returned work on the largest prime
  factor of such a product, by Sylvester, Schur, Erdős, Hanson, and
  Laishram and Shorey, and a survey of Shorey and Tijdeman. It returned no
  bound in the form of the lemma. These were read only as titles and
  summaries. Formulas
  (3.6) and (3.32) of Rosser and Schoenfeld were read on 25 December 2026
  in text extracted from the copy retained in this repository, where the
  function symbols are lost; the statements used are those recorded for
  that paper elsewhere in this repository.
- The repository owner stated on 25 December 2026 the lemma on the roots
  near a circle with its proof: the gamma expectation, the centred
  variable, the bound for the moments from the moment generating function
  at 4, the logarithm in the weighted coefficient norm at radius 2, the
  annulus by Rouché's theorem, the split into an angular and a radial part,
  and the comparison of the two circles. The section on large top degrees
  is this argument, with the annulus from a direct estimate. The cumulants
  of the gamma distribution and the formula for moments in terms of
  cumulants are classical; no source was consulted. A web search on the
  same day for the zeros of Laguerre polynomials with a large negative
  parameter returned two papers of Kuijlaars and McLaughlin, Riemann-Hilbert
  analysis for Laguerre polynomials with large negative parameter, Comput.
  Methods Funct. Theory (2001), and Asymptotic zero behavior of Laguerre
  polynomials with negative parameter, Constr. Approx. (2004); a paper with
  the title The Szegő curve and Laguerre polynomials with large negative
  parameters; and work of Norfolk and of Vargas on limit curves for the
  zeros of sections of confluent hypergeometric and related series. These
  concern the zeros of the polynomials themselves, here \(H_m\), when the
  parameter is proportional to the degree. They were read only as titles
  and summaries, and nothing from them is used. The saddle-point heuristic
  for the inequality (7) was not compared with them. The search returned no
  statement about the roots of \(H_m-H_m(0)\) or like the lemma, which is
  not evidence that there is none.
- The repository owner stated on 25 December 2026 the disc for the zeros
  of \(H_m\) and for the roots of \(P_m\), with the proof by the
  tridiagonal matrix of the Laguerre recurrence and the Cauchy-Schwarz
  inequality, and proposed to use it in the estimate for the product of
  primes. The three-term recurrence of the Laguerre polynomials is
  classical; it is proved here as (8). The proof bounds the eigenvalues by
  the values of the form \(\bar v^{T}Tv\) on unit vectors, which is a
  classical device; no source was consulted. A web search on the same day
  for bounds for the zeros of Laguerre polynomials with a negative
  parameter returned the two papers of Kuijlaars and McLaughlin named
  above, the paper on the Szegő curve named above, a paper with the title
  Bounds for extreme zeros of some classical orthogonal polynomials, which
  by its summary concerns real zeros, and a report of Bergkvist (Stockholm
  University, 2003) on the location of the zeros of generalized Laguerre
  polynomials with real and complex parameters. They were read only as
  titles and summaries. The search returned no statement of the disc, which
  is not evidence that there is none.
- The repository owner proposed on 25 December 2026 the comparison of the
  radial errors of two consecutive orders, the series of the logarithm of
  the determinant in traces, the bound for the change of the traces by a
  trace norm, and the constants for \(D\ge10000\) that are compared in the
  section on the circles of two consecutive orders. The three facts on
  matrices used there, the duality of the trace norm and the operator norm,
  the triangle inequality for the trace norm and the inequality of Schur,
  are classical; no source was consulted, and the proofs are indicated. Two
  web searches on the same day, for limit curves of the zeros of Laguerre
  polynomials with a varying negative parameter and for common zeros of
  consecutive polynomials of this kind, returned the papers of Kuijlaars
  and McLaughlin and the paper on the Szegő curve named above, a paper
  with the title Quadratic differentials and asymptotics of Laguerre
  polynomials with varying complex parameters, a paper with the title The
  Schwarz function and the shrinking of the Szegő curve, a paper of
  Arvesú, Driver and Littlejohn on the interlacing of zeros of Laguerre
  polynomials of equal and consecutive degree, and a paper on common zeros
  of polynomials that satisfy a recurrence of order two. They were read
  only as titles and summaries, and nothing from them is used. By their
  summaries the first four concern the limit of the zeros of the
  polynomials themselves, here the eigenvalues of \(A_m\), when the
  parameter is proportional to the degree. The searches returned no
  statement about the roots of \(H_m-H_m(0)\) at two consecutive orders,
  which is not evidence that there is none.
- The repository owner passed on, on 25 December 2026, a proposal of another
  agent for \(24\le D\le99\): the polynomials in the order for the traces
  of the powers of \(mD\,A_m\), found by interpolation, with the proof by
  closed walks indicated; the bounds for the coefficients and for their
  changes from the coefficients of these polynomials; the annulus by the
  theorem of Rouché; the comparison of two orders by the derivative along
  the chord; the constants 0.86, 0.849 and \(\frac{14}{93}\), the tail
  constants and the sixteen sums. The section on the chord writes this out.
  Added here: the two ends of the path and the divisibility by \(m+1\) in
  the lemma on the traces, the certificate with each \(D\) by itself and
  with the tails from the lemmas of this note, and the maximum with 0 in
  \(v_2\). The facts used are classical: the theorem of Rouché, the trace
  of a power as a sum over closed walks, the bound \(k^2\) for the
  derivative of a Chebyshev polynomial on \([-1,1]\), and the inequality of
  Bernoulli. No source was consulted, and no search of the literature was
  made for this section beyond the two searches of the last item.
- After the substitution \(n=r+q-1\) the recurrence in \(r\) is the
  three-term recurrence of the Charlier polynomials with a shifted index, so
  \(a_r\) and \(b_r\) are associated Charlier polynomials. A web search on
  25 December 2026 returned the titles of two preprints by Ahbli on closed
  forms for associated Meixner, Charlier and Laguerre polynomials. They were
  not read, and the closed form of the lemma was not compared with them.
- Rosser and Schoenfeld, Approximate formulas for some functions of prime
  numbers, Illinois J. Math. 6 (1962), 64 to 94, cited above by its DOI.
  Theorem 4 on printed page 70 was read on 25 December 2026 in an image of
  that page rendered from the copy retained in this repository. Its proof
  was not checked.
- The polynomials \(G(N,y)\) with a positive integer \(y\) are the
  generalized Laguerre polynomials studied by Hajir
  ([arXiv:math/0406307](https://arxiv.org/abs/math/0406307)). Here they
  occur with \(y=-M\) and modulo a prime. Contiguous relations of this kind
  are classical. The literature on common zeros of Laguerre polynomials was
  not checked. A web search on 25 December 2026 returned the title of a
  paper by Driver and Muldoon on common and interlacing zeros of families of
  Laguerre polynomials, J. Approx. Theory 193 (2015). It was not read.
- No novelty is claimed.

## What remains open

- Two variables. For an integer \(D\ge2\) nothing is left: the theorem on
  two variables gives every top degree and every order. Its proof is
  assembled from five ranges of \(D\), with a separate argument for the
  orders up to 200 from \(D=24\) on, and rests on the computations named
  after it. It was not reviewed outside this project, and the computations
  were not replayed independently. For a real \(D\) that is not an integer
  the statements proved are the orders up to 30 for \(D\ge2\), every order
  for \(D\ge65\), and the orders from 200 on for \(D\ge63\). The
  certificate of the section on the chord is for integers.
- A proof for all \(D\) at once, without the separate ranges. For the integers
  \(D\ge63\) the corollary on the top degrees from sixty-three on is one
  argument, apart from the computation P4 for the orders up to 200 and the
  evaluation of \(X\). For \(24\le D\le99\) the certificate is a separate
  computation for each \(D\), and for \(D\le23\) the proofs go through
  primes and lists of divisors. The three routes below were followed before
  the section on the chord. The target in two variables no longer needs
  them, and the questions in them are open.
  First, the divisor conditions (3). At an order at which \(b\) and
  \(\tilde\gamma\) have a common factor, they hold at every shift. Before
  the section on the chord these orders, from \(16D\) on for
  \(24\le D\le62\), were what was left. None is known there, and for
  \(D\le23\) the complete lists contain none above \(m=6\). The lists had
  14434816 divisors for \(D=23\). With the same choice of primes they have
  about \(10^8\) divisors for \(D=24\), \(7\cdot10^8\) for \(D=25\) and
  \(1.4\cdot10^{11}\) for \(D=30\), by a scratch count. These runs were not
  made. The supply of primes is not the obstacle there: the product of the
  primes above \(m+D-1\) that divide \(K_m\) is large enough from \(m=6D\)
  on for every \(D\ge24\). The count of primes inside the interval could
  not do this. At orders near \(44D\) the interval has length about
  \(6\sqrt x\) at \(x=(D-1)m\), and at \(D=40\), \(m=1760\) it has too few
  primes. No order \(m\ge D/2\) meets (3) for
  \(D\le23\) except \(m=6\) for \(D=4\), and no order with
  \(D/2\le m\le2D\) for \(24\le D\le120\). But they are satisfied at
  \(m=1\) whenever \(2D+1\) is
  composite, in the range computed, and at some orders \(m=2,3,4\). So they
  are not contradictory in themselves, and a proof must use the size of
  \(m\). At an order \(m\ge D/2\) they say that about \(D/2\) integers
  within a distance \(D\) of each other are products of primes from the
  sets \(\{p\le D\}\cup A_i\), with bounded exponents. The product bound
  limits \(m\) for each \(D\), but it is very large: \(Dm+3\) may have 98
  digits for \(D=23\). No argument is known here that excludes these
  orders for all \(D\). A comparison of sizes was examined on 25 December
  2026 and gave nothing: the primes above \(D\) available to the about
  \(D/2\) integers \(Dm+3+i\) are those dividing about \(1.5\,D\) integers
  \(m+k\), and the product of the latter is the larger one as soon as
  \(m\) exceeds about \(\sqrt D\). This is an estimate, and not a proof
  that no argument by size exists. The literature on integers with prescribed prime
  factors was not consulted. The lower shifts \(1\le i\le(D-1)/2\) and the
  middle shift would give further conditions, but there the first-order
  computation decides nothing and the resultant shows further factors.
  Second, the comparison of two consecutive orders at each root. The
  theorem on the circles needs \(X<1\), which holds only from \(D=63\) on
  with the bounds of this note. The section on the chord reaches \(D=24\)
  by three changes: exact traces for the first sixteen coefficients, an
  annulus from the theorem of Rouché, and the derivative along the chord
  in place of absolute values. Its margin at \(D=24\) is 0.0129. There
  \(v_1-v_2=0.017\), while the derivative at the roots computed is at least
  \(0.474\,|z-1|^2\), so the bounds lose most of what is there. The
  argument was not tried below \(D=24\), where the target is settled by
  other means. At the roots themselves the comparison of the last section
  fails at the order 60 for \(D=3\) and \(D=4\). The inequality (7) is a further candidate for the integers
  \(D\ge4\). It held in every case computed and fails for \(D=2\) and
  \(D=3\), and it would need estimates of \(H_m\) uniform in \(m/D\).
  Third, the criteria with primes. With the disc of radius
  \(2Dm+4\) for the roots of \(P_m\) and the primes below the window, the
  product of the primes exceeds the bound of the criterion from \(6D\) on
  for \(D\ge24\), from \(4D\) on for \(D\ge100\), and for every fixed
  \(t>2\) from \(tD\) on once \(D\) is large. Measured for
  \(24\le D\le100\), the last order at which it is below the bound lies
  between \(2.33\,D\) and \(2.65\,D\). A criterion that bounds \(|b|\)
  on a disc around 0 cannot apply where
  \((m+1)(1+\ln D)\le(D-1)\ln(Dm)\), which is \(m\le1.71\,D\) at \(D=100\)
  and tends slowly to \(m\le2D\): there the product of the primes is below
  \(|b(0)|\). A finer use of the resultant of \(g\) and \(b\), which is the
  product of \(b\) over the roots of \(g\) only, was not tried. None of
  this removes the condition that \(b\) and \(\tilde\gamma\) are coprime.
  The statements proved with primes alone that are valid for all \(D\)
  are those for a fixed order: \(m\le200\), by one prime for each order,
  and \(m\le p_D-3\). One prime for an order settles all integers \(D\) at
  once, so such a prime at every order would give the target in two
  variables by one method. Their existence at every order is not proved. The search is
  cheap and the proportion found suggests that it succeeds, but it
  proceeds one order at a time.
- A route that does not work as it stands: positivity of the coefficients
  of the resultant \(R_{2,m}\) in \(D-2\) at every order, from a formula
  without subtractions. It fails at \(m=25\), and with the two parameters
  \(u\), \(w\) as well. The resultant is nonnegative for real
  \(D>1-\frac2{m+1}\), and a proof for all orders would have to exclude a
  zero at an integer \(D\). By P3 the cofactor of \(D^2\) in \(R_{2,m}\) is
  irreducible over \(\mathbb Q\) for \(2\le m\le30\). For general \(m\)
  this is open. A nonzero integer zero of \(R_{2,m}\) divides \(E_{2,m}\),
  by the section on integer top degrees.
- For \(D=3\) the resultant of \(b\) and
  \(\tilde\gamma\) is
  \(-(m+1)(3m+4)\). For \(4\le D\le10\) it is a product of linear factors
  with negative roots and one irreducible factor, of degree 3, 7, 12, 18,
  26, 35, 46. Orders \(m<D-1\) have no window prime.
- With \(q\) and \(M\) free, the resultant of \(b_r\) and \(\tilde\gamma_r\)
  has, besides linear factors, one further factor of degree 4, 8, 14, 21 in
  \(q\) for \(r=3,4,5,6\) in a scratch computation. Its coefficients have
  mixed signs after the shifts tried, so positivity does not exclude integer
  points \(q>M\ge1\) on it.
- A route that does not work as it stands: if the roots of \(P_m\) and of
  \(b\) lay in opposite half-planes, no common factor could divide \(b\),
  and the coprimality of \(b\) and \(\tilde\gamma\) would not be needed. By
  part I of the computation \(b\) has roots in the left half-plane from
  \(D=6\) on. A finer separation was tried in scratch only, at 17 pairs
  with \(4\le D\le40\). No root of \(b\) was a root of \(P_m\). But from
  \(D=12\) on the roots of \(b\) lie on both sides of the circle of the
  lemma, and the least distance between the two sets, relative to the size
  of the roots, is 1.67 at \(D=4\), \(m=6\), between 0.08 and 0.17 for
  \(D=8,12,20\), about 0.05 for \(D=30\) and 0.02 at \(D=40\), \(m=100\). So
  no separation uniform in \(D\) is visible.
- More than two variables and \(D\ge4\). The bound \(D-2\) holds at every
  order with a window prime, but in the analogue of the exact identity the
  constant \(K_m\) becomes a polynomial of degree \(n-2\), and the criterion
  was not worked out. The orders up to ten are settled for every \(D\) and
  \(n\) in the section on fixed orders, and the orders
  \(n-1\le m\le p_D-n-1\) by the corollary on the largest prime factor.
  The proof of the proposition on one prime for an order works for every
  \(n\) and \(m\ge n\) with a prime \(p>m+n\). No such prime was computed
  for \(n\ge3\).
- \(D=2,3\) and \(n\ge13\): for each \(n\) only finitely many small orders
  have no window prime; they were not examined.
- Several perturbation terms, and other single terms such as
  \(S^D+c\,x_1^{D-1}\), are not treated.
- The computations were not replayed independently, and there is no review
  of this note.
