# Moment windows for a squared sum plus one linear term

Let \(K\) be a field of characteristic zero and let \(\Lambda_n\) be the
factorial functional on \(K[x_1,\dots,x_n]\), with
\(\Lambda_n(x_1^{e_1}\cdots x_n^{e_n})=e_1!\cdots e_n!\). Put
\(S=x_1+\dots+x_n\). This note treats
\[
 f_z=S^2+2z\,x_1,\qquad z\in K .
\]
For \(n=2\) and \(z=2\pi i\) this is Example 2.4 of Long and Le Blanc
([page 5](https://hexagonmath.org/pdf/2612.00058v3#page=5)). There the leading
radial period vanishes, and a first correction shows that every sufficiently
large moment is nonzero. Here the moments are computed exactly. They are tails
of Bessel polynomials, and the irreducibility theorem of Filaseta and Trifonov
gives windows that hold for every \(z\).

- In two and in three variables, no two consecutive positive moments of
  \(f_z\) vanish, for any \(z\in K\). A single moment of any given order
  vanishes for suitable \(z\), so the length two is optimal.
- In \(n\ge2\) variables, no \(\lfloor n/2\rfloor+1\) consecutive positive
  moments of \(f_z\) vanish.
- Without the irreducibility theorem the same recurrence gives the length
  three for \(n=2,3\) and \(\lfloor n/2\rfloor+2\) in general.
- For \(z\ne0\) the Strong Factorial Conjecture asks for the length
  \(\binom{n+1}2+1\), the number of monomials of \(f_z\). Since
  \(\lfloor n/2\rfloor+2\le\binom{n+1}2+1\), the conjecture holds for \(f_z\)
  in every dimension, and this needs no irreducibility theorem. For \(n=2\)
  the
  [note on \(a(x+y)^2+dx+ey+k\)](BINARY_QUADRATICS_WITH_QUADRATIC_PART_X_PLUS_Y_SQUARED_ALL_SUPPORTS.md)
  proved the length four.
- For top degree \(D\ge3\) an exact experiment in three families found no
  pair of consecutive moments with a common zero, and a prime criterion
  proves the corresponding statement for infinitely many orders in one
  family when \(D\ge4\). The
  [note on the two-moment window](FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md)
  proves it at every order for that family with \(D\le23\) in two variables.
  It also proves the length two for \(f_z\) in up to twelve variables,
  without the theorem of Filaseta and Trifonov. The statement is open for
  \(D\ge24\) and for the other two families.
- The proofs use the theorem of Filaseta and Trifonov as stated; its proof
  was not audited. Nothing here was reviewed outside this project, and no
  novelty is claimed.

All statements hold for \(aS^2+d\,x_i\) with \(a\ne0\): it is \(a f_z\) with
\(z=d/(2a)\) after renaming the variables, and the moment of order \(r\) is
multiplied by \(a^r\).

## The moments are tails of Bessel polynomials

For \(N\ge0\) put
\[
 B_N(z)=\frac1{(2N)!}\sum_{j=0}^N\binom Nj(2N-j)!\,(2z)^j .
\]
So \(B_0=1\), \(B_1=1+z\), and \(B_N\) has degree \(N\) and constant term 1.
With the Bessel polynomial
\(y_N(x)=\sum_{j=0}^N\frac{(N+j)!}{2^j(N-j)!\,j!}x^j\),
\[
 B_N(z)=\frac{2^NN!}{(2N)!}\,z^N y_N(1/z).
\]
Write \(M^{(n)}_r(z)=\Lambda_n(f_z^r)\). It is a polynomial in \(z\) with
integer coefficients, of degree \(r\), with leading coefficient \(2^rr!\).
For a polynomial \(P\) and \(k\ge0\) let \(\tau_kP\) be the polynomial with
\(P=P_{<k}+z^k\,\tau_kP\) and \(\deg P_{<k}<k\).

**Lemma (Reduction of the dimension).**

For \(n\ge2\) and \(r\ge0\),
\[
 2z(r+1)\,M^{(n)}_r=M^{(n-1)}_{r+1}-\frac{(2r+n)!}{(n-2)!}.
\]

*Proof.* On monomials one checks
\(\Lambda_n(\partial_iP)=\Lambda_n(P)-\Lambda_{n-1}(P|_{x_i=0})\). Hence
\[
 \Lambda_n\bigl((\partial_1-\partial_2)P\bigr)=\Lambda_{n-1}(P|_{x_2=0})-\Lambda_{n-1}(P|_{x_1=0}).
\]
Now \((\partial_1-\partial_2)f_z=2z\), so
\((\partial_1-\partial_2)f_z^{r+1}=2z(r+1)f_z^r\). The restriction of \(f_z\) to
\(x_2=0\) is the same polynomial in \(n-1\) variables. Its restriction to
\(x_1=0\) is \(S^2\) in \(n-1\) variables. Finally
\(\Lambda_m(S^k)=k!\binom{k+m-1}{m-1}\), because each of the
\(\binom{k+m-1}{m-1}\) monomials of degree \(k\) contributes \(k!\). With
\(m=n-1\) and \(k=2r+2\) this is \((2r+n)!/(n-2)!\). \(\square\)

**Lemma (Moments as Bessel tails).**

For \(n\ge1\) and \(r\ge0\),
\[
 M^{(n)}_r=\kappa_{n,r}\;\tau_{n-1}B_{r+n-1},\qquad
 \kappa_{n,r}=\frac{(2r+2n-2)!\;r!}{2^{n-1}(r+n-1)!}.
\]
In particular \(M^{(2)}_r=(2r+1)!\,\bigl(B_{r+1}-1\bigr)/z\).

*Proof.* For \(n=1\), expanding \((x^2+2zx)^r\) gives
\(\Lambda_1(f_z^r)=\sum_j\binom rj(2z)^j(2r-j)!=(2r)!\,B_r(z)\). Let \(n\ge2\)
and assume the statement for \(n-1\). The previous lemma gives
\[
 2z(r+1)M^{(n)}_r=\kappa_{n-1,r+1}\,\tau_{n-2}B_{r+n-1}-\frac{(2r+n)!}{(n-2)!}.
\]
The left side vanishes at \(z=0\). So the constant on the right is the
constant term of the first term, and the right side is
\(\kappa_{n-1,r+1}\,z\,\tau_{n-1}B_{r+n-1}\). Divide by \(2z(r+1)\), and note
\(\kappa_{n-1,r+1}/(2(r+1))=\kappa_{n,r}\). \(\square\)

**Lemma (The Bessel recurrence).**

For \(N\ge1\),
\[
 B_{N+1}=B_N+\frac{z^2}{(2N+1)(2N-1)}\,B_{N-1}.
\]

*Proof.* Put \(c_N=(2N)!/(2^NN!)\), so \(c_{N+1}=(2N+1)c_N\). The coefficient
of \(z^j\) in \(c_NB_N\) is
\(t_{N,j}=\dfrac{(2N-j)!}{2^{N-j}\,j!\,(N-j)!}\), read as zero for \(j>N\) and
for \(j<0\). The claim is \(t_{N+1,j}=(2N+1)\,t_{N,j}+t_{N-1,j-2}\) for
\(0\le j\le N+1\). After division by
\((2N-j)!/(2^{N+1-j}j!\,(N+1-j)!)\) it reads
\[
 (2N+2-j)(2N+1-j)=2(2N+1)(N+1-j)+j(j-1),
\]
and both sides equal \((2N+1)(2N+2)-(4N+3)j+j^2\). \(\square\)

This is the classical recurrence
\(\theta_{N+1}=(2N+1)\theta_N+z^2\theta_{N-1}\) of the reverse Bessel
polynomials \(\theta_N=c_NB_N\).

## Two and three variables

The theorem of Filaseta and Trifonov
([The irreducibility of the Bessel polynomials](https://people.math.sc.edu/filaseta/papers/besselconj0701.pdf),
J. reine angew. Math. 550 (2002), 125–140) states that \(y_N\) is irreducible
over \(\mathbb Q\) for every \(N\ge1\). Since \(y_N(0)=1\), the polynomial
\(B_N\) is then irreducible over \(\mathbb Q\) of degree \(N\).

**Theorem (Two consecutive moments in two and three variables).**

Let \(n\in\{2,3\}\), \(z\in K\) and \(r\ge1\). Then \(\Lambda_n(f_z^r)\) and
\(\Lambda_n(f_z^{r+1})\) are not both zero.

*Proof.* For \(z=0\) the moments are \((2r+n-1)!/(n-1)!\). Let \(z\ne0\) and
suppose both moments vanish. By the lemma on tails,
\(\tau_{n-1}B_{r+n-1}\) and \(\tau_{n-1}B_{r+n}\) vanish at \(z\). Apply
\(\tau_{n-1}\) to the recurrence with \(N=r+n-1\). Since \(n-1\le2\),
\(\tau_{n-1}(z^2B_{N-1})=z^{3-n}B_{N-1}\). So
\[
 \tau_{n-1}B_{N+1}=\tau_{n-1}B_N+\frac{z^{3-n}}{(2N+1)(2N-1)}B_{N-1},
\]
and \(B_{r+n-2}(z)=0\). By the irreducibility theorem, \(z\) is algebraic over
\(\mathbb Q\) of degree \(r+n-2\).

Let \(n=3\). The degree is \(r+1\). But \(M^{(3)}_r\) is a nonzero polynomial
of degree \(r\) with rational coefficients that vanishes at \(z\). This is a
contradiction.

Let \(n=2\). The degree is \(r\), and \(M^{(2)}_r=(2r+1)!\,(B_{r+1}-1)/z\) has
degree \(r\) and vanishes at \(z\). So it is a rational multiple of \(B_r\).
The coefficient of \(z^j\) in \(B_N\) is \(\binom Nj(2N-j)!\,2^j/(2N)!\), which
is \(1\), \(1\) and \((N-1)/(2N-1)\) for \(j=0,1,2\). So
\[
 B_r=1+z+\cdots,\qquad \frac{B_{r+1}-1}z=1+\frac r{2r+1}\,z+\cdots .
\]
The constant terms force the multiple to be \((2r+1)!\), and then the linear
terms give \(r/(2r+1)=1\). This is a contradiction. \(\square\)

The length two is optimal. The polynomial \(M^{(n)}_r\) has degree \(r\ge1\),
and the moment of order \(r\) vanishes at each of its roots. For example
\(\Lambda_2(f_z)=6+2z\) vanishes at \(z=-3\) and \(\Lambda_3(f_z)=12+2z\) at
\(z=-6\).

**Remark (What the irreducibility theorem adds).**
Without it the proof shows that two consecutive zero moments at orders
\(r,r+1\) force \(B_{r+n-2}(z)=0\). Three consecutive zero moments then force
\(B_{r+n-2}(z)=B_{r+n-1}(z)=0\). By the recurrence, and \(z\ne0\), all earlier
\(B_N(z)\) vanish, down to \(B_0=1\). So the length three needs no
irreducibility for \(n=2,3\).

## Every dimension

**Theorem (Windows in every dimension).**

Let \(n\ge2\) and \(z\in K\). No \(\lfloor n/2\rfloor+1\) consecutive positive
moments of \(f_z\) vanish. Without the irreducibility theorem, no
\(\lfloor n/2\rfloor+2\) consecutive positive moments vanish.

*Proof.* For \(z=0\) every moment is nonzero. Let \(n\ge4\) and \(z\ne0\), and
suppose the moments of orders \(r\) and \(r+1\) vanish. Apply \(\tau_{n-1}\)
to the recurrence with \(N=r+n-1\). Now \(\tau_{n-1}(z^2P)=\tau_{n-3}P\), so
\[
 \tau_{n-1}B_{r+n}=\tau_{n-1}B_{r+n-1}+\frac1{(2N+1)(2N-1)}\,\tau_{n-3}B_{r+n-2}.
\]
Hence \(\tau_{n-3}B_{r+n-2}(z)=0\). By the lemma on tails this says that the
moment of order \(r+1\) of \(f_z\) in \(n-2\) variables vanishes. So \(w\)
consecutive zero moments at orders \(r,\dots,r+w-1\) in \(n\) variables give
\(w-1\) consecutive zero moments at orders \(r+1,\dots,r+w-1\) in \(n-2\)
variables. Induct on \(n\) in steps of two. The base cases \(n=2,3\) are the
theorem above for the first statement and the remark for the second.
\(\square\)

The number of monomials of \(f_z\) with \(z\ne0\) is \(\binom{n+1}2+1\), and
\(\lfloor n/2\rfloor+2\) does not exceed it for \(n\ge2\). So the second
statement contains the Strong Factorial Conjecture for \(aS^2+d\,x_i\) in
every dimension. For \(n=1\) it is the univariate case, treated in the note
cited under related work.

In terms of moments the displayed identity is a linear relation with constant
coefficients, valid for \(n\ge3\):
\[
 \frac{M^{(n)}_{r+1}}{\kappa_{n,r+1}}=\frac{M^{(n)}_r}{\kappa_{n,r}}
 +\frac{M^{(n-2)}_{r+1}}{(2N+1)(2N-1)\,\kappa_{n-2,r+1}},\qquad N=r+n-1 .
\]
For \(4\le n\le12\) the length two holds, by the
[note on the two-moment window](FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md).
For \(n\ge13\) it is not known whether the length \(\lfloor n/2\rfloor+1\)
can be improved. The computation below found no two consecutive moments
with a common zero for \(n\le8\).

## The radial limit

The coefficient of \(z^j\) in \(B_N\) is
\(\frac1{j!}\prod_{i=0}^{j-1}\frac{2N-2i}{2N-i}\). It increases to \(1/j!\) as
\(N\to\infty\). So \(B_N(z)\to e^z\) for every complex \(z\), and
\[
 \frac{\Lambda_2(f_z^r)}{(2r+1)!}=\frac{B_{r+1}(z)-1}z\ \longrightarrow\ \frac{e^z-1}z .
\]
This is the limit \(\int_0^1e^{zt}\,dt\) of Theorem 2.1 of Long and Le Blanc
for \(n=D=2\). It vanishes exactly at \(z\in2\pi i\,\mathbb Z\smallsetminus\{0\}\),
which contains the value of their Example 2.4. At these \(z\) the limit gives
no information, and the theorem on two consecutive moments still applies.

## Top degree at least three

Let \(D\ge2\). In two variables, with \(S=x+y\), consider
\[
 f=S^D+c\,x^aS^b,\qquad a\ge1,\quad a+b<D .
\]
Three families were tested: \((a,b)=(1,D-2)\), \((D-1,0)\) and \((1,0)\). For
\(D=2\) each of them is \(S^2+cx\). In the first family the lower term has
degree \(D-1\) and is linear on the simplex, so its radial limit is the same
function \((e^z-1)/z\) of \(z=c/D\) for every \(D\).

**Lemma (A closed formula in two variables).**

\(\Lambda_2(x^iS^k)=\dfrac{(i+k+1)!}{i+1}\). Hence
\[
 \Lambda_2\bigl((S^D+c\,x^aS^b)^m\bigr)=\sum_{i=0}^m\binom mi\frac{\bigl(Dm-(D-a-b)i+1\bigr)!}{ai+1}\,c^i .
\]

*Proof.* \(\Lambda_2(x^iS^k)=\sum_j\binom kj(i+j)!\,(k-j)!=k!\,i!\sum_{j=0}^k\binom{i+j}i=k!\,i!\binom{i+k+1}{i+1}\).
The term of \(f^m\) with \(c^i\) is \(\binom mi x^{ai}S^{D(m-i)+bi}\).
\(\square\)

**Proposition (A prime criterion for the family with a linear angular term).**

Let \(D\ge3\), \(f=S^D+c\,xS^{D-2}\) with \(c\in K\), and \(m\ge1\). If a prime
\(p>m+D-1\) divides \((D-1)m+2\), then \(\Lambda_2(f^m)\) and
\(\Lambda_2(f^{m+1})\) are not both zero. For every \(D\ge4\) there are
infinitely many such \(m\). For \(D=3\) there is none.

*Proof.* Put \(q_m=(D-1)m+2\). The closed formula gives
\[
 \Lambda_2(f^m)=\frac{((D-1)m+1)!}{m+1}\,P_m(c),\qquad
 P_m(c)=\sum_{k=0}^m\binom{m+1}k\,q_m(q_m+1)\cdots(q_m+k-1)\,c^{m-k}.
\]
So \(P_m\) is monic with integer coefficients. If \(p\mid q_m\), every
coefficient with \(k\ge1\) is divisible by \(p\), and \(P_m\equiv c^m\) modulo
\(p\). The constant term of \(P_{m+1}\) is
\((m+2)\prod_{j=0}^m(q_m+D-1+j)\). Modulo \(p\) its factors are \(m+2\) and
\(D-1+j\) for \(0\le j\le m\). They lie between \(2\) and \(m+D-1<p\), so the
constant term is prime to \(p\).

Suppose \(c_0\in K\) is a common zero of \(P_m\) and \(P_{m+1}\). It is an
algebraic integer. Let \(\mathfrak p\) be a prime above \(p\) in the ring of
integers of \(\mathbb Q(c_0)\). From \(P_m(c_0)=0\) we get
\(c_0^m\in\mathfrak p\), so \(c_0\in\mathfrak p\). Then \(P_{m+1}(c_0)=0\) puts
the constant term of \(P_{m+1}\) in \(\mathfrak p\cap\mathbb Z=p\mathbb Z\).
This is a contradiction.

Let \(D\) be even. Then \(q_m\) is prime for infinitely many \(m\), by
Dirichlet's theorem, and \(q_m>m+D-1\). Let \(D=2e+1\) with \(e\ge2\). Then
\(q_m=2(em+1)\), and \(em+1\) is prime for infinitely many \(m\). It exceeds
\(m+D-1\) for \(m\ge4\). For \(D=3\), \(q_m=2(m+1)\) has no prime factor above
\(m+1\). \(\square\)

The criterion applies to 38, 33, 41, 36 and 41 of the orders \(m\le80\) for
\(D=4,\dots,8\). The orders it reaches have density zero.

## Computations

**Computation (Exact checks and an experiment in degree at least three).**

The script
[`squared_sum_one_linear_windows.gp`](squared_sum_one_linear_windows.gp)
ran in 14 seconds on one core with PARI/GP 2.15.4. Its output is
[`squared_sum_one_linear_windows.txt`](squared_sum_one_linear_windows.txt).
All arithmetic is exact. No check failed.

*Checks of proved statements.*

- The closed formula against direct expansion of \(f^m\): 60 cases in two
  variables (\(D\le5\), \(m\le5\)) and 24 in three (\(D\le3\), \(m\le4\)).
- The relation to \(y_N\) and the recurrence for \(N\le220\). The reduction
  of the dimension, the tail formula with \(\kappa_{n,r}\), and the linear
  relation of the theorem in every dimension, for \(n\le8\) and \(r\le60\).
  The two-variable formula and the coefficients used in the proof for
  \(r\le200\).
- Consecutive moment polynomials are coprime for \(n=2,3\) and orders up to
  400. \(B_N\) is irreducible for \(N\le60\).
- The prime criterion at the 189 pairs \((D,m)\) with \(4\le D\le8\),
  \(m\le80\) to which it applies: the congruence, the constant term, and
  coprimality.
- Six inputs built to fail were rejected by the same tests.

*Predictions, written in the script before its first run.*

- P1. For \(D=2\) and \(n=4,\dots,8\), consecutive moment polynomials are
  coprime. Held for all orders up to 400.
- P2. For \(D\ge3\) and the three families, consecutive moment polynomials are
  coprime. Held in two variables for \(D\le10\) and orders up to 200, which
  is 4800 pairs, and in three variables for \(D\le6\) and orders up to 100,
  which is 1200 pairs.
- P3, stated with lower confidence. Every moment polynomial is irreducible
  over \(\mathbb Q\). Held for \(D=2\), \(n=2,3\) and for the three families
  with \(3\le D\le8\) in two variables, at all orders up to 60.

The first run covered orders up to 200 for \(D=2\), up to 80 for \(D\ge3\)
with \(D\le8\), and irreducibility up to order 30 for \(D\ge3\). It showed no
failure. The wider ranges, the three-variable test for \(D\ge3\), three
identity checks and the negative controls were added afterwards, with the
same predictions.

These are finite tests. They prove nothing about other orders, degrees or
families. If every moment polynomial is irreducible, as in P3, then two
consecutive ones are coprime because their degrees differ. So P3 would imply
the length two in every case tested here.

## Related work

- Long and Le Blanc, Exponential Periods and Factorial Moments, version 3.
  Theorem 2.1, Proposition 2.3 and Example 2.4 were read, and the proof of
  Corollary 8.7, which records that \(\Lambda_2((x+y)^2+2\xi x)=6+2\xi\)
  vanishes at \(\xi=-3\). They prove that the moments of Example 2.4 are
  nonzero from some order on. No window is stated there.
- Filaseta and Trifonov. The abstract and the theorem of the introduction
  were read: the polynomial \(\sum_ja_j\frac{(N+j)!}{2^j(N-j)!\,j!}x^j\) is
  irreducible over \(\mathbb Q\) for every \(N\ge1\) and all integers \(a_j\)
  with \(|a_0|=|a_N|=1\). Only the case \(a_j=1\) is used here. The proof was
  not audited. The volume and pages of the journal reference were not checked
  against the journal.
- In this repository, the
  [note on univariate quadratics](UNIVARIATE_QUADRATIC_ALL_SUPPORTS_STRONG_FACTORIAL.md)
  identifies the moments of \(ax^2+bx\) with Bessel polynomials and uses
  their recurrence without irreducibility. The
  [note on all quadratic phases](FACTORIAL_QUADRATIC_EVENTUAL_NONVANISHING.md)
  gives windows of length 74 in two variables and 404 in three, uniformly
  over all quadratics.
- [Edo and van den Essen](https://arxiv.org/abs/1304.3956) state the Strong
  Factorial Conjecture. Sections 1 to 3.1 of the arXiv text were read through
  a fetched copy. They contain no Bessel polynomial and no result on this
  family.
- Two web searches on 25 December 2026 for the Factorial Conjecture together
  with Bessel polynomials found no source that relates the two. This does
  not establish novelty.

## What remains open

- Is the length two valid for \(f_z\) in \(n\ge13\) variables? It says that
  the tails \(\tau_{n-1}B_N\) and \(\tau_{n-1}B_{N+1}\) are coprime. The
  [note on the two-moment window](FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md)
  proves it for \(n\le12\), and in every dimension at the orders \(r\) with
  a prime \(p\) in \(r+n<p\le2r+n\).
- For \(D\ge3\): are consecutive moment polynomials of \(S^D+c\,x^aS^b\)
  coprime? For \(S^D+c\,xS^{D-2}\) in two variables the same note proves it
  at every order when \(D\le23\). The
  [note on a flat top with a linear angular term](FLAT_TOP_LINEAR_ANGULAR_TERM_WINDOWS.md)
  has criteria at single primes for every \(D\) and a three-term recurrence.
  Open: \(D\ge24\), more variables for \(D\ge4\), and the families
  \(S^D+c\,x^{D-1}\) and \(S^D+c\,x\).
- Two different nonzero linear coefficients, \(S^2+dx_1+ex_2\), are not
  treated. In two variables the earlier note gives the length four, and two
  when \(d+e=0\).
- The proof of Filaseta and Trifonov was not audited. There is no independent
  review of this note.
