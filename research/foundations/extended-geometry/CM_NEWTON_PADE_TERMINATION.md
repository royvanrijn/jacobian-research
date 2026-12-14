# From Padé denominators to fractional termination on two real multiplication families

An approximation at a cusp can detect a zero on a smooth fiber. To use
that zero in a product formula, we want divisibility of **the same short
list of algebraic numbers** for many primes. The extra datum needed from
the rational approximation is the degree counted with multiplicity.
We give a criterion for passing between the two descriptions and apply
it to the genus-two families over \(W_{13}\) and one component of
\(W_{17}\).

In the usual double-cover coordinate \(t\), one Cartier entry has degree
about \(3p/2\). Put \(u=t/(1+t)^2\) and rescale the differentials.
Now **both** entries have degree below \(p\). The following table gives
the exact degree \(k_j\) with multiplicity. Label \(j\) refers to
\(x^{j-1}dx/y\). Use a place over \(p\ge5\) in
\(K=\mathbf Q(\sigma)\), \(\sigma^2=D\in\{13,17\}\), with \(p\ne D\)
and \((D,p)\ne(13,7)\).

| Splitting in \(K\) | \(k_1\) | \(k_2\) |
|---|---|---|
| Split | \(\lfloor3(p-1)/4\rfloor\) | \(\lfloor(p-1)/4\rfloor\) |
| Inert | \(\lfloor(p-3)/4\rfloor\) | \(\lfloor(3p-1)/4\rfloor\) |

At an ordinary point of the **differential equation** (a point where its
leading coefficient is a unit), the failure test takes three consecutive
Taylor coefficients for label 1 and four for label 2. For instance take
\(D=17,\ p=13,\ \sigma\equiv2,\ b=4\). The second normalized Hasse
polynomial is \(1+7u+8u^2+u^3\), zero at \(b\). The solution with value
zero and derivative one at \(b\) starts, modulo 13, with
\(0,1,10,7,0,0,0,0\). Its coefficients of orders 4 through 7 are
\(78,143,13,39\bmod 169\) using \(\sigma\equiv132\). The whole block
is divisible by 13 exactly once.

## What the approximation supplies

[Bogo and Li, Theorem 4, Lemma 4 and Corollary 2](https://arxiv.org/pdf/2601.16944v1)
treat a noncompact genus-zero curve in a Hilbert modular variety with
the specified integral model and normalized integral cusp solutions.
Outside the exceptional set, their \([e-1,e]\) approximant at
\(J=t^{-1}=\infty\) for
\(t-2t^2(y'_j/y_j)/(\chi(Y)\lambda_j N)\) has denominator reducing to
the monic partial Hasse polynomial of the **reduced locus**, at its
actual degree \(e\). They relate the denominators to orthogonal
polynomials. Their §5.3 illustrates the large degree on the double cover
of \(W_{17}\). The proof in §4 passes through a rational logarithmic
derivative. We work directly with that derivative, in a different
coordinate and differential basis. This avoids assumptions about the
normalizing constants and about which points are sent to infinity.

**Proposition (multiplicities from Padé data).** Let \(Y(0)=1\) be
a power series integral at a finite place of residue characteristic
\(p\), over a number field. Write \(F=Y'/Y\), and use bars for reduction.
Suppose \(\bar F\) is proper rational with only simple poles \(a\)
over the algebraic closure, all residues in \(\mathbf F_p^\times\).
Include the zero function with no poles. Recover the representatives
\(m_a\in\{1,\ldots,p-1\}\) of the residues, and put
\[
 e=\#\{a\},\qquad k=\sum_a m_a,\qquad
 Q=\prod_a(1-u/a),\qquad H=\prod_a(1-u/a)^{m_a}.
\]
Then \(\bar Y=H\,T(u^p)\) for a unit series with \(T(0)=1\).
The inequality \(k<p\) is necessary and sufficient for a polynomial
of degree below \(p\), constant term one, to have logarithmic derivative
\(\bar F\). In that case the polynomial is the truncation of \(\bar Y\)
through degree \(p-1\). If a reduced linear differential operator
annihilates \(\bar Y\), it also annihilates \(H\).

The normalized \([e-1,e]\) Padé denominator of \(F\) at zero exists,
is integral at the place, and reduces to \(Q\). Equivalently its
reversal is monic orthogonal to \(1,X,\ldots,X^{e-1}\) for the
functional \(X^i\mapsto [u^i]F\). For \(e=0\) take denominator one.
There is no positivity assertion.

**Proof.** The factors descend since Frobenius preserves the
multiplicities. Partial fractions give \(\bar F=H'/H\), so
\((\bar Y/H)'=0\). This proves the factorization and the operator
assertion by the product rule. Any polynomial with this logarithmic
derivative must have order congruent to \(m_a\) at every pole and
order divisible by \(p\) elsewhere. This proves minimality and uniqueness
below \(p\).

Write \(\mu_i=[u^i]F\). The reduced Hankel matrix
\((\bar\mu_{i+j})_{0\le i,j<e}\) factors as the Vandermonde matrix on
\(a^{-1}\), the diagonal with entries \(-m_a/a\), and the transpose
of the Vandermonde matrix. Thus its determinant is a unit before
reduction. Solving for a denominator \(q(0)=1\) of degree at most \(e\)
by killing coefficients \(e,\ldots,2e-1\) in \(qF\) uses precisely this
matrix with columns reversed. Modulo the place \(Q\) solves the system.
The same equations express orthogonality of \(X^e q(1/X)\). All larger
Hankel determinants vanish after reduction by the same factorization.
\(\square\)

A finite Padé fit alone cannot certify the full rational identity.
For the two examples below a residue calculation proves it to all orders.

## A test at a fixed fiber

**Theorem (fixed-center termination).** Over a number field let
\[
 \mathcal L=A(u)\partial_u^2+B(u)\partial_u+C(u),\qquad
 \deg A=\ell\ge2,\quad \deg B\le\ell-1,\quad \deg C\le\ell-2.
\]
At a finite place of residue characteristic \(p\) assume integral
coefficients, \(A(0)=0,\ A'(0)=B(0)=1\), and a reduced polynomial
solution \(H(0)=1\) of degree \(k<p\). For instance the preceding
proposition supplies one if \(\mathcal L Y=0\) and \(k<p\).
Fix an integral center \(b\) with \(A(b)\) a unit. Define in
characteristic zero
\[
 \mathcal L Z=0,\quad Z(b)=0,\quad Z'(b)=1,\qquad
 Z=\sum_{i\ge0}z_i(u-b)^i .
\]
For every \(k<n\) with \(n+\ell\le p\),
\[
 H(\bar b)=0\quad\Longleftrightarrow\quad
 \bar z_n=\cdots=\bar z_{n+\ell-1}=0.                         \tag{1}
\]
In fact failure forces \(\bar z_i=0\) for **all** \(k<i<p\).

**Proof.** At \(b\) the coefficient to divide by in solving for
\(z_i\) is \(i(i-1)A(b)\) for \(2\le i<p\). Thus the first \(p\)
coefficients are integral. The same uniqueness shows a zero of \(H\)
there must be simple. At a zero the reduction through degree \(p-1\)
is \(H/H'(\bar b)\) expanded at \(\bar b\). Conversely truncate \(Z\)
before order \(n\). If the block vanishes, the residual under
\(\mathcal L\) vanishes modulo the place through order \(n+\ell-3\).
Its degree is at most \(n+\ell-3\). Thus we have a polynomial solution
with slope one. At zero the equation for the coefficient of order \(i\)
uses \(i^2\) from the coefficient of \(u^{i-1}\), a unit for
\(1\le i<p\). All polynomial solutions below degree \(p\) are therefore
multiples of \(H\). Evaluating at \(\bar b\) proves (1). \(\square\)

**Corollary (from rational approximation to a block).** Under the
hypotheses of the proposition for a solution \(Y\) of this operator,
suppose \(k<p\). At the same eligible centers and indices, vanishing of
the block in (1) is equivalent to vanishing of the normalized Padé
denominator at \(\bar b\) after reduction. Indeed \(H\) and \(Q\)
have the same zeros, and the proposition supplies precisely the
polynomial solution required in (1). When starting from the series
in Bogo–Li (26), first undo the affine change of the logarithmic
derivative, at places where the scalar is a unit. One still needs to
check the hypotheses in the differential basis and coordinate used.

For one fixed \(n\) and center, (1) means divisibility of the fractional
ideal generated by the same \(\ell\) coefficients at every eligible
place. The position of that block can be chosen independently of the
prime inside the stated range.

## The two quintics and their equations

Let \(g_t(X)\) be [Bouw–Möller (10)–(11)](https://arxiv.org/pdf/0710.5277v1)
for 13 and the factored [Bogo–Li (34)](https://arxiv.org/pdf/2601.16944v1)
for 17. These equations specify the choice of conjugate and signs.
For the geometric identifications see Bouw–Möller §7, Propositions
8.1, 8.3, 8.5 and the paragraph following the proof of 8.5, and
Bogo–Li §5.3. Bouw–Möller §9, especially Definition 9.4, Lemmas 9.5,
9.7, 9.9 and Remark 9.10, already relate Cartier coefficients and
polynomial solutions on the covers. Their quotient coordinate after
Proposition 8.3 gives \(s=(t^2+1)/(2t)\), hence \(u=1/(2(s+1))\).
For a direct precedent treating reciprocity at 17 see also the
[online proof for \(\Pi_{17}\), Theorems 1–2](https://itsdavis.com/solved-conjectures/results/bogo-li-pi17-partial-hasse/proof/).
We use the explicit models and give the arithmetic argument here.

Set
\[
 u=\frac{t}{(1+t)^2},\qquad f(x,u)=(1+t)^{-5}g_t((1+t)x),
 \qquad y^2=f(x,u).
\]
Each reciprocal pair \(t^i+t^{w-i}\) of weight \(w=5-h\) in
\([X^h]g_t\) becomes \(u^i P_{w-2i}\), where
\(P_0=2,\ P_1=1,\ P_n=P_{n-1}-uP_{n-2}\), counting a middle monomial
only once. This follows by taking power sums of \(t/(1+t),1/(1+t)\).
Thus \(2\deg_u[x^h]f\le5-h\). For finite \(u\) the change of variables
over the algebraic closure scales each differential separately.
The point over \(t=-1\) goes to infinity.

Here are the operators on the quotient. Write
\(U=u(1-4u)(1-Lu),\ V=1-Mu\), and set
\[
\begin{aligned}
 (A_1,B_1,C_1)&=(U,U',c+\tfrac{15}{16}([u^3]U)u),\\
 (A_2,B_2,C_2)&=(UV,U'V+MU,h+vu+\tfrac3{16}([u^4](UV))u^2).
\end{aligned}
\]
Use \(\mathcal L_j=A_j\partial_u^2+B_j\partial_u+C_j\).

| Constant | \(D=13\) | \(D=17\) |
|---|---|---|
| \(L\) | \(2-71\sigma/128\) | \((1151-217\sigma)/64\) |
| \(M\) | \((91-28\sigma)/48\) | \((119+95\sigma)/128\) |
| \(c\) | \((15\sigma-120)/64\) | \((15\sigma-105)/16\) |
| \(h\) | \((3\sigma-42)/64\) | \((5\sigma-27)/8\) |
| \(v\) | \((6468-1785\sigma)/2048\) | \((4153-815\sigma)/128\) |

**Lemma (quotient identities).** At the stated places \(UV\) has four
distinct roots and unit leading coefficient. The discriminant of \(f\)
in \(x\) is a unit times \(u^a(1-4u)^2(1-Lu)^b\), with
\((a,b)=(4,4)\) for 13 and \((5,3)\) for 17. For \(j=1,2\) there is
an integral polynomial \(R=R_j(x,u)\) satisfying
\[
 x^{j-1}\big(A_j(3f_u^2-2ff_{uu})-2B_jff_u+4C_jf^2\big)
       =4R_x f-6R f_x .                                      \tag{2}
\]
At zero \(f(x,0)=(x-r)^2(x-s)^2(x-w)\), now using \(s\) for the
second double root. The following data satisfy
\[
 q=r/s=-\delta^2/N,\quad (r-w)/(s-w)=\delta^2,\quad
 \operatorname{Nm}(\delta)=-N .
\]

| | \(D=13\) | \(D=17\) |
|---|---|---|
| \(r\) | \((33-9\sigma)/4\) | \(3\sigma+13\) |
| \(s\) | \((5\sigma-19)/4\) | \(-(7\sigma+33)/4\) |
| \(w\) | \(2\sigma-8\) | \(-(5\sigma+25)/2\) |
| \(\delta\) | \((1-\sigma)/2\) | \((1+\sigma)/2\) |
| \(N\) | 3 | 4 |

**Verification.** These are finite identities over \(K\).
The [exact calculation](verify_cm_newton_pade_termination.py) in
`family`, `equations` and `identities` expands the two quintics,
checks the discriminant by polynomial equality and tests the norms of
\(L,M,L-4,M-4,L-M\), the discriminant scalar and
\(rs(r-s)(r-w)(s-w)\) for unit status. For (2) take the eight columns
\(4(x^i)'f-6x^i f_x\), \(0\le i\le7\), in the basis through degree 11.
Solve against the displayed left side over \(K(u)\), coerce back to
\(K[u]\), and multiply out (2). All rational denominators in the
power basis for \(f,A_j,B_j,C_j,R_j\) involve only 2 and 3. This
verifies the identities before reduction. \(\square\)

## Cartier support and exact degrees

**External input (Cartier convention).** For a smooth genus-two
quintic in odd characteristic over a perfect field set
\(m=(p-1)/2,\ h_{ij}=[x^{ip-j}]f^m,\ 1\le i,j\le2\). The matrix of
Cartier acting on columns of the differential basis above has entries
\(h_{ij}^{1/p}\). Over a finite field the Jacobian is ordinary exactly
when the matrix is invertible. See
[Achter–Howe, corrected v5, §§2.2, 2.5 and 3.1](https://arxiv.org/pdf/1710.10726v5).
Indeed the product for the linear iterate includes the Frobenius twists,
each invertible exactly when the original matrix is. Its characteristic
polynomial gives the degree-two part of the ordinary test modulo \(p\).
All points over the algebraic closure of a finite field descend to a
finite extension.

**Lemma (one supported row).** For each \(j\) just one entry of the
column is a nonzero polynomial. Its row is \(i(j)=j\) at split primes
and \(i(j)=3-j\) at inert primes. Normalize it by
\(H_j=h_{i(j),j}/h_{i(j),j}(0)\). Then
\[
 \mathcal L_j H_j=0,\qquad
 \deg H_j\le k_j=\left\lfloor d_j/2\right\rfloor,\quad
 d_j=5m-i(j)p+j .
\]
On a smooth finite fiber, Cartier kills differential \(j\) precisely at
\(H_j=0\), and the Jacobian is ordinary precisely off \(H_1H_2=0\).
At inert primes the labels are exchanged by Cartier.

**Proof.** Weight gives \(\deg_u h_{ij}\le\lfloor(5m-ip+j)/2\rfloor<p\).
Multiply (2) modulo the place by \(f^{m-2}/4\). Since \(m\equiv-1/2\),
this gives
\[
 \mathcal L_j(x^{j-1}f^m)=\partial_x(R_j f^{m-1}).
\]
Extraction at \(x^{ip-1}\) annihilates the right side. By uniqueness
at the cusp in (1), the constant coefficients decide which entries
vanish identically.

In \(x^{j-1}f(x,0)^m\) put \(x=r+z\) and take \([z^{p-1}]\). Its
degree is less than \(3p-1\). Modulo \(p\), only \(x^{p-1}\) and
\(x^{2p-1}\) contribute by the binomial theorem. Hence
\[
 h_{1j}(0)+r^p h_{2j}(0)=r^{j-1}(r-s)^{p-1}(r-w)^m .
\]
Do the same at \(s\). Both right sides are units, with ratio
\(q^{j-1}\delta^{p-1}\). At a split place this is \(q^{j-1}\) and
\(q^p=q\). At an inert place \(\delta^p=-N/\delta\), giving
\(q^{j-2}\) and \(q^p=q^{-1}\). Thus the ratio is either 1 (only
the first row survives) or \(q^p\) (only the second survives).
They differ since \(r-s\) is a unit. The matrix criterion gives
the assertions on fibers. \(\square\)

**Theorem (exact termination degrees).** Both degrees in the opening
table are attained at every stated place. The polynomial \(H_1\) is
squarefree. The only possible multiple zero of \(H_2\) is \(1/M\),
and if present it has order two. Neither polynomial vanishes at a
root of \(U\).

**Proof.** Return to the cover. The entry there is
\((1+t)^{d_j} h_{i(j),j}(u)\), by scaling \(X=(1+t)x\).
Its order at \(t=-1\) is exactly \(d_j-2\deg H_j\). We show the
order is at most one.

Write \(g=g_{-1}\), \(\dot g=(\partial_tg_t)_{t=-1}\).
Here \(g\) is squarefree. For \(j=1,2\) take the remainder
\(S_j=X^{j-1}\dot g/g'\bmod g\) of degree below five and write
\[
 -X^{j-1}\dot g=2g W_j+2g S'_j-S_jg'.
\]
The polynomials \(1,X,W_1,W_2\) are a basis through degree three.
To check this, `identities` evaluates \(g,\dot g\) term by term
from \(t^i(1+t)^{5-h-2i}X^h [u^ix^h]f\). It checks the unit
discriminant, division, degrees and integrality. The norm of the
determinant of the two rows \(([X^2]W_j,[X^3]W_j)\) is
\(-2^{16}7^2/(3^3 13^3)\) for 13 and \(-3^2/(2^{29}17^3)\) for 17.

Over the algebraic closure of the residue field the map
\[
 P\longmapsto ([X^{ip-1}]P g^m)_{i=1,2},\qquad \deg P\le3,
\]
has rank two. Indeed a kernel element admits a polynomial primitive
\(B'=P g^m\) of degree \(\deg B\le 5m+4<3p\), since the only
obstructing coefficients vanish. Evaluate \(B\) at the five roots
of \(g\), modulo the evaluations of \(1,X^p,X^{2p}\). The quotient
has dimension two by Vandermonde and the class is well defined.
If it is zero, subtract a combination of these powers to make \(B\)
vanish at all five roots. At each root its order is at least \(m+1\)
because its derivative vanishes to order at least \(m\) and \(m<p\).
This would require degree at least \(5m+5\) unless \(B=0\). Thus the
kernel injects into a space of dimension two, proving the rank.

The images of \(1,X\) are the two columns at \(-1\). The images
of \(W_j\) are their respective derivatives, as multiplication of
the identity for \(-X^{j-1}\dot g\) by \(g^{m-1}/2\) discards just
\(\partial_X(S_j g^m)\) under extraction. These four images span.
Each column and its derivative are supported on the same row,
different for the two columns. Neither pair can vanish together.
This proves the degree assertion, including odd \(d_j\).

Finally a zero of order \(0<a<p\) at a root of \(U\) would force
\(a^2=0\bmod p\) by the lowest coefficient of the equation. At
\(1/M\) the second equation has \(B_2=-A_2'\) at that point, giving
\(a(a-2)=0\bmod p\). Everywhere the leading coefficient is nonzero
a zero must be simple by initial-value uniqueness. \(\square\)

## Reconstructing the failure loci

**Theorem (cusp and Padé tests).** Let \(Y_j(0)=1\) be the unique
characteristic-zero power series solution of \(\mathcal L_j Y_j=0\)
at zero. It is integral at all stated places. For
\((Y,H)=(Y_1,H_1),(Y_2,H_2)\) or \((Y_1Y_2,H_1H_2)\) one has
\[
 \bar Y=H\,T(u^p),\qquad
 \overline{Y'/Y}=H'/H,\qquad
 [\bar Y]_{<p}=H,\qquad T(0)=1 .
\]
Thus the Padé denominator for \(Y'/Y\) at the actual radical degree
\(e\) reduces to the radical of \(H\) normalized at zero. For the
individual labels,
\[
 e_1=k_1,\qquad e_2=k_2-\mathbf1_{H_2(1/M)=0}.
\]
In particular the Hankel determinant of size \(k_2\) vanishes modulo
the place exactly in the exceptional case. For the product one must
also remove common roots.

**Proof.** Expand \(f^{-1/2}\) in \(u\) at zero, with coefficients
Laurent series in \(z=x-r\). At \(u=0\) start with
\(1/((x-r)(x-s)\sqrt{x-w})\). All coefficients are integral after
adjoining a square root of the unit \(r-w\), by the binomial series
for exponent \(-1/2\), whose denominators are powers of two.
In \(x^{j-1}f^{-1/2}dx\) the residue at \(z=0\), taken coefficient
by coefficient in \(u\), has constant term
\(r^{j-1}/((r-s)\sqrt{r-w})\), a unit. Dividing (2) by \(4f^{5/2}\)
gives an exact \(x\)-derivative \(\partial_x(R_j f^{-3/2})\).
Taking residues therefore gives a solution, and dividing by its
constant term gives \(Y_j\) by cusp uniqueness.

After reduction use \(f^{-1/2}=f^m(f^{-1/2})^p\). The second factor
has only powers of \(z^p,u^p\). For the residue only the coefficients
at \(z^{p-1},z^{2p-1}\) of \(x^{j-1}f^m\) can enter. Translating as
at the cusp, these are \(h_{1j}+r^p h_{2j}\) and \(h_{2j}\). Both
are constant multiples of \(H_j\), giving the asserted factorization
to all orders. Multiplication works since \(d_1+d_2=2(p-1)\) and
hence \(k_1+k_2\le p-1\). Every positive multiplicity is less than
\(p\), so the proposition applies. \(\square\)

For \(D=17,\ p=31327,\ \alpha=(1+\sigma)/2\), the two reductions
\(\alpha=30425,903\) give \(k_2=7831\) at both places, but
\(e_2=7830,7831\) respectively. This is the quotient version of
[the reported example, Theorem 2](https://itsdavis.com/solved-conjectures/results/bogo-li-pi17-partial-hasse/proof/).
In the first reduction \(t=5839,1631\) both give \(u=1/M\).
The calculation below tests the two gcds directly. A denominator
indexed solely by the expected degree can thus lose uniqueness after
reduction.

## Divisibility away from the singularities

**Corollary (two fixed-center tests).** Fix \(b\) over a number field
containing \(K\), and take places as above where \(b\) is integral
and \(A_j(b)\) is a unit. For the fixed solution \(Z_j\) of (1),
Cartier kills label \(j\) exactly when the block of length
\(\ell=j+2\) vanishes modulo the place, for each
\(k_j<n\le p-\ell\). Equivalently, the reduced Padé
denominator for \(Y'_j/Y_j\) at index \(e_j\) vanishes at \(\bar b\).
For example at split primes label 2 uses
\(n+4\le p\le4n\), and at inert primes label 1 uses
\(n+3\le p<4n+3\).

No such block is identically zero in characteristic zero. At an
unramified place, a vanishing block has minimum valuation **one**
if the integer interval \(k_j<i<n\) contains no root modulo \(p\)
of the corresponding polynomial
\[
 I_1(i)=(i+3/4)(i+5/4),\qquad
 I_2(i)=(i+1/4)(i+3/4).
\]
In particular this holds for the first available block \(n=k_j+1\).

**Proof.** The equivalences follow from (1), the Cartier and degree
calculations and the corollary on rational approximation applied to
the cusp series. For any polynomial of degree \(i\) the term of order
\(i+\ell-2\) under \(\mathcal L_j\) is its leading coefficient times
\([u^\ell]A_j\cdot I_j(i)\), also in the translated coordinate.
Neither polynomial has a nonnegative integer root in characteristic
zero. An exactly zero block would give a nonzero polynomial solution
by the truncation argument, which is impossible.

If the entire block vanished modulo \(p^2\), the truncated polynomial
would solve the equation modulo \(p^2\). Its reduction is a nonzero
multiple of \(H_j\). Descending from \(n-1\) to \(k_j+1\), the
hypothesis forces every coefficient above \(k_j\) to vanish modulo
\(p^2\). At \(k_j\) the coefficient is a unit and \(I_j(k_j)\) has
valuation exactly one. Indeed it vanishes modulo \(p\) by the degree
equation, the factors have distinct roots, and their positive
numerators \(4k_j+c\) are less than \(p^2\) for \(p\ge5\).
This contradicts the equation modulo \(p^2\). \(\square\)

## Scope and reproducibility

Run `sage -python verify_cm_newton_pade_termination.py` from this
directory (SageMath 10.9). Besides the exact identities, for every
allowed prime through 31 and both square roots of \(D\) in the
splitting field the script compares direct quintic powers with the
cusp series and with Padé denominators solved in characteristic zero.
It tests every admissible window at centers in the prime field and
at all roots rational over the residue field, omitting singular
centers of the equation. There are 4,204 windows per family, 108
vanishing for 13 and 117 for 17. It checks the small example modulo
169. At 31327 it computes the two first blocks through order \(p-1\) by the cusp
recurrence and verifies the equations, gcds and the exceptional
second derivative. The finite examples supplement the proof.

For another family, one needs an all-orders logarithmic derivative
identity in the chosen coordinate, the residues including any
contribution from singular points, a degree sum below \(p\), and
uniqueness of the short polynomial solution. The argument for (1)
also works with any cusp recurrence having unit pivots through
order \(p-1\). A squarefree locus by itself supplies no multiplicity
budget. Even the successful quarter-degree tests here leave the
heights of the fixed coefficients and their denominators at smaller
primes to control. The [Dickson density estimate](CM_NEWTON_FRACTIONAL_TERMINATION.md)
uses additional bounds of exactly this kind. These two examples
have real quadratic multiplication and give no density conclusion
for the [real cubic problem](CM_NEWTON_HILBERT_MODULAR_STRATUM_OBSTRUCTIONS.md).
