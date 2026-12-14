# Square-root bounds for hypergeometric levels with growing parameter degree

A single equation at a prime-field input gives all its Frobenius
conjugates for free. We use products of selected conjugates as the
auxiliary functions in the [differential systems method](CM_NEWTON_DIFFERENTIAL_SYSTEMS.md).
The selection depends on sums of local exponents. This gives a
square-root bound for every level of some Gauss and Kummer truncations,
uniformly even for parameters whose conjugates satisfy many linear
relations.

## The estimates

Write \(k=\overline{\mathbf F}_p\). Fix a positive integer \(m\),
take \(p>m\) and define
\[
 G(x)=\sum_{j=0}^{p-m}\frac{(m)_j(\alpha)_j}{j!(\beta)_j}x^j,
 \qquad
 K(x)=\sum_{j=0}^{p-m}\frac{(m)_j}{j!(\beta)_j}x^j .
\]
Here \((z)_j\) is the rising product. These are the truncations of
\({}_2F_1(m,\alpha;\beta;x)\) and \({}_1F_1(m;\beta;x)\).
Use the following ranges.

| Polynomial | Conditions | Parameter degree \(D\) |
|---|---|---|
| \(G\) | \(\alpha,\alpha-\beta\notin\mathbf F_p\) and \(\beta\in\{1\}\cup(k\setminus\mathbf F_p)\) | \([\mathbf F_p(\alpha,\beta):\mathbf F_p]\) |
| \(K\) | \(\beta\notin\mathbf F_p\) | \([\mathbf F_p(\beta):\mathbf F_p]\) |

**Theorem (levels).** For \(H=G\) or \(K\) in these ranges and any
\(z\in k\), let \(N=\#\{u\in\mathbf F_p:H(u)=z\}\).
There is an absolute \(C>1\) such that for every integer \(b\ge1\)
\[
                 N\ll_m C^b\sqrt p+p/D^b .                       \tag{1}
\]
In particular
\[
 \begin{array}{ll}
 D\ge p^\delta,\quad\delta>0\ \text{fixed}
       &\Longrightarrow\quad N\ll_{m,\delta}\sqrt p,\\
 D\longrightarrow\infty
       &\Longrightarrow\quad N\le p^{1/2+o(1)}.
 \end{array}
\]
Take \(b=\lceil\log p/(2\log D)\rceil\). The estimates depend on
the actual degree, independently of the size of the ambient field.
One can take \(C=2\cdot12^8\) in (1). The constant is large.
For numerical use the direct test (5) with the actual exponent
sums is preferable.

For example, take **any** \(\alpha\) of degree
\(\lceil p^{1/10}\rceil\) and \(\beta=1\). This gives \(O_m(\sqrt p)\)
for every level, including zero. For \(m=2\) the coefficients are
\((j+1)(\alpha)_j/j!\) through \(p-2\). The elementary degree test
for two distinct inputs would only force injectivity here once
\(D>p-m-1\). Indeed their difference is a nonzero polynomial in
\(\alpha\) of degree at most \(p-m\) with zero constant term.
It is nonzero by the coefficient of \((\alpha)_1\) in the rising
product basis. Dividing by \(\alpha\) gives the stated threshold.

For these same families one also has \(N\ll_m p^{2/3}\) for all
allowed degrees, by taking a single conjugate below. If the first
\(r\) conjugates of the exponent vector defined below are independent
over \(\mathbf F_p\) in the indicated quotient, the bound is
\(O_{m,r}(p^{(r+1)/(2r+1)})\) for each fixed \(r\).
Thus even two independent conjugates give \(3/5\).

There is an effective intermediate case. Suppose \(\beta=1\)
and \(\alpha\) is normal in degree \(D\) for Gauss, or \(\beta\)
is normal in degree \(D\) for Kummer. Here normal means that all
\(D\) conjugates form a basis over \(\mathbf F_p\). If
\(D\ge1+\lceil(\log_2 p)/2\rceil\), then
\[
                        N\ll_m\sqrt{p\log p}.
\]
This test only requires ordinary linear algebra.

The theorem addresses a subfamily of the Gauss question in
[Ghosh and Ward, v3, Theorem 1.1](https://arxiv.org/pdf/1601.06765v3)
by taking \(\beta=1\). The preprint was [withdrawn](https://arxiv.org/abs/1601.06765).
Its Theorem 1.4 requires a non-prime-field upper Kummer parameter,
so the Kummer ranges differ. Compare the
[earlier bounds and stopping conventions](CM_NEWTON_KUMMER_AND_GAUSS.md).
The large-degree conclusion leaves fixed rational parameters and
fixed quadratic extensions outside its scope. A prime-field
application to the ordinary truncated exponential appears at the end.

## Selecting products by their exponents

Here is a reusable criterion. Let \(H_i\in k[x]\) have degree less
than \(p\). With \(y\) independent of \(x\) assume
\[
 H_i'=q_i(x)H_i+v_i(x,x^p),\qquad
 q_i=\lambda_i+\sum_{\nu=1}^s\frac{u_{i\nu}}{x-a_\nu}.
\]
All displayed scalars are in \(k\), and the \(a_\nu\) are distinct.
For \(A=\prod_\nu(x-a_\nu)\) assume \(Av_i\) is a polynomial
of degrees at most \(d\) separately in \(x,y\), where
\(d\ge\max(1,s)\). Work over \(F=k(y)\), with \(y'=0\). Require a
rational particular solution
\[
          R_i'=q_iR_i+v_i(x,y),\qquad R_i\in F(x),
          \qquad \operatorname{ht}_x R_i\ge p .                    \tag{2}
\]
Height is the maximum of the two degrees in lowest terms.
The pole in this auxiliary rational solution will rule out short
relations. We never need to substitute \(y=x^p\) into \(R_i\).

Attach to \(i\) the additive vector
\[
           w_i=(\lambda_i,\bar u_{i1},\ldots,\bar u_{is})
           \in k\oplus(k/\mathbf F_p)^s .                        \tag{3}
\]
A bar denotes the additive quotient. Write \(\mathcal S_c\) for
all sums of at most \(c\) vectors, repetitions allowed, including zero.

**Lemma (separated products).** Let \(1\le c<p\) and
\(M\le|\mathcal S_c|\). Choose the first \(M\) distinct sums in
graded lexicographic order of their first monomial representatives.
Their exponent vectors form a downward closed set \(\mathcal B\).
If
\[
                 Ma+dM(M-1)/2<p,                                 \tag{4}
\]
then the \(x^jH^\gamma\) for \(0\le j\le a,\ \gamma\in\mathcal B\)
are independent over \(k(x^p)\).

**Proof.** Divisors occur no later in the order. Replacing a divisor
by an earlier representative of the same sum would give an earlier
representative of the product. This proves downward closure.

Use the derivation
\[
           \nabla=\partial_x+\sum_i(q_iT_i+v_i)\partial_{T_i},
             \qquad \mathcal D=A\nabla .
\]
The space on the selected monomials is preserved. Suppose a nonzero
relation \(P\) of \(x\)-degree at most \(a\) over \(F\) exists.
Take consecutive rows \(P,\mathcal DP,\ldots\) in the monomial
basis up to just before the first dependence over \(F(x)\).
Their span \(W\) is stable under \(\nabla\). All rows vanish on
\(y=x^p,T=H\) by the chain rule. If there are \(l\) rows, their
maximal minors have \(x\)-degree at most
\(la+dl(l-1)/2<p\). Every nonzero such minor survives substitution,
since \(1,x,\ldots,x^{p-1}\) are independent over \(k(x^p)\).
In particular, coefficients of any pivot-reduced basis are ratios
of minors of height less than \(p\), and its rows still vanish.

By (2) the basis \(U^\gamma=(T-R)^\gamma\) diagonalizes the
connection, with diagonal entries \(q_\gamma=\sum_i\gamma_i q_i\).
In this basis every stable subspace is a coordinate space. Indeed
reduce a basis of \(W\) at pivot columns. Applying \(\nabla\) to the
row with pivot \(\gamma\) and subtracting \(q_\gamma\) times the row
leaves a vector in \(W\) with all pivot entries zero. A nonzero
off-pivot entry \(f\) at \(\eta\) would satisfy
\(f'/f=q_\gamma-q_\eta\). A rational logarithmic derivative vanishes
at infinity and has residues in \(\mathbf F_p\), contradicting
distinctness of the sums (3).

Let \(J\) be the resulting subset of monomials in \(U\).
If \(\gamma\in J,\ \gamma_i>0\) but \(\gamma-e_i\notin J\),
reduce the same rows in the original \(T\)-basis with pivots \(J\).
The entry in row \(\gamma\) at \(\gamma-e_i\) is exactly
\(-\gamma_iR_i\). Indeed the change of basis is the identity in
each total degree, with corrections only in smaller degrees.
Eliminating lower pivots cannot change that entry. It has height
at least \(p\) since \(0<\gamma_i<p\), contradicting the minor
bound. Thus \(J\) is downward closed. It contains zero, so \(1\)
belongs to \(W\), impossible by pivot reduction and substitution
in the original basis. \(\square\)

## Simultaneous rational targets

**Proposition (simultaneous values).** Impose \(H_i(u)=P_i(u)/Q_i(u)\)
on \(u\in\mathbf F_p\), with \(Q_i(u)\ne0\) and all target degrees
at most \(h\). Put \(L=d+h+1\). Under (2), for every
\(1\le c<p,\ 1\le M\le|\mathcal S_c|\) with
\[
                      4L(c+1)M^2\le p                              \tag{5}
\]
the number of solutions is \(O(L+p/M)\) with an absolute constant.
The number of equations can grow with \(p\).

**Proof.** Put \(B=(c+1)M,\ a=LB,\ t=\lfloor B/4\rfloor\).
For \(B<8\) use the trivial bound. Take a polynomial \(P\) on
the chosen monomials with \(x,y\)-degrees at most \(a,c\).
There are \((a+1)B\) unknowns. For \(0\le j<t\) require
\[
                  (\mathcal D^j P)(x,x,(P_i(x)/Q_i(x))_i)=0
\]
identically. The common denominator \(\prod_i Q_i^{e_i}\) with
\(e_i=\max_{\gamma\in\mathcal B}\gamma_i\) costs at most \(hcM\)
degrees, since \(\sum e_i\le cM\). Differentiation never increases
a monomial exponent in any coordinate. The number of linear
conditions is at most
\[
       t(a+c+hcM+1)+dt(t-1)<(a+1)B .
\]
Indeed \(c+hcM+1\le a\) and \(dB\le a\).
Choose a nonzero solution. By (5), (4) holds, so
\(P(x,x^p,H)\ne0\). Its degree is at most \(a+pc+(p-1)c\).
Off the at most \(s\) poles, each counted input is a zero of
multiplicity at least \(t\), since successive iterates of
\(A(x)d/dx\) vanish there and \(t<p\). Dividing by \(t\ge B/8\)
proves the claim. \(\square\)

In particular, choosing the largest available \(M\) subject to (5)
gives the convenient bound
\[
           \ll L+\sqrt{L(c+1)p}+p/|\mathcal S_c| .                \tag{6}
\]
If even \(M=1\) fails, the middle term covers the trivial estimate
up to a factor two. We can also use this trivial estimate when \(c\ge p\).

## Growth of a cyclic orbit

We need growth even if all conjugates lie on one line over
\(\mathbf F_p\). For a finite subset \(S\) of an additive group
write \(nS\) for the sum of \(n\) copies.

**Lemma (orbit sums).** Let \(V\) be an \(\mathbf F_p\)-space and
\(S\) an orbit of length \(D\) under a linear automorphism.
For \(p\ge17\) and any integer \(b\ge1\), there exists an integer
\(c=c(b)\le C_0^b\), with \(C_0\) absolute, such that
\[
                        |cS|\ge\min(D^b,\sqrt p).                 \tag{7}
\]

**Proof.** We first work in a finite extension field of
\(\mathbf F_p\) with a multiplicative subgroup \(J\) of size \(l\ge2\).
Set \(T=\min(l^b,\sqrt p)\). We show that the sum of **any**
\(c\) nonzero scalar multiples of \(J\) has size at least \(T\).

Put \(S_n=n(J-J)\). If \(s=|S_n|\), then
\[
                     |S_{12n^2}|\ge \frac12\min(s^2,p).           \tag{8}
\]
To see this form \(R=(S_n-S_n)/(S_n-S_n)\) omitting zero
denominators. If it misses an element of \(\mathbf F_p\), there
is a \(\xi\in R\) with \(\xi+1\notin R\), by starting at zero
and adding one. Then \(S_n+(\xi+1)S_n\) has size \(s^2\) by
injectivity on pairs. Otherwise average the number of collisions
in \(S_n+\xi S_n\) over \(\xi\in\mathbf F_p\). The average is
at most \(s^2+s^4/p\), since a nontrivial collision determines
at most one scalar. Cauchy–Schwarz gives (8) for the size of one
such sum. In either case clearing the nonzero denominator puts
the sum inside \(S_{12n^2}\), since
\((J-J)(J-J)\subseteq 2(J-J)\) and at most three products of
\(S_n-S_n\) with \(S_n\) occur.

Start at \(n=1\) and iterate \(n\mapsto12n^2\). Initially
\(|S_1|\ge\max(3,l)\ge2l^{1/4}\). After \(j\) steps (8) gives
at least \(\min(p/2,2l^{2^j/4})\), since \(p/2\) persists.
Take \(j\) minimal with \(2^j\ge8b\), so
\(n=12^{2^j-1}\le12^{16b}\) and \(|S_n|\ge T^{3/2}\).

For a nonempty finite set \(X\) and \(Y=\lambda J,\ \lambda\ne0\),
write \(K_0=|X+Y|/|X|\). By
[Petridis, Theorem 3.1](https://arxiv.org/pdf/1101.3507v3)
there is a nonempty \(X'\subseteq X\) with
\(|X'+nY|\le K_0^n|X'|\) in the additive group of the field.
Then \(|S_n|=|nY-nY|\le K_0^{2n}|X|\). Indeed fix a representation
\(u-v\) of each difference and send it together with \(x'\in X'\)
to \((u+x',v+x')\), injectively. Whenever \(|X|<T\) this gives
\(K_0\ge T^{1/(4n)}\). Starting at \(\{0\}\) and adding any
\(c=4n\) such dilates proves the assertion. It holds trivially
for \(l=1\).

Now (7) is immediate if \(D\ge\sqrt p\), by translation of one
summand. Otherwise the automorphism on the span of \(S\) has
order \(D<p\), hence is diagonalizable after scalar extension.
In an eigenbasis, dropping zero coordinates and rescaling each
remaining coordinate identifies \(S\) additively with the cyclic
group generated componentwise by a tuple of nonzero eigenvalues
in a finite extension. More precisely this is a linear embedding
of the span under which the orbit becomes this multiplicative
group. No multiplicative structure on \(V\) is assumed.

For any finite subgroup \(J_*\) of a product of field unit groups,
the sum of \(c\) arbitrary componentwise unit multiples of \(J_*\)
has size at least \(\min(|J_*|^b,\sqrt p)\). Induct on the number
of coordinates. The first projection has size \(l\) and gives
at least \(\min(l^b,\sqrt p)\) sums by the field case. Fix one
representation for each sum and one lift per summand. In the
remaining coordinates we can vary each lift independently by
the projection kernel of order \(|J_*|/l\). Induction gives at
least \(\min((|J_*|/l)^b,\sqrt p)\) choices in each fiber.
Multiplying proves the assertion and (7). \(\square\)

## Checking the hypergeometric equations

**Proof of the levels theorem.** First take \(m=1\) and write
\(H_1=\sum h_j x^j\). Put \(u=1-\beta\). The exact first-order
equations are
\[
 \begin{array}{c|c|c|c}
 & A & A q & A v(x,y)=V(y)\\ \hline
 G & x(1-x)&u+\alpha x &-u-(\alpha-1)h_{p-1}y\\
 K & x &u+x &-u-h_{p-1}y .
 \end{array}                                                     \tag{9}
\]
Indeed the recurrence is \((j-u)h_j=(j-1+\alpha)h_{j-1}\)
or \((j-u)h_j=h_{j-1}\), respectively. The constant term and
the unmatched power \(x^p\) give the last column. In both cases
the coefficient of \(y\) is nonzero. A particular solution over
\(k(y)(x)\) is
\[
                  R=H_1(x)\frac{V(y)}{V(x^p)} .                   \tag{10}
\]
The ratio has derivative zero. To check height \(p\), let \(r\)
be the unique root of \(V(x^p)\). At zero \(H_1(0)=1\). Away
from the zeros of \(A\), a zero of \(H_1\) at \(r\) of order
\(1\le e<p\) would give order \(e-1\) on the left of
\(AH_1'=AqH_1+V(x^p)\) and at least \(e\) on the right.
At \(r=1\) in the Gauss case such a zero would require
\(e=-u-\alpha\) in the field by leading coefficients, impossible
since \(\alpha-\beta\notin\mathbf F_p\). This proves (2).

The exponents (3), in pole order \(0,1\) or \(0\), are
\[
            w_G=(0,\bar u,\overline{-u-\alpha}),\qquad
            w_K=(1,\bar u).
\]
Conjugate every coefficient by \(p\)-power Frobenius, keeping
\(x\) fixed. If \(H_1(t)=z\) for \(t\in\mathbf F_p\), each
conjugate has the corresponding conjugate value there.
The \(w_i\) are the orbit of \(w\) under the induced linear
Frobenius map. If \(p\nmid D\) their orbit length is \(D\).
Indeed a return modulo the prime field shifts each parameter
by a prime-field element, and a nonzero shift has additive
order \(p\), which would divide \(D\).

For general \(m\), let \(H_j\) denote the polynomial with first
upper entry \(j\), with \(\alpha,\beta\) held fixed when present.
Coefficientwise,
\[
       H_{j+1}=(1+\theta/j)H_j,\qquad \theta=x\,d/dx,\quad j<m .
\]
This also kills the old last term. Using (9) gives
\(H_m=P(x)H_1+Q(x,x^p)\), where \(P\) is rational in \(x\),
\(Q\) is rational in \(x\) and affine in \(y\), of degrees bounded
in terms of \(m\) only. In the recurrence for the multiplier
\(P\mapsto P+(\theta P+xqP)/j\) all terms are regular at zero,
and \(P(0)=\prod_{j=1}^{m-1}(1+u/j)\ne0\). Its only possible
finite pole is at 1. Off \(O_m(1)\) points the equation gives the
rational target \((z-Q(x,x))/P(x)\) for \(H_1\). All excluded
prime-field points for conjugate equations coincide since
Frobenius fixes the input. This keeps the cost independent of \(D\).

For \(p\nmid D\), (7) supplies \(c\le4\cdot12^{16b}\) with
\(|\mathcal S_c|\ge\min(D^b,\sqrt p)\). In (6) this costs
\(O_m(12^{8b}\sqrt p)\) in the middle term and at most
\(p/D^b+\sqrt p\) in the last, giving (1). Primes below 17 are
harmless.
For the single-conjugate estimate, \(w\ne0\) gives \(c+1\)
distinct sums for \(c<p\). More generally \(r\) independent
vectors give at least \(\binom{c+r}{r}\) distinct sums.
Taking \(c=\lfloor p^{1/(2r+1)}\rfloor\) in (6) gives the stated
fixed-\(r\) estimates, with no restriction on divisibility of \(D\).

In the normal case every proper subset of the conjugates is
independent even modulo \(\mathbf F_p\). In fact a linear
combination fixed by Frobenius has all its coefficients equal in
the normal basis, and an omitted coefficient is zero. This applies
to the residue coordinate \(\overline{-\alpha}\) or
\(\overline{1-\beta}\). Taking \(c=\lceil(\log_2 p)/2\rceil\)
such conjugates, just their subset sums give
\(|\mathcal S_c|\ge2^c\ge\sqrt p\), proving the estimate by (6).

### When the orbit shortens

If the orbit of \(w\) still has length \(D\), the same proof works
even if \(p\mid D\). Otherwise a power of Frobenius translates
\((\alpha,\beta)\) by a nonzero pair \((a,b_0)\in\mathbf F_p^2\),
or \(\beta\) by \(b_0\ne0\) for Kummer. Iterating gives the whole
line of \(p\) translated parameters. For any two inputs in the level
of \(H_m\), evaluations at these two inputs agree at every parameter
on that line, since their original values agree. They therefore agree
**as rational functions** of the line parameter \(t\). Multiplication
by \((\beta+b_0t)_{p-m}\) gives a polynomial difference of degree
at most \(p-m\), zero at all \(p\) scalars with the denominator
nonzero at every one.

For Kummer, and for Gauss with \(a=0\), the coefficient at \(t^{-1}\)
at infinity is a nonzero multiple of the input, so the two inputs
coincide. For Gauss with \(b_0=0\), the rising products in
\(\alpha+at\) are independent by their distinct degrees, giving the
same conclusion by the linear term in the rising-product basis.

Finally suppose \(ab_0\ne0\). Write \(v=(a/b_0)x\) at an input
\(x\). The constant term at infinity is
\(\sum_j (m)_j v^j/j!=(1-v)^{p-m}\). For \(m>1\) off \(v=1\)
this equals \((1-v)^{1-m}\) on the prime field and has fibers
of size at most \(m-1\). For \(m=1\) take the next coefficient,
which is
\[
  \sum_{j=0}^{p-1}\left(j(\alpha/a-\beta/b_0)
       +\binom j2(1/a-1/b_0)\right)v^j
  =(\alpha/a-\beta/b_0)\frac v{1-v}
       +(1/a-1/b_0)\left(\frac v{1-v}\right)^2
\]
on \(\mathbf F_p\setminus\{1\}\). Expand each rising product to
first order in \(1/t\) for the left side, then differentiate
\((1-v)^{p-1}\) once and twice for the right side. The two
coefficients cannot both vanish, since this would force
\(a=b_0,\ \alpha=\beta\). Thus every level in the shortened case
has \(O_m(1)\) points, including the possible input \(v=1\).
This finishes the proof. \(\square\)

## A prime-field consequence

Let \(Z(x)=\sum_{j=0}^{p-1}x^j/j!\) be the finite exponential.
The following example needs no extension parameters.

**Corollary (geometric progressions).** For fixed \(h\), a geometric
progression of distinct nonzero prime-field inputs on which \(Z\)
agrees with one rational function of height at most \(h\) has length
\(O_h(\sqrt p)\). In particular this holds on a coset of a
multiplicative subgroup. The same bound holds for simultaneous
prescribed rational targets of height at most \(h\) for
\(Z(\lambda_i x)\) at any \(\lceil p^{1/4}\rceil\) distinct nonzero
scales in \(k\).

**Proof.** Write \(H_i=Z(\lambda_i x)\). Wilson's congruence gives
\(H_i'=\lambda_i H_i+\lambda_i^p x^p/x\).
Here sums of the \(\lambda_i\) could collide. Instead use all
monomials through degree two in a subset of the scales. In the
proof of the separated products lemma take
\[
        C=\sum_i\lambda_iT_i\partial_{T_i},\qquad
        N=\sum_i\lambda_i^p y\partial_{T_i},\qquad
        \nabla=\partial_x+C+N/x .
\]
Under (4) with \(d=1\), the same minor bound makes the stable
row space constant over \(k(y)\) by the
[constant subspace lemma](CM_NEWTON_DIFFERENTIAL_SYSTEMS.md#why-the-matrix-test-works).
Indeed \(C\) is diagonal, \(N\) lowers degree, and its part
preserving the \(C\)-eigenvalue is zero. Partial fractions on a
constant basis make the space invariant under \(C,N\) separately.
The operators \((\operatorname{ad} C)^jN\) span all translations
by the Vandermonde determinant on the distinct \(-\lambda_i\).
A nonzero space invariant under them contains a nonzero constant
by differentiating a highest-degree monomial, for \(p>2\).
This contradicts evaluation as before.

Use \(r=\lfloor\epsilon_h p^{1/4}\rfloor\) scales with a fixed
sufficiently small \(\epsilon_h>0\). Then \(M=\binom{r+2}2\)
satisfies (5) with \(c=2\) and \(M\gg_h\sqrt p\) for large \(p\).
The simultaneous values proof gives the bound. On a progression
of length \(n\ge r\) and ratio \(g\), the \(n-r+1\) starting
points of windows of length \(r\) have simultaneous targets
\(P(g^ix)/Q(g^ix)\) at the distinct scales \(g^i,\ 0\le i<r\).
This proves the assertion. \(\square\)

The corollary also bounds every single level of \(Z(\lambda x)\)
when \([\mathbf F_p(\lambda):\mathbf F_p]\ge\lceil p^{1/4}\rceil\),
by conjugation. It leaves unrestricted single levels of \(Z(x)\)
on \(\mathbf F_p\) at the classical \(2/3\) exponent discussed in
[Ghosh and Ward, p. 2](https://arxiv.org/pdf/1210.1893).
The size of a progression inside a level and the size of the whole
level are different questions.

## Replay and scope

Run [the companion checker](verify_cm_newton_square_root_levels.py)
with `sage -python verify_cm_newton_square_root_levels.py`
in SageMath 10.9. At \(p=211\) it checks (9), (10) and the upper
parameter steps through 5 in three systems. For two conjugates, total
degree two and input powers through four it certifies rank 30 in
each case. Specializing the coefficient variable \(x^p\) at a
single scalar where a minor survives suffices for a lower bound
over \(k(x^p)\). The opposite exponential scales \(1,-1\) also
give rank 30 despite a product collision modulo \(x^p\).

At \(p=7\) the checker exercises 168 shortened cases with unequal
shifts, including Kummer, and four equal-shift cases in degree 14.
It checks the two-coordinate orbit of orders 3 and 4 at \(p=1009\)
with \(|2S|=54\), and the numerical inequalities for \(M=80601\),
\(c=2\), \(p=1000000000039\) and constant targets. The latter is
a dimension check. It requires no evaluation of a trillion terms.

These are internal finite checks. The bounds for growing degrees
rely on the proofs above, including the orbit argument and the
height obstruction for a missing divisor of a pivot monomial.
The comparisons concern specific theorem statements. Priority
and independent review remain open.
