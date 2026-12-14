# Fixed-degree parameters and hypergeometric levels

For a polynomial \(H\) over \(k=\overline{\mathbf F}_p\) count
distinct inputs \(x\in\mathbf F_p\) with \(H(x)=z\), for any
\(z\in k\). The choice of field for the inputs is important even
when the coefficients lie in \(\mathbf F_{p^2}\).

There are three different conclusions.

* For the elliptic examples of Ghosh and Ward we obtain
  \(O(\sqrt p\log p(\log\log p)^2)\) for every level, including
  all residue classes and **all** prime-field arguments of the
  underlying polynomials. Some previously restricted nonzero levels
  admit \(O(\sqrt p)\). The logarithmic loss cannot simply be
  dropped in a uniform theorem covering this list.
* For \({}_2F_1(m,\alpha;1;x)\) with fixed integer \(m\ge2\)
  and any nonzero prime-field \(\alpha\), every level has
  \(O_m(\sqrt p)\) inputs. For a fixed nonintegral rational
  \(\alpha\) this improves to \(O_{m,\alpha}(1)\).
* For the [Gauss and Kummer families with extension parameters](CM_NEWTON_SQUARE_ROOT_LEVELS.md)
  the uniform quadratic bound improves from \(p^{2/3}\) to
  \(p^{3/5}\). More generally the full parameter degree can be
  used in the exponent even when the conjugate exponents have
  additive relations. A worst-case square-root estimate for
  fixed quadratic parameters in these families remains open here.

Use \(p>3\). Truncate through \(p-1\), stopping before a rising
product vanishes, with coefficients computed before cancellation.
All lower parameters below are 1 or outside the prime field. Write
\(F(a,b;t)={}_2F_1^{(p)}(a,b;1;t)\), and let
\(X_p=\sqrt p\log p(\log\log p)^2\).

## The elliptic list

**Theorem (elliptic levels).** For \(b=2,3,4,6\), set \(a=1/b\)
and \(n=\lfloor p/b\rfloor\). Every row below has \(O(X_p)\)
inputs per level. In the last column the stronger
\(O(\sqrt p)\) holds for **nonzero** levels in the indicated cases.

| Polynomial in \(t\) | Sufficient condition for the stronger estimate |
|---|---|
| \(F(a,1-a;t)\) | |
| \({}_3F_2^{(p)}(a,1-a,1/2;1,1;t)\) | |
| \(F(\gamma,\gamma;t)\), \(\gamma=a,1-a\) | \(p\equiv-1\bmod b,\ b>2\) |
| \(F(a/2,(1-a)/2;t)\) | \(n\) odd |
| \(F(a,1/2;t)\) | \(p\equiv-1\bmod b,\ b>2\) |

Composing with \(4x(1-x)\) or \(1-x^2\) costs at most a factor
two. This supplies upper bounds for the polynomial list in
[Ghosh and Ward, v3, Theorem 1.6 and Corollary 1.7](https://arxiv.org/pdf/1601.06765v3),
including the missing residue classes. Their preprint was
[withdrawn](https://arxiv.org/abs/1601.06765). We use none of its
estimates. Support assertions and lower bounds for the individual
transformed families are separate questions.

The extra issue for the uncomposed polynomials is that \(1-t\)
can be a nonsquare. The parameter of an elliptic curve then lies in
a quadratic extension. Instead of counting all curves over that
extension with prescribed point count, use a small isogeny from
the conjugate curve. The resulting endomorphism has degree at
most \(3p\). For the underlying isogeny construction compare
[Chenu and Smith, §2, Proposition 1](https://arxiv.org/pdf/2107.08832).
We will compute the leading coefficient directly.

### A counting principle for elliptic curves

**Lemma (small endomorphisms).** Suppose \(E/k\) has an endomorphism
\(\phi\) of degree \(dp\), with \(d=1,2,3\), and in a uniformizer
\(z\) at the origin the leading term of \(\phi\) is \(c z^p\),
\(c\ne0\). Write \(H\) for the coefficient of \(z^p\) in
\([p](z)\). Then there is an integer \(r\) with
\[
             r^2<4dp,\qquad rc=dH\quad\text{in }k.              \tag{1}
\]
For each fixed \(d,r\) arising this way as degree factor and trace,
the number of possible geometric \(j\)-invariants is \(O(X_p)\).

**Proof.** The curve and map descend to a finite field. By Deuring's
lifting theorem for a curve with one endomorphism
([Oort, Theorem 1.1](https://webspace.science.uu.nl/~oort0109/Aug2015CMlift.pdf)),
lift the pair to characteristic zero. The degree is preserved,
for example by constancy of degree of the pulled back origin line
bundle in good reduction. On a complex lattice the lift acts by
an integral matrix \(M\) of determinant \(dp\), with trace \(r\).
The multiplier cannot be real, since a real lattice multiplier is
an integer and \(dp\) is nonsquare. Thus \(r^2<4dp\).
The identity \(\phi^2-[r]\phi+[dp]=0\) descends by reduction.
The differential of \([p]\) is zero, so its expansion starts
in degree at least \(p\). Comparing degree \(p\) gives (1).

In an oriented basis the form
\(v\mapsto\det(v,Mv)\) is definite of discriminant \(r^2-4dp\).
Changing the sign if necessary gives a positive integral form,
possibly imprimitive. The trace and signed form recover the
matrix, since for entries \(A,B,C,D\) in row order the coefficients
are \(C,D-A,-B\). Proper equivalence gives conjugacy by an oriented
basis change. The nonreal eigenvalue and matrix determine the
period ratio by the eigenvector equation for the periods, so each
proper class accounts for at most a constant number of complex
\(j\)'s. This bounds the number after reduction as well. With a
fixed place above \(p\), one includes all conjugates of the lifts
in the same complex count. Equivalently one may take the roots
of the reduced polynomial formed from these CM invariants.

By [Lenstra, §1, (1.7) and Proposition 1.8](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf),
the weighted number of such classes is \(O(X_p)\) for
\(|r^2-4dp|\le12p\), using the upper estimate with \(z=12p+1\).
The weights are at least \(1/6\). The possible exceptional
discriminant in the lower estimate plays no role. \(\square\)

For \(Y^2=f(X)\) with monic cubic \(f\), take \(z=-X/Y\) and
\(\omega=dX/(2Y)=(1+\cdots)dz\). In this normalization
\[
                 H=[X^{p-1}] f(X)^{(p-1)/2}.                    \tag{2}
\]
Here is a verification of the scalar. Lift the smooth equation
over an unramified characteristic-zero valuation ring. The formal
logarithm is the integral of the invariant differential with
linear coefficient one, by translation invariance. Compare
degree \(p\) in \(\log_E([p](z))=p\log_E(z)\) modulo \(p\).
The inner coefficients below degree \(p\) are divisible by \(p\),
since \([p]^*\omega=p\omega\). Nonlinear outer powers through
degree \(p\) contribute zero, even with the denominator \(p\)
in degree \(p\). Thus the desired coefficient is the coefficient
of \(z^{p-1}dz\) in \(\omega\). This is the residue of
\(z^{-p}\omega=-f(X)^{(p-1)/2}dX/(2X^p)\) at the origin of
the curve. The map \(X\) has ramification index two there over
infinity, giving (2).

### Four curves with a common symmetry

Let \(h=(p-1)/2,\ s=(1-v)/2\) and
\[
                      L(v)=F(a,1-a;s).
\]
Since \(\{[-a]_p,[-(1-a)]_p\}=\{n,p-1-n\}\), this is the
Legendre polynomial \(P_n(v)\) modulo \(p\). Brackets take least
nonnegative representatives. Use
\(P_j(v)={}_2F_1(-j,j+1;1;(1-v)/2)\) for \(0\le j<p\).
In particular \(P_{p-1-n}=P_n\) in characteristic \(p\).

Take \(E_s:Y^2=f_s(X)\) from the table. The column \(C_b\)
means \(H=C_bF(a,1-a;s)\). The last two columns give a map from
\(E_s\) to \(E_{1-s}\).

| \(b\) | \(f_s(X)\) | \(C_b\) | \(d\) | \(R_s(X)\) |
|---|---|---|---|---|
| 2 | \(X(X-1)(X-s)\) | \((-1)^h\) | 1 | \(X-1\) |
| 3 | \(X^3+(3X+4s)^2\) | \(1\) | 3 | \(X+48s/X+64s^2/X^2+12\) |
| 4 | \(X(X^2+2X+s)\) | \(2^h\) | 2 | \(X+2+s/X\) |
| 6 | \(X^3-3X+2(1-2s)\) | \(3^h\) | 1 | \(X\) |

We exclude \(s=0,1\). The respective cubic discriminants are
\(s^2(1-s)^2,\ 6912s^3(1-s),\ 4s^2(1-s),\ 432s(1-s)\).
For \(f=X^3+AX^2+BX+C\), the formula
\(j=256(A^2-3B)^3/\operatorname{disc} f\) gives nonconstant
functions of degrees \(6,4,3,2\), respectively.

For (2), expansion in the first row gives
\((-1)^h\sum_j\binom hj^2s^j\).
In the other three rows the coefficients of \(s^j\) before
division by \(C_b\) are respectively
\[
 \binom hj\binom{p-1-2j}{j}3^{p-1-3j}4^j,\quad
 \binom hj\binom{h-j}j2^{h-2j},\quad
 \binom hj\binom{h-j}{2j}3^{h-3j}(-4)^j
\]
for \(0\le j\le n\), with no higher terms. In the last row
translate \(X\) by 1 to get \(X^2(X+3)-4s\). Translation preserves
the coefficient at \(p-1\) for degrees below \(2p-1\) by the
binomial theorem. Dividing consecutive coefficients gives
\((j+a)(j+1-a)/(j+1)^2\) in each row.

Choose \(c^2=-d\). The map is
\[
      (X,Y)\longmapsto
      \left(R_s(X)/c^2,\ Y R'_s(X)/c^3\right).
\]
Indeed \(f_s R_s'^2=(-d)^3 f_{1-s}(R_s/(-d))\) by substitution.
The rational map extends on the smooth projective curves, sends
infinity to infinity and hence is an isogeny. Comparing the two
degree-two \(X\)-maps gives degree \(\deg R_s=d\). Since
\(R_s=X+O(1)\) at infinity, the leading term on uniformizers
is \(cz\).

**Proposition (two Frobenius actions).** On each of the sets
\(v^p=v\) and \(v^p=-v\), every level of \(L(v)\) has
\(O(X_p)\) inputs, and the entire image has size \(O(\sqrt p)\).

**Proof.** Exclude \(v=0,\pm1\), at a cost of three points.
In the first case Frobenius on \(E_s\) itself has degree \(p\)
and leading term \(z^p\). In the second case \(s^p=1-s\).
Follow relative Frobenius by the displayed map from \(E_{1-s}\)
back to \(E_s\). Its leading term is \(cz^p\) and its degree
is \(dp\). In each case (1) puts \(L(v)\) in a fixed scalar
multiple of the reductions of \(O(\sqrt p)\) integers. Conversely
a prescribed value gives \(O(1)\) possible integer traces since
their absolute values are at most \(2\sqrt{3p}\). The lemma and
the bounded degrees of the \(j\)-maps prove the assertion. \(\square\)

### Removing the substitutions

**Proof of the elliptic levels theorem.** The first row follows
immediately. Write \(N=[-a]_p\), so \(N=n\) or \(p-1-n\).
For \(w^2=1-t\), the identities needed for the other rows are
\[
\begin{aligned}
 {}_3F_2^{(p)}(a,1-a,1/2;1,1;t)&=L(w)^2,\\
 F(\gamma,\gamma;t)&=(1-t)^{[-\gamma]_p}
                         L((1+t)/(1-t)),\\
 F(a/2,(1-a)/2;t)&=w^{p(n\bmod 2)} L(w),\\
 F(a,1/2;t)&=w^N L((1+w^2)/(2w)).
\end{aligned}                                                    \tag{3}
\]
Exclude \(t=0,1\) if necessary. The first is the
[finite Clausen identity (5)](CM_NEWTON_KUMMER_AND_GAUSS.md#fixed-gauss-parameters-and-the-geometric-examples)
with \(x=(1-w)/2\). For the second put \(j=[-\gamma]_p\).
Use \(P_j=P_n\) and expand
\((1-t)^jP_j((1+t)/(1-t))=\sum_i\binom ji^2 t^i\),
which follows from the product rule in the Rodrigues formula
\(P_j(v)=(2^j j!)^{-1}(d/dv)^j(v^2-1)^j\).

For the third row the Legendre equation
\((1-w^2)L''-2wL'+n(n+1)L=0\) holds by the coefficient
recurrence. It is unchanged on multiplying the solution by \(w^p\).
The proposed right side is even, has value 1 at \(w=1\) and is
a polynomial \(Y(t)\) of degree below \(p\). Substitution gives
\[
 t(1-t)Y''+(1-3t/2)Y'-a(1-a)Y/4=0 .
\]
This determines coefficients through \(p-1\) at zero since the
multiplier of coefficient \(j\) is \(j^2\) for \(j>0\).

For the last identity use the generating series
\[
 \sum_{j\ge0} w^jP_j((1+w^2)/(2w))Z^j
          =((1-Z)(1-w^2Z))^{-1/2}.
\]
It follows from the binomial expansion of the Legendre generating
function, or by expanding Rodrigues' formula. Substitute \(w^2=1-t\)
and expand as \((1-Z)^{-1}(1+tZ/(1-Z))^{-1/2}\).
The coefficient of \(Z^N\) is
\(\sum_i\binom Ni(-t)^i (1/2)_i/i!\). One may work over the
rationals and reduce coefficients through \(N<p\). This proves (3).

For \(t\in\mathbf F_p\) one has \(w^p=\pm w\), and the same sign
applies to \((1+w^2)/(2w)\). Each argument of \(L\) in (3)
has bounded fibers as a function of \(t\) or \(w\). For level zero
the preceding proposition therefore suffices. For a nonzero level,
a multiplier taking only boundedly many values again suffices. If
instead a fixed power of the multiplier is a nonconstant rational
function of bounded degree, each of the \(O(\sqrt p)\) possible
values of \(L\) leaves only boundedly many inputs.

To apply this dichotomy write \(bN=kp-1\), where \(k=1\) if
\(p\equiv1\bmod b\) and \(k=b-1\) otherwise. Then
\[
 (1-t)^{bN}=(1-t)^{k-1},\qquad
 (1-t)^{b(p-1-N)}=(1-t)^{1-k},\qquad
 w^{bN}=(\pm1)^k w^{k-1}.
\]
The remaining multiplier is 1 or \(w^p=\pm w\). This proves
exactly the stated estimates. \(\square\)

### Why the logarithms matter

**Proposition (obstruction at zero).** Along infinitely many primes
the number of prime-field zeros of \(F(1/2,1/2;t)\) is
\(\gg\sqrt p\log\log p\).

**Proof.** By [Auer and Top, Proposition 3.2(c)](https://arxiv.org/pdf/math/0106273)
the count for \(p>3,\ p\equiv3\bmod4\) is \(3h(-p)\), using
the ordinary field class number. Their polynomial differs only by
a constant sign. By the imaginary quadratic class number formula
(also [Lenstra, p. 655](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf)
with weight \(1/2\)) this equals
\(3\sqrt p\,L(1,(\cdot/p))/\pi\), by quadratic reciprocity.
[Lamzouri, Theorem 1.10, (1.8)](https://arxiv.org/pdf/2212.03227)
with progression 3 modulo 4 and \(\tau=(\log\log x)/3\) gives
primes \(p\le x\) in that progression with
\(L(1,(\cdot/p))>e^{\gamma_{\rm E}}\tau\) for all sufficiently
large \(x\). The threshold grows without bound, so infinitely
many distinct primes occur. \(\square\)

This obstruction concerns a fixed rational family. It gives no
lower bound for the quadratic extension cases below.

## One fixed integral upper parameter

**Theorem (prime-field binomial family).** Fix \(m\ge2\).
For \(p>m\) and \(\alpha\in\mathbf F_p^\times\), every level
of \(F(m,\alpha;x)\) has \(O_m(\sqrt p)\) prime-field inputs.
For reductions of a fixed nonintegral rational \(\alpha\), the
bound is \(O_{m,\alpha}(1)\) for sufficiently large \(p\).

**Proof.** Let \(N=[-\alpha]_p,\ l=m-1\). If \(N<l\) the
nonconstant polynomial has bounded degree. Otherwise
\[
 F(m,\alpha;x)=\frac{1}{l!}\left(\frac d{dx}\right)^l
             (x^l(1-x)^N)=(1-x)^{N-l}R(x),
\quad
 R=\sum_{i=0}^l\binom li\binom Ni(-x)^i(1-x)^{l-i}.
\]
The coefficient formula remains valid past the cutoff \(p-m\)
because \(\binom{j+l}l=0\) in the field for \(p-l\le j<p\).
Here \(R(1)\ne0\) and \([x^l]R=(-1)^l\binom{N+l}l\).
Thus the zero level costs at most \(l+1\) points.

If \(N>p-m\), replace \(N-l\) by \(N-l-(p-1)\) off 1.
The exponent is negative and bounded in magnitude by \(2l\).
The rational function has a pole at 1, giving a bounded count.
Otherwise \(R\) has degree \(l>0\). Put \(B=\lceil\sqrt p\rceil\).
Among the residues of \(j(N-l)\) for \(0\le j\le B\) two lie
in the same one of \(B\) equal intervals in \([0,p-1)\).
Consequently there is \(1\le q\le B\) such that
\(q(N-l)\equiv e\bmod(p-1)\) with \(|e|\le B\).
At level \(z\ne0\), off 1,
\[
                     (1-x)^e R(x)^q=z^q .
\]
The left side is nonconstant by its order at 1 if \(e\ne0\),
and by the degree of \(R\) otherwise. Its height is at most
\(|e|+ql\). For \(\alpha=u/v\) fixed in lowest terms, \(v>1\),
one has \(vN=kp-u\) with bounded integer \(k\). Take \(q=v\)
and \(e=k-u-vl\) for the asserted constant bound. \(\square\)

At \(m=1\) the polynomial is just \((1-x)^N\). Its nonzero
fibers can have size \(\gcd(N,p-1)\), for instance \((p-1)/2\)
at \(\alpha=1/2\). This explains the lower bound on \(m\).

## Fixed extension degrees

Return to the [first-order framework](CM_NEWTON_SQUARE_ROOT_LEVELS.md#selecting-products-by-their-exponents).
The following strengthening makes it unnecessary to estimate
sumsets in its Gauss and Kummer applications. The orbit argument
there remains an independent way to select products.

**Lemma (individual exponents).** Keep the hypotheses and notation
of the separated products lemma in that note, including the
particular solutions of height at least \(p\). Suppose the vectors
\[
           w_i=(\lambda_i,\bar u_{i1},\ldots,\bar u_{is})
            \in k\oplus(k/\mathbf F_p)^s
\]
are nonzero and pairwise distinct. One may use **any** downward
closed set of \(M\) monomials of total degree at most \(c<p\)
under the same condition \(Ma+dM(M-1)/2<p\). Distinct sums of
their exponents are unnecessary.

**Proof.** Recall that over \(F=k(y)\) the connection is
\(\nabla=\partial_x+\sum_i(q_iT_i+v_i)\partial_{T_i}\), with
\(q_i=\lambda_i+\sum_\nu u_{i\nu}/(x-a_\nu)\) and
\(R_i'=q_iR_i+v_i\). Downward closure suffices for the derivative
rows in the [minor argument](CM_NEWTON_SQUARE_ROOT_LEVELS.md#selecting-products-by-their-exponents).
Explicitly, from a relation of input degree at most \(a\), iterate
\(A\nabla\) to just before the first dependence. The span \(W\)
over \(F(x)\) is stable, and the maximal minors have degree
at most \(Ma+dM(M-1)/2<p\). Thus every pivot-reduced row in
the original basis has coefficients of height below \(p\) and
still vanishes under the solution substitution. This uses the
independence of \(1,\ldots,x^{p-1}\) over \(k(x^p)\).

Order columns by **decreasing** total degree and use reduced
row echelon form in the \(T\)-basis. Take the last nonzero row
\(P\), of pivot \(\gamma\). It has degree \(|\gamma|>0\), since
a pivot of degree zero would give the impossible row 1.
Then
\[
                   \nabla P=q_\gamma P,\qquad
                   q_\eta=\sum_i\eta_i q_i .
\]
Indeed the connection is diagonal in each top degree and has
only degree-lowering corrections. There is no lower-degree pivot.
Subtracting the indicated multiple leaves all pivot entries zero
in the stable space.

In \(U=T-R\) coordinates write \(P=\sum f_\eta U^\eta\).
Every nonzero coefficient satisfies
\(f_\eta'/f_\eta=q_\gamma-q_\eta\). Hence its exponent sum must
equal that of \(\gamma\), since a rational logarithmic derivative
vanishes at infinity and has residues in \(\mathbf F_p\).
Choose \(i\) with \(\gamma_i>0\). The coefficient at
\(\eta=\gamma-e_i\) is zero since \(w_i\ne0\).
All top coefficients at \(\gamma-e_i+e_j\) with \(j\ne i\)
are also zero since \(w_j\ne w_i\). Returning to \(T\), the
coefficient at \(\gamma-e_i\) is therefore exactly
\(-\gamma_iR_i\), of height at least \(p\). This contradicts
the minor bound and proves the lemma. \(\square\)

**Theorem (full degree).** Fix \(m\ge1\). Take the truncations
through \(p-m\) of either
\[
  {}_2F_1(m,\alpha;\beta;x)
  \quad(\alpha,\alpha-\beta\notin\mathbf F_p,\
        \beta\in\{1\}\cup(k\setminus\mathbf F_p)),
       \qquad
  {}_1F_1(m;\beta;x)\quad(\beta\notin\mathbf F_p).
\]
Use the actual joint parameter degree \(D\) over \(\mathbf F_p\).
For \(p>m\) and every \(1\le c<p\), every level has size
\[
             \ll_m \sqrt{(c+1)p}
                    +\frac{p}{\binom{c+D}D}.                     \tag{4}
\]
In particular the bound is \(O_{m,D}(p^{(D+1)/(2D+1)})\) for
fixed \(D\). It is \(O_m(\sqrt{p\log p})\) for \(D\ge\log_2 p\)
without any normality assumption, and \(O_{m,\delta}(\sqrt p)\)
for \(D\ge p^\delta\) with fixed \(\delta>0\).

**Proof.** Use [equations (9)–(10) and the upper-parameter reduction](CM_NEWTON_SQUARE_ROOT_LEVELS.md#checking-the-hypergeometric-equations).
With \(u=1-\beta\) the exponent vectors are
\((0,\bar u,\overline{-u-\alpha})\) and \((1,\bar u)\).
They are nonzero. Any repeated vector among the \(D\) conjugates
puts us in the [shortened orbit case](CM_NEWTON_SQUARE_ROOT_LEVELS.md#when-the-orbit-shortens),
which gives \(O_m(1)\). Otherwise the lemma permits the first
\(M\) monomials in graded order for every
\(M\le\binom{c+D}D\). Both the pole degrees and the rational
target heights are bounded in terms of \(m\). The
[simultaneous target count, (5)–(6)](CM_NEWTON_SQUARE_ROOT_LEVELS.md#simultaneous-rational-targets)
uses only downward closure and independence for this choice of
products. It gives (4).

Take \(c=\lfloor p^{1/(2D+1)}\rfloor\) for fixed degree.
For logarithmic degree take \(c=\lceil(\log_2 p)/2\rceil\)
and use the \(2^c\) squarefree products of the first \(c\)
coordinates. For polynomial degree growth take fixed \(c\)
with \(c\delta\ge1/2\) and use \(\binom{c+D}D\ge D^c/c!\).
Bounded primes can be absorbed in the constants. \(\square\)

For \(D=2\) the two Gauss exponent vectors are negatives of
each other. The top product of the two coordinates and the
constant already have the same exponent sum. The lemma allows
both products. At degree \(D\) the exponent in (4) still exceeds
\(1/2\) by \(1/(4D+2)\). In fact this is the limit of optimizing
the displayed expression at fixed \(D\), by comparing \(c\) to
\(p^{1/(2D+1)}\). A further improvement needs information beyond
that estimate.

### A mean-square version for quadratic parameters

**Proposition (quadratic average).** Over the allowed degree-two
parameters in any one of the following ensembles, let \(M\)
be the largest level size of the corresponding truncation.
Then \(\mathbb E M^2\ll p\) with uniform counting measure.
The ensembles are Kummer, Gauss with \(\beta=1\), and Gauss
with both parameters outside \(\mathbf F_p\). Thus all levels
simultaneously have size at most \(B\sqrt p\) outside a proportion
\(O(B^{-2})\) of the parameters.

**Proof.** For two distinct inputs the difference in the two
values, cleared by \((\beta)_{p-m}\) when needed, is a nonzero
polynomial in the parameters of total degree at most \(p-m\).
For Gauss the coefficient of \((\alpha)_1\) in the rising product
basis is nonzero. For Kummer the term of index one gives the
unique leading degree \(p-m-1\) in \(\beta\). The index zero
cancels throughout. Over \(\mathbf F_{p^2}\) the vanishing
proportion is \(O(1/p)\) by the polynomial root bound, also
in two variables by separating the leading coefficient in one
variable. Restricting to the indicated parameters retains a
positive absolute fraction. Sum over ordered pairs, including
the \(p\) diagonal pairs. The sum of squared level sizes dominates
\(M^2\), giving the claim. \(\square\)

This averages over the parameters for each prime. It does not
control the reductions of any one specified quadratic number
as the prime varies.

## Evidence

Run [the companion checker](verify_cm_newton_fixed_degree_levels.py)
with `sage -python verify_cm_newton_fixed_degree_levels.py`
in SageMath 10.9. It checks the four rational maps over
\(\mathbf Q(s)\), the Hasse coefficients and transformations
for all 100 pairs of a prime from 5 through 103 and a signature,
and the endomorphism equation on generating points over
\(\mathbf F_{p^2}\) in 80 rational and 80 exchanged examples.
It also tests 2092 integral-parameter cases. At \(p=211\),
with \(\alpha^2=-1\), it certifies three ranks of 50 over
\(k(x^p)\) for products of two conjugates of total degree through
three and input powers through four. Specializing the coefficient
variable at a scalar with a surviving minor suffices.

The computations are finite internal checks. The uniform estimates
use the arguments above and the cited inputs. Priority and
independent mathematical review remain open.
