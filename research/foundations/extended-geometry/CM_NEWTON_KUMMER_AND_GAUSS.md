# Gauss and Kummer truncations in the Ghosh–Ward preprint

Compare [Ghosh and Ward, v3](https://arxiv.org/pdf/1601.06765v3)
with the [withdrawal notice in v4](https://arxiv.org/abs/1601.06765).
The notice records uncorrected errors without identifying them.
We use v3 to specify the questions and truncations. No proof below
depends on its estimates. In particular the following are replacement
arguments, with no conclusion about priority.

| Passage in v3 | What the estimates here give |
|---|---|
| Theorem 1.1 and Corollary 1.2 | All the Gauss zero bounds, with exponents \(2/3\) or \(4/5\) in place of \(11/12\). The degree assertion in 1.2(b) needs a qualification. |
| Theorem 1.4 and Remark 1.5 | A uniform \(4/5\) exponent for Kummer zeros, also for rational parameters. For fixed rational lower parameter we bound all levels of nonconstant truncations. |
| Theorem 1.6 and Corollary 1.7 | A weaker \(4/5\) upper bound for **every** level of all the displayed families, including the missing residue classes. The sharper geometric order, support and lower bounds are separate. |
| Corollary 5.1 | False as stated. For rational upper parameters the exact criterion for independence is that neither is integral. |
| Remark 5.2 | Changing the lower Gauss parameter can give linearly many roots, already at fixed rational parameters. |

The main technical issue is that a low-degree algebraic relation
between a truncation and its derivative can actually exist. We count
auxiliary polynomials **modulo** such a relation. At a prescribed
value the same relation cuts the number of linear constraints.

## Conventions and the first theorem

Let \(p\) be an odd prime, \(k=\overline{\mathbf F}_p\) and
\[
 m(\gamma)=
 \begin{cases}
 [-\gamma]_p & \gamma\in\mathbf F_p,\\
 p-1 & \gamma\notin\mathbf F_p ,
 \end{cases}
\]
where the representative is in \([0,p-1]\). Count distinct inputs
in \(\mathbf F_p\). Following §4 of v3, stop at the minimum of these
indices over upper and lower parameters, before the next rising
product vanishes. Evaluate the coefficients before any cancellation of
equal parameters. We require nonzero lower parameters. At a zero lower
parameter even the degree-one coefficient may be undefined. If one
keeps only the initial defined term, the polynomial there is just 1.
The wording of Theorem 1.4 allows this endpoint, and the degree
formula in §6 cannot be used with the integer representative zero.

For \({}_2F_1(\alpha,\beta;1;x)\) the truncation is equivalently
through \(p-1\), padding by zeros. By the
[Gauss theorem](CM_NEWTON_TRUNCATED_VALUES.md#finishing-the-gauss-bounds)
the count of zeros is \(O(p^{2/3})\) when at least one upper
parameter is in \(\mathbf F_p\). Otherwise the count at each value is
\(O(p^{4/5})\). This includes opposite parameters and arbitrary finite
extension degrees. In Corollary 1.2(b), conjugation preserves the
coefficients since \(\tau^p=-\tau\) when \(\tau\notin\mathbf F_p\)
and \(\tau^2\in\mathbf F_p\). To infer degree \(p-1\) from this one
also needs the multiplier of \(\tau\) to be nonzero. Taking
\(a=2,\ b=0\) instead gives degree \(p-2\).

An obstruction to the independence strategy described in §§1 and 5
occurs already at \((\alpha,\beta)=(1,1/2)\), allowed for \(p>3\).
The truncation is \((1-x)^{(p-1)/2}\) and satisfies the exact relation
\((1-x)H'+((p-1)/2)H=0\). One cannot require absence of all small
relations on this parameter range.

## A uniform Kummer estimate

**Theorem (Kummer truncations).** For \(\alpha\in k\),
\(\beta\in k^\times\), put \(N=\min(m(\alpha),m(\beta))\) and
\[
 H(x)=\sum_{j=0}^N h_j x^j,\qquad
 h_j=\frac{(\alpha)_j}{(\beta)_j j!}.
\]
Uniformly in both parameters,
\[
                 \#\{x\in\mathbf F_p:H(x)=0\}\ll p^{4/5}.       \tag{1}
\]
If \(N+\alpha=0\) in \(k\), the zero bound improves to \(O(p^{2/3})\).
If \(N>0\) and either \(N+\alpha=0\) or \(N=p-1\), the bound
\(O(p^{4/5})\) holds for every value. It also holds for every value
when \(N>0\) and \(\beta\) is the reduction of a fixed nonzero rational
number, with a constant allowed to depend on that number.

This covers the range \(\alpha,\alpha-\beta\notin\mathbf F_p\)
of Theorem 1.4 wherever the coefficients are defined and answers the
question about rational parameters in Remark 1.5 under the same
stopping convention.

### Moving the last term to degree \(p\)

Write \(\theta=x\,d/dx\), and set
\[
 {\cal K}_{a,b}=\theta(\theta+b-1)-x(\theta+a).
\]
The coefficient recurrence gives
\[
       {\cal K}_{\alpha,\beta} H=\kappa x^{N+1},
              \qquad \kappa=-(N+\alpha)h_N.                      \tag{2}
\]
When \(\kappa=0\) take \(e=0\). Otherwise put \(e=p-1-N\). In the
latter case either \(e=0\), or the lower parameter ended the series
so that \(e=\beta-1\) in \(k\). Hence \(e(e+1-\beta)=0\).
With \(S=x^eH,\ a=\alpha-e,\ b=\beta-2e\) we get the exact identity
\[
             x^2S''+x(b-x)S'-axS=\kappa x^p .                  \tag{3}
\]
Indeed conjugating (2) replaces \(\theta\) by \(\theta-e\).
Always \(\deg S<p\). This change avoids a differential operator of
degree growing with the representative of \(\beta\).

For the improved zero bound when \(\kappa=0\) and \(N>0\), apply
the [Riccati argument](CM_NEWTON_RICCATI_ORDINARY.md#a-uniform-prime-field-estimate)
with \(A=x,\ B_1=\beta-x,\ C=-\alpha\). Its integrating factor
hypothesis is replaced as follows. Over \(K=k(y)(x)\) with \(y\)
constant for differentiation, any second Riccati solution \(u\) of
degree \(j<p\) distinct from \(u_0=H'/H\) gives
\[
        v=1/(u-u_0),\qquad v'=1+(2u_0+\beta/x-1)v.
\]
Take the normalized trace, then specialize \(y\) at a constant
avoiding poles, to obtain a particular solution \(v_0\in k(x)\).
If \(v-v_0\ne0\), its norm has logarithmic derivative
\(j(2u_0+\beta/x-1)\), impossible because this has nonzero constant
part at infinity. Thus every such \(u\) is in \(k(x)\). As in the
[mixed Gauss case](CM_NEWTON_TRUNCATED_VALUES.md#finishing-the-gauss-bounds),
an irreducible preserved factor vanishing on substitution must then
be the linear relation for \(H/H'\) itself, excluded by the height
cutoff in the nonvanishing proof. This gives the asserted \(2/3\)
exponent. For \(N=0\) there are no zeros.

### Small relations for the affine equation

For (3) work on \(k[x,y,U,V]\) with
\[
 {\cal D}=x^2\partial_x+x^2V\partial_U+
       \big(x(x-b)V+axU+\kappa y\big)\partial_V .
\]
Substitution \((y,U,V)=(x^p,S,S')\) intertwines \({\cal D}\) with
\(x^2d/dx\). Call a polynomial a relation if it vanishes after this
substitution. Measure degrees in \(x,y,(U,V)\), using total degree
for the last pair. Choose
\[
 n=\lfloor\delta p^{1/5}\rfloor,\quad A=n^2,\quad
 L=(2A+2)n,\quad M=2n^2 ,
\]
where \(\delta>0\) is small enough that \(M<p\) and
\((6M+1)L+2M<p\) for large \(p\). We assume \(N>2L\), since for
\(0<N\le2L\) the elementary degree bound suffices for every level
of \(H\).

**Lemma (no relation in the value alone).** There is no nonzero
relation \(W(x,y,U)\) with \(x,U\) degrees at most \(L,M\).

**Proof.** Take an irreducible factor vanishing after substitution.
Its \(U\)-degree is positive since \(L<p\). Use the
[implicit differentiation step](CM_NEWTON_TRUNCATED_VALUES.md#counting-values-with-two-variables)
with coefficient degree two. Explicitly put \(P=W_x,\ Q=W_U\).
The polynomial
\[
  -x^2(W_{xx}Q^2-2W_{xU}PQ+W_{UU}P^2)
      -x(b-x)P Q^2+(-axU-\kappa y)Q^3
\]
is a relation by differentiating twice. Its resultant with \(W\) in
\(U\) has \(x\)-degree at most \((6M+1)L+2M<p\), so is identically
zero by disjoint powers at \(y=x^p\). Thus every root \(z\) of \(W\)
over \(K\) satisfies \({\cal K}_{a,b}z=\kappa y\) by separability.

If \(\kappa\ne0\), the normalized field trace gives a rational
solution over \(K\) of height at most \(L\) by the top two coefficients
of \(W\). A regular solution at zero gives constant term zero on the
left, impossible. A pole of order \(1\le j\le L\) requires
\(j=b-1\) in \(k\) by the indicial equation. For
\(\beta\notin\mathbf F_p\) this is impossible. Otherwise \(e=\beta-1\)
in \(k\), including the case \(N=p-1,\ \beta=1\). Then
\(j\equiv N+1\bmod p\), impossible since \(L<N+1\le p\).

If \(\kappa=0\), \(z\ne0\) since \(U\) is not a relation.
The Wronskian of \(H,z\) has derivative \(1-\beta/x\) times itself.
If nonzero its norm has logarithmic derivative with nonzero constant
part at infinity. Hence \(z'/z=H'/H\). All roots of \(H\) are
simple since \(H(0)=1,\ N<p\) and all nonzero points are regular
for the equation. The logarithmic derivative of the norm of \(z\)
therefore has \(N\) poles, as the extension degree is below \(p\).
But the norm has height at most \(L\) by the outer coefficients
of \(W\), giving at most \(2L\) such poles. This proves the lemma.
\(\square\)

**Lemma (one possible relation).** In the box of degrees
\((A,n,n)\), either there are no nonzero relations or all relations
are multiples of one irreducible relation \(f\) in the box. Write
\((A_0,B_0,l)\) for its degrees. Then \(l\ge1\) and its coefficient
of \(V^l\) is a product \(P_0(x)Q_0(y)\) of nonzero polynomials.

**Proof.** Choose an irreducible vanishing factor of a relation in
the box. It involves \(V\) by the preceding lemma. Any other relation
in the box has zero resultant with it in \(V\), since the resultant
would be a relation of degrees at most \(2An,2n^2\) in \(x,U\).
This gives divisibility by primitivity. Likewise \(f\mid{\cal D}f\),
since that resultant costs at most \(L,M\). The quotient has no
\(U,V\) dependence. Looking at the top homogeneous form \(f_l\)
shows that it has no \(y\) dependence either, since the only term of
\({\cal D}\) raising \(y\)-degree lowers total \(U,V\) degree.
The quotient has degree at most two in \(x\) and is divisible by
\(x\), as is seen by comparing the lowest \(x\)-powers in the
equation on \(f_l\).

Consequently every nonzero \(y\)-coefficient \(G(x,U,V)\) of
\(f_l\) obeys the same equation
\[
 (x\partial_x+xT+R)G=(\lambda_0+\lambda_1 x)G,\quad
 T=V(\partial_U+\partial_V),\qquad R=(aU-bV)\partial_V .
\]
The operator \(T\) on degree \(l\) has basis
\(E_j=(U-V)^{l-j}V^j\) of eigenvectors with distinct eigenvalues
\(j=0,\dots,l<p\). If \(G\) has \(x\)-degree \(m\), comparison at
\(m+1\) forces \(\lambda_1=j\) and \(G_m\) proportional to \(E_j\).
At degree \(m\) projection onto that eigenspace gives
\(\lambda_0=m+[E_j]R E_j\), with brackets denoting the coordinate
in this basis. Thus \(m\) is unique since \(m\le A<p\). Cancelling
leading coefficients between two solutions proves proportionality,
as a nonzero solution of smaller degree is impossible. So
\(f_l=Q_0(y)G(x,U,V)\), and \(G_m\) has nonzero coefficient at
\(V^l\). This proves the assertion. \(\square\)

### Counting modulo the relation

**Proof of the Kummer theorem.** We bound solutions of
\[
           x=\rho z^d,\qquad S(x)=\lambda z^j,\qquad
                   z\in\mathbf F_p^\times ,                    \tag{4}
\]
where \(\rho\in\mathbf F_p^\times,\ \lambda\in k\) and
\(d\ge1,\ j\in\mathbf Z\) are bounded in absolute value. Constants
in this argument may depend on these integer bounds. Take an
auxiliary \(F\) in the box \((A,n,n)\), and let
\(t=\lfloor\epsilon n^2\rfloor\) for a sufficiently small fixed
\(\epsilon>0\). For \(0\le i<t\) specialize
\[
             ({\cal D}^iF)(\rho z^d,\rho z^d,\lambda z^j,V)
\]
and clear negative powers by multiplying by \(z^{|j|n}\).
The resulting polynomials have bidegrees at most \((D,n)\) in
\(z,V\), with \(D=d(A+n+3t)+2|j|n=O(n^2)\).
Indeed each application raises \(x,y\) degrees by at most two and
one respectively and does not increase total \(U,V\) degree.

If there is no nonzero relation in the box, impose that these
polynomials vanish identically. This costs \(O(t n^3)\) constraints
against \((A+1)(n+1)\binom{n+2}{2}\gg n^5\) coefficients.

If \(f\) exists, impose only divisibility by
\[
               f_* = z^{|j|l} f(\rho z^d,\rho z^d,\lambda z^j,V).
\]
Its \(V\)-degree is exactly \(l\) by the preceding lemma, and its
\(z\)-degree is at most \(D_0=d(A_0+B_0)+2|j|l\).
Inside the bidegree box the codimension of the multiples of \(f_*\)
is at most
\[
              l(D+1)+D_0(n+1)
              \ll l n^2+(A_0+B_0)n.
\]
Indeed subtract the dimension of polynomials of degrees
\((D-D_0,n-l)\) multiplied by \(f_*\). Meanwhile the original box
modulo relations has dimension exactly
\[
 \begin{split}
 &(A+1)(n+1)\binom{n+2}{2}
 -(A-A_0+1)(n-B_0+1)\binom{n-l+2}{2}\\
 &\hspace{25mm}\gg A_0 n^3+B_0 n^4+l n^4 .
 \end{split}
\]
Degrees add in each group of variables. For the lower bound decrease
one dimension at a time from the full box and use the maximum of
the three separate losses. The total cost for \(t\) steps is strictly
smaller than this dimension for small enough \(\epsilon\).
Thus also in this case one can choose \(F\) satisfying the constraints
which is **not** a relation.

Now \(F(x,x^p,S,S')\) is nonzero of degree at most \(A+2pn\).
At each input in (4), set \(V=S'(x)\). When present, \(f_*\)
vanishes there since \(x^p=x\). Hence the first \(t\) iterates of
\(x^2d/dx\), starting with order zero, vanish at that point. Since
\(x\ne0\) and \(t<p\), the multiplicity is at least \(t\).
There are \(O(p/n)=O(p^{4/5})\) distinct such \(x\).

For (1) use \(d=1,\ j=0,\ \rho=1,\ \lambda=0\). When \(e=0\) one
can use any \(\lambda\) for the corresponding level of \(H\).
For a fixed rational \(\beta=u/d\), \(d>0\), suppose \(e\ne0\).
Then \(de=u-d+mp\) for a bounded integer \(m\). On each of at
most \(d\) cosets \(x=\rho z^d\), the condition \(H(x)=s\) becomes
(4) with \(\lambda=s\rho^e,\ j=u-d+m\), since \(z^p=z\).
Include zero at cost one. This proves the theorem. \(\square\)

For an example where ignoring relations fails, take
\(\alpha=\beta=1\). Then \(S=H=\sum_{i=0}^{p-1}x^i/i!\), and
\(f=x(V-U)-y\) is an actual relation since \((p-1)!=-1\).
Here \(f_*=x(V-\lambda-1)\) for \(x=z\) and constant target.
Only one derivative value is possible at each nonzero crossing.

## Fixed Gauss parameters and the geometric examples

**Proposition (fixed nonintegral parameters).** For fixed
\(\alpha,\beta\in\mathbf Q\setminus\mathbf Z\) and all sufficiently
large primes, each prescribed value of the truncation of
\({}_2F_1(\alpha,\beta;1;x)\) occurs \(O(p^{4/5})\) times. In fact
every nonzero polynomial condition of bounded degree on \(H,H'\)
has the same bound, with constants allowed to depend on the degree
and the parameters.

**Proof.** Write \(A=m(\alpha), B=m(\beta), A\le B\) after swapping.
Both indices are separated from 0 and \(p-1\) by \(\gg_{\alpha,\beta}p\).
Indeed if \(\alpha=u/v\) in lowest terms with \(v>1\), then
\(vA=hp-u\) with \(1\le h<v\) for large primes. We have
\(H=\sum_j\binom Aj\binom Bj x^j\).
The coefficient of \((x-1)^i\) is
\(\binom Ai\binom{A+B-i}{B-i}\) by Vandermonde's identity.
Thus the multiplicity at 1 is \(\max(0,A+B-p+1)\), by inspecting
the factorials. Every other root is simple by the equation and
\(H(0)=1\). Consequently the height of \(H'/H\) is at least
\(\min(A,p-1-B)\gg_{\alpha,\beta}p\). The homogeneous
[two-variable proposition](CM_NEWTON_TRUNCATED_VALUES.md#counting-values-with-two-variables)
applies with integrating factor \(x(1-x)^s\),
\(s\equiv\alpha+\beta\bmod p\). \(\square\)

This covers Theorem 1.6 and parts II–IV of Corollary 1.7, including
the quadratic substitutions, which cost at most two preimages per
value of the argument. For part I the requisite identity is
\[
 {}_3F_2^{(p)}(a,1-a,1/2;1,1;4x(1-x))
                  ={}_2F_1^{(p)}(a,1-a;1;x)^2 .                \tag{5}
\]
The right argument is \(x\). The display in the proof of 1.7(I) in
§8 of v3 uses \(4x(1-x)\) on the right as well, which already gives
the wrong linear coefficient for \(p>3,\ a(1-a)\ne0\).

For completeness put \(s=x(1-x),\ q=1-2x,\ D=s\,d/dx,\ c=a(1-a)\).
For \(a\in\mathbf F_p\) the Gauss polynomial \(H\) on the right
satisfies \(D^2 H=csH\), so its square solves
\[
                      (D^3-4csD-2csq)Y=0 .
\]
On functions of \(t=4s\), \(D=q\theta_t\) with
\(\theta_t=t\,d/dt\). The displayed operator becomes
\(q(\theta_t^3-t(\theta_t+a)(\theta_t+1-a)(\theta_t+1/2))\).
The left side of (5) solves it by the coefficient recurrence including
the last term. Both polynomials have degree at most
\(2\min(m(a),m(1-a))\le p-1\) and value 1 at zero. The first
nonzero term of their difference at order \(0<i<p\) would give
leading multiplier \(i^3\), impossible. This proves (5) and the
value bound by taking at most two square roots.

These bounds give no restriction on the support of the values.
They are weaker than the order \(\sqrt p\log p(\log\log p)^2\)
sought in the geometric statements where those apply. We have not
verified the class-number argument, the claimed lower bounds or the
K3 assertions.

## The characteristic-zero assertion

**Theorem (corrected independence criterion).** For
\(\alpha,\beta\in\mathbf Q\), the series
\(F={}_2F_1(\alpha,\beta;1;x)\) and its derivative are algebraically
independent over \(\mathbf C(x)\) if and only if neither upper
parameter is an integer.

For example \(\alpha=\beta=1\) meets the conditions of Corollary 5.1
of v3, but \(F=1/(1-x)\). The corrected boundary agrees with the
classical irreducibility condition at lower parameter 1 in
[Beukers, Corollary 2.2.2](https://pages.uoregon.edu/njp/beukers.pdf).
The following proof uses reduction of the entire series.

**Proof.** A nonpositive integral parameter gives a polynomial.
For a positive integer \(m\) in the first position, apply
\(\prod_{i=1}^{m-1}(\theta+i)/(m-1)!\) to \((1-x)^{-\beta}\).
This gives \(F\) by coefficients and is algebraic. The other position
is symmetric.

Now take two nonintegral parameters. The proof of the homogeneous
[two-variable proposition](CM_NEWTON_TRUNCATED_VALUES.md#counting-values-with-two-variables)
gives more than a bound on values. For every fixed \(D_0\) and large
enough \(p\), the elements
\[
            x^i H^j (H')^l,\qquad 0\le i\le D_0,\quad j+l\le D_0
\]
are linearly independent over \(\mathbf F_p(x^p)\). Indeed the
nonvanishing argument there bounds only the \(x\)-degree and total
degree in the last two variables. The degree in the independent
variable \(y\) is unrestricted during both resultant steps. Clear
denominators in \(y\), and use the linear height lower bound proved
above. The independence persists over \(\mathbf F_p((x^p))\)
inside \(\mathbf F_p((x))\), since the same basis
\(1,x,\ldots,x^{p-1}\) works over the smaller and larger constant
fields, preserving any nonzero minor.

For primes away from the denominators write
\(-\alpha=A+pA_1,\ -\beta=B+pB_1\) in \(\mathbf Z_p\).
For \(u\in\mathbf Z_p\) the coefficients \(\binom uj\) are integral
by approximation with nonnegative integers. The binomial series
for \(A+pA_1\) thus reduces to
\((1+x)^A(1+x^p)^{A_1}\) by the same approximation.
Multiplying the two binomial coefficient formulas at each index
\(j=pm+i,\ 0\le i<p\), yields
\[
     \overline F=H(x)G(x^p),\qquad
     G(y)=\sum_{m\ge0}\overline{\binom{A_1}{m}\binom{B_1}{m}}y^m .
\]
In particular \(G(0)=1\) and \(\overline{F'}=H'G(x^p)\).

A relation over \(\mathbf C(x)\) would give one with integer
coefficients after clearing denominators and descending the finite
linear dependence among monomials. The coefficient rows are rational
and a finite subset spans their row space. Choose a primitive
integer relation. Reducing it at a large prime gives a nontrivial
linear relation among the displayed elements with coefficients
multiplied by \(G(x^p)^{j+l}\), which are nonzero factors in the
larger constant field. This contradicts independence. \(\square\)

## Why the lower Gauss parameter matters

Remark 5.2 discusses the difficulty when the lower parameter changes.
There is an actual obstruction to a uniform sublinear zero count
without more hypotheses. For \(p\ge5\) set \(n=(p-3)/2\).
The natural truncation has the identity
\[
 {}_2F_1^{(p)}(3/2,1;2;x)
  =\sum_{j=0}^n\frac{(-1)^j\binom nj}{j+1}x^j
  =\frac{1-(1-x)^{n+1}}{(n+1)x}.
\]
It has exactly \((p-3)/2\) roots in \(\mathbf F_p\). Indeed
\(1-x\) ranges over the nonzero squares other than 1, and the
removable value at zero is 1.

## Finite evidence

Run [the companion checker](verify_cm_newton_kummer_and_gauss.py)
in SageMath 10.9 with `sage -python verify_cm_newton_kummer_and_gauss.py`.
It tests the stopping rule and the shifted equation, including the
lower cutoff, the exponential relation and the leading-form argument.
It checks the Gauss multiplicities, (5), the lower-parameter
counterexample and the first binomial digit factorization.
At primes from 5 through 43 the checker covers 9168 Kummer cases
(including 4488 positive shifts), 8244 Gauss pairs and 276 instances
of (5). At \(p=1009\), \(n=2,\ \alpha=1\), the 90 substituted
monomials have ranks 66 and 72 for \(\beta=1,3\) respectively.
The relations are \(x(V-U)-y\) and \(x(V-U)-2x^2-2y\), accounting
for exactly the two observed losses in dimension.

These finite checks do not prove the uniform estimates or establish
independent review.
