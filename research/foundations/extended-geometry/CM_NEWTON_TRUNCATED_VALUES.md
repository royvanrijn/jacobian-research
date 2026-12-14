# Power savings for values of truncated series

The [Riccati estimate](CM_NEWTON_RICCATI_ORDINARY.md) counts zeros
of polynomial solutions to a homogeneous equation. Two obstacles arise
when the target is an arbitrary value or the series ends only because
the next factorial is divisible by the characteristic. The derivative
at a level crossing is unknown, and the differential equation may
retain a term in \(x^p\). We keep the derivative as a variable and
that term as an independent constant. A resultant eliminates a variable
unless the relation is preserved by differentiation. In the examples
below such a relation would violate a local differential equation.

Throughout, \(p\) is odd, \(k=\overline{\mathbf F}_p\) and a count
is of distinct \(x\in\mathbf F_p\). In fact all estimates hold on
\(\{x\in k:x^p=\phi(x)\}\) for any \(\phi\in\mathrm{PGL}_2(k)\).

**Theorem (polylogarithms and polyexponentials).** For fixed \(r\ge1\)
put
\[
 L_i(x)=\sum_{j=1}^{p-1}\frac{x^j}{j^i},\qquad
 E_i(x)=\sum_{j=1}^{p-1}\frac{x^j}{j!\,j^i}.
\]
Take either \((L_1,\ldots,L_r)\) or \((E_0,\ldots,E_{r-1})\).
Every nontrivial linear combination over \(k\) of the chosen list
takes any prescribed value in \(k\) at most
\[
                     O_r\big(p^{1-1/(2^r+1)}\big)              \tag{1}
\]
times. More generally the same estimate, with the constant also
depending on \(s\), holds for a nonzero polynomial condition on the
list of total degree at most \(s\), with coefficients in \(k\).

**Theorem (Gauss series).** Let \(\alpha,\beta\in k\) and
\[
 H(x)=\sum_{j=0}^{p-1}
            \frac{(\alpha)_j(\beta)_j}{(j!)^2}x^j .
\]
The following bounds have absolute constants.

* If at least one upper parameter belongs to \(\mathbf F_p\), then
  \(H\) has \(O(p^{2/3})\) zeros.
* If neither belongs to \(\mathbf F_p\), then for every \(\lambda\in k\)
  the equation \(H(x)=\lambda\) has \(O(p^{4/5})\) solutions.
* Every nonconstant Legendre polynomial \(P_n\),
  \(1\le n\le(p-1)/2\), takes each value \(O(p^{4/5})\) times.

The last two bounds imply at least \(\gg p^{1/5}\) distinct values
on \(\mathbf F_p\). The first clause alone cannot give such a
conclusion. Taking \(\beta=1,\ \alpha=-(p-1)/2\) gives
\(H=(1-x)^{(p-1)/2}\), with just three values on the prime field.

## Comparison

[Ghosh and Ward, Theorems 1 and 2 in the arXiv text](https://arxiv.org/pdf/1210.1893)
bound the zero counts for \(L_i\) with \(i\ge2\) and \(E_i\) with
\(i\ge1\) by \(O_i(p/\log p)\) and \(O_i(p/\sqrt{\log p})\)
respectively. Their discussion following Theorem 2 identifies degree
growth in the independence argument as a difficulty. Here repeated
elimination costs an exponent exponential in the **number of variables**,
which is fixed as \(p\) grows. For example (1) gives \(O(p^{4/5})\)
for \(L_2\) and \(E_1\) and \(O(p^{8/9})\) for \(L_3\) and \(E_2\).
The case \(r=1\) recovers the classical exponent \(2/3\).

For Gauss series compare [Ghosh and Ward, v3, Theorem 1.1 and §§4–5](https://arxiv.org/pdf/1601.06765v3).
That version proposed \(O(p^{11/12})\) for zeros with nonzero
parameters and nonzero sum over finite extensions, using the same
termination convention. The [withdrawal in v4](https://arxiv.org/abs/1601.06765)
reports uncorrected errors. The arguments here use neither that bound
nor its independence step. These comparisons concern the specified
texts and do not establish priority.

## The common multiplicity argument

Let \(y\) be independent of \(x\), and take \(K=k(y)(x)\) with
derivative in \(x\) fixing \(y\). Consider variables \(T_1,\dots,T_r\)
and a derivation
\[
 \mathcal D=A(x)\partial_x+\sum_i B_i(x,y,T)\partial_{T_i}
\]
where \(A\ne0\), all coefficient degrees in \(x\) are at most
\(d\ge1\), and each \(B_i\) has \(y\)-degree at most one and total
\(T\)-degree at most one. Suppose substitution \(y=x^p,\ T_i=H_i(x)\)
with \(\deg H_i<p\) intertwines \(\mathcal D\) and \(A\,d/dx\).
Use degrees \((a,b,c)\) in \(x,y,T\), the last a total degree.
In this section put \(a=n^2,\ b=c=n\).

**Lemma (multiplicity).** Suppose every nonzero polynomial of degrees
at most \((a,b,c)\) stays nonzero after substitution. For \(n\)
sufficiently large in terms of \(d,r,s\) with \(n^2<p\), the number of
points on \(x^p=\phi(x)\) with \(S(H_1,\ldots,H_r)=0\), where
\(0\ne S\in k[T]\) has degree at most \(s\), is \(O_{d,r,s}(p/n)\).

**Proof.** Constant conditions are immediate. For an auxiliary \(F\)
in the stated box impose
\[
                (\mathcal D^i F)(x,\phi(x),T)=0\bmod S(T),
                \qquad 0\le i<t .
\]
Clear the denominator of \(\phi\) to power \(b+i\).
The \(x\)-degree is then at most \(a+b+(d+1)i\). In the \(T\)
variables the dimension through degree \(c\) modulo \(S\) is
\(\binom{c+r}{r}-\binom{c-\deg S+r}{r}=O_{r,s}(c^{r-1})\)
for \(c\ge s\), by multiplication by \(S\). Thus there are
\(O_{d,r,s}(t(n^2+t)n^{r-1})\) linear constraints against
\((a+1)(b+1)\binom{c+r}{r}\gg_r n^{r+3}\) coefficients.
Choose \(t=\lfloor\epsilon n^2\rfloor\) for a sufficiently small
fixed positive \(\epsilon<1\). There is a nonzero \(F\).
After substitution this gives a nonzero polynomial of degree at most
\(a+pb+(p-1)c\). Its multiplicity is at least \(t\) at each counted
point away from \(A=0\), by the first \(t\) iterates of \(A\,d/dx\)
starting with order zero and \(t<p\). Adding at most \(d\) exceptions
proves the lemma. \(\square\)

## How to discard a variable

Suppose an irreducible \(f\in k[x,y,T]\) of \(x\)-degree at most \(a\)
and total \(T\)-degree at most \(c\) vanishes after substitution, with
positive degree in \(T_r\). Either \(f\) divides \(\mathcal D f\)
over \(K[T]\), or
\[
                    \operatorname{Res}_{T_r}(f,\mathcal D f)
\]
is nonzero, vanishes after substitution and has \(x\)-degree at most
\((2a+d)c\) and remaining total \(T\)-degree at most \(2c^2\).
This follows from Gauss's lemma and the bidegrees of the resultant.
The vanishing follows from the polynomial Bézout identity even if
specialization drops the formal degree. Whenever the degree in \(x\)
is below \(p\), a nonzero polynomial in \(x,y\) alone cannot vanish
at \(y=x^p\), by disjoint exponents. At any step one can factor and
retain an irreducible factor vanishing after substitution.

## Two triangular systems

Use \(\theta=x\,d/dx\). The chains for (1) satisfy
\[
 \theta T_i=T_{i-1}\quad(i\ge2),\qquad
 \theta T_1=
 \begin{cases}
 (x-y)/(1-x) & (L_1),\\
 xT_1+x+y & (E_0).
 \end{cases}                                                     \tag{2}
\]
Indeed \(\sum_{j=1}^{p-1}x^j=(x-x^p)/(1-x)\) and
\((p-1)!=-1\bmod p\). On the polynomial ring use
\(\mathcal D=(1-x)\theta\) in the first case and
\(\mathcal D=\theta\) in the second, so \(d=2\) suffices for both.

**Lemma (no preserved relation).** In either system, a polynomial
\(f\) of positive total \(T\)-degree less than \(p\) and \(x\)-degree
less than \(p\) cannot divide \(\mathcal D f\) over \(K[T]\).

**Proof.** Suppose it does. Since the operator preserves the degree
filtration, \(\theta f\) is a scalar in \(K\) times \(f\).
Order monomials lexicographically with \(T_r\) first, then
\(T_{r-1}\), down to \(T_1\). Divide \(f\) by its leading coefficient.
Each resulting coefficient is a rational function in \(x\) of numerator
and denominator degrees below \(p\). This normalization also bounds
the pole order of every coefficient by \(p-1\).
All changes of monomial in (2) strictly decrease that order.
The new equation is therefore \(\theta f=0\) in the first case
and \(\theta f=j_0 x f\) in the second, with \(j_0\) the exponent
of \(T_1\) in the leading monomial.

Use the nilpotent operator
\(N=\sum_{i\ge2}T_{i-1}\partial_{T_i}\) on each fixed homogeneous
degree. For any constant nilpotent matrix \(N_*\), the equation
\((\theta_x+N_*)W=0\), with \(\theta_x=x\partial_x\) on coefficients
only, forces such a vector \(W\) to be independent of \(x\) and
\(N_*W=0\). Indeed expand over \(k(y)(x^p)\) in \(1,x,\dots,x^{p-1}\).
On the \(i\)-th summand \(iI+N_*\) is invertible for \(i\ne0\).
A rational function in \(x^p\) of height below \(p\) is constant
in \(x\).

For the logarithms let \(F_j\) be the homogeneous part of degree \(j\)
and \(l=\deg_T f\). The top part satisfies
\((\theta_x+N)F_l=0\), so it is constant in \(x\) and killed by \(N\).
The next part satisfies
\[
             (\theta_x+N)F_{l-1}
                    =-\frac{x-y}{1-x}\partial_{T_1}F_l .
\]
A pole at \(x=1\) on the left in \(F_{l-1}\) would produce a pole of
order at least two by differentiation, as its order is below \(p\).
Thus the right side must be regular, forcing
\(\partial_{T_1}F_l=0\). Since \(l<p\), \(F_l\) is independent of
\(T_1\). Now \(NF_l=0\) successively forces independence of \(T_2\)
through \(T_r\) by taking coefficients of the preceding variable.
This contradicts \(l>0\).

For the exponentials put \(N_*=\sum_{i\ge3}T_{i-1}\partial_{T_i}\)
and write \(F_l=\sum_j T_1^j W_j(T_2,\dots,T_r)\). Then
\[
     (\theta_x+(j-j_0)x+N_*)W_j=-\partial_{T_2}W_{j-1},       \tag{3}
\]
where the missing derivative for \(r=1\) and \(W_{-1}\) are zero.
For \(\lambda\ne0\) the equation
\((\theta_x+\lambda x+N_*)W=C_0\) with \(C_0\) independent of \(x\)
forces \(W=C_0=0\) for the stated coefficient heights. A finite pole
away from zero increases in order under \(\theta_x\). At zero a pole
of order \(m\) gives the invertible leading matrix \(-mI+N_*\).
A nonzero polynomial vector is impossible by its highest degree after
multiplication by \(\lambda x\). These pole comparisons may be made
over an algebraic closure of \(k(y)\).

Equation (3) gives \(W_j=0\) for \(j<j_0\) and \(W_{j_0}\) independent
of \(x\) and killed by \(N_*\). At \(j_0+1\), if \(j_0<l\), it forces
\(\partial_{T_2}W_{j_0}=0\) and \(W_{j_0+1}=0\). All further terms
vanish. As before \(W_{j_0}\) must be independent of every remaining
variable. Hence \(j_0=l\) and \(F_l=T_1^l\) by normalization.
In degree \(l-1\) the right side of (3) gains the additional term
\(-l(x+y)\) at \(j=l-1\) from the affine part of (2). All earlier
coefficients are zero. The coefficient \(w\) at \(j=l-1\) must solve
\((\theta_x-x)w=-l(x+y)\). It cannot have a pole at zero, and the
constant terms there disagree. This proves the lemma. \(\square\)

**Proof of (1).** Begin with \((a_0,c_0)=(n^2,n)\) and update
\(a_{i+1}=(2a_i+2)c_i,\ c_{i+1}=2c_i^2\).
Then \(c_i\ll_r n^{2^i}\), \(a_i\ll_r n^{2^i+1}\) for \(i\le r\).
Take \(n=\lfloor\delta_r p^{1/(2^r+1)}\rfloor\) with \(\delta_r>0\)
small enough that all these degrees are below \(p\). For large \(p\)
a relation in the initial box would successively lose its last
variable by the preceding two arguments, skipping unused variables.
This ends in an impossible relation in \(x,y\) alone. Apply the
multiplicity lemma. Bounded primes are absorbed into the constant.
\(\square\)

## A second-order equation with a retained top term

Write \(P(Z)=P_2 Z^2+P_1 Z+P_0=(Z+\alpha)(Z+\beta)\).
The proof in the nonterminating case also works for any polynomial
\(P\) of degree at most two with \(P(j)\ne0\) for every \(j\in\mathbf F_p\).
For this more general convention define \(h_0=1\),
\(j^2h_j=P(j-1)h_{j-1}\) for \(1\le j<p\) and
\(H=\sum_{j=0}^{p-1}h_jx^j\). Set \(\kappa=-P(-1)h_{p-1}\). Then
\[
  (\theta^2-xP(\theta))H=\kappa x^p .
\]
Equivalently, writing primes for ordinary derivatives,
\[
 AH''+B H'+CH=J(x,x^p),\quad
 A=x^2(1-P_2 x),\quad B=x(1-(P_2+P_1)x),\quad
 C=-P_0x,\quad J(x,y)=\kappa y .                              \tag{4}
\]
Retaining \(J\) is essential when \(\kappa\ne0\).

**Lemma (low-height obstruction).** Suppose \(\kappa\ne0\).
The Riccati equation
\[
            \theta w=-w^2+\frac{x(P_1w+P_0)}{1-P_2 x}           \tag{5}
\]
admits no solution whose irreducible equation in \(k(y)[x,w]\)
has \(w\)-degree \(1\le m<p\), \(x\)-degree at most \(D\) and
\((2m-1)D<p\).

**Proof.** Write \(g\) for the primitive irreducible equation.
With \(\theta_x\) acting on coefficients put
\[
 \mathcal L=\theta_x+
       \left(-w^2+\frac{x(P_1w+P_0)}{1-P_2 x}\right)\partial_w .
\]
Differentiating at the solution gives \(g\mid\mathcal Lg\) over
\(K[w]\), since \(g\) is separable in \(w\). Hence
\(\mathcal Lg=(-mw+\lambda)g\) with \(\lambda\in K\).
Primitivity gives \(g(0,w)\ne0\), so \(\lambda\) is regular at zero.
There \(g(0,w)\) is an eigenvector of
\(N=-w^2\partial_w+mw\) on polynomials of degree at most \(m\).
This operator sends \(w^j\) to \((m-j)w^{j+1}\), hence is nilpotent
with kernel spanned by \(w^m\). Thus the leading coefficient is a
unit at zero. Normalize \(g\) to be monic, changing \(\lambda\) by
a term vanishing at zero.

Put \(w_0=\theta H/H\), regular and zero at zero. It satisfies
(5) with the additional term \(\kappa x^p/((1-P_2x)H)\) on the
right. In the coordinate \(v=w-w_0\) the derivation sends \(v\) to
\[
          -v^2+q(x)v+b(x),\qquad
 q=\frac{xP_1}{1-P_2x}-2w_0,\qquad
 b=\frac{-\kappa x^p}{(1-P_2x)H}.
\]
Thus \(q(0)=0,\ \operatorname{ord}_0 b=p\). The shifted monic
polynomial \(G=g(x,v+w_0)\) satisfies
\[
  (\theta_x+N+qv\partial_v+b\partial_v)G=\lambda_*G,\qquad
        \lambda_*(0)=0 ,
\]
where \(N\) now acts on \(v\). In fact \(G\equiv v^m\bmod x^p\).
For \(1\le i<p\), assuming all earlier positive coefficients vanish,
\((iI+N)[x^i]G\) is a scalar multiple of \(v^m\). Since \(iI+N\)
is invertible and preserves that line, monicity forces
\([x^i]G=0\).

For \(m\ge2\) it follows that the resultant of the original primitive
\(g\) and \(g_w\) vanishes modulo \(x^p\), since the leading coefficient
is a unit and the reduction is a power of a linear form even modulo
\(x^p\). This contradicts separability and the degree bound
\((2m-1)D<p\). For \(m=1\) the solution has \(v=O(x^p)\), impossible
at degree \(p\) in \(\theta v=-v^2+qv+b\), as the left coefficient
is zero and the right coefficient is \(-\kappa\). \(\square\)

## Counting values with two variables

Use the derivation
\[
 \mathcal D=A\partial_x+AV\partial_U+(J-BV-CU)\partial_V
\]
on \(x,y,U,V\), with \(y\) constant and substitution
\(U=H,\ V=H'\). In addition to (4) with \(\kappa\ne0\), consider
the homogeneous case \(J=0\) with the hypotheses of the
[Riccati root estimate](CM_NEWTON_RICCATI_ORDINARY.md#a-uniform-prime-field-estimate)
and \(H\) nonconstant. In the latter case let \(h\) be the height of
\(H'/H\), the larger degree after cancellation.

**Proposition (two variables).** For (4) with \(\kappa\ne0\), every
nonzero polynomial condition of bounded degree on \(H,H'\) has
\(O_s(p^{4/5})\) solutions on the Frobenius graph, where \(s\) bounds
its degree. In the homogeneous case the same assertion holds with
constant depending also on the coefficient degree bound \(d\) when
\(h>2(2n^2+d)n\), where \(n=\lfloor\delta_d p^{1/5}\rfloor\) and
\(\delta_d>0\) is sufficiently small.

**Proof.** Take \(d\ge3\) bounding the coefficient degrees, \(a=n^2\),
\(c=n\), and set
\[
 L=(2a+d)c,\qquad M=2c^2.
\]
We can take \(\delta_d\) so small that for all large \(p\)
\[
      (2c-1)(a+c)<p,\quad M<p,\quad (6M+1)L+Md<p .
\]
Suppose there is a vanishing irreducible factor \(f\) with degrees
at most \(a,c\) in \(x,(U,V)\). It involves \(U\) or \(V\).

First suppose \(f\mid\mathcal D f\). The quotient belongs to \(K\)
by total degree, so the top homogeneous form in \(U,V\) is preserved
up to a scalar by the linear part with \(J\) deleted. Over a splitting
field each of its linear factors is then preserved up to a scalar.
Indeed factor multiplicities are below \(p\), so differentiation
of a factor of multiplicity \(j\) would otherwise leave multiplicity
exactly \(j-1\). The factors are defined in separable extensions
since the degree is below \(p\). The factor \(U\) is impossible
as its derivative is \(AV\). Each remaining factor \(V-uU\) gives
\[
                     u'=-u^2-(B/A)u-C/A .                       \tag{6}
\]
For (4), \(w=xu\) solves (5) and is a root of the top form evaluated
at \(U=x,\ V=w\). This gives an irreducible equation of degrees
at most \(a+c,c\) in \(x,w\), contradicting the low-height lemma.
For the homogeneous case the trace and residue argument in the
[nonvanishing lemma](CM_NEWTON_RICCATI_ORDINARY.md#a-uniform-prime-field-estimate)
forces \(u=H'/H\). That argument for (6) starts directly with
\(1/(u-H'/H)\) if the solutions differ. The top form evaluated at
\(1,u\) would give \(h\le a\) by Gauss's lemma.

Otherwise eliminate \(V\) as above if present. In either case we
are left with an irreducible \(W(x,y,U)\) vanishing after substitution
of \(x^p,H\), of degrees at most \(L,M\) in \(x,U\) and positive
\(U\)-degree. Write \(P_*=W_x,\ Q=W_U\). Differentiating twice after
substitution and using the equation for \(H\) shows that the following
polynomial vanishes after the same substitution, without any division:
\[
 E=-A(W_{xx}Q^2-2W_{xU}P_* Q+W_{UU}P_*^2)
      -B P_* Q^2+(CU-J)Q^3 .
\]
Its degrees in \(x,U\) are at most \(3L+d,3M+1\). The resultant
of \(W,E\) in \(U\) has \(x\)-degree at most \((6M+1)L+Md<p\),
so vanishing on \(y=x^p\) forces it to be identically zero.
This also covers \(E=0\). Thus \(W\mid E\) over \(K[U]\).
For a root \(z\) of \(W\) over \(K\), \(Q(z)\ne0\) by separability,
and implicit differentiation now gives
\[
                         Az''+Bz'+Cz=J(x,y).
\]

When \(\kappa\ne0\), the normalized field trace of \(z\) is a rational
solution of this equation with height at most \(L<p\), by the two
highest coefficients of \(W\). A pole of order \(j\) at zero is
impossible since \(\theta^2\) has leading multiplier \(j^2\ne0\).
A regular solution has zero constant term after application of
\(\theta^2-xP(\theta)\), in conflict with \(\kappa y\ne0\).

In the homogeneous case \(z\ne0\) since \(W=U\) cannot be a relation.
Now \(z'/z\) solves (6) in degree \(e=[K(z):K]\le M<p\), hence equals
\(H'/H\). The norm of \(z\) has height at most \(L\) by the outer
coefficients of \(W\), while its logarithmic derivative is \(eH'/H\)
of height \(h>2L\), impossible by differentiating a quotient.
This proves nonvanishing in the box. The multiplicity lemma with
\(r=2\) proves the proposition. \(\square\)

## Finishing the Gauss bounds

**Proof of the Gauss theorem.** When neither parameter is in
\(\mathbf F_p\), all \(P(j)\) are nonzero and \(\kappa\ne0\).
Apply the proposition to \(U-\lambda\). When both are in the prime
field the [terminating Gauss estimate](CM_NEWTON_RICCATI_ORDINARY.md#terminating-gauss-series)
applies directly to zeros.

Suppose exactly one parameter is in the prime field. Here
\(\kappa=0\) and \(B/A=1/x-(\alpha+\beta)/(1-x)\) has residue
\(\alpha+\beta\notin\mathbf F_p\) at 1. We justify the one change to
the [nonvanishing argument](CM_NEWTON_RICCATI_ORDINARY.md#a-uniform-prime-field-estimate)
for \(R=H/H'\), assuming \(H\) nonconstant. With \(u_0=H'/H\), every
other solution \(u\) of (6) of degree \(e<p\) over \(K\) gives
\[
            v=1/(u-u_0),\qquad v'=1+(2u_0+B/A)v .
\]
Its normalized trace gives a particular solution \(v_1\in K\).
Specialize \(y\) at a constant in \(k\) avoiding an identically zero
denominator to obtain a particular solution \(v_2\in k(x)\).
If \(v-v_2\ne0\), its field norm has logarithmic derivative
\(e(2u_0+B/A)\), impossible because the residue at 1 is outside
\(\mathbf F_p\) whereas the logarithmic derivative of a rational
function has integral residues reduced modulo \(p\).
Thus all possible \(u\) lie in \(k(x)\). A preserved irreducible
relation in that proof would now have a root \(1/u\in k(x)\).
By primitivity it is the corresponding linear polynomial over \(k[x]\)
up to a constant. To vanish at \(y=x^p,\ T=R\) this linear polynomial
must have root \(R\), again contradicting its \(x\)-degree. This
proves the same \(O(p^{2/3})\) root count.

Finally use the homogeneous case with \(H=P_n(1-2x)\), here writing
\(n\) for the Legendre index. All roots are simple. Neither endpoint
is a root since \(P_n(\pm1)=(\pm1)^n\), and at any other point a
multiple root of order \(2\le j<p\) contradicts the leading term
\(j(j-1)\) of the second derivative in the equation. Thus \(h=n\).
Below or at the height threshold of the proposition the elementary
degree bound for \(H-\lambda\) is \(O(p^{3/5})\), and above it the
proposition applies. The affine change to the Legendre argument
preserves the class of fractional linear Frobenius graphs.
\(\square\)

**Corollary (values of partial Hasse polynomials).** For the two
[quotient families](CM_NEWTON_PADE_TERMINATION.md), at each of the
places allowed there, each **nonconstant** normalized \(H_j\) takes
any prescribed value in \(k\) on at most \(O(p^{4/5})\) prime-field
parameters. For all sufficiently large \(p\) the same estimate holds
for any fixed-degree nonzero polynomial condition on \(H_j,H_j'\),
uniformly in the coefficients.

**Proof.** The homogeneous equations and integrating factors were
checked in the [all-places estimate](CM_NEWTON_RICCATI_ORDINARY.md#two-quotient-quintics).
The degree and multiplicity calculation in the quotient note gives
degrees at least \(\lfloor(p-3)/4\rfloor\) and at most one double
root, with no higher multiplicities. Thus \(h\ge\deg H_j-1\) exceeds
the threshold for large \(p\). The bounded smaller primes are harmless.
\(\square\)

## Internal checks

Run [the companion checker](verify_cm_newton_truncated_values.py)
under SageMath 10.9 with
`sage -python verify_cm_newton_truncated_values.py`.
It verifies the differential identities on explicit truncations,
tests a nonzero top term over quadratic fields, and checks column
independence directly over \(\mathbf F_p(x^p)\) or its extension by
constants. These finite computations test the elimination argument
on small boxes. With \(a=c=2\) the two chains at 65537 give ranks
9, 18 and 30 in orders one through three. At 1009 the Legendre,
conjugate, opposite and repeated parameter tests give rank 18,
and the mixed test with homogeneous monomials gives rank 9.
In each case this is the number of columns. A minor in the first
\(p\) Taylor coefficients is the specialization at \(y=0\) of a
minor in the basis \(1,x,\ldots,x^{p-1}\) over \(k(y)\) with
\(y=x^p\), so full rank there suffices.
The claimed exponents depend on the written proofs.
The fixed-center density question for the real-cubic threefold is
unchanged.
