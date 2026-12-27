# Time periods after polynomial substitution in a plane chart

Let \(q\ge2\) be an integer. Over \(\mathbb C\) take polynomials
\(A,C\) in one variable and a nonconstant polynomial \(\varphi\). Put
\[
 X=\varphi(x),\qquad s=Xy+1,\qquad w=1+X^{q-1}s,\qquad
 P=yA(w)+X^{q-2}sC(w),\qquad
 F=(w-1)A,\quad B=(w-1)C-A .
\]
Throughout assume \(P\) is a submersion and every fibre is irreducible.
Use the time form \(\omega=dy/P_x=-dx/P_y\) on the fibres. We prove
nonvanishing of a period for the full quadratic case \(q=2\), apart
from the linear coordinate, and give criteria in every higher power.
No degrees of the input polynomials are bounded.

For \(q=2,\ \varphi=x\) this starts from the
[quadratic chart theorem](PLANE_PERIODS_AT_INFINITY.md#a-family-containing-the-briançon-polynomial).
A nonlinear substitution changes the time form by a nonconstant factor.
There is some overlap for even powers with the symmetry condition in
[Moskowicz, Theorem 4.7](https://arxiv.org/abs/1410.7705). Reflection
in \(x\) is conjugate to exchange of the two variables. The argument
here computes the obstruction on the curve itself, including odd powers,
and uses no involution theorem.

## Reduction to a power

**Lemma PlaneSubstitutionBalance.**
Either \(P\) is a nonzero constant multiple of \(y\), or
\[
  \gcd(F,B)=1,\quad F\text{ has a simple zero at }1,\quad
  b=\deg B\ge1,\qquad \deg F=qb .
\]
In the latter case an affine change of \(x\) makes \(\varphi=x^m\),
\(m=\deg\varphi\), changing the time form only by a nonzero constant
under identification of the fibres.

Write \(P_0(X,y)\) for the polynomial before substitution. It is a
submersion by the chain rule, since \((x,y)\mapsto(X,y)\) is surjective.
Each of its fibres is the image of the corresponding irreducible fibre.
At fixed \(X\ne0\) the variable \(w\) is an affine coordinate in \(y\).
Using \(s=(w-1)/X^{q-1}\) and \(y=(s-1)/X\) gives
\[
       P_0=F(w)/X^q+B(w)/X,\qquad
       P_y=F'(w)+X^{q-1}B'(w).
\]
We have \(A(1)\ne0\). Otherwise \(X=0\) lies in a fibre of \(P_0\),
so that fibre is the line and is reduced. Then \(P_0\) is affine
linear in \(X\), impossible since at fixed general \(w\) it tends to
zero as \(X\to\infty\). Hence \(F\) has a simple zero at 1 and
\(B(1)=-A(1)\ne0\). A common root elsewhere would make the nonconstant
\(w-\alpha\) divide \(P_0\), forcing association by irreducibility and
reducedness of level zero. This contradicts variation in \(y\) on
\(X=0\).

Away from the roots of \(BF\), any zero of \(qB'F-BF'\) gives a critical
point, by taking \(X^{q-1}=-qF/B\) and differentiating at fixed \(w\)
and fixed \(X\). At each root of \(BF\) the order of this polynomial is
the multiplicity minus one by coprimality. It is nonzero since \(F\)
has a simple root at 1. If \(d=\deg F\ne qb\), its degree is \(b+d-1\).
Thus \(BF\) has only one distinct root, forcing \(B\) constant and
\(F\) linear. Then \(A\) is constant and \(C=0\).

In the balanced case \(d=qb>b\), a nonzero critical value \(X_0\)
of \(\varphi\) would make \(P_x=0\) along a whole line on which the
restriction in \(y\) has degree \(d\ge2\). Its derivative must vanish
somewhere. Thus every zero of \(\varphi'\) lies over zero. Counting
multiplicities shows that \(\varphi\) has one distinct root, proving
the assertion, including degree one.

## The quadratic case in all substitution degrees

**Theorem PlaneSubstitutedQuadraticPeriod.**
If \(q=2\) and \(P\) is not a constant multiple of \(y\), its time
form has a nonzero period on each general fibre. In particular it
admits no polynomial companion.

Work in the balanced case of the lemma. For \(m=1\) use the quadratic
chart theorem. Suppose \(m>1\). On a general level \(t\), before
adjoining \(x^m=X\), use the curve
\[
     t X^2-BX-F=0,\qquad Y=2tX-B,\qquad Y^2=B^2+4tF .
\]
The right hand side is squarefree of degree \(2b\) for general \(t\).
A multiple root away from \(BF=0\) requires a critical value of
\(-B^2/(4F)\), a nonconstant rational function. Its zero and pole
sets do not give roots of the displayed polynomial for \(t\ne0\).
There are two points at infinity. At each, \(X=(Y+B)/(2t)\) has
pole order \(b\), since the top coefficient of \(F\) is nonzero.
The point \(X=0,w=1\) is a simple zero of \(X\) by the simple root
of \(F\) and \(B(1)\ne0\). Thus adjoining \(x\) gives a connected
cyclic cover of degree \(m\), by Eisenstein there.

Differentiation on the curve gives
\[
                 \omega=-\frac{dw}{m x^{m-1}Y}.
\]
Suppose there is a rational primitive \(H\) on the cover. Project it
to the character \(H(\zeta x,w)=\zeta H(x,w)\) of the time form by
averaging, for \(\zeta^m=1\). Then \(S=x^{m-1}H\) descends to the
double cover. It is regular over finite \(w\). Indeed \(dw/Y\) is
regular there, including at the simple branch points, and \(x\)
has no finite poles. A pole of \(H\) raises its order by one in
\(dH\), so multiplication by \(x^{m-1}\) removes it.

At either infinity downstairs \(dw/Y\) has order \(b-2\). Even when
\(b=1\), pulling back gives at worst a simple pole, removed by the
zero of \(x^{1-m}\). Thus \(H\) is regular over infinity. The pole
order of \(S\) downstairs at either point is at most \(b(m-1)/m<b\),
by dividing the upstairs bound by the ramification index. On the smooth
finite double cover write \(S=S_0(w)+Y S_1(w)\) with polynomial
coefficients. The involution exchanges the two infinities, so the odd
part \(Y S_1\) has the same strict pole bound at both. Hence \(S_1=0\).

Finally \(H=x^{1-m}S_0(w)\). Put \(\gamma=(m-1)/m\). Its derivative
equation and the quadratic relation give
\[
 YS_0'-\gamma(B'+F'/X)S_0=-1/m,\qquad
                  1/X=(Y-B)/(2F).
\]
The coefficient of \(Y\) forces
\(S_0'/S_0=\gamma F'/(2F)\), with \(S_0\ne0\) by the equation.
The residue at \(w=1\) would be \(\gamma/2\), strictly between zero
and one. A rational logarithmic derivative has integer residues.
This proves nonexactness and hence a nonzero period by path integration
and meromorphic extension at the punctures.

The hypotheses occur for unbounded \(m\). In fact every submersion
in the original quadratic family with all fibres irreducible stays
such under \(X=x^m\). On \(x=0\) the \(y\)-derivative is \(A(1)\ne0\),
and elsewhere the substitution is étale. On each original fibre
the unique point with \(X=0\) is a simple zero of \(X\). Eisenstein
there proves irreducibility after adjoining \(x\) (the monic quotient
is free over the original coordinate ring and injects into its generic
localization). This applies, for example, to the
[delayed neck family](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-degeneration-with-a-late-first-period).

## Two degenerations in higher powers

**Theorem PlaneSubstitutionRootPeriods.**
Take the balanced case, \(q\ge3\), with \(m\) as in the lemma. Any
one of the following conditions forces a nonzero time period and
excludes a polynomial companion.

* \(F\) is squarefree, or \(m\) does not divide \(b\).
* \(B\) has a multiple root.
* \(F\) has a root of multiplicity \(f\ge2\) with
  \(q/f+1/m\notin\mathbb Z\).

In particular a remaining configuration requires \(m\mid b\),
squarefree \(B\), and at least one multiple root of \(F\), each
such multiplicity satisfying \(q/f+1/m\in\mathbb Z\).

Here is the period criterion used below. On a parameter line a nonzero
algebraic differential which is a product of rational powers times the
coordinate differential has local exponents \(\delta\), meaning order
\(\delta-1\) before taking roots. The
[integer bound](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#forcing-a-period-from-the-orders-alone)
applies verbatim on the cyclic cover making it single-valued. In
particular three nonintegral exponents and all other exponents equal
to one preclude exactness. A zero exponent gives a nonzero residue.
Passing to a further finite cover cannot make a nonexact form exact,
by normalized trace in characteristic zero.

In each chart below take a compact loop avoiding all exceptional
parameters on the finite cover choosing the indicated roots. After
clearing the fractional powers of \(t\) or \(1/t\), the equations
for the rescaled variables have simple limiting roots on the loop.
The implicit function theorem and compactness give closed nearby loops,
with uniformly converging differentials after removing the stated base
factor. Thus a nonzero period of a limiting form gives a nonzero period
on all sufficiently close punctured levels. All charts use \(X\ne0\),
so \(y=(w-1-X^{q-1})/X^q\) recovers affine points.

First let \(t\to\infty\) with \(w\) fixed away from the roots of \(F\).
Put \(x=t^{-1/(qm)}u\). Then
\[
 u^{qm}=F+t^{-(q-1)/q}B u^{m(q-1)},\qquad
 \omega=\frac{-dw}{m x^{m-1}X^{q-2}(qtX-(q-1)B)} .
\]
The second expression follows by differentiation of the level equation.
Removing the factor \(t^{-1/(qm)}\) gives the limit
\[
             -\frac{dw}{qm\,u^{qm-1}},\qquad u^{qm}=F(w).
\]
A root of multiplicity \(f\) has exponent \(1-f(1-1/(qm))\), and
infinity has exponent \(qb-b/m-1>0\). For squarefree \(F\) the
differential is nonzero holomorphic on the complete cover, so is
nonexact. If \(m\nmid b\), infinity is nonintegral and no finite
marked exponent is a positive integer. There are at least two
distinct roots since the root 1 is simple and \(qb>1\). The integer
bound proves nonexactness.

Next take a multiple root \(\alpha\) of \(B\) of multiplicity \(k\)
and let \(t\to0\). Write \(B_k\) for its first nonzero Taylor
coefficient. Set
\[
 X=t^{-1/q}v,\qquad w=\alpha+t^{(q-1)/(qk)}u .
\]
From \(tX^q=F+BX^{q-1}\) the limiting equation is
\(B_k u^k=(v^q-F(\alpha))/v^{q-1}\). Using
\(\omega=-dx/(F'+X^{q-1}B')\), the leading form up to a nonzero
constant after removing \(t^{-1/(qm)+(q-1)/(qk)}\) is
\[
           v^{1/m-1-(q-1)/k}(v^q-F(\alpha))^{-1+1/k}\,dv .
\]
On the line \(V=v^q\) the exponents at \(0,F(\alpha),\infty\) are
\[
       \frac1{qm}-\frac{q-1}{qk},\qquad \frac1k,\qquad
                        1-\frac1{qm}-\frac1{qk}.
\]
The last two lie strictly between zero and one. The first is strictly
between minus one and one. Either there is a residue or all three
exponents are nonintegral. Both cases give a period.

Finally take a multiple root \(\alpha\) of \(F\) of multiplicity \(f\),
with first coefficient \(F_f\), and let \(t\to\infty\). Set
\[
       X=t^{-1}v,\qquad w=\alpha+t^{-(q-1)/f}u .
\]
Now \(F_f u^f=v^{q-1}(v-B(\alpha))\) in the limit. In \(P_y\) the
term \(F'\) dominates \(X^{q-1}B'\) on these loops. After removal of
\(t^{-1/m+(q-1)(1-1/f)}\), the leading form up to a nonzero factor is
\[
        v^{1/m-1-(q-1)(1-1/f)}(v-B(\alpha))^{-1+1/f}\,dv .
\]
The exponents at \(0,B(\alpha),\infty\) are
\[
       1/m-(q-1)(1-1/f),\qquad 1/f,\qquad q-1/m-q/f .
\]
The first is nonpositive. If it vanishes use the residue, and otherwise
the last being nonintegral leaves no positive integral contribution to
the bound at three marked points. This proves the final exclusion.
