# Time periods after polynomial substitution in a plane chart

Let \(q\ge2\) be an integer. Over \(\mathbb C\) take polynomials
\(A,C\) in one variable and a nonconstant polynomial \(\varphi\). Put
\[
 X=\varphi(x),\qquad s=Xy+1,\qquad w=1+X^{q-1}s,\qquad
 P=yA(w)+X^{q-2}sC(w),\qquad
 F=(w-1)A,\quad B=(w-1)C-A .
\]
Throughout assume \(P\) is a submersion and every fibre is irreducible.
Use the time form \(\omega=dy/P_x=-dx/P_y\) on the fibres. Unless \(P\) is a
constant multiple of \(y\), we prove that the time form has a nonzero
period near a finite nonzero value, for **every** \(q\ge2\).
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

Thus a configuration escaping these two degenerations requires \(m\mid b\),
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

## A local period that forces rational descent

There is another degeneration, over a finite **nonzero** value, that
handles all the remaining multiplicity patterns. We give the local and
global arguments separately. The local argument works for an analytic
product density with a quadratic critical point in one variable.

**Lemma PlaneSeparatedPeriod.**
Let \(N\ge2\) and on a punctured bidisk (only \(z=0\) removed) put
\[
  \tau=U^2+z^N,\qquad
  d\tau\wedge\omega=A_0(U)\,dU\wedge\beta(z),\qquad
  \beta(z)=\sum_{j\ge0} b_j z^{j-1}dz ,
\]
where \(A_0\) is holomorphic with \(A_0(0)\ne0\) and the Laurent
series converges. If \(b_0\ne0\) or any \(b_j\ne0\) with \(N\nmid j\),
there is a loop with nonzero period on each sufficiently small nonzero
level. Consequently vanishing of the nearby periods requires
\(\beta=\psi(z^N)d(z^N)\) with \(\psi\) holomorphic at zero.

For \(b_0\ne0\) use a small circle around \(z=0\) on the sheet
\(U\sim\sqrt\tau\). Its residue is \(b_0 A_0(\sqrt\tau)/(2\sqrt\tau)\).
Otherwise set \(\xi=\exp(2\pi i/N)\), \(z=\tau^{1/N}v\). Join \(v=1\)
to \(v=\xi\) along the two radial segments with a small circular
detour about zero inside the unit disk. Lift to
\(U=\sqrt\tau\sqrt{1-v^N}\) and return on the other sheet. The endpoints
are simple branch points and the return gives a closed loop. For
each \(j>0\) the contribution is
\[
 b_j\tau^{j/N-1/2}
 \int_1^\xi
 \frac{A_0(\sqrt\tau\sqrt{1-v^N})+A_0(-\sqrt\tau\sqrt{1-v^N})}
      {2\sqrt{1-v^N}}\ v^{j-1}\,dv .
\]
The integrand extends over the detour's interior at zero. Thus one can
evaluate along the segments through zero even though the actual loop
avoids it. Rotation gives the factor \(\xi^j-1\) times the integral
from 0 to 1. In particular every term with \(N\mid j\) vanishes
identically. The radial integral tends to
\[
      A_0(0)\int_0^1 v^{j-1}(1-v^N)^{-1/2}dv\ne0 .
\]
The radial integrals are uniformly bounded for \(j\ge1\) by integrability
of the endpoint singularity. The convergent power series therefore
allows termwise integration and the least nonmultiple with nonzero
coefficient gives the first term. This argument works in a finite
covering chart as well, since the loop projects to a closed loop with
the same integral of the original form.

**Lemma PlaneLocalRationalDescent.**
Let \(Z\) be a nonconstant rational function on a projective line with
a simple zero. Suppose \(K\) is rational on that line and at **every**
ramification point of \(Z\) above \(\mathbb C^\times\), its germ is a
meromorphic function of \(Z\) alone. Then \(K\in\mathbb C(Z)\).

For comparison, [Álvarez, Bravo and Mardešić, Theorem 2.1](https://arxiv.org/abs/1101.1777)
relates equality on every pair of sheets of a rational function to
composition. Here the available equality is local and can involve only
part of a fibre.

Use the intermediate field \(\mathbb C(Z,K)\) and the corresponding
factorization through its smooth complete curve
\[
           \mathbb P^1\xrightarrow{\pi}Y\xrightarrow{R}\mathbb P^1,
                         \qquad Z=R\circ\pi .
\]
At a point as in the hypothesis with index \(r\), every nonzero
element of the intermediate field has order divisible by \(r\), by
substitution in meromorphic germs. In particular a local uniformizer
on \(Y\) has pullback order divisible by \(r\). Since indices multiply,
\(\pi\) absorbs the full index. Thus \(R\) is unramified above
\(\mathbb C^\times\). Its restriction there is a connected finite
covering, since removing finitely many points leaves \(Y\) connected.
The generator of the fundamental group acts as a single cycle by
transitivity. The simple zero of \(Z\) gives a point of index one
for \(R\) over zero, hence a fixed sheet for that cycle. Its degree
must be one, proving the lemma.

## Closing the substituted family

**Theorem PlaneSubstitutionPeriod.**
Under the hypotheses at the start, for every \(q\ge2\), either \(P\)
is a nonzero constant multiple of \(y\) or there is a \(c\in\mathbb C^\times\)
such that \(\omega\) has a nonzero period on every sufficiently close
level \(t\ne c\). In the second case there is no polynomial companion.
This includes the cases left by the two root tests. It uses only the
balance lemma and the preceding two descent lemmas.

Assume the balanced case and \(X=x^m\). Consider
\[
                   Z(w)=F(w)/B(w)^q .
\]
It has a simple zero at 1. It is finite and nonzero at infinity.
The balance proof shows that there are no finite ramification points
away from the zeros and poles. Write \(r\) for the local degree at
infinity and \(n_F,n_B\) for the numbers of distinct roots of \(F,B\).
Then
\[
                        r=n_F+n_B-1\ge2 .
\]
Indeed \(Z'=(BF'-qB'F)/B^{q+1}\) and the numerator has degree
\(qb+b-n_F-n_B\) by its complete root list in the balance proof.
A rational function with nonconstant term of order \(r\) in \(1/w\)
has derivative of order \(r+1\) there. Also \(n_F\ge2\) since
\(qb\ge2\) and 1 is a simple root.

Choose a meromorphic germ \(\lambda=(F/B)^{1/(q-1)}\) at infinity.
It has pole order \(b\). Substitute \(X=\lambda(w)v\) to separate
the variables in the following product.
\[
      P=D(w)g(v),\qquad D=B/\lambda,\quad D^{q-1}=1/Z,\qquad
      g=v^{-q}+v^{-1}.
\]
Take any \(v_*\) with \(v_*^{q-1}=-q\). This is a simple critical
point of \(g\) with nonzero value. Put \(c=D(\infty)g(v_*)\).
In local coordinates \(U\) at \(v_*\) and \(z_0\) at infinity we have
\[
     U^2=\log(g/g(v_*)),\qquad
     z_0^r=\log(D/D(\infty)),\qquad
     \tau=\log(P/c)=U^2+z_0^r .
\]
Use the logarithms near 1 taking value zero there, and absorb the units
into the local parameters by holomorphic roots. In particular \(z_0^r\)
is an invertible local function of \(Z-Z(\infty)\).

Pass to \(z_0=z^m\) to choose \(x=(\lambda v)^{1/m}\) single-valuedly.
For \(z\ne0\) small, the substitution and the formula for \(y\) above
give actual points of the affine source. The density for \(\tau\) is
\[
 \begin{aligned}
 d\tau\wedge\omega
 &=\frac{dx\wedge dy}{P}
   =\frac{X^{1/m-1-q}}{mP}\,dX\wedge dw\\
 &=\frac{v^{1/m-1-q}}{m\,g(v)}\,dv
       \wedge\frac{\lambda^{1/m-q}}{D(w)}\,dw .
 \end{aligned}
\]
Indeed \(w_y=X^q\), and all roots in the factorization may be chosen
consistently on the covering chart. The first factor is a holomorphic
unit times \(dU\). The second factor \(\beta\) in \(z\) has first
index
\[
                 j_0= m h,\qquad h=qb-b/m-1\ge0 ,
\]
since \(w\) has pole order \(m\). Its leading coefficient is nonzero.

Apply PlaneSeparatedPeriod with \(N=mr\). If its nonvanishing test
does not already succeed, \(j_0>0\) and \(\beta\) is a holomorphic
multiple of \(d(z^{mr})\) depending only on \(z^{mr}\). In particular
\(h\) is a positive multiple of \(r\). Since \(D\) is a holomorphic
unit in that same variable, the quotient
\(\lambda^{1/m-q}dw/dZ\) is a holomorphic function of \(Z\) near
this point. Raise to the power \(L=m(q-1)\) to obtain the rational
function
\[
         K(w)=\frac{(F/B)^{\,1-mq}}{(Z'(w))^L}.
\]
Its germ at infinity is a function of \(Z\) alone. Indeed both \(K\)
and \(Z\) are already defined downstairs and the covering parameter
maps onto a neighbourhood there. Infinity is the only ramification
point over \(\mathbb C^\times\), so PlaneLocalRationalDescent gives
\(K\in\mathbb C(Z)\).

At a root of \(F\) of multiplicity \(f\) the order of \(K\), divided
by that of \(Z\), is
\[
                     1-mq-L+L/f .
\]
It must be the same at all roots, as it is the order at zero of a
single rational function of \(Z\). Comparison with the simple root
at 1 forces \(f=1\) everywhere. Then \(r=qb+n_B-1\ge qb>h\),
contradicting the positive multiple condition. This proves nonvanishing
at the stated finite degeneration. In particular for the family above
any Keller pair with first component \(P\) is invertible, since the
only remaining first component is linear.

### Examples in every higher power

For \(q\ge3\) take \(B=w\), \(F=(1-w^q)/q\), \(A=F/(w-1)\) and
\(C=(B+A)/(w-1)\). These are polynomial data since \(A(1)=-1\).
First use \(X=x\). On \(X\ne0\) the equation of a fibre is
\[
                  w^q-qw X^{q-1}+qtX^q=1 .
\]
It is smooth by Euler's identity for the homogeneous left side.
It is irreducible there as well. With \(u=w/X\) the equation becomes
\((1/X)^q=u^q-qu+qt\). The polynomial on the right has at least one
simple root for every \(t\), since its derivative has simple roots
with distinct critical values for the polynomial and \(q\ge3\).
Eisenstein at a simple root gives irreducibility. The line \(X=0\)
meets each level in one point with nonzero \(y\)-derivative.
Thus there is no further component or critical point. The same
simple-zero argument as in the quadratic case applies to \(X=x^m\)
for arbitrary \(m\). This checks that the higher-power hypotheses
occur on actual submersions.

### A multiple root missed by the first coefficient

**Proposition PlaneSubstitutionResonance.**
There is an example with \(q=6,\ m=b=1\) and multiplicities
\(3,1,1,1\) in \(F\), escaping all three sufficient conditions of
PlaneSubstitutionRootPeriods. On the cycle of PlaneSeparatedPeriod
the index 4 term cancels and index 5 gives a nonzero period of
order \(3/4\) in \(t-c\).

Let
\[
  p(u)=u^6/6-2u^5/5+u^4/4-1/60,\qquad p'=u^3(u-1)^2 .
\]
Since \(p(1)=0\) and \(p(0)\ne0\), it has a triple root at 1 and
three other roots, all simple. Choose any one of the latter, \(\rho\),
and put \(M=\rho p'(\rho)\). Set
\[
 B=w,\quad Z=p(\rho/w)/M,\quad F=w^6 Z,\quad
 A=F/(w-1),\quad C=(B+A)/(w-1).
\]
Here \(F(0)\ne0,\ F(1)=0,\ F'(1)=-1\), so the data are polynomial.

On \(Xw\ne0\) take coordinates \(u=\rho/w,\ v=w/X\).
The equation becomes
\[
                   p(u)=R_t(v)=M(t-v)/v^6 .
\]
It is smooth there. The only possible critical point of \(p\) for
\(u\ne0\) is 1, with value zero, and \(R_t\) has only simple zeros
in the torus. The restrictions to \(X=0\) and to \(w=0,\ X\ne0\)
are respectively \(-y\) and \(F(0)/X^6\). Thus there is no critical
point or extra component there.

For irreducibility remove the branch values of both rational functions,
as well as \(0,\infty,p(0)\), from their common target sphere. The
six sheets of \(p\) have a 3-cycle around 0 and a 4-cycle around
\(p(0)\), by the derivative formula. Take a system of meridians based
at one point. These two permutations generate a transitive group
since the covering for \(p\) is connected and all other finite
meridians act trivially on it. Their supports therefore overlap in
one letter. On \(R_t\) a loop around 0 gives a 5-cycle, with a single
additional fixed sheet for \(t\ne0\), by the zero of order five at
infinity and the simple zero when \(t\ne0\). The fifth power of the
joint meridian acts as a 3-cycle on the first sheets and trivially
on the second. Conjugate it by powers of the joint meridian around
\(p(0)\). This moves the one overlapping letter through the four
letters, keeping the other two letters of the 3-cycle fixed under
the conjugating permutation. Thus the subgroup fixing all second
sheets acts transitively on the first sheets. Since the second covering
is connected too, the joint action is transitive on pairs. The open
fibre product is connected and smooth, hence irreducible. Restoring
the finitely many deleted points cannot add a component of the curve.
This works also when a branch value of \(R_t\) equals \(p(0)\).

Now \(h=r=4\), and \(q/3+1/m=3\). In the separated chart we have
\(z_0^4=-\log(Z/Z(\infty))/5,\ z=z_0\) and \(\lambda^{-5}=1/(w^5 Z)\).
Consequently
\[
         \frac{\beta}{d(z_0^4)}
                 =\text{constant}\cdot D(w)^{-1}(u-1)^{-2}
\]
with nonzero constant, by \(dZ=p'(u)du/M\).
Here \(D^{-1}\) is a unit in \(z_0^4\), while \(u\) is a uniformizer.
The quotient has both constant and linear coefficients nonzero in
\(z_0\). The period calculation therefore gives the first contribution
at \(5/4-1/2=3/4\) in \(\tau\), of the same order in \(t-c\).
