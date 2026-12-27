# Common partial degrees through twenty-six by a fibre trace

**Theorem PlanarCommonPartialDegreeTwentySix.**
Let \(K\) be a field of characteristic zero and \(P,Q\in K[x,y]\)
with \(P_xQ_y-P_yQ_x\in K^\times\). If
\(\max(\deg_x P,\deg_x Q)\le26\), then \(K[P,Q]=K[x,y]\).
There is no bound on the degrees in \(y\).

On \(P=p_0\), sum \(Q^2\) over all sheets above the same \(y\).
The result is a rational function. At infinity every summand
approaches its own limiting value to high order. At a finite
boundary point one can read the leading polar coefficient of
the sum from a single scalar edge. In partial degrees \((16,24)\)
the order at infinity exceeds the total allowed pole degree
as soon as there are more than two axial roots. This uses all
the coefficients constrained at infinity, including information
lost on testing only the top polar coefficients by residues.

The argument builds on [Niedbala Giraudin's generic-fibre
calculation for \(F_2\), Sections 3–6](sources/niedbala-giraudin-f2-2611.00685v1.pdf).
We also give a proof for the double-root case at the corner
\((5,20)\) for arbitrary coprime quotient degrees. It includes
that preprint's Theorem 1.2 and handles the only surviving
scalar edge at the next partial degree. Neither application
requires a total-degree census.

## A trace bound

**Lemma PlanarFibreTraceBound.**
Work over an algebraically closed field \(k\) of characteristic
zero. Let \(P,Q\) be a planar Keller pair with \(n=\deg_x P>0\).
Suppose that, for \(D\ge2\) integral and \(g\in k[v,v^{-1}]\),
\[
 \widehat P=P(v^D z+g(v),1/v),\qquad
 \widehat Q=Q(v^D z+g(v),1/v)
\]
are regular at \(v=0\) coefficientwise in \(z\), with
\(\deg_z\widehat P(z,0)=n\). Let \(p_0\) be transcendental
and put \(L=\overline{k(p_0)}\). For any polynomial \(\Phi\in L[T]\)
form the trace
\[
 R_\Phi(y)=
 \operatorname{Tr}_{L(y)[x]/(P-p_0)\,/\,L(y)}\Phi(Q).
\]
Either \(R_\Phi\) is constant or the sum of its finite pole
orders is at least \(D-1\).

Indeed the algebra is separable since \(p_0\) is generic, and its
trace is the sum over all \(n\) roots after splitting. At infinity
\(\widehat P(z,0)-p_0\) has \(n\) distinct roots. Each lifts to
\(z_i(v)\in L[[v]]\) with \(\widehat P_z\) a unit. Along each lift
\[
 \frac{d}{dv}\widehat Q(z_i(v),v)
 =\frac{J_{z,v}(\widehat P,\widehat Q)}{\widehat P_z}
 =-\frac{J_{x,y}(P,Q)v^{D-2}}{\widehat P_z}.
\]
Thus every value of \(\widehat Q\) is constant modulo \(v^{D-1}\),
as is \(R_\Phi\). Write \(R_\Phi-R_\Phi(\infty)=N/B\) in lowest
terms. If \(N\ne0\), then \(\deg B-\deg N\ge D-1\), proving
the claim. In particular equality of the pole budget with \(D-1\)
allows a nonzero constant numerator.

Away from zeros of the \(x\)-leading coefficient of \(P\) there
is no finite pole. Indeed division by that coefficient makes the
defining relation monic over the local ring and multiplication by
\(\Phi(Q)\) has a regular matrix there. At a zero one may compute
the sum over roots after a ramified substitution. This counts every
conjugate sheet, even when several give one place on a normalization.

## The last profile at twenty-four

**Theorem PlanarCommonPartialDegreeTwentyFour.**
The planar conclusion holds with common partial-degree bound \(24\).

By the [two-profile reduction](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md)
it suffices to exclude a noninvertible pair of degrees \((16,24)\).
Extend scalars to an algebraic closure. Use the
[leading-root theorem and its opposite chart](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#the-remaining-cover-and-the-degree).
In the normalized variables the leading coefficients are
\(A^{56}, A^{84}\), with \(A\) squarefree of positive even degree
\(r\). The chart has \(D=7r/2\) and full degree sixteen at zero.
We use \(\Phi(T)=T^2\) and write \(R=R_\Phi\).

At each root \(a\) set \(u=A(y)=w^2,\ t=xu^4\). The reduction of
\(u^8(P-p_0)\) is \(t^2(t-C_a)^{14}\), with \(C_a\ne0\).
Two roots have bounded \(x\), by the quadratic specialization
of \(P\) at \(a\) and genericity of \(p_0\). For the others put
\(t=C_a+w\xi\). By the
[scalar expansion and nonvanishing calculation](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#compatibility-between-different-high-roots),
\[
 w^2(P-p_0)\equiv C_a^2 p_a(\xi),\qquad
 w^3Q\equiv C_a^3 q_a(\xi)\pmod w .
\]
The fourteen simple roots of \(p_a\) lift separately. Consequently
\[
               (u^3R)|_{y=a}
            = C_a^6\sum_{p_a(\beta)=0}q_a(\beta)^2
            = C_a^6 M_a\ne0 .
\]
In particular the sum uses fourteen roots, including both signs
above each of the seven pole places. Since \(u\) is a uniformizer
downstairs, \(R\) has a pole of order exactly three at every \(a\)
and no other finite pole. Equivalently \(A^3(R-R(\infty))\)
is a nonzero polynomial. Its degree is at most
\[
                     3r-(7r/2-1)=1-r/2 .
\]
This excludes **every** \(r>2\). At \(r=2\) the bound permits
degree zero. The [two-root Laurent comparison](PLANAR_TWO_ROOT_LAURENT_MATCHING.md)
excludes precisely this case. This proves the theorem, with
descent by faithful flatness. No field or collision restrictions
on configurations with \(r>2\) are needed.

## A polynomial identity at the corner \((5,20)\)

**Proposition PlanarFifthCornerScalarTest.**
Let \(2\le a<b\) be coprime and \(N=a+b\). Suppose a Keller
pair over \(k\) has highest forms for the weight \((5,-1)\)
\[
      (y^{-5}f(t))^a,\quad (y^{-5}f(t))^b,\qquad
      t=xy^5,\quad f=tH,\quad \deg H=4,\quad H(0)\ne0,
\]
with \(H\) monic. Allow constant rescaling of the outputs to
obtain these forms. Then \(H\) has a multiple root. At **each**
root of multiplicity \(l\ge2\) the denominator in lowest terms of
\[
                        s=\frac{5N-4}{lN-1}                    \tag{1}
\]
divides \(a\) or \(b\). In particular a double root forces
\(b=2a-1\).

Write \(\kappa=J(P,Q)\) after scaling and \(M=ab-a-b\).
We extend the [local polynomial identity](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-polynomial-identity-local-to-the-primitive-edge)
to these quotient degrees. Start with \(W=Q^a-P^b\).
Its weight is below \(5ab\). While its weight \(w\) exceeds
\(5M+4\), the top commutes with the top of \(P\). Indeed
\(J(P,W)=\kappa\,\partial_Q W\) has weight \(5b(a-1)\) with
top \(a\kappa\) times the \((a-1)\)-st power of the top of \(Q\).
Here the derivative is taken before substituting the two polynomials.
This top persists under all the subtractions below because the
abstract weights \((a,b)\) of the subtracted terms are below \(ab\).

Writing the commuting top as \(y^{-w}V(t)\) gives
\(5 f V'=w f'V\), so \(j=w/5\) is integral by the simple root
at zero, and \(V\) is proportional to \(f^j\).
Every integer \(j>M\) is \(ia+hb\) for \(i,h\ge0\). Choose
\(0\le h<a\) with \(hb\equiv j\bmod a\), so \(j-hb>-a\).
Subtract a multiple of \(P^i Q^h\) to lower the weight.
This terminates at exactly \(5M+4\), since a smaller weight
cannot give the required Jacobian. Write the top as
\(y^{-5M-4}W_0(t)\). The identity at this weight reads
\[
  5fW_0'-(5M+4)f'W_0=\kappa f^{M+1}.
\]
At a root of \(f\) of multiplicity \(l\), order \(j\le Ml\)
in \(W_0\) gives a nonzero leading multiplier
\(5j-(5M+4)l\) and too low an order. Order \(>Ml+1\)
gives too high an order. Thus \(B=W_0/f^M\) is polynomial
with simple zeros at the roots of \(f\), and
\[
                   5B'-4(f'/f)B=\kappa .                     \tag{2}
\]
It has at least two zeros, so comparison at infinity gives
\(\deg B=4\). This forces a multiple root of \(H\).

At such a root \(c\) put \(t=c+\tau\) and use pole weight
\(d-sj\) for \(y^{-d}\tau^j\). The bracket in \(\tau,y\)
has multiplier \(y^5\), including after translating \(\tau\)
by a polynomial in \(y\). In particular the bracket of leading
terms \(y^{-u}p(\xi),y^{-v}q(\xi)\) with \(\xi=\tau/y^s\) is
\(y^{4-s-u-v}(upq'-vp'q)\). For small positive \(s\) the leading
powers of \(\tau\) in \(P,Q,W\) are \(al,bl,Ml+1\). Until the
first tie in either output the weights of \(P,Q\) are \(aE,bE\),
and that of \(W\) is at least \(\omega_0\), where
\[
             E=5-ls,\qquad \omega_0=ME+4-s .
\]
A tie is necessary before \(5/l\), since \(NE\ge4-s\) is
necessary for the bracket. At a tie write coefficient polynomials
in \(\xi=\tau/y^s\), after removing the weight of each form.
Their degrees for the outputs are \(al,bl\). For \(W\) the
degree is at most \(Ml+1\), since higher powers started below
the indicated term and lose weight faster.

If \(NE>4-s\), the commuting tops give coefficients proportional
to \(g^a,g^b\) for some degree-\(l\) polynomial \(g\).
A weight \(\omega>\omega_0\) in \(W\) would force its top to
commute with that of \(P\), since
\(aE+\omega_0-(4-s)=(a-1)bE\). Degree comparison would give
\(\omega\le E(Ml+1)/l<\omega_0\), as \(4>5/l\).
At weight \(\omega_0\) the coefficient \(V\) of \(W\)
therefore satisfies
\[
          V'-(\omega_0/E)(g'/g)V=Cg^M,\qquad C\ne0 .
\]
At each root of \(g\) of multiplicity \(h\) its order is at
least \(Mh+1\), since \(\omega_0/E>M\). Hence there is
exactly one distinct root, necessarily nonzero by the tie.
The adjacent powers of the binomial in \(P\) imply integral
\(s\). Translating by the root times \(y^s\) restores all
three monomials at this slope, including that for \(W\) by
the order bound. The next tie has greater slope. Only finitely
many integers lie in this range.

The remaining tie has \(NE=4-s\), giving (1).
The coefficients \(p,q\) in \(\xi\) satisfy
\(E(apq'-bp'q)=\kappa\). The reduced denominator \(d\) of \(s\)
divides differences of exponents on each face. Since \(p,q\)
cannot both vanish at zero, \(d\mid al\) or \(d\mid bl\),
and \(\gcd(d,l)=1\). For \(l=2\) the cancellation in (1)
is \(\gcd(2N-1,3)\), necessarily three since \(2N-1>b\).
Now \(d=(2N-1)/3>N/2\), so \(b=d=2a-1\).

## Double roots and the family F2

**Theorem PlanarFifthCornerDoubleRootExclusion.**
Under the hypotheses of the scalar test suppose also that the total
degrees are \(25a,25b\). Then \(H\) cannot have a double root.

First the \(x\)-degrees are \(5a,5b\). For instance any term
\(x^iy^j\) in \(P\) has \(j\ge5i-5a\) and \(i+j\le25a\),
forcing \(i\le5a\), with equality only at \(j=20a\).
The leading coefficient is \(y^{20a}\).

We need the opposite chart with \(D=4\). We detail the
application of [Guccione, Guccione and Valqui, Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
as in [Niedbala Giraudin, Lemma 3.1](sources/niedbala-giraudin-f2-2611.00685v1.pdf),
allowing earlier integral shifts. Flip to \(X=y,Y=x\).
The face of direction \((-1,5)\) has normalized start
\((20,5)\) in both members, positive value and
\(5<20\). Its bracket mate is proportional to \(y^{-4}B(t)\)
by (2), after scaling and choosing the bracket orientation.
Indeed a difference of two normalized mates would commute
with the first face and require a Laurent polynomial proportional
to \(f^{4/5}\), impossible at zero. The mate has starting
point \((16,4)\), so the reduced denominator is five.
The total and \(Y\)-degree ratios are both \(a:b\).

Follow the top monomials \(X^{20a}Y^{5a},X^{20b}Y^{5b}\)
from ordinary degree to weights \((1,-h)\) with
\(-1\le h<4\). At the first tie, including a tie at ordinary
degree, the tops commute since \(5N(4-h)>1-h\). Thus a tie
in either gives a tie in both, by the weighted bracket equation
and positive proportional values. The monomial in the first member has
positive weight throughout the interval from \((-1,5)\)
to this direction, as seen by positive linear combinations
of the endpoint weights. Corollary 7.4 makes the first top
a \(5a\)-th power in \(k[X,X^{-1},Y]\). Its base is linear in
\(Y\), so the tie is a translated monomial with integral \(h\),
and the second top uses the same translation by commutation.
Translate \(Y\) by the corresponding multiple of \(X^{-h}\).
This removes the tie while preserving the original face
(\(h<5\)), the leading \(Y\)-row of each output, and both total degrees.
The corollary still applies in the Laurent ring. The next tie
has larger \(h\), so these translations terminate. At \(h=4\)
both weights are zero by continuity. Hence \(x=v^4z+g(v)\),
\(y=1/v\) gives the required regular chart with full degree
at \(v=0\).

Now assume there is a double root, so \(b=2a-1\).
Over \(y=0\) the reductions of \(y^{5a}(P-p_0)\) and
\(y^{5b}Q\) in \(t\) are \(f^a,f^b\). At a simple root,
including zero, the initial powers of \(\tau\) are \(a,b\).
Until \(s=5\) all ties there commute since \(N(5-s)>4-s\).
As above the common base in \(\xi\) is linear, so these ties
are removed by increasing integral translations. At \(s=5\)
both outputs are regular in \(\xi,y\) with the first of degree
\(a\) in \(\xi\) on reduction. Its generic level has \(a\)
simple roots there, giving \(a\) bounded values of \(Q\).
These exhaust the sheets at that simple root.

At a double root \(c\) let \(f(c+\tau)=U\tau^2+O(\tau^3)\).
After the translations in the scalar test we have
\(s=(5a-3)/b,\ E=1/b\). The coefficients of the highest
powers in \(\xi\) are unchanged through the translations.
Since the denominator is \(b\), the scalar pair has the form
\[
  p=B_1\xi+U^a\xi^{b+1},\qquad
  q=G+H_1\xi^b+U^b\xi^{2b}.
\]
In \((a/b)pq'-p'q=\kappa\), comparison in degrees \(0,b,2b\)
gives
\[
 -B_1G=\kappa,\qquad
 (a-1)B_1H_1=2aU^a G,\qquad
 bB_1U^b=aU^a H_1 .
\]
Thus
\[
 G=\frac{(a-1)b B_1^2}{2a^2 U},\qquad
                  G^3=\frac{(a-1)b\kappa^2}{2a^2 U}.          \tag{3}
\]
After \(y=w^b\), the reductions of \(w^a(P-p_0),yQ\)
are \(p,q\). The \(b+1=2a\) roots of \(p\) are simple.
The value of \(q\) is \(G\) at zero and \(-G/b\) on
\(\xi^b=-B_1/U^a\). Hence these sheets contribute
\((1+1/b)G^2\) to \((y^2R)|_{y=0}\), with \(R\) the trace
of \(Q^2\). This is the scalar calculation of
[Niedbala Giraudin, Lemma 4.3 and Section 6](sources/niedbala-giraudin-f2-2611.00685v1.pdf)
in the monic normalization. The polynomial identity above
forces a scalar tie at every double root.

All roots are simple or double since \(H\) is quartic and
has a double root. The sheet counts sum to \(5a\).
The only possible finite pole of \(R\) is zero, of order
at most two. The trace lemma with \(D-1=3\) forces
\(\sum_c G_c^2=0\) over the double roots. One double root
is impossible by (3). For two put
\(H=h^2,\ h=(t-c_1)(t-c_2)=t^2-et+g_0\).
Then \(U_i=c_i(c_1-c_2)^2\), so cubing the equality
\(G_1^2=-G_2^2\) gives \(c_1^2+c_2^2=0\).
On the other hand \(B=th(Lt+J_0)\) in (2), \(L\ne0\).
The left side becomes
\[
           (h-3th')(Lt+J_0)+5thL .
\]
The quadratic and linear coefficients give
\(5J_0=-3eL\) and \(6g_0 L+2eJ_0=0\), hence \(e^2=5g_0\).
This is the relation in Lemma 5.1 of the same preprint.
The two equations require \(3c_1c_2=0\), a contradiction.

**Application to Standing Data 1.1.** In
[Niedbala Giraudin's Theorem 1.2](sources/niedbala-giraudin-f2-2611.00685v1.pdf)
we have \(a=m,\ b=2m-1\), the indicated total degrees,
and the starting triple supplies the face (D1).
Indeed the first face runs from \((a,0)\) to \((5a,20a)\)
with powers \(a,b\) of the common form by the standard-pair
initial-form description, or by commutation and coprimality.
The terms on the base face are \(x(xy^5)^i\), \(0\le i\le4\),
with both endpoints present. Rescaling the outputs restores
monicity. The specified multiplicity two gives exactly the
double root above. This proves the claimed exclusion without
using the extra successor condition. It gives no implication
from the numerical total degrees alone.

## Finishing the partial-degree bound

Work over an algebraic closure, and subtract powers of one
output from the other while their positive partial degrees divide.
The top bracket makes the leading coefficients proportional
to the corresponding powers, so these target automorphisms
strictly lower the sum of degrees. A member of degree zero
in \(x\) makes the pair triangular up to scalings and interchange,
by the constant Jacobian. Otherwise order the reduced degrees
as \(au<bu\) with \(2\le a<b\) coprime. For a noninvertible pair,
the [small-gcd theorem](SMALL_PARTIAL_GCD_STANDARD_CORNERS.md#planar-pairs)
gives \(u\ge4\). We have excluded \(bu\le24\).
For \(bu=26\) no divisor \(u\ge4\) has quotient \(b\ge3\).
For \(bu=25\) only \(u=b=5\) remains, with \(a=2,3,4\).

For \(u=b=5\) the same small-gcd proof gives a single
leading root of multiplicity twenty and normalized total
degrees \(25a,25b\). In the standard frame with \(x\) capped,
the primitive corner is \((5,20)\). For completeness the
possible mate coordinates are \((i,4i)\), \(i=2,3,4\).
The primitive directions proportional to \((4i-1,1-i)\)
have first coordinates \(7,11,5\), respectively.
The bound of five in [Guccione, Guccione and Valqui,
Proposition 6.4](https://arxiv.org/pdf/1401.1784v3)
leaves \((5,-1)\). The other normalized endpoint satisfies
\(5i'-j'=5,\ 0\le j'<i'<5\), giving \((1,0)\).
The commuting highest forms are powers of the same form by
the standard-pair description and coprimality. With the two
endpoints just found this is exactly the face required in the
scalar test.

The reduced denominators in (1) are
\[
\begin{array}{c|ccc}
 a\backslash l&2&3&4\\ \hline
 2&13&20&27\\
 3&5&23&31\\
 4&17&26&35
\end{array}
\]
and there must be a multiple root. Only \(a=3,l=2\)
survives divisibility. The double-root theorem excludes it.
This proves PlanarCommonPartialDegreeTwentySix. Generation
descends to \(K\) by faithful flatness. At common bound
\(27\) the same reduction leaves only \((18,27)\), since
\(u=9,b=3\) is the only new factorization.

## Transfers

**Corollary WeylCommonDifferentialOrderTwentySix.**
A pair in the first Weyl algebra over a characteristic-zero
field with nonzero scalar commutator and both differential
orders at most \(26\) generates the algebra.

Use the [order reduction](PLANAR_PARTIAL_DEGREE_TWENTY_THREE.md#partial-degree-twenty-four-and-the-transfers).
Target power subtractions preserve the generated algebra,
and order zero forces generation. Otherwise the
[center transfer](PARTIAL_DEGREE_FOURTEEN_AND_WEYL_TRANSFER.md#the-weyl-to-plane-transfer-with-partial-degrees)
would give a noninvertible planar pair with the same two
nondividing orders as partial degrees, contradicting the theorem.

**Corollary SexticUnrestrictedQuarticGenericFibreChart.**
Let \((P,Q,R)\) be a characteristic-zero Keller triple.
Suppose the generic fibre \(R=t\) admits a polynomial map
\(Z\) from the affine plane over \(K(t)\) of geometric rank
two everywhere. If \(P(Z),Q(Z)\) have degree at most \(26\)
in one common parameter, the triple is invertible. In particular
for a sextic triple it suffices that each \(Z_i\) have degree
at most **four** in that parameter, with arbitrary coefficients
in the other parameter.

Indeed the [generic-fibre descent](PARTIAL_DEGREE_SLICES_AND_HESSIAN_TRANSFER.md#a-three-variable-generic-fibre-criterion)
gives a planar Keller pair over \(K(t)\), which now generates
by the theorem. The same argument clearing denominators then
descends generation to three variables. In the sextic case
\(6\cdot4=24\) suffices already. Existence of the chart remains
a hypothesis.

**Corollary HessianDirectionalDegreeTwentySix.**
Assume Tang's retained complex structural alternative.
For a four-variable complex polynomial \(H\) of nonzero
constant Hessian determinant, its gradient is invertible
if \(D_w^{27}H\) is constant for three independent constant
directions \(w\).

As in the [directional argument](PLANAR_PARTIAL_DEGREE_TWENTY.md#consequences),
in the cotangent case some direction projects nontrivially
to the base plane. The coefficients of the two fibre variables
after the directional derivative give the vanishing derivatives
of order \(27\) of both planar components in that base direction.
Use a linear frame containing the direction, the theorem,
and the cotangent inverse formula.

## Verification scope

Run `python3 verify_partial_twenty_six.py` here with SymPy.
The internal replay used Python 3.12.3 and SymPy 1.14.0.
The [checker](verify_partial_twenty_six.py) checks the finite
corner and denominator arithmetic, the symbolic coefficients
in the double-root calculation and the pole budgets.
The trace lemma, the passage to the scalar edge and the
coverage of the degree cases are written arguments.
The proof through twenty-four uses the prior scalar
nonvanishing and two-root matching certificates, together
with the inputs of the leading-root and two-profile theorems.
These are internal results. Neither the general plane conjecture
nor unrestricted sextic inversion follows.
