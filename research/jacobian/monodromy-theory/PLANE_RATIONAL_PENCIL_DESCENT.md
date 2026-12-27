# A rational source pencil and descent of plane Keller maps

Work over \(\mathbb C\). Let \(J_{x,y}(P,Q)=1\) after rescaling, with
\(x,y\) any polynomial source coordinates. Set
\[
           F=\mathbb C(P,Q),\qquad L=\mathbb C(x,y).
\]
The extension is finite by algebraic independence. We consider an
intermediate field \(F\subseteq E\subseteq L\) for which
\(K=E\cap\mathbb C(x)\ne\mathbb C\).

There are two conclusions. First, \(K\) has a **polynomial** generator
in the given coordinate \(x\). Second, if \(E\ne L\) and an appropriate
boundary valuation with a pole of \(x\) restricts to multiples of the
full Jacobian index on \(E\), then the pair descends to a polynomial
Keller counterexample of strictly smaller generic degree.

The first conclusion removes the rational multiplier problem in the
[line image field construction](PLANE_BOUNDARY_SYMMETRY_AND_INTERMEDIATE_FIELDS.md#a-field-detected-by-the-family-of-lines).
Compare the [replica index argument](../../hessian/hc4-triangular-graphs/DIRECT_REPLICA_INDEX_FROM_A_DESCENDED_DIFFERENTIAL.md).
Its starting derivation has a polynomial multiplier. Below the
multiplier can have poles. The proof uses the order of the leading
coefficient in a moving affine coordinate on the source lines. Two
separated sets of bounded values impose a lower bound on that order.
The equality case uses both components.

## Rational coordinates and leading coefficients

By [Lüroth's theorem](../../foundations/extended-geometry/sources/milne_fields_galois_v510.pdf) (Milne, Theorem 9.19) write \(K=\mathbb C(h(x))\), initially with \(h\)
rational. Let \(t\) be any fractional linear transform of \(h\).
The field \(E\) is stable under brackets of its elements. Indeed the
two derivations in the coordinates \(P,Q\) extend uniquely through the
finite separable extensions, and the source bracket is their determinant.
Thus \(\delta=J(t,-)=t'(x)\partial_y\) preserves \(E\). Choose \(P\)
of positive \(y\)-degree \(D\), interchanging the pair with a sign if
necessary. Then
\[
   s=\frac{\delta^{D-1}P}{\delta^D P}\in E,\qquad
   s=\frac{y}{t'(x)}+\beta(x),\qquad dt\wedge ds=dx\wedge dy .
\]
Both \(P,Q\) are polynomials in \(s\) over \(K\). To see this, the top
coefficient of each is obtained by repeated differentiation and lies
in \(E\cap\mathbb C(x)\). Subtract the top term and repeat. Moreover
\[
               E=K(s),\qquad [L:E]=[\mathbb C(x):K]=\deg h .
\]
For the field assertion, every element of \(E\) becomes integral over
\(\mathbb C[P,Q]\) after multiplication by a nonzero element of that
ring, by clearing a monic equation over \(F\). Such integral elements
lie in the normal ring \(\mathbb C[x,y]\). The same subtraction works
on them, proving the assertion. The degree equality follows by adjoining
the transcendental \(s\) to both fields. This calculation does not
require \(\delta\) to preserve \(\mathbb C[x,y]\).

At a point of the parameter line choose a local coordinate \(T\) given
by a fractional linear change with \(T=0\) there. Use \(S=s/(dT/dt)\)
as conjugate coordinate, so \(dT\wedge dS=dt\wedge ds\).
Translations of \(S\) by rational functions of \(T\) are harmless.
Write \(a\) for the order at zero of the leading coefficient of \(P\)
in \(S\). Intrinsically this is the order of
\([s^D]P\,(\partial_t)^{\otimes D}\). In particular
\[
                              \sum a=2D .                         \tag{1}
\]
Indeed changing from \(t\) to \(1/t\) adds \(2D\) to the order at
infinity of the rational leading coefficient.

At a given point we work with Laurent series in fractional powers of
\(T\), with valuation \(\nu(T)=1\). Say that the polynomials are
**bounded on a disk** of centre \(c\) and exponent \(\lambda\) when the
substitution
\[
                        S=c+T^{-\lambda}V
\]
gives coefficients of nonnegative order for both polynomials in the
indeterminate \(V\). A unit multiplying \(V\) does not affect the
condition, nor does moving the centre by a term of order at least
\(-\lambda\). This is an algebraic condition on coefficients.

## Two separated disks

**Lemma PlanePencilTwoDisks.**
Suppose at every base point there is at least one disk of boundedness
with exponent \(\lambda\ge0\). At most one base point can have two
such disks, of the same exponent \(\lambda\ge0\), with centres \(c_1,c_2\)
satisfying
\[
      \nu(c_1-c_2)=-\kappa,\qquad
      \kappa>\lambda,\qquad \kappa+\lambda\ge2 .                  \tag{2}
\]
The exponents in (2) may vary with the point.

Factor \(P\) in \(S\) over the Puiseux field with roots \(\alpha_i\)
counted with multiplicity. For a bounded disk,
\[
                 a\ \ge\ \sum_{i=1}^D
                  \max\{\lambda,-\nu(c-\alpha_i)\}.             \tag{3}
\]
Indeed the minimum coefficient valuation of a product is the sum of
the minima, by removing scalar powers and reducing modulo the maximal
ideal. This also proves \(a\ge0\) everywhere. For each root at least
one distance to the two centres has valuation at most \(-\kappa\).
Averaging (3) therefore gives \(a\ge D(\kappa+\lambda)/2\ge D\).

If two points satisfy (2), equality holds everywhere in this argument
by (1). At each of these points \(\kappa+\lambda=2\), and every root
belongs to one of the two disks. Otherwise the averaged bound for that
root is strict. Exactly half belong to each, by equality in the two
individual bounds. At every other point \(a=0\) and all roots belong
to a single bounded disk of exponent zero by (3).

Choose \(t\) with the two special points at zero and infinity.
Introduce the centred variable and the centred second moment
\[
      Z=t(s-\bar s),\qquad
      W(t)=\frac1D\sum_i Z_i^2 ,
\]
where \(\bar s\) is the mean of the roots of \(P\) in \(s\), and \(Z_i\)
their values in \(Z\). These symmetric expressions for \(\bar s,W\)
are rational in \(t\). At either special point, in \(T=t\) or
\(T=1/t\), one has \(Z=\pm T(S-\bar S)\). Put
\(b=\kappa-1=1-\lambda>0\). Half the centred roots now have the
form \(C+O(T^b)\) and half \(-C+O(T^b)\), where
\(C=\pm T(c_1-c_2)/2\) has order \(-b\). Here and below \(O(T^b)\)
means valuation at least \(b\). Both polynomials are bounded on
both of these disks, and \(W=C^2+O(1)\). At every other point the
centred roots are bounded, \(W\) is regular, and both polynomials
are bounded for integral \(Z\). The latter statement follows because
the mean lies in the disk and \(t\) is a unit.

Write either polynomial uniquely as
\[
                      A(t,Z^2-W)+Z B(t,Z^2-W)
\]
with \(A,B\in\mathbb C(t)[H]\), using \(H\) for their second argument.
At a special point evaluate at \(Z=\pm\sqrt{W+H}\), with \(H\)
an independent residue variable. These two values are in the indicated
disks by expansion about \(\pm C\). Adding and subtracting gives
\(\nu(A(t,H))\ge0,\ \nu(B(t,H))\ge b>0\).
At the other points both coefficient lists are regular, by writing
the bounded polynomial in \(Z\) in even and odd powers and translating
by \(W\). Thus every coefficient of \(A\) is constant on the projective
line and those of \(B\) vanish. This puts both \(P,Q\) in
\(\mathbb C[Z^2-W]\), contrary to their Jacobian.

## The finite source lines

**Theorem PlaneRationalPencilGenerator.**
For every intermediate field as above,
\[
              E\cap\mathbb C(x)=\mathbb C(h(x))
                    \quad\text{for a polynomial }h .
\]
If \(E\ne L\), then \(n=\deg h=[L:E]>1\), and \(E\) is stable under
the polynomial derivation \(h'(x)\partial_y\).

At each finite source point \(x_0\) of index \(e\) over a base point
let \(T=z^e\) in a local parameter \(z\) at \(x_0\). We have
\[
                S=y/T'(x)+\beta_T(x)
\]
where the prime is the \(x\)-derivative. Each inverse branch of \(x\)
gives a bounded disk of exponent \(\lambda=1-1/e\), by polynomiality
in \(x,y\). If \(e>1\) any two conjugate centres at this point differ
by a term of pole order at least \(1+1/e\) in \(T\). To prove this let
\(\chi\) be the local rotation of \(x\) corresponding to
\(z\mapsto\zeta z,\ \zeta^e=1,\ \zeta\ne1\). The transformation
preserving \(T,S\) has second coordinate
\[
             \frac{T'(\chi(x))}{T'(x)}y
                 +T'(\chi(x))\big(\beta_T(x)-\beta_T(\chi(x))\big).
\]
If the difference of the centres has valuation at least \(-\lambda\),
this extends holomorphically to \(x=x_0\). There it is affine in
\(y\) with multiplier \(\zeta^{-1}\ne1\), hence has a fixed point.
It preserves \(P,Q\), contradicting their local invertibility at that
point. The difference must have pole order greater than \((e-1)/e\).
The power \(z^{-e}\) cancels in a rotation difference, proving the
bound. Thus any finite source ramification gives (2).

If the fibre containing \(x=\infty\) had a finite source point too,
every base point would have a bounded disk. At least two distinct base
points would then have finite source ramification. Indeed for \(n>1\)
the total ramification is \(2n-2\). The fibre containing infinity
contributes at most \(n-2\), and any one further fibre at most \(n-1\).
Here one can obtain the total by taking the order sum of the differential
of the rational map between projective lines. The two-disk lemma now
gives a contradiction. Hence the fibre containing infinity consists of
that point alone. Sending its image to infinity gives the polynomial
generator. For \(n=1\) this last conclusion is immediate.

A second way to obtain (2) will be needed. At a finite value of this
polynomial \(h\) with only unramified inverse branches, if some centres
differ by a pole, the pole has order at least two. To see the cancellation
of a possible simple pole, take the polynomial primitive
\[
                 P\,dQ=-y\,dx+dH(x,y)
\]
of the difference of the two primitives of \(dx\wedge dy\).
Existence follows by integrating the closed polynomial one-form
\(P\,dQ+y\,dx\) term by term. On \(S=0\) along each local inverse
branch we have \(y=-T'\beta_T\). Thus the common rational differential
\(P(T,0)dQ(T,0)\) differs from \(\beta_T\,dT\) by an exact meromorphic
differential. Its residue is the same on every branch. The differences
of the centres have no simple-pole term, as claimed. This gives (2)
with \(\lambda=0\).

## From a polar valuation to a smaller plane map

**Theorem PlanePolarPencilDescent.**
Assume \(E\ne L\) and \(E\cap\mathbb C(x)\ne\mathbb C\). Use a chart
\[
 x=X(u),\qquad y=B(u)+C(u)v,\qquad
 X,B,C\in\mathbb C((u)),\qquad
 -\operatorname{ord}_u X=r>0,\qquad
 \operatorname{ord}_u(X'C)=m-1,\quad m\ge1 .
\]
Let \(\nu_u\) be order after substitution, with residue variable \(v\).
Assume
\[
 \nu_u(L^\times)=\mathbb Z,\qquad
 P,Q\in\mathbb C[v][[u]],\qquad \nu_u(E^\times)\subseteq m\mathbb Z .
                                                                    \tag{4}
\]
Then \(r=1,\ [L:E]=m>1\). After affine normalization the polynomial
generator is \(h=x^m\). There exist rational coordinates \(t=1/h,s_*\)
of \(E\) in which \(P,Q\) are polynomials of Jacobian one. As a map of
this new plane they are noninvertible and have generic degree
\([L:F]/m\).

### The missing disk at infinity

Use the polynomial generator and put \(n=[L:E]=\deg h>1\).
The order of \(t=1/h\) is \(rn\), so \(rn=md\) by (4).
Choose the uniformizer so \(t=u^{rn}\), preserving all the orders.
In the conjugate coordinate \(s\) for \(t\) we have
\[
              s=c(u)+u^{m-rn}a(u)v,\qquad a(0)\ne0
\]
with \(a\) a unit. Indeed \(C\) has order \(m+r\), and
\(dt/dx\) has order \(rn+r\).

All terms of \(c\) of exponent strictly below \(m-rn\) have index
divisible by \(m\). Otherwise take the first exception \(j\), and
let \(c_0\) be the truncation before \(j\). It is Laurent polynomial
in \(u^m\). Form the product of \(s-c_i\) over the distinct conjugates
\(c_i\) of \(c_0\) over \(\mathbb C(t)\), including \(c_0\) itself.
The product belongs to \(E\), since the conjugates come from rotations
of \(u^m\) over \(t=(u^m)^d\). One factor has order \(j\) and all
others have order less than \(j\) divisible by \(m\). This contradicts
(4).

Absorbing higher terms into an affine change of the residue variable,
we therefore have boundedness at \(t=0\) on a disk with
\[
              \lambda=1-1/d,\qquad
              c_*=\sum_{k>d-1} c_k\,t^{-k/d}
\]
with finite support. Its conjugate disks are bounded too. All other
base points already have bounded disks from finite source lines.
At least one finite critical point of \(h\) supplies (2).

Suppose \(d>1\). If \(c_*\) has a term with \(d\nmid k\), a conjugate
differs in pole order at least \(1+1/d\) by taking a primitive rotation.
This gives a second point satisfying (2), impossible. If all its terms
are integral powers, translate \(s\) by \(c_*\). Boundedness on the
expanding disk then forces the coefficient of degree \(i\) of each
polynomial in the translated variable to have order at least
\(i(1-1/d)\). In particular both extend at \(t=0\) and are constant
along that line, impossible for Jacobian one. Thus \(d=1\).

Now \(m=rn\). The principal part of \(s\) is in \(\mathbb C[t^{-1}]\).
After subtracting it, use the resulting \(s\) itself as residue
variable, since its linear coefficient in \(v\) is a unit. These
changes preserve the Gauss valuation on series with rational residue
coefficients. The equation \(1/h(X)=u^{rn}\) gives
\(X\in\mathbb C((u^r))\), by taking an \(n\)-th root of \(1/h\) as
local parameter at infinity in \(x\). Since \(y\) is rational in
\(x,s\), all source orders would be divisible by \(r\). Primitivity
in (4) gives \(r=1\), hence \(n=m\).

### Global polynomial coordinates on the descended plane

There is exactly one finite critical value of \(h\), by the two-disk
lemma. Over that value the ramification contribution is \(n-1\), since
the polynomial is totally ramified at infinity. Hence there is a
single point of multiplicity \(n\). After affine changes in \(h,x\)
we have \(h=x^n\). If a source scaling is used, scale the complementary
coordinate inversely to preserve the area form.

Take \(t=1/h\) again. The only possible bad point is \(t=\infty\).
At each finite \(t\ne0\) the centres from the finite unramified inverse
branches have a common principal part, by the residue argument and the
two-disk lemma. At zero we have just obtained an integral-power principal
part and a disk of exponent zero. These statements also hold after
changing to the new \(t\), since the parameters differ locally by a unit
to first order and conjugate coordinates transform by the reciprocal
derivative. Only finitely many principal parts are nonzero, since the
centres on inverse branches come from a rational function of \(x\).
Sum the principal parts as a rational function \(\sigma(t)\) on the line
and put \(s_*=s-\sigma(t)\). At every finite \(t\), the coefficients
of \(P,Q\) in \(s_*\) are regular, by boundedness on the disk of exponent
zero. Thus
\[
           P,Q\in\mathbb C[t,s_*],\qquad J_{t,s_*}(P,Q)=1,
           \qquad E=\mathbb C(t,s_*).
\]
The coordinate \(t=1/x^n\) cannot be a polynomial in \(P,Q\), since
those are source polynomials and \(t\) has a pole on a source line.
Consequently the new Keller map is noninvertible. The tower formula
gives its degree, as required.

## What full symmetry means

**Corollary PlaneSymmetricChartReduction.**
In the chart of PlanePolarPencilDescent suppose \(m>1\), the order on
\(L\) is primitive, and the two polynomials belong to
\(\mathbb C[v][[u^m]]\) with at least one nonconstant limiting component.
Then there is a smaller plane Keller counterexample of generic degree
\([L:F]/m\). After affine normalization of \(x\) preserving the volume
by the inverse rescaling of \(y\), the given pair has the form
\[
  (P,Q)=(P_*,Q_*)\left(x^{-m},-\frac{x^{m+1}}{m}y+H(x)\right),
                \qquad H\in\mathbb C[x,x^{-1}],\quad [x^m]H=0 .    \tag{5}
\]
Conversely this construction, when the composite is polynomial, gives
the full symmetry at \(x=\infty\).

Indeed [PlaneLineImageField](PLANE_BOUNDARY_SYMMETRY_AND_INTERMEDIATE_FIELDS.md#a-field-detected-by-the-family-of-lines)
gives an intermediate field satisfying (4), generated over \(F\) by a
nonconstant coefficient field in \(\mathbb C(x)\). In fact this
coefficient field is \(K\) itself. The normalized implicit equation is
geometrically irreducible over the coefficient field, since the kernel
over \(\mathbb C(x)\) remains prime over its algebraic closure by the
parametrization. Thus the coefficient field is relatively algebraically
closed in the function field of this curve, namely \(E\). This last
claim also follows by tensoring with its algebraic closure, since a
nontrivial finite separable extension would give zero divisors.
Every element of \(\mathbb C(x)\) is algebraic over the coefficient
field.

The descent gives (5) with \(H\) rational. The construction of
\(s_*\) removes all finite poles away from \(x=0\). The coefficient
condition follows by pulling a polynomial primitive back along \(y=0\).
Indeed \(P_*\,dQ_*=-s_*\,dt+dG(t,s_*)\) for a polynomial \(G\).
Its pullback is regular at \(x=0\), and the residue of the exact term
vanishes, leaving \(m[x^m]H=0\). Conversely \(x=1/u\) with the second
argument of (5) set equal to \(v\) gives a primitive chart with
\(dt\wedge dv=m u^{m-1}du\wedge dv\) and support in multiples of \(m\).

**Corollary PlaneMinimalImmersedLoss.**
In a plane Keller counterexample of least generic degree, every
primitive chart of the type in
[PlaneBoundaryCorrectionSpace](PLANE_BOUNDARY_SYMMETRY_AND_INTERMEDIATE_FIELDS.md#the-space-of-first-corrections)
with \(m>1\) and immersed limiting parametrization must lose transverse
degree in **both** components of positive limiting degree.

Suppose one positive degree is retained, say \(D=\deg_y P\).
The chart must have a pole of \(x\). To check this, suppose \(X\)
has finite limit and let \(r_0=\operatorname{ord}(X-X(0))\).
Since \(P_D(X) C^D\) is a unit, where \(P_i=[y^i]P\), one has
\(\operatorname{ord} C=m-r_0\le0\). Comparing the next coefficient
gives
\[
 B=-P_{D-1}(X)/(D P_D(X))+O(C).
\]
Here \(O(C)\) has order at least \(\operatorname{ord} C\). If the
rational term had a pole, its order would be at most \(-r_0\), so
\(-B/C\) would have a pole. Evaluating the chart polynomial at this
value of \(v\) would have a pole by its unit top coefficient, whereas
it equals \(P(X,0)\). Hence \(B/C\) is regular. If \(C\) has a pole,
substituting \(v=(y-B)/C\) makes both components constant on the
line \(x=X(0)\), impossible. If \(C\) is a unit, \(B\) is regular
and the value group of \(\mathbb C(x,y)\) is \(r_0\mathbb Z\).
Indeed any polynomial after removing powers of \(x-X(0)\) has
nonzero reduction in the transcendental residue of \(y\).
Primitivity would give \(m=r_0=1\).

Now the correction lemma with divisor \(m\) makes the normalized series
supported in multiples of \(m\), since both the degree loss for the
retained component and the derivative gcd degree vanish. The chart
normalizations preserve the pole and the value group. Apply the
preceding corollary, contradicting minimality. The assertion is
conditional on a chart being immersed. A cusp may still have zero
degree loss.

## Valuations on the finite normalization

**Corollary PlanePolarRamificationPersistence.**
Let \(F\subseteq E\subsetneq L\) with \(E\cap\mathbb C(x)\ne\mathbb C\).
In a least generic degree plane Keller counterexample, at every prime
of the full finite target normalization in \(L\) where \(x\) has a pole,
the prime below it in \(E\) must ramify over the target.

At a general smooth point of the given prime use a transverse analytic
parameter \(u\) with \(x=u^{-r}\), absorbing a unit. If the ramification
index over the target is \(m\), the order of \(dP\wedge dQ\) is \(m-1\).
Indeed take a local equation of the branch curve and a parameter along
it, and use generic separability along the prime. In the Laurent
expansion of \(y\) the first coefficient varying along the prime must
therefore occur at exponent \(m+r\), by wedging with \(dx\).
Taking the remaining series after subtraction of all earlier terms and
division by \(u^{m+r}\) as a local tangential coordinate \(v\) gives
exactly the chart of (4). The reduction of \(v\) is nonconstant, so
the order in the chart on rational functions is the prime valuation,
with group \(\mathbb Z\). If the prime in \(E\) were unramified over
the target, multiplicativity of ramification indices would give
\(\nu_u(E^\times)=m\mathbb Z\). Descent contradicts minimality.

This is a restriction on intermediate fields meeting a coordinate line
field. It does not produce such a field in a primitive extension, force
a polar prime with unramified restriction, or show that a ramified
boundary has an immersed parametrization without degree loss.

## The converse construction

**Corollary PlaneReciprocalLift.**
A plane Keller map \((P_*,Q_*)\) in area coordinates \(t,s_*\) occurs
on the right of (5) with polynomial composite for a given \(m>1\) if
and only if a prime of its finite target normalization is unramified
over the target and has \(\operatorname{ord}(t)=-m\). The prime is
necessarily outside the source plane. The composite has generic
degree \(m\) times the given degree and has the full symmetry of
PlaneSymmetricChartReduction. One may require the exponents in \(H\)
to be at most \(m\).

In one direction, restrict the valuation at the line \(x=0\) of the
composite to the target field. Its centre there is a curve since the
composite is étale, so the line cannot be collapsed. A reduced equation
of the curve has order one by the chain rule at a general point of the
line. Thus even on the target the value group is \(\mathbb Z\).
The restricted valuation on \(\mathbb C(t,s_*)\) has centre a prime of
the finite normalization. Indeed it is nonnegative on the integral
closure, and primes over the generic point of a curve have height one.
The normalization is regular in codimension one, so this is its prime
valuation, unramified and of the asserted pole order.

Conversely, use the local calculation in PlanePolarRamificationPersistence
with ramification index one, writing \(t=x^{-m}\). Then \(s_*\) is
a Laurent polynomial \(H(x)\) through exponent \(m\), with constant
coefficients, plus \(x^{m+1}\) times a local coordinate along the
prime. Replacing the latter coordinate by \(-y/m\) does not affect
boundedness. In particular substitution in the two polynomials gives
Laurent polynomials in \(x\) with polynomial coefficients in \(y\)
and no poles at zero. Indeed a first polar coefficient would be a
nonzero polynomial vanishing on an open set of the prime. Thus the
composite is polynomial, and the substitution has Jacobian one.
The residue calculation for (5) gives \([x^m]H=0\).
The extension degree of the substitution is \(m\) by adjoining \(x\)
to \(\mathbb C(t,s_*)\). The symmetry follows from (5).

For example, the existence of **any** unramified prime at infinity
would give examples with arbitrarily large symmetry orders. At least
one coordinate has a pole there, since otherwise the prime would be
centred on the source plane. Taking the other coordinate plus a high
power of the polar one gives arbitrarily large pole orders, and the
coordinates can be ordered and signed to preserve area. This is a
conditional construction. It does not show that an unramified prime
at infinity exists.
