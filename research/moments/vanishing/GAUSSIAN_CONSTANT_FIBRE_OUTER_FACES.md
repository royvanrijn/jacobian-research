# The constant quadratic fibre over two Gaussian bases

In a circular base frame \(W,Z\), write \(h=2WZ+Y^2\), with
\(E[W^iZ^jY^l]=[i=j]i!E[Y^l]\) and \(Y\) standard Gaussian.
Use the equivalent presentations
\[
 P=aY^2+B(W,Z)Y+g(W,Z)=a h+B(W,Z)Y+G(W,Z),\quad G=g-2aWZ .
\]
Here \(a\) is constant. A pure phase has \(E[P^m]=0\) for all
positive \(m\). It is safe if all fixed polynomial markers \(Q\)
satisfy \(E[QP^m]=0\) eventually. This is the family \(H(2,1)\).

The main bound is [safety through degree twelve](#safety-through-degree-twelve).
In higher degrees the constant-coordinate face has
[only nonnegative charges](#the-outer-face-in-higher-degree)
in its chosen orientation. We first give the outer face reduction.

**Theorem HF.** Every pure phase in this family of total degree
at most nine is safe. Homogeneous phases are covered in every
degree. More generally, a failure requires the outer face described
below in one of the two orientations of the base pair. It also
requires at least five terms by [FT](../../foundations/extended-geometry/GAUSSIAN_FOUR_TERMS_ALL_DEGREES.md).
These are necessary conditions. Existence of a failure remains open.

The key restriction comes from [the divisor theorem VD](../../foundations/extended-geometry/GAUSSIAN_VERTICAL_DIVISOR.md).
At a pole of the volume over the zero fiber, derivatives in a
bounded direction retain enough vanishing to read off root
multiplicities. In the case where both circular coordinates
grow at the same rate one must also test motion of the center
of the angular root. In that case the surviving forms become
one-sided after rotating the ordinary Gaussian coordinates.

## The base-marker question is the same problem

Take any characteristic-zero field and two independent standard
Gaussian bases \(U_1,U_2\). The [actual-generation theorem](../../../unpublished/gaussian-constant-fibre-base-marker-certificates/main.tex)
(Theorem with label thm:actual and the final two-base section)
says that the base periods generate the actual marked module
over \(K[t]\langle\partial_t\rangle\). If they are polynomials
then the whole module consists of polynomials. Conversely every
base marker is an original marker. Thus on pure phases universal
base-marker polynomiality and universal safety are equivalent,
including when \(a=0\). This implication uses the field theorem,
without a specialization hypothesis on a general ring.

The orthogonal change to a Witt pair means
\(W=(U_1+iU_2)/\sqrt2,\ Z=(U_1-iU_2)/\sqrt2\) after scalar extension.
It identifies all base markers and all original markers with their
counterparts in the other frame. Polynomiality descends coefficient
by coefficient. It also ascends for a fixed phase by writing each
marker as a finite linear combination of monomials. For universal
claims one can test over \(\mathbb C\): the finitely generated
field of coefficients of a phase embeds there, and a failure of
safety is witnessed by a single monomial. Therefore the two-base
gate, the two-base safety assertion and the circular \(H(2,1)\)
purity-to-safety assertion stand or fall together. The same holds
at each degree bound. Conditional integration depending on the
time variable does not by itself give a fixed binary phase.

## Necessary outer face

For each term \(c W^i Z^jY^k\) of \(G+YB\), put \(e=i+j+k\),
\(q=i-j\). Here \(k\) is zero or one. If \(P\) is pure and unsafe,
both charge signs occur by [IC](GAUSSIAN_INVARIANT_CORE_SCALAR_CLASSIFICATION.md).
Also [WF](GAUSSIAN_W_SQUARE_SCALAR_REDUCTION.md#the-full-quadratic-family)
gives
\[
  (\deg_Z G\ge3\ \text{or}\ \deg_Z B\ge2),\qquad
  (\deg_W G\ge3\ \text{or}\ \deg_W B\ge2).                    \tag{1}
\]
In particular the total degree \(d\) is at least three, and using
\(G\) in place of \(g\) preserves the tests. The all-cubic result
in [the ternary boundary manuscript](../../../results/gaussian-boundary/manuscript.tex)
also excludes degree three.

**Proposition HO.** Under these failure hypotheses, up to \(W,Z\)
exchange there is a rational \(\lambda\ge1\) such that, setting
\[
 n=\max(e-\lambda q),\qquad
 Q(z)=\sum_{e-\lambda q=n} c(-1/2)^j z^q,\qquad
 Q_B(z)=\sum_{\substack{e-\lambda q=n\\ k=1}} c(-1/2)^j z^q ,
\]
one has a common \(z_0\ne0\) with
\[
  \operatorname{mult}_{z_0}Q>n,\qquad
  \operatorname{mult}_{z_0} Q_B>n-3 .                          \tag{2}
\]
The zero polynomial has infinite multiplicity. For \(\lambda=1\)
all top terms have the same \(j,k\), with \(2j+k=n\ge5\).
Their coefficient polynomial in \(W\) cannot be a monomial
times a power of one linear factor with its two extreme
charges of opposite signs. The last exclusion is proved below.

### Orders on the circular chart

Take the divisor from VD with \(H=h/2\). The form \(\omega\)
is a nonzero constant times \(d\log W\wedge dY\wedge dh\).
If \(Y\) stays bounded we may take \(W\) growing by exchange,
since we are at infinity and \(WZ\) is then bounded. By the
logarithmic order bound in VD, the residues of \(Y,h\) must
be algebraically independent: the leading top coefficient
is a nonzero constant times the wedge of their residual
differentials times the order of \(W\). In
\(Z=(h-Y^2)/(2W)\) the coefficient at the largest positive
charge is a nonzero polynomial in \(h,Y\). Indeed \(WZ,Y\)
are independent polynomial coordinates there. This yields
a pole of \(P\), a contradiction.

Thus \(Y\) grows. Take \(R^2=-2WZ\), choosing the branch with
\(Y/R\) of residue one. Then \(Y^2=R^2+h\). Normalize orders
so \(R\) has order \(-1\), and exchange to arrange
\[
            W=R^{1-\lambda}z,\quad
            Z=-R^{1+\lambda}/(2z),\quad
            \operatorname{ord}z=0,\quad\lambda\ge0.
\]
Use the finite coordinate extensions of VD. Up to a unit factor
the top form is \(R\,d\log R\wedge d\log z\wedge dh\).
Hence the logarithmic order of the wedge without \(R\)
is at most one. Each \(z\partial_z\) or \(\partial_h\) at fixed
other coordinates lowers function order by at most one, by
wedging with the two complementary differentials.

We have \(n\ge1+\lambda\) from a negative charge. For
\(0\le\lambda\le1\), (1) even gives \(n\ge3+2\lambda\).
The leading term of \(P\) at scale \(R^n\) is \(Q(z)\).
There is no cancellation between terms of a fixed top charge
as \(e,q\) determine \(k\) by parity, then \(i,j\).
If \(m\) is its root multiplicity at the residue of \(z\),
\((z\partial_z)^mP\) has order \(-n\). Since \(P\) has
strictly positive order, \(m>n\). In particular the residue is
a nonzero complex constant. If \(Q_B\ne0\) and \(n>2\), use
\(\partial_hP=a+B/(2Y)\), whose leading term at \(R^{n-2}\)
is \(Q_B/2\). The same argument with one extra derivative gives
the second inequality of (2). For \(n\le2\) it is automatic.

### Slopes strictly between zero and one

Write \(\lambda=p/b\) in lowest terms with \(0<p<b\).
The charges on the line are spaced in multiples of \(b\),
and their span is at most \(2n/(1-\lambda^2)\) since \(e\ge|q|\).
The Euler Vandermonde bound gives
\[
            n<m\le 2n/(b(1-\lambda^2)).
\]
Consequently \(p=b-1\), since \(p\le b-2\) gives
\(b(1-\lambda^2)\ge4-4/b>2\) for \(b\ge3\).
Factor out the smallest charge and use \(\xi=z^b\).
Along this progression \(k\) alternates as its parity changes
by \(p-b\). Thus the \(B\) part is one of the two parity parts
of the polynomial in \(\xi\), up to a common monomial.
By (2) the opposite point \(-z_0^b\) has multiplicity \(>n-3\).
Counting both roots gives
\[
                   2n-3<2n/(2-1/b).
\]
In fact the two integral multiplicities sum to at least
\(2\lfloor n\rfloor-1\). For \(b=2\), \(n\ge4\) and
\(n\le\lfloor n\rfloor+1/2\), giving
\(2\lfloor n\rfloor-1>4n/3\).
For \(b\ge3\), \(n\ge3+2(1-1/b)\ge13/3\), and
\(2n-3>6n/5\). Both are contradictions.

### Equal growth in the two base coordinates

Suppose \(\lambda=0\). Then \(n=d\). The limiting direction of
the two ordinary bases is nonisotropic since \(WZ/R^2=-1/2\).
Use orthonormal linear coordinates \(U,V\) on the base plane
so the direction is \(U=0\), \(V\) has order \(-1\), and
\[
 h=U^2+V^2+Y^2,\quad
 Y=iV\sqrt{1+(U^2-h)/V^2},\qquad
 P=a h+A(U,V)+iY C(U,V).
\]
Choose the sign of \(V\) for the indicated branch. The residue
of \(U/V\) is zero. On the cone the angular parameter \(z\)
and \(U/V\) are related by a local change with nonzero derivative:
the base direction is a projective linear change of \(W/Z=-2z^2\).
Consequently (2) says that
\[
 A_d(s,1)-\sqrt{1+s^2}\,C_{d-1}(s,1)
  \ \text{vanishes to order at least }d+1,\qquad
 s^{d-2}\mid C_{d-1}(s,1)
\]
at \(s=0\), with subscripts denoting homogeneous parts. The
first expression is the restriction divided by \(V^d\), and
the second assertion uses the unit \(Y/V\). It follows that
\[
 \begin{split}
 C_{d-1}&=U^{d-2}(c V+b U),\\
 A_d&=U^{d-2}(c V^2+b UV+c U^2/2),\qquad (b,c)\ne(0,0).
 \end{split}                                                    \tag{3}
\]

We give the moving-center argument in detail. Up to a unit
\(\omega=d\log V\wedge dU\wedge dh\), so
\(\partial_U\) never lowers order, and \(\partial_h\) lowers it
by at most \(\alpha=-\operatorname{ord}U\). In fact \(0\le\alpha<1\):
a positive order of \(U\) would give strictly positive logarithmic
order of the displayed wedge. For \(\alpha>0\) and every \(l\ge0\),
\[
 \operatorname{ord}\partial_U^l P>0,\qquad
 \operatorname{ord}\partial_U^l C>-(1+\alpha).                   \tag{4}
\]
For the latter use \(C=2\sqrt{V^2+U^2-h}\,(\partial_h P-a)\)
when \(\alpha>0\). For \(\alpha=0\) the bound needed and obtained
is instead \(\operatorname{ord}\partial_U^l C\ge-1\).
Indeed \(\partial_U\) preserves the bound on each factor.
If \(\alpha=0\) these inequalities force \(\deg_V C\le1\):
differentiate to the degree in \(U\) of the leading \(V\) coefficient
to detect any higher power. Then
\[
                P=a h+(V+iY)C+(A-VC).
\]
The term \((V+iY)C\) has nonnegative order, also after
\(U\)-differentiation. Thus \(A-VC\) is independent of \(V\)
by the same test. In the new Witt pair proportional to
\(V+iY,V-iY\) the support is weakly one-sided, so IC gives safety.

Assume \(0<\alpha=p/q<1\) in lowest terms, now using \(q\) as
a denominator. A monomial \(U^i V^j\) has weight \(i\alpha+j\).
At the maximal weight \(M\), use \(u=U/V^\alpha\), of nonzero
residue. If the leading polynomial in \(u\) has multiplicity \(m\)
there (zero means nonvanishing), \(m\) derivatives in \(U\) expose
order \(-M+m\alpha\). Also the \(V\)-exponents on this line are
spaced by multiples of \(p\). If they are at least \(j_*\),
then \(m\le(M-j_*)/p\) by counting distinct powers.
These assertions hold also for a Laurent polynomial in \(V\)
with nonnegative \(U\)-powers. Strictly lower weight terms cannot
interfere after the same derivatives.

Apply this to \(C\). Writing \(M\) for its highest weight, (4) gives
\[
            M<1+(m+1)\alpha,\qquad
            M<(q+p-j_*)/(q-1).                                \tag{5}
\]
If \(c\ne0\) in (3), the leading \(V\)-exponents are all at least
one since \(1+(d-2)\alpha>(d-1)\alpha\).
Thus \(M<2\), forcing \(\deg_V C\le1\). Its sole leading
term is then \(c U^{d-2}V\), contradicting
\(M<1+\alpha\) for \(m=0\).

It remains to consider \(c=0,\ b\ne0\). If \(\deg_V C\ge2\),
(5) gives \(p=q-1,\ M<3\) and the top must include a term
with \(V\)-exponent zero. Hence \(M=(d-1)\alpha\),
\(\alpha\ge1/2\), and \(\deg_V C=2\). Write
\(C=C_0(U)+V C_1(U)+V^2 C_2(U)\).
The expansion of \(P\) begins, in descending weights, with
the following polynomial and a single possible leading negative
power of \(V\):
\[
 A-VC-\tfrac12 U^2(C_1+VC_2)
                      -\frac{b U^{d+1}}{2V}.                    \tag{6}
\]
All omitted terms have weight strictly below
\(N=(d+1)\alpha-1=M+2\alpha-1\), counting \(h\) as weight
zero. Indeed \(C_0\) has leading term \(bU^{d-1}\), the term
involving \(h C/V\) has weight at most \(M-1\), and the quadratic
and higher binomial corrections have weight at most
\(M+4\alpha-3<N\). The expansion converges in the completed
valuation field since \((U^2-h)/V^2\) has positive order. The
same bounds after \(l\) derivatives decrease by \(l\alpha\),
as seen by formal differentiation of the binomial series
with \(V,h\) fixed. Thus (6) has leading weight \(M'\ge N\).
By (4) applied to \(P\) and the multiplicity bound with \(j_*=-1\),
\[
                   M'<m'\alpha\le(M'+1)/q,
              \qquad M'<1/(q-1).                              \tag{7}
\]
This is impossible as \(N\ge1\).

We now have \(C=C_0+VC_1\) with \(\deg C_0=d-1\) and
\(\deg C_1\le d-3\) by (3). Suppose \(A-VC\) depends on \(V\).
Again (6) has top weight at least \(\max(1,N)\).
Indeed either \(M=(d-1)\alpha\) or the unique leading
term comes from \(VC_1\) and (5) with \(m=0\) gives
\(M<1+\alpha\). In both cases \(M-1<\max(1,N)\).
The remaining binomial corrections from \(VC_1\) have weight
at most \((d+1)\alpha-2\). Equation (7) again gives a contradiction.
Hence \(A-VC\) depends only on \(U\), and the same rotated
one-sided argument as before finishes the equal-growth case.

## The outer face and the degree bound

### The constant-coordinate face

For \(\lambda=1\) the top consists of \(Z^jY^k C(W)\) with
\(2j+k=n\ge5\) by (1). Its polynomial \(C\) has a nonzero
root of multiplicity \(>2j+k\).

We record a useful exclusion when \(C\) is a scalar times
\(W^l(W-c)^s,\ c\ne0,\ l<j<l+s\). This part uses the
[moving critical point estimate and noncancellation proof of BS2](../../foundations/extended-geometry/GAUSSIAN_BALANCED_SUPPORT_RESTRICTIONS.md#moving-the-critical-points).
If all sufficiently large moments vanish, specialize to algebraic
coefficients as there, retaining this factorization by using \(c\)
and the scalar as nonzero parameters. We may multiply the phase
by a scalar and use an angular rescaling of \(W,Z\) to put the
top in the form \(Z^jY^k W^l(1+W)^s\).

In the \(m\)-th moment use \(WZ=m u,\ Y=\sqrt m\,t\), and take
the angular constant term on \(W=r e^{i\theta}\) with
\(r=(j-l)/(s-j+l)>0\). Up to the common scaling, the limiting
factor raised to the \(m\)-th power is
\[
 e^{-u-t^2/2}u^j t^k\,W^{l-j}(1+W)^s .
\]
This choice of circle is legal pointwise in \(u>0,t\) since
the angular polynomial is Laurent. All other terms have a positive
power of \(\epsilon=m^{-1/2}\) and polynomial dependence on \(u,t\)
with nonnegative powers. The absolute maxima are at angle zero,
\(u=j\) and \(t=0\) for \(k=0\), or \(t=\pm1\) for \(k=1\).
The logarithmic first derivatives vanish, with diagonal Hessian
\[
               -1/j,\qquad -(1+k),\qquad -sr/(1+r)^2 .
\]
The common Gaussian tail bound and strict compact gap outside
small boxes give the BS2 localization. The analytic logarithms
after dividing by the unperturbed values have algebraic Taylor
coefficients. The critical point translation and Gaussian estimate
in BS2 (3) therefore apply with common positive leading amplitude.
On even \(m\) the initial signs agree. Retain the largest real
part at order \(\sqrt m\), group equal imaginary parts, and use
Lindemann–Weierstrass on the algebraic constant exponents as
in BS2. The distinct phases have vanishing cross averages on
dyadic intervals of even integers. The surviving sum has positive
limiting mean square after normalization, contradicting eventual
vanishing. This completes the last assertion of HO.

For a failure we must have
\(d\ge j+k+\deg C\ge 3j+2k+1\).
For \(n\ge5,\ k\in\{0,1\}\) the only possibility with \(d\le9\)
is \(j=2,k=1,\deg C=6\). The root condition then gives exactly
a sixth power with \(l=0\), just excluded.

### A shrinking base coordinate

For \(\lambda=1+p/b>1\) in lowest terms, \(n\ge2+p/b\).
Let \(q_-,q_+\) be the extreme top charges and
\(m=\operatorname{mult}_{z_0}Q\). Then
\[
 q_-\ge-\frac{n}{1+\lambda},\qquad q_+-q_-\ge b m,\qquad
 d\ge n+\lambda q_+\ge\frac{n}{1+\lambda}+(b+p)m .
\]
Since \(m>n>2\), this gives \(d\ge10\) for \(b+p\ge3\).
If \(b=p=1\), \(n\ge3\) is integral. Already \(n\ge4\)
gives \(d>9\). At \(n=3\) the \(k\)-parity alternates with
the charge. As in the interior case (2) forces a second root
at \(-z_0\) of multiplicity at least one, in addition to
multiplicity at least four at \(z_0\). Thus \(q_+-q_-\ge5\),
giving \(d\ge11\).

This proves the degree assertion of HF. For a homogeneous phase
of degree at least three, \(a=0\) and all \(e\) coincide.
An outer face has just the smallest charge and cannot satisfy
(2). This proves the homogeneous assertion in all degrees.

## The degree-ten boundary

**Corollary HT.** In total degree ten only the constant-coordinate
face can witness (1) of VD in a failure. Up to exchange its top is
\[
             \gamma Z^2Y(W-c)^6(W-b),
         \qquad \gamma b c\ne0,\quad b/c\notin\mathbb R_{>0}.   \tag{8}
\]

In fact \(b/c\) in (8) must be algebraic with no positive real
conjugate.

First consider a shrinking coordinate. At \(d=10\) the bound
above requires \(b+p=3,\ m=3\) in the slope notation. Since
\(2+p/b\le n<3\) and \(bn\) is integral we get
\(p=1,\ b=2,\ n=5/2\). The extreme charges must be \(-1,5\).
Hence \(Q\) is proportional to \(z^{-1}(z^2-z_0^2)^3\).
Its \(k=1\) component is nonzero at \(z_0\) by the alternating
parity and \(Q(iz_0)\ne0\). Thus \(\partial_h P\) has order
\(-1/2\). Write \(w=z-z_0,\ \beta=\operatorname{ord}w>0\).
The identity
\[
 d\log R\wedge dw\wedge dP
       =(\partial_h P)\,d\log R\wedge dw\wedge dh
\]
gives \(\beta+\operatorname{ord}P\le1-1/2\).
In particular \(\beta<1/2\).

Put \(\epsilon=R^{-1/2}\). In this chart
\[
   R^{-5/2}P=Q(z)+\epsilon Q_1(z)+O(\epsilon^2)
\]
where \(Q_1\) has constant coefficients and the error has order
at least one also after differentiation in \(z\), since the
height corrections from \(Y/R\) start at order two.
The normalized derivative must have order \(>3/2\).
Writing \(Q=A w^3+O(w^4)\), \(A\ne0\), its term of order
\(2\beta<1\) can be cancelled only by \(\epsilon Q_1'(z_0)\).
This forces \(\beta=1/4\) and
\(\epsilon Q_1'(z_0)=-3A w^2\) to leading order.
The undifferentiated expansion requires \(Q_1(z_0)=0\), and then
has surviving leading term \(-2A w^3\), impossible.
This removes the shrinking case.

On the constant-coordinate face \(3j+2k+1\le10\).
For \(j=3,k=0\) the coefficient would be a seventh power,
already excluded. For \(j=2,k=1\) a sixth power, a seventh
power and a sixth power times \(W\) are also excluded. This
leaves (8). When \(b/c>0\) the same angular argument still
works. After rescaling, the two factors have the form \(1+W\)
and \(1+\delta W\) with \(\delta>0\). The positive radius is
the unique solution of
\[
             \frac{6r}{1+r}+\frac{\delta r}{1+\delta r}=2 .
\]
The two summands increase from zero to a combined limit seven,
and the angular second derivative of the logarithm is
\(-r\,d/dr\) applied to the displayed left side.
If the ratio is algebraic, keep it fixed in specialization.

For a transcendental ratio extend it to a transcendence
basis after adjoining the coefficients to the algebraic numbers.
Express everything over that
rational function field by one separable primitive element, and
avoid the finitely many denominator, discriminant and nonzero
norm conditions when specializing to a positive rational ratio
and rational values of the other parameters. Polynomial identities
persist in the resulting localized finite algebra. The critical
point argument therefore excludes every transcendental ratio too.
For any positive real algebraic conjugate, first specialize over the
given algebraic ratio and then apply the embedding giving the
positive ratio. The moment equations are rational, giving the same
contradiction. These specializations need preserve only pure
vanishing, the exact leading face and its coefficients up to the
indicated change of ratio. The angular argument excludes even pure
vanishing on the resulting positive face.

## Safety through degree ten

**Theorem HU.** Over characteristic-zero fields every pure
\(H(2,1)\) phase of degree at most ten is safe. Thus a failure
has degree at least eleven. This also settles the ordinary
base-marker assertion at the same degree bound.

Indeed [the angular critical value theorem AC](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md)
excludes (8) even with arbitrary lower weights. Here \(j=2,k=1\)
and \(C\) has order zero at zero and degree seven, so both pole
inequalities hold. Passing between \(g\) and \(G\) affects only
weight two. Thus no phase with this top can even be pure.
Combine HT with HF and the field and marker transfers above.

## The degree-eleven boundary

**Corollary HE.** In degree eleven a pure unsafe phase requires,
up to exchange, exactly the following part of highest weight
\(2j+k=5\),
\[
       \gamma Z^2Y (W-c)^6(W-b)(W-d),\qquad \gamma\ne0,          \tag{9}
\]
where \(b,c,d\) are nonzero and pairwise distinct. Put
\(F(x)=(x-c)^6(x-b)(x-d)/x^2\).
Either a finite critical point with nonzero finite value has
local degree four, or at least two contacts on the separating
level of AC have the same squared value of \(F\), with no
singleton squared value among the contacts. This is a necessary
condition only.

To check the shrinking case, use \(p,b\) again for the slope
parameters. In \(d=11\) (now denoting total degree) the bound
\(d\ge n/(1+\lambda)+(b+p)m\) excludes \(b+p\ge4\).
For \(b+p=3\) it still forces \(m=3,\ n=5/2,\ \lambda=3/2\),
and \(-1\le q_-\le q_+\le5\). Thus the extreme charges and
the entire Taylor argument of HT are unchanged.

For \(b=p=1\) we have \(\lambda=2\). The same bound with
\(m>n\) excludes integral \(n\ge4\). At \(n=3\) the reflected
root forces span at least five, with \(-1\le q\le4\) on the face.
Consequently
\[
           Q(z)=A z^{-1}(z-z_0)^4(z+z_0),\qquad A\ne0 .
\]
The even part \(Q_B\) has a simple zero at \(z_0\). Write
\(w=z-z_0,\ \beta=\operatorname{ord} w>0\). By VD the
logarithmic order of \(d\log R\wedge dw\wedge dh\) is at most
one, so \(\beta\le1\). If \(\beta<1\), the derivative
\(\partial_h P\) has order \(\beta-1\), from \(RQ_B(z)/2\)
with all other terms bounded. The wedge with \(dP\) used in HT
then gives \(\beta+\operatorname{ord}P\le\beta\), impossible.

If \(\beta=1\), put \(u=Rw\). The logarithmic order of
\(d\log R\wedge du\wedge dh\) is at most zero. Since \(u,h\)
are bounded their residues must be algebraically independent.
Indeed the leading logarithmic coefficient is proportional to
the wedge of their residual differentials. Expand \(P\) in
integral powers of \(R^{-1}\) with \(z=z_0+u/R\) and
\(Y/R=(1+h/R^2)^{1/2}\). The coefficients are polynomials
in \(u,h\). Strictly positive order of \(P\) forces all
coefficients of nonnegative powers of \(R\) to vanish identically,
by independence applied to the highest nonzero one.
Yet the coefficient at \(R^0\) contains
\(Q_B'(z_0)hu/2\) from \(R^3 Q_B(z)h/(2R^2)\).
No lower face contributes \(hu\) there, since obtaining it costs
three powers of \(R\), and \(a h\) has no \(u\). This removes
the last shrinking case.

For a constant coordinate the inequality \(3j+2k+1\le11\)
leaves \(j=3,k=0\) or \(j=2,k=1\). Both have \(\deg C\le8\).
The first needs a nonzero root of multiplicity at least seven,
so \(\operatorname{ord}_0 C\le1<3\) and AC excludes it.
The second needs multiplicity at least six. If
\(\operatorname{ord}_0 C=2\) the degree is eight and the
coefficient is proportional to \(W^2(W-c)^6\). This case
has no negative top charge, so the two-pole test does not apply.
Here \(F(x)=C(x)/x^2\) has \(F(0)F'(0)\ne0\), so
[AZ](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md#when-the-lowest-top-charge-is-zero)
excludes it. Otherwise \(\operatorname{ord}_0 C<2\), and AC
requires three distinct nonzero roots. The degree cap then
forces (9).

In (9), \(xF'/F\) has three distinct simple poles, is nonzero
at zero and tends to six at infinity. Its numerator therefore
has exactly three roots counted with multiplicity, none at the
poles or at zero. A triple root gives the local degree four
alternative. Otherwise all critical points have local degree
two or three. If one contact has a squared value different from
all other contacts, each of its two radial frequencies occurs
only once. The single-frequency conclusion in the proof of AC
rules this out. This proves HE.

## Safety through degree eleven

**Theorem HI.** Every pure \(H(2,1)\) phase of total degree at most
eleven over a characteristic-zero field is safe. Thus a failure
requires total degree at least twelve. The ordinary base-marker
assertion holds through degree eleven as well.

Indeed [the three-root theorem AT](GAUSSIAN_THREE_ROOT_COLUMN.md)
excludes even eventual pure vanishing in (9) with arbitrary lower
weights, independently of the critical restrictions. Combine HE
and HU with the field and marker transfers above.

## The degree-twelve boundary

**Corollary HD.** In a degree-twelve failure the outer face must
have \(\lambda=1\) and be \(Z^jY^k C(W)\) with one of the following
coefficient polynomials, up to scalar and exchange of the bases.
The displayed roots \(c,s,t\) are nonzero and pairwise distinct
when present. Here \(R_3\) is cubic with nonzero constant term.

| \(j,k\) | \(C(W)\) |
|---|---|
| \(3,0\) | \((W-c)^7(W-s)(W-t)\) |
| \(2,1\) | \((W-c)^6 R_3(W)\), with at least three distinct roots of \(C\) |
| \(2,1\) | \(W(W-c)^6(W-s)(W-t)\) |
| \(2,1\) | \(W^2(W-c)^6(W+c/6)\) |
| \(2,1\) | \(W^3(W-c)^6\) |

For a shrinking coordinate, \(b+p\ge4\) still gives degree
at least thirteen. With \(b+p=3\) we again need \(m=3\),
\(\lambda=3/2,\ n=5/2\), since \(m\ge4\) gives degree greater
than twelve. The charges are odd by integrality of \(e\), so
\(-1\le q\le6\) still requires extremes \(-1,5\). HT applies.
For \(\lambda=2\), \(n\ge5\) is impossible by the degree bound
above. At \(n=4\), (2) forces multiplicities at least five at
\(z_0\) and two at \(-z_0\) by the parity decomposition, but
\(-1\le q\le4\). At \(n=3\) we still have \(-1\le q\le4\)
and the argument of HE applies without change.

For a constant coordinate the same two choices of \(j,k\) as in HE
now give \(\deg C\le9\). At \(j=3\) the required multiplicity seven
or more implies \(\operatorname{ord}_0 C\le2\). AC forces at least
three distinct nonzero roots and hence the first row. At \(j=2\)
the required multiplicity is at least six. For order at zero less
than two, AC again forces at least three distinct nonzero roots.
Degree at most eight would force (9), excluded by AT. Degree nine
then gives rows two and three. Order two requires
\((C/W^2)'(0)=0\) by AZ. For a sixth power with one extra factor
\(W-s\) this gives \(6s+c=0\), and a sixth power alone fails
the derivative condition. Order three gives the last row.

## Three remaining forms

**Corollary HN.** In HD only the first three rows can occur in a
failure. In particular a degree-twelve failure requires a
constant-coordinate face with both charge signs.

In the fourth row write \(C(W)=W^2 F(W)\). Up to the common
nonzero scalar, \(F(0)=c^7/6,\ F'(0)=0\), and the quadratic
coefficient is \(-7c^5/2\). The quadratic case of
[AZ](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md#when-the-lowest-top-charge-is-zero)
excludes even purity. In the last row the entire highest part is
\(Z^2 Y W^3 F(W)\) with \(F(0)\ne0\). The coefficient of \(Y^2\)
is constant, so \(ZY^2\) is absent and
[AP](GAUSSIAN_POSITIVE_LOWEST_CHARGE.md) excludes a pure unsafe
phase. Returning from \(G\) to \(g\) only changes weight two.
The scalar extension argument at the start applies throughout.

Thus safety under purity for the first three rows in degree
twelve implies it for all five. Conversely a result for all five
includes the first three. By HI and HD these statements are also
equivalent to safety under purity throughout degree at most twelve.
Any failure in that range must be a degree-twelve failure in the
table, and all its rows are special cases of the full family.

## The four-root column

**Corollary HR.** A pure unsafe phase of degree twelve in
\(H(2,1)\) must have, up to exchange of the bases over
\(\mathbb C\), entire highest part in weights \((0,2,1)\)
\[
 \gamma Z^2 Y(W-c)^6(W-b_1)(W-b_2)(W-b_3),\qquad \gamma\ne0,     \tag{10}
\]
with all four roots distinct and nonzero. Safety under purity
through degree twelve is equivalent to safety under purity for
(10) within the same family and degree bound.

Indeed HN leaves the first three rows of HD. Apply
[AT](GAUSSIAN_THREE_ROOT_COLUMN.md) with its parameters
\((m,l,p,k)\). The first row uses \((7,1,3,0)\), and the third
uses \((6,1,1,1)\) since one factor \(W\) lowers the pole order.
In the second row, if \(R_3(c)=0\), the three-root requirement
forces the two other roots to be simple and different from \(c\).
Use \((7,1,2,1)\). If \(R_3(c)\ne0\) and a root repeats, exactly
one is double and the other is simple. Use \((6,2,2,1)\).
In every such case AT contradicts purity, irrespective of the lower
weights. This leaves exactly the possibility (10). Conversely (10)
is a subfamily of the second row. The degree-eleven bound HI and
the equivalences in HN give the assertion, with scalar extension
as at the start. No existence of a pure phase of form (10) is asserted.

## Safety through degree twelve

**Theorem HP.** In characteristic zero every pure phase of
\(H(2,1)\) of total degree at most twelve is safe. In particular
all base-marker periods are polynomial in the same range.
A pure unsafe phase requires degree at least thirteen.

Indeed [the two-pole theorem TP](GAUSSIAN_TWO_POLE_MOMENT_TRANSFORM.md)
rules out even eventual vanishing of the even moments for the first
three rows of HD. In each of them
\(\operatorname{ord}_0 C<j<\deg C\), including (10).
The same observation applies to the aligned columns in HO and HT.
By HN the last two rows are already excluded. Now apply HI
and HD, and the base-marker equivalence above. This proof can
use TP in place of the collision exclusions AC and AT throughout
the lower degree reductions. The separate algebraic statements
about collisions are unnecessary for HP.

## The outer face in higher degree

**Corollary HX.** In any degree \(d\), a failure with \(\lambda=1\)
in HO must have
\[
  \operatorname{ord}_0 C\ge j,\qquad
  d\ge 2n+1+(\operatorname{ord}_0 C-j),\qquad n=2j+k\ge5 .
\]
Indeed HO gives a nonzero root of multiplicity at least \(n+1\),
so \(\deg C>j\) and TP rules out \(\operatorname{ord}_0 C<j\).
Now \(d\ge j+k+\deg C\) gives the bound.
This restricts the highest face. Lower weights can still carry
negative charges.

## Remaining question

Can a nonhomogeneous phase of degree at least thirteen satisfy
purity with a nonpolynomial base marker? For a given phase, enumerate
the slopes from pairs of different charges and apply (2) to the
actual coefficients. At \(\lambda=1\) use HX and test the lowest
nonzero angular correction, including the displacement of the
radial critical point as in AZ. At \(\lambda>1\) the shrinking
coordinate can put several different powers of \(Z,Y\) on the
same face, so TP does not directly cover those faces.

These deductions use internal arguments, in particular VD, IC,
WF and TP. Independent review of the extension to boundary poles,
the moving-center estimates, the angular arguments, the collision
calculations and the two-variable transform is pending.
