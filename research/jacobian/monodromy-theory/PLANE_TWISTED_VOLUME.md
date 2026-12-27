# The time class as a twisted volume class

Let \(P\in A=\mathbb C[x,y]\) be a polynomial submersion with every
fibre irreducible. Write \(J(P,Q)=P_xQ_y-P_yQ_x\) and use the time
form \(dP\wedge\omega=dx\wedge dy\) on the fibres. Even when all
residues of \(G\omega\) vanish, we can test the whole class by
polynomial operations in the plane. The crucial point is that
localizing in the differentiation operator loses **no** class here.

## A faithful test with one indeterminate

**Theorem PlaneTwistedVolume.**
For an indeterminate \(s\), put \(K=\mathbb C(s)\) and
\[
  T_i=\partial_i-sP_i\quad(i=x,y),\qquad
  W_P=K[x,y]/\big(T_xK[x,y]+T_yK[x,y]\big).
\]
The denominator is a sum of vector spaces. For every \(G\in A\)
the following are equivalent.

1. \(G\omega\) has a rational primitive on the generic fibre.
2. \(G=J(P,Q)\) for some \(Q\in A\).
3. The class of \(G\) in \(W_P\) is zero.

In particular, when \(G\omega\) has zero residues, a nonzero class
in this test witnesses nonvanishing in the de Rham cohomology of
the **complete** generic curve. Indeed a second kind differential
represents a class there, with the same exactness condition, as in
[the complete curve calculation](KELLER_LEADING_PAIR_DE_RHAM_OBSTRUCTION.md#the-affine-and-complete-curves).

Identifying a coefficient with its multiple of \(dx\wedge dy\),
\(W_P\) is the top polynomial cohomology for \(d-s\,dP\wedge\).
Compare [Sabbah, Theorem 1](https://arxiv.org/pdf/math/9805087)
for a dimension comparison for a **projective morphism**. That
hypothesis is unavailable here. A dimension alone would also leave
the fate of the specified volume class undecided.

### Differentiation and its torsion

The first equivalence uses the proof of
[PlaneTimePrimitive](PLANE_PERIODS_AT_INFINITY.md#reduction-to-one-differential)
with \(G\omega\) in place of \(\omega\). A primitive cannot have
poles on the smooth affine generic fibre. Clear its denominators in
\(P\). On each level corresponding to a denominator root, the numerator
has zero differential, hence is constant by irreducibility. Subtract
the constant and divide by the reduced level equation. This removes
the denominator by induction.

Put \(M=A/J(P,A)\). Choose a polynomial vector field \(X\) with
\(X(P)=1\) by the unit gradient ideal. Define
\[
                D[G]=[\operatorname{div}(GX)] .
\]
Any polynomial vector field tangent to \(P\) is
\(a(-P_y,P_x)\) for a polynomial \(a\), since the partials generate
the unit ideal. Its divergence is \(J(P,a)\). Thus any vector field
\(Y\) satisfies \([\operatorname{div}Y]=D[Y(P)]\) whenever the right
side is defined by the indicated representative. To check that \(D\)
is well defined, for \(G=J(P,Q)\) take \(Y=(Q_y,-Q_x)\) of divergence
zero and \(Y(P)=G\). Subtract \(GX\) to get a tangent field. The
same argument gives independence of \(X\).

The \(\mathbb C[D]\)-module \(M\) is torsion-free. Suppose
\(p(D)[G]=0\) for a nonzero constant coefficient polynomial \(p\).
On the regular base of the fibration, each period germ of \(G\omega\)
is killed by \(p(d/dt)\), by
[PlanePeriodOperator](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-finite-test-for-the-polynomial-jacobian-equation).
Indeed the flow of \(X\) transports a loop and differentiates the
integrand by the indicated divergence. Every such germ extends
single-valuedly to the entire \(t\)-plane since the equation has
constant coefficients. Therefore its evaluation on transported
cycles is a monodromy-invariant functional. The
[coinvariant argument](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#no-trivial-quotient)
gives zero for every such functional. It uses smooth connected
deleted fibres, one meridian for each, and the simply connected
ambient plane. Thus all periods vanish, and the
[finite vertical test](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-finite-test-for-the-polynomial-jacobian-equation)
gives \(G\in J(P,A)\). In this last application every selected
period coefficient vanishes because the entire periods vanish.

### The localization

First work over \(\mathbb C[s]\). The image of
\[
        Y\longmapsto\operatorname{div}Y-sY(P)
\]
on polynomial vector fields with parameter contains \(J(P,A)[s]\)
by the tangent fields. Modulo that subspace its image is precisely
\((D-s)M[s]\), since \(Y(P)\) can be arbitrary. The quotient is \(M\)
with \(s\) acting by \(D\). Indeed reducing \(s^i m\) to \(D^i m\)
gives this identification with inverse induced by constant terms
included as polynomials. Localizing gives
\[
                 W_P\simeq \mathbb C(s)\otimes_{\mathbb C[D]}M ,
                  \qquad D\mapsto s .
\]
Torsion-freeness proves the claimed equivalence. No assertion about
specializing \(s\) to a prescribed complex number is needed.

## A finite polynomial system in one variable

**Theorem PlaneTimeMatrix.**
Choose linear coordinates and a constant rescaling so \(P\) is monic
of \(y\)-degree \(n=\deg P\). These changes preserve time exactness,
up to the corresponding change of \(G\) and nonzero scalar. For
\(n=1\) every class vanishes. For \(n>1\) set \(r=n-1\).
Let \(\rho\) reduce in \(y\) modulo the image of \(T_y\), with result
in the basis \(1,y,\ldots,y^{r-1}\), written as a column. Define
\[
              B_{\bullet j}=\rho(-sP_x y^j),\quad 0\le j<r .
\]
Then \(G\omega\) is generically exact precisely when
\[
                  h'+B(x)h=\rho(G),\qquad h\in K[x]^r             \tag{1}
\]
is solvable. There is a computable degree bound for this test using
only \(B,\rho(G)\). In particular the unweighted test always has
right side the first basis vector \(e_0\).

For a nonzero polynomial in \(y\), applying \(T_y\) increases its
degree by \(r\) with leading multiplier \(-sn\). This proves existence
and uniqueness of the remainder by cancelling leading terms. It
also proves the assertion for \(n=1\). Since \(T_x,T_y\) commute,
\(T_x\) acts on the quotient by \(T_y\), giving precisely (1).

Here are explicit bounds, including the case of singular leading
matrix. Write \(b=\rho(G)\). For each component \(i\) start with
\(a_0=e_i^{\mathsf T}\), \(c_0=0\) and form
\[
        a_{j+1}=a_j'-a_j B,\qquad c_{j+1}=c_j'+a_j b .
\]
Every solution satisfies \(h_i^{(j)}=a_jh+c_j\).
Find any nonzero relation \(\sum_{j=0}^r p_j a_j=0\) over \(K(x)\)
and clear denominators to have polynomial \(p_j\). Then
\[
 \sum p_j h_i^{(j)}=c=\sum p_j c_j,\qquad
 \sigma=\max_{p_j\ne0}(\deg p_j-j),\qquad
 I(z)=\sum_{\deg p_j-j=\sigma}\operatorname{lc}(p_j)
                     z(z-1)\cdots(z-j+1).
\]
The product at \(j=0\) is one and \(I\ne0\) by the distinct degrees.
If \(h_i\) has degree \(d\) with \(I(d)\ne0\), the left side has
degree \(d+\sigma\) by its leading coefficient. Thus one may bound
\(\deg h_i\) by the maximum of zero, the nonnegative integer roots
of \(I\), and \(\deg c-\sigma\) if \(c\ne0\). Such roots can be
found by clearing denominators in \(s\) and taking common roots of
the resulting coefficient polynomials. Use these bounds in (1)
itself. The scalar equations alone are only necessary.

Dually write \(B=\sum B_j x^j\). Failure of (1) for \(b=e_0\) is
equivalent to existence of columns \(m_k\in K^r\) satisfying
\[
         k m_{k-1}+\sum_j B_j^{\mathsf T}m_{k+j}=0\quad(k\ge0),
              \qquad e_0^{\mathsf T}m_0=1 ,                     \tag{2}
\]
where the first term at zero is omitted. Indeed a separating linear
functional on \(K[x]^r\) is specified by its values on the monomial
basis. Evaluating it on the image of \(x^k e_i\) gives (2).
There is no convergence requirement. The degree bound above decides
existence without truncating the recurrence on faith.

For example \(P=x+y^n\) gives \(B=-s\,\mathrm{Id}\) and
\(h=-e_0/s\). Thus the volume vanishes for this coordinate as required.

## Rational specializations suffice to witness nonvanishing

**Corollary PlaneRationalTwist.**
Use the hypotheses and coordinates of PlaneTimeMatrix.
Generic nonexactness of \(G\omega\) is equivalent to failure of (1)
for **some** nonzero rational value of \(s\), using the specialized
reduction throughout. In the nonexact case, every nonempty real open
interval contains a smaller open interval of such failures.
Solvability at a single value is inconclusive.

A polynomial companion gives
\[
             G=T_x(-Q P_y)+T_y(Q P_x)
\]
for every \(s\), so any one failure suffices. For the other direction
suppose the system is insoluble over \(\mathbb C(s)\). Choose the
scalar row relations in the degree bound and clear denominators.
Avoid the finitely many parameter values at which entries have poles,
a nonzero \(p_j\) drops degree, or the degree in the argument of a
nonzero indicial polynomial drops. On a closed real subinterval of
positive length avoiding these values and zero, all the indicial roots
are uniformly bounded. Indeed the ratios to the leading coefficients
are bounded, so the leading terms dominate outside a fixed disk.
The degrees of the scalar right sides are bounded too. Thus there
is a single finite degree bound on that subinterval. With this bound
the coefficient matrix over \(\mathbb C(s)\) has rank strictly less
than its augmentation. Both ranks persist outside a further finite
set, by minors. This proves the assertion. For rational input one
can therefore search simultaneously for an ordinary polynomial
companion and for a failed rational specialization, using exact
arithmetic in both searches.

### A meromorphic control with double poles

**Proposition PlaneTwistRankControl.**
Take the [Briançon example](PLANE_PERIODS_AT_INFINITY.md#a-family-containing-the-briançon-polynomial)
in original coordinates \(X,Y\). On a general completed level the
classes of \(\omega,X\omega\) are independent. The former is
holomorphic and the latter has two double poles with zero residues.
At \(s=1\) the matrix test detects both classes with two successive
rank increases.

Indeed write \(S=XY+1,\ w=1+XS\) and
\[
 P=Yw^3+S(w^2-5w/3-1/3),\quad B=(-8w^2+4w+1)/3 .
\]
On \(P=t\) use the smooth quartic model from the linked calculation,
with \(Z=2w^3 S+B\). Then
\[
 Z^2=\Delta=B^2+4t(w-1)w^3,\quad
 X=(Z+B)/(2t),\quad
 \omega=-dw/Z,\quad X\omega=-\frac{1+B/Z}{2t}\,dw .
\]
The two leading terms of \(\Delta\) are a common nonzero multiple
of \(w^4-w^3\) for general \(t\). Hence \(Z\) and \(B\) both have
relative correction \(-1/(2w)\) at each infinity. The ratio \(B/Z\)
has no \(w^{-1}\) term, and its limit cannot be \(-1\) when
\(t\ne0\). There are no finite poles. Modulo exact forms a combination
is a multiple of \(dw/Z\) by a polynomial in the span of \(1,B\).
If this form were exact, projecting a primitive to its odd part for
\(Z\mapsto-Z\) gives \(a(w)Z\) with \(a\) polynomial by regularity
on the smooth affine quartic. For \(a\ne0\) the numerator
\(a'\Delta+a\Delta'/2\) has degree \(\deg a+3\), impossible.
This proves independence directly on each such level.

For the matrix calculation substitute \(X=x+y,\ Y=y\), so \(P\)
is monic of degree ten in \(y\). With weights \(1,X\) the common
bounds in (1) at \(s=1\) are
\[
                       (2,3,4,3,2,1,0,0,0).
\]
Here one row relation per component is used for both right sides,
taking the larger bound. It therefore applies to every constant
combination. The 24 unknown coefficients give rank 24, then 25
and 26 on adjoining the two right sides in order. Thus neither
weight nor any nonzero constant combination can give a polynomial
companion. The direct proof also gives independence over the generic
level field.

The [exact checker](verify_plane_twisted_volume.py) constructs the
reduction, checks each scalar row dependence, computes the bounds
and ranks over the rationals, and checks the coordinate control
\(P=y+(x+y^2)^2,\ Q=-(x+y^2)\), where the rank stays three.
Run from the repository root with Python 3.12.3, SymPy 1.14.0
and python-flint 0.9.0.

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_plane_twisted_volume.py
~~~

## The universal question

**Corollary PlaneTwistedReduction.**
Complex JC(2) is equivalent to the following open assertion.

> For every noncoordinate complex polynomial submersion with all
> fibres irreducible, \(1\) has nonzero class in \(W_P\).

This follows from PlaneTwistedVolume and the
[time reduction](PLANE_PERIODS_AT_INFINITY.md#reduction-to-one-differential).
Equivalently (2) must then have a solution. In particular the case
where all time residues vanish still requires a nonzero functional.
The matrix test settles each fixed input by finite linear algebra.
It does not prove a uniform obstruction to (1).
