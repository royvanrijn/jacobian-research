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
