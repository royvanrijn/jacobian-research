# Bounds on the number of coordinate weights from a Jacobian companion

Work over \(\mathbb C\), with \(R=\mathbb C[x,y]\). Suppose
\(J(P,B)=1\) and \(n=\deg P\). Recall the [minimum rank](PLANE_COORDINATE_PERIOD_RANK.md)
\(\rho(P)\). For a source coordinate \(u\) seek
\[
             J(P,H)=h(P,u),\qquad h(T,U)=\sum_{i=1}^r q_i(T)p_i(U).
                                                               \tag{1}
\]
Minimize the positive rank of the coefficient matrix of \(h\) after
deleting the column of \(U^0\), over all \(u\) and polynomial \(H,h\).
One can always discard that column using \(J(P,q(P)B)=q(P)\).
Equivalently take a dependence over \(\mathbb C(P)\) of the fewest
classes \(p_i(u)dB\) on the generic fibre, with the \(p_i\)
independent modulo constants over \(\mathbb C\).

There are two estimates from the companion. For a noncoordinate \(P\)
we obtain
\[
              \rho(P)\ \le\ \min\{a,\ 2g+\min(h_x,h_y)\},
                \qquad 2a<n .                                 \tag{2}
\]
Here \(a\) is the smallest positive degree in one variable in **any**
polynomial frame. The two axes in a frame realizing the rectangle
below have \(h_x,h_y\) distinct poles on the smooth completion of
the geometric generic fibre of genus \(g\). This gives sublinearity
when either entry of the minimum is sublinear. For a coordinate
\(\rho(P)=1\), including degree two where the strict half bound
does not apply.

Both entries can grow linearly along the same shears of a hypothetical
counterexample. For those shears we also give a degree bound for \(H\)
and a finite test for a fixed choice of the space spanned by the
\(q_i\). The test uses no prior degree bound in \(U\).
The [uniform sublinear estimate](PLANE_COORDINATE_PERIOD_RANK.md#the-remaining-estimate)
is open.

## Minimizing the partial degree

**Theorem PlaneCompanionHalfBound.**
For a noncoordinate with a companion there is a source frame \(x,y\)
in which \(P\) has support in \([0,b]\times[0,a]\) and contains
\(x^b y^a\), where \(b>a>0\). In this frame \(a\) is the minimum
partial degree over all polynomial frames, and \(a+b\) is the minimum
total degree. In particular \(\rho(P)\le a<n/2\) in terms of the
**original** degree \(n\). The minimization uses no target change.

Choose a source frame minimizing the total degree of \(P\). The
Jacobian rescales by a nonzero constant under a frame change, which
does not change its image space. We use the positive-weight
classification of the [leading Hamiltonian slices](../../dixmier/dixmier-formal-lifting/WEIGHTED_PLANE_HAMILTONIAN_SLICES.md#positive-weights-and-compatibility-of-exposed-edges).
For comparison see [Oka, Theorems 3.2 and 4.1](https://math.ac.vn/uploads/files/0702123.pdf).
Here is the passage from the companion to its hypothesis. For
positive integral weights \(r,s\), let \(d,e\) be the respective
weighted degrees of \(P,B\). Substitute \(z^{-r}x,z^{-s}y\)
and multiply the outputs by \(z^d,z^e\) respectively to get
\(P_z,B_z\). Their bracket is a nonzero constant times
\(z^{d+e-r-s}\). Let \(p=P_0\). Successively remove coefficients
of \(B_z\) below this order by subtraction of series commuting
with \(P_z\). At step \(j\) a nonzero remaining coefficient \(b_j\)
is rational homogeneous of weight \(e-j\) and commutes with \(p\).
Euler's identity gives \(b_j^d/p^{e-j}\) constant, also for
nonpositive \(e-j\). Subtract
\[
                z^j b_j(P_z/p)^{(e-j)/d}
\]
by binomial expansion. Its bracket with \(P_z\) is zero by that
identity. At the specified order the remaining coefficient gives
a weighted rational slice for \(p\) up to a scalar.

The ordinary top is therefore a pure power of a linear form or a
product of powers of two independent linear forms with unequal
exponents. In the first case make the linear form \(x\) and increase
the weight of \(y\) from one to the first tie. There is a tie since
\(P\) is not univariate. The positive-weight list makes the weight
an integer \(l>1\) and the top \(c x^i(y-\lambda x^l)^j\),
\(j>0\). Using \(y-\lambda x^l\) as coordinate drops the ordinary
degree, a contradiction. In the second case take the forms as axes
with exponents \(b>a>0\). Increasing either variable weight cannot
give a first tie. For example on increasing the weight of \(y\),
the tied face would have strictly positive minimum \(y\)-exponent,
whereas the classified nonmonomial has a pure \(x\)-term. This
proves the rectangle assertion.

On a general line of any other coordinate \(u\), the functions
\(x,y\) are polynomials in the complementary coordinate \(v\).
If both are nonconstant, the corner term strictly dominates every
other term and \(\deg_v P=b\deg_v x+a\deg_v y\). If one is constant
on the general line, it is affine in \(u\) by the coordinate
property. The other is linear in \(v\) with constant nonzero slope,
and the corresponding leading coefficient of \(P\) is nonzero
on a general line. This proves minimality of \(a\). Apply
[PlaneCoordinateRankUpper](PLANE_COORDINATE_PERIOD_RANK.md#a-bound-in-the-other-direction)
to get the rank assertion.

## Removing unnecessary punctures

**Proposition PlaneCoordinatePoleBound.**
For any source frame \(u,v\) with \(\deg_v P>0\), if \(u\) has \(h_u\)
distinct poles on the completed geometric generic curve \(C\), then
\[
                         \rho(P)\le 2g+h_u .                    \tag{3}
\]
For the rectangle in (2) the two pole sets are disjoint and
partition the punctures.

Indeed the generic curve is geometrically integral since every level
is reduced by the submersion hypothesis, as in the
[connectedness argument](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#how-small-can-a-polynomial-in-the-outputs-be).
Let \(D\) be the pole set of \(u\), \(M=\deg_C B\), and \(L(u)\)
the leading coefficient of \(P\) in \(v\). At an omitted point off
\(D\), \(v\) must have a pole, so \(L(u)\) vanishes by the equation
of the curve. Thus
\[
                 u^j L(u)^{M+1}dB,\qquad 1\le j\le 2g+h_u
\]
are regular on \(C-D\). This holds even at poles of \(B\), where
\(dB\) has pole order at most \(M+1\). The weights are independent
modulo constants. The de Rham space of \(C-D\) has dimension
\(2g+h_u-1\) by the [affine curve calculation](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-finite-test-for-the-polynomial-jacobian-equation).
Restrict a dependence to the affine generic curve. Dependence
descends to \(\mathbb C(P)\) by scalar extension of the quotient
of regular forms by exact forms, and clearing denominators gives
(1). In rectangle coordinates both variables cannot have poles
at the same point since the corner would strictly dominate.
At a puncture at least one must have a pole. This proves (2).

### Size of the estimates after shearing

**Corollary PlaneShearBoundGrowth.**
Suppose \(J(A,B)=1\) has geometric degree \(N>1\). Choose rectangle
axes for \(B\), of widths \(b>a>0\). For all sufficiently large
\(k\), every degree-\(k\) shear \(P=A-f(B)\) has minimum partial
degree \(ka\) and minimum total degree \(k(a+b)\). Moreover \(g\)
grows linearly with \(k\). Hence neither upper estimate
alone gives \(o(\deg P)\) in this family.

The rectangle of \(B^k\) eventually contains the support of \(A\)
strictly below the upper corner in both directions. The same
calculation on coordinate lines proves the two minima. For total
degree in another polynomial frame both \(x,y\) have positive total
degree, so again the corner dominates. The noncoordinate assumption
for \(B\) follows since a companion to a coordinate is linear in its
complement with constant nonzero slope. Also neither output can be
linear, and in the original coordinates \(\deg P=k\deg B\) eventually.

For the genus, use the graph disks of
[PlaneShearKernel](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#the-common-kernel)
over the nonproper curve. Some local cycle has length \(e>1\)
by meridian generation and transitivity. On that irreducible
component let \(d\) be the degree of the projection to \(B\). It is
positive by [PlaneCriticalScale](PLANE_RATIONAL_TARGET_CURVES.md#the-scale-of-the-nonproper-values).
On the compactified normalization of the component,
\(A-f(B)\) has degree \(kd\) for large \(k\), by comparing pole orders
at the finitely many ends. There are no poles of \(A\) where \(B\)
is finite by finiteness of the projection. Thus a general level
has \(kd\) distinct ordinary transverse intersections. At each,
the completed cover by \(B\) on \(P=t\) has a point of index \(e\),
by continuing the marked cycle and restricting the cyclic chart
to the graph. That cover has degree \(N\) on the finite étale open.
Riemann–Hurwitz gives \(2g-2\ge-2N+kd(e-1)\). Conversely
the only possible finite branch values lie over intersections with
the nonproper curve. Summing over the finitely many components gives
\(O_F(k)\) such values, and each value including infinity costs at
most \(N-1\) ramification. This gives \(g=O_F(k)\). The pole counts
are also \(O_F(k)\) by the two projection degrees.

## Bounding the primitive in one variable

The next step exploits \(J(A,B)=1\) near a branch where \(A\)
goes to infinity while \(B\) stays fixed. It gives a bound that
is uniform in the degree of the unknown source weights.

**Theorem PlaneShearPrimitiveWidth.**
For \(J(A,B)=1\) of geometric degree \(N>1\), one can order and
rescale the rectangle axes of \(B\) as \(u,v\) with \(J(u,v)=1\)
so that the following holds. Put \(m=\deg_v B\). For all sufficiently
large \(k\), for every degree-\(k\) polynomial \(f\), put
\[
              P=A-f(B),\qquad a=\deg_v P=km.
\]
If \(J(P,H)=h(P,u)\) with \(\deg_T h\le L\), then after subtracting
a polynomial in \(P\) we have
\[
                          \deg_v H\le aL+m.                      \tag{4}
\]
The bound is attained by \(H=P^L B\) and this degree cannot be
cancelled by a polynomial in \(P\). The selected axis need not be
the one giving the smaller width in (2).

Choose a general \(B=c\) and a pole of \(A\) on its completion.
Such a pole exists since \(A\) is nonconstant there by the Jacobian.
By the rectangle property one coordinate \(v\) has a pole and
the other \(u\) is bounded. On this branch write \(u=\phi(v)\)
in fractional powers of \(v^{-1}\), using a local parameter with
\(v=z^{-q}\). In these variables \(A(\phi(v),v)\) has highest
exponent \(\alpha>0\). For \(\mu\le0\) substitute
\[
                          u=\phi(v)+s v^\mu .
\]
Measure the highest exponent of \(v\) with coefficients polynomial
in \(s\). Denote the exponents for \(B-c,A,P,H\) by
\(\beta,\delta,p,w\), respectively. We may assume \(H\ne0\).
These are continuous piecewise linear convex functions of \(\mu\)
by Taylor expansion in \(u\). All calculations with series can be
made at rational \(\mu\) and extended as statements on exponents
by continuity.

Since the constant Taylor coefficient of \(B-c\) vanishes,
\(\beta\) is strictly increasing from \(-\infty\) to \(m\). At its
unique zero \(\mu_0<0\), let \(A_0(s),B_0(s)\) be the leading
coefficients of \(A,B-c\). Here \(\delta\ge\alpha>0\) and
\(B_0\) is nonconstant. The determinant in \(s,v\) has leading
term
\[
                 -\delta A_0 B_0' v^{\delta-1}=v^{\mu_0}
\]
by the companion equation and the chain rule. In particular
\(A_0\) is constant, \(B_0\) is a nonzero multiple of \(s\),
and \(\delta=\alpha=1+\mu_0\). These single leading terms persist
near \(\mu_0\), with \(\beta=\mu-\mu_0\).

For large \(k\) set \(\mu_*=\mu_0+\alpha/k<0\). At \(\mu_*\)
the leading coefficient of \(P\) is \(c_1-c_2s^k\) with
\(c_1 c_2\ne0\), so its roots are simple. On \((\mu_*,0]\)
we have \(k\beta>\delta\). Indeed \(\beta\ge\mu-\mu_0\)
and the linear function \(k(\mu-\mu_0)\) agrees with \(\delta\)
at \(\mu_*\) and exceeds it at zero. Use convexity of \(\delta\).
On the closed interval we therefore have
\[
       p=k\beta>0,\qquad
       \frac{1+\mu}{p}\le \frac{\alpha+\mu-\mu_0}{k(\mu-\mu_0)}
                                    \le 1+1/k .                 \tag{5}
\]
The leading coefficient \(P_0(s)\) of \(P\) is nonconstant throughout.

Suppose \(M=\deg_v H>aL+m\). At \(\mu=0\) the ratio \(w/p=M/a\)
exceeds \(L+1/k\). Wherever that strict inequality holds, (5) gives
\(p+w-1>Lp+\mu\). The right side bounds the exponent of
\(v^\mu h(P,u)\), since \(u\) is bounded. The leading bracket in
\(s,v\) must cancel, giving
\[
                          p P_0 H_0'- w P_0' H_0=0               \tag{6}
\]
for the leading coefficient \(H_0(s)\). Thus \(w/p\) is the
ratio of the two polynomial degrees in \(s\). This ratio takes only
finitely many values by the Taylor expansions. By continuity it
stays constant and cannot reach the threshold, so (6) holds all
the way to \(\mu_*\). A simple root there forces \(M/a\) integral
by comparing logarithmic derivatives. At \(\mu=0\), (6) now gives
\(H_0=C P_0^{M/a}\). Subtract \(CP^{M/a}\) to lower \(M\), without
changing the bracket. Iteration proves (4).

In particular for \(L=0\) the equation already forces \(h\) constant
for all large \(k\) in this axis. Indeed in
\(J(A,H)-f'(B)J(B,H)=h(u)\), the second term, if nonzero, has
\(v\)-degree at least \((k-1)m\), whereas the first has degree
at most \(\deg_v A+m-1\). So \(J(B,H)=0\), hence \(H\in\mathbb C[B]\)
by geometric generic integrality and polynomiality. Its derivative
in \(B\) is a polynomial in \(u\) only if it is constant.

## A finite test for a fixed coefficient space

Fix the axis of PlaneShearPrimitiveWidth. A very general choice
means outside a countable union of proper algebraic subsets.
We first control a possible loss of rank in the equations for
the coefficients of the primitive.

**Lemma PlaneShearCriticalRank.**
For \(k\ge3\) with \(km>\deg_v A\) and a very general polynomial
\(f\) of degree \(k\), no nonzero polynomial \(g(T,U)\) of ordinary
coefficient matrix rank less than \(k\) satisfies
\[
                        P_v\mid g(P,u).                         \tag{7}
\]
Ordinary rank here includes the constant column. The assertion holds
also over \(\mathbb C(u)[v]\) with divisibility taken in that ring.

We have \(m\ge2\). Otherwise \(B=l(u)v+b(u)\) and in the coordinates
\(u,B\) the derivative of \(A\) in \(u\) is \(1/l(u)\).
As \(A\) is polynomial in \(B\) over \(\mathbb C(u)\), this gives
\(A=\gamma(u)+\psi(B)\) with \(\psi\) polynomial over the constants.
Then \(\gamma\) is polynomial too, so \(l\) is constant and the
pair is invertible.

Pick a point where \(B_v B_{vv}\ne0\) and work locally in
\(u,b=B\), writing \(A=\alpha(u,b)\). There
\[
                \alpha_u=1/B_v,\qquad
                \alpha_{ub}=-B_{vv}/B_v^3\ne0 .
\]
Let the point have coordinates \(u_0,b_0\). Choose \(f\) so
\(\alpha(u_0,b)-f(b)=t_0+c(b-b_0)^k+\cdots\) with \(c\ne0\)
and \(\deg f=k\). We can prescribe any nonzero leading coefficient
except possibly one. Write
\(\lambda=\alpha_u(u_0,b_0)\). On \(P_v=0\), equivalently
\(\alpha_b=f'\),
the implicit function theorem with \(z=b-b_0\) gives
\[
   U=u-u_0=-\frac{kc}{\alpha_{ub}(u_0,b_0)}z^{k-1}+\cdots,\qquad
   V=P-t_0-\lambda U=(1-k)c z^k+\cdots .
\]
Here \(U^2\) is of order greater than \(k\). Condition (7), even
over \(\mathbb C(u)\), requires vanishing along this branch since
\(U\) varies.

In variables \(U,V\), the lowest ordinary homogeneous part of
\(g(t_0+\lambda U+V,u_0+U)\) must be divisible by \(V^{k-1}\).
Indeed if its degree is \(d\) and its smallest \(V\)-exponent
\(j<k-1\), that term alone has order \((k-1)d+j\), below every
term of higher total degree. Undo just the linear shear. In
translated variables \(T-t_0,u-u_0\) the lowest homogeneous part
is divisible by the \((k-1)\)-st power of a linear form with both
coefficients nonzero. It therefore has at least \(k\) monomials,
since a polynomial with \(l\) distinct powers has multiplicity
at most \(l-1\) at a nonzero root by the Vandermonde determinant
of the Euler derivatives. These entries on the first occupied
antidiagonal give a triangular minor of size at least \(k\).
Translations do not change matrix rank.

For each fixed bidegree bound on \(g\), impose (7) over
\(\mathbb C(u)\) by pseudodivision in \(v\) and vanishing of every
coefficient of the remainder. The \(v\)-degree of \(P_v\) is
constant. This gives a closed condition on the parameters and
the projective class of \(g\), as do the rank minors. Projecting
from that projective space is closed. The constructed \(f\) lies
outside for every bound, so taking the countable union proves the
lemma. The same proof works in each allowed fixed leading slice.

**Theorem PlaneShearCoefficientJets.**
Take \(k\) sufficiently large and \(f\) as in the lemma. Fix any
\(r\)-dimensional space \(W\subset\mathbb C[T]_{\le L}\) with
\(1\le r<k\). The space
\[
       \mathcal E(W)=
          \{h\in W\otimes\mathbb C[U]:h(P,u)\in J(P,R)\}
\]
injects into its jets of orders zero through \(L\) in \(U\) at a
general \(u_0\). In particular
\[
      W\subseteq\mathcal E(W),\qquad
      \dim_{\mathbb C}\mathcal E(W)/W\le rL.                     \tag{8}
\]
For a given \(W\) this quotient and a basis can be found by finite
linear algebra and polynomial differential equations in one variable.

Take a basis \(q_i\) of \(W\). The \(q_i(P)\) are independent
modulo \(P_v\) over \(\mathbb C(u)\) by (7), since any dependence
can be cleared of denominators. This independence persists on a
general line \(u=u_0\) by a nonzero minor of the remainder matrix.
Write \(T(v)=P(u_0,v)\) of degree \(a\). Suppose all the stated
jets of \(h\) vanish. Choose \(H\) as in (4) and set
\[
                    X=J(-,B),\qquad Y=J(P,-).
\]
They commute, since they act as the two coordinate derivatives
on \(P,B\) and the field extension is separable. Thus
\(
 YX^j H=X^j h(P,u)
\)
vanishes on the line for \(0\le j\le L\). Writing
\(R_j(v)=(X^j H)(u_0,v)\), the identity
\(H_v=P_v XH+B_v YH\) gives
\[
                          R_j'=T'R_{j+1},\quad 0\le j\le L .
\]
A nonconstant term loses \(a\) degrees in passing to the next
polynomial, and a constant gives zero. Since
\(\deg R_0\le aL+m<a(L+1)\), we have \(R_{L+1}=0\).
Integrating backwards shows \(R_0\in\mathbb C[T]\).
Subtract a polynomial in \(P\) to make \(H\) zero on the line.

If \(H\ne0\), write \(H=(u-u_0)^d H_1\) with \(d>0\) maximal.
At order \(d-1\), \(YH\) has nonzero coefficient
\(-dT' H_1(u_0,v)\). The lowest coefficient of \(h(P,u)\)
in \(u-u_0\) is a nonzero member of \(W\) evaluated at \(T(v)\),
since that substitution is injective. This contradicts independence
modulo \(T'\). Thus \(h=0\), proving (8).

For the computation, insert
\(H=\sum_{j=0}^{aL+m} c_j(u)v^j\) and \(h=\sum_i q_i(T)p_i(U)\)
in (1). The columns multiplying \(c_j'\) and \(p_i\) are
\(-P_v v^j\) and \(-q_i(P)\). Together they have full column rank
over \(\mathbb C(u)\) by the lemma. A left inverse gives
\(c'=D(u)c,\ p=E(u)c\) with rational matrices. Retain the original
equations as well. Each component of \(c\) satisfies a nonzero
scalar linear equation obtained by successive differentiation of
its row and linear dependence over \(\mathbb C(u)\). After clearing
denominators let the operator be \(\sum d_j(u)\partial_u^j\).
Any nonzero polynomial solution has degree a nonnegative integer
root of
\[
        \sum_{\deg d_j-j=\sigma} \operatorname{lc}(d_j)
                         z(z-1)\cdots(z-j+1),
              \qquad \sigma=\max_j(\deg d_j-j).
\]
This follows from the highest power and the polynomial is nonzero
by distinct falling factorial degrees. Bound \(c\) this way, enforce
polynomiality of \(Ec\) by remainder conditions, and solve the
original equations by coefficient comparison. Project to \(p\)
and remove constants. This is a finite test for the fixed inputs
with exact coefficient arithmetic.

## What is missing

The high-rank pencils of [PlaneNormalizedCoordinateRank](PLANE_COORDINATE_PERIOD_RANK.md#normalized-pencils-and-the-cost-of-a-relation)
can also satisfy the critical rank lemma for the selected axis.
Use its allowed large leading coefficient and intersect its
countably many dense opens with those of the period construction.
The initial rectangle change is fixed, and one can rescale the
source axes to preserve area.

For such pencils, a proposed sublinear bound would need to produce
a genuine dependence despite the linear sizes in (2). The jet
test shows why enlarging the source degree at a fixed small space
of level coefficients does not give a dimension argument on the
chosen axis. Even allowing every source degree, the entire space
of solutions there has dimension at most \(r(L+1)\). This is an
**upper** bound on the solution space and supplies no element
outside \(W\). Neither \(W\) nor \(L\) is fixed in the definition
of \(\rho\), and the jet test makes no assertion for the other
source coordinates. Producing a nonconstant solution for a suitable
space of sublinear dimension remains open.
