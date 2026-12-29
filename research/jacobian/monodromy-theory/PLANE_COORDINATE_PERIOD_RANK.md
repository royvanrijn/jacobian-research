# How many coordinate weights are needed for a period relation?

Let \(R=\mathbb C[x,y]\). Suppose \(P\in R\) has a polynomial companion
\(B\) with \(J(P,B)=1\). On a general level \(P=t\) the time form
is \(dB\). For any polynomial source coordinate \(u\) consider the
periods of \(p(u)\,dB\), where \(p\in\mathbb C[Z]\) is taken modulo
constants. We now **allow coefficients in the level field**
\(\mathbb C(t)\) when looking for a dependence among these weights.

Define \(\rho(P)\) to be the least \(r\ge1\) for which there are a
source coordinate \(u\), polynomials \(p_1,\ldots,p_r\) independent
modulo constants, and \(a_i\in\mathbb C[T]\), not all zero, with
\[
             \sum_{i=1}^r a_i(P)p_i(u)\in J(P,R).                \tag{1}
\]
The independence here is over \(\mathbb C\). Equivalently minimize
the positive dimension of the span of the \(h_i\) modulo constants
in a relation \(\sum_i P^i h_i(u)\in J(P,R)\). This follows by
expanding the \(a_i\) or taking a basis of the span. Constants can
be discarded since \(c(P)=J(P,c(P)B)\). A coordinate \(P\) has
\(\rho(P)=1\).

On the affine generic curve, (1) is precisely a linear dependence
over \(\mathbb C(t)\) of the classes of \(p_i(u)\,dB\) in algebraic
de Rham cohomology. Indeed regular functions there are obtained by
inverting the nonzero polynomials in \(P\), and the relative
differential of \(H\) is \(J(P,H)dB\). All denominators in \(P\)
can be cleared at once. The [earlier coordinate test](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#what-remains-for-inversion)
asked for just one weight. The new question is whether the minimum
can grow linearly in the degree of \(P\).

* For a fixed Keller pair \((A,B)\), even **linear** shears suffice
  for the common polynomial image test. Any one weight of degree
  \(d\) outside the target algebra has a primitive in at most
  \(O_F(d+1)\) directions.
* For a hypothetical counterexample and every \(r\), there is a
  normalized shear of degree \(O_F(r)\) with \(\rho(A-f(B))>r\).
  The degrees of the \(a_i\) and \(p_i\) in (1) are unrestricted.
* A rectangle count always gives \(\rho(P)\le\deg P-1\) for
  \(\deg P\ge2\). Consequently even a uniform **sublinear** upper
  bound on the minimum would prove plane inversion.

For comparison, [van den Essen, Wright and Zhao, Question 4.2 and
Theorem 4.3](https://arxiv.org/pdf/1004.0521) consider the Mathieu
property of the image of a divergence-free derivation containing one,
equivalently surjectivity there. Here we only require one relation
of bounded rank. [Gavrilov and Pakovich, Theorem 2.1](https://www.math.univ-toulouse.fr/~gavrilov/publications/49.pdf)
test vanishing of a whole sequence of moments on a fixed Riemann
surface by zero-dimensional integrals. We vary the surface in a
pencil and must separate arbitrary finite sets of powers, including
powers with large gaps.

## Exceptional slopes for one polynomial

Take \(F=(A,B)\) with \(J(A,B)=1\), \(S=\mathbb C[A,B]\) and
\(N=[\mathbb C(x,y):\mathbb C(A,B)]\). For \(P=A-f(B)\) write
\(Y_f=J(P,-)\).

**Theorem PlaneLinearShearImage.**
In any such frame, if \(G\in R\setminus S\) has degree \(d\), then
\[
      \#\{\lambda\in\mathbb C:G\in J(A-\lambda B,R)\}
                               \le C_F(d+1).                    \tag{2}
\]
In particular the common image for **any infinite set** of slopes
is exactly \(S\). More than \(C_F(d+1)\) arbitrary distinct slopes
suffice in degree \(d\). There is no assumption on special levels.

Use the nonproper curve \(\Delta\) of \(F\). Off it the map is
a finite étale cover by properness and quasi-finiteness. By
[PlaneCriticalScale](PLANE_RATIONAL_TARGET_CURVES.md#the-scale-of-the-nonproper-values)
the curve is finite over the second coordinate in every linear frame.
In particular it has no line component, by taking a coordinate
constant on such a line. If the curve is empty, the cover of the
plane is trivial and there is nothing to prove.

At an ordinary graph disk \(a=\delta(b)\) use the chart
\(w^e=a-\delta(b)\) of a local cycle of length \(e\). Polynomials
in the source have Laurent series in \(w\) with finite polar part
and holomorphic coefficients, as in the
[local period test](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#a-local-test-with-two-contact-orders).
Call \(j\) exceptional if \(j<0\) or \(e\nmid j\). The identity
\[
         Y_f H=H_b+\frac{f'(b)-\delta'(b)}{e w^{e-1}}H_w          \tag{3}
\]
gives a necessary condition even at a tangency. If \(H\) has first
exceptional term \(h_l(b)w^l\), then \(Y_f H\) has first exceptional
term
\[
              \frac l e(f'-\delta')h_l(b) w^{l-e}               \tag{4}
\]
provided \(f'-\delta'\) is not identically zero. Earlier terms
are regular functions of \(w^e,b\) and stay so. The index \(l\)
is nonzero, and \(H_b\) has no exceptional term before \(l\).
If \(H\) has no exceptional term, neither has \(Y_fH\).
Thus the first exceptional coefficient of \(G=Y_fH\) must vanish at
**every** ordinary tangency in this disk, with at least the vanishing
order of the slope difference. This applies also when a leading
model period vanishes.

By [PlaneShearKernel](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#the-common-kernel)
and its meridian argument, \(G\notin S\) has an exceptional term on
some cycle over a component \(\Delta_i\). Outside a fixed finite set
of points on this component the graph disks and their cycles continue
along paths. The index with first nonzero coefficient as a **germ**
is unchanged on the transported cycle, and that coefficient continues
up to a root of unity.

Recall the [norm bound](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#a-bound-on-bad-evaluation-points).
It bounds the zeros on the whole ordinary part of this component.
Indeed multiply \(G\) by a sufficiently large fixed power of
\(\Delta\) raised to \(d+1\) to get an integral element. Use the
product of the conjugate values for a pole, or of all nonidentically
zero ordered sheet differences for a nonnegative exceptional index.
The resulting polynomial has degree \(O_F(d+1)\). After removing
the full factor of \(\Delta_i\), its restriction contains the zeros
of each transported first coefficient, by the local product of
leading coefficients. Bézout gives the asserted global bound.

The rational function \(da/db\) on the normalization of \(\Delta_i\)
is nonconstant, since the component is not a line. On the ordinary
part it attains all but finitely many slopes by compactifying the
curve. Given any such slope, transport the chosen cycle to an
ordinary point with that slope. Equation (4) for \(f=\lambda b\)
requires a zero there. Different slopes cost distinct zeros. There
are only finitely many components, proving (2). All \(G\in S\)
have primitives by integration in \(B\) holding \(A-\lambda B\)
fixed. The linear order of the number of slopes is necessary when
\(N>1\) by the [dimension lower bound](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#why-bounded-lists-cannot-work-in-all-degrees).

## First coefficients of coordinate weights

Assume \(N>1\). Choose one graph disk per component and all its
cycles with \(e>1\). These suffice for coordinate weights. Indeed
the [coordinate argument](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#one-shear-for-every-polynomial-source-coordinate)
gives \(S\cap\mathbb C[u]=\mathbb C\), and a polynomial in the
target field belongs to \(S\) by coprime pullback. A nonconstant
\(p(u)\) is therefore moved by some cycle by meridian generation.

For one fixed cycle write \(c_j(b)\) for the first exceptional
coefficient of \(p(u)\) when present. For each fixed \(j\) the
possible \(c_j\) lie in a space \(W_j\) of dimension at most two,
**uniformly in both polynomials** \(p,u\). We can shrink the disk
once for the cycle.

For the bounded case recall the proof in
[PlaneCoordinateShearPeriod](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#choosing-the-contact-points-before-the-coordinates).
All coordinates bounded on this cycle are affine functions of a single
one \(u_0\). Write \(u_0-c=z^l\) with \(z=w\) times a unit. In the
parameter \(z\) the rotation has linear term \(\zeta_e z\).
If \(s_i(b)\) is its first nonconstant Taylor coefficient, the first
nonzero coefficient of the rotation difference of a polynomial in
\(u_0\) lies in the span of \(1,s_i(b)\). Indeed for order \(a>0\)
after removing the constant, the first varying coefficient occurs
at \(a+i-1\) and depends affinely with nonzero slope on \(s_i\).
Earlier coefficients are constant. If the rotation is constant in
\(b\), only the span of \(1\) is needed. Passing back to \(w\)
at fixed first index \(j\) multiplies by a fixed unit, and dividing
by \(\zeta_e^j-1\) gives the desired bound. Here \(j>0\).

For the polar case, on this cycle one of \(x,y\), say \(x\) after
an area-preserving swap, has a pole of order \(q>0\) by escape.
Write \(x=\tau^{-q}\) locally, with \(\tau=w\) times a unit. Then
\[
        y=C(\tau)+\tau^{q+e}v,\qquad v_b|_\tau\ne0
                     \quad\text{at }\tau=0 ,
\]
where \(C\) is a Laurent polynomial with constant coefficients.
Indeed \(dx\wedge dy=da\wedge db\) has order \(e-1\) in
\((\tau,b)\), so \(y_b|_\tau\) has order \(q+e\) with unit
leading coefficient. This gives the displayed truncation and the
local parameter \(v\).

In this substitution \(A,B\) are Laurent polynomials in \(\tau\)
with polynomial coefficients in \(v\). Negative coefficients vanish
on an open set in \(v\), hence identically. Thus the target remains
bounded for \(\tau\to0\) with \(v\) in **any** compact set. For a
polar coordinate \(u\), its leading polynomial in \(v\) is constant
and nonzero. A finite root would persist for small nonzero \(\tau\)
by Rouché after clearing the pole, giving a sequence with \(u=0\),
\(x\to\infty\) in modulus and bounded target. On that coordinate
line at least one of \(A,B\) is a nonconstant polynomial in the line
parameter, hence proper. This contradiction proves constancy. So for
every \(j<0\), \(W_j\) is contained in the single span of
\(((\tau/w)|_{w=0})^j\). This is where the global source plane
enters the rank estimate.

### A quadratic shear for the polynomial image

**Corollary PlaneQuadraticShearImage.**
For a Zariski general quadratic \(f\), simultaneously for every
polynomial source coordinate \(u\),
\[
                       Y_f R\cap\mathbb C[u]=\mathbb C .
\]
This assertion concerns polynomial primitives. No normalization of
special levels is required or claimed here.

On each of our cycles (4) excludes all polar weights at a single
ordinary tangency. In the bounded case two tangencies with distinct
values of \(s_i\) exclude every possible nonzero first coefficient.
One suffices for a constant rotation. We justify that these
conditions hold generically for \(f'(b)=c+kb\).

Along the chosen component use a finite connected algebraic cover
of a dense smooth open on which the cycle and the required finite
jets are labelled. Such a cover is obtained by adjoining algebraic
functions of \(b\). Indeed the inverse coordinates are algebraic
over \(\mathbb C(b)(a)\). In their Laurent expansions after
\(a=\delta+w^e\), each successive coefficient is algebraic over
\(\mathbb C(b,\delta)\) with the preceding ones adjoined, by taking
the first nonzero coefficient polynomial of the equation after
translation and scaling. The extra root of a unit and the inverse
series used for \(s_i\) also need only finitely many such coefficients.
The cycle itself can be marked by separating the finitely many
inverse branches with finite jets. Returning to the same marking
fixes the inverse germ, hence its continuation uses the same
constants in the coefficient formula. Remove the finitely many bad
points for the parameters and units. In the bounded case the affine
class of \(u_0\) stays the same by continuation and uniqueness.
A constant coefficient or a nonconstant \(s_i\) on the disk
continues as such on this cover.

The slope \(d=da/db\) cannot be affine linear in \(b\). Otherwise
the component would be a polynomial graph \(a=g(b)\), vertical for
the projection to the second coordinate of \((b,g(b)-a)\), contrary
to PlaneCriticalScale. For two points
on the cover with distinct \(b\)'s the line through their
\((b,d)\)-values specifies \(c,k\). For general points it is
transverse at both, since with one point fixed its tangent line
cannot contain this nonlinear curve. We may also require distinct
\(s_i\)-values if this function varies. The map from these ordered
pairs to \((c,k)\) is dominant, since at a transverse pair the two
points vary locally with the line by implicit inversion. Its image
contains a Zariski open by constructibility. Intersect the finitely
many resulting dense opens. At either point the transported
coefficient formula is the continuation of the original one with
the same constants. Thus a nonzero first coefficient cannot vanish
at both, proving the assertion.

## Separating arbitrary powers at one degeneration

**Theorem PlaneCoordinateRankContacts.**
Let \(N>1\) and fix an integer \(r\ge1\). There is a shear of
degree \(O_F(r)\) such that for every polynomial source coordinate
\(u\) and every finite tuple of polynomials \(h_i\) with
\[
           1\le \dim_{\mathbb C}\langle h_i\bmod\mathbb C\rangle
             \le r ,
\]
the form \(\sum_i t^i h_i(u)\,dB\) on \(P=A-f(B)=t\) has a nonzero
escaping period germ at \(t=0\). In particular \(\rho(P)>r\).
Any sufficiently large degree above the interpolation bound and
any prescribed nonzero leading coefficient are allowed.

Without a rank restriction, several coefficients of the level
can cancel the same leading power of a period. We separate all
such ties by using successive terms within a fractional power
interval of length \(1/N\).

### The model integrals

Take \(m=rN!+1\), so \(m>rN\) and \(m\) is coprime to every cycle
length. On \(v^e=1+z^m\) put
\[
 I_l(\alpha)=\int_\gamma z^l v^j\,dz,\qquad
       \alpha=j/e,\qquad \lambda_l=(l+1)/m,\qquad 0\le l<r .
\]
For \(s\le r\) distinct exceptional exponents
\(\alpha_1,\ldots,\alpha_s\) of the same sign and differing by
integers, we may choose one compact loop per row \(l=0,\ldots,s-1\)
so that the resulting square matrix is nonsingular. The same loop
in a row is used for all its columns.

First a loop with nonzero integral exists for the smallest exponent
in each row. For \(\alpha\notin\mathbb Z\), otherwise the
[meromorphic primitive argument](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#a-local-test-with-two-contact-orders)
would give a rational \(D\) with
\[
            D'+\alpha \frac{(1+z^m)'}{1+z^m}D=z^l .
\]
There are no finite poles, and \(D\) vanishes at all \(m\) roots,
so its degree is at least \(m\). Since \(m\alpha\) is nonintegral,
the left side has degree at least \(m-1>l\). For a negative
integer exponent \(-p\), use the circle about a root lifted after
\(e\) turns. In the coordinate \(g=1+z^m\) the differential is a
nonzero multiple of \(g^{-p}(1-g)^{\lambda_l-1}dg\) and has
nonzero residue.

Integration of \(d(z^{l+1}v^{j+e})\) now gives
\[
       I_l(\alpha+1)=\frac{\alpha+1}{\alpha+1+\lambda_l}
                                 I_l(\alpha).
\]
In stepping to the other columns the numerator and denominator
are nonzero since we stay on one side of zero and
\(0<\lambda_l<1/e\). Up to a nonzero row factor, the entries
are consequently the following real integrals, by the same
recurrence (integration by parts).
\[
 \begin{array}{ll}
 \displaystyle\int_0^1 x^{\lambda_l}(1-x)^\alpha\,\frac{dx}{x},
       &\alpha>0,\\[6pt]
 \displaystyle\int_0^1 ((1-x)/x)^{\lambda_l}x^{-\alpha}
                             \,\frac{dx}{x(1-x)}, &\alpha<0 .
 \end{array}                                                     \tag{5}
\]
The second integral converges since \(-\alpha\ge1/e>\lambda_l\).

In either case the determinant is the integral over
\(0<x_1<\cdots<x_s<1\) of the product of the two evaluation
determinants, one for each family of powers, against the product
measure in (5). Expand both determinants and permute variables
to see this identity, with absolute integrability by (5).
Each determinant has constant strict sign there. Indeed distinct
real powers evaluated on strictly ordered positive arguments
are independent by dividing by the smallest power and applying
Rolle's theorem inductively. The arguments of each family vary
strictly monotonically with \(x\). This proves nonsingularity even
for arbitrary gaps between the exponents.

### Two contacts per cycle

For each cycle choose two points \(b_0\) on its disk such that
evaluation at the pair is injective on each \(W_j\). This is
possible since \(\dim W_j\le2\), failure for each nonzero space
is a proper analytic condition on the pair, and there are only
countably many indices. Use Baire's theorem and keep all the
\(b\)-values distinct across cycles.

At each point choose a local coordinate \(z_*\) with
\[
 b=b_0+\epsilon h(z_*),\qquad h(0)=0,\qquad
                         h'(z_*)=1+z_*+\cdots+z_*^{r-1}.
\]
The common nonzero \(\epsilon\) will be chosen below. Require
\(f(b)-\delta(b)=z_*^m+O(z_*^{m+r})\). These jets cost
\(m+r\) coefficients per point by polynomial interpolation.
Taking the exact \(m\)-th root as new variable \(\xi\), we have
\(f-\delta=\xi^m\) and
\[
                 b=b_0+\epsilon h(\xi)+O(\xi^{r+1}).
\]
The coefficients of \(b'(\xi)\) through order \(r-1\) are fixed.
Use \(\xi=t^{1/m}z,\ w=t^{1/e}v\). The model loops are now exact
lifts on a sector in the level, and escape since \(e>1\).

Pick a cycle on which at least one \(h_i(u)\) has an exceptional
term. On this cycle denote the first indices by \(j_i\), omitting
terms without exceptional indices. Minimize \(i+j_i/e\), with
minimum \(\mu\) attained on a set \(I\). The \(j_i\) for \(i\in I\)
are distinct. Hence those \(h_i\) are independent modulo constants,
by the first exceptional coefficient in any purported dependence.
Thus \(s=|I|\le r\). The exponents \(\alpha_i=j_i/e\) differ
by integers and have one sign, since \(u\) is either polar or bounded
on the cycle.

Write \(c_i\in W_{j_i}\) for the corresponding first coefficients.
On each of the model loops the coefficient at
\(t^{\mu+(l+1)/m}\), \(0\le l<s\), is
\[
          \sum_{i\in I} I_l(\alpha_i)
                          [\xi^l]\big(c_i(b(\xi)) b'(\xi)\big).   \tag{6}
\]
Indeed regular invariant terms integrate to zero on the disk.
All later exceptional indices and all nontied minima are separated
from \(\mu\) by at least \(1/e\), whereas \(r/m<1/e\).
The expansions converge uniformly on the fixed compact loops
for small \(t\), as in the local period test. A different loop
may be used to read each indicated coefficient.

For each tuple of indices use the nonsingular model matrix just
constructed at both points. Regard all \(2s\) expressions (6) as
a linear map on \(\bigoplus_{i\in I}W_{j_i}\). Divide by
\(\epsilon\) and let \(\epsilon\to0\) in the prescribed jets.
At either point the map becomes
\[
                      \left(\sum_i I_l(\alpha_i)c_i(b_0)\right)_l
\]
since every required coefficient of \(h'\) is one. Together the
two limits are injective by the evaluation choice. The divided
entries are polynomials in \(\epsilon\), so only finitely many
values need be avoided for this tuple. Avoid them for all countably
many tuples on the finitely many cycles at once. This choice
precedes the choice of \(u\) and of the weights. At least one
coefficient (6) is nonzero, proving the theorem.

## Normalized pencils and the cost of a relation

**Corollary PlaneNormalizedCoordinateRank.**
For \(N>1\) fix the initial frame of
[PlaneGraphPencil](PLANE_FINITE_ORBIT_MONODROMY.md#choice-of-graph-and-pencil).
For each \(r\ge1\) there is one shear of degree \(O_F(r)\) with
\(\rho(P)>r\), all fibres smooth irreducible, no nonzero finite
monodromy orbit on rational affine cohomology in degree one, and
no geometric generic puncture relation. Every combination from
PlaneCoordinateRankContacts fails some selected boundary test.
We no longer require a common degeneration.

Choose \(k\) a sufficiently large multiple of \(N!\) above the
interpolation bound, still \(O_F(r)\), and fix the leading term
\(-Tb^k\) with \(T\) large as in PlaneGraphPencil. Use the contact
theorem with that leading term. To transfer its conclusion let
\(V_d\) be the space of source polynomials of degree at most \(d\).
For fixed \(d\ge1\) and \(L\ge0\), work in the projective space of
nonzero tuples
\[
             (G_0,\ldots,G_L)\in (V_d/\mathbb C)^{L+1}
\]
up to common scaling. The tuples of rank at most \(r\) in one
coordinate algebra form a closed subset. Use rank minors, the
equations
\[
      J(G_i,-)^{d+1}x=J(G_i,-)^{d+1}y=0,\qquad J(G_i,G_j)=0
\]
for all pairs, and the [plane triangularization proof](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#keeping-all-coordinate-weights-after-perturbation).
Indeed a nonconstant member is a polynomial in a coordinate \(u\),
and commuting with it forces every other member to be independent
of a complementary coordinate.

On this tuple space evaluate the linear functionals
\(\sum_i t^i\int_\gamma G_i\,dB\) at ordinary shifted graphs.
They are well defined modulo constants. On the contact pencil
their common kernel misses the closed subset by the nonzero germs,
even after discarding the finitely many shifts outside the ordinary
graph open. Take finitely many evaluations spanning the same space
of functionals. Matrices whose kernels meet the subset form a
closed algebraic set by projective projection. A polynomial
vanishing on those matrices and nonzero on this matrix continues
holomorphically on transporting the loops. In detail the
coefficient space with all chosen shifts ordinary is a connected
Zariski open. Locally one lifts fixed compact projected loops off
\(\Delta\), so the entries continue along paths there. A nonzero
germ cannot continue to a zero germ. Thus success for \(d,L\)
contains a dense Euclidean open, exactly as for
[PlaneNormalizedShearTests](PLANE_SIMULTANEOUS_SHEAR_PERIODS.md#retaining-the-plane-monodromy-and-testing-the-degree-bounds).

Intersect over the countably many \(d,L\) by Baire inside the
nonempty open of good pencils in PlaneGraphPencil. Apply
[PlaneGraphFiniteOrbits and PlaneGeometricUnits](PLANE_FINITE_ORBIT_MONODROMY.md#the-finite-orbits-and-the-unit-group).
Each indicated combination has a nonzero period on some level and
hence no polynomial primitive. The
[finite vertical test](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-finite-test-for-the-polynomial-jacobian-equation)
applies to that polynomial weight. This proves the corollary.

### A bound in the other direction

**Proposition PlaneCoordinateRankUpper.**
In any polynomial frame \(u,v\) with \(a=\deg_v P\ge1\) there is
a relation (1) in this \(u\) with at most \(a\) independent weights
and level polynomials of degree at most \(a-1\).
Consequently \(\rho(P)\le n-1\) for \(n=\deg P\ge2\).

Put \(b=\deg_u P\), \(s=a-1\), and take \(d\) large. The weights
\[
                    P^i u^j,\qquad 0\le i\le s,\quad 1\le j\le d
\]
are linearly independent by their successive \(v\)-degrees over
\(\mathbb C(u)\). Their span has dimension \(ad\) and lies in the
rectangle \(\deg_u\le M=d+bs,\ \deg_v\le K=as\).
Apply \(J(P,-)\) to the rectangle of bounds \(M-b+1,K-a+1\).
The result lies in the first rectangle by differentiation and the
constant Jacobian of the frame. The kernel has dimension at most
\(K-a+2\) by restriction to \(u=c\) with \(P(c,v)\) nonconstant.
Indeed at a transverse point a first integral is locally a function
of \(P\), so a zero restriction implies vanishing on an open set.
The image therefore has codimension at most
\[
     (M+1)(K+1)-(M-b+1)(K-a+2)
                    =(a-1)d+O_{a,b}(1).
\]
For \(d\) large there is a nonzero intersection with the weight
span. The coefficients in \(u\) have zero constant terms, as
required. For the last bound choose the \(v\)-direction at a zero
of the top homogeneous form of \(P\). Then \(a\le n-1\) and
\(a>0\), since a univariate submersion in a linear coordinate
has degree one.

## The remaining estimate

**Corollary PlaneSublinearRankReduction.**
Complex plane inversion is equivalent to an affirmative answer to
the following question, also if one restricts to pencils with the
two monodromy and puncture conclusions of PlaneNormalizedCoordinateRank.

**Open question PlaneSublinearCoordinateRank.**
For polynomial submersions \(P\) of the complex affine plane with
all fibres irreducible and \(1\in J(P,R)\), is
\(\rho(P)=o(\deg P)\) uniformly as the degree tends to infinity?
Explicitly, for each \(\epsilon>0\) must \(\rho(P)\le\epsilon\deg P\)
hold above some degree depending only on \(\epsilon\)?

Under inversion every such \(P\) is a coordinate. Conversely a
counterexample has \(N>1\) by the coprime pullback argument in
PlaneCoordinateShearPeriod. Use the fixed initial frame and take
the sequence of PlaneNormalizedCoordinateRank. We can choose the
shear degrees \(k\) tending to infinity with \(k\le C_F r\), so
eventually \(n=\deg P=k\deg B\). Then
\[
                   \frac{\rho(P)}n>\frac1{C_F\deg B}.
\]
Thus any uniform sublinear estimate suffices. The rectangle bound
alone is linear and leaves this question open. In particular we
have not forced a nonzero period for the constant weight. On every
one of the shears that form is still \(dB\).
