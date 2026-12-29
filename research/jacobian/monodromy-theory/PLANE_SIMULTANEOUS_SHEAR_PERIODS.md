# Which time periods vanish under every target shear?

Work over \(\mathbb C\). Write \(R=\mathbb C[x,y]\), take a dominant
polynomial map \(F=(A,B)\) of geometric degree \(N\) from the affine
plane to itself, and put
\[
  S=\mathbb C[A,B],\qquad D=J(A,B),\qquad P_f=A-f(B).
\]
Choose a reduced target curve \(\Delta(a,b)=0\), monic of positive
degree in \(a\), off which \(F\) is finite étale. Such a curve exists
after a general linear target change. Clear the denominators of monic
equations of \(x,y,1/D\) over the target field, enlarge by a line if
necessary and choose the direction. On ordinary smooth levels
\(P_f=t\) consider the time differential and its polynomial weights
\[
        dP_f\wedge\omega_f=dx\wedge dy,\qquad
                  G\omega_f=(G/D)\,dB \quad(D\ne0).
\]
Here \(G\) is fixed on the **source** as \(f\) and \(t\) vary.

The common kernel of the periods is exactly \(DS\). Cubic and lower
shears suffice. At each source degree cutoff \(d\) a single pencil of
degree \(O_F(d+1)\) suffices, using multiple levels. On one ordinary
level the corresponding scale is quadratic. Both orders are necessary
for a plane Keller counterexample.

For \(D=1\) the high-degree single-pencil and single-level tests
can be made on pencils with no geometric puncture relations.
The plane itself gives a further restriction. If
\(N>1\), every nonconstant member of \(S\) of source degree \(n\)
satisfies \(n(n-2)\ge N\). In particular one shear detects all
nonconstant quadratic and linear weights simultaneously.
A separate choice of one shear detects \(p(u)\) for every polynomial
source coordinate \(u\) and every nonconstant polynomial \(p\),
without any degree cutoff. The constant time weight survives.
Indeed \(dB\) is exact for **every** shear, and
changing target coordinates repeatedly still supplies a global
primitive. We obtain no contradiction at that weight.

For comparison, [Bonnet, Definitions 1.3–1.4 and Theorem 1.5](https://arxiv.org/pdf/math/0602223)
gives relative exactness for a primitive quasi-fibered map. This covers
a single plane submersion with all fibres connected and nonempty. The
question here is the intersection as the polynomial changes. The
[separated period calculation](PLANE_PERIODS_UNDER_SUBSTITUTION.md#a-local-period-that-forces-rational-descent)
uses a particular quadratic degeneration. Here one can choose the
order of contact to separate a Laurent coefficient, including a polar
one, without separation of the density.

## A local test with two contact orders

Over a small bidisk at an ordinary point of \(\Delta\), write the
branch \(a=\delta(b)\). Off the branch the covering splits into cycles
of lengths \(e\), each with coordinates
\[
               w^e=a-\delta(b),\qquad b.
\]
Indeed the complement of the branch in this bidisk has cyclic
fundamental group. On one such piece write
\[
             h=G/D=\sum_{j\ge j_*} c_j(b)w^j.
\]
These are convergent Laurent expansions with holomorphic coefficients
and a finite polar part. In fact there is a fixed polynomial
\(H(a,b)\ne0\) vanishing only on \(\Delta\) such that
\(Hx,Hy,H/D\) are integral over the target ring. One can use a power
of \(\Delta\) by finiteness on its complement. The scaled functions
are locally bounded by the monic root bound, hence extend holomorphically
across \(w=0\). Divide by \(H^{\deg G+1}\) for nonzero \(G\).

Call an index exceptional if \(j<0\) or \(e\nmid j\). Suppose the
first exceptional index with \(c_j\) not identically zero satisfies
\(c_j(b_0)\ne0\). Take a graph with
\[
             f(b)-\delta(b)=(b-b_0)^m+O((b-b_0)^{m+1}),
             \qquad m\ge2.
\]
On \(a=f(b)+t\), substitute \(b=b_0+t^{1/m}u,\ w=t^{1/e}v\).
On compact lifted loops off the roots of \(1+u^m\) the equation
tends to \(v^e=1+u^m\). A continued loop is closed since the covering
over its projection deforms through simple roots. Terms before \(j\)
are holomorphic functions of \(b\) on the small disk after substitution
and integrate to zero. The first possible contribution is
\[
          t^{j/e+1/m}\left(c_j(b_0)\int v^j\,du+o(1)\right).       \tag{1}
\]
Uniform convergence on the loop follows by fixing a sector for \(t\),
using the nonzero roots there and the convergent Laurent expansion.
Equivalently use a common power parameter.

Put \(\alpha=j/e\). For nonintegral \(\alpha\) take \(m\) with
\(m\alpha\notin\mathbb Z\), possible with 2 or 3. Then some loop has
nonzero integral. Otherwise path integration, including meromorphic
extension by Laurent integration at the omitted points, gives a
meromorphic primitive on the smooth complete curve.
The cover is connected by the simple roots of \(g=1+u^m\). Averaging
the primitive in the character of \(v^j\) gives \(v^j R_0(u)\) with
\(R_0\) rational, since the quotient descends to the sphere. Thus
\[
                  R_0'+\alpha (g'/g)R_0=1.
\]
Away from the roots there is no finite pole. At a root the leading
coefficient for order \(l\) is multiplied by \(l+\alpha\ne0\), so
\(R_0\) vanishes simply. Its polynomial degree \(n\) is at least \(m\),
and at infinity \(n+m\alpha\ne0\), impossible.

For \(\alpha=-p\) a negative integer any \(m\ge2\) works. A small
circle about a root of \(g\), traversed \(e\) times to lift it, has
nonzero integral. In the coordinate \(g\), the differential downstairs
is a nonzero constant times \(g^{-p}(1-g)^{1/m-1}dg\), with nonzero
residue. Thus (1) detects even a single-valued pole. The choice of
order in the fractional case matters. For \(m=2,\alpha=-3/2\) one has
\(du/(1+u^2)^{3/2}=d(u/\sqrt{1+u^2})\).

For a Keller pair every nonzero local period obtained this way
escapes the affine source. A bounded subsequence over the shrinking
target disk would accumulate at an affine inverse, where a local
biholomorphism gives a whole single sheet extending across the branch.
That sheet has no exceptional index.

## The common kernel

**Theorem PlaneShearKernel.**
The following three spaces of polynomial weights coincide.

1. \(DS\).
2. The weights for which \(J(P_f,Q_f)=G\) has a polynomial solution
   for every polynomial \(f\).
3. The weights for which all periods of \(G\omega_f\) vanish on general
   smooth levels for each \(\deg f\le3\).

For the first implication integrate the target polynomial
\(G/D=K(A,B)\) as \(K(P_f+f(B),B)\) in \(B\) holding \(P_f\) fixed.
The second is restriction. For the third, at any ordinary branch
point the Taylor polynomial through order \(m\), adjusted in degree
\(m\), supplies the contact in (1). Thus no exceptional coefficient
exists on any piece, since one could move to a point where its first
coefficient is nonzero. Any nonzero germ found by (1) persists on
nearby ordinary levels. A polynomial has just finitely many critical
values, since its differential vanishes along each component of the
critical set.

All meridians now preserve the value germ of \(h\) on **every**
sheet. Such meridians and their conjugates generate the complement
group by filling loops with disks transverse to the smooth locus and
avoiding the finitely many exceptional points. The covering is
connected, being an open subset of the source plane. Hence \(h\)
equals its normalized field trace, a rational function on the target.
It has no divisor poles, by the expansions and regularity off
\(\Delta\), so it is polynomial. This proves the theorem.

In particular simultaneous **unweighted** exactness characterizes
constant nonzero Jacobian in this class, since \(1=DK(A,B)\) forces
\(D\) to be a unit of the plane. The direction condition matters.
For \(A=x,B=y^2\), the bad line \(b=0\) is vertical for the projection
to \(b\). Every \(x-f(y^2)\) has time form \(dy\).

An escaping example is \(A=x,B=x^p y\), \(p\ge2\), and \(f(b)=b^m\),
\(m\ge2\). The derivative in \(x\) on \(x=0\) is one, and off this
line the target map is étale. On nonzero levels the time form is
\(db/(t+b^m)^p\), so the residue above gives a period of order
\(1/m-p\). The zero level is reducible. This illustrates the local
test without invoking a theorem requiring all levels irreducible.

## One pencil for all weights through a given degree

Write \(V_d=R_{\le d}\) for the total degree filtration and
\(K_d=V_d\cap DS\). A period germ here uses a loop on a general
level transported as \(t\) varies. Linear combinations of weights
use **constant** coefficients.

**Theorem PlaneShearPencil.**
For every \(d\ge0\), one can take a polynomial \(f\) of degree
\(O_F(d+1)\) such that the common kernel in \(V_d\) of all period
germs for \(P_f\) is \(K_d\). The constants may depend on the fixed
target frame and \(\Delta\). One may instead use \(O_F(d+1)\)
pencils of degree at most three. In either construction the detecting
loops can all be taken near \(t=0\). For the single pencil, any
sufficiently large degree above the interpolation bound works with
arbitrary prescribed nonzero leading coefficient.

### A bound on bad evaluation points

Fix one small graph disk on each irreducible component \(\Delta_i\)
away from crossings and critical points of the projection to \(b\).
Use all cycles on each disk. It suffices to find an exceptional
coefficient on one of these disks. Indeed meridians at other ordinary
points on the same component are conjugate by transport on its
connected smooth open part. The trace argument also needs only one
disk per component to rule out divisor poles.

On any cycle with a first exceptional coefficient \(c_j\) for the
given \(G\), this coefficient has at most \(C_F(d+1)\) distinct zeros
on the disk. We prove uniformity in \(G\), including when earlier
coefficients cancel identically. Put
\[
                         U=H^{d+1}G/D.
\]
It is a polynomial of degree at most \(d+1\) in \(H,Hx,Hy,H/D\),
integral over the target. For a nonzero weight take the product of
all conjugate sheet values \(U_i\) if \(j<0\). For \(j\ge0\) take
instead the product of all ordered differences \(U_i-U_l\) that
are not identically zero as algebraic functions. In either case
the product \(T\) is a nonzero target polynomial by Galois invariance,
integrality and normality. Its degree is \(O_F(d+1)\). Indeed the
fixed monic equations bound all conjugates of the generators by
\(C(1+|a|+|b|)^M\) with \(M\) fixed. The product has at most \(N^2\)
factors. The growth exponent bounds the degree by restriction to
general lines.

Pass locally to \((a-\delta(b))^{1/N!}\). All factors have holomorphic
series. For \(j<0\) the leading coefficient of the selected sheet
is \(c_j\) times a unit. Otherwise compare that sheet with the next
one in its cycle. The earlier multiples of \(e\) cancel, and the
coefficient acquires the nonzero factor \(1-\exp(2\pi i j/e)\).
In both cases the power of \(H\) contributes just its fixed order
and a unit. Here leading orders are taken **over the disk**, before
evaluation. The product of the leading coefficients equals, up to a
unit, the restriction of \(T/\Delta_i^\nu\) where \(\nu\) is the
multiplicity of \(\Delta_i\) in \(T\). This restriction is nonzero
as a germ, and contains every zero of \(c_j\). Bézout bounds their
number by \(\deg\Delta_i\deg T\), as claimed.

### The interpolation

Choose more than \(C_F(d+1)\) distinct evaluation points per disk
for each of the two orders 2 and 3, with all \(b\)-coordinates
distinct. Impose the contact jets of (1). Polynomial interpolation
modulo the pairwise coprime powers \((b-b_i)^{m_i+1}\) costs only
\(O_F(d+1)\) coefficients. The product of these powers times a
polynomial allows the asserted choice of leading term. Alternatively
take each jet as a separate polynomial of degree at most three.

For any \(G\notin K_d\) in \(V_d\), some cycle on one of the disks has
an exceptional coefficient. Choose the order as in (1). At least
one prescribed point for this order has nonzero first coefficient.
Its loop gives the required nonzero germ. This also proves the same
kernel assertion for polynomial Jacobian equations by PlaneShearKernel.

## One ordinary level

**Theorem PlaneShearLevel.**
Let \(V\subset R\) be finite dimensional, \(M=\dim V/(V\cap DS)\).
For any sufficiently large \(k>3M\) with fixed nonzero leading
coefficient there is a graph \(a=f(b)\) of degree \(k\) on which
the period kernel in \(V\) is exactly \(V\cap DS\). Here we integrate
on the inverse image off \(\Delta\). The graph may be taken transverse,
and the level smooth. For \(V_d\), degree \(O_F((d+1)^2)\) suffices.

The distinction from the preceding theorem is that the **same value**
of \(t\) must work for all linear combinations. We give the determinant
argument since taking the first nonzero term separately for each
weight would not justify this.

Order the cycles on the finitely many disks above. Starting with \(V\),
on the first cycle take the least exceptional index \(j\) for which
the coefficient map is nonzero. Pass to its kernel and repeat until
no exceptional coefficients remain there. Continue on the next cycle.
There is a common lower Laurent bound from a basis. Each step drops
dimension and the final space is \(V\cap DS\) by the descent proof.
Choose columns lifting a basis of each successive quotient. Within a
cycle the indices strictly increase. For a step of dimension drop \(l\)
choose \(l\) points of that disk at which the coefficient functions
of its columns give an invertible evaluation matrix. This is possible
because evaluations span the dual of the image even after deleting
finitely many points. Use distinct \(b_i\) throughout.

For each of these \(M\) rows take an order \(m_i=2\) or 3 appropriate
to its assigned index by (1), and a loop detecting that index. Impose
contact through degree \(m_i-1\) at each point. With \(k>\sum m_i\)
there is room, even with fixed leading term, to add a multiple of
\(\prod(b-b_i)^{m_i}\) and make all order \(m_i\) coefficients
\(\kappa_i\) nonzero. Starting from this graph \(f_*\) use
\[
         f_s=f_*+s^L\Phi,\qquad \Phi(b_i)=\lambda_i>0,\quad
              \deg\Phi< M,\qquad L=6N!.
\]
If \(M=0\) no construction is needed. Lift the loops using
\(b-b_i=s^{L/m_i}(\lambda_i/\kappa_i)^{1/m_i}u\) and
\(w=s^{L/e}\lambda_i^{1/e}v\). The same compact convergence as in
(1) applies, including the higher terms of \(\Phi\).

The period matrix is block triangular by cycle. Columns assigned to
later cycles are holomorphic functions of \(a,b\) on this whole
local piece, so integrate to zero on its loops. In a diagonal block
factor \(s^{L/m_i}\) from row \(i\) and \(s^{Lj/e}\) from a column
assigned index \(j\). The limiting entry for this column is
\[
 \kappa_i^{-1/m_i}\lambda_i^{1/m_i+j/e}\,
                  c_j(b_i)\int_{\gamma_i} v^j\,du .
\]
In its determinant, assigning each row to its own index gives a
monomial in the independent fractional powers of the \(\lambda_i\).
Only permutations within equal indices give this monomial. Its
coefficient is the product of the invertible evaluation determinants
and nonzero row factors, up to sign. Thus all diagonal blocks are
invertible for a common choice of positive \(\lambda_i\) and then
for sufficiently small positive \(s\). The use of a different
perturbation value at each point prevents cancellation between indices.

The determinant stays nonzero under small changes of coefficients,
by lifting the fixed projected compact loops off \(\Delta\). For
\(k\) above the root growth exponent of \(\Delta\), the intersection
polynomial has constant degree and leading coefficient. A general
constant shift avoids singularities of \(\Delta\), tangencies and
critical values of \(P_f\). Indeed the restriction of \(a-f(b)\)
to each normalized branch is nonconstant by the degree choice and
has only finitely many critical values. This proves the assertion.

## Retaining the plane monodromy and testing the degree bounds

**Corollary PlaneNormalizedShearTests.**
Let \(D=1,\ N>1\), and first choose \(A,B,\Delta\) as in
[PlaneGraphPencil](PLANE_FINITE_ORBIT_MONODROMY.md#choice-of-graph-and-pencil).
For each \(d\) one can achieve the single pencil and single level
conclusions above, respectively, with all levels smooth irreducible,
no nonzero finite orbit on ordinary rational affine cohomology in
degree one and no puncture relation on the geometric generic fibre.
For each \(G\in V_d\setminus S\) at least one selected boundary
test fails for \(G\omega_f\). The orders of growth in \(d\) are
optimal up to constants depending on \(F\), even allowing several
pencils and charging the sum of their degrees with a minimum of one
per pencil.

To see compatibility, take sufficiently large multiples \(k\) of
\(N!\) above the respective bounds and fix the leading term \(-Tb^k\)
for sufficiently large \(T\). The contact construction gives a
nonzero determinant on finitely many loops. For the pencil assertion,
use finitely many possibly different small shifts \(t_i\). Indeed
all the small-level loop evaluations span the dual of \(V_d/K_d\)
by their common kernel, and we may avoid finitely many bad shifts.
For the single level take \(t_i=0\) after the perturbation above.

The set of coefficients for which all these shifted graphs belong
to the ordinary graph open \(V^o\) of PlaneGraphPencil is a connected
Zariski open, being a finite intersection of translates. Include
avoidance of the finite exceptional set there when choosing the
shifts or perturbation. On this open the determinant continues
holomorphically along paths, using the local topological trivializations
off \(\Delta\). Locally one can keep the projected loops fixed and
lift them holomorphically. A nonzero germ cannot continue to a zero
germ, so every nonempty Euclidean open there contains some choice
with full rank. The proof of PlaneGraphPencil gives such an open of
good pencils by the uniform transitive disks and the general
constant-term line. Thus we can retain the rank. We do not require
the special contacts to persist after perturbation.

Apply [PlaneGraphFiniteOrbits and PlaneGeometricUnits](PLANE_FINITE_ORBIT_MONODROMY.md#the-finite-orbits-and-the-unit-group).
Each detected class on the actual affine level has infinite orbit
also over \(\mathbb C\). A finite orbit would give invariance under
a finite-index subgroup and its invariant subspace is defined over
\(\mathbb Q\) by the rational monodromy matrices. The nonzero period
rules out a polynomial solution. Apply the
[finite vertical test](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-finite-test-for-the-polynomial-jacobian-equation)
to obtain a nonexact selected fractional coefficient or a nonzero
selected extra-edge residue. This last assertion need not identify
the original contact loop with a selected cycle.

### Why bounded lists cannot work in all degrees

Take \(z=x\) or \(y\) outside \(\mathbb C(A,B)\) and
\(a_0=\max(\deg A,\deg B)\). The weights
\[
          z A^i B^j,\qquad i+j\le\lfloor(d-1)/a_0\rfloor
\]
are independent modulo \(S\). Thus the dimension to detect is at
least a positive constant times \(d^2\) for large \(d\).

On one ordinary graph of degree \(k\) not contained in \(\Delta\)
there are \(O_F(k+1)\)
intersections with \(\Delta\). Off them we have an \(N\)-sheeted
cover of the punctured line, so its first Betti number is
\(O_F(k+1)\) by Euler characteristic. Filling points can only
decrease this bound. This proves the quadratic lower bound, also
for a list of ordinary graphs by adding the bounds. Even if one
includes graphs contained in \(\Delta\), there are only finitely
many such graphs, each with fixed finite first Betti number.

For a whole pencil put \(n=\deg P_f\le a_0\max(1,k)\).
The weights \(J(P_f,V_{d-n})\) lie in \(V_d\) and give zero
periods identically. Their codimension in \(V_d\) is at most
\((n+1)(d+1)\), with \(V_j=0\) for \(j<0\). Indeed dropping the
top \(n\) degrees costs at most \(n(d+1)\) dimensions. The kernel
of \(J(P_f,-)\) in \(V_{d-n}\) has dimension at most \(d+1\)
by restriction to a line where \(P_f\) varies. Restriction is
injective on this kernel since at a transverse point a first
integral depends locally only on \(P_f\). Sum codimensions for
any list to obtain the linear lower bound. In fact for **every
fixed finite list** there are arbitrarily high degree weights
outside \(S\) admitting polynomial primitives on all its pencils.

### Ambient polynomial one-forms

There is a plane interpretation independent of the choice of a
time form representative. Take the linear-degree pencil above and
\(\beta=U\,dx+V\,dy\) with coefficient degrees at most \(d+1\).
All its transported periods are locally constant if and only if
\[
                    \beta=dR_0+K(A,B)\,dB                         \tag{2}
\]
with polynomial \(R_0,K\). Indeed differentiate the periods using
the local flow of \(X\) with \(X(A)=1,\ X(B)=0\), a polynomial
field by \(D=1\). Cartan's formula modulo an exact differential
gives periods of \((V_x-U_y)dB\). Thus \(V_x-U_y\in S\).
Integrate this polynomial in \(A\) to obtain \(K\). The remaining
closed polynomial form is exact on the affine plane by termwise
integration. Conversely (2) has zero periods on every graph.
In particular \(x\,dy\) always has the decomposition (2). Replacing
the unweighted time test by its area primitive cannot supply the
missing period.

## How small can a polynomial in the outputs be?

**Theorem PlaneTargetDegreeFloor.**
For a complex plane Keller pair of degree \(N>1\), every nonconstant
\(P\in S\) of source degree \(n\) satisfies
\[
                            N\le n(n-2).                         \tag{3}
\]
This bound concerns the entire target algebra, including functions
which are not coordinates in it.

Take a member \(P=h(A,B)\) of least positive source degree \(n\).
Every \(h-c\) is irreducible and reduced, since otherwise a proper
factor pulls back to a polynomial of strictly smaller positive
degree. Every \(P-c\) is reduced. In fact each of its components
dominates the target curve by quasi-finiteness and étaleness
preserves smoothness above the ordinary points.

The general levels of both \(h\) and \(P\) are smooth connected.
Here are details on connectedness for a polynomial with all levels
reduced. If the function field of the line has a nontrivial finite
relative algebraic extension in the plane field, normalize the
line in that extension. The lift from the plane is regular by
integrality and normality. On a general source line the induced
map to the smooth completed curve is nonconstant and extends over
infinity. Thus the completion is rational by Riemann–Hurwitz and
has only one missing point since that point set pulls back only
to infinity. The original polynomial then factors through a
univariate polynomial of degree greater than one. A finite critical
point gives a nonreduced level, impossible. Relative algebraic
closure in characteristic zero gives geometric generic integrality
by linear disjointness with finite Galois extensions. Reducibility
of plane curves of fixed degree is closed by projectivizing the
multiplication maps, so general levels are integral as well.

Let \(Y=\{h=c\}\) and \(X=\{P=c\}\) for general \(c\). On the
smooth completions the map \(X\to Y\) has degree \(N\) since
\(Y\) meets the finite étale locus. If \(\chi(Y)<0\), then
\[
                -n(n-2)\le\chi(X)\le N\chi(Y)\le-N.
\]
The left inequality uses genus at most \((n-1)(n-2)/2\) and at
most \(n\) punctures on a plane curve of degree \(n\). For the
middle inequality delete from \(Y\) the finitely many values
where the cover is incomplete. Restoring each adds at most \(N\)
points to \(X\).

### Excluding two ends on the target

If \(\chi(Y)=0\), the general target curve is a sphere with two
punctures. These punctures must split over \(\mathbb C(h)\).
For comparison [Vistoli, Theorem 1](https://arxiv.org/pdf/math/9904035)
gives a stronger gcd statement for primitive complex plane
polynomials on the minimal normal compactification. We give the
parity argument needed here.

Resolve the pencil of \(h\) by point blowups over infinity in the
projective plane. Blowing up a base point decreases the intersection
number of two general moving members by the square of the common
multiplicity, so this terminates. The boundary components form an
integral basis of the Picard group. Initially the line does, and
at each blowup strict transforms together with the exceptional
class give the same lattice as total transforms together with that
class. The general fibre class \(C\) has \(C^2=0\) and
\(K\cdot C=-2\) by adjunction, with \(K\) the surface canonical
class. If the two punctures were conjugate, one boundary component
would have degree two over the base, all others degree zero. Then
\(C\) pairs evenly with the basis. The intersection form is
unimodular, so \(C=2L\) with \(L\) integral. This gives
\(L^2=0,\ K\cdot L=-1\), impossible since \(L^2+K\cdot L\) is even
in the basis of the line and total exceptional classes, where the
form is diagonal with entries \(1,-1,\ldots,-1\) and
\(K=-3H+\sum E_i\).

The two rational punctures on the generic genus-zero curve give a
nonconstant unit by taking a function with divisor their difference.
But its affine ring is the localization of \(\mathbb C[a,b]\) at
nonzero polynomials in \(h\). Unique factorization and irreducibility
of every \(h-c\) leave only \(\mathbb C(h)^\times\) as units. This
is the forbidden puncture relation for this case.

### One end on the target

The remaining possibility is \(Y\simeq\mathbb A^1\). The relative
form from \(dh\wedge\eta=da\wedge db\) is regular and nowhere zero
on \(Y\), hence a constant multiple of the differential of its
coordinate. Normalize \(D=1\) by constant rescaling. Its pullback,
the time form on \(X\), has a primitive of degree \(N\).

Choose general linear source coordinates so \(P\) is monic up to
scale in \(y\) of degree \(n\), keeping the area normalization.
Let \(g,r\) be the genus and number of ends of \(X\). The projection
\(x\) has pole orders \(q_i>0\) there summing to \(n\), and
\(\operatorname{ord}_i y\ge-q_i\) by the monic root bound at infinity.
Write \(v_i=\operatorname{ord}_i P_y\ge-(n-1)q_i\). The affine
zeros of \(P_y\) count the affine ramification of \(x\) since
\(-dx/P_y\) is nowhere zero there. This ramification is
\(2g-2+n+r\) by Riemann–Hurwitz after removing the contributions
\(n-r\) at the poles. Hence \(\sum v_i=-(2g-2+n+r)\).

For \(n=1\) the affine source curve is a line and its étale map
to \(Y\) has degree one. Otherwise, differentiating each pole of
the primitive gives
\[
 N=\sum_i\max(0,q_i+v_i)
   \le \sum_i((n-1)q_i+v_i)=n(n-2)+2-2g-r .
\]
If \(2g+r<2\), the affine source curve is again a line, impossible.
This proves (3) for the minimum and hence for all members.

## One shear for every polynomial source coordinate

There is a way to remove the source degree cutoff in infinitely many
directions at once. The essential property of a plane coordinate is
that its individual levels are affine lines, each mapped properly
to the target. This controls the exceptional coefficients uniformly.

**Theorem PlaneCoordinateShearPeriod.**
Let \(D=1,\ N>1\). There exists a single \(f\) with all \(P_f\)-levels
smooth irreducible such that for **every** polynomial source coordinate
\(u\) and **every** nonconstant \(p\in\mathbb C[Z]\), the form
\(p(u)\,dB\) has a nonzero escaping period germ at \(t=0\). Thus
\[
           J(P_f,R)\cap\mathbb C[u]=\mathbb C
                 \qquad\text{for all such }u.                    \tag{4}
\]
The same \(f\) can be used in the linear-degree pencil test for any
one prescribed cutoff \(d\), by imposing extra contacts. We claim
no finite-orbit conclusion for this particular contact pencil.

First, \(S\cap\mathbb C[u]=\mathbb C\). Here is the argument from
[PlaneLineImageField](PLANE_BOUNDARY_SYMMETRY_AND_INTERMEDIATE_FIELDS.md#a-field-detected-by-the-family-of-lines).
A nonconstant polynomial in this intersection of least positive
\(u\)-degree cannot have degree greater than one. Subtract a critical
value. Any proper target factor would pull back to a polynomial in
\(u\) of smaller positive degree, by factorization in coordinates
\(u,v\). But an irreducible target difference pulls back reduced,
as in (3). Thus \(u\in S\) if the intersection is nontrivial. Then
\(S\) is stable under \(\partial_v\), since it is closed under the
Jacobian bracket and \(J(u,v)\) is a nonzero constant. Repeated
differentiation of a member depending on \(v\) gives a member linear
in \(v\) over \(\mathbb C[u]\). This would give \(N=1\).

It suffices now to consider the cycles with \(e>1\), one instance
of each on the graph disks of PlaneShearPencil. If \(p(u)\) were
invariant under all of these rotations it would be in the target
field by the meridian argument. A polynomial in that field belongs
to \(S\). Indeed coprime target polynomials pull back coprime since
their common zero set has finite inverse image. Thus at least one
such cycle acts nontrivially.

### Choosing the contact points before the coordinates

On a fixed cycle \(e>1\) every sequence with \(w\to0\) and \(b\)
tending to an interior point escapes the affine plane, by the local
inverse argument after (1). For **any** source coordinate \(u\)
with a pole there, its leading Laurent coefficient is nowhere zero
on the disk. Otherwise multiply \(u\) by the power of \(w\) clearing
the generic pole. A zero of the leading coefficient would persist
nearby for small nonzero \(w\), by Rouché on a small \(b\)-circle.
This gives an escaping sequence on \(u=0\) with bounded target
image. But on this affine line at least one target polynomial is
nonconstant by quasi-finiteness, hence proper. Consequently every
nonconstant \(p(u)\) for such \(u\) has a leading pole at any one
chosen point.

If a coordinate \(u\) is bounded on this cycle, choose a complementary
coordinate \(v\). Then \(v\) has a pole by escape. Every coordinate
having positive degree in \(v\) has **constant** leading coefficient
in that variable. Indeed on a general level of this coordinate the
function \(u\) is a nonconstant polynomial on a line. Each finite
\(u\)-value therefore has the same number of inverse images counted
with multiplicity, equal to the degree in \(v\) by taking a general
value of \(u\). A zero of the leading coefficient would lower that
count on the general level. Thus every such coordinate has a pole.
All bounded coordinates are affine functions of this one \(u\), since
a univariate polynomial coordinate must be linear.

The limit of the bounded \(u\) is a constant \(c\). In fact in a
target polynomial of positive \(v\)-degree its leading coefficient
as a polynomial in \(v\) must vanish at the limit, which is holomorphic
in \(b\). Shrink the disk so that \(u-c=w^l\) times a unit for
some \(l>0\). Take a local parameter \(z=(u-c)^{1/l}\) varying
holomorphically with \(b\). Write the rotation \(w\mapsto\zeta_e w\)
in this coordinate as
\[
                  \sigma_b(z)=\zeta_e z+\sum_{i\ge2} s_i(b)z^i,
                \qquad \zeta_e=\exp(2\pi i/e).
\]
If there is a first nonconstant \(s_i\), choose \(b_0\) with
\(s_i'(b_0)\ne0\). Otherwise any point works.

To check the choice put \(L(z)=p(c+z^l)-p(c)\) of order \(r>0\).
If \(L(\sigma_b(z))-L(z)\) is not identically zero, its leading
coefficient has order at most one at \(b_0\). When all \(s_i\)
are constant this is immediate. Otherwise all coefficients through
\(r+i-2\) are constant, and the next is a constant plus
\(r[z^r]L\,\zeta_e^{r-1}s_i(b)\). In particular that coefficient
cannot vanish identically. Returning to \(w\) multiplies the first
coefficient by a unit. The rotation difference multiplies the first
noninvariant coefficient in \(w\) by a nonzero scalar. Therefore
the first exceptional coefficient of the bounded \(p(u)\), if
present, has order \(a\le1\) at this **same** point for every \(p\).

### The common degeneration

Use separate \(b_0\)'s for the finitely many cycles by moving a
little if needed. Prescribe (1) at all these points with
\(m>2N\) coprime to \(N!\). For a pole use (1) directly. For a
bounded weight with first exceptional index \(j\), a zero of order
\(a\le1\) in its coefficient replaces the leading term by
\[
           \text{const}\ t^{j/e+(a+1)/m}\int u_0^a v_0^j\,du_0,
            \qquad v_0^e=1+u_0^m ,
\]
where \(u_0,v_0\) denote the scaled variables. The next index is
strictly later since \(a/m<1/e\). The rational primitive argument
now has right hand side \(u_0^a\). It still forces polynomial degree
at least \(m\), with left hand side of degree at least \(m-1>a\)
since \(mj/e\) is nonintegral. This proves nonvanishing. Extra
contacts for the bounded-degree test use disjoint points.

Finally, the jets allow a shear with all levels irreducible. Write
\(f=f_0+T W\) with \(f_0\) an interpolant and
\(W=R_1 h_1\), where \(R_1\) is the product of the required powers
\((b-b_i)^{m_i+1}\). Take \(h_1\) general of sufficiently large
degree. Every level of \(W\) has a simple preimage outside the finite
projection discriminant set \(I\) of \(\Delta\). At zero use the
simple roots of \(h_1\). Elsewhere one can ensure that there is at
most one multiple root and that it is double. Indeed outside the
zeros of \(R_1\), a triple root at some value imposes two derivative
conditions at one moving point. Two critical points with equal value
impose three conditions at two moving points. These counts follow
by interpolation of length at most four in \(h_1\), so both loci
have positive codimension. Take \(\deg W>|I|+2\) and above both
\(\deg f_0\) and the growth exponent of the roots of \(\Delta\).

Apply the inverse branch argument of
[PlaneShearedGonality](PLANE_TIME_POLES_AND_GONALITY.md#normalizing-a-hypothetical-counterexample)
to \(W(b)=-t/T+(a-f_0(b))/T\). On bounded \(-t/T\) use the good
simple preimage and compact generating loops of the vertical line
there, uniformly by a finite subcover. At large \(|t/T|\), the
leading monomial of \(W\) gives disjoint inverse disks at radius
comparable to \(|t/T|^{1/\deg W}\). On their boundaries the modulus
of \(W+t/T\) dominates both lower growth terms uniformly for \(T\ge1\).
Thus the same Rouché deformation of punctured vertical lines works,
including \(f_0\) in the perturbation. For sufficiently large \(T\)
the graph cover is transitive on every level, and every component
meets that cover by quasi-finiteness. This proves irreducibility.
Constants are attained in (4) using \(B\). The finite vertical test
therefore detects every indicated nonconstant weight on this pencil.

## Keeping all coordinate weights after perturbation

**Corollary PlaneNormalizedCoordinateWeights.**
For \(D=1,\ N>1\) use the initial frame of PlaneGraphPencil. There
is one pencil with (4), all levels smooth irreducible, no nonzero
finite orbit on rational affine cohomology in degree one, and no
geometric generic puncture relation. Every nonconstant \(p(u)\)
as above fails a selected boundary test. We no longer specify a
common degeneration. The degree of this pencil is fixed independently
of both \(u\) and \(p\).

We need a closed set of weights to handle uncountably many source
coordinates. In \(\mathbb P(V_d/\mathbb C)\), \(d\ge1\), the classes
of nonconstant polynomials in a coordinate are cut out by
\[
           J(G,-)^{d+1}(x)=J(G,-)^{d+1}(y)=0 .                  \tag{5}
\]
Indeed for \(G=p(u)\) the derivation is a multiple of
\(\partial_v\) by a polynomial in \(u\) in a complementary frame.
On a general \(u\)-line, \(x,y\) each have degree in \(v\) at most
\(\deg u\le d\), by intersection with a general line of the
corresponding projection, including the case of a constant function.

For completeness here is the plane triangularization argument for the
converse, the Hamiltonian case of Rentschler's theorem. Equation (5)
gives local nilpotence by the product rule. Minimize
\(a+b=\deg_X G+\deg_Y G\) among polynomial frames \(X,Y\). Changing
frames scales the bracket by a nonzero constant. For every pair of
positive integral weights the top part \(G_0\) also has locally
nilpotent bracket. Indeed the bracket with \(G_0\) computes the
highest possible weight term of each application to a homogeneous
polynomial, with fixed weight shift. Iterating gives the assertion
even when this term vanishes. The kernel of a locally nilpotent
derivation is factorially closed, since the last nonzero derivative
orders add under products in a domain of characteristic zero.

Suppose \(a,b>0\). No monomial involving both variables can be a
unique top term, since then both variables would belong to the
kernel of its nonzero bracket. Large weights on one variable at a
time thus give the two pure endpoints \(X^a,Y^b\). No term can lie
above their segment, by perturbing the weights \((b,a)\) slightly
and clearing denominators. With these weights the top polynomial
factors into binomials \(X^r-cY^s\) with \(r,s\) coprime and
\(c\ne0\), by factoring the homogeneous polynomial in \(X^r,Y^s\).
Two distinct factors in the kernel would put both variables in it.
Thus \(G_0\) is a scalar times a power of one binomial. The binomial
bracket is locally nilpotent too, by removing its invariant multiplier
from the iterates.

Exponentiate this last derivation at a point with both coordinates
nonzero on \(X^r-cY^s=1\). This gives nonconstant polynomials
\(X(t),Y(t)\), since the exponential terminates on the coordinates
and both initial derivatives are nonzero. They are coprime and
differentiation gives \(X^{r-1}\mid Y'\), \(Y^{s-1}\mid X'\).
If \(r,s\ge2\) the two degree inequalities contradict each other.
When \(r=1\) replace \(X\) by \(X-cY^s\). The weight bound keeps
the \(X\)-degree at most \(a\) and the top part is now pure in the
new variable, lowering the \(Y\)-degree below \(b\). For \(s=1\)
use the symmetric change. This contradicts minimality, proving (5).

Now fix \(k\) large enough for the contacts of PlaneCoordinateShearPeriod
alone and the normalized graph family. Fix the large leading coefficient
as in PlaneGraphPencil. The jets admit this coefficient by interpolation.
Only the local periods are needed at this stage. At each \(d\) finitely
many loop evaluations at ordinary shifts have common kernel missing
the projective set (5), since their full span is finite dimensional.
The matrices whose kernels meet that set form a closed algebraic
subset of matrix space, by projecting the closed incidence from the
product with the projective set. A polynomial vanishing there and
nonzero on the actual matrix continues on the shifted graph open as
in PlaneNormalizedShearTests, evaluated on the continuing entries.
Thus success for degree \(d\) contains a dense Euclidean open in the
coefficient space at this **fixed** \(k\). The Baire theorem gives
a simultaneous choice for every \(d\) in the nonempty open of good
pencils. The monodromy, unit and selected test conclusions follow
as in PlaneNormalizedShearTests.

## What remains for inversion

For a plane counterexample the period kernel for a whole family
would be its target algebra. The affine plane rules out a low-degree
member by (3), and even on one pencil rules out every nonconstant
polynomial in any source coordinate by (4). For the
[rational surface examples](PLANE_EXACTNESS_AND_PUNCTURE_RELATIONS.md#globally-exact-examples-without-any-relation),
the argument of (4) is unavailable. It requires polynomial coordinates
on the **whole** source and properness on their individual lines.

**Corollary PlaneCoordinateWeightReduction.**
Complex plane inversion is equivalent to an existence question for
one additional weight.

**Open question PlaneCoordinateWeight.**
Suppose \(P\in R\) is a submersion with every fibre irreducible
and \(1\in J(P,R)\). Must there be a polynomial source coordinate
\(u\) and a nonconstant \(p\in\mathbb C[Z]\) with
\(p(u)\in J(P,R)\)?

Under inversion, \(P\) and its companion are coordinates, so all
weights work by polynomial integration. Conversely, if a counterexample
exists, rescale to determinant one and take a linear target frame
as at the start. Its degree is greater than one. Indeed in degree
one the coprime pullback argument above puts both inverse coordinates
in the target ring. Apply PlaneCoordinateShearPeriod. The resulting
\(P_f\) has all fibres irreducible and \(J(P_f,B)=1\), yet (4)
rules out every proposed weight. By PlaneNormalizedCoordinateWeights
it even suffices to prove the assertion with the extra hypotheses
of no nonzero finite affine cohomology orbit and no geometric generic
puncture relation.

Here \(p\) must work over the constants. Linear dependence of powers
of \(u\) in the de Rham space of a single curve allows coefficients
depending on its level. The dimension argument for a finite list
produces many weights outside the target algebra but gives no such
univariate shape. Neither a nonzero **unweighted** period nor a
puncture relation on a normalized Keller pencil has been forced.
The [selected period assertion](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#the-remaining-universal-assertion)
remains open.
