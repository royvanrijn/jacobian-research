# The pole divisor of the time form and the gonality of plane fibres

Let \(P\in\mathbb C[x,y]\) be a submersion with every fibre irreducible.
Write \(C_t\) for the smooth completion of \(P=t\), **including at
exceptional finite values**, and \(S_t\) for the points added. Put
\[
 dP\wedge\omega=dx\wedge dy,\qquad
 D_t=\sum_{v\in S_t}\max(0,-1-\operatorname{ord}_v\omega)\,v,\qquad
 M_t=\deg D_t .
\]
Here \(\omega=dy/P_x=-dx/P_y\) on the respective charts of the fibre.
It is regular and nowhere zero on the affine part. The coefficient in
\(D_t\) uses the negative part of the logarithmic order. On a resolved
surface, at a general transverse intersection of a fibre with a horizontal
component \(E\), the logarithmic order is \(1+\operatorname{ord}_E(dx\wedge dy)\).
Indeed take \(P\) as one local coordinate and a local equation of \(E\)
as the other. On an exceptional level we use the actual curve orders.

If \(\omega=dQ\), the pole divisor of \(Q\) is **exactly** \(D_t\).
This follows by differentiating each polar term in a local parameter.
Thus any second map on \(C_t\) with sufficiently much ramification in
every intermediate cover restricts the possible primitive. The same
argument applied after changing target coordinates shows why a general
obstruction must handle a unique low degree pencil. A failure of the required vanishing
order at one boundary point on just one level would suffice.
The universal existence of such a failure remains open.

## Disjoint disks of transitive monodromy

**Lemma PlaneDisjointDiskBound.**
Let \(q:C\to\mathbb P^1\) be a nonconstant map of a smooth connected
projective complex curve. Suppose there are \(k\) pairwise disjoint
topological disks in the base, each with transitive monodromy on the
sheets of \(q\). In each disk take loops off the branch values, based
at any one regular value there. For every nonconstant meromorphic
function \(H\) on \(C\),
\[
                  2\deg H<k\quad\Longrightarrow\quad
                  H\in\mathbb C(q).                            \tag{1}
\]
More precisely, if \(H\notin\mathbb C(q)\) and the map to the
normalization \(Y\) of the image of \((q,H)\) has degree \(s\),
then \(2\deg H\ge sk\).

In the nonfactoring case write \(d=\deg(q|_Y)>1\), \(b=\deg(H|_Y)=\deg H/s\), using the
induced functions. In each disk, continuation on the \(d\) blocks of
size \(s\) is transitive. Meridians around the branch values generate
the disk group. For each permutation join consecutive letters of each
cycle by a path of length one less than the cycle size. The union of
these paths is connected on the \(d\) letters, so the sum of indices
is at least \(d-1\). These indices count the ramification of \(Y\)
over this disk. Consequently
\[
    k(d-1)\le 2g(Y)-2+2d\le 2b(d-1).
\]
The first bound is Riemann–Hurwitz. For the second, the image in
\(\mathbb P^1\times\mathbb P^1\) has bidegrees \(b,d\), hence
arithmetic genus \((b-1)(d-1)\) by the divisor sequence and
\(\chi(\mathcal O(i,j))=(i+1)(j+1)\). Normalization can only
decrease the genus by the length of the normalization quotient.
This proves (1), including imprimitive covers. Compare
[Doyle and Poonen, Proposition 3.2 and the proof of Theorem 1.4](https://arxiv.org/pdf/1711.04233)
for the Castelnuovo–Severi argument. Here the disk count works
simultaneously for all possible intermediate curves.

The strict inequality matters. For \(q=z^2\) on the sphere take
two disks around \(0,\infty\) and \(H=z\).

## A polynomial restriction on a competing projection

**Theorem PlaneTimeProjection.**
On one level suppose a nonconstant polynomial restriction \(q\)
has the disks of (1) with \(k>2M_t\). A rational primitive of the
time form must factor through \(q\). In particular \(M_t>0\) must
be divisible by \(\deg q\), and \(D_t\) must be a pullback of a
divisor on the \(q\)-line. If this fails, a period of \(\omega\)
on the affine fibre is nonzero.

Suppose now \(q=B|_{C_t}\) for a fixed polynomial \(B\), nonconstant
on general fibres, and the disk inequality holds on infinitely many
finite levels. Then
\[
 \omega\text{ is rationally exact on the generic fibre}
 \quad\Longleftrightarrow\quad
 J(P,B)\in\mathbb C[P]\setminus\{0\}.                            \tag{2}
\]
In the exact case, for **any** polynomial companion \(Q\) with
\(J(P,Q)=1\) there are polynomials \(a\ne0,b\) in one variable with
\(B=a(P)Q+b(P)\).

For the first assertion apply (1) and the pole calculation. If all
periods vanished, path integration on the affine curve would give a
primitive, meromorphic at the punctures by zero residues and Laurent
integration, hence rational on the completion.

For (2), a generic primitive lifts to a polynomial companion \(Q\) by
[PlaneTimePrimitive](PLANE_PERIODS_AT_INFINITY.md#reduction-to-one-differential).
Put \(K=\mathbb C(P)\) and \(A=K\otimes_{\mathbb C[P]}\mathbb C[x,y]\).
Then \(Q\in K(B)\). Indeed write \(Q=R_t(B)\) on the indicated
levels. The numerator and denominator degrees of \(R_t\) are bounded
by the degree of \(Q\) on the curve, at most
\(\deg P\cdot\deg_{x,y}Q\) by Bézout. The coefficients in a relation
\[
            \sum u_j B^j-Q\sum v_j B^j=0\bmod(P-t)
\]
of that bounded size solve a homogeneous linear system polynomial
in \(t\), by division in a source direction making \(P\) monic up
to a scalar. Its maximal column minors vanish identically, since
they vanish on infinitely many levels. A nonzero generic relation
has nonzero denominator because \(B\) is transcendental over \(K\).

Here the source plane is essential. The units of \(A\) are \(K^*\).
Indeed a numerator of a unit divides a nonzero polynomial in \(P\),
whose only irreducible factors up to scalars are the \(P-c\), by
smoothness and irreducibility of every level. A reduced denominator
of \(R(B)\in A\), for \(R\in K(z)\), is a unit by Bézout in \(K[z]\),
hence constant in \(B\). Thus \(Q=R(B)\) with \(R\) polynomial over
\(K\). Now \(1=R'(B)J(P,B)\) in \(A\). Both factors are units, so
\(R\) is linear. Also \(\mathbb C[x,y]\cap K=\mathbb C[P]\) by
coprimality in one variable. This gives \(a(P)=J(P,B)\) and then
\(B-a(P)Q=b(P)\). Conversely \(B/a(P)\) is a generic primitive
when \(a(P)=J(P,B)\ne0\).

This test uses the sheet monodromy of the map on a fibre. The
[vertical cycle test](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#the-remaining-universal-assertion)
uses transport **between** fibres. When (2) rules out a companion,
the latter test must detect a failure somewhere, without specifying
which degeneration.

## A family with arbitrarily many double poles

**Proposition PlaneTimeGonalityFamily.**
Let \(h\) be a positive odd integer, \(l\ge3\) an integer, \(b=(2l-1)h\),
\(r=b-1,\ a=lh,\ n=r+b\). In the
[multiple pole family](PLANE_MULTIPLE_POLE_PERIODS.md#the-family)
take \(f=0\), so
\[
 w=x^{2a}(1+x^a y),\qquad
 P=\frac{w^r(w-1)^b}{x^{an}}+\frac{1-(n/b)w}{x^a}.
\]
On **every** finite level the time form has \(h\) double poles,
zero residues and no other poles. Every nonconstant map from the
completion to the sphere has degree at least
\(\min(n,\lceil a/2\rceil)>h\). Thus even the pole divisor alone
excludes a primitive on each level. The ratio of this lower bound
to \(h\) is unbounded.

We use the polynomiality, submersivity and irreducibility on all
levels proved in [the affine calculation](PLANE_MULTIPLE_POLE_PERIODS.md#the-affine-part).
On \(x\ne0\) put \(z=x^{-a},\ U=w/x^a,\ V=U-z\). The level is
\[
 F(U,z)=H(U,U-z)=t,\quad H(U,V)=U^r V^b-(r/b)U-V,\qquad
 \omega=-x^{-2a}dx/F_U .
\]
Above \(x=0\) the [two branch calculations](PLANE_MULTIPLE_POLE_PERIODS.md#orders-at-the-two-ends-of-the-projection)
hold unchanged for each constant \(t\). At \(w=0\) the \(r\)
simple lifts give regular forms. At \(w=1\) set
\(x=s^{b/h},\ w=1+s^{2ar/h}v\). The initial equation \(v^b=r/b\)
has simple roots in \(h=\gcd(b,2a)\) rotation orbits. The order
of the form is \(-1-(2a-b)/h=-2\), with relative corrections
starting no earlier than \(\min(2ar/h,ab/h)>1\), hence no residue.

The projection to \(z\) on the normalized base curve \(F=t\)
is unramified above zero, even when \(F(U,0)-t=U^n-(n/b)U-t\)
has a multiple root. Such a root \(U_0\) is double and
\(U_0^{n-1}=1/b\). Both first derivatives of \(H\) vanish at
\((U_0,U_0)\), and its Hessian determinant is
\(rb(1-n)U_0^{2n-4}\ne0\). Since \(F_{UU}\ne0\), substituting
\(U=U_0+zv\) and dividing by \(z^2\) gives two distinct simple
roots at zero. Each branch has parameter \(z\) and \(F_U\)
vanishes simply there. At a simple root \(F_U\) is a unit.
Thus above \(x=\infty\) the coefficient of \(dx\) is at worst
\(O(x^{-a})\), giving regularity. Over finite nonzero \(x\) the
monic equation in \(U\) stays in the affine chart.

The base cover has degree \(n\) and is connected by irreducibility
of its pullback on \(x\ne0\) and surjectivity there over \(z\ne0\).
Take a closed topological disk in \(\mathbb C^*_z\) containing all
finite branch values in its interior, for example a thin regular
neighbourhood of an embedded tree joining them away from zero.
Its meridians generate transitive monodromy, since the finite
meridians generate the sphere group with infinity also deleted.
Under \(z=x^{-a}\) the disk splits into \(a\) disjoint disks,
each retaining the full action on \(n\) letters. Apply (1) with
\(q=x\). A nonconstant map factoring through \(x\) has degree at
least \(n\). This proves the claim without any assumption of
primitive monodromy. For example \(h=l=3\) gives \(n=29\),
nine disks and three double poles, with gonality at least five.

## Normalizing a hypothetical counterexample

**Theorem PlaneShearedGonality.**
Suppose a complex plane Keller map has generic degree \(N>1\).
For any integer \(L\ge N\) one can choose polynomial target
coordinates with pullbacks \(P,Q\), \(J(P,Q)=1\), such that on
**every** finite level of \(P\)

* the affine fibre is smooth and irreducible,
* \(Q\) has degree \(N\) with \(N\) distinct simple poles, so
  \(\omega=dQ\) has precisely \(N\) double poles with zero residues,
* there are more than \(2L\) disjoint disks of transitive monodromy
  for \(Q\). Every meromorphic function of degree at most \(L\)
  factors through \(Q\).

Moreover over the ordinary base of marked fibres the \(N\) poles
are fixed individually by continuation. There is a common integer
\(k>2L\) divisible by \(N!\) such that **each** monodromy orbit
of the other punctures has size divisible by \(k\).

Consequently every completion has gonality \(N\), with unique map
of that degree up to a Möbius transformation. For \(jN\le L\),
\(j\ge0\), the functions with poles bounded by \(jD_t\) are
precisely the polynomials in \(Q\) of degree at most \(j\).

We give details of the uniformity, strengthening the
[one inverse branch argument](PLANE_PERIODS_AT_INFINITY.md#reduction-to-one-differential).
Choose linear target coordinates \(\xi,\eta\) of normalized
Jacobian and a reduced curve \(\Delta(\xi,\eta)=0\), monic of
positive degree in \(\xi\), off which the map is a finite étale
cover of degree \(N\). Clear denominators in monic field equations
for \(x,y\), enlarge by a line if necessary and choose the direction
generically. Outside a finite discriminant set \(S\) of \(\eta\)
values, each line \(\eta=\eta_0\) off the curve carries transitive
monodromy. Indeed the complement over \(\mathbb C-S\) is a bundle
of punctured lines. Its group surjects on the full complement group
by perturbation off the omitted lines. Base generators lift at
one large constant \(\xi\) over a disk containing the generators
and contract in the full complement by the monic root bound. Thus
the fibre group surjects. The inverse image of the complement is
connected since it is a nonempty Zariski open of the plane.

For large \(|\eta|\) all \(\xi\)-roots have modulus at most
\(C|\eta|^m\) for fixed \(C,m\) by monicity. Choose \(k>m+1\)
a multiple of \(N!\) with \(k-2>2L\), and set
\[
       B(u)=u^k+\rho u,\qquad P=\xi+T B(\eta),\qquad Q=\eta .
\]
We identify target functions with their pullbacks here. Take
\(|\rho|\) large so \(B\) separates \(S\) and its simple critical
points have distinct critical values outside \(B(S)\). The latter
values have size proportional to \(|\rho|^{k/(k-1)}\), while
\(B(S)=O(|\rho|)\). Thus every \(\lambda\) has at least \(k-2\)
distinct simple inverse images outside \(S\).

On \(P=t\) write \(\lambda=t/T\). Over each of these good inverse
images \(u\), deform generating loops of the line \(\eta=u\)
to the graph \(B(\eta)=\lambda-\xi/T\), using the inverse near
\(u\). For bounded \(\lambda\) this works uniformly for large
positive real \(T\). At each fixed \(\lambda\) choose disjoint
small disks around the good roots and finitely many compact loops
for each. For nearby \(\lambda\) and large \(T\) the inverse on
each loop stays in the disk, with straight homotopy in \(\eta\)
missing \(\Delta=0\) by compactness. Use a finite subcover of the
bounded closed parameter disk.

For unbounded \(\lambda\) put \(R=|\lambda|^{1/k}\). The roots
are asymptotic to the distinct roots of \(u^k=\lambda\) after
scaling by \(R\). Take disks of radius \(\epsilon R\) around
them for a small fixed \(\epsilon>0\). They avoid \(S\), have
disjoint closures, and \(|B(\eta)-\lambda|\ge c_k R^k\) on
their boundaries by the product formula. On each disk all
\(\xi\)-roots of \(\Delta\) have modulus below \(C'R^m\).
Over \(|\xi|\le 2C'R^m\) and for \(0\le v\le1\) the equation
\(B(\eta)=\lambda-v\xi/T\) has a unique simple solution in the
disk by Rouché, for large \(R\) and \(T\ge1\). Write it
\(\eta_v(\xi)\). The roots \(d_i(\eta)\) of \(\Delta\) are
distinct holomorphic functions on the disk since it avoids \(S\).
Each \(\xi-d_i(\eta_v(\xi))\) has precisely one zero counted with
multiplicity in the \(\xi\)-disk, again by Rouché. These zeros
stay distinct as \(v\) varies. Move a system of meridians with
these punctures, by isotopy inside the disk. Its images on the
graphs therefore retain transitivity from \(v=0\) to \(v=1\).
This handles all large \(\lambda\) without a separation estimate
for the roots of \(\Delta\).

At \(v=1\), or on the bounded-parameter graphs, the transported
loops project to loops in the specified \(\eta\)-disk. Off the
finitely many intersections with \(\Delta=0\) the graph pulls back
to a connected \(N\)-sheet cover. The whole affine fibre is smooth
and every component meets that open, since the Keller map has
finite point fibres. Thus it is irreducible. The completed map to
the \(\eta\)-line has degree \(N\) and retains the disk actions.

Finally take \(|\eta|\) large with \(t\) fixed. The graph circle
\(\xi=t-TB(\eta)\) is homotopic to \(\xi=-T\eta^k\) by domination
outside all \(\xi\)-roots. Keeping the latter \(\xi\) fixed at
each angle, contract the \(\eta\)-coordinate to zero. This stays
off \(\Delta\) since all roots throughout have modulus
\(O(1+|\eta|^m)\). The resulting circle traverses a loop \(k\)
times, so its permutation is trivial by \(N!\mid k\). All poles
are simple. Equation (1) now proves the factorization assertion.
A rational function in \(Q\) with poles confined to \(Q=\infty\)
is polynomial in \(Q\), giving the last assertion.

For the assertion about the marked points, take ordinary levels
away from finitely many values so the punctures form a finite
étale marking and \(Q\) has a well-defined value in \(\mathbb P^1\)
at each. One can resolve the pencil with its boundary as in
[the resolved model](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#the-model-and-the-loops)
and discard the finitely many levels meeting indeterminacies of
the rational function \(Q\) on the surface. Equivalently, take
the smooth completed generic curve with its punctures and spread
out over an open set. Over each bounded closed \(t\)-disk and
\(|\eta|\) sufficiently large the graph avoids \(\Delta=0\)
uniformly by the same root bound. The resulting cover of this
product is trivial since the circle permutation is trivial.
Thus every loop of ordinary levels fixes the \(N\) ends above
infinity.

A remaining puncture gives a bounded target limit, necessarily
on \(\Delta=0\) by properness off that curve. Each orbit is a
connected cover of the ordinary base, hence lies on a single
irreducible horizontal curve. Its map to \((\xi,\eta)\) dominates
a component \(\Delta_i=0\) since \(P\) varies. If the monic factor
\(\Delta_i\) has \(\xi\)-degree \(d_i>0\), its degree over the
\(P\)-line is \(kd_i\). Indeed
\(\Delta_i(t-TB(\eta),\eta)\) remains irreducible by the triangular
change and has leading term \((-T)^{d_i}\eta^{kd_i}\) in \(\eta\),
by the root bound. Monicity excludes factors depending on \(\eta\)
alone. Multiplication of degrees gives the divisibility, allowing
arbitrary residue degrees. This is monodromy in \(t\), distinct
from the disk actions in \(\eta\).

## Why the curve and its monodromy alone are insufficient

**Proposition PlaneCyclicPuncturedSource.**
For every \(N\ge2,\ L\ge N\), choose \(N!\mid k\) with
\(k-2>2L\). On \(\mathbb A^1_u\times\mathbb G_{m,v}\) take
\[
 P=u^k-u-v^N,\qquad Q=u,\qquad
 dP\wedge dQ=Nv^{N-1}du\wedge dv .
\]
This volume form has no zeros on this surface. All the fibre and
monodromy conclusions of PlaneShearedGonality hold with time form
\(dQ\) for this volume. Indeed \(u^k-u-t\) has at most one double
root and no higher multiplicities, since the critical points are
simple with distinct critical values. A simple root gives
irreducibility of \(v^N=u^k-u-t\) by Eisenstein. Each of at least
\(k-2\) simple roots has an \(N\)-cycle in a small disk.
The open fibres are smooth by the \(v\)-derivative. At infinity
\(v/u^{k/N}\) tends to each of the \(N\) distinct roots of unity,
giving separate simple poles of \(Q\), fixed under continuation.
The remaining punctures on ordinary fibres form a single orbit of
size \(k\), since the graph \(t=u^k-u\) is irreducible. The pencil
and gonality conclusions follow from (1). Thus even all finite
levels together can have the indicated ramification and exactness.

This example uses a different source and volume. The function \(v\)
is a nonconstant unit. The global form \(dv/v\) restricts to a
monodromy-invariant cohomology class, nonzero by a small circle at
a simple root where \(v\) is a parameter. Such an invariant is
impossible for a plane submersion with every fibre irreducible by
[the coinvariant argument](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#no-trivial-quotient).
The example tests the two specified permutation actions. It leaves
room for a stronger obstruction using affine homology.

## A single boundary point would suffice

Write \(\mathcal L(D)\) for functions whose poles are bounded by
\(D\), including zero. We use the word pencil for a two-dimensional
space of sections up to scalar. When \(\mathcal L(D_t)\) has
dimension two it is spanned by \(1\) and a function \(q_t\), unique
up to \(q_t\mapsto a q_t+b\), \(a\ne0\).

**Corollary PlaneAffineRamificationReduction.**
Fix any integer function \(L(N)\ge N\). Complex plane inversion
is equivalent to the following assertion, left open.

**Open question PlaneAffineRamification.**
Let \(N\ge2\) and let the polynomial submersion \(P\) have every
fibre irreducible. On every finite level assume the following.

1. The time form has exactly \(N\) double poles, no other poles
   and zero residues.
2. There is a function \(q_t\) with pole divisor \(D_t\) admitting
   more than \(2L(N)\) disjoint disks of transitive monodromy.

Assume also that continuation over the ordinary base fixes the
poles and that the other puncture orbits have sizes divisible by
one common \(k>2L(N)\) with \(N!\mid k\).

Must there be **one finite level and one puncture**
\(v\in S_t\setminus\operatorname{supp}D_t\) with
\[
 a_v=1+\operatorname{ord}_v\omega\ge2,\qquad
                   \mathcal L(D_t-a_v v)=0?                    \tag{3}
\]

This asks whether functions with the allowed poles can fail to
vanish to the required order at a single point. It is equivalent,
as an existence question across the levels, to finding one affine
ramification point of the pencil. The orbit hypotheses may be
dropped from the reduction, since we prove necessity for the
sheared examples and sufficiency without using them.

Indeed \(\mathcal L(D_t)=\langle 1,q_t\rangle\) by (1). For
a regular puncture \(v\), the only possible section vanishing there
up to scaling is \(q_t-q_t(v)\). Thus (3) means its local degree
is **less** than \(a_v\). The form \(dq_t\) has the same poles with
the same orders as \(\omega\). Its total zero order is therefore
the same. An affine ramification point forces a deficit at some
puncture. Conversely if no deficit occurs on that level, the
divisors of the two differentials agree and their ratio is
constant. A polynomial companion would span the pencil on every
level and preclude every deficit.

A deficit on an exceptional level might, on that curve alone,
be balanced by extra ramification at a different puncture.
The polynomial source supplies a stronger conclusion. If a
deficit occurs anywhere, there is affine ramification on all
but finitely many levels.

Here are the details of the passage back to polynomials. If there
is a Keller companion, its restriction spans the pencil with \(1\)
on every level and has no affine ramification. Conversely suppose
there are infinitely many levels with no affine ramification. The
pencil on the generic completion over \(K=\mathbb C(P)\) has
dimension two over \(K\). To see this take a smooth projective
family with marked boundary over a nonempty open of the base as above.
The divisor of the relative time form gives the reduced polar
divisor \(D\) there after shrinking, since the horizontal orders
are constant away from finitely many values. The spaces of sections
of \(\mathcal O(D)\) commute with passage to the fibres after
shrinking. One direct justification is to work over a localized
\(\mathbb C[t]\). Projectivity gives finite cohomology modules.
Localize further to kill torsion in \(H^1\). The exact sequence
of multiplication by \(t-c\) on the line bundle now identifies
fibre sections with \(H^0/(t-c)H^0\). The module of sections is
torsion free and hence free, and localization gives the generic
sections. Thus its rank is two.

Choose \(q\) completing \(1\) to a generic basis. It is regular on
the affine generic fibre, so clearing a denominator in \(P\) gives
a polynomial \(B(x,y)\) which with \(1\) still spans the pencil
on a nonempty open of the base, by the same basis calculation.
If \(J(P,B)\) had a zero on the geometric affine generic fibre,
some irreducible factor of it would define a curve dominating the
\(P\)-line. Its image contains a cofinite open, since a nonconstant
function on the completed normalization misses at most the values
at the deleted points. At all such affine zeros \(dB\) vanishes
on the fibre by submersivity. This contradicts the infinitely many
unramified levels. Hence \(J(P,B)\) is a unit of \(A\), so belongs
to \(\mathbb C[P]\setminus\{0\}\) by the unit argument above.
Equation (2) or direct division and lifting give a polynomial
companion. This proves the claimed dichotomy.

Under plane inversion a polynomial companion makes \(P\) a
coordinate, and its time primitive has degree one, contradicting
\(N\ge2\). Conversely a noninvertible Keller pair has degree
\(N>1\). Indeed in degree one write the rational inverse components
as reduced fractions on the target. An irreducible polar curve
pulls back to a nonempty hypersurface, and the numerator would
vanish there too, impossible since the common target zero set and
its inverse image are finite. The sheared theorem therefore gives
a violation of the assertion for the chosen \(L(N)\).

On the geometric generic fibre the orders in (3) can be tested
at one representative per orbit. The condition there is invariant under conjugacy, since the divisor
and section space descend. Equivalently one can work at an affine
point \(p\) and seek \(\mathcal L(D_t-2p)\ne0\). The missing step
is to force one such failure of the required ramification using
the geometry of a polynomial pencil. Increasing the disk count
only forces uniqueness. It cannot by itself rule out the pencil
that carries the exact differential.
