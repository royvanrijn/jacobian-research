# Relative Gaussian mass taper with exact shared moments

Use noise coordinates \(x_{\rm phys}=e(s,u)\) about the Gaussian origin
in a neighborhood of an outgoing ray of a centered tripod, with \(s\)
tangent and \(u\) normal. Assume two incident labels separated by a
binary graph of height \(h(s)\), with \(|h(s)|\le H\le1/10\) on the
part of the collar used in the taper. No bound on \(h'\) is used.
Let \(0<e\le1/10\), \(r=1-e^2/2\), and
\(\eta=e^2/(1+r)\). The midpoint weight factors as
\[
  \omega(s,t)=e^{-\eta((s+t)/2)^2},\qquad
  \omega_\perp(u,v)=e^{-\eta((u+v)/2)^2}.
\]
All calculations below concern ordered pairs, with tangential and
normal displacement densities \(\phi(s-t)\) and \(\phi(u-v)\).

Define \(F(p)=\int_0^p e^{-e^2 u^2/2}\,du\), and the contracted
height \(p_c=F^{-1}(cF(p))\) for \(c\in[0,1]\). This inverse is used
only in the interval between zero and \(p\). For any
\(\theta_s,\theta_t\in[0,\pi/2]\), set
\(a=\cos^2\theta_s\), \(b=\cos^2\theta_t\).
The two ordinary tapers use heights \((h(s))_a\) and
\((h(s))_{1-a}\), with the corresponding choices on fiber \(t\).

At a fixed tangent pair \(s,t\) write \(p=h(s)\), \(q=h(t)\) and
\(M_a=a(1-a)\), \(M_b=b(1-b)\). The centered normal kernel is
\[
 K(u,v)=\phi(u-v)1_J(u-v)\exp[-\eta((u+v)/2)^2],
\]
where \(J\) is any symmetric displacement interval. The case
\(J=\mathbb R\) is allowed, and \(J\) may vary with \(s,t\).
Write
\(N(p,q)=\iint K(u,v)|1_{\{u>p\}}-1_{\{v>q\}}|\,du\,dv\).
Then
\[
 \begin{split}
 N(p_a,q_b)+N(p_{1-a},q_{1-b})-N(p,q)-N(0,0)
 \ \le{}&\phi(0)(p+q)^2(\theta_s-\theta_t)^2\\
   &+\eta H^2\phi(0)(p-q)^2
    +2\eta(M_a p^2+M_b q^2).                               \tag{MT1}
 \end{split}
\]
The right side may be set to zero when both taper choices are pure
and identical, in which case the left side vanishes exactly.
In particular the bound has no term proportional to the first power
of the normal graph height and the normal weight error.

## Proof of the normal bound

The mixed derivative of \(N(p,q)\) is \(-2K(p,q)\) almost everywhere.
Integrating this cross derivative and using symmetry gives
\[
 N(p,q)-\tfrac12(N(p,p)+N(q,q))
   =\iint_{[\min(p,q),\max(p,q)]^2} K(u,v)\,du\,dv .
\]
This follows equally by expanding the four binary disagreement terms
on the square, so is valid for sharp displacement cutoffs.
Call the square integral \(I(p,q)\). Its unweighted version is
\(I_0(p,q)=\int_J \phi(z)(|p-q+z|-|z|)\,dz\).
On the small square \(|u|,|v|\le H\), one has
\[
 0\le I_0(p,q)-I(p,q)\le\eta H^2 I_0(p,q)
                       \le\eta H^2\phi(0)(p-q)^2.
\]
Use \(I\le I_0\) in each of the two tapered terms.
For the linear heights \(ap,bq\) and \((1-a)p,(1-b)q\),
the unweighted sum of the two square terms minus \(I_0(p,q)\)
is at most \(\phi(0)(p+q)^2(\theta_s-\theta_t)^2\) by (TG2),
without replacing the pair height \(p+q\) by its supremum.

Write \(D(p)=N(p,p)\). Differentiating a diagonal threshold and
putting \(v=p+z\) gives
\[
 D'(p)=2\int_J\phi(z)e^{-\eta(p+z/2)^2}\operatorname{sgn}(z)\,dz,
 \qquad |D''(p)|\le4\eta(H+\mathbb E|Z|/2)\le2\eta
\]
for \(|p|\le H\). The derivative formula for the diagonal is
obtained by applying both endpoint derivatives before changing
coordinates. There is no truncated-boundary derivative in the
last integral. Integrating \(D''\) over the rectangle of side
lengths \(ap,(1-a)p\) yields
\[
 D(ap)+D((1-a)p)-D(p)-D(0)\le2\eta M_a p^2 .
\]
The same bound for \(q\), with the factors one half in the pair
decomposition, controls the diagonal cost of linear heights.

Finally, \(|p_a-ap|\le e^2 M_a |p|^3\).
For \(p\ge0\), compare the averages of
\(e^{-e^2u^2/2}\) on \([0,ap]\) and \([ap,p]\). This gives
\(0\le F(ap)-aF(p)\le e^2M_a p^3/2\).
Use \(F'\ge1/2\) on the allowed interval and oddness for negative
\(p\). The normal derivative \(|\partial_p N(p,q)|\) is bounded
by \(|D'(p)|/2+2\phi(0)|p-q|\le3H\),
since \(D'(0)=0\), \(\eta\le1\) and \(\phi(0)<2/5\).
The change from linear heights to the two exact Gaussian-mass heights
therefore costs at most
\(6e^2 H^2(M_a p^2+M_b q^2)\).
Add to the linear-height diagonal estimate and use
\(1+6e^2H^2/\eta\le1.12<2\). This proves (MT1).

For pairs on the same ray the tangential factor is nonnegative.
Integrating (MT1) against \(\phi(s-t)\omega(s,t)\), and using
\(\omega\le1\), bounds the commutator by
\[
 \begin{split}
 &4\phi(0)\int h(s)^2\int\phi(s-t)(\theta_s-\theta_t)^2\,dt\,ds\\
 &\quad+\eta H^2\phi(0)
    \iint_{\mathrm{act}}\phi(s-t)(h(s)-h(t))^2\,ds\,dt
       +4\eta\int M_{\cos^2\theta_s}h(s)^2\,ds ,              \tag{MT2}
 \end{split}
\]
where active pairs omit equal pure choices.
To apply the formula with a finite tripod shell, use the unmodified
near-pair geometry of (TG3) and its centered symmetric normal
displacement cutoff. In the retained tangent range the extended
graph only represents the neighborhood of that pair of incident
phases. Nonrepresented pairs have the original changed-area tail.
For the two pure choices outside that range the commutator is zero.

For a logarithmic taper supported in \([\ell,K\ell]\), \(K>1\), one
can take \(\theta'(s)=\pi/(2s\log K)\) there and zero outside.
On pairs with \(|s-t|\le D\le\ell/2\) and at least one endpoint
in the varying part, \(|\theta_s-\theta_t|\le
(\pi/(s\log K))|s-t|\) when \(s>0\). Indeed all varying
intermediate arguments are at least \(s/2\).
The first line in (MT2) on those pairs is then at most
\[
 \frac{4\pi^2\phi(0)}{(\log K)^2}
       \int_{\ell-D}^{K\ell+D}\frac{h(s)^2}{s^2}\,ds .
\]
Pairs crossing between the two distinct pure pieces obey the same
bound if they are retained and meet the taper interval. To convert
this into a relative gluing bound one still needs Hardy control
with all relevant translation modes accounted for.

## Exact allocation of the Gaussian moment constraints

Use the graph convention that the two incident labels are exchanged
on the normal strip between 0 and \(p\). Its signed normal Gaussian
mass is a fixed constant times \(F(p)\). The two output signed
masses are its fractions \(a\) and \(1-a\) on each fiber.
Both the per-label Gaussian mass and its first tangential Gaussian
moment therefore split exactly in sum.

For the centered simplex, the orbital rotation gauge is
\(\sum_i\int c_i\cdot Jx\,(1_{A_i}-1_{T_i})\,d\gamma_2(x)\),
where \(c_i\) are the reference linear score vectors and \(J\)
is a quarter turn. On an incident transfer, \(c_i-c_j\) is
normal to this ray. Its scalar product with \(Jx\) on
\(x=s\tau+u n\) is a constant multiple of \(s\), independent of
\(u\). Thus the rotation gauge splits exactly too. Outside
the taper rectangles the hard split simply assigns each original
defect to one of the outputs, so the exact identities extend to
the entire two partitions. The identities concern the sum of the two output defects. In a compact-core plus exterior
comparison it lets the two errors of the exterior part be charged
to the actual compact part without a separate error from tapering.

Application requires a long thin binary annulus and a relative
comparison for the offsets. At a translated reference the normal
drift can be canceled using the mass coordinate below.


## Exact normal drift cancellation at a fitted translated apex

The same mass and rotation identities hold about a translated
reference tripod. So does a relative taper estimate, with the
linear part of the Gaussian normal drift canceled in the signed mass
coordinate. This uses the full normal Gaussian pair kernel.
A finite displacement cutoff is then made by charging its tail.

Let \(v\) be the component of the physical reference apex along
the ray normal, \(|v|\le1\). Use \(u\) as the noise normal
coordinate based at the apex. Write
\[
 a_0^2=(1+r)/2,\qquad
 \nu_n=ev/a_0^2,\qquad \eta=e^2/(2a_0^2),\qquad
 F_v(u)=\int_0^u e^{-evz-e^2z^2/2}\,dz .
\]
For \(0\le c\le1\) set \(u_c=F_v^{-1}(cF_v(u))\), on the
segment between zero and \(u\). For the two original graph
heights \(p,q\), put \(m=F_v(p),n=F_v(q)\). The normal pair
kernel and small relative bound are
\[
 K_v(u,w)=\phi(u-w)e^{-\nu_n(u+w)/2-\eta((u+w)/2)^2},
 \qquad
 \upsilon=e|v|H+e^2H^2/2,\qquad \delta=5\upsilon .
\]
Keep \(0<e\le1/10\) and \(|p|,|q|\le H\le1/10\).
Define \(N_v\) as the full normal disagreement with kernel \(K_v\).
Then
\[
 \begin{split}
 &N_v(p_a,q_b)+N_v(p_{1-a},q_{1-b})-N_v(p,q)-N_v(0,0)\\
 &\quad\le(1+\delta)\phi(0)(m+n)^2(\theta_s-\theta_t)^2
      +2\delta\phi(0)(m-n)^2
      +\tfrac12e^2(M_a m^2+M_b n^2).                        \tag{MT3}
 \end{split}
\]
Again the left side vanishes for equal pure choices.
There is no standalone term linear in the normal midpoint drift
times the graph height.

To prove this, use the same diagonal plus kinetic square identity
for \(N_v\). In the signed mass variables \(m,n\), the square
kernel compares to \(\phi(m-n)\) by factors \(1-\delta\) to
\(1+\delta\). Indeed \(|\log F_v'|\le\upsilon\) on the relevant
heights, so the two inverse Jacobians together cost at most
\(2\upsilon\) in the log ratio. The midpoint factor's exponent
has magnitude at most \(\upsilon/a_0^2\).
Also \(|F_v(u)-F_v(w)|/|u-w|\) is between
\(e^{-\upsilon}\) and \(e^\upsilon\). The squared displacement
difference in the two Gaussian factors therefore costs at most
\(6H^2\upsilon\) in the log ratio, using
\(e^{2\upsilon}-1\le3\upsilon\).
The full log ratio is bounded by \(4\upsilon\).
Since \(0\le\upsilon\le.01005\), \(e^{4\upsilon}-1\le5\upsilon\).
Under clipping, the mass-coordinate heights are exactly
\(am,bn\) and \((1-a)m,(1-b)n\). Taking the upper
kinetic kernel bounds on these two pairs and the lower bound on
the original pair gives the unweighted mass-coordinate
commutator from (TG2), multiplied by \(1+\delta\), plus
\(2\delta\phi(0)(m-n)^2\).

For the diagonal, completing the square at fixed \(u\) writes
the row integral of \(K_v(u,w)\) as \(C_v F_v'(u)\), where
\(C_v=a_0\exp(e^2v^2/(8a_0^2))\). The conditional law of \(w\)
in that row has mean \(ru-(1-r)v/e\) and standard deviation
\(a_0\). Thus the derivative of \(N_v(u,u)\) in the signed
mass variable \(m\) is
\[
      2C_v\,[\,2\Phi(-(1-r)(u+v/e)/a_0)-1\,] .
\]
This follows either by differentiating the two diagonal endpoints
before completing the square, or directly from the two
conditional halfline scores. Its second derivative in \(m\)
has magnitude at most
\[
     2e^2 \phi(0)\exp(e^2 v^2/(8a_0^2)+\upsilon)<e^2 .
\]
Therefore the linear part, even if nonzero, cancels in
the complementary masses. The remaining diagonal sum costs at
most the last term of (MT3), by integrating the second derivative
over the two rectangles as in (MT1).

The tangential weight is the remaining Gaussian midpoint
factor and is nonnegative. One may use the full normal calculation
for each represented tangent pair, and charge the part with
pair displacement larger than a fixed cutoff by the changed-area
Gaussian tail. For instance, first retain \(|s-t|\le D/2\), use
the full normal identity there in the common taper rectangle,
and charge normal displacements exceeding \(\sqrt3D/2\).
The solely geometric omitted pairs have full displacement
at least \(D/2\), as in (GT4). This adds no algebraic normal
drift loss. The shifted apex contributes an additive constant in
\(n_{\rm ray}\cdot J(x_{\rm apex}+s\tau+u n_{\rm ray})\), still
independent of \(u\), so the rotation moment split holds with
the same physical rotation test as before. However the output
defects are now relative to the shifted reference. Using them
for an exterior comparison about the *centered* simplex still
requires paying or transporting the reference pose change.

## The translation mode obstructs centered relative taper

There are exactly balanced ordinary Gaussian three-cell partitions
in the centered simplex rotation gauge whose unpriced deficit is
\(O(e^3h^2)\), but for which splitting the core from the exterior
across a shrinking physical annulus of radius \(e^{1/2}\) by the
centered Gaussian mass taper costs at least \(c e^{5/2}h^2\).
Here \(e=\sqrt{2(1-r)}\) tends to zero, \(h>0\) is fixed sufficiently
small and \(c>0\) is absolute for the construction. Consequently
joint mass and rotation gauge, and geometric thinness on the taper
annulus, do not suffice to absorb the seam against the full
deficit. The construction uses smooth deformations of the simplex without
a stationary winner hypothesis.

### A balanced translation near the origin

Let \(\tau\) be one ray direction of the centered simplex \(T\),
and let \(J\) be a quarter turn. Choose a smooth radial cutoff
\(\xi\) equal to one on \(B_{1/4}\) and zero off \(B_{1/2}\).
Set
\[
 V(x)=\phi_2(x)^{-1}J\nabla\bigl[
    \phi_2(0)\xi(x)\,(-J\tau)\cdot x\bigr].
\]
The Gaussian divergence of \(V\) vanishes because
\(\operatorname{div}(J\nabla \psi)=0\) for smooth \(\psi\).
The flow \(\Phi_\varepsilon\) therefore preserves Gaussian measure.
On \(B_{1/4}\) the field is \(e^{|x|^2/2}\tau\), so the flow at
small time \(\varepsilon\) is a translation in direction \(\tau\)
up to a local error of derivative size
\(O(\varepsilon(|x|+|\varepsilon|))\) and position size
\(O(\varepsilon(|x|+|\varepsilon|)^2)\).
These estimates follow by integrating the field and its spatial
first derivative along the short flow. Reflection in \(\tau\)
leaves the field equivariant, since the stream function is odd for
that reflection and \(J\) anticommutes with reflection.

Put \(A_e=\Phi_{eh}(T)\), with \(0<h\le10^{-2}\) fixed.
The masses are exactly \(1/3\).
The reflection acts on \(A_e,T\) by the same label permutation.
Under that transformation the reference rotation moment
\(\sum_i\int c_i\cdot Jx\,1_{A_{e,i}}\,d\gamma_2(x)\) changes sign,
so it is zero as required. The same holds for \(T\).

The noise stability of the pulled-back partition has zero first
derivative at \(\varepsilon=0\) by reflection ties on the reference
interfaces. Its second \(\varepsilon\)-derivative is uniformly
\(O(e)\) for small \(\varepsilon\), by the widened pair-kernel
pullback argument of (VN7), now applied to the fixed smooth compact
field \(V\). In midpoint and normalized displacement coordinates,
the logarithmic kernel derivatives of orders one and two are
bounded by \(C(1+|z|^2)\), because the normalized difference of
the two field values is bounded by \(\|DV\|_\infty |z|\).
A fixed sufficiently small flow parameter keeps the kernel and
its first two derivatives bounded by a constant times the
wider pair kernel \(p_{2e}\), absorbing powers of \(|z|\) in
the remaining Gaussian tail. The indicator in the pulled-back
cut is the fixed reference disagreement.
Since \(N_{2e}(T)\le4N_e(T)\le4e\), Taylor's formula gives
\[
                 |S_r(T)-S_r(A_e)|\le C e^3h^2 .             \tag{MO1}
\]

### A positive seam on the annulus

Set \(R=e^{-1/2}\) in noise coordinates. Near each outgoing ray
on \(R/2\le |x|\le3R\), the actual ordinary partition is a binary
graph with normal height
\[
 p(s)=h\,(\tau\cdot n)+O(he),\qquad
                   |p'(s)|=O(e^{3/2}h) .
\]
These estimates follow from the just established flow displacement
and derivative on the physical region \(|x_{\rm phys}|=O(e^{1/2})\).
The graph projection onto its old tangent is invertible there,
since the flow is \(C^1\)-close to the identity. At least one of
the other rays has \(|\tau\cdot n|\ge1/2\).
Its graph has \(|p(s)|\ge h/3\) in this collar for small \(e\).

Use any centered normal Gaussian-mass taper with coefficient
\(a(s)\in[0,1]\) equal to one on \(s\le R\) and zero on \(s\ge2R\).
On one ray the two ordinary output heights are
\(p_{a(s)}(s)\) and \(p_{1-a(s)}(s)\), with the contractions in
(MT1). These can be joined to the two global pure rules within
the same disjoint strip geometry as (TG3). For example center on
radius \(3R/2\), use tangent taper interval \([R,2R]\) with both
ends enlarged by \(R/100\), and use rectangles of normal half-width
\(R/100\). The three rectangles are disjoint, and the original
candidate agrees with the pertinent binary graph on a neighborhood
of each rectangle. The hard radial cutoff has the same choice at
each tangent end wherever defects occur. On the normal sides all
partitions agree. Charging displacements longer than \(R/1000\)
to the changed-area Gaussian tail leaves only the interactions in
these rectangles, by the near-pair argument of (TG3). The possible normal height
bound is \(2h\), well inside the available shell.

For \(u\in[1/2,1]\), the mass taper map has
\(|\partial_a p_a|\ge c_1 h\) on the ray with nonzero leading
height. Indeed \(\partial_a p_a=F(p)/F'(p_a)\) and
\(|p|\ge h/3\). It is uniformly Lipschitz as a function of \(p\),
since its derivative is \(a F'(p)/F'(p_a)\).
Thus for pairs \(s,t=s+u\) its height increment squared is at least
\[
 c_2 h^2|a(s+u)-a(s)|^2-C e^3 h^2 .
\]
The same argument applies to the complement, although only one
output is needed for the positive bound. By exact telescoping,
\(\int_{\mathbb R}[a(s+u)-a(s)]ds=-u\), and the difference is
supported on an interval of length \(R+1\). Cauchy–Schwarz gives
\(\int |a(s+u)-a(s)|^2ds\ge u^2/(R+1)\).
The normal kinetic square integral \(I\) in the proof of (MT1)
has kernel bounded below by \(1/4\) on these strips, and there is
no normal truncation issue for the small displacements used here.
The tangential weight is bounded below by \(1/2\) on this annulus
for small \(e\). Hence the integral of the positive kinetic
contribution from this one ray is at least \(c_3h^2/R\) in
noise units.

The original graph kinetic subtracted in the commutator is at most
\(C e^3 h^2 R\) on the active same-ray pairs, by the derivative
bound and the Gaussian tangent second moment. The diagonal
commutator may have either sign but its absolute value is at most
\(C\eta h^2 R\), by \(\|D''\|_\infty\le2\eta\) and the mass
contraction estimate in (MT1). This negative bound also applies to
the other two ray collars, where the output kinetic terms are
nonnegative. Nonrepresented pairs cost \(o(h^2/R)\): in noise
coordinates their displacement is at least \(c_0R\), the ordinary
change area of all partitions is at most \(C e^{-2}\), and
\(\exp(-c_0^2R^2/2)\) dominates every power of \(e\).
Since \(e^3R^2\to0\) and \(\eta R^2\to0\), the full normalized
commutator is at least \(c_4 h^2/R\).
Multiplying by the physical scale \(e^2\) and the fixed midpoint
density factor gives the asserted lower bound \(c e^{5/2}h^2\).

The translated core here coexists with distributed opposite
volume motion farther out, so the exact shared label mass and
rotation moment constraints of (MT1) do not provide the missing
relative bound. A successful absorption theorem must charge the
local translation using the actual winner or maximizing structure,
or use a comparison that moves the reference pose on the seam.

[Binary taper algebra and near pairs (TG2)–(TG3)](THREE_CELL_NEAR_ONE_TAPERED_SHELL.md)
· [Graph-free taper omissions (GT4)](THREE_CELL_GRAPH_FREE_BINARY_TAPER.md)
· [Widened kernel pullback (VN7)](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md)
· [Exact weighted pinning (EP1)](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md)
· [Thin exterior hypothesis](THREE_CELL_THIN_EXTERIOR_PROPAGATION.md).
