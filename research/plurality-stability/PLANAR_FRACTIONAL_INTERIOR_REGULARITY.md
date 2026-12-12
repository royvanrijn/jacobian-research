# Interior regularity of planar fractional perimeter minimizers

**Theorem.** Fix $0<s<1$ and let $U$ be a measurable partition of
$\mathbb R^2$ into finitely many labels, locally minimizing the equal-weight
fractional perimeter with kernel $|x-y|^{-2-s}$ in an open set $\Omega$.
Local comparisons are against arbitrary changes supported in balls
compactly contained in $\Omega$, with free phase volumes. In the open
phase representatives the interface in $\Omega$ is a smooth curve
locally except at a relatively closed, locally finite set of points.
Near each exceptional point it consists of exactly three embedded
$C^{1,\alpha}$ arcs, smooth away from their common endpoint, with tangent
rays at $120^\circ$. There are exactly three phases near the point. The
labelled tangent tripod is unique. One can choose $\alpha>0$ depending
only on $s$.

The [cone classification](PLANAR_FRACTIONAL_CONES.md) and compactness give
tripod limits, and flatness estimates on annuli give three separate smooth
arms on every small annulus. A rate is needed to show that the orientations
of those annuli converge. The weighted harmonic extension gives that rate.
Split its spherical data into the homogeneous solution with the given
three equatorial arcs and a correction with zero equatorial trace. Concavity
of the angular energy bounds the homogeneous part by the regular tripod.
Radial damping of the correction, controlled by a weighted Poincaré
inequality, gives a fixed relative improvement of the cone energy excess.

Gabard–Millot give interior partial regularity and a compactness and
homogeneity theory for blow-ups. Their smoothness argument applies off
the junction set. Ognibene–Velichkov use an epiperimetric inequality to
prove a related junction theorem for local harmonic maps into trees and
spectral partitions. Their functional and $3/2$-homogeneous tangent maps
differ from the weighted extension and degree-zero tangents here.
The present proof needs a separate circle energy calculation and filling
comparison. [Gabard–Millot, arXiv:2506.20226v1, Theorem 1.4 and §§5, 7](https://arxiv.org/pdf/2506.20226v1) ·
[Ognibene–Velichkov, arXiv:2412.00781, Theorems 1.1–1.2](https://arxiv.org/pdf/2412.00781)

## 1. Three arcs on each small annulus

Write $E_i=\{U=i\}$ and encode the label $i$ by a vertex $b_i$ of a centered
regular simplex of side length one. The trace $u=\sum_i b_i1_{E_i}$ has
fractional quadratic energy proportional to the equal-weight perimeter.
Use the Poisson extension $V$ of order $s/2$ on $\{z>0\}\subset\mathbb R^3$
with weight $z^a$, where $a=1-s$. We use the squared-gradient energy
without a normalizing constant. The convention for the fractional
partition in Gabard–Millot is half our ordered cut, at their order $s/2$.
The ratio of maximum to minimum off-diagonal tension is $1$. Their
hypotheses apply on every interior ball. A single phase has no interface.
If the label set has two elements, one may add an empty label before
applying results formulated for at least three. Merging this label into one
of the old ones decreases the cut of any competitor.

Gabard–Millot, Corollary 5.6, identifies open representatives and their
union of boundaries. By Lemmas 5.11, 5.13 and 7.12 every vanishing sequence
of radii at an interior point has a subsequence whose extension blow-ups
converge strongly on bounded half-balls in the weighted $H^1$ norm to a
degree-zero extension. The traces converge locally in $L^1$ to a minimizer
in the unit disk. At each fixed positive height, local trace convergence,
uniform boundedness and the integrable Poisson tail give convergence of
the rescaled Poisson integrals. Hence each limiting extension is the
Poisson extension of its tangent trace. Homogeneity and scaling give minimality under every
bounded change: shrink the support into the unit disk. At an interface
point the limit is nonconstant by Remark 5.20. If a tangent is a
two-half-plane partition, its Poisson extension is translation invariant
along the boundary line, so its spine has dimension one by Lemma 5.18.
The point belongs to the regular set of (5.30), and the proof of Theorem 1.4
makes its interface smooth. Thus at every
singular point all tangent traces are tripods by the cone classification.

Translate a singular point to the origin and use the fixed scaled annulus
$1/4<|x|<4$. Along any subsequence converging to a tripod, take a ball of
fixed small radius $d$ centered at a point of one of its rays in a compact
subannulus. Use the radius $d$ small enough that the concentric ball of
radius $4d$ meets just the two incident sectors. Their sizes and $d$ can
be chosen uniformly along the compact portions of the rays. The other
phases have masses tending to zero in the large ball. Non-infiltration
from Gabard–Millot, Proposition 7.1, removes them in the ball of radius
$2d$. Lemma 7.9 then gives the scalar $\Lambda$-minimality inequality
for either remaining phase in the ball of radius $d$. For equal weights
its forcing is the potential of the union of the absent phases. On the
smaller ball its magnitude is bounded by
$\int_{|y|>d}|y|^{-2-s}\,dy$, independently of the member of the sequence.
The rescaled scalar comparison to a half-plane therefore has a uniform
almost-minimality constant. Corollary 5.10 gives interface convergence
in Hausdorff distance on compact subsets to the single straight ray in
this ball.

Dipierro–Valdinoci–Villa's Theorem 1.4 applies to that slab flatness and
the uniform $\Lambda$-minimality. Their proof in §2.6, in particular
(2.79) and the ensuing estimate for the normals, gives uniform
$C^{1,\beta}$ control on smaller patches for any fixed $0<\beta<s$.
Here the single-graph conclusion can also be seen from those estimates.
For a slab of width tending to zero, the normals approach the normal of
the limiting line. Indeed, the uniform tangent-plane estimate, tested
at a fixed small separation along the limiting line using Hausdorff
convergence, bounds the tilt by a constant times that separation to
the power $\beta$, plus a term tending to zero. Two boundary points
on the same short vertical segment in a thinner cylinder would
violate the same estimate, since their separation is at most the slab
width. A boundary point exists on each such segment because the two
faces of the cylinder have different labels, as follows from $L^1$
convergence and the absence of boundary away from the slab. The resulting
graphs converge in $C^1$ by the uniform $C^{1,\beta}$ bounds.

Cover the pieces of the three rays at radii in $[1/2,2]$ by finitely
many such patches, extending them slightly beyond those radii. Away
from the patches, interface convergence excludes any additional
boundary. Transversality to the circles and the graph description imply
that each circle of those radii meets the approximating interface in
exactly three points, one near each ray. Each arm is a graph in the
radial coordinate, with uniform $C^{1,\beta}$ bounds for its angle
function on the rescaled interval $[1/2,2]$. Between the intersection
points the three labels are those of the limiting tripod, in cyclic
order. If the annular conclusions failed at arbitrarily small scales,
extract a sequence at those scales and apply the above argument to
its tripod limit. Thus they hold on every sufficiently small annulus.
In particular, the circles about the original point all have
three consecutive single arcs of distinct labels. Overlapping
annuli join the three interface branches without a change of adjacent
labels. This gives a punctured neighbourhood with three smooth radial
graphs ending at the vertex. It also shows that singular points cannot
accumulate at a singular point. Regular points are interior to the
regular part of the interface by Gabard–Millot. This yields local
finiteness and relative closedness in $\Omega$. For the finite-sector
reduction in the cone classification, countability of the planar exceptional
stratum in Theorem 5.24 already suffices. A nonsmooth nonzero point on a
cone would give a whole ray of nonsmooth points, contradicting countability
and smoothness at the regular points.

[Gabard–Millot, arXiv:2506.20226v1, Corollaries 5.6, 5.10, Lemmas 5.11, 5.13, 5.18, 7.9, 7.12, Remark 5.20, Theorem 5.24 and Proposition 7.1](https://arxiv.org/pdf/2506.20226v1) ·
[Dipierro–Valdinoci–Villa, arXiv:2411.07727v2, Definition 1.1, Theorems 1.4, 2.18 and §2.6](https://arxiv.org/pdf/2411.07727v2)

## 2. The cone part of the spherical energy

Put $d=2-s=1+a$ and $S=S^2_+$. For a spherical map $f$ abbreviate
\[
 A(f)=\int_S\omega_3^a|\nabla_Sf|^2\,d\omega,\qquad
 M(f)=\int_S\omega_3^a |f|^2\,d\omega .
\]
Let $u_c$ be the degree-zero trace of a finite sector partition, and
$w$ the restriction of its Poisson extension to $S$. The extension is
degree zero by scaling of the Poisson kernel. The local energy is finite,
since sectors have finite fractional perimeter on bounded sets for
$s<1$. For example, the measure of points with a possible change of label
under a displacement of length $t$ is $O(t)$ in a fixed ball for $0<t<1$
by the strip estimate along the finitely many rays. Thus
$A(w)$ is finite and the normalized energy of the extension in a
half-ball equals $A(w)/d$. The extension equation shows that $w$ is
orthogonal in $A$ to every weighted $H^1(S)$ map of zero equatorial
trace. To see this, multiply such a test function by a smooth radial
cutoff supported in an annulus and use the extension equation with
zero flat trace. The radial part vanishes by homogeneity.

We also have an angular formula for $A(w)$. In the weak
Dirichlet-to-Neumann identity use a test extension
$\eta(|X|)w(X/|X|)$ for a smooth compact radial cutoff $\eta$ supported
away from zero. Its trace is $u_c(x)\eta(|x|)$. The weighted bulk pairing
is $A(w)\int_0^\infty\eta(r)r^{1-s}\,dr$. On the boundary the common
norm of the simplex vertices gives the identity
\[
 (u_c(x)-u_c(y))\cdot
 (\eta(|x|)u_c(x)-\eta(|y|)u_c(y))
 =\tfrac12(\eta(|x|)+\eta(|y|))|u_c(x)-u_c(y)|^2.
\]
The weak formula extends to this compactly supported Sobolev test by
the trace identity. The symmetric pairing is absolutely convergent,
by boundedness and the sector strip estimate. Radial integration
therefore gives
\[
 A(w)=c_s\int_0^{2\pi}\int_0^{2\pi}
         k_s(\varphi-\theta)|u_c(e^{i\theta})-u_c(e^{i\varphi})|^2
             \,d\varphi\,d\theta,\qquad
 k_s(t)=\int_0^\infty\frac{\rho\,d\rho}
                {(1+\rho^2-2\rho\cos t)^{1+s/2}},
\]
with a positive constant $c_s$. The kernel is periodic, even,
positive away from multiples of $2\pi$, and $O_s(|t|^{-1-s})$ at
zero. For the last bound split $\rho$ into $[1/2,2]$ and its
complement and use
$1+\rho^2-2\rho\cos t=(1-\rho)^2+2\rho(1-\cos t)$.

If the equatorial trace has three distinct labels on single intervals of
lengths $\ell_i$, the formula is $A(w)=c_s\sum_i J(\ell_i)$ with
\[
 J(\ell)=\int_0^\ell\int_\ell^{2\pi} k_s(y-x)\,dy\,dx .
\]
The function $J$ is concave. For the bounded continuous truncation
$k_N=\min(k_s,N)$, differentiation of the corresponding $J_N$
gives $J_N'(\ell)=\int_0^{2\pi-\ell}k_N-\int_0^\ell k_N$ and
$J_N''(\ell)=-2k_N(\ell)\le 0$ by symmetry. The $J_N$ converge
pointwise by monotone convergence and finiteness of $J$: at each
interval endpoint the near-diagonal crossing integral is integrable
because $s<1$. Jensen's inequality, since $\sum_i\ell_i=2\pi$, gives
\[
                       A(w)\le A(w_Y),                         \tag{1}
\]
where $w_Y$ is the spherical extension of the $120^\circ$ tripod.
In particular the bound requires neither a choice of orientation
nor a smallness bound on the three openings.

[Gabard–Millot, arXiv:2506.20226v1, §2.2, Poisson extension and distributional Dirichlet-to-Neumann identity](https://arxiv.org/pdf/2506.20226v1)

## 3. Radial filling and decay of the excess

For an angular map $h$ with zero equatorial trace, the sharp inequality
\[
                            A(h)\ge 2s M(h)                    \tag{2}
\]
follows from the positive function $t^s$ in the height coordinate
$t=\omega_3\in(0,1)$. In these coordinates the area element is
$dt\,d\theta$ and the coefficient of $|\partial_t h|^2$ in $A(h)$
is $p(t)=t^a(1-t^2)$. The function $w_0(t)=t^s$ satisfies
$-(p w_0')'=2s\,t^a w_0$. On a truncated interval, integration by parts
gives
\[
 \int p|h_t|^2-2s\int t^a|h|^2
 =\int p w_0^2 |(h/w_0)'|^2+
       [p(w_0'/w_0)|h|^2] .
\]
The upper endpoint term is nonnegative. At $t=\varepsilon$ the
zero trace and Cauchy–Schwarz give
$\varepsilon^{-s}|h(\varepsilon,\theta)|^2
 \le C\int_0^\varepsilon p|h_t|^2\,dt$ for $\varepsilon<1/2$.
The integrated lower endpoint term tends to zero. Passing to the
endpoints and adding the nonnegative angular derivative term proves (2).
The function $t^s$ attains equality.

At a singular point define
\[
 \Theta(r)=r^{-d}\int_{B_r^+}z^a|\nabla V|^2\,dX,\qquad
 \Theta_Y=A(w_Y)/d,\qquad e(r)=\Theta(r)-\Theta_Y .
\]
By extension monotonicity and the classification of every blow-up there,
$\Theta(r)\downarrow\Theta_Y$ as $r\downarrow0$, so $e\ge0$. At almost
every sufficiently small $r$, the spherical restriction $v_r=V(r\,\cdot)$
lies in weighted $H^1(S)$ and its equatorial trace is the circular
restriction of $u$. This follows by slicing on annuli and continuity of
the weighted trace on spherical patches at the equator. Equivalently,
approximate $V$ by smooth maps in a fixed weighted annulus, then take
a subsequence converging in the angular weighted Sobolev norm and in
the flat trace norm for almost every radius. By §1 this circular trace
has three intervals. Let $w$ be the spherical Poisson extension of the
degree-zero trace with those intervals, and set $h=v_r-w$. The cone
filling with boundary values $v_r$ has normalized energy
\[
 \Theta_{\rm cone}(r)=\frac{A(v_r)}d=\frac{A(w)+A(h)}d
\]
by orthogonality. Instead fill the half-ball by
\[
 W(\rho\omega)=w(\omega)+(\rho/r)^s h(\omega),
                 \qquad 0<\rho<r .
\]
This matches $V$ on the spherical face, has discrete trace on the
flat disk because $h$ has zero trace, and has finite weighted energy.
It can be glued to $V$ outside the half-ball by matching the trace
at $\rho=r$.

For clarity, the local comparison for this extension follows from
minimality of the original partition. If $W=V+\Phi$ with $\Phi$ compactly
supported in the closed half-space and its flat trace change $f$ compactly
supported in $\Omega$, expand the energy difference into
$2\int z^a\nabla V\cdot\nabla\Phi+\int z^a|\nabla\Phi|^2$.
The first term is the fractional mixed pairing of $u$ and $f$ times
the extension normalization. The second is bounded below by the energy
of the Poisson extension of $f$, which equals its fractional
seminorm squared times that same normalization. The resulting lower
bound is the normalized difference of the two trace energies, since
the data agree off the support of $f$. It is nonnegative for a
simplex-valued competitor. The energy comparison holds in a half-ball
whose closed flat disk is contained in an interior comparison ball.

Compute the normalized energy of $W$ by integrating in the radial
variable. By (2), and using $d+2s=2+s$, it is
\[
 \frac{A(w)}d+\frac{A(h)+s^2 M(h)}{d+2s}
 \ \le\ \frac{A(w)}d+\frac12 A(h).
\]
Subtract $\Theta_Y$ and use (1). Minimality of $V$ now gives the
epiperimetric inequality
\[
 e(r)\le (1-s/2)(\Theta_{\rm cone}(r)-\Theta_Y).                \tag{3}
\]
Indeed, the cone part $A(w)/d-\Theta_Y$ is nonpositive, and
$\tfrac12=(1-s/2)/d$.

Differentiating the ball energy at almost every $r$ gives
\[
 r\Theta'(r)=A(v_r)+r^2 M(\partial_r v_r)-d\Theta(r)
             \ \ge\ d(\Theta_{\rm cone}(r)-\Theta(r)).
\]
Plugging this into (3) and using $d=2(1-s/2)$ yields
$r e'(r)\ge s e(r)$. Since $e$ is locally absolutely continuous on
the positive radius interval, it follows that $r^{-s}e(r)$ is
nondecreasing. In particular
\[
                              e(r)\le C r^s                   \tag{4}
\]
for all sufficiently small $r$. This uses both the discrete trace
constraint, in the choice of $W$, and the equal weights, in (1).

[Gabard–Millot, arXiv:2506.20226v1, §2.2 and Lemma 5.3](https://arxiv.org/pdf/2506.20226v1)

## 4. A unique labelled tangent and Hölder tangents of the arcs

The extension monotonicity identity gives
\[
 \Theta(R)-\Theta(r)=2\int_r^R t\, M(\partial_t v_t)\,dt .
\]
Cauchy–Schwarz on intervals whose endpoint radii have ratio two and
(4) give variation $O(R^{s/2})$ in weighted spherical $L^2$ on
each such interval inside $(0,R]$. Summing the dyadic variations
shows that $v_r$ converges in this norm to a single $w_*$, with
$\|v_r-w_*\|=O(r^{s/2})$. Any subsequential tangent extension from §1
has spherical restriction $w_*$, by convergence on annuli. Therefore
$w_*$ is the extension of a unique labelled tripod trace $u_*$.

Here is a quantitative passage from the extension to the planar
interfaces. Set $Z_r(X)=V(rX)-w_*(X/|X|)$. Radial integration
of the spherical estimate gives
$\int_{B_4^+}z^a|Z_r|^2=O(r^s)$. Its weighted gradient energy
on $B_4^+$ is uniformly bounded by extension monotonicity and the
finite cone energy. For $0<\eta<1$, compare the trace at $z=0$
with the values at heights in $(\eta/2,\eta)$. Vertical
Cauchy–Schwarz and weighted averaging give
\[
 \int_{B_2} |Z_r(x,0)|^2\,dx
 \le C\eta^{-(1+a)}\int_{B_4^+}z^a|Z_r|^2\,dX
       +C\eta^{1-a}\int_{B_4^+}z^a|\partial_z Z_r|^2\,dX .
\]
Indeed, the vertical difference squared is bounded by
$(\int_0^\eta z^{-a}\,dz)\int_0^\eta z^a|\partial_z Z_r|^2\,dz$.
Taking $\eta=r^{s/2}$ bounds the left side by $C r^{s^2/2}$.
The squared distance between distinct simplex vertices is one, so
this is a bound on the area where the rescaled labelling disagrees
with its labelled tangent tripod.

Annular graph convergence from §1 is now to this fixed tripod.
Write its three ray angles as $\theta_i^*$ and the angle of the
$i$th arc at radius $r$ as $\theta_i(r)$, using continuous angle
branches near $\theta_i^*$. On the scaled annulus the widths of the
three strips of mislabelled area on a circle are
$|\theta_i(rt)-\theta_i^*|$. Thus the functions
$f_{i,r}(t)=\theta_i(rt)-\theta_i^*$ have $L^1([1/2,2])$ norm
$O(r^{s^2/2})$ by the area estimate. Their $C^{1,\beta}$ norms
there are uniformly bounded. On a smaller interval containing
$1$, a uniform Lipschitz bound gives
$\|f\|_\infty\le C\|f\|_1^{1/2}$ for small $\|f\|_1$.
A difference quotient and the uniform $\beta$-Hölder bound on
$f'$ give $\|f'\|_\infty\le C\|f\|_\infty^{\beta/(1+\beta)}$
on a further slightly smaller interval. In particular with
$\lambda=s^2\beta/(4(1+\beta))>0$,
\[
                 |\theta_i(r)-\theta_i^*|+r|\theta_i'(r)|
                              \le C r^\lambda .               \tag{5}
\]

Parametrize the arc by $\gamma_i(r)=r e^{i\theta_i(r)}$ and
$\gamma_i(0)=0$. Equation (5) gives $\gamma_i'(0)=e^{i\theta_i^*}$
and $|\gamma_i'(r)-\gamma_i'(0)|\le C r^\lambda$. The derivatives
in normalized radius have uniform $\beta$-Hölder bounds on
rescaled annuli. For positive comparable radii $r,t$,
\[
 |\gamma_i'(r)-\gamma_i'(t)|
 \le C\min\{r^\lambda,(|r-t|/r)^\beta\},
 \qquad r/2\le t\le 2r .
\]
Interpolate the two terms with
$\alpha=\lambda\beta/(\lambda+\beta)$ to obtain a bound
$C|r-t|^\alpha$. For noncomparable radii the estimates relative
to the endpoint give the same conclusion directly. Choosing,
for instance, $\beta=s/2$ gives an exponent depending only
on $s$. These radial parametrizations have nonzero derivative
and are embedded. The endpoint directions are the three rays of the
labelled tangent partition, and hence form $120^\circ$ angles.
This proves the theorem.

## Verification scope

This is an analytic extension of the equal-weight cone theorem.
The argument uses weighted-extension compactness and monotonicity,
non-infiltration and scalar flatness, the explicit angular-energy
bound, and a radial competitor. It applies to free-volume local
minimizers. The source-aware internal review reconstructed the three
annular graphs, the weighted spherical splitting and radial competitor,
and the trace-to-curve estimates. It prompted an explicit identification
of limiting extensions by convergence of the Poisson integrals.
Independent specialist review remains pending.
