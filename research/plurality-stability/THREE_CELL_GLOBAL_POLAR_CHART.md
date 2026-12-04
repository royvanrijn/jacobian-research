# Global polar charts for nearby Gaussian maximizers

Let \(r\in[9/10,91/100]\), and let \(A\) be an ordinary balanced
planar adjusted-score winner within Gaussian mismatch
\(D\le3/200000\) of a centered reference simplex \(T\).
In the coordinates \((s,t)\) centered on each reference phase
bisector, that phase is the unique winner in
\[
 |x|\ge4,\qquad
             (28/53)s-(45/53)|t|\ge-29/20 .
\]
If \(A\) is a global maximizer, each strict-winner cell is connected.
Its boundary network consists of one rank-two triple junction and
three proper unbounded analytic arcs, one for each pair. With
\(\chi=\pi/3-\arcsin(28/53)\), each exterior arc lies within angle
\(\chi<\pi/6\) of its reference outgoing ray. Each circle of radius
at least \(.008\) meets each pair interface exactly once and has
one connected arc of each label.

The purity proof below uses the winner equations. The global
one-switch assertion uses balanced variations of the actual
partition. The case \(D=0\) is already the reference simplex.

## Propagating the pure cones

By the [compact chart](THREE_CELL_COMPACT_WINNER_CHART.md),
every point of \(B_3\) or \(B_4\) more than \(1/200\) or \(17/100\),
respectively, inside a reference phase has that phase as its
unique winning label. The centered price differences satisfy
\(\lvert\beta_i-\beta_j\rvert\le16D\).
In coordinates \((s,t)\) about the phase bisector, the smaller
pair depth inside the reference cell is
\(\sqrt3\,s/2-|t|/2\). Let \(H\subset B_4\) consist of points
with \(|x|\ge1/4\) and this depth greater than \(1/200\) on
\(B_3\), or greater than \(17/100\) outside \(B_3\).
Put \(K=\{as-c|t|\ge-b\}\) with
\((a,c,b)=(28/53,45/53,29/20)\). For \(x\in K\), \(R=|x|\ge4\),
we will use
\[
 \Pr\bigl(rx+\sqrt{1-r^2}Z\in H\cup(K\cap\{4<|y|<R\})\bigr)>.520 .
 \tag{GP1}
\]
Here \(Z\) is standard planar Gaussian.

On each source circle the set in (GP1) is empty or a single
angular interval centered about the phase bisector. On \(H\) this
follows from the depth formula. For \(K\) and \(R\ge4\),
its angular half-width is \(\arcsin(a)+\arcsin(b/R)<\pi/2\),
with no component in the opposite half-plane, since \(4a>b\)
and \(4c>b\). A translated isotropic Gaussian has angular factor
\(e^{\kappa\cos(\theta-\varphi)}\), where \(\varphi\) is the
observation angle. Its integral on \([-\ell,\ell]\) is
nonincreasing as \(\varphi\) increases from zero to \(\pi\).
The derivative is
\(e^{\kappa\cos(\varphi+\ell)}-e^{\kappa\cos(\varphi-\ell)}\le0\).
Thus the worst observation lies at the angular edge of \(K\),
at the point
\[
             x_R=(c\sqrt{R^2-b^2}-ab,\ a\sqrt{R^2-b^2}+cb).
\]

For \(4\le R\le12\), the directed check covers \(R\) by intervals
of width \(1/80\) and \(r\) by intervals of width \(1/1000\).
It encloses \(x_R\) with integer square roots and bounds each
coordinate of the source \(rx_R+\sqrt{1-r^2}Z\) over the
Gaussian panels of width \(1/32\) in \([-4,4]^2\).
A panel contributes only if its whole coordinate enclosure
lies in the allowed source region for every point of the input
box. The exterior inclusion uses the lower endpoint of \(R\).
The panel probabilities are rounded down to integer multiples
of \(10^{-8}\) by Arb. The smallest resulting bivariate lower
bound is \(5341232226740759/10^{16}\). Discarded panels carry
nonnegative mass.

For \(R\ge12\) use the exterior part alone. At either angular
edge the nearest cone constraint has signed expected margin
\((1-r)b\), and the other constraint has positive margin at
least \(raR\). With \(\overline\Phi=1-\Phi\), a union bound and
the planar Rayleigh tail give
\[
 \Phi(.217b)-\overline\Phi(.90\min(a,c)\,12/.436)
             -e^{-(.217\,12)^2/2}
             -e^{-(.90\,12-4)^2/(2\cdot .436^2)}>.520 .
\]
Indeed \((1-r)/\sqrt{1-r^2}>.217\) and \(\sqrt{1-r^2}<.436\).
This verifies (GP1) also on the unbounded range.

A failure of strict purity in \(K\) outside \(B_4\) would have a
smallest radius, by continuity of the scores and closedness of
the failure set. Purity holds on \(K\cap\partial B_4\) by the
compact depth guard, checked at the widest angle of \(K\).
At a first failure every source integrated in (GP1) is pure
up to a null set, by the compact mask or minimality of the radius.
Its own raw score exceeds \(.520\), so its raw lead over every
competitor exceeds \(2(.520)-1>16D\). It strictly wins after
price adjustment, contradicting first failure.

## Ordering the reflected pair in the compact disk

For a fixed reference pair orient polar angles about its outgoing
ray, with the bisectors of \(i,j,k\) at \(\pi/3,-\pi/3,\pi\).
Write \(h=1_{A_i}-1_{A_j}\), with values \(1,-1,0\) for
labels \(i,j,k\). For any \(\theta\in[-\chi,\chi]\), let \(R_\theta\)
be the centered reflection in the line at angle \(\theta\).
Use the positive half-plane \(H^+\) where the angle is
\(\theta+u\) for \(0<u<\pi\), and denote its normal by
\(n_\theta\). We first prove
\[
                       h(x)\ge h(R_\theta x)
                \qquad(x\in H^+\cap B_4)\quad\text{a.e.}      \tag{GP2}
\]

On \(|x|\le .008\), the derivative in direction \(n_\theta\)
of each of the two adjusted contrasts \(i-k\) and \(k-j\)
is strictly positive. At the reference origin, the lower
bound for either derivative is
\[
 \frac{3(9/10)}{2\sqrt{2\pi}\sqrt{1-(9/10)^2}}
                        \cos\!\left(\pi/3+\chi\right).
\]
This follows from the reference sector centroids. For a scalar
reference contrast, its Hessian norm is at most \((r/\sigma)^2\),
with \(\sigma=\sqrt{1-r^2}\). In each unit direction its
second derivative is a Gaussian expectation with multiplier
\((r/\sigma)^2(Z_1^2-1)\) against the reference label contrast,
of absolute value at most one. Since
\(\mathbb E|Z_1^2-1|=4\phi(1)<1\), the Hessian norm bound
follows by symmetry of the Hessian. The compact signed
derivative error (BC4a) then gives the strictly positive
lower bound checked in the replay. Along the chord from
\(R_\theta x\) to \(x\), these two score differences increase.
The selected label therefore moves weakly upward in the
order \(j,k,i\), which is precisely (GP2).

For radii in \([.008,4]\) put \(\eta=\pi/20\).
The compact depth bounds imply that each label's angular
support extends at most \(\eta\) past its reference sector
and contains its reference sector shrunk by \(\eta\) at
each end, up to null sets. In fact for angular distance
\(l\) past the neighboring pair ray in the losing reference
sector, the inward reference depth is \(|x|\sin l\) with
\(0\le l\le2\pi/3\). The replay checks that each ratio
of the applicable depth cap to the minimum radius is below
\(\sin\eta\). Within the overlap \([-\eta,\eta]\) the
spectator is absent and the two labels have a single
switch in the order \(j,i\). For radii at least \(.01\)
this follows from radial monotonicity on the overlapping
compact binary rectangles. Their inner end at \(z=.008\)
has radius below \(.01\). For radii between \(.008\) and
\(.01\), the same derivative estimate used for the chord
shows that \(U_i-U_j\) is strictly increasing with polar
angle in this overlap: its angular derivative divided
by radius has reference value at the origin at least
the reference pair-gradient length times \(\cos\eta\).

Write \(\varphi_L=\theta-u\), \(\varphi_R=\theta+u\) for
the unwrapped reflected angles. If \(h(\varphi_L)=1\),
the compact support for label \(i\) gives \(\varphi_L\ge-\eta\).
There is no backward wrap because \(\chi+\eta<\pi/3\).
Then \(\varphi_R\le2\chi+\eta<2\pi/3-\eta\).
If \(\varphi_R\ge\eta\) it is pure \(i\). Otherwise the only
possibility for a reversed order would put both angles in
the forward overlap, already ordered there. The case
\(h(\varphi_R)=-1\) is the reflected version, with \(i,j\)
exchanged. Every strict reversal falls in one of these
two cases. This proves (GP2).

## Balanced polarization outside the compact disk

Use the [spectator halfspaces](THREE_CELL_SPECTATOR_HALFSPACE.md).
On any circle of radius \(R\ge4\), the angular support of a
label lies within \(\pi/2+\delta\) of its bisector, where
\(\delta=\arcsin(60D/R)\) and \(\chi+\delta<\pi/6\).
The pure cones proved above include each bisector's
sector of half-angle \(\arcsin(28/53)\).
In particular within the forward interval \([-\chi,\chi]\)
the only possible labels are \(i,j\).

As before, a reversal \(h(\varphi_R)<h(\varphi_L)\) either
has \(h(\varphi_L)=1\) or \(h(\varphi_R)=-1\).
In the first case the support condition for \(i\) implies
\(\varphi_L\ge-\pi/6-\delta\); there is no wrap because
\(\chi+\delta<\pi/6\). If \(\varphi_L<-\chi\) it would be
in the pure \(j\) sector. Also
\(\varphi_R\le2\chi+\pi/6+\delta<2\pi/3-\chi\).
If \(\varphi_R>\chi\), it would be in the pure \(i\)
sector. Thus both points must be in \([-\chi,\chi]\)
and carry \(i\) then \(j\) in the reversed order.
The second case gives the same conclusion by reversing
angles and exchanging the labels. Hence all reversed
orbits for \(R_\theta\) consist of a reversed binary
pair outside \(B_4\).

Let \(f=1_A\) be the vector of indicators. For \(x\in H^+\)
set \(m(x)=f(x)+f(R_\theta x)\) and \(d(x)=f(x)-f(R_\theta x)\).
Write \(K^\pm(x,y)=M_r(x,y)\pm M_r(x,R_\theta y)\) for
the two folded Mehler kernels. The stability equals
\[
 \frac12\iint_{(H^+)^2}
       \bigl(K^+(x,y)m(x)\cdot m(y)
                    +K^-(x,y)d(x)\cdot d(y)\bigr)\,d\gamma_2(x)d\gamma_2(y).
\]
Indeed simultaneous reflection leaves \(M_r\) invariant,
so the cross terms between the symmetric and antisymmetric
label vectors cancel. Moreover \(K^->0\) in the open
half-plane product.

On every reversed orbit swap the two labels between its
two points. The resulting ordinary partition retains every
label's Gaussian mass, because reflection preserves Gaussian
measure and each orbit retains its unordered labels. If \(E\)
is the set of reversed positive-halfplane points and \(v=e_i-e_j\),
this replaces \(d=-v\) by \(d=+v\) on \(E\).
It keeps the \(E\times E\) interaction fixed, with all other
changes given by twice the integral of
\(K^- v\cdot d(y)\) over \(E\times(H^+\setminus E)\).
The integrand is nonnegative, by the definition of reversed
orbits. It is positive on a product of positive measure
if \(E\) has positive measure: at exterior radii and angles
in a neighborhood of \(\theta+\pi/3\), the two reflected
points have pure labels \(i,j\). The operation increases the
stability strictly in that case, contradicting maximality.
For every mirror angle in the stated interval we therefore
have \(h(x)\ge h(R_\theta x)\) almost everywhere in \(H^+\).

## The global polar chart and connectedness

At a point on the reflecting line, the normal derivative
of \(T_rh\) has the sign of the integral over \(H^+\) of
\((y\cdot n_\theta)M_r(x,y)[h(y)-h(R_\theta y)]\).
This follows by differentiating the relative Mehler kernel
and reflecting the lower half-plane. The integral is
strictly positive by the same positive-measure pure orbits.
For an observation at polar angle \(\theta\) this is the
angular derivative divided by radius. Therefore
\(U_i-U_j\) is strictly increasing in polar angle throughout
\([-\chi,\chi]\) on every circle. At each radius \(R\ge.008\),
the labels at angles \(-\chi,\chi\) are the respective two
pure labels. The spectator is absent wherever the two
labels can switch, by the compact support bound or the
halfspace exclusion. Consequently there is exactly one
strictly transverse pair transition on each such circle.
The implicit function theorem and real analytic scores
make its angle a real analytic function of \(R\). The same
holds for the other two pair rays.

The compact score-coordinate map is injective on
\(B_{.008}\) and maps it onto a domain star-shaped with
respect to the triple score. In fact the compact derivative
distortion is below \(.12\) and its displacement at the
origin is below \(.00054\). These same constants verify
the outward-ray criterion of the compact chart at radius
\(.008\). Each of the three active interface portions in
these score coordinates is a ray from the triple score
through the boundary. Every strict winner in that domain
can follow the corresponding score ray outward to the
boundary without changing label. Outside \(B_{.008}\), each
label can connect to its own reference bisector along the
single circular arc of that label. These bisectors are
pure and unbounded. Thus each strict-winner cell is connected
and the three junction arcs continue properly to infinity.

This proves a global radial graph of angles. Straightness
of isolated ends uses a Cartesian one-switch graph with a
sublinear height, a stronger asymptotic condition.
[Isolated-end straightening](THREE_CELL_TAIL_FLATNESS.md)

[Directed replay](check_three_cell_global_polar_chart.py)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_global_polar_chart.py
~~~

## Purity in cones of half-angle strictly above \(45^\circ\)

The phase result also holds with enlarged asymptotic half-angle and
the smaller signed offset
\[
  (a,c,b)=(4060/5741,4059/5741,37/50).                             \tag{CPW3}
\]
Apply the same smallest-radius argument, but in (GP1) count the
already proved pure-phase cone of the first comparison at all radii
at least four. The depth at radius four on the boundary of the
new cone is greater than \(.17\), so the compact depth bound
supplies the seed there. Known sources beyond the radius of the
observation may now contribute. At each source radius the union is
still an interval of angles centered on the axis. The angular
reduction above and the large-radius estimate therefore apply with
the new constants, and the large-radius estimate can omit the
additional cone. It exceeds .53009 by directed arithmetic.

For the bounded-radius verification the second checker covers
\(R\in[4,12]\) with intervals of width \(1/125\), and
\(r\in[.90,.91]\) with intervals of width \(1/5000\).
It uses coordinate unit \(10^{-6}\) and independent Gaussian
coordinate panels of width \(1/192\) in \([-4,4]\), discarding
all exterior Gaussian tails. On each interval of the first coordinate
\(u\), enclose the physical source \(s\) by \([s_-,s_+]\),
using the observation enclosure and the bounds on the noise variance. The checker
discards source intervals with \(s_-<0\).

For the compact mask, retain
\[
 |t|\le\min\left(\sqrt{j^2-s_+^2},\
               2(.866025\,s_- -d_j)\right),\qquad
 (j,d_j)=(3,.005),(4,.17),
\]
with \(s_-\ge1/4\) and \(s_+\le j\). The union of the two allowed
intervals is still centered. For the exterior mask, both the known
and the enlarged cone use the common inner requirement
\[
    |t|\ge\sqrt{(16-s_-^2)_+}.
\]
The two upper cutoffs are respectively
\[
 \frac{28s_-+53(29/20)}{45},\qquad
 \min\left\{\frac{a s_-+b}{c},\sqrt{R_{\min}^2-s_+^2}\right\},
\]
where the second option requires \(s_+\le R_{\min}\).
Take the union by using the greater upper cutoff. All square-root
rounding in these tests is verified with integer squares.
The compact and exterior intervals intersect in at most boundary
points, since the former requires radius at most four and the
latter radius at least four. Hence their conditional masses can be
added without counting any panel twice.

For a resulting physical interval \(t\in[l,h]\) and possible
conditional means \(\mu\in[\mu_-,\mu_+]\), retain only standardized
intervals contained simultaneously in
\[
   [\,(l-\mu_-)/\sigma,\ (h-\mu_+)/\sigma\,]
\]
for every admissible \(\sigma\), using the correct sign of each
endpoint to choose the conservative noise bound. The checker rounds
to full standardized panels, whose Gaussian masses have already
been rounded down to integer multiples of \(10^{-8}\).
It sums products of the rounded masses over first-coordinate panels
and their admitted intervals in the second coordinate. The smallest
bounded-radius numerator is \(5074073884536911\) over \(10^{16}\).
Thus purity in the new cones follows with strict margin \(U_i>.501\).

The half-angle in (CPW3) is strictly greater than \(45^\circ\)
because \(4060>4059>0\). As a result each pair wall on the exterior
lies in its own angular corridor of half-angle strictly less than
\(15^\circ\). Directions chosen from distinct closed corridors are
pairwise obtuse. In fact for **every** direction from a given corridor,
the spectator is strictly losing on the full forward half-plane
with longitudinal coordinate at least four in that direction.
Indeed directions in the other two corridors make obtuse angles
with it, as do all directions of the spectator's own pure-phase
sector. Outside these regions the spectator is excluded by purity
of another label or by the matching pair's spectator halfspace.
The radial angular graph established above lies in this narrower
corridor. A limiting angle and Cartesian one-switch sections remain
separate asymptotic conditions.

[Directed wide-cone replay](check_three_cell_wide_polar_cones.py)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_wide_polar_cones.py
~~~
