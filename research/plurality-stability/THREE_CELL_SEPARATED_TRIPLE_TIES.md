# Separating triple ties before estimating Gaussian perimeter

Let \(A\) be an ordinary balanced planar maximizer at correlation
\(r\), \(T\) the centered regular three-sector partition, and put
\[
 e=\sqrt{2(1-r)},\quad h=\sqrt{1-r^2},\quad f=1/\sqrt{2\pi},
 \quad \rho(x)=f^2 e^{-|x|^2/2},\quad P_*=3f/2 .
\]
An adjusted triple tie is a common equality of the three scores
\(T_r1_{A_i}-\beta_i\) with the centered winner prices.
A genuine junction belongs to the closures of all three strict
winner sets. It is an adjusted tie.

* **STT1.** For \(0<e\le2\cdot10^{-41}\), all adjusted triple ties
  in \(B_{15.5}\) are regular, and distinct ones are more than
  \(10^{18}e\) apart. This uses only maximality.
* **STT2.** For \(2\cdot10^{-48}<e\le2\cdot10^{-21}\), suppose
  \(S'_r(A)\le S'_r(T)\) at fixed partitions. If no pair of
  genuine junctions in \(B_{15.5}\) has distance in
  \((.001h,10^9 e)\), then \(A=T\) up to symmetries and null sets.
  This permits arbitrarily many junctions per cluster of diameter
  at most \(.001h\), with no regularity or network hypothesis.
* **STT3.** In every dimension \(d\ge2\) the regular simplex cylinder
  uniquely maximizes balanced three-cell Gaussian noise stability
  up to orthogonal maps, permutations and null sets for
  \[
                          1-2\cdot10^{-82}\le r<1 .
  \]
  The balanced low-influence voting bound follows at each fixed rate.

Neither comparison needs a second angle. The order of the argument
matters. We fit at each proposed tie separately, with no global
alignment. At a contact we then use the tilt of the **original**
interfaces to pay for the loss at the ends of the paths. This removes
the need to rule out an entire interval of separations in the
[perimeter-before-tilt argument PT1–PT2](THREE_CELL_PERIMETER_BEFORE_TILT.md).

[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces the positive-correlation maximum to two dimensions for three
positive masses. The planar lifted partition is still a maximizer
after adding a coordinate. This is important for the
[extra-coordinate inequalities G1–G2 and local graph G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md).
[Cinti–Serra–Valdinoci, Theorem 1.19](https://arxiv.org/abs/1602.00540)
gives flatness for a stable set for a translation-invariant nonlocal
perimeter under their kernel hypotheses in dimensions two and three.
The local problem here has a varying midpoint density, three labels
and prescribed volumes. We use the weighted binary argument below.

## A replacement bound and winner disks

If a replacement has mass distance \(D\) from balance in total variation,
its gain in stability is at most \(1.5eD\) for \(e\le2\cdot10^{-21}\).
Indeed for \(0<D<1/3\), write its mass vector as a combination of
balance and the vector obtained by extending the displacement by
\(1/(3D)\). Every negative coordinate change has size at most \(D\).
By [VV8](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md) the optimal value
is convex, and it is at most one at the other end. Use continuity
at the boundary as in [ILC2](THREE_CELL_INTERNAL_CUT.md). Hence the
gain is at most \(3D(1-S_r(A))\le3D(1-S_r(T))<1.5eD\) by the
three-ray bound. The same estimate follows immediately for
\(D\ge1/3\) and for \(D=0\). We also use the unconditional
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md) price span below \(.30h\)
on this small band, hence \(|\beta|\le100e\).

For every winner of norm at most 16 and
\(16000e\le t\le2\cdot10^{-5}\), the area of its label on its
radius-\(t\) disk exceeds \(.26t^2\). Use the proof of
[PT1, Spacing](THREE_CELL_PERIMETER_BEFORE_TILT.md#spacing)
with the same [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md).
The log corrections are below .0009 on the lower test and
\(.0009+.0001|z|\) above since \(17t\le.00034\) and
\(e\le2\cdot10^{-21}\). The initial score exceeds .331.
The same outward bound .411 from radius 200, first coefficient
.84 through 300 and second coefficient 1.36 apply. These use
only the one-rate fill comparison and prices. The replacement
bound above is stronger than the cost used in those tests.

## A local comparison at each tie

We give the modifications to the junction row of
[BNE1–BNE2](THREE_CELL_BINARY_NORMAL_ENERGY.md). Work throughout
at a proposed tie \(p\in B_{15.5}\), with \(e\le2\cdot10^{-41}\).
Use \(R=10^{19}, U=.08R\), in noise coordinates with unit length
\(e\). First use mesoscopic length \(\ell=2Re\),
\(\delta=e/\ell,\ K=262,\ \lambda=3.4\cdot10^{-15},\
m=.02,\ w=t=20\delta\). All normalizations of local cuts are
those of [MF1 and MF8](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md).

Divide the midpoint density by its value at the center. For
pairs touching \(B_K\) with displacement \(\delta z,\ |z|\le32\),
its difference from one is bounded by \(\chi=16\ell K\)
by the Gaussian exponent. The global ratio is below \(\exp(121)\).
For a single cut the tail error is below
\(4\pi K^2\exp(121-512)/\delta<10^{-70}\).
The mass change costs at most \(1.6\pi K^2\ell\) in normalized
units by the replacement bound and the marginal density ratio
below 1.01. A constant fill of cost at most
\(2f(4\pi/3)K\) thus gives actual unweighted cut below \(3.35K\).
Testing only improvements, the full unweighted minimality error
is at most
\[
           6.7K\chi+1.6\pi K^2\ell+2\cdot10^{-70}<\lambda .          \tag{1}
\]
Controlling the density on the pairs with appreciable kernel
weight permits a smaller fitting window.

Apply [JL1, Two circles and pinning](THREE_CELL_JUNCTION_LOCALIZATION.md#two-circles)
on \([35,260]\), then \([2,q-2t]\) for the first selected radius
\(q\). The trace surcharge remains below .045. The averages
are below 4.9 and 3.92 using \(4\pi/3\) and \(3.65\) respectively
as the two perimeter coefficients. The smoothing and gluing
tails are below \(\lambda\), and \(6(1+w)w/.01<\lambda\).
Thus the same compact comparison has error \(j=200\lambda\).
The default and binary cases fail since
\(4(30800)Kj<(.26m)^2\) and all three labels win at \(p\).
For a tripod, retain 610 for the support radius and use
[BNE (1)–(3)](THREE_CELL_BINARY_NORMAL_ENERGY.md#the-last-step-of-the-fiber-chain).
The threshold mean is below \(m/3\), the additional good-fiber
shift below \(m/6\), and the exceptional plus sorting area
below \(.26(m/2)^2\). Hence in noise units every winner on
\(B_{1.9R}(p)\) is within \(.04R\) of its sector of one labeled
tripod. Its center \(o\) is within \(.047R\) of \(p\), by the
distance to the farthest sector.

### Binary collars before any estimate on the global distance

The annulus \(.35R\le |x-o|\le1.60R\) has the three strips and
binary balls of radius \(3U\) at ties as in JL1. We detail why
the arguments on the strips still work before estimating the
distance to a centered simplex.

1. For the [BNE normal estimate (6)](THREE_CELL_BINARY_NORMAL_ENERGY.md#the-binary-normal-estimate)
   normalize at the local physical center of norm at most 16.
   On the local balls the ratios differ from one by less than
   \(10^{-18}\). The proof of [GP (1)](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md)
   applies to the regular pieces in \(B_{16}\) by the same
   compact exhaustion, with \(64h^2\) in place of \(36h^2\)
   in the one-tag length estimate. Thus the Gaussian window
   mass bound 2.52, length bound \(45U\) and second moment
   bound 2.5 apply. The local fill [MT (2)](THREE_CELL_NEAR_ONE_MULTISCALE_TILT.md)
   uses only the replacement bound and the local density ratios.
   In the exterior integration by parts in BNE the global
   midpoint and gradient bounds can be multiplied by \(\exp(130)\)
   after normalization. The error remains below \(10^{-50}\)
   since the tail starts at \(U/2\). The energy in (6) is below
   \(3.3\cdot10^{-16}\).
2. The [monotone-slice proof](THREE_CELL_JUNCTION_LOCALIZATION.md#a-monotone-slice-supplies-a-large-gradient)
   applies at **any** zero in the binary window. It needs only
   the variation of the indicator, carried by the regular jumps
   by G20. In particular no initial pointwise transversality
   estimate or remote volume repair is required. The BNE projection
   bound gives negative variation below .0015 and transverse
   variation below .003, hence conditional halfplane error below
   .054 and contrast gradient above .3. Both scores exceed .49
   at such a zero by the binary depth and prices. The BNE
   short-track estimates .008 through length 41000 and .000076
   through length 14 follow unchanged.
3. For the [relative force bounds RF1–RF2](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md#relative-force-comparison-at-bounded-physical-centers)
   the coarse distance in the original hypotheses entered through
   the fill in [SL5](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md).
   Here a fill on a noise disk of radius \(s\le17R\) costs at most
   \(1.6\pi e s^2<s\) in addition to the ordered crossing bound
   \(16s\). Thus the original \(\Xi_s\le40s\) and the four-step
   \(340s\) bound at radii through \(8R+1\) hold. This supplies
   the same normalized source estimate. For binary fills of
   radius \(40100\le T'\le R\) used in JL1, averaging the two
   fills costs at most \(2\pi f T'\) in the unweighted cut when
   the exterior is binary near the circle. The spectator beyond
   the binary collar costs only a Gaussian tail. For the short
   collar the binary depth is at least \(U\), and for the
   radius-\(.3R\) launch disk it exceeds \(.01R\) by the
   sector inclusion. Flatten as in (1), now truncating at
   \(100\) noise lengths and using \(\exp(130)\) for the global
   ratio. The resulting bound is below \(2.52T'\).
   Thus the JL1 two-strip and three-strip exclusions apply.

Take \(H=128\). For transport through length \(.36R\) the RF1
bound with \(M=16\) is below \(3\cdot10^{-14}\), and endpoint
density error is below \(10^{-19}\). This retains the initial
.00161 calibration, the .0043 stopping test and the single graph
on launch coordinates \([.8R,1.2R]\) as in JL1. In
[AF5 and AF23–AF24](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
both forcing errors are below \(10^{-39}\). The nested BNE
rows can be stopped after the following four. The intervals
and half-lengths are divided by \(R\).

| Launch interval | Half-length | Slope | AF23 bound | Normal change |
| --- | ---: | ---: | ---: | ---: |
| [.9,1.1] | .02 | .009 | \(5\cdot10^{-20}\) | \(10^{-8}\) |
| [.94,1.06] | .005 | \(2\cdot10^{-8}\) | \(5\cdot10^{-25}\) | \(2\cdot10^{-13}\) |
| [.96,1.04] | .002 | \(4\cdot10^{-13}\) | \(3\cdot10^{-29}\) | \(10^{-13}\) |
| [.98,1.02] | .001 | \(2\cdot10^{-13}\) | \(3\cdot10^{-29}\) | |

Indeed with AF23 bound \(a\), RF2 costs at most
\(100(230)aH^3+10^{-32}\) per end. The final tangent strip has
half-width below \(10^{-22}\) on the required window.

### Matching away from the origin

Use the [RJ1 interpolation](THREE_CELL_ONE_REGULAR_JUNCTION.md)
on a generic circle about \(o\) of radius in \([R,1.001R]\), with
the same length-400 arcs and depth 100 on their complement.
Normalize the forces and corrected torques of AF8–AF12 by the
midpoint density at \(o\). The local ratios of both weights
are below two and their gradients below \(17e\) within \(2R\).
The midpoint ratio at each crossing differs from one by less
than \(4\cdot10^{-21}\). In these estimates one may restrict
displacements to 128, charging the omitted integrals with the
global ratio \(\exp(130)\) for weights and their gradients.
The discarded terms including circle lengths and first moments
are below \(10^{-100}\), also for the complementary depth 100.

With outgoing tangents \(\tau_i\), crossings \(X_i\) relative
to \(o\), and quarter turn \(J_0\), AF12 at incidence .8
and end depth 150 gives
\[
 |F_i-2f\tau_i|<10^{-20},\qquad
 |M_i-J_0 X_i\cdot F_i|<10^{-20}.
\]
Moreover \(|\sum F_i|+|\sum M_i|/R<2\cdot10^{-18}\).
Indeed in AF8 and AF10 use \(\Xi_{1.001R}\le41R\), physical
pivot norm below 16, \(|\beta|\le100e\), and the local bounds
above. The source and pressure terms together cost at most
\([2(17)(41)+8\pi(101)+32(42+3)+1]eR\).
The normalized tangent and tangent moment sums are thus below
\(3\cdot10^{-18}\). Regularize within \(9\cdot10^{-18}\), then
rotate by less than \(1.6\cdot10^{-17}\) to zero the moment
as in RJ1. The interpolating tripod has direction errors
below \(3\cdot10^{-17}\) and vertex within \(.56R\) of \(o\).
The same common crossings, distance 120 and transverse derivative
.8 give mismatch length below \(2\cdot10^{-14}\) per circle
in the shell of half-width 100. Consequently the mixed integral
\(I\) of [AG1](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md) is below
\(2\cdot10^{-23}\).

### Pinning with a truncated weight

Splice to this tripod outside the circle, obtaining a change
of area \(m_0\) supported in radius \(Q=2R\) about its vertex.
Write \(J\) for the Euclidean ordered relative cut and \(J_W\)
for its weighted version normalized at the physical vertex.
The replacement bound and AG1 give \(J_W\le 2e m_0+8I\).
For the seam estimate use both points within the radius-100
shell, where the ratio is below two. Pairs beyond this shell
cost at most \(8\exp(130)\pi(1.001R)^2\exp(-5000)\) more,
absorbed by using the upper bound on \(I\) with this tail included.

Project the midpoint argument of \(W\) onto the radius-\(2Q\)
disk. This weight has Lipschitz constant at most \(17e\) and
is everywhere above .99. Since one point of every changed pair
is inside radius \(Q\), the resulting relative cut differs by
less than \(10^{-100}\) by the Gaussian tail. Apply
[EP2](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md)
to the projected weight minus .99. This avoids any smallness
requirement on the physical vertex relative to the origin.
With [QJ6](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md),
\[
 .99J\le70e m_0+2\cdot10^{-22}(.99),\qquad
 \sqrt J\le (3000/ .99)70e Q^{3/2}+\sqrt{2\cdot10^{-22}} .
\]
Here \(m_0\le3000 Q^{3/2}\sqrt J\).

By the [local pose estimate](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md)
and [off-center version](THREE_CELL_NEAR_ONE_ORIENTED_LOCAL_CHART.md),
the area error on each radius-five noise disk inside the circle
is at most \(1460(5)^2\sqrt J<.015\) against a translated
tripod of the same orientation and labeling. At its center
the adjusted score errors are below .0025 and the contrast
gradient errors below .005, by the density and derivative
bounds of QJ6's rank test. The additional mean shift is at
most \(8e\), the standard deviation is \(\sqrt{1-e^2/4}\)
and differentiation adds a factor \(r\).
At any triple the model apex must be within .05. Indeed at
distance at least .05 the largest versus smallest label has
normal depth \(d\ge .05\sqrt3/2\), and the reflection argument
of [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md#from-the-finite-estimate-to-exact-rigidity)
gives score spread at least \((\Phi(2d)-1/2)/2>.005\).
The two successive contrast rows are therefore within .055
each of the same vertex rows by the unit Hessian bound.
Their least singular value exceeds \(1/3\) in noise units and
all triple zeros have the same orientation.

On the radius-\(.8R\) circle about \(o\), no lowest linear label
of the coarse tripod wins, by the \(.04R\) inclusion. Straight
homotopy of the centered adjusted scores to those linear scores
avoids zero there. This gives absolute degree one, as in the
oriented chart argument. The disk and its radius-five windows
are inside the splice circle. Every zero is isolated and has
the same sign, so there is exactly one, necessarily \(p\).
This disk includes \(B_{.1R}(p)\). Applying the argument at
each proposed tie proves STT1.

## From separation to a single junction at a contact

Assume the hypotheses of STT2, so \(h>1.99\cdot10^{-48}\).
Use a generic clipping radius \(a\in(15.40,15.41)\), with a
constant exterior label. Denote the clipped partition by \(B\).
Take all genuine junctions up to radius \(a+16h\).
Distance at most \(.001h\) is an equivalence relation there,
since twice this distance is less than the excluded upper scale.
Choose one junction \(p\) per class and let \(W\) be the sum
of their densities \(\rho(p)\). Put \(P_0\) equal to the original
Gaussian interface length inside the cut. In the normalization
of [NI1](THREE_CELL_NETWORK_INTERACTIONS.md) we have
\[
 P_*\ \ge\ hS'_r(T)/(2f)\ \ge\ J_s=h\mathcal J_r(A)/(2f)
 \ \ge\ (1-10000h^2-10^{-55})P_0-11hW .                 \tag{2}
\]
The first bound follows from the
[tripod derivative formula](THREE_CELL_RATIO_REGRET.md)
and the next from [OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md).

For the last inequality retain only pairs on a single tag path
with intrinsic distance at most \(16h\), continuing the paths
out to radius 15.5. No artificial end is in reach from inside
the cut. A constant-tag loop meeting this region has length
above \(32h\). Indeed for shorter loops the
[PF1 proof](THREE_CELL_PRINCIPAL_FACES.md#full-perimeter-including-cycles)
with radius 16 gives length above \(3.21h/\sqrt r\) by KC1,
then Bessel argument in \([.26,27]\). Both endpoint factors
in [KC7](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md)
exceed 1.0001, a contradiction. Cut the paths at every
genuine junction, even at four-valent contacts. A path returning
to its own vertex is treated as an interval with two ends. Only
cycles without ends need the short-loop exclusion.

Use the symmetric subfamily with at least one point inside
the clipping disk. In the joint density of NI1 the ratio of
the arithmetic to geometric mean of the two densities is at
most \(\cosh(128h)\). The remaining factor from \(1-r\)
costs at most \(\exp(256h^2)\). Replace the chord by arclength
and \(r\) by one in the displacement exponent. After symmetrizing,
use just the first density inside the clip. This gives
\(\exp(-10000h^2)\) times the one-dimensional Gaussian row
of deviation \(h\) along the path. The two missing tails at 16
cost below \(10^{-55}\). For a fixed cluster
represented by \(p\), at a first point \(x\) on any path there
are at most two missing end tails, irrespective of how many
junctions are in the cluster. Each end in the cluster has
intrinsic distance at least \(h(t-.001)_+\), \(t=|x-p|/h\).
Only ends within \(16h\) need be charged. Their combined row
loss for this cluster is bounded by
\[
 2(1-\Phi((t-.001)_+))\le
 \exp(-(t-.001)_+^2/2)\le 1.001\exp(-.49t^2).
\]
Use the Gaussian tail integral shifted to start at zero and
complete the square. On the charged set the density at \(x\)
is at most \(1.001\rho(p)\).

For every \(y\), [GP (1)](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md)
on the regular jumps in \(B_{16}\) gives
\[
 \int \exp(-|x-y|^2/h^2)\,ds_x\le4\pi f h\exp(64h^2).
\]
Indeed the constant term bounds the mass by one, and
\(a_x\le2rf/h\). Average \(y\) about \(p\) with Gaussian
coordinate variance \(h^2(1/.49-1)/2\). The left kernel becomes
\(.49\exp(-.49t^2)\) in two dimensions. Thus the entire debit
is below \(10.4h\rho(p)\) per cluster. This proves (2) and leaves
room for dividing by the perimeter coefficient.

The seam costs at most \(15.41\exp(-15.4^2/2)<.003h\).
Write \(q\) for the Euclidean distance of the clipped masses
from balance, so \(q^2\le2\exp(-15.4^2)\). Solving (2) gives
\[
 P(B)-P_*+12q^2\le .005h+11hW .
\]
In the polar frame of \(B\), put \(L=L(B)\) for its linear regret
with equilateral scores \(c_i\cdot x\) of pair distance one and
\(\mathcal T=P(B)-P_*+L\) for its Gaussian tilt. By
[CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and the mass-independent
support calculation in [RR7](THREE_CELL_RANK_ROUNDING.md),
\[
 Y=\max(L,\mathcal T)\le257(.005h+11hW).                  \tag{3}
\]
Indeed \(L\le14(P_*^2-W_1(B))\). No mismatch term is needed
on disks inside the clip.

### Deleting close pairs and paying for the rim

Start with the centers counted by \(W\), at separation
\(b=10^9 e\). At each current separation \(d<4\cdot10^{-5}\),
first discard centers of radius at least \(a-4d\). From the
remaining centers retain a maximal \(d'\)-separated subset,
where \(d'=\min(2d,4\cdot10^{-5})\).
Associate each deletion to a retained center at distance
\(s\in[d,d')\). Move to \(d'\) and repeat, also making the rim
discard at the final scale \(4\cdot10^{-5}\). This last capped
step ensures \(.42s<2\cdot10^{-5}\) for the winner disks while
preserving the dyadic series for all pair charges.

The radius-\(d/2\) disks of the rim discards are disjoint in an
annulus between radii \(a-4.5d\) and \(a+d\), giving at most
\(1000/d\) by area. The total discarded weight on the rim is
at most \(20000\exp(-15.39^2/2)/b<.001\). This estimate uses
one inverse power of the spacing.

For an associated pair the radius-\(.42s\) disks about both
ties each contain area above \(.045s^2\) of each label, by
the winner estimate. All are inside the radius-\(.921s\)
disk about their midpoint, itself inside the clip. Some
label difference has projection at least \(\sqrt3/2\) along
the line of centers. The two opposite labels, taken in the
reversed order, therefore produce reversed pairs since
\(.84<\sqrt3/2\). Counting both orders in
[TI2](THREE_CELL_TILT_INVERSION_COMPARISON.md) gives ordinary
tilt at least \(.045^2s/.921^3\) in the midpoint disk.
The density there exceeds .99 times that at the deleted
center. Each such disk lies within \(1.421s\) of that center.
By disjoint radius-\(d/2\) disks the overlap is at most
\((1+4(1.421))^2<46\). Summing the geometric series gives a
total weight at most \(40000Y/b\) for these deletions.

At most one final center has radius below \(2\cdot10^{-5}\).
At each other final center use its least linear label. On the
radius-\(10^{-5}\) disk the gap for that label exceeds
\(.7\cdot10^{-5}\) by the projection bound and unit Lipschitz
constant. These disks are disjoint and inside
the clip. The winner area estimate gives total weight of
these centers at most \(6\cdot10^{15}Y\). Thus
\[
 W\le .161+(40000/b+6\cdot10^{15})Y .
\]
In (3) the coefficient returned to \(Y\) is below .148.
Consequently \(Y<540h\), and the combined weight of all centers
except possibly the single final center near zero is below .03.
In particular at most one cluster meets \(B_1\).

### Existence and escape

Use two gap thresholds. No winner has gap above .00005 on
\(B_1\) or above .04 on \(B_5\). For either pair \((R,g)\)
a violation would contribute at least
\[
 (g-t)(.26)t^2\rho((R+t,0))>540h,\qquad t=2\cdot10^{-5},
\]
to \(L\) by the winner disk estimate. The finer test is needed
only to locate the central cluster.
The same straight homotopy as in STT1 on the circle
of radius .1 gives a triple zero. To get a genuine junction,
use the three closed sets given by the closures of strict
winners on the closed disk. They cover it by analyticity and
the absence of identically equal pair scores. If there were
no common point, slightly enlarge the three sets, still with
no common point and still omitting every lowest linear label
at the boundary, by compactness. A partition of unity subordinate
to these neighborhoods would map the disk to the boundary of
the label simplex. On its boundary the map has degree of
absolute value one about the barycenter, by straight interpolation
after centering to the linear scores. An omitted lowest coordinate
is negative after centering in both maps. This is impossible.
Every genuine junction in \(B_5\) has norm at most
\(2(.04)/\sqrt3<1\), hence at most \(2(.00005)/\sqrt3<.00007\),
since all three labels win there.
Thus they form a single nonempty cluster.

Use just [AS4, Uniform propagation](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
as in [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md).
The .04 test suffices to start the propagation. On the radius-2.2
balls centered at radius 2.65 on the axes the competing gaps
are at least \(2.65\sqrt3/2-2.2>.04\). In each wedge between
axes the opposite gap is at least \(\sqrt3|x|/2\) for
\(2\le |x|\le4.2\). The rest uses PRJ2 and ILC1.
Every receiver beyond radius three now has an
omitted label of raw score below .283, excluding a triple by
the price bound. Thus this cluster is isolated in
\(B_{21}\) and its diameter is at most \(h/(1000\sqrt r)\).
Apply the cluster case of FR2, which uses
[JA1](THREE_CELL_JUNCTION_ARCLENGTH.md) to collapse it before
the finite-arm comparison. This gives exact rigidity. This proves STT2.

## The unrestricted conclusion and remaining obligation

For \(e\le2\cdot10^{-48}\) use PT2. At any remaining failure
through \(e=2\cdot10^{-41}\), the
[rightmost contact argument AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)
gives a nonsimplex maximizer with the derivative sign of STT2.
This includes an equality-only failure. Apply planar dimension
reduction, STT1 and STT2 to contradict it. This proves STT3.
The voting assertion uses the same fixed-rate
[Isaksson–Mossel transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
as the lower interval.

By [compact openness for real powers, Section 4](REAL_POWER_TRIPOD_PHASES.md),
every compact subset of \([1-2\cdot10^{-82},1)\) at power two
has an open neighborhood in the power and correlation parameters
with unique tripod optimality. This gives no uniform power
neighborhood up to correlation one.

On \(2\cdot10^{-41}<e\le2\cdot10^{-21}\) a nonsimplex contact
must have two genuine junctions in \(B_{15.5}\) at distance in
\((.001h,10^9 e)\). [Transverse refitting TRF1–TRF2](THREE_CELL_TRANSVERSE_REFITTING.md)
excludes all such pairs throughout this range and gives the
unrestricted extension down to \(1-2\cdot10^{-42}\).
At larger noise even the global estimates
here require further work. The aligned-arc method alone has a
[positive witness at .9613](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md).

## Replay

Run the [directed arithmetic checks](check_three_cell_separated_triple_ties.py)
with Python, python-flint and assertions enabled.

    python3 research/plurality-stability/check_three_cell_separated_triple_ties.py

These check the changed margins. The inherited analytic estimates,
topological arguments and dimension reduction are proof inputs.
