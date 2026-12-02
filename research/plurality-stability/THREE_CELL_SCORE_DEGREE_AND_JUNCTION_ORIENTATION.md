# Adjusted-score degree and the orientation of planar Gaussian junctions

Let (A) be an ordinary balanced planar three-cell maximizer at
(rin(0,1)). Write (f_i=1_{A_i}), (v=(1/3,1/3,1/3)),
(sigma=sqrt{1-r^2}), and use centered stationary prices (eta).
For a physical Gaussian window define
[
 P_s(q)=int f(q+s z),dgamma_2(z),qquad 	heta=v+eta .
]
Each (	heta_i) is positive by complete adjacency and (PP1).
Orient the centered label plane (E=mathbf 1^perp) by the
invertible centroid map (DP_1(0)). The adjusted-score map, with
its mean removed, is (F(x)=P_sigma(rx)-	hetain E).
The strict winner sets (O_i) agree with (A_i) up to null sets.
[Positive winner prices, PP1](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#a-positive-own-label-score-on-its-winning-set) ·
[Translation degree, TD2–TD5](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#degree-on-centered-circles)

Degree one was previously known on simplex-controlled near-one
fibers and for a compact defect in a simplex exterior. The result
below uses an enclosing curve separated from the common support
of all three labels. It also distinguishes the degree contribution
of genuine junctions from dormant ties.
[Near-one fiber degree, JD1](GAUSSIAN_NEAR_ONE_JUNCTION_DEGREE_AND_COMPONENTS.md#degree-on-normal-fibers-of-every-reference-stratum) ·
[Compact-defect posterior degree](THREE_CELL_REFLECTION_DIRECTED_TYPES.md)

## Transfer on a curve and a necessary obstruction at infinity

Let (Gamma) be a Jordan curve enclosing (0) in the physical
center variable (q). If at every (qinGamma) some label (i)
satisfies
[
 P_1(q)_i < min{v_i,sigma^2	heta_i},                       	ag{SD1}
]
then (F) has degree (+1) on the bounded domain inside
(Gamma/r). To see this, set (s_t^2=1-tr^2) and
(	heta(t)=v+teta) for (0le tle1). On the plane the
centered density at width (s_t) is at most (s_t^{-2}) times
the unit-width density. The minimum of
((1-tr^2)(v_i+teta_i)) on ([0,1]) is attained at an
endpoint. If (eta_ige0), this quadratic is concave. If
(eta_i<0), it is the product of two positive decreasing
factors. Thus (SD1) makes coordinate (i) of
(P_{s_t}(q)-	heta(t)) strictly negative throughout the
homotopy. At (t=0) the only zero is (q=0), with degree
(+1) by (TD3). The positive rescaling (q=rx) at the
other end preserves the orientation. One can sharpen (SD1):
for any (0<sle1) the sharp planar width conversion is
[
 P_s(q)_ile 1-(1-P_1(q)_i)^{1/s^2}.
]
Indeed the centered ratio of the two densities decreases
with radius, so the disk of given unit-width mass maximizes
the narrow-width mass. The disk probabilities give the formula.

Let (D_i(q)=operatorname{dist}(q,O_i)), and let (K_i) be the
closed limiting support characterized by (TG7)–(TG8), so
[
 r^nD_i(r^{-n}z) longrightarrow operatorname{dist}(z,K_i)
]
locally uniformly. The (K_i) contain (0) and are invariant
under dilation by (r). Set (K=K_1cap K_2cap K_3). If a
bounded Jordan curve (Gamma) enclosing (0) avoids (K), then
(min_{zinGamma}max_ioperatorname{dist}(z,K_i)>0).
On (r^{-n}Gamma), for large (n), at least one label at each
point is absent from a ball of radius (c r^{-n}). Its unit-width
mass is bounded by the Gaussian tail. Thus (SD1) holds on all
sufficiently large dilates and yields a degree-one exhaustion.
The domains contain centered disks with radii tending to infinity,
and a subsequence gives nested domains.
[Asymptotic omission distances, TG7–TG8](GAUSSIAN_TRANSLATED_ORBIT_ENERGY.md#the-asymptotic-omission-distance) ·
[Limiting closed supports, LB1](THREE_CELL_OUTWARD_LIMIT_TOPOLOGY.md#limiting-supports-and-the-pure-phases)

Such a curve exists exactly when the compact set
(widehat K=Kcup{infty}) in the one-point compactification
has no continuum joining (0) to (infty). One direction
is Jordan separation. For the other, components of a compact
Hausdorff space are its quasi-components. Separate (0,infty)
by a clopen decomposition of (widehat K). The part containing
(0) is compact in the plane and is separated from the other
part. Take a smooth compactly supported function equal to one
near the first part and zero near the second. A regular level
in ((0,1)) consists of finitely many disjoint smooth Jordan
curves away from (K), and at least one encloses (0).
Consequently failure to obtain an exhaustion with degree one
requires a continuum in (widehat K) joining the two punctures.

The common support represents actual three-label recurrence.
The monotone estimate in (TG7) gives, for its label-dependent
constant (C_i),
[
 D_i(q)le operatorname{dist}(q,K_i)+C_i/(1-r).                	ag{SD2}
]
At any (qin K) we also have (q/rin K). Choose a winner of
each label within a fixed distance of (q/r) using (SD2).
Contracted source recurrence (PP2) then puts a fixed positive
Lebesgue area of every label in a common fixed-radius ball
about (q). In particular all (P_s(q)_i) for a fixed (s>0)
are bounded below uniformly on (K). A continuum joining the
punctures therefore entails simultaneous physical recurrence
of all three labels across every annulus.
[Contracted source recurrence, PP2](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#contractive-recentering-and-isolated-ends)

There is also a properness criterion. For any fixed (s>0),
the map (P_s) into the open probability triangle is proper
if and only if (K={0}). If (K) has a nonzero point, its
outward dilates give an escaping sequence with all three
probabilities uniformly positive by (SD2) and (PP2).
Conversely, if (K={0}), apply the compact-curve argument
to the whole compact fundamental annulus (1le |z|le1/r).
It gives
(min_iP_s(q)_i	o0) uniformly as (|q|	oinfty), which
proves properness since (P_s) is continuous and takes values
in the open triangle. Properness is stronger than the
degree-one exhaustion.

## A common-support continuum forces a one-dimensional stationary chart

Suppose (widehat K) contains a continuum from (0) to
(infty). It contains a nondegenerate compact subcontinuum
(Csubset Ksetminus{0}) in the finite plane. In fact take
a small closed disk around a finite nonzero point of that
continuum. The component of the intersection containing its
center meets the boundary of the disk. Otherwise the
component can be enclosed by a clopen subset of the
intersection contained in the interior, by compactness
and the quasi-component characterization. This subset
would separate the original continuum.

For (qin C) let (G_n(q)) be the priced unit-window energy
of (f(r^{-n}q+cdot)) at the original correlation (r).
These continuous functions increase by translated-window
monotonicity and are uniformly bounded. The limit (G_infty)
is Baire class one. Choose a point (q) of relative
continuity in the compact metric space (C).
For any sequence (q_nin C) tending to (q),
[
 G_n(q_n),,G_{n-1}(q_n)longrightarrow G_infty(q).            	ag{SD5}
]
Indeed, for each fixed (j) and sufficiently large (n),
both terms lie between (G_j(q_n)) and (G_infty(q_n)).
First let (n	oinfty) and then (j	oinfty).
[Translated-window monotonicity and coercive step, TG1](GAUSSIAN_TRANSLATED_ORBIT_ENERGY.md#monotonicity-on-physical-size-gaussian-windows)

Extract local weak-* window limits at (r^{-n}q) and
(r^{-n+1}q) along a common subsequence. By (SD5) and
(TG1), their difference has zero squared Mehler norm.
To pass to this norm use weak Gaussian (L^2) convergence,
from local weak-* convergence and a Gaussian tail bound,
and compactness of (T_{sqrt r}). Strict positivity of
the Hermite eigenvalues makes the two limits agree.
Call the common limit (B). The scale-linked winner
equations pass to the limit by local uniform convergence
of Gaussian-smoothed scores, giving
[
  B_i>0 Longrightarrow       (T_r B)_i-eta_i=max_j{(T_r B)_j-eta_j}
        quad	ext{a.e.}                                     	ag{SD6}
]
The three masses of (B) are positive by (SD2) and
contracted source recurrence at the centers (r^{-n}q).
Also the priced energy of (B) exceeds (S_r(A)) by the
strict translated energy floor (TD8). Both the energy
floor and the unit-window separation from the balanced
quota (TD4) extend to every fixed translate of (B), by
using the same escaping windows shifted by that translation.
[Weak limits and the winner rule, EI5–EI6](THREE_CELL_EXTERIOR_INDEX_AND_DILATION_CHAIN.md#the-dilation-chain-at-infinity) ·
[Energy floor, TD8](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-energy-floor-for-limiting-exterior-chains)

There are nontrivial local continuations of (C) at every
small scale around (q). Precisely, let (C_n) be the
component of (Ccapoverline{B(q,r^n)}) containing (q).
As above, (C_n) meets the sphere for all large (n).
After a further subsequence (r^{-n}(C_n-q)) converges in
Hausdorff distance to a compact connected set (D) in
the closed unit disk containing (0) and meeting its
boundary. For each (hin D) take (q_nin C_n) with
(r^{-n}(q_n-q)	o h) along that subsequence. The
corresponding two translated windows converge weakly
to (B(h+cdot)) and (B(rh+cdot)). By (SD5) and the
same norm argument their limits agree. Thus every
((1-r)h) is a period of (B).

The additive period group is closed, by continuity of
translations in local (L^1). It contains a nontrivial
connected set through zero and therefore has arbitrarily
small nonzero periods. Take a convergent sequence of their
unit directions. Integer multiples of the periods approximate
every point on the resulting line, so the whole line consists
of periods. It follows that (B) is, almost everywhere, a
function of a single orthogonal coordinate. If (D) is not
contained in the line, its perpendicular projection is a
nontrivial connected set through zero. Since one can subtract
periods in the first line, the period group then contains
a second line. In that case (B) is constant. By (SD6)
and its positive masses the constant would be (v+eta),
whose priced energy is (1/3-|eta|^2), below the strict
energy floor. Hence these nontrivial rescaled component
limits at relative continuity points are collinear.

For the existence of a one-dimensional chart, a compact
nonempty perfect subset (Csubset Ksetminus{0}) also
suffices. Choose distinct (q_jin C) converging to a
relative continuity point (q) and select integers (n_j)
so that (rle r^{-n_j}|q_j-q|le1). After passing to a
subsequence, (r^{-n_j}(q_j-q)) converges to a nonzero
vector. The argument for (SD5) gives one nonzero period
(p) of the stationary chart (B). For any stationary
(B) satisfying (SD6), (TG1) applied to its translates
gives (G_B(p)ge G_B(rp)ge G_B(0)), where (G_B) is
its translated priced energy. The period makes the outer
values equal, and the squared Mehler term in (TG1)
forces (rp) to be a period too. Iteration and integer
multiples give the entire line through (p).

Consequently failure of the degree-one exhaustion implies
a one-dimensional stationary profile with all three masses
positive and its priced energy strictly above the balanced
maximum, even after any translation. If no pair of adjusted
scores in (SD6) agrees identically, the chart is ordinary
by analyticity. If two agree identically, injectivity gives
(B_i-B_j=eta_i-eta_j) almost everywhere. A nonzero
difference gives one of (i,j) positive mass at almost
every point and hence maximal score everywhere. The
positive mass of the third label then forces its score
to agree with theirs on a positive-measure set and thus
identically. The chart would be constant, which was
excluded. Therefore the identically tied pair shares
equally wherever it wins. Its only possible fractional
form is a binary profile of the uniform pair and the
third label, since the nonidentical remaining contrast
has a null zero set.

The ordered-strip comparison excludes its listed interval
orders and uniform mixtures. The remaining profiles in
this reduction include arbitrary repeated ordinary intervals
and repeated intervals of the pair and singleton. Their
exclusion would yield the degree-one exhaustion.
[Excluded ordinary and grouped strip orders](THREE_CELL_ORDERED_STRIP_EXTERIOR_EXCLUSION.md)

## The signed count includes genuine cusp junctions

Write (d_i(x)=operatorname{dist}(x,overline{O_i})) and
(H(x)=igl(-d_i(x)igr)_i-rac13sum_i(-d_i(x))mathbf1).
The zero set of (H) is exactly the genuine junction set
(igcap_ioverline{O_i}). At every point the minimum distance
is zero, and every maximizing label of (H) is a maximizing
label of (F), by continuity of the scores. When two centered
vectors share a maximizing coordinate, their convex combination
with strictly positive coefficients can vanish only if both
vectors vanish. Indeed the pairwise differences from that
coordinate are all nonnegative in both vectors. Therefore
(F) and (H) have the same degree on any bounded domain with
zero-free score trace. The map (H) also defines a junction
degree on domains whose boundary avoids genuine junctions
even if the boundary contains dormant score ties.

Genuine junctions are locally finite and each is an isolated
zero of (F). At a transverse junction its index is
(operatorname{sgn}det DF) in the centroid orientation.
In the collinear case the score coordinates of (G20) give,
up to the source and target orientation conversions,
[
 (s,t)longmapsto (q(s)+lambda(s,t)t,t),qquad
 q(s)=a s^m+O(s^{m+1}),quad a
e0 .
]
Subtracting (lambda(s,t)t) by a straight-line homotopy
preserves the zero set locally. It gives local degree
(operatorname{sgn}(a)) for odd (m) and zero for even (m),
up to the orientation conversions. The odd case is a one-sided,
three-arm cusp. The even case is a four-arm junction.
By excision for (H), the total degree is the sum of these
local indices, even when nongenuine full ties form arcs
elsewhere in the domain.
[Genuine junctions and collinear normal form, G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

In particular, on the degree-one exhaustion, if every genuine
junction has index (+1), there is exactly one genuine
junction. If every genuine junction is transverse, this
conclusion requires exclusion of the negatively oriented
ones. With singular junctions, negative odd cusps also need
exclusion, and zero-index junctions are invisible to the count.
A single junction leaves the possibility of extra two-label
walls and says nothing about the junction's position.

## Local relabeling cannot distinguish the two orientations

Let (p_1,ldots,p_N) be a fixed finite set of genuine
junctions of an actual maximizer. For sufficiently small
(arepsilon>0) put (B_arepsilon=igcup_ell B(p_ell,arepsilon)).
For every ordinary relabeling (g) agreeing with (f) off
(B_arepsilon), with changed mass (m=gamma_2(g
e f)),
[
 (S_r(g)-2etacdotmathbb E g)
      -(S_r(f)-2etacdotmathbb E f)
       le -c m^2/arepsilon .                               	ag{SD3}
]
No balance is needed for this estimate. Each pair-score
gradient is nonzero at each genuine junction by (G20),
including in the collinear case. For each pair and each disk
choose a direction with directional derivative bounded away
from zero, of fixed sign in that disk. Integrating along
parallel lines shows that the Gaussian mass in the disk
where that pair contrast has absolute value at most (u)
is at most (Carepsilon u). Sum over the fixed disks
and pairs. The score regret of the relabeling is at least
(u(m-Carepsilon u)), hence at least (m^2/(4Carepsilon)).
For (e=g-f), expanding the priced energy gives minus twice
the regret plus (langle e,T_r e
angle). The latter is at
most (2sup M_r,m^2), using (|e|=sqrt2) on the changed
set and the compact kernel bound on the disk products. Taking
(arepsilon) small gives (SD3).

The same estimate applies to a stationary strict winner
partition with nonvanishing pair gradients at the selected
ties; no global maximality is used after that gradient
condition. Thus a test restricted to shrinking junction
neighborhoods cannot produce instability from their
orientation, even if it is allowed to couple several
junctions and to change the labels by a finite amount.

## A centroid test for a reversal of orientation

For (Ysim N(rx,sigma^2 I)), let (p_i=U_i(x)) and
(m_i=mathbb E[Ymid Yin A_i]). Since
(
abla U_i=(r/sigma^2)p_i(m_i-rx)) and
(sum_i p_i m_i=rx), in the coordinates
((U_1-U_3,U_2-U_3)) we have
[
 det D(U_1-U_3,U_2-U_3)
       =3(r/sigma^2)^2p_1p_2p_3,
              det(m_1-m_3,m_2-m_3).                        	ag{SD4}
]
This follows by eliminating (m_3-rx) in the two row
differences or expanding the determinants using the
weighted centroid identity. The same relation for general
(P_s(q)) has (1/s^2) in place of (r/sigma^2).
Thus negative orientation means the tilted centroid triangle
has reversed its orientation relative to the ordinary one.

In particular along the path ((q,s^2)=(t r x,1-t r^2))
there must be a singular centroid map between a negative
junction and the ordinary centroid triangle. In its null
direction the slice covariance formula (DR3) is a strictly
positive combination of all present ordered roots. The proof
of that formula uses only the positivity of the window
densities and applies to every width on the path. By the
directed slice comparison, such a null direction requires
at least five ordered slice relations. This condition
constrains the actual partition along an entire family of
parallel lines.
[Directed slice relations and the covariance formula, DR3](THREE_CELL_REFLECTION_DIRECTED_TYPES.md)

## Balance and mass-map degree permit a local reversal

Start with the centered three-sector simplex, with the first
sector centered on the positive horizontal axis. Interchange
labels 2 and 3 inside the disk of radius (a), leaving the
exterior and the first label unchanged. Every circular mass
is (1/3), so the partition is balanced and all three scores
tie at zero for any centered window at zero prices.

Let (m) be the median of the probability law proportional
to (u^2 e^{-u^2/2},du) on the positive half-line. The horizontal
centroid coordinates of all three labels are unaffected by
the exchange, by reflection symmetry. The vertical centroid
coordinates of labels 2 and 3 are opposite, and their sign
relative to the simplex at width (s) is the sign of
[
  int_{a/s}^{infty}u^2 e^{-u^2/2},du
       -int_0^{a/s}u^2 e^{-u^2/2},du.
]
Thus for (sigma m<a<m), the ordinary centroid triangle
has the simplex orientation and the narrow-window score has
a transverse zero with the reverse orientation at zero, by
(SD4). This example has balance and genuine Gaussian scores.
Its splice is not a maximizer, by the equal-circular-mass
comparison and equality rigidity.
[Equality rigidity for equal circular masses](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#the-comparison-under-equal-circular-masses)

Moreover (a) can be taken so small, and (r) then so close
to one, that the spliced partition also has the unique
balanced center and a quantitative unit-width mass gap as
in (TD3)–(TD5). Its unit-width mass map differs from the
simplex mass map by at most (C a^2) in uniform (C^1),
by integrating the bounded Gaussian kernel and its derivatives
over the changed disk. The maps agree at (q=0). Near zero,
the invertible simplex derivative bounds its mass gap below
by (c|q|), and the difference of the maps is bounded by
(C a^2|q|). Away from zero the simplex mass gap has a positive
lower bound by (TD4), so the uniform (Ca^2) bound suffices.
Its mass map therefore has degree (+1) on every centered
circle, while the origin has local narrow score degree (-1).
The winner and stability requirements of an actual maximizer
must supply the sign exclusion.

## What transfers from boundary connectedness

Milman–Neeman's Theorem 1.5 gives a separating cell for a
disconnected boundary of a partition into connected
regular-open cells in a simply connected space. Theorem 1.1
then refines a perimeter-minimizing cluster into connected
components and uses homogeneous isometries to move one
boundary part to first contact while preserving its optimality.
For Gaussian noise stability, splitting a label into two
positive-mass components removes their strictly positive
Mehler agreement. Moving one part by a Gaussian rotation
preserves its internal energy and masses, while its cross
interaction with the fixed part changes. Thus the topological
separation suggests which interfaces to couple, while the
fixed-optimality deformation requires a new comparison.
[Milman–Neeman, Theorems 1.1 and 1.5 and Section 4](https://arxiv.org/html/2512.15403v2)

The resulting open questions are to exclude a common-support
continuum from (0) to infinity, to exclude negative
junction indices by interactions on a nonvanishing scale,
and to remove additional binary walls or control the
location of the remaining junction.
