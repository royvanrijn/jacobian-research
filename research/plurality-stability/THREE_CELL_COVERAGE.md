# Balanced three-cell PIS coverage

Let \(T\) be the regular three-cell Gaussian simplex partition, with
three sectors of angle \(2\pi/3\) in its defining plane. The target
is unique global optimality over all balanced ordinary Gaussian
three-cell partitions in every \(d\ge2\) and for all \(0<r<1\),
followed by the balanced low-influence voting consequence.

## Unrestricted intervals

| Correlations | Scope | Proof |
| --- | --- | --- |
| \(0<r\le1867/2000=.9335\) | Every admissible dimension and partition. Equality is the simplex orbit up to null sets. The discrete transfer holds at each fixed rate. | [Lower interval WC2](THREE_CELL_D900_WEIGHTED.md) · [Shared Gram prices GPW1–GPW3](THREE_CELL_GRAM_PRICES.md) · [Reciprocal widths RW1–RW3](THREE_CELL_RECIPROCAL_WIDTHS.md) · [Local rounding LR1–LR3](THREE_CELL_LOCAL_ROUNDING.md) · [Adaptive rounding AR1–AR4](THREE_CELL_ADAPTIVE_ROUNDING.md) · [Refined widths RF1–RF4](THREE_CELL_REFINED_WIDTHS.md) |
| \(1-8.82\cdot10^{-16}\le r<1\) | Same unrestricted scope and equality statement. | [Signed centers SCT1–SCT4](THREE_CELL_SIGNED_CENTERS.md) · [Balanced recuts BRC1–BRC4](THREE_CELL_BALANCED_RECUTS.md) · [Width potential WTP1–WTP4](THREE_CELL_WIDTH_POTENTIAL.md) · [Paired orientation POI1–POI4](THREE_CELL_PAIRED_ORIENTATION.md) · [Forward width FWI1–FWI4](THREE_CELL_FORWARD_WIDTH.md) · [Repeated circle selection RCS1–RCS4](THREE_CELL_REPEATED_CIRCLE_SEARCH.md) · [Two projections DPC1–DPC4](THREE_CELL_DOUBLE_PROJECTION.md) · [Angular cancellation ACA1–ACA4](THREE_CELL_ANGULAR_CANCELLATION.md) · [Two-sided increments TSA1–TSA4](THREE_CELL_TWO_SIDED_ANCHORS.md) · [Paired sector changes PSC1–PSC4](THREE_CELL_PAIRED_SECTOR_CHANGES.md) · [Sector anchors SAH1–SAH4](THREE_CELL_SECTOR_ANCHORS.md) · [Signed transfers STX1–STX4](THREE_CELL_SIGNED_TRANSFERS.md) · [Shared radial budget SRB1–SRB5](THREE_CELL_SHARED_RADIAL_BUDGET.md) · [Crossing strips CSX1–CSX4](THREE_CELL_CROSSING_STRIPS.md) · [Moment orientation MO1–MO4](THREE_CELL_MOMENT_ORIENTATION.md) · [Radial sorting RSO1–RSO4](THREE_CELL_RADIAL_SORTING.md) · [Winner traces WT1–WT3](THREE_CELL_WINNER_TRACE.md) · [Radial traces RTR1–RTR4](THREE_CELL_RADIAL_TRACE.md) · [Strip transport STR1–STR4](THREE_CELL_STRIP_TRANSPORT.md) · [Integrated slice bounds IL1–IL3](THREE_CELL_INTEGRATED_LAGS.md) · [Transverse refitting TRF1–TRF2](THREE_CELL_TRANSVERSE_REFITTING.md) · [Separated ties STT1–STT3](THREE_CELL_SEPARATED_TRIPLE_TIES.md) · [Multiscale tilt MT1–MT3](THREE_CELL_NEAR_ONE_MULTISCALE_TILT.md) · [One regular junction and the whole-arm comparison RJ1–RJ2](THREE_CELL_ONE_REGULAR_JUNCTION.md) · [Uniform three-arm inequality and full junction range UA1–UA3](THREE_CELL_UNIFORM_ARM_COMPARISON.md) · [Junction localization JL1–JL3](THREE_CELL_JUNCTION_LOCALIZATION.md) · [Boundary shifts and normal energy BNE1–BNE3](THREE_CELL_BINARY_NORMAL_ENERGY.md) · [Matched tangential weights (7)](THREE_CELL_MATCHED_TANGENTIAL_WEIGHTS.md) · [Perimeter before tilt PT1–PT2](THREE_CELL_PERIMETER_BEFORE_TILT.md) |

The open unrestricted interval is
\((.9335,1-8.82\cdot10^{-16})\).
[SCT1–SCT4](THREE_CELL_SIGNED_CENTERS.md) separate adjusted triple
ties by more than \(17300e\) in \(B_{6.3}\) for
\(0<e=\sqrt{2(1-r)}\le4.2\cdot10^{-8}\), without a junction or
network hypothesis. [Repeated circle selection](THREE_CELL_REPEATED_CIRCLE_SEARCH.md), the
[signed comparison](THREE_CELL_SIGNED_SPLICE.md) and
[binary windows](THREE_CELL_BINARY_WINDOWS.md) give the local fit.
The [two projections](THREE_CELL_DOUBLE_PROJECTION.md) and the
integrated same-tag surface bound give a single central junction
at a contact, allowing [finite-arm rigidity](THREE_CELL_FINITE_ARM_RIGIDITY.md).
The [global two-probe bounds](THREE_CELL_D900_GLOBAL_PRICES.md)
cross .9 using a chord from .899 to .9005. [CT1–CT2](THREE_CELL_D900_CONTACT_9025.md)
give the inner and outer comparisons through .9025.
[WC1–WC2](THREE_CELL_D900_WEIGHTED.md) fill the entire intervening
annulus \(.01675\le B\le.097\) with a gain at most \(-.000007\)
on \([.9005,.9025]\). They optimize both prices on the same
moment square for all interpolation weights.
[MS2](THREE_CELL_D900_STOPPING.md#stopping-at-a-negative-knot)
joins three slabs from a single relative estimate and reaches .90252.
[MS3–MS4](THREE_CELL_D900_STOPPING.md#paying-for-four-slabs-with-one-terminal-energy)
charge the integrated curvature to the negative width term at .9165
and use rotation for the absolute reserve, reaching .90264.
[AVM1–AVM2](THREE_CELL_ANGULAR_VARIANCE_MIXTURES.md) retain the
angular variance between prices with different radial schedules,
giving stronger starting bounds and reaching .9031.
[JAM1–JAM4](THREE_CELL_JOINT_ANGULAR_MIXTURES.md) mix single
and joint prices on a common radial grid and use three later prices
and a rotation secant to reach .9035. At .9036 the separate tests
admit a spurious spectrum. JAM4 excludes it by coupling odd Hermite
weights to radial widths.
[CRM1–CRM3](THREE_CELL_RADIAL_MIXTURES.md) keep the radial errors
of several prices on one profile. Together with JAM4 this gives
unrestricted uniqueness through .90365. For first-moment norm
above .04 in the MS1 region, any competitive spectrum must also
pass a finite test on its Hermite weights through .92 or .95.
[GPW1–GPW3](THREE_CELL_GRAM_PRICES.md) use three shared Gram
coordinates per scalar state to prove the aligned inequality on
[.9025,.92] without width restrictions. The six certificates pay
for rounding and the rate interpolation together. For real powers
sufficiently close to two, uniqueness extends a positive distance
past .92. The extra distance is qualitative.
[RW1–RW3](THREE_CELL_RECIPROCAL_WIDTHS.md) give \(X_r<-.001E\)
for every balanced profile of positive energy on \([.92,.928]\).
[LR1–LR3](THREE_CELL_LOCAL_ROUNDING.md) extend the same strict
bound through .93 using separate rounding costs for the two signs.
Signed projections extend it through .9325 for \(\sqrt E\le.00035\)
and through .935 for \(\sqrt E\le.00028\).
[AR1–AR4](THREE_CELL_ADAPTIVE_ROUNDING.md) allow the rounding
charge to vary jointly with radius and width. They give a strict
deficit at all positive energies through .9325.
[RF1–RF4](THREE_CELL_REFINED_WIDTHS.md) refine the width knots and
continue both statements through .9335.

[One fixed moment through .95](THREE_CELL_FIXED_MOMENT_095.md)
gives a necessary condition on the whole band from .9035 to .95.
FMP1–FMP3 combine a collective angular reserve with the physical
moment \(V=\beta_1-.195\beta_2\). FMP4–FMP5 use antipodal agreement
to exclude a spectrum that passes all JAM4 odd-weight tests and
beats the tripod from .92 to .95. The large-moment region remains open.

[Consistency on a single circle](THREE_CELL_SINGLE_CIRCLE_LIMIT.md)
and positive Hermite weights alone still allow a spurious gain in
any untested open interval. The exterior comparison uses extra
information about the partition at the left endpoint.

The [cross-rotation tests](THREE_CELL_CROSS_ROTATION.md) impose
one common law of the labels on a net of directions. With first
Hermite weight cutoff \(9/(8\pi)-.0000473\), WC2 and CR6 imply that
a finite level succeeds on \([.9005,.9025]\). Its size is unknown.
On \([.9025,.920]\) the [inner comparison](THREE_CELL_D900_INNER_0920.md)
gives the necessary cutoff \(9/(8\pi)-1.68\cdot10^{-7}\).
With this cutoff a finite level succeeds on \([.9025,.92]\) by
GPW2 and CR6. The size of the level is unknown.
The [rank obstruction](THREE_CELL_CROSS_ROTATION_LIMIT.md) excludes
the original circle example at high rank and constructs different
false gains at every prescribed finite rank without the cutoff.

The first two slabs \([.892,.8955]\) and \([.8955,.899]\) of the
two-probe chord are closed. The first uses retuned endpoint prices at
.8955 and the single-probe budget TP4. The second is split into four
bands by the subinterval form SB1 of TP4. From .898 on, the one-probe
exterior prices saturate on a growing set of first heads. There,
two-probe prices over a directed quadtree of the conditional second
head supply the right reserves: four boxes at .898 and six at .899.
At .9005 the [inner comparison](THREE_CELL_D900_BAND_09005.md)
joins the global exterior prices without conditional moment boxes.
The simultaneous comparison closes the slab through .9025.
The [shared Gram bound](THREE_CELL_GRAM_PRICES.md) closes the
band through .92 and [RW2](THREE_CELL_RECIPROCAL_WIDTHS.md) continues
through .928. [LR1](THREE_CELL_LOCAL_ROUNDING.md) gives the direct
comparison through .93. [AR4](THREE_CELL_ADAPTIVE_ROUNDING.md)
continues it through .9325 and [RF2 and RF4](THREE_CELL_REFINED_WIDTHS.md)
through .9335. Beyond .9335, a
right-contact exclusion still requires optimality at the upper
endpoint. [AC6 and the compact-band consequence](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)

## Necessary conditions at a right contact

For a nonsimplex maximizer at such a contact the unoriented
interaction has to fall strictly below the tripod derivative.
[MW1–MW4](THREE_CELL_ADAPTIVE_WITNESS_TESTS.md) charge the
three affine witnesses and the gain in the adaptive metric test
simultaneously. The matched masses alone give twice the coefficient
in [AW1](THREE_CELL_AFFINE_WITNESS_COST.md). [CWA1–CWA5](THREE_CELL_CONDITIONAL_WITNESS_AREA.md)
charge an additional conditional perimeter deficit when comparing
the same-tag interaction and the area of the posterior map.

For \(.999\le r<1\) such a contact requires **at least two trivalent
junctions**. [MJ1–MJ2](THREE_CELL_MIDPOINT_JUNCTION_COMPARISON.md)
allow a displaced junction, and [MCL1–MCL3](THREE_CELL_MIDPOINT_CYCLES.md)
include closed curves, four-valent cusps and an explicit finite disk
in the remaining interval. [JSC1–JSC4](THREE_CELL_STRAND_CLOSURE.md)
give a further restriction. If exactly two trivalent vertices lie
in the disk of radius 4.2, every strand joining them has physical
length greater than .678. For
\(8.82\cdot10^{-16}\le1-r\le5\cdot10^{-6}\), if exactly two lie
in the disk of radius 19, at least two distinct strands join them
there. Their distance exceeds .263 and every joining strand has
length greater than .79. This leaves long cycles through both
vertices, larger networks and the unrestricted slope bound below
.999 open.

## A test over the whole open interval

[Moving angular centres MC1–MC6](THREE_CELL_MOVING_ANGULAR_CENTRES.md)
charge the original first moments and a continuous cost for the
smoothed scores in the same inequality. Tests (10)–(11) use only
widths and one set of unknown moments shared across all times.
A nonsimplex maximizer must spend positive angular cost on centre
motion in every open time interval. For sufficiently small width
error, (15) compares the actual deficits across a whole compact band.
At second order the same colouring that minimizes angular loss at one
rate minimizes it throughout the band, up to a smaller order error.
The common limiting curve (18) includes the sharp translation cost
and one nonnegative measure for errors on exceptional radii. The
finite-distance lower bound for all competitors is open.

[Angular heat loss AHL1–AHL3](THREE_CELL_ANGULAR_HEAT_LOSS.md)
express the exact angular loss at every rate using the same positive
measures on time, radius and angular rank. Higher correlations
consume an initial part of these measures. Inequality (9) retains
a joint radial and angular gradient cost on the remainder.
It excludes a worst ratio at .9613 within mean TV distance
\(5\cdot10^{-8}\) of the refined obstruction. A sufficient
bound on the remainder for all profiles is open.

[Weighted angular prices WAP1–WAP5](THREE_CELL_WEIGHTED_ANGULAR_PRICES.md)
test one angular deficit over a continuum of noise levels. For
\(.961\le r\le s\le .97\), a worst ratio at \(r\) forces the
independently centred gain at \(s\) to be at most twice that at \(r\)
plus \(6\cdot10^{-11}\). The .9613 obstruction fails this test at
\(s=.97\). Throughout \([.95,.97]\) both stored obstructions lose
at every nonzero amplitude up to the stored one, for all angular
realizations. The comparison extends to unequal widths and to rapid
radial variation measured by cumulative colour masses. A competitor
with a slowly growing gain outside these regions still needs a
comparison.

[Paired polar flow PPF1–PPF6](THREE_CELL_PAIRED_POLAR_FLOW.md)
tests the original circular widths of a minimum-ratio witness by
one radial price field. The angular tour and radial transport share
the same budget. This excludes a family of log-sinusoidal profiles
and their TV neighborhoods through angle .003. A direct triangle
bound on blurred widths recovers the leading cost on the translated
core where independent pair optimization fails. Even optimizing all prices
in the two tests with simplex ceilings leaves every profile within
Euclidean width distance \(.3\sqrt{2(1-r)}\) of equality at every
radius, including after halving the Taylor allowance.

If either the value or equality statement fails, take a nonsimplex
minimizer of the ratio of candidate to simplex disagreement, jointly
over partitions and angles. The same candidate satisfies exact slope
matching after scaling by the ratio, the mixed shape-curvature bound
and the doubled-angle budget against **every** balanced competitor.
This requires no optimality anchor at the doubled angle.
[Rank rounding and the ratio test, RR8–RR11](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)

For \(\theta=\arccos r\le .001\), that budget pays for a balanced
rounding at distance at most \(36\theta\) with perimeter excess at
most \(50\theta\). The original maximizer has linear regret at most
\(421000\theta\). For \(\theta\le10^{-48}\) the existing common
cuts therefore lie on a single component. The [axis separation argument](THREE_CELL_AXIS_SEPARATION.md)
uses three pure directions to control the exterior and junction.
[Sector escape SE1–SE3](THREE_CELL_SECTOR_ESCAPE.md) gives one
regular triple tie with three proper arms for \(\theta\le10^{-13}\)
under the two-step bound, and absorbs its displacement with the derivative sign for
\(\theta\le10^{-16}\). [Arm alignment AA1](THREE_CELL_ARM_ALIGNMENT.md)
extends the displacement argument through \(\theta=10^{-13}\).
For \(10^{-13}\le\theta\le10^{-9}\), [MR1–MR3](THREE_CELL_RATIO_REGRET.md)
use the two-step bound to give linear regret at most \(4200\theta\)
and three proper arms. With the derivative sign, the surface
comparison improves regret to \(17\sin\theta\) and yields rigidity.
[MR5](THREE_CELL_RATIO_REGRET.md#bounding-the-junction-sum-without-separation)
bounds the weighted trivalent junction sum without separation.
[NI1–NI3](THREE_CELL_NETWORK_INTERACTIONS.md) retain interactions
across the entire network. NI1 bounds the perimeter loss through
\(h=.008\). Under both comparisons, a local flux estimate then
excludes all additional junctions through \(\theta=10^{-8}\)
and yields rigidity. [DF1–DF3](THREE_CELL_DIRECTIONAL_FLUX.md)
control prices by translating the random rounding and integrate
the orientation error along a strip. [CPV1–CPV3](THREE_CELL_CENTROID_PENALTY.md)
give a planar inequality for any three masses, bounding the first
Hermite deficit by \(100/3\) times the perimeter excess plus
\(400\) times the squared Euclidean mass error. [SPK1–SPK3](THREE_CELL_SLACK_PACKING.md)
charge the two ends of each short path together, count centers
on a larger disk and propagate a curved boundary along each axis.
[GP1–GP3](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md) retain the
angular moments and combine Gaussian windows on the same jump
set. Under maximality and the two-step comparison alone this
gives \(Z<21.8\) through \(h=.008\), and a separate rounding
and flux argument gives \(Z\le1\) through \(\theta=10^{-6}\).
With the derivative sign, the improved path estimate excludes
arbitrary nonsimplex networks through \(\theta=1.75\cdot10^{-5}\).
[WD1–WD2](THREE_CELL_NESTED_WINNER_DISKS.md) use the first
filled slice in nested disks around a proposed misplaced winner.
The cost of assigning that label and the Gaussian density are
bounded at a common displacement. This gives one regular junction
and rigidity under the two comparisons through
\(\theta=2.35\cdot10^{-5}\), with no initial location or
network assumption. [CN1–CN2](THREE_CELL_CONDITIONAL_NORMALS.md)
retain the mean normal error on each interface type and improve
the planar centroid penalty coefficient from \(100/3\) to \(200/11\).
This gives rigidity under both comparisons through angle .00004.
[PPR1–PPR3](THREE_CELL_PRINCIPAL_PATHS.md) compare three paths
between the principal faces, controlling the endpoints by Gaussian
flux. After locating the junction they give cubic perimeter excess
and rigidity under both comparisons through \(h=\sin\theta=.0001\).
Every nonsimplex minimum-ratio witness satisfies
\(\arcsin(.0001)<\theta<\arccos(.9325)\).
The unrestricted intervals are unchanged.
[RR1–RR7](THREE_CELL_RANK_ROUNDING.md) · [Common cuts](THREE_CELL_REGRET_PHASE_CLEARING_AND_CUTS.md)

For all rates in the gap the two-step budget also excludes
three disjoint regions in \(B_{.05}\) each covering the triangle
\(\max p_i<.475\) under the same Gaussian score map. When the
boundary misses the closed triangle and the total degree is one,
exactly one component of its open preimage in the disk has
nonzero degree. Each component has diameter below
\(121\sqrt{1-r^2}/r\). The boundary and degree hypotheses hold
automatically at a worst witness with \(\theta\le10^{-48}\).
This degree count alone allows opposite signs within a component.
[Score multiplicity and degree, RR12–RR17](THREE_CELL_RANK_ROUNDING.md#how-many-regions-can-cover-the-central-scores)

The [sharpness test RR18–RR20](THREE_CELL_RANK_ROUNDING.md#why-improving-the-constant-alone-fails)
rules out removing the first-order rounding loss by tuning its
constant. A sharp fixed score rule with small linear regret must
give translated tripods on the model, allowing absent labels.
For smooth translation laws the pointwise determinant and
divergence test RR20 fails even with exact two-step slack and
balanced variations. A comparison coupling different receivers
of the same maximizer remains possible.

The [two-center comparison BC1–BC7](THREE_CELL_BALANCED_CENTERS.md)
and [shared predictor bound UC2–UC4](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md#charging-the-same-nearby-labels-twice)
give at most **one** balanced center in \(B_{.1}\) at enlarged
width \(\sqrt{8/5}\sqrt{1-r^2}\) throughout the gap. This upper
count needs no boundary or degree data. At \(\theta\le10^{-48}\)
the degree also gives existence there.

At an actual receiver in \(B_{.05}\) with all three scores
within \(10^{-4}\) of balance, the [shared predictor bound PM1–PM3](THREE_CELL_PREDICTOR_MASSES.md)
forces **each** conditional centroid length at standard deviation
\(\sqrt{3/2}\sqrt{1-r^2}\) above \(.069\) at a worst witness.
It uses the original labels to predict both endpoints, allowing
arbitrary unequal masses at the wider scale. Nonzero vectors
alone do not exclude a rank-one derivative.

The [directed posterior comparison PM8–PM12](THREE_CELL_PREDICTOR_MASSES.md#uniform-rank-of-the-winner-scores)
excludes rank loss at **all** widths between the actual and
enlarged scores for a worst witness throughout the gap, at
\(|x|\le.05\) and each score within \(10^{-4}\) of balance.
The scaled least singular value exceeds .01. With
\(\theta\le10^{-48}\) the degree test then gives exactly one
actual regular triple junction in the disk. In either LR2
triangle the component reaching the cuts consists of three
simple fixed-tag arms. [KC6](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md#binary-loops-at-arbitrary-length-inside-a-fixed-physical-disk)
excludes all other components in each triangle. Arm geometry,
exterior continuation and entry to the degree test at the
other rates require further estimates.

The [priced rank test PRJ1–PRJ7](THREE_CELL_PRICED_JUNCTION_RANK.md)
excludes singular adjusted triple ties at a worst ratio throughout
\(B_{.05}\). The [transport argument UC1 and UC5–UC8](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md)
gives **at most one actual triple tie** in \(B_{.005}\) throughout
the gap, with no boundary, degree or topology assumptions.
For \(\lambda=\sqrt{1-r^2}/r\le.0181\) the radius improves to
\(.1-5.2\lambda\). This removes opposite orientations as a way
to hide a pair in those disks. Proving that an arbitrary worst
witness must have a junction there and controlling the network
farther out remain open.

The [midpoint test MM1–MM4](THREE_CELL_MIXING_MULTIPLICITY.md)
counts ties on the **whole plane**. For \(h=\sqrt{1-r^2}\), use
the triangle slack at the actual geometric midpoint with flat
area divided by \(2\pi h^2\). A cost at most .0602 on each
union of two radius-\(4h\) disks centered where all source
probabilities are at least .17 gives at most one adjusted tie.
Sublinear lower growth of the same measure gives existence by
degree. For \(h\le1/2500\) existence already follows from SX.
Thus a total midpoint cost at most .0602 gives one regular
junction and three proper arms throughout the gap. This budget
remains open. RR12 uses a Gaussian weight and a different
middle label. A stationary six-sector example satisfies the
\(10e\) localization alone with a singular central tie.

The [receiver transfer RT1–RT3](THREE_CELL_RECEIVER_TRANSFER.md)
uses the original Gaussian two-step bound at a minimum-ratio
witness throughout the gap. It bypasses the flat budget. On
the circle of radius .14 a common low coordinate at the two
widths \(h,\sqrt{8/5}\,h\) gives at most one adjusted tie
inside. Omission of a label at each point of a compact annulus
and on each specified disk in its outer shell gives exactly
one regular junction on the plane and three proper arms.
The simplex passes these tests. AS1 derives them for every
worst witness at \(\theta\le10^{-23}\). Across the gap AS4–AS5 suffice
if, in a single regular frame, the linear gap of the assigned
label is at most \(8\cdot10^{-7}\) through radius .14 and
.00005 from there through radius five. Proving this fixed-disk
test for general worst witnesses remains open.

[Finite arms FR1–FR3](THREE_CELL_FINITE_ARM_RIGIDITY.md)
give an alternative without an initial alignment. At a nonsimplex
minimum-ratio witness, every adjusted triple tie within .00002
of the origin must reach another junction along an edge of
length below 20. This allows other junctions anywhere else.
Such a witness has Gaussian label distance above \(10^{-21}\)
from every simplex and first Hermite weight below
\(9/(8\pi)-10^{-45}\). These uniform bounds still leave
the comparison for more distant candidates open.

[Branching arms BA1–BA2](THREE_CELL_BRANCHING_ARMS.md)
rule out the acyclic case at \(h=\sqrt{1-r^2}\le .008\).
At a nonsimplex minimum-ratio witness, an adjusted triple tie
within .00002 of zero forces a cycle of length at most 44
in its component within intrinsic distance 22. Even without
the two-step estimate, the derivative comparison gives the
simplex if there is a genuine junction in this central disk
and the actual jump graph in \(B_{23}(0)\) is a forest.

[Rejoining arms RA1–RA3](THREE_CELL_REJOINING_ARMS.md) further
restrict the cycles at such a central worst-ratio tie. Cut the
component at a generic radius in \((21.1,22)\) and contract the
pieces left after deleting bridges. Either a cycle passes through
the tie, or before the first further branching in this tree some
piece with two incident bridges has distinct attachment points at
internal distance below \(6h\). A two-edge lens responsible for
this obstruction has perimeter below \(5h\) and needs exterior
source of its interior label near both endpoints.

[Conditional perimeter LP1–LP2](THREE_CELL_LENS_PERIMETER.md)
forces either a cycle through that tie or **at least two cycles**
in the cut component. [Collective perimeter CP1–CP2](THREE_CELL_CLUSTER_PERIMETER.md)
also allows general passages up to outer length \(.2h\).
[MP1–MP2](THREE_CELL_MIXED_PASSAGES.md) and
[LCH1–LCH2](THREE_CELL_LENS_CHAINS.md) cover lens chains.

[Two internal junctions NP1–NP3](THREE_CELL_NESTED_PASSAGES.md)
cover arbitrary mixtures of these lens chains and four-vertex
trivalent passages under the central tie, comparison and
no-cycle-through-tie hypotheses. Up to symmetry the latter
have a quadrilateral and a digon sharing an edge. A common
interior trace excludes physical perimeters from \(2.30h\)
through \(5h\) in the cut disk even without the central tie.
The corrected route estimate replaces the earlier logarithmic
length table. It needs at most two tags on each terminal route,
available from the exterior walks. The separate three-tag
length guarantee is withdrawn.

[Routing through arbitrary passages TVP1–TVP3](THREE_CELL_TRIVALENT_PASSAGES.md)
removes all restrictions on passages, including mixed valences.
At \(h\le .008\) with the two comparisons and an adjusted triple
tie within .00002 of zero, a nonsimplex maximizer must have a
closed boundary of an incident label **through that tie** in
the generic radius \((21.1,22)\) cut, even after separating
four-valent contacts along each tag. The boundary has perimeter
greater than \(14h\). By [SE2](THREE_CELL_SECTOR_ESCAPE.md)
this requires linear regret above \(1.5\cdot10^{-9}\) in every
simplex frame and first Hermite weight below \(9/(8\pi)-10^{-10}\).
By [MR2](THREE_CELL_RATIO_REGRET.md), for \(\theta\le10^{-9}\) sector escape is automatic under the
two-step bound. Excluding a trapped sector at larger angles and
forcing a sufficiently central tie remain open in general.

The [scalar exterior comparison SX1–SX14](THREE_CELL_SCALAR_EXTERIOR_GAP.md)
concerns the **existence** side of the degree argument. Throughout
\([.899,1)\) the full-label scalar alternative to degree entry must
be ordinary. Each adjusted contrast exceeds .01 in absolute value
somewhere in \([-4,4]\). All switches lie in \((-5,5)\), with
an explicit total count bound. [EF1](THREE_CELL_EXCLUSIVE_FIBER_CLOSURE.md)
confines the switches to \((-2.76,2.76)\) at \(r\ge .9335\) and
includes ordinary binary words with the same translated floor.
This removes even sparse infinite orders. The confinement proof uses a translated distance estimate
and sharp interpolation between two ties. In the actual plane
the union of all segments of length at most \(\sqrt{1-r^2}/r\)
joining top ties has Gaussian mass below .60 and below .71 in
every translate. For
\(0<\sqrt{1-r^2}\le1/2500\) the signed position identity and
short crossings exclude the entire scalar alternative. Every
maximizer then has an adjusted triple tie by degree. Locating
a preimage inside the UC1 disk and excluding finite repeated
scalar orders in the remaining compact band are open.

The [relative mass repair and finite-arm comparison FA1–FA7](THREE_CELL_WORST_RATIO_ARMS.md)
give a second boundary proof. At a worst witness with
\(\theta\le10^{-24}\), the unique regular junction lies within
\(8000\theta^{1/3}\) of zero and the three fixed tags reach
radius \(M=\sqrt{2\log(10^{-22}/\theta)}\). For
\(\theta\le10^{-30}\), no extra interface meets \(B_{M/2}\)
outside the selected arms. The bound controls mean-square
turning relative to the reference directions on the first
half-unit of each arm. It allows backtracking on short pieces,
an off-center junction and an unpaid tail in FA6. This is
conditional on the minimum-ratio witness throughout.

The [small-angle ratio exclusion WR1–WR10](THREE_CELL_WORST_RATIO_EXCLUSION.md)
continues the arms to infinity and absorbs the common shift,
including unbounded extra interfaces.
[Axis separation AS1–AS5](THREE_CELL_AXIS_SEPARATION.md) extends
the exclusion by cutting off the third label between pure rays
and using signed crossings to handle the junction displacement.
The argument needs no origin score estimate. Together with the
[uniform comparison UA1 and two-angle test UA4](THREE_CELL_UNIFORM_ARM_COMPARISON.md)
and [MS4](THREE_CELL_D900_STOPPING.md), the combined results
[MR3–MR5](THREE_CELL_RATIO_REGRET.md),
[NI3](THREE_CELL_NETWORK_INTERACTIONS.md),
[DF3](THREE_CELL_DIRECTIONAL_FLUX.md),
[CPV3](THREE_CELL_CENTROID_PENALTY.md),
[SPK3](THREE_CELL_SLACK_PACKING.md),
[GP3](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md),
[WD2](THREE_CELL_NESTED_WINNER_DISKS.md),
[CN2](THREE_CELL_CONDITIONAL_NORMALS.md) and
[PPR3](THREE_CELL_PRINCIPAL_PATHS.md) give a single-band test.
For \(0<t\le\arcsin(.0001)\), a failure anywhere at angles \(0<u\le t\)
would force a **strict** value failure at some \(t<u\le2t\).
A value comparison on that single band would suffice for
unrestricted uniqueness through angle \(t\). Such a comparison
at \(t=\arcsin(.0001)\) remains open.
The quadratic displacement bound in UA1 cannot hold at arbitrary
vertices, even for balanced fans (UA5).

The [oriented two-step comparison CY1–CY9](THREE_CELL_CYCLIC_TWO_STEP.md)
is exact at the simplex and keeps the same labels at all three
observations. Even optimizing one orientation per Gaussian
ellipse and keeping all returns fails on balanced central
relabelings. A position-dependent rule controls the discarded
term by simplex score regret. Sorting labels by the displacement
gives a Gaussian rectangle formula for the reference. Every
worst nonsimplex witness would have to satisfy the strict CY8
bound for all balanced competitors at twice the angle. Ruling
out that simultaneous shortfall remains open.

The [return comparison RC1–RC14](THREE_CELL_RETURN_COMPARISON.md)
shows why optimizing every displacement sign alone fails on
ordinary competitors arbitrarily close to the simplex. The
correction RC7 pays for changes one observation at a time,
charging their overlaps on the same pair laws. On every compact
band in \([.899,1)\), the deficit locally dominates the entire
return probability plus a positive multiple of score regret,
for balanced measurable planar assignments. The local radius
is unquantified. The sign of RC7 on the distant worst witnesses
remains open.

The [binary return split BR1–BR6](THREE_CELL_BINARY_RETURN_SPLIT.md)
gives an exact positive two-strip reserve on every individual
change and makes all three binary comparisons balanced in one
frame. The unpaid term in (BR5) is a conditional overlap charge
minus the signed interactions of different label transfers.
The three binary deficits and the strips are jointly available.
A shifted junction precludes reserving a fixed positive fraction
of the binary deficits uniformly as the correlation tends to one
for arbitrary partitions in these frames.

The [moving binary comparison SW1–SW15](THREE_CELL_MOVING_BINARY_COMPARISON.md)
pays for translating the common reference by matching swept masses
in one rotation. On \([.899,1)\) it absorbs all interactions
internal to the outgoing cones \(s\ge15h,\ |u|\le s/2\),
\(h=\sqrt{1-r^2}\), on the respective incident label pairs.
The transfers there may be fragmented. Under (SW1) and
\(|p|\le1/2\), the stated inner weighted area condition with
confinement gives strict comparison, including the moving
junction example of (BR6) at sufficiently small noise.
For \(|p|\le.1\), (SW11)–(SW15) permit all three labels
in those exterior cones, by coherently recoloring each spectator
set and paying for the three resulting binary mass changes.
On \(8h\le s<15h\), incident changes still enter the inner
integral but spectator changes already provide a reserve.
Without confinement, (SW9) retains every term involving
the remaining changes. Automatic control of this signed
remainder for arbitrary worst witnesses is open.

The [internal cut inequality ILC1–ILC8](THREE_CELL_INTERNAL_CUT.md)
applies to actual balanced maximizers for **all** \(0<r<1\).
Every subset occupying at most half a cell sends more than
\(1/54\) of its escaping probability to the same cell, for
positive subset mass. In the active plane each label support
is connected after enlargement by radii \(5h/2+h^2|x|\).
On \([.899,1)\) the spectator material in (SW11) must send
more than \(1/400\) of its escape probability to exceptions
of its own label, if it has positive mass. These conclusions
still permit closely spaced components. (ILC8) bounds the
relative disagreement cost of arbitrary mass changes by
a sharp multiple of total variation from balance.

The [junction alternative JA1–JA10](THREE_CELL_JUNCTION_ARCLENGTH.md)
applies throughout \([.899,1)\) to every actual planar maximizer.
Put \(b=\sqrt{(1-r^2)/r}\). A nonempty set of genuine junctions
in the centered disk of radius \(.1\), of diameter at most
\(b/1000\), either consists of one quantitatively nondegenerate
junction or sends an edge shorter than \(25b\) to another
junction outside the set. This excludes isolated short lenses
and isolated rank-one junctions with long outgoing arms.
[SJ1–SJ4](THREE_CELL_SHORT_JUNCTION_NETWORKS.md) extend this
alternative to radius \(.09/h\) at \(0<h\le .008\). In that
range a uniform bound on triple ties per noise-scale disk
reduces every connected group with sufficiently short steps
to one ordered chain of bounded size. Each nonsingleton
group contained in the disk forces an outgoing edge of length
between \(\delta b\) and \(25b\). The lower scale \(\delta>0\)
is existential. Paired paths pay for both span and opening in
the GP1 budget. Networks with intermediate edges remain possible.

[CF1–CF4](THREE_CELL_COLLECTIVE_RELABELING.md) use the
interactions of disjoint disks in a single finite relabeling.
For \(h\le .008\) in the same disk, chains joining adjusted
triple ties by chords of length at most \(.10b\) have diameter
below \(23.24b\) and cannot wind around an omitted disk of
radius \(.90b\). Even with steps up to \(.12b\), three such
paths from one start cannot all reach distance \(1.68b\)
while staying pairwise separated by \(.28b\) outside its
open \(.28b\) disk. These exclusions require only maximality.
The numerical step bounds do not supply the ordered-chain
conclusion of SJ2.

[EM1–EM4](THREE_CELL_EARLY_MERGERS.md) allow these paths to
merge arbitrarily. Every connected group at step \(.12b\)
in the same disk admits a cover by radius-\(.28b\) disks.
In any spanning tree of the center contacts, at most one
site three or more steps from both ends of a longest path
supports a branch off that path. At \(h\le .004\) there is
none six or more steps from both ends. Away from the ends,
overlapping covering disks on the path have index gap at
most six. Thin multiple traces inside the cover and larger
gaps between groups remain possible.

[ST1–ST6](THREE_CELL_SIGNED_TRACE_CHAINS.md) bound the
integrated inverse spans of returning interfaces. For
\(0<h\le .008\) in the same disk, count ordinary connectors
by arclength and passages with two exits by chord length.
A chain extending \(25b\) each way from an attachment needs
a passage of diameter greater than \(.01b\), and its sum of
squared passage diameters exceeds \((.054b)^2\). The interior
of a passage may branch arbitrarily. Every compact jump
component encloses more than \(2.23b^2\) and cannot be a closed
chain of such passages of diameter at most \(.01b\). The
same comparison forces a connected core of diameter at most
\(.002b\) to be one trivalent vertex when all exits continue
disjointly for \(25b\) through passages of diameter at most
\(.00025b\). Cycles with shorter continuations remain open.

[PF1–PF3](THREE_CELL_PRINCIPAL_FACES.md) remove the no-cycle
hypothesis of TVP1 for \(0<h\le .0001\). Under both minimum-ratio
comparisons an adjusted tie within .00002 of zero suffices for
rigidity. For \(.0000174\le h\le .0001\), even without a central
tie, clipping at a generic radius in \((10.99,11)\) and absorbing
minor faces deletes less than .000262 Gaussian length and leaves
three paths between two vertices. With the central tie, the other
vertex is beyond radius 3.18 and all three original incident
faces reach infinity. [PPR1–PPR3](THREE_CELL_PRINCIPAL_PATHS.md)
remove the location hypothesis throughout this range under both
comparisons. Locating the tie for larger noise remains open.
PF4 gives a balanced deformation with three proper arms whose
junction misses that disk despite perimeter excess below .00016.
It tests the geometric bounds alone.

## The .920 checkpoint

[GPW1–GPW2](THREE_CELL_GRAM_PRICES.md) cover the entire checkpoint.
The following component tests give alternative exclusions, some
of which also apply above .92.

Dimension reduction applies to the actual maximizers. Use the same
label order and physical frame for all probes of the resulting planar
partition. Let \(p(t)\) be its width law. Write the two exact physical
moment vectors as \((x_a,y_a-x_a,-y_a)\); order the first vector by
label permutation and retain that order for the second. The first
pair lies in the support polygon of the original D900 moment.
The second and the angular data must come from this same partition.
[Dimension reduction for contact maximizers](GAUSSIAN_FIRST_CONTACT_SLOPE.md)
· [Physical probe definitions](THREE_CELL_D900_JOINT_MOMENT_0920.md)
· [First-probe support](THREE_CELL_D900_EXTERIOR_0892.md).

On [.9025,.920], [SH1–SH5](THREE_CELL_SPECTRAL_HEADS.md) apply
to every competing planar partition via its aligned arcs. The
second-degree excess is at most .98 times the first-degree loss.
A nontripod therefore needs higher-degree recovery in one of 16
explicit inequalities. The unconditional CRM3 prefix cutoff fails
for a balanced two-shell example. SH5 uses a shared radial and
angular penalty to exclude the formal SH4 example for ordinary
and aligned spectra at its moments. Controlling the 16 rows for
a common width law remains open.
[DO1–DO5](THREE_CELL_DISK_ORIENTATION.md) charge the larger
width deviation at each pair of radii. Every competitive nontripod
has pairwise acute disk excess vectors at all cuts in [.12,.46]
through .92, and [.16,.23] through .95, starting at .9025.
All two-shell width laws and the stated relative neighborhoods
are excluded through .95. The asymmetric bound alone still admits
a losing 48-shell profile.
[DP1–DP5](THREE_CELL_DISK_POLYNOMIAL.md) force the same signed
Laguerre projection above .108 times the square root of the weighted
width energy through .92 and .010 through .95. The bound also
prices the gain. A signed fifth-degree test excludes one formal
rank-one spectrum, but another passes the row-16 relaxation.
A two-cut angular price excludes the DO5 example at .92.
[IP1–IP5](THREE_CELL_INTERLACED_PROBES.md) require a positive
dot product between odd and even Laguerre probes through .925.
Up to .92 at least three of the first 54 radial coefficients
must be nonzero, excluding both DP examples. Three indices can
pass all separate signed tests (3) on harmonics one and two in
the formal model. A shared-width bound excludes this example.
[RHT1–RHT5](THREE_CELL_RADIAL_HEAD_TRANSFER.md) characterize
the full family of joint IP5 tests. Redistributing energy in the
third harmonic alone permits a positive formal row 16 while
preserving every radial coefficient and all blocks through degree
ten. A comparison with smooth reference profiles excludes all
actual widths satisfying the two radial tests (3) around these
same moments throughout [.9025,.92], in every label direction.
RHT5 removes the residual energy condition using 64 different
radial measurements and monotonicity of both smoothed indicators.
[JWP1–JWP2](THREE_CELL_JOINT_WIDTH_PRICES.md) compare the
combined IP5 tests with one law of sine moments. Numerical row 16
remains positive. Conditional balance for pairs of widths excludes
this row for all nonconstant balanced profiles on eight or twelve
equal-mass annuli, with arbitrary real triples. Equation (4) prices
the remaining variation inside annuli for general widths.
[PMT1–PMT3](THREE_CELL_PANEL_MOMENT_TRANSFER.md) give strict
aligned bounds on eight equal-mass panels through .93 and four
through .95, starting at .9025. Finite signed Hermite moment tests
extend these bounds to measurable profiles and exclude SH2 row 16
under the stated tests and first-degree hypothesis. Uniform
transfer for all measurable widths reduces a quantitative aligned
bound to (5) on one finer partition satisfying (7). That finite
price remains open.
[PRC1–PRC3](THREE_CELL_POSITIVE_RADIAL_COMPRESSION.md) replace
that mesh by a different sufficient price in 15,656 weighted
width triples through .92 or 31,118 through .95. The weights
are fixed across the band. Conditional averaging controls all
angular harmonics at once. The comparison excludes the DO5
48-shell example and a neighborhood in the measured averages.
The sign of (3) on the full realizable set remains open.
[BWP1–BWP3](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md) allow
arbitrary radial dependence on [.9025,.92]. One integrated
width rounding cost at most .004 E suffices for exclusion.
At .92 the threshold .0069 E suffices for row 16 under the
SH2 lower bound. Six systems on a finer width grid would remove
the cost hypothesis at reserve .043. Their feasibility remains
open. At .92, a pair law obstruction rules out carrying the
coarse .049 reserve to this mesh.
[GPW3](THREE_CELL_GRAM_PRICES.md) excludes SH2 row 16 for every
actual balanced width law under the SH2 lower bound on D. The
band proof bypasses the signs of the other rows.

The first-head comparisons below have overlapping domains. The
last row also covers the complement of the earlier comparisons.

| Case on \([.892,.920]\) | Status and remaining condition |
| --- | --- |
| All circular masses are \(1/3\) almost everywhere | **Proved.** Circular rearrangement and its strict equality case give the simplex. [Equal-width rigidity](THREE_CELL_D900_EXTERIOR_0892.md#unrestricted-optimality-through-892) |
| \(y_1\ge.21035\), or the first pair lies in the exact far-corner triangle | **Proved**, for every second head and every angular arrangement. [Binary cap](THREE_CELL_D900_BINARY_CAP.md) · [Complete far corner](THREE_CELL_D900_CORNER_COMPLETE_0920.md) |
| \(x_1\ge.138\) | **Proved**, every feasible \(y_1\), second head and ordinary angular arrangement. [Western wedge and joins](THREE_CELL_D900_FINAL_WESTERN_WEDGE_0920.md) |
| \(y_1\ge.115\), or \(x_1\le.115,\ y_1\ge.105\) | **Proved** for every second head and ordinary angular arrangement. [Simultaneous upper strip SP92](THREE_CELL_D900_SIGNED_BAND_0920.md) · [Earlier \(.125\) strip](THREE_CELL_D900_FAR_WEST_125_0920.md) |
| \(.124\le x_1<.138\) and \(y_1\ge.0862\) | **Proved**, from the upper part of original root 249 and all of original root 250. [Root 249 upper comparison](THREE_CELL_D900_RESIDUAL_ROOT249_UPPER_0920.md) · [Root 250 floor](THREE_CELL_D900_RESIDUAL_ROOT250_FLOOR_0920.md) |
| \(b_1\le.001\) or mean circular mass discrepancy at most .0005 | **Proved** with arbitrary width excursions. [IB92 and quantitative planar stability IS92](THREE_CELL_D900_INNER_0920.md) |
| Any first pair outside these cases | **Proved** by [GPW1–GPW2 and the lower interval](THREE_CELL_GRAM_PRICES.md). [Guarded binary region](THREE_CELL_D900_BINARY_ANNULUS.md) gives another special case. |

Outside the direct first-head covers, a candidate lies in the ordered
support polygon with \(b_1>.001\). In particular \(x_1>.001/\sqrt6\)
since \(b_1^2=2(x_1^2+y_1^2-x_1y_1)\le6x_1^2\). Apply
the remaining tests below to the same candidate in each window.

| Remaining \(x_1\) range | Necessary \(y_1\) range |
| --- | --- |
| \(.001/\sqrt6<x_1\le.115\) | \(x_1/2\le y_1\le2x_1\) and \(y_1<.105\) |
| \(.115<x_1<.124\) | \(x_1/2\le y_1<.115\) |
| \(.124\le x_1<.138\) | \(x_1/2\le y_1<.0862\) |

The [exhaustive residual frontier](THREE_CELL_D900_RESIDUAL_FRONTIER_0920.md#remaining-roots-after-the-compact-core-and-upper-strip-comparisons)
lists 22 four-dimensional roots before the SP92 and IB92 cuts, retaining the relative
second-head constraint (RF1). Apply other tests on
the same assignment within those roots.

The [five western common moment ellipsoids](THREE_CELL_D900_WESTERN_MOMENT_BALL_0920.md)
exclude all compatible profiles in their exact two-probe neighborhoods
inside these windows.

A candidate at or above the simplex value in those windows must have a
width below \(1/4\) on a set of positive radial measure.
The [joint affine support](THREE_CELL_D900_NORTH_ATLAS_0920.md#one-affine-support-through-the-unclassified-range)
also constrains its second head. Its quarter-width exception debit must
reach the right side of (QF4).
It must also evade the two-end .28 debit comparison and the direct
mixed palette comparisons below. These restrictions apply to the
same width law before imposing stationary winner or slope conditions.

### Tests on the same candidate

These conditions can be imposed on any applicable remaining branch.
The direct rows exclude every ordinary angular arrangement of the
listed balanced widths, except where a measured angular hypothesis
is explicitly included. The oriented winner, radial mean, annular switch, shared spectral and dilation rows
use the maximizing or right-contact hypothesis. Rows with upper endpoints beyond .920
cover their stated families throughout those intervals.

| Comparison | Rates | Exact sufficient condition |
| --- | --- | --- |
| [Adaptive pilot price (PA1–PA7)](THREE_CELL_D900_ADAPTIVE_PILOT_PRICE_0920.md) | \([.892,.920]\) on the first rectangle, \(.920\) for the stated quadratic sublevels without the rectangle | Complete pilot fibre and boxes, negative sublevels, and sharp-matrix transport on two full-first-rectangle products. |
| [Common radial and angular price cover](THREE_CELL_D900_ADAPTIVE_PRICE_COVER_0920.md) | \([.892,.920]\) | The entire first-head ray rectangle, for every second head. Includes arbitrary balanced widths and all ordinary angular arrangements. The endpoint comparison applies to the complete corresponding part of the exact polar moment body with its \(10^{-6}\) value error. |
| [First-ray bridge](THREE_CELL_D900_NORTH_POSITIVE_0920.md) and [extended negative ray](THREE_CELL_D900_NORTH_NEGATIVE_0920.md) | \([.892,.920]\) | Every compatible second head over \([.208,.229]\times[.125,.140]\), and every compatible \(x_2\le0\) head over the larger \([.201,.233]\times[.125,.166]\). |
| [North first-head atlas](THREE_CELL_D900_NORTH_ATLAS_0920.md) | \([.892,.920]\) | Every ordered first head with \(y_1\ge.196\) up to the binary cap and every compatible second head. At .920 the exact polar value error is included in the certified upper. |
| [Width hulls](THREE_CELL_D900_WIDTH_HULLS_0920.md) and [anchor AL17](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#a-complete-radial-moment-neighborhood-of-the-low-ray-anchor) | \([.892,.925]\) | Membership in a rational hull, applicable width neighborhood, or the AL17 trace and anchor test. The additional weighted winner tubes have the separate stated hypotheses. |
| [TT1–TT2](THREE_CELL_D900_TILTED_TRACE_0920.md) | \([.892,.920]\) | \(G(p)\le0\) or distance at most .13 in ordinary width \(L^1\) from the exact high-trace law. |
| [TE1](THREE_CELL_D900_TWO_END_TRACE_0920.md) | \([.892,.920]\) | At least one of the three exact prices satisfies \(G_j(p)-N_j(p)\le.0009\), with the radial covariance \(N_j\) on the same candidate widths. |
| [Two-probe relative chord (TP1–TP3)](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md) | \([.892,.920]\) | \(X_{r_k}(p)\le-(\tfrac{7}{1000}b_1^2+\tfrac{7}{2000}b_2^2)\) at the nine rates \(r_k=.892+.0035k\), for the same balanced width law. The join needs no absolute chord allowance. |
| [CB5–CB6](THREE_CELL_D900_CYCLIC_WIDTH_BAND.md) and [MC1–MC5](THREE_CELL_D900_CYCLIC_MOMENT_FIBRE.md) | \([.892,.995]\) for the cyclic law, \([.892,.997]\) for the high-trace MC law | The stated width ball, the shared cyclic finite predicates, or the three bounded linear errors around one of the two exact MC references with the recorded degree schedule. |
| [Fixed first probe and effective small-width basin](THREE_CELL_FIXED_D900_WIDTH_BASIN.md) | \([.892,.920]\) for the fixed D900 cone and absolute probe ball; \([.88,.95]\) for the weighted small-width basin and the varying-probe balls | Any balanced width law with \(|\beta|^2\le E_\ell/54\) or \(|\beta|\le10^{-12}\) by the [compact-core comparison](THREE_CELL_D900_COMPACT_CORE_INNER_0920.md); FB3 with \(\|p-p_*\|_\omega^2\le10^{-715}\) or the stated slab probe radius for the wider band. |
| [Signed width floor with exceptions](THREE_CELL_SIGNED_WIDTH_FLOOR.md) | \([.892,.930]\) | Each width is at least .28 almost everywhere, or the two-end debit \({\cal C}_r(p)\) fits the stated slab reserve. The sharper midpoint (SF2) yields the full extension from .920 to .930. All physical heads and angular realizations are included. |
| [Rotation-chain comparison near the half-binary palette](THREE_CELL_HALF_BINARY_ROTATION_CHAIN.md) | \([.892,1)\) | At each radius one width is at most \(\epsilon\), the other two are within \(\eta\) of \(1/2\), for the three stated pairs \((\eta,\epsilon)\). HR1 allows marginal error \(1/4000\) and covers a total variation neighborhood of radius \(\arccos(r)/2000\) for balanced laws. The small label can vary arbitrarily with radius. |
| [Rotation-chain comparison for a dominant width](THREE_CELL_HALF_BINARY_ROTATION_CHAIN.md#narrow-bands-of-dominant-widths) | \([.892,1)\) | The largest width lies in one of the specified overlapping bands starting at .80. The largest label and both smaller widths may vary with radius. HR4 allows marginal error \(1/4000\) and includes zero smaller widths. |
| [Quarter-width comparison with common angular moments](THREE_CELL_QUARTER_WIDTH_COMPATIBILITY.md) | \([.892,.920]\) | Every width is at least \(1/4\) almost everywhere, or the extended relative excursion debit fits (QF4). The comparison uses the same labelled angular assignment in the width and moment bounds. |
| [Quarter-width cross-regime exception comparison](THREE_CELL_QUARTER_WIDTH_SWITCHES.md) | \([.892,.920]\) for the composed debit test | The QF4 exception debit after subtracting the QX5 reserves is below its comparison margin. The reserves use the same regular, nearly binary and dominant widths and the same missing-label distribution. Arbitrary widths outside those three regions are allowed. |
| [Mixed equal-thirds and half-binary palette](THREE_CELL_D900_MIXED_WIDTH_CONTINUATION.md) | \([.892,.920]\) | Each circle can use either equal thirds or any permutation of \((0,1/2,1/2)\). The radii using each palette and the missing label can vary arbitrarily. MHP1 includes a width total variation neighborhood of such laws. |
| [Mixed equal-thirds and variable equal-pair widths](THREE_CELL_MIXED_EQUAL_PAIR.md) | \([.892,.920]\) for the variable family, \(r=.920\) for the wider fixed-parameter test | At each radius choose equal thirds or any permutation of \((c,(1-c)/2,(1-c)/2)\) with \(c\in[.24965,.24985]\) varying by radius. At .920 one common \(c\in[.220,.221]\) can be used on all nonequal radii. Every ordinary angular arrangement is covered. |
| [Local relative comparison](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md) | \([.90,.95]\) | \(\gamma_2(A\ne T)\le10^{-260}\) in the B12 moment alignment. The radius is \(10^{-135}\) on \([.90,.91]\). |
| [Oriented winner and annular price](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md) | \([.918,.922]\) for the first oriented winner test, \([.91999,.92001]\) for the annular test | An actual score winner with the measured oriented probes and the corresponding local label occupancies. The annular test couples the same labelled centroid and damped dipole to one stationary price. AW2 also bounds the shared first-residue Gram entry whenever the radial predicates hold, without imposing a centroid orientation. |
| [Radial mean winner test](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md#radial-mean-separation-forces-a-pure-core) | \([.892,.922]\) for AW4–AW5 | Excludes all angular realizations when a label has positive core mass, another label has annular occupancy at least .78, and their mean score drop exceeds .087. In a strict score-drop region AW5 is an affine restriction on these same mass variables. |
| [Same-angle annular switch](THREE_CELL_D900_TWO_ANNULUS_SWITCH_0920.md) | \([.892,.922]\) for the numerical gates | Opposite majority labels in the two annuli and \(-q'(.295)>.35\). At .90 occupancies this excludes all score winners. At .84 it excludes the shared odd Gram diagonal sum \(\le.000445\) on the four stated signed radial probes. |
| [Width-aware annular winner](THREE_CELL_D900_TWO_ANNULUS_SWITCH_0920.md#count-the-angular-derivative-on-the-same-widths) | \([.892,.922]\) | WA2 couples the annular occupancies and mean score secant with a derivative budget computed from the actual source widths. All angular realizations of the .79 fixture and its \(10^{-6}\) width neighborhood fail the gate. The sharper universal bound also excludes all angular realizations of the earlier .84 fixture. |
| [Four-fifths linked collar](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md#circular-occupancy-with-variable-companions) | \([.892,.922]\) | The centered mixed radii in \((0,.04)\) whose doubled-radius occupancy of the same label is at least .8 cannot have linked logarithmic measure above \(4.77\) in a global maximizer. |
| [Shared spectral and moment exclusions](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md) · [AL27–AL28](THREE_CELL_D900_PROFILE_MOMENT_FIBRE_0920.md) | AL27–AL28 on \([.892,.92006]\), other regional intervals in the sources | A right-contact spectrum, with its one-sided derivative condition, in the stated measured joint angular-radial region. |
| [Finite balanced radial relabeling](THREE_CELL_PURE_RADIAL_RELABELING.md) | \([.892,.944]\) for the explicit two-ring neighborhood | All angular arrangements of balanced width laws at summed radial \(L^1\) distance at most \(10^{-5}\) from the stated family with \(\lambda\in[.04,.08]\). An ordinary balanced competitor improves stability by more than \(5\cdot10^{-5}\). The paired averaged first-order test on those two slices still passes. |
| [Common-sector replacement of a pure shell](THREE_CELL_PURE_SHELL_SECTOR_REPLACEMENT.md) | \([.892,.944]\) | On any radial set \(H\subset[.5,.7]\) that is pure with equal masses of two labels, the oscillation of the exterior radial score contrast at most \(\nu(H)/4\) suffices to exclude maximality. The result includes every pure tag order and every compatible exterior angle assignment, with a robust summed width \(L^1\) neighborhood of radius \(\nu(H)^2/20\). |
| [Auxiliary Gaussian shell replacement](THREE_CELL_AUXILIARY_SHELL_BACKTRACKING.md) | \([.892,.920]\) for the adjacent near-pure core, \([.892,.944]\) for four separated core intervals, and the stated scaled families reaching 1 | The alternating tag conditions are on measured radial widths. Balanced ordinary replacements use an auxiliary Gaussian coordinate and cancel signed radial pressure through one or several exact radial moments. The conditions include all angular arrangements. |
| [Relative nodal interpolation](THREE_CELL_RELATIVE_NODAL_COMPARISON.md) | \([.88,.95]\) | Arbitrary balanced radial widths admit a finite upper comparison with a within-panel variance loss and an error relative to the width deviation. The finite energy sign remains to be verified. |
| [Joint second Hermite weight](THREE_CELL_JOINT_SECOND_HERMITE.md) | Positive rates for the width cap, \([.892,.920]\) for the tangent join | The linked radial and angular moments give \(W_2<.259\) for any aligned widths. A finite spectral example explains the remaining limitation of the rate and perimeter anchors. |
| [Binary product pinning](THREE_CELL_BINARY_PRODUCT_PINNING.md) | \(0<r<1\) subject to the stated geometric and scale guards | Ordinary binary transfers and separated ray-pair transfers admit a fixed-physical-radius comparison. Soft quadratic tapering fails even for binary transfers. |
| [Matched tangential weights](THREE_CELL_MATCHED_TANGENTIAL_WEIGHTS.md) | \([.892,1)\) | Every ordinary planar change supported in the centered disk of physical radius \(4\cdot10^{-5}\) strictly decreases stability unless null. With balance the disk and the exterior tripod may also be translated together. The relative FP4 bound holds under the stated scale guard. |
| [Mixed-tag product pinning](THREE_CELL_MIXED_TAG_PRODUCT_PINNING.md) | \([.892,1)\) with compact radius \(10^{-8}\), \([1/(1+10^{-9}),1)\) with radius \(1/40000\) | An actual maximizer with one exact simplex exterior is the simplex. At the higher rates, exact spectator-cell agreement plus one bounded binary end also suffices. No topological hypothesis is imposed. |
| [Single-cell exterior](THREE_CELL_SINGLE_CELL_EXTERIOR.md) | \([.892,1)\) with spectator radius \(1/(2\cdot10^8)\), and \([1/(1+10^{-9}),1)\) with spectator radius \(1/80000\) | One actual maximizing cell agreeing with a centered obtuse wedge outside the disk determines the full simplex. Under tagged cone confinement, thinness of the two arms incident to one label suffices with the stated radius and noise bounds. |
| [Reflected slope propagation](THREE_CELL_REFLECTED_SLOPE_PROPAGATION.md) | \(r\ge.9\) with the stated stationary pressure and positional guards | On an exactly reflected graph, one intrinsic collar bounds the slope on the full exterior. RP8 has explicit noise-scale constants and only requires coarse positional confinement on the unobserved tail. |
| [Acute interface corners](THREE_CELL_ACUTE_INTERFACE_CORNER.md) | \(0<r<1\) | Two incident, distinct-tag arcs in the specified physical disk violate stability if they have long fixed-tag collars and retain the acute secant comparison over the first four noise scales. |
| [Finite local auxiliary swaps](THREE_CELL_LOCAL_AUXILIARY_SWAP.md) | \(0<r<1\) | XS1–XS3 give an affine score and occupancy inequality for actual maximizers. Directed replay of two specific ordinary reconstructions gives improving swaps throughout [.892,.920]. |
| [Reciprocal angular impurity](THREE_CELL_RECIPROCAL_ANGULAR_IMPURITY.md) | \(0<r<1\); a directed physical annulus on \([.892,.920]\) | Actual maximizing widths and angular gaps satisfy the positive radial operator bound RIc. On \([.4,.5]\) physical radius it excludes \(.996\le p_i<1\) almost everywhere. In a certified binary disk, positive inner minority mass also forces mean minority width \(>.02038\) on the stated noise-scale annulus. |
| [Curvature, closed interfaces and shared score variance](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md) | No centered binary loop in \(B_{\sqrt2}\) for \(0<r<1\); additional tests on \([.892,.944]\) | The arbitrary-length loop exclusion uses the same-tag interaction and arclength chord bound. The annular score tests require third-label clearance or the common score chart, and an inner strict winner of the indicated label. |
| [Centered inball bound](THREE_CELL_SINGLE_TAG_INBALL.md) | \([.892,.920]\) | A balanced planar partition at least as stable as the simplex has more than \(1/4000\) Gaussian mass of other labels in the physical disk \(B_{.84}\), for each prescribed label. |
| [Sliced normal moments](THREE_CELL_SLICED_NORMAL_MOMENTS.md) | \([.892,.944]\) for FM10–FM11 | Local mass, guard mass and normal second moment of one label can exclude maximality without a graph, fixed tags or pointwise width bounds. The unresolved radial domains do not yet imply these probes. |
| [Projected interface multiplicity](THREE_CELL_PROJECTED_INTERFACE_MULTIPLICITY.md) | \(r\ge.90\) with the stated collar guards | FM1–FM7 exclude sufficiently extended thin multiple crossings, including a persistent spectator with changing adjoining labels, for actual planar maximizers. Short or thick lenses and automatic entry into the collar remain open. |
| [Dilation entry DC5](THREE_CELL_DILATION_CONICAL_ENTRY.md) | \([.90,.91]\) | An actual maximizer with \({\cal A}_b\le2.3\cdot10^{-9}\). No topology assumption. |

Positive upper bounds for relaxed objectives and formal spectra are
not known surviving maximizers. For example, the
[central shared-price obstruction](THREE_CELL_D900_CENTRAL_SHARED_CAPS_0920.md)
shows a loss from the common frozen price family even when the
aligned energy of an ordinary realizing sequence is far below the
simplex. The
[low-ray spectral obstruction](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#a-formal-obstruction-preserving-the-full-covariance)
keeps the prescribed separate frequency data but violates radial
realizability. Neither establishes an actual unresolved winner.

[The aligned-arc extremizer reduction](THREE_CELL_ALIGNED_ARC_MAXIMIZERS.md)
gives an attained balanced maximum of the independently aligned
comparison. On the checkpoint band its extremizers have continuous
widths, a common three-price response equation, and an explicit
Hölder modulus on compact annuli. This permits testing the
unrestricted aligned maximum in a smaller class of radial laws.
The extremizer has an analytic origin profile and finitely many
active-support changes on any compact annulus. The sign of the
maximum still requires a proof.

[The joint polar comparison](THREE_CELL_JOINT_POLAR_INTERPOLATION.md)
uses one ordinary assignment for energy, slope, integrated winner
tests and the original physical observations throughout the band.
Its uniform errors are below \(10^{-6}\) in the deficit and each
winner test and below \(10^{-4}\) in the slope comparison.
The complete first ray, its upper bridge, the extended negative ray,
the intermediate bridge, the lower and western joins, the two complete first-head columns and the full upper strip
are strictly excluded on this body. The comparisons pay the \(10^{-6}\) value error on each
exact realized moment vector.
The finite angular
sampling comparison (JP6) gives an alternative upper based on
shared label agreements and no additive angular truncation.
The [uncovered roots](THREE_CELL_D900_RESIDUAL_FRONTIER_0920.md) still require a complete upper comparison.

## A conditional comparison across the upper gap

[Sharp angular boxes and shared prices EAB1–EAB8](THREE_CELL_EXACT_ANGULAR_BOX.md)
give the exact three-label box disagreement \(3\ell^2+v^2/3\)
at the optimum for arbitrary slices with minimum width at least
\(2\ell\) and Euclidean width increment \(v\le .45\ell\).
A second estimate uses the cyclic order of low-cost points.
The integrated balance inequality (9) holds at finite noise without
any increment hypothesis. Sharing prices across three
circles recovers a positive multiple of \(\sqrt{1-r^2}\) against
the separate pair envelope on smooth varying equal-pair intervals
near one, including the translated core of AK3. Paying the full
excess over the tripod remains open.

[Uniform quadratic stability UQ1–UQ7](THREE_CELL_UNIFORM_QUADRATIC_STABILITY.md)
give absolute \(c,\delta>0\) such that at \(.9335\le r<1\)
a balanced planar partition at Gaussian disagreement distance
\(d\le\delta\) from the tripod orbit loses at least
\(c\sqrt{1-r^2}\,d^2\). The distance restriction drops out for
all sufficiently high correlations. A single fitted circle
joins an arbitrary core to the sharp exterior cost of restoring
balance. No width or score hypothesis is required here.
The constants are existential. Distant competitors in the
middle interval remain open.

[Angular tilt and radial bands AT1–AT6](THREE_CELL_ANGULAR_TILT.md)
allow arbitrary angular assignments on the entire upper interval.
For balanced planar partitions it suffices that the raw origin score
deviation and the mean positive shortfall of the smallest fraction
below .21 on each tested radial band of length \(h=\sqrt{1-r^2}\)
are below an absolute positive tolerance. This includes a uniform
width neighborhood and a Gaussian disagreement neighborhood of
size \(c h^2\) about a tripod. The constants are existential.
General entry remains open.

[Angular reversals OR1–OR6](THREE_CELL_ANGULAR_REVERSALS.md)
give a fixed angular neighborhood for every \(.9335\le r<1\).
Outside the arbitrary disk of radius \(10^{-5}h\),
\(h=\sqrt{1-r^2}\), require each change to be within
\(5\cdot10^{-5}\) radians of the ray separating the two labels
of that change, with origin score deviation at most
\(6\cdot10^{-9}\). Alternatively \(5\cdot10^{-9}\) radians
suffices without the score hypothesis. Neither angle shrinks
as \(r\) increases. Arbitrary angular fragmentation within
the cones is allowed. General entry remains open.

[Polynomial neighborhood PN1–PN6](THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md)
give an explicit local deficit throughout \(.9335\le r<1\).
For \(h=\sqrt{1-r^2}\), minimum tripod score regret
\(L\le10^{-130}h^{22}\) implies deficit at least
\(10^{-80}h^{20}L^{10/9}\) for every balanced ordinary planar
partition. The global angular comparison (6) also gives strict
optimality unless a tripod from weighted squared width error
\(Z\le10^{-190}h^{34}\) alone, allowing arbitrary angular
fragmentation. A displaced center and the signed balance term
(12) remove the local translation obstruction. The neighborhood
is small and general entry remains open.

[Origin scores OWC1–OWC5](THREE_CELL_ORIGIN_WIDTH.md)
replace the equal-thirds annulus by one vector measurement
throughout \(.9335\le r<1\). With \(h=\sqrt{1-r^2}\),
\(z(x)=P(hx)-\mathbf1/3\), \(d\nu=xe^{-x^2/2}dx\), the condition
\(|\int z\,d\nu|^2\le .04r\int x|z|^2d\nu\) suffices with
fractions at least \(1/6\) for \(h\le R<10.4\) and \(1/5\)
for \(10.4\le R<16\). The inner disk and far tail have no
pointwise condition. Equation (2) retains the angular loss
and quantifies width shortfalls for all partitions. Equation (6)
cancels the prices using at most three translated centers. Controlling
both the score and shortfalls for arbitrary maximizers remains open.

[Annular widths AWC1–AWC4](THREE_CELL_ANNULAR_WIDTH.md)
charge distributed changes at \(.9335\le r<1\) to one
noise-scale annulus, missing labels and an exterior correction
in (2). With \(h=\sqrt{1-r^2}\), equal circular thirds at
\(.1h\le R<2h\), a width floor \(1/6\) at \(2h\le R<10.4\)
and \(1/5\) at \(10.4\le R<16\) suffice for strict comparison
unless the partition is a tripod. The inner disk, far tail
and angular assignments are arbitrary. General entry remains open.

[Radial defect concentration RDC1–RDC4](THREE_CELL_RADIAL_DEFECT.md)
cover the whole middle interval under one concentration test.
For \(.9335\le r<1\), \(h=\sqrt{1-r^2}\), all balanced planar
changes to a centered tripod confined to radius
\(\max(.75h,.07\sqrt h,.00004)\) strictly lose unless null.
Condition (1) allows weighted exterior changes. The independent
test (3) uses actual angular mismatch and can also cover sparse
disconnected radial sets. Neither test is known for general maximizers.

[Quantitative junction area QJA1–QJA4](THREE_CELL_JUNCTION_AREA.md)
give a Euclidean cut penalty quadratic in the full changed area
for arbitrary bounded measurable changes. Integrating all disk
truncations gives (5) at every positive correlation and improves
the gain bound to \(O(hL^5)\) for \(p,h\le L\le.30\).
In the DAC numerical range with its exterior condition, disagreement
at most \(.002hp^2\) with the translated tripod from radius
\(\max(.05h,.065p^{2/5}-.45h)\) to the DAC outer radius suffices
for deficit at least \(.01hp^2\). The inner disk is free.

[Free disks and rings FAJ1–FAJ4](THREE_CELL_FREE_ANNULI.md)
compare arbitrary bounded changes of a translated tripod at
all positive correlations by a Gaussian mixture and reference
crossings. In the numerical range and exterior condition of DAC
below, the same disagreement tolerance is needed only on the
annulus from \(.17\min(p^{2/3},p/\sqrt h)\) to
\(.46+h\sqrt{20\log(1/h)}\) for deficit at least \(.006hp^2\).
The central disk is unrestricted. FAJ3 also allows several exceptional
sets with a common signed mass and a pair interaction term.

[Displaced cores DAC1–DAC5](THREE_CELL_DISPLACED_CORE.md)
price the return to balance outside any physical radius at
any \(0<r<1\). Multiple radii can share one angular cost.
For \(10^{-8}\le h=\sqrt{1-r^2}\le.01\) and \(h^3\le p\le.003\),
the exterior condition (1) and central gain and flux test (5)
give a deficit of at least \(.01hp^2\). The central test holds
within Gaussian disagreement \(.002hp^2\) of a tripod translated
by distance \(p\) on the disk of physical radius
\(.46+h\sqrt{20\log(1/h)}\). This allows pure central circles.
Verification of the tests for general maximizers remains open.

[Independent Gaussian paths for skew widths SCP1–SCP5](THREE_CELL_SKEW_PATH.md)
remove the projected mean test and all run conditions with a
smaller central tolerance. For \(.93\le r<1\), put
\(h=\sqrt{1-r^2}\), \(L=\sqrt{\log(10^{14}/h^4)/.43}\),
\(x=|X_{\rm plane}|/\sqrt2\). Require width deviation at most
\(.014h/3000\) through \(Lh\) except on a set of length at most
\(.00005h^2\) in \([0,Lh/5]\). Outside, each fraction at least
\(.115Lh/x+.037h\) suffices. Alternatively, deviation at most
.04 from \(Lh\) to 5 suffices with arbitrary widths beyond 5.
The BPC4 skew profile is excluded at its original parameters.
The required central control and the general case of missing
labels remain open.

[Balanced projections BPC1–BPC4](THREE_CELL_BALANCED_PROJECTION.md)
handle broad annuli without any repeated width strips for
\(.93\le r<1\). With \(h=\sqrt{1-r^2}\), project circular
deviations onto a common label disk of radius \(R=.014h/3\)
centered within \(.9R\) of zero. The disk must contain the
central deviations through \(x=Lh\) with \(L\) given there.
If the projected mean vanishes or satisfies (2), deviation
at most .25 everywhere or .04 through \(x=5\) suffices.
BPC1 gives a directional test for the center. The skew law
in BPC4 shows why ordinary balance does not ensure entry.

[Radial paths HAP1–HAP4](THREE_CELL_RADIAL_ANCHOR_CHAIN.md)
allow arbitrary width violations between controlled radii.
For \(.93\le r<1,\ h=\sqrt{1-r^2}\), require deviation at most
\(.007h\) below \(Lh\) in \(x\le5\), with \(L\) given there.
Elsewhere in the disk it suffices to have at most \(.05h\)
exceptional length per interval of length \(h\). Alternatively,
for \(h\le.2\), arbitrary widths are allowed on disjoint intervals
starting at \(b\ge30h\) of length up to \(.012b\) preceded by
controlled strips of length \(1.5h\), with deviation at most
\(.007h\) elsewhere in the disk. In particular the required set
can have length \(O(h\log(1/h))\) as \(h\to0\). The exterior
is arbitrary. Neither the central hypothesis nor the test (8)
for general runs is automatic.

[Clipped width flow CWF1–CWF5](THREE_CELL_CLIPPED_WIDTH_FLOW.md)
requires width control only on the fixed disk \(x=|X|/\sqrt2\le5\)
for **every** \(.93\le r<1\). With \(h=\sqrt{1-r^2}\), it suffices
that the Euclidean width deviation be at most
\(\min(.00625,.028h)\) there, or \(\min(.00625,.026h)\) outside
an exceptional set of length \(.00005h^2\) in the disk.
The exterior and angular fragmentation are arbitrary. At .98 this
allows .00557, or .00517 with exceptional length \(1.98\cdot10^{-6}\).
The radial Gaussian drift pays for the excess beyond the disk.
Equation (10) retains the angular gain on pairs meeting larger
interior exceptions. Proving the required sign there remains open.

[Relative width flow RWF1–RWF5](THREE_CELL_RELATIVE_WIDTH_FLOW.md)
gives strict comparison up to simplex symmetries for every
\(.93\le r<1\) if the Euclidean width deviation is at most
\(\min(.00625,.028h)\) almost everywhere, \(h=\sqrt{1-r^2}\).
No angular regularity or radial moment condition is required.
Through .98 this permits .00557. Alternatively impose only
\(.12h/T\) out to \(x=|X|/\sqrt2\le T=\max(12,2.4/h)\),
outside a set of length \(10^{-5}h^5\), with arbitrary exterior.
The second tolerance is at least .00197 through .98.
The argument controls excess level crossings of each cap score
and changes the Gaussian scale in the compatible quadratic form.
Neither width bound is automatic for maximizers.

[WT1–WT4](THREE_CELL_WIDTH_TRACE.md) give a quantitative comparison
for \(.93\le r<1\). Through .98 it suffices to have Euclidean
width deviation at most .00005 on the retained radii. For every
rate a Lipschitz bound .0001 in \(x/(1+x)\), \(x=|X|/\sqrt2\),
also suffices, with a noise-scale allowance for jumps as in (3).
The far tail and the exceptional set in (1) can be arbitrary.
The comparison retains angular compatibility across cap sizes,
including on small-amplitude examples where independent centering
loses the sign. Entry into either class remains open.

[RC1–RC4](THREE_CELL_RADIAL_CUTOFF.md) localize the amplitude test.
On the entire interval \([.93,.98]\) the bound .00005 is needed
only for \(0\le x\le5\) outside a set of length \(10^{-6}\).
The exterior is arbitrary. The proof pays the boundary cost from
Hermite degrees six and above, controlling the three low modes
separately. For higher rates RC1 gives a growing cutoff and
a shrinking amplitude condition. This still leaves the unrestricted
comparison open.

For an actual maximizer with two affinely separated cells,
[SB1–SB5](THREE_CELL_REFLECTED_SLOPE_BARRIER.md) give a different
test on \(.93\le r<1\). On just one outward height graph it
suffices to have slope within .16 of \(1/\sqrt3\) out to
horizontal coordinate \(\max(2,10\sqrt{1-r^2})\), equal to
2 at .98. Neither the other arm nor the tails need be checked.
The common height law forces reflection and a signed slope
comparison gives exact rigidity.

[RE1–RE4](THREE_CELL_REFLECTED_SLOPE_ENCLOSURE.md) remove the
slope hypothesis whenever a reflection through the origin exchanges
two labels and fixes the third. The graph equation charges the
integrated slope discrepancy between the junction and the observation.
For \(.93\le r<1\) this confines every outward slope to
\([.42,.735)\), sufficient for SB1. At all positive correlations
a nonsimplex maximizer must have trivial orthogonal symmetry up to
relabeling on its active plane.

The [cyclic slope comparison CSB1–CSB5](THREE_CELL_CYCLIC_SLOPE_BARRIER.md)
removes affine separation and the junction assumption. At \(.93\le r<1\)
it suffices that every oriented interface normal lie in its reference
cone of slope .04. Alternatively, in the coordinates of CSB4 it
suffices to have disagreement area at most .01 inside radius 10 and
the sector test of tolerance \(.07|X|\) from radius 5 to \(10/(1-r)\).
A signed flux estimate allows arbitrary exterior component counts.
It remains to force one of these conditions for an arbitrary maximizer.

[GD1–GD6](THREE_CELL_GAUSSIAN_DISTANCE.md) replace both position
tests by one Gaussian label distance. At \(.93\le r<1\) every
nonsimplex planar maximizer must have distance greater than
\(.0004(1-r^2)\) from every regular tripod and first weight strictly
below \(9/(8\pi)-5.5\cdot10^{-8}(1-r^2)^2\).
Six expanding disks control the tails and a balanced recoloring
excludes the third label in each exterior tube. Through .98 the
result supplies the cutoff \(8.62\cdot10^{-11}\) for CR6.
The comparison away from this neighborhood remains open.

## Routes tested against the whole remaining interval

- **Two boundary paths per arm suffice at a right contact.**
  [BP1–BP5](THREE_CELL_SIX_BOUNDARY_PATHS.md) exclude nonsimplex
  maximizers with \(S'_r(A)\le S'_r(T)\) and six ordered paths in
  wedges of half-angle \(30^\circ\) across a sufficiently large
  finite annulus. Each path keeps just one incident label. Pair
  changes, shared edges, extra junctions and backtracking are allowed.
  BP5 gives an explicit annulus and repair budget.
  Producing these paths at a hypothetical contact remains open.
- **One pair with exclusive fibers suffices.** At every positive
  correlation below one, any balanced global maximizer with two labels
  absent from one another's fibers in a single active direction is the
  tripod. [EF1–EF3](THREE_CELL_EXCLUSIVE_FIBER_CLOSURE.md) bound the
  limiting switches and force a finite continuous height by comparing
  the derivative at the innermost disappearing boundary in two ways.
  Thus every pair of a nonsimplex maximizer must share a positive
  measure of fibers in every active direction. Its normals on each
  pair interface must span the plane.
- **Overlap alone does not give the optimized sign comparison.**
  [AS5–AS6](THREE_CELL_ABSOLUTE_INTERFACE_SIGN_COMPARISON.md#as5-concentrating-the-twist-at-the-junction)
  give smooth arms with all these overlap and normal properties,
  no orthogonal symmetry and lower optimized normal stress
  simultaneously throughout the gap. These balanced examples
  lose stability. The stronger label-plane comparison still
  excludes them at a right contact.
- **One affinely separated pair suffices.** At every positive
  correlation below one, any global maximizer with such a pair
  is the regular tripod. [CL1–CL3](THREE_CELL_SEPARATED_COMMON_LEVEL.md)
  test the two scores at the same shifted height. A horizontal arm
  would force the common height distribution to have total mass
  greater than one. [AE3](THREE_CELL_SEPARATED_ANALYTIC_ENDS.md)
  gives reflection and [RE4](THREE_CELL_REFLECTED_SLOPE_ENCLOSURE.md)
  gives rigidity. A nonsimplex maximizer must have **all three pairs
  inseparable**. Excluding that possibility remains open.
- **Coefficientwise certificates for all correlations fail.** No fixed
  power series \(g\ne0\) with nonnegative coefficients makes every
  coefficient of \(g(\rho)(S_\rho(T)-S_\rho(A))\) nonnegative for all
  balanced \(A\). This includes every level of the \((1-\rho)^J\)
  hierarchy. A rotated far-wedge swap already breaks the \(\rho^2\)
  coefficient after normalization. The same failure occurs for two cells,
  where Borell's theorem holds. Any certificate for all correlations must
  therefore depend on \(\rho\) or exclude neighbourhoods of \(T\). The same
  swaps also rule out planar relative control of \(W_2\) by the
  first-moment deficit.
  [Coefficientwise certificate obstruction](GAUSSIAN_COEFFICIENTWISE_CERTIFICATE_OBSTRUCTION.md)
- **Numerical landscape at high correlation (exploratory, not a proof).**
  Smoothed volume-preserving threshold dynamics was run from 2940 planar
  starts at \(\rho=.90,.95,.98,.99,.995\). No start ended more than
  \(4.7\cdot10^{-5}\) above the simplex, which is the grid resolution.
  The only other critical partitions found are the lens, a two-junction
  partition and parallel strips. They lie about
  \(.12\)–\(.15\sqrt{1-\rho}\) below the simplex, and each moved to the
  simplex under perturbation. The strips become nearly neutral as
  \(\rho\to1\). The search samples only planar partitions on a truncated
  grid, so it gives no bound.
  [Threshold-dynamics map](THREE_CELL_THRESHOLD_DYNAMICS_MAP.md)

The [exact score-rounding laws](THREE_CELL_EDGE_EXACT_ROUNDING.md)
give the three binary-edge marginals and a balanced compact repair.
Coarse simplex proximity and an \(O(\theta)\) integrated correction
would then give a balanced perimeter entrance for the rounded
partition. The integrated correction remains open.

## Three missing implications

1. **Extend the comparison above .9335.** On \([.9335,.935]\) only
   \(\sqrt E>.00028\) remains. [RF2 and RF4](THREE_CELL_REFINED_WIDTHS.md) use a
   refined width grid through .9335. Search pair prices at the next rate
   with [the recorded search](search_three_cell_gram_prices.py).
2. **Control angular compatibility beyond the aligned comparison.**
   The aligned-arc upper has a positive witness at .9613.
   [WAP1–WAP5](THREE_CELL_WEIGHTED_ANGULAR_PRICES.md) exclude
   its amplitude family and give a joint test (2) for arbitrary widths.
   The missing step is to choose noise weights and radial probes that
   force a contradiction for every remaining worst ratio, or control
   the cost of changing its widths in (10).
   [WT2–WT3](THREE_CELL_WIDTH_TRACE.md) recover the sign under
   an integrated cubic and fourth-order error test near equal
   widths. Extend the cap transfer to pairs with a disappearing
   label or exclude those pairs using the winner equation. The common
   polar body retains one ordinary partition across all probes.
   The signed width-row tests QX6–QX8 retain the ordinary balance
   terms and the width-dependent reserves for nearly pure and
   nearly binary interactions. The common-latent allocation gives an
   additional actual-angular reserve when such radial groups coexist.
   The required global sign after both corrections remains open. A priced extremizer route needs
   a continuum response enclosure and complete active-set coverage.
   The shared impurity estimate covers cross-regime interactions with
   varying widths. A uniform estimate paying the residual debit when
   the groups do not coexist, or approach pure endpoints, is missing.
   [Width-dependent impurity reserve](THREE_CELL_LATENT_GROUP_IMPURITY.md)
   [Latent angular reserve](THREE_CELL_LATENT_TRIPLE_ANGULAR.md#explicit-radial-scale-for-distinct-group-triangles)
3. **Extend automatic near-one entry.** [MT1–MT3](THREE_CELL_NEAR_ONE_MULTISCALE_TILT.md)
   charge pairs of triple mixing regions to the tilt of a single
   rounding. [JL1–JL3](THREE_CELL_JUNCTION_LOCALIZATION.md)
   test the local fit on winner disks and apply the common crossing
   fit of [RJ1](THREE_CELL_ONE_REGULAR_JUNCTION.md) to all points
   where every label has score above \(1/3000\).
   [BNE1–BNE3](THREE_CELL_BINARY_NORMAL_ENERGY.md)
   test individual boundary shifts on the disputed disks and use
   the squared difference of interface normals in binary regions.
   [Matched tangential weights (5)–(7)](THREE_CELL_MATCHED_TANGENTIAL_WEIGHTS.md)
   allow the local apex to vary while the three score directions
   stay fixed, and charge paired mixing points on their midpoint disk.
   [PT1–PT2](THREE_CELL_PERIMETER_BEFORE_TILT.md) first charge
   disjoint disks to perimeter, then bound tilt on low-cost roundings.
   For \(e=\sqrt{2(1-r)}\le2\cdot10^{-48}\) these points in \(B_5\) lie
   within \(10e\) of the unique regular adjusted triple tie there.
   Repeating the rounding estimate gives linear regret at most
   \(5\cdot10^4 e\) before the derivative comparison. The
   [translation and surface estimates UA1–UA3](THREE_CELL_UNIFORM_ARM_COMPARISON.md)
   then give exact uniqueness on this whole interval.
   At a rightmost failure in the gap the fixed-partition
   derivative comparison applies without a two-step estimate.
   [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) rules out a genuine
   junction within .00007 of zero isolated from other junctions
   in the radius-21 disk. It also excludes a nonempty cluster
   there within .00007 of zero of diameter at most
   \(h/(1000\sqrt r)\), isolated in the same disk.
   [STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md) obtains this
   geometry from separation of clusters of arbitrary cardinality for
   \(2\cdot10^{-48}<e\le2\cdot10^{-21}\). [TRF1](THREE_CELL_TRANSVERSE_REFITTING.md)
   proves the required separation throughout that range.
   [IL2–IL3](THREE_CELL_INTEGRATED_LAGS.md) extend the comparison
   through \(e=4\cdot10^{-19}\) with a smaller separation and
   larger winner disks. [STR3–STR4](THREE_CELL_STRIP_TRANSPORT.md)
   reach \(e=2\cdot10^{-17}\) by controlling large sorting errors
   and using the tilt cost on a strip.
   [RTR1–RTR4](THREE_CELL_RADIAL_TRACE.md) extend the comparison
   to \(e=2\cdot10^{-15}\) using the lower bound on radial flux,
   binary cuts, and the actual number of ends at regular ties.
   [WT1–WT3](THREE_CELL_WINNER_TRACE.md) reach \(e=5\cdot10^{-14}\)
   by estimating the exterior trace at a winner and charging
   disjoint disks to total disagreement before tilt.
   [RSO1–RSO4](THREE_CELL_RADIAL_SORTING.md) reach \(e=2\cdot10^{-13}\)
   using two-sided radial averaging and angular sorting, followed
   by the local perimeter comparison on a strip.
   [MO1–MO4](THREE_CELL_MOMENT_ORIENTATION.md) reach \(e=6\cdot10^{-13}\)
   by testing directional moments and transporting a segment.
   [CSX1–CSX4](THREE_CELL_CROSSING_STRIPS.md) reach \(e=1.6\cdot10^{-12}\)
   by pairing radial slices and counting exits on crossing lines.
   [SRB1–SRB5](THREE_CELL_SHARED_RADIAL_BUDGET.md) reach \(e=10^{-11}\)
   by averaging conditional variances and weighting strip exits.
   [STX1–STX4](THREE_CELL_SIGNED_TRANSFERS.md) reach \(e=10^{-10}\)
   by counting signed transfers and retaining cross-arm interactions.
   [SAH1–SAH4](THREE_CELL_SECTOR_ANCHORS.md) reach \(e=5\cdot10^{-10}\)
   by anchoring each sector and integrating nearest-neighbor charges.
   [PSC1–PSC4](THREE_CELL_PAIRED_SECTOR_CHANGES.md) reach
   \(e=1.5\cdot10^{-9}\) by pairing sector changes and separating
   the three circular transitions.
   [TSA1–TSA4](THREE_CELL_TWO_SIDED_ANCHORS.md) reach
   \(e=2.5\cdot10^{-9}\) using a uniform area estimate and retaining
   the radial weight of the original cut.
   [ACA1–ACA4](THREE_CELL_ANGULAR_CANCELLATION.md) reach
   \(e=5\cdot10^{-9}\) by canceling the first angular moment of the
   replacement and using two clipping radii.
   [SCM1–SCM3](THREE_CELL_SIGNED_CUT_MOMENT.md) use the same jump
   directions for the original cut and net label imbalance. The
   disk comparison now has error of order \(1+T+e^2q^3\) at
   radius \(q\) and exterior mismatch \(T\). The signed mixed
   integral is below .14. Extending this control to the recuts
   with three flat sides remains open.
   [DPC1–DPC4](THREE_CELL_DOUBLE_PROJECTION.md) reach
   \(e=10^{-8}\) using a binary threshold and two transverse
   projections per label. The collective charge drops to 1070.
   [BCW1–BCW2](THREE_CELL_BINARY_WINDOWS.md) localize the binary
   threshold to a window with arbitrary three-label tails.
   The first recut coefficient in DPC2 (6) can be replaced
   by 11.8 across all 132 intervals.
   [SSP1–SSP3](THREE_CELL_SIGNED_SPLICE.md) bound the first
   midpoint moment for arbitrary compact tripod changes.
   On the recuts the first-order drift uses net label transfers
   and the remaining area cost is quadratic in the noise scale.
   Together with BCW2 the terminal upper bound is below .03402.
   [RCS1–RCS4](THREE_CELL_REPEATED_CIRCLE_SEARCH.md) reach
   \(e=2\cdot10^{-8}\) by repeating the four-jump search,
   controlling rotation and translation together and integrating
   the squared arclength lag in the surface comparison.
   [FWI1–FWI4](THREE_CELL_FORWARD_WIDTH.md) integrate the
   forward widths of a label and its backward discrepancies
   with one cut budget. The signed comparison works for
   changes of every size and gives \(e\le2.2\cdot10^{-8}\)
   with the revised search and contact tests.
   [POI1–POI4](THREE_CELL_PAIRED_ORIENTATION.md) combine the
   inversion costs for both labels on each normal. A relative
   cut at most .026 suffices for orientation at probabilities
   above .33. Charging the cost of a failed inner search and
   weighting both projected lengths gives \(e\le2.7\cdot10^{-8}\).
   [WTP1–WTP4](THREE_CELL_WIDTH_POTENTIAL.md) telescope the
   cost of third-label widths in each ray frame. The first
   recut uses the binary center estimate with a boundary
   correction even when all three labels occur farther out.
   The four-jump moment and the revised recuts give
   \(e\le3\cdot10^{-8}\).
   [BRC1–BRC4](THREE_CELL_BALANCED_RECUTS.md) match mass after
   averaging both sides of each flat cut. The two directions
   of transfer remain balanced under the common tilt. The
   outer regions and the final relative cut share a budget
   under changes of frame. Three recuts and a localized
   interaction estimate give \(e\le3.6\cdot10^{-8}\).
   [SCT1–SCT4](THREE_CELL_SIGNED_CENTERS.md) project signed
   transfers onto section centers. A weighted choice of the
   starting section allows three disjoint parts of one cut
   budget to control these centers. Choosing a four-jump
   filling by both length and first moment gives the initial
   fit for \(e\le4.2\cdot10^{-8}\).
   At larger noise both the local fit and the global tilt comparison
   require new bounds.
   The single-cell comparison drops
   the thinness requirement on one of the three arms. Under exact
   reflection, (RP8) propagates slope from a short intrinsic collar
   without a launch at length \(\sigma/(1-r)\). Automatic entry for
   arbitrary maximizers and a height or energy comparison remain open.
   [Reflected slope propagation](THREE_CELL_REFLECTED_SLOPE_PROPAGATION.md)
   · [Composed upper interval](THREE_CELL_NEAR_ONE_CLOCK_165.md)
   · [Relative slope current](THREE_CELL_NEAR_ONE_ROTATION_GAUGE.md)

No conditional interval in this ledger fills the unrestricted gap
above .9335 without its missing implication.
