# Balanced three-cell PIS coverage

Let \(T\) be the regular three-cell Gaussian simplex partition, with
three sectors of angle \(2\pi/3\) in its defining plane. The target
is unique global optimality over all balanced ordinary Gaussian
three-cell partitions in every \(d\ge2\) and for all \(0<r<1\),
followed by the balanced low-influence voting consequence.

## Unrestricted intervals

| Correlations | Scope | Proof |
| --- | --- | --- |
| \(0<r\le44600001/50000000=.89200002\) | Every admissible dimension and partition. Equality is the simplex orbit up to null sets. The corresponding discrete transfer holds at each fixed rate. | [Lower interval and endpoint comparison](THREE_CELL_D900_RIGHT_CONTINUATION.md) |
| \(1-\tfrac12\,10^{-342}\le r<1\) | Same unrestricted scope and equality statement. | [Near-one composition](THREE_CELL_NEAR_ONE_FORCE_TRANSPORT_171.md) |

The open unrestricted interval is
\((.89200002,1-\tfrac12\,10^{-342})\).
The first checkpoint is unrestricted coverage through **.920**.
A direct comparison over this first band, including equality, closes
the checkpoint. Alternatively, prove uniqueness independently at
.920 and exclude all rightmost failures in the intervening band.
The rightmost-failure argument treats uniqueness failures as well
as strict value failures. A right-contact exclusion on a subband
cannot join an upper endpoint with unresolved optimality. [AC6 and the compact-band consequence](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)

## The .920 checkpoint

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

Apply the following cases in order, taking any subsequent region
only after removing earlier ones. A direct proof may remove a
candidate by a direct comparison or a necessary winner test.
A contact proof may also apply the derivative tests. The split
is exhaustive by membership, with an explicit unclassified
complement.

| Case on \([.892,.920]\) | Status and remaining condition |
| --- | --- |
| All circular masses are \(1/3\) almost everywhere | **Proved.** Circular rearrangement and its strict equality case give the simplex. [Equal-width rigidity](THREE_CELL_D900_EXTERIOR_0892.md#unrestricted-optimality-through-892) |
| \(y_1\ge.21035\), or the first pair lies in the exact far-corner triangle | **Proved**, for every second head and every angular arrangement. [Binary cap](THREE_CELL_D900_BINARY_CAP.md) · [Complete far corner](THREE_CELL_D900_CORNER_COMPLETE_0920.md) |
| First pair in \([.208,.229]\times[.106,.125]\), \(x_2\le0\) | **Proved.** The 442-leaf negative-ray tree has empty complement on its own root and covers all partitions represented by it. [Complete negative ray](THREE_CELL_D900_NEGATIVE_RAY_COMPLETE_0920.md) |
| Same first rectangle, \(x_2>0,\ y_2\ge.14\) | **Proved**, all remaining angular and radial degrees included. [Complete upper positive ray](THREE_CELL_D900_POSITIVE_RAY_HIGH_0920.md) |
| Same first rectangle, \(x_2>0,\ y_2<.14\), and an applicable test passes | **Proved in the stated candidate class.** Apply the axial caps, prices, observer regions, widths and the joint tests below. [Low-ray tests](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#scope-of-the-920-continuation-comparison) |
| The remaining part of that low positive ray | **Unresolved.** A survivor needs \(y_2-5x_2/9\ge-.230\), \(R-2C+R_q>1/40000\) with the anchor quantities from AL17, and failure of all applicable joint predicates. [Low-ray complement and inherited guards](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#scope-of-the-920-continuation-comparison) |
| First pair in \([.172,.201]\times[.166,.196]\) and either \(x_2\le.019\) or \(y_2\ge.254\) | **Proved.** The west, top and vertical tests cover all angular and higher moments. [Full vertical strip](THREE_CELL_D900_CENTRAL_SHARED_CAPS_0920.md) · [West and top](THREE_CELL_D900_CENTRAL_TRANSPORT_0920.md) |
| The central middle with an applicable test | **Proved in the stated candidate class.** Apply the wedges, signed annulus, low third sine, recentered ellipsoids and bridges, and the joint tests below. [Wedges](THREE_CELL_D900_CENTRAL_SHARED_CAPS_0920.md) · [Annulus](THREE_CELL_D900_CENTRAL_TRANSPORT_0920.md) · [Low third sine](THREE_CELL_D900_CENTRAL_PHASE_PRICE_0920.md) · [Shared-price regions](THREE_CELL_D900_CENTRAL_RECENTERED_PRICE_0920.md) |
| Central first rectangle with \(x_2>.019\), \(y_2<.254\), and no applicable exclusion | **Unresolved.** An actual candidate there must evade the entire common central comparison, including the measured sine and residual bounds. |
| Any first pair outside these cases | **Unresolved after applicable direct and maximizing tests.** Some such families are covered, for instance the guarded binary annulus. A complete cover of the rest, or a theorem reducing actual maximizers to the proved cases, is missing. [Guarded binary region](THREE_CELL_D900_BINARY_ANNULUS.md) |

### Tests on the same candidate

These conditions can be imposed on any applicable remaining branch.
The direct rows exclude every ordinary angular arrangement of the
listed balanced widths, except where a measured angular hypothesis
is explicitly included. The last three rows use the maximizing or
right-contact hypothesis. Rows with upper endpoints beyond .920
cover their stated families throughout those intervals.

| Comparison | Rates | Exact sufficient condition |
| --- | --- | --- |
| [Width hulls](THREE_CELL_D900_WIDTH_HULLS_0920.md) and [anchor AL17](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#a-complete-radial-moment-neighborhood-of-the-low-ray-anchor) | \([.892,.925]\) | Membership in a rational hull, applicable width neighborhood, or the AL17 trace and anchor test. The additional weighted winner tubes have the separate stated hypotheses. |
| [TT1–TT2](THREE_CELL_D900_TILTED_TRACE_0920.md) | \([.892,.920]\) | \(G(p)\le0\) or distance at most .13 in ordinary width \(L^1\) from the exact high-trace law. |
| [TE1](THREE_CELL_D900_TWO_END_TRACE_0920.md) | \([.892,.920]\) | At least one of the three exact prices satisfies \(G_j(p)-N_j(p)\le.0009\), with the radial covariance \(N_j\) on the same candidate widths. |
| [CB5–CB6](THREE_CELL_D900_CYCLIC_WIDTH_BAND.md) and [MC1–MC5](THREE_CELL_D900_CYCLIC_MOMENT_FIBRE.md) | \([.892,.995]\) for the cyclic law, \([.892,.997]\) for the high-trace MC law | The stated width ball, the shared cyclic finite predicates, or the three bounded linear errors around one of the two exact MC references with the recorded degree schedule. |
| [Local relative comparison](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md) | \([.90,.95]\) | \(\gamma_2(A\ne T)\le10^{-260}\) in the B12 moment alignment. The radius is \(10^{-135}\) on \([.90,.91]\). |
| [Oriented winner and annular price](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md) | \([.918,.922]\) for the first oriented winner test, \([.91999,.92001]\) for the annular test | An actual score winner with the measured oriented probes and the corresponding local label occupancies. The annular test couples the same labelled centroid and damped dipole to one stationary price. AW2 also bounds the shared first-residue Gram entry whenever the radial predicates hold, without imposing a centroid orientation. |
| [Shared spectral and moment exclusions](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md) · [AL27–AL28](THREE_CELL_D900_PROFILE_MOMENT_FIBRE_0920.md) | AL27–AL28 on \([.892,.92006]\), other regional intervals in the sources | A right-contact spectrum, with its one-sided derivative condition, in the stated measured joint angular-radial region. |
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

## Three missing implications

1. **Finish the first-head reduction.** Show that an actual candidate
   for .920 must fall in a covered first-head region or one of a
   complete collection of residual roots. The original D900 support
   polygon and the planar maximizing reduction are inputs. This would
   account for all first heads, including the complement outside both
   rectangles and the far corner. If the route is by right contact,
   an independent .920 anchor is also required for the first band.
2. **Close the joint middle and low-positive-ray complements.** Turn
   the measured width, radial residual and oriented score restrictions
   into a uniform upper on an entire residual region of one partition.
   TE1, MC5, AL13–AL18 and the annular price test apply to the same
   labelled moments; separate feasible solutions for these tests
   supply no candidate. The useful missing link is to make the
   winner restrictions constrain the same angular spectral blocks
   when a direct width upper still exceeds the simplex. This would
   complete one of the two remaining named middle-band branches.
3. **Prove automatic thin-exterior entry.** For every actual maximizer
   at an explicit rate interval, obtain the thin binary exterior
   about a single centered simplex required by XT1, or prove a
   compatible energy comparison in a fitted pose. Existing EP1 and
   the normal-mass taper control relative weight and seam terms on
   their hypotheses. The centered translation example MO1 shows
   that global balance and rotation alignment alone give insufficient
   seam control. The missing estimate must pay the local translation
   using actual maximizing structure and give chart and tail bounds
   at the same rates. This would enlarge the unrestricted upper
   interval. [Thin-exterior propagation](THREE_CELL_THIN_EXTERIOR_PROPAGATION.md)
   · [Relative weight and pinning](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md)
   · [Taper and translation obstruction](THREE_CELL_NEAR_ONE_RELATIVE_GAUSSIAN_TAPER.md)

No conditional interval in this ledger fills the unrestricted gap
without its missing implication. Once the first band closes, the
same proof obligations apply to the surviving profiles above .920.
