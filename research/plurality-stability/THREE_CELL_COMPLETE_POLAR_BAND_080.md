# Balanced three-cell simplex optimality through correlation \(176000007/200000000\)

For every \(d\ge2\) and \(0<r\le176000007/200000000\), the regular three-cell
Gaussian simplex maximizes \(r\)-noise stability among ordinary balanced
measurable partitions of \(\mathbb R^d\).
Equality holds only up to orthogonal transformations, label
permutations and null sets. The corresponding asymptotic
low-influence Plurality Is Stablest bound holds for three choices
at every such fixed correlation.

First consider \(197/250\le r\le4/5\).
For a balanced width profile \(p(t)\) on that band, let \(X_r(p)\)
be the independently aligned-arc gain over the constant widths,
and set \(z=p-(1,1,1)/3\) and \(E=\int\min(\sqrt t,1)|z|^2\,d\nu\).
The following stronger width comparison holds throughout the band.
\[
                              X_r(p)\le-\frac{3}{10^8}E.          \tag{PB1}
\]
It combines the two-coordinate radial reduction with two overlapping
directed angular comparisons.

[Exact polar gains and variances](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [The two-coordinate comparison](THREE_CELL_RADIAL_ANGULAR_PRICES.md)

## Exhausting the feasible moment domain

Let \(\beta=\int\varphi z\,d\nu\) be the probe in (RP1).
Ordinary balance puts it in the feasible domain of (RP6).
For \(|\beta|\le1/50\) the directed relative bound (RP9) gives
\(X_r\le-(69/1000)|\beta|^2\), including \(\beta=0\) by (RP1) and (RS2).
The latter inequalities also give
\[
 X_r\le\frac{6781}{10000}|\beta|^2-\frac{141}{2500}E
\]
since every angular variance is nonnegative and
\(d_*(t)\ge(6/25)\min(\sqrt t,1)\).
A convex combination of these two bounds cancels \(|\beta|^2\).
The resulting coefficient of \(E\) is at most \(-1/200\).
Indeed \((69/1000)(141/2500)/(67163/20000+69/1000)>1/200\).

For \(|\beta|>1/125\), the directed outer cover (RP8) gives
\(X_r<-3/10^8\). The replay verifies this absolute margin at the
vertices of all outer triangles in each of four closed rate slabs.
The bound extends to each triangle by convexity of the priced
quadratic score. All 631 outer triangles together with the recorded
near-origin triangles cover the enclosing moment polygon in one
label ordering, and the near-origin triangles lie entirely within
\(|\beta|\le1/125\). Relabeling covers the other orderings.
Since \(E\le2/3<1\), this proves (PB1) in the outer region.
The inner radius \(1/50\) exceeds \(1/125\), so the two cases
cover every profile, including their boundaries.

[Directed outer cover](check_three_cell_radial_angular_price_band.py)
· [Directed relative basin](check_three_cell_radial_angular_price_inner.py)

## Joining the next closed rate slab

On \([4/5,401/500]\) the extended outer replay uses the same probe,
the same enclosing moment polygon and the same balance prices.
It covers 109 triangles with absolute deficit greater than
\(4.45\cdot10^{-6}\). The four other triangles lie in
\(|\beta|\le3/200\), the ball in (HRP2) for the entire slab.
The inner estimate there is \(X_r\le-(11/1000)|\beta|^2\).
The radial and diagonal comparisons also give, on the same slab,

\[
 X_r\le \frac{801}{1000}|\beta|^2
       -\left(1-\frac{881}{1000}\right)\frac6{25}E.
\]
Combining both bounds as in (PB1) gives a coefficient of \(E\)
below \(-3/10000\) on the near-origin triangles. The absolute
outer deficit and \(E\le2/3\) cover the other triangles. Thus
(PB1) holds through \(401/500\) with both endpoints included.

[Extended outer cover](THREE_CELL_RADIAL_ANGULAR_PRICES.md#extension-to-401500)
· [Inner comparison on the same slab (HRP2)](THREE_CELL_HIGH_RATE_RADIAL_COMPRESSION.md#strict-local-comparison-throughout-the-higher-rate-bands)

## Joining the endpoint comparisons through \(41/50\)

The convex rate chords (RC1) give \(X_r<-10^{-6}\) on
\([401/500,41/50]\) for every balanced width profile with
\(|\beta|>3/200\). The same fixed probe applies across these chords.
The directed anchors are \(161/200\), \(81/100\), \(163/200\) and \(41/50\). The
leftmost reserve comes from the complete \(401/500\) comparison.
The inner estimate (HRP2) and its radial comparison are valid
through \(41/50\) with the same projection. They retain the
relative reserve for \(|\beta|\le3/200\). Since \(E\le2/3\), the
outer margin also pays the reserve in (PB1) through \(41/50\).

[Exact endpoint covers and convex rate interpolation (RC1)](THREE_CELL_RADIAL_ANGULAR_CHORDS.md)

## Joining the change of probe through \(167/200\)

The outer covers at \(0.825,0.830,0.835\) use the fixed physical
probe \(\varphi_{835}\), with annulus-dependent radial weights.
A two-probe Gram bound joins the \(0.82\) FIRST comparison to the
first new endpoint. The remaining endpoint chords use the same
probe at both ends. The directed inner comparison covers every
profile left by these chords. The resulting width comparison is
strict for nonconstant widths throughout \([0.82,0.835]\).

[Annular covers and change of probe (RC3)–(RC4)](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#continuous-comparison-through-0835-with-the-second-probe)

## Joining the final three slabs through \(17/20\)

The DIRECTION_850 annular price covers and their inner amplitude
comparisons give definite endpoint reserves outside the common
HRP2 inner radius \(0.008\) at \(0.840,0.845,0.850\).
A second two-probe Gram bound supplies the left reserve at
\(0.835\) on the adverse profiles for the first chord. The
curvature bound and the three directed chord inequalities close
\([0.835,0.850]\) with both endpoints included.

[Annular covers and the second probe change](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#continuous-comparison-through-085-with-the-third-probe)

## The next seven chords through \(22/25\)

The transported D850 inner witness excludes the complementary
small D875 moments throughout \([.850,.855]\). On the second
slab \([.855,.860]\), the same D875 probe applies at both
endpoints, and a D875 phase witness gives the inner comparison.
Exact outer triangles and annular phase prices cover all
remaining endpoint moments. The two directed chord estimates
join the comparisons to \(0.86\). A hybrid diagonal row and
weighted angular residual give the phase reserve at \(0.865\).
The third join uses a moment-dependent curvature estimate
below the outer radius. The fourth join uses a smaller relative
curvature charge and an inner midpoint comparison, alongside
the two directed outer covers at \(0.870\). The fifth join
uses a weighted residual for several angular variances and
two inner interpolation points. Together with the directed
outer cover at \(0.875\), these comparisons exhaust the
fifth slab. The sixth chord retains the D875 probe and uses
the finer signed-width comparison on \([.875,.8775]\). The
inner, relative and absolute comparisons cover the full slab
with the exterior reserve beyond moment radius \(.020\) at
\(.8775\). For the seventh chord, the exterior comparison
couples its two radial probes on each of 36 triangles.
The signed prices restrict the second moment within each
first-moment triangle. Together with the one-probe cover and
the inner comparison, this proves strictness through \(.880\).

[Complete D875 endpoint covers and chords](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#d875-endpoint-covers-through-0865)
· [The fourth slab](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#the-fourth-d875-slab-through-0870)
· [The fifth slab](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#the-fifth-d875-slab-through-0875)
· [The sixth slab](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#the-sixth-d875-slab-through-08775)
· [The seventh slab](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#the-seventh-d875-slab-through-0880)

## A strict overlap above \(0.880\)

Let \(s\) be the Frobenius norm of the fixed D950 radial moment pair.
Its uniform directed comparison excludes every nonconstant profile
with \(s\le1/200\) on \([.88,.90]\). At \(r_0=.88\), let
\(E=\int d_{.88}(t)|p(t)-p_*|^2\,d\nu(t)\), with the fine sharp row.
The trace of the two centered radial probe functions' Gram matrix
in the reciprocal weight is below six, so \(s^2\le6E\).
Consequently \(s>1/200\) implies \(E>1/240000\).

For the D875 moment \(\beta\), the \(.88\) radial bound is
\(X_{.88}\le-.13184 E+.6627|\beta|^2\).
A directed replay of the small-moment comparison on the final
seventh-strip subslab gives \(X_{.88}\le-.032|\beta|^2\)
for \(|\beta|\le.008\). Eliminating \(|\beta|^2\) between
these two bounds gives
\[
  X_{.88}\le -\frac{.13184\cdot.032}{.6627+.032}E .
\]
This is strictly below \(-1/40000000\) when \(s>1/200\).
For \(.008\le|\beta|\le.020\), the eight-annulus endpoint
cover in the seventh-slab comparison gives the same absolute
reserve by multiplying each relative deficit by its smallest
squared radius. The exterior comparison gives a reserve exceeding
\(6\cdot10^{-7}\) above that interval.

Put \(\eta=1/40000000\) and \(H(r)=(2/3)r^\alpha\), where
\[
 \alpha=\frac{\log[(S_{r_0}(T)-1/3-\eta)/(2/3)]}{\log r_0}>1 .
\]
For \(s>1/200\) and \(r\ge r_0\), the centered aligned stability
is at most \(H(r)\). This follows by Hölder interpolation between
the centered Hermite series at \(r_0\) and its total mass \(2/3\)
at one. The aligned arc indicators have this mass by Parseval
even when the arcs overlap. On \([.88,.881]\), monotonicity of
\(H'\) and \(S_r'(T)\), together with the directed endpoint
evaluation, gives \(H'(r)-S'_r(T)<.7\). The initial reserve
\(\eta\) therefore pays for the interpolation through
\[
 r=\frac{176000007}{200000000}=0.880000035 .
\]
The inner comparison handles the complementary moment ball, so
the strict comparison holds for every nonconstant balanced width
profile throughout this overlap.

[Fixed-pair basin](THREE_CELL_D950_JOINT_GRAM_PRESSURE.md)
· [Endpoint reserves](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#the-seventh-d875-slab-through-0880)
· [Directed overlap checker](check_three_cell_polar_088_overlap.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_polar_088_overlap.py

## Gaussian and voting consequences

For a balanced planar partition, circular rearrangement of each
label separately bounds its gain by \(X_r\) of its width profile.
The strict width comparisons imply that a maximizing partition has constant circular
widths \(1/3\). To check equality, for each positive angular
Mehler parameter \(a\), write its kernel as
\(a e^{-a}\cos\theta\) plus the remainder. The remainder is
nondecreasing in \(\cos\theta\), as its derivative in
\(\cos\theta\) is \(a(e^{a\cos\theta}-e^{-a})\ge0\).
Circular rearrangement therefore bounds the remainder by the
aligned arc value. The first Fourier harmonic has modulus at most
\(\sin(\pi/3)/\pi\) for each circular section of measure \(1/3\).
Strict ordering by the cosine gives equality only on an arc.
In the pairing of the harmonics at two radii, equality also
requires their centers to agree. Each pair of positive radii has
positive kernel density. Equality in the integrated bound therefore
gives a radius-independent arc for each label almost everywhere.
Three disjoint arcs of measure \(1/3\) yield the regular tripod.

Existence and the Heilman–Tarter dimension reduction theorem apply
to the fixed positive rates under consideration and to every
balanced three-cell maximizer. They reduce the Gaussian inequality
and equality in every \(d\ge2\) to the planar statements.
The established lower interval reaches \(197/250\), so its union
with the new band includes every \(0<r\le176000007/200000000\).

The Isaksson–Mossel transfer applies pointwise at a fixed correlation.
For every \(0<r\le176000007/200000000\) and every additive error \(\varepsilon>0\),
a balanced three-choice rule on uniform independent votes whose
per-voter influences are below a threshold depending on \(r\) and
\(\varepsilon\) has stability at most the limiting plurality
stability plus \(\varepsilon\).
This is the positive-correlation implication of their Theorem 1.10,
using the Gaussian transfer in Theorem 7.1 and the plurality limit
in Lemma 7.3.

[Previously joined interval and equality](THREE_CELL_PROFILE_REFLECTED_JOIN_788.md#reflected-chord-and-equality)
· [Heilman–Tarter, Theorem 1.9](https://doi.org/10.1017/fms.2021.56)
· [Isaksson–Mossel, Theorem 1.10](https://arxiv.org/abs/0903.3362)

On \([.880,.950]\), a single fixed pair of radial probes gives a
four-coordinate comparison and a joint moment domain that is
independent of the rate. A signed Hermite calculation gives strict
comparison near equal widths on the same interval. Together these
exclude a uniform neighborhood of small joint moments with arbitrary
pointwise widths. The global angular comparison outside this
neighborhood remains open.

[Amplitude comparison through \(0.82\)](THREE_CELL_DV6_BRIDGE_082.md)
· [Local comparison through \(0.85\)](THREE_CELL_HIGH_RATE_RADIAL_COMPRESSION.md)
· [Sharp angular diagonal and radial reduction](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md)
· [Fixed probes and local comparison through 0.95](THREE_CELL_HIGH_ALIGNED_HERMITE.md)


A separate directed comparison excludes a frozen joint radial
and angular moment region on \([.88,.959]\). It uses the aligned
comparison at \(.88\) as a spectral anchor. The moment hypotheses
and the two additional regions near \(.95\) are specified in the
[directed moment-region comparison](THREE_CELL_PHASE_MOMENT_REGIONS.md).
