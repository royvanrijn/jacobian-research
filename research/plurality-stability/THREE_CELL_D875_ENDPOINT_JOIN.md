# A direct endpoint join through \(8803/10000\)

The [complete aligned-arc comparison](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [the refined strict overlap](THREE_CELL_STRATIFIED_088_OVERLAP.md)
extend to \(8803/10000=.8803\). On the new closed slab
\([.88,.8803]\), every nonconstant balanced width profile has
strictly lower aligned-arc stability than the simplex.
Consequently the balanced three-cell Gaussian simplex is the
unique maximizer, up to its orbit and null sets, for every
\(0<r\le .8803\) in each dimension \(d\ge2\).
The balanced low-influence voting transfer applies at every
fixed correlation in this interval.

## New endpoint and inner-ball replays

Use the same physical D875 moment \(\beta\) at both rates.
The new right endpoint reuses all prices of the
[seventh D875 exterior cover](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#the-seventh-d875-slab-through-0880).
To restore every radial Gram comparison at the right rate,
replace the rank-one row coefficients \(c\) by
\(c+(1-c)\eta\), with exact row-specific \(\eta\) in the checker.
For the projected rows, if the old entry, including its
old tail, is \(c+t_0\), use \(c+(1-c-t_0)\eta+t_1\) with
\(t_1=.000054671\). Both the unprojected and the projected
radial Gram inequalities are replayed with the new tail.
The inherited signed angular and balance prices are retained. Five new
rank-one prices use the transported radial rows of inherited prices
35, 36, 36, 22 and 29, respectively. Their input stores only the
integer price data. The checker recomputes their intercepts with
directed arithmetic.

The checker evaluates every resulting angular price intercept
at the exact correlation \(.8803\) with the original secant
resolution. It covers the same two ordered moment triangles
using the inherited subdivisions as a starting partition.
At each outside leaf it tries every rank-one price on the three
vertices, then the joint two-probe price. A failed leaf may
be subdivided up to four additional times.

The signed projected strips bound each second-moment coordinate
at each first-moment vertex on the putatively adverse class.
Their affine interpolation bounds the joint domain by the
convex hull of those vertices with the four corresponding
rectangle corners. This makes the joint quadratic test valid
on the whole closed triangle.

The completed exterior cover has 10 leaves inside radius
\(.020\), 445 rank-one leaves and 69 rank-two leaves, with an
absolute outside deficit exceeding \(10^{-8}\).

For \(.008\le|\beta|\le.020\), the same signed Gamma
phase prices and exact angular width lattice at the right
endpoint cover thirteen overlapping annuli. Their relative
deficit exceeds \(10^{-4}|\beta|^2\) uniformly. Most of the
annuli use the degree-48 radial coefficients
\((c,\tau)=(.8697311,.6627)\). The last two annuli
\([.0197,.01985]\) and \([.01985,.020]\) use the
same phase price with, respectively,
\[
            (c,\tau)=(.8704298,.660),\qquad
            (c,\tau)=(.8713743,.657).
\]
For \(|\beta|\le.008\), apply the retained second-band price
on \([.88,.88015]\) and \([.88015,.8803]\).
The fine row at \(.88\) and coefficients
\((c,\tau)=(.8677384,.68)\) suffice at every rate of these
two closed intervals. This gives strict comparison for
all nonconstant width profiles inside the moment ball,
with a relative bound below \(-.020\) in the small-moment
checker. If \(\beta=0\), the radial compression alone gives
strictness for every nonconstant profile since \(c<1\) and
the sharp row energy is positive.

## Joining the two endpoint comparisons

For each fixed width profile put \(X(r)=B(r)-S_r(T)\),
where \(B\) is the aligned-arc stability. The label
indicators need not be disjoint for their Hermite expansion
to have nonnegative weights. Hence \(B''\ge0\), and the
explicit simplex derivative gives \(X''\ge-4.1\) on the
whole slab. If \(X(a)\le-A\) and \(X(b)\le-B_0\) for the
same width class, semiconvexity gives
\[
 X((1-t)a+tb)\le -(1-t)A-tB_0+
                     \tfrac{4.1}{2}(b-a)^2 t(1-t).
\]
The right side is strictly negative when
\((\sqrt A+\sqrt{B_0})^2>4.1(b-a)^2/2\), using
\(A/t+B_0/(1-t)\ge(\sqrt A+\sqrt{B_0})^2\).
This does not require the profile to be stationary or
competitive at either endpoint.

For the intermediate annuli the earlier and new absolute
reserves are \((.019)^2\cdot.00073\) and
\((.008)^2\cdot10^{-4}\), respectively. The earlier reserve
uses the [refined weak annulus](THREE_CELL_STRATIFIED_088_OVERLAP.md)
along with the earlier D875 endpoint cover.
The exterior reserves are \(6\cdot10^{-7}\) and \(10^{-8}\).
Both chord tests pass. The inner-ball comparison already
holds on the entire slab, so these three regions exhaust
every width profile. The [constant-width equality case and dimension reduction](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
give the Gaussian and voting consequences.

[Directed replay](check_three_cell_d875_endpoint_join.py) · [Refitted exterior prices](three_cell_radial_angular_d875_8803_refits.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_endpoint_join.py --workers 6
