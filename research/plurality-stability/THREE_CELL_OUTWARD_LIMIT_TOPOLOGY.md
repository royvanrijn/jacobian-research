# Topology of the limiting supports and pair interfaces

Let \(A\) be a balanced planar Gaussian noise-stability maximizer
at \(0<r<1\). Write \(O_i\) for its strict winner sets and \(J\)
for the essential interface. Let \(V_i\) be the open pure phases
of the discrete outward limit, and \(E_i\) the open phases
omitting label \(i\). Put
\[
                  K_i=E_i^c,\qquad Z=(\bigcup_i V_i)^c .
\]
These are closed, dilation-invariant limiting supports and
interface, respectively. The outward limit is an ordinary
partition. The distinction between \(K_i\) and
\(\overline{V_i}\) allows thin pieces of a label to persist
in its support even where they have zero limiting area.
[Ordinary outward convergence and the essential-interface limit](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#geometric-convergence-of-the-essential-interfaces)
[The omission distance, TG7–TG8](GAUSSIAN_TRANSLATED_ORBIT_ENERGY.md#the-asymptotic-omission-distance)

For any maximizer, each limiting support \(K_i\) contains a
continuum connecting the origin to infinity in the
one-point compactification. If all the actual strict winners
are connected, each entire limiting support compactifies
to a continuum. The same holds for the limiting interface,
and in this case every pair of labels has a continuum
in its support intersection joining origin to infinity.

If, additionally, \(Z\setminus\{0\}\) is a locally embedded
one-dimensional submanifold without junctions, its quotient
under multiplication by \(r\) consists of finitely many
disjoint simple circles on the log-polar torus. They have
one common primitive winding vector up to sign, with
nonzero radial winding. Every lifted component of \(Z\)
then joins the origin to infinity. If there are no
three-way support intersections away from the origin,
each pair appears on at least one whole lifted component.

## Limiting supports and the pure phases

The omission distance shows that
\(\operatorname{dist}(\cdot,r^n\overline{O_i})\) tends
locally uniformly to \(\operatorname{dist}(\cdot,K_i)\).
Likewise the essential-interface distance from \(r^nJ\)
converges locally uniformly to the distance from \(Z\).
These imply the exact relations
\[
 \bigcup_i K_i=\mathbb R^2,\qquad
 Z=\bigcup_{i<j}(K_i\cap K_j),\qquad
 V_i=\mathbb R^2\setminus\bigcup_{j\ne i}K_j .              \tag{LB1}
\]
For the first relation use that the closures of the
actual winner sets cover the plane at every scale.
At a point belonging only to \(K_i\), a small fixed
scaled ball has no other label for all sufficiently
large \(n\), by the local distance convergence. Thus
the point is in \(V_i\) by the pure interior-distance
limit. Conversely if a point is in \(V_i\), a small
fixed scaled ball belongs to the strict winner \(i\)
for all large \(n\), by (PE7). This excludes other
\(K_j\) from that ball. The last two relations follow.

Write \({\widehat{\mathbb R^2}}=\mathbb R^2\cup\{\infty\}\)
with the spherical topology. If nonempty closed subsets
of the plane have locally uniformly converging distance
functions and the finite limiting set is nonempty, their
unions with \(\{\infty\}\) converge in the spherical
Hausdorff metric to the corresponding compactification.
On bounded disks the assertion follows from the distance
convergence. Outside sufficiently large disks all points
are uniformly close to the common point at infinity.
Also \(0\in K_i\) because the scaled distance from the
origin to any fixed point of \(O_i\) tends to zero.
Similarly \(0\in Z\).

## Connected limits of actual cells and walls

For each label, the translated mass ray supplies a proper
curve \(P_i\) from \(0\) to infinity such that, outside a
fixed disk, the distance of every point of \(P_i\) from
\(O_i\) is bounded by a single fixed radius. Indeed the
translated Gaussian label mass is bounded below along
that ray, giving positive label area in a fixed ball.
For the portion of the ray in the fixed disk the distance
is also bounded, by compactness. Thus in the rescaled
plane the distance bound to \(r^n\overline{O_i}\) tends
to zero. A spherical Hausdorff subsequential limit of the
continua \(r^nP_i\cup\{\infty\}\) is connected and contains
\(0,\infty\), with all its finite points in \(K_i\). This
uses neither the connectedness of \(O_i\) nor that of the
entire jump graph.
[Proper paths of window centers, TR1–TR2](THREE_CELL_TRANSLATED_MASS_RAYS.md)

If each \(O_i\) is connected, \(\overline{O_i}\cup\{\infty\}\)
is compact and connected, because \(O_i\) is unbounded.
Its spherical Hausdorff limit under the outward dilations
is \(K_i\cup\{\infty\}\), which is therefore also connected.
The actual essential interface in this class is a connected
tripod with a single finite junction \(p\). Its
compactification is compact and connected, and the same
argument shows this for \(Z\cup\{\infty\}\).
[Connected maximizing topology and unbounded labels](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#degree-on-centered-circles)

More precisely, let \(\Gamma_{ij}\) be the closure of the
proper actual \(i,j\) ray, including its initial endpoint
\(p\). Extract a simultaneous spherical Hausdorff limit
\(\Lambda_{ij}\) of the three sets
\(r^n\Gamma_{ij}\cup\{\infty\}\) along a common subsequence.
Each \(\Lambda_{ij}\) is a continuum with both \(0\)
and \(\infty\), since the endpoints common to all scales
at infinity stay there and \(r^n p\to0\). Every actual
point of \(\Gamma_{ij}\) is in the essential closed
supports of its two labels, so distance convergence
places every finite limit point in \(K_i\cap K_j\).
The union of the three limiting sets is the Hausdorff
limit of the entire compactified interface. Thus
\[
       \Lambda_{ij}\setminus\{\infty\}\subset K_i\cap K_j,
       \qquad \bigcup_{i<j}\Lambda_{ij}=Z\cup\{\infty\}.
                                                               \tag{LB2}
\]
This assertion allows different tagged sets to share
finite points and makes no uniqueness claim for their
subsequential limits.

## A regular limiting set on the log-polar torus

Assume the actual strict winners are connected and
\(Z\setminus\{0\}\) is a closed, locally embedded
one-dimensional submanifold of the punctured plane,
with no endpoints there. The quotient by multiplication
by \(r\) is an embedded compact one-dimensional
submanifold of the torus with coordinates
\[
            \log|z|\pmod{\log(1/r)},\qquad
            \arg z\pmod{2\pi}.
\]
For this, use a coordinate chart of the torus small
enough that it lifts injectively. All lifts differ by
dilation and \(Z\) is invariant, so the manifold
property descends. Compactness follows by taking one
closed fundamental annulus. A compact embedded
one-dimensional manifold without boundary is a finite
disjoint union of circles.

For a quotient circle, orient its winding vector as
\((m,\ell)\) in radial and angular coordinates. If
\(m=0\), its lift has a compact component avoiding
the origin and infinity. Such a component is open
relative to \(Z\cup\{\infty\}\), by the embedded
submanifold property and compactness of the component.
It is also closed, which contradicts connectivity
proved above. Thus \(m\ne0\). Each quotient loop is
nonseparating since a separating loop would bound
an oriented subsurface and have zero homology. A
nonseparating simple loop admits a transversal meeting
it once: join the two endpoints of a short transverse
crossing by a path in its connected complement. Its
winding vector is therefore primitive, by the integer
intersection pairing on the torus. The same pairing
has value zero for disjoint quotient circles. Their
nonzero primitive vectors are consequently equal up
to sign.

Orient them to have \(m>0\). A quotient circle
with radial winding \(m\) has \(m\) distinct lifted
components, as is seen by starting at the deck
translates of one point. Going once around the quotient
loop advances the lift by \(m\) deck steps, so starting
points in the same residue class modulo \(m\) give
one lift. Each lift is a proper arc from \(0\) to
\(\infty\), because its logarithmic radius changes
by \(m\log(1/r)\) each circuit and has bounded
oscillation within one circuit. This proves that the
limiting set consists of finitely many such arcs in
the punctured plane. The topology allows nonzero
angular winding \(\ell\).

Each connected \(\Lambda_{ij}\) in (LB2) must contain
an entire compactified arc from this finite family.
Otherwise choose a missing point on every arc. Deleting
the resulting finite transversal separates \(0\)
from \(\infty\) in the compactified limiting set,
contradicting connectivity of \(\Lambda_{ij}\).
Thus every pair intersection contains a full lifted
arc. If the three supports have no common finite
point away from \(0\), the arcs for different pairs
are distinct. In this case the label pair on a
connected proper arc is constant, since the finitely
many closed pair intersections cover it and are
disjoint there by the absence of three-way intersections.

The hypotheses in this last part concern the limiting
closed essential interface, not just regularity of the
boundaries of the positive-area phases. They exclude
junctions and irregularities of any thin limiting trace
as well. The arguments above do not establish that
hypothesis, exclude logarithmic winding, or control
the distance of the physical interfaces from these
macroscopic supports in fixed-size windows.

## Exact access curves and the three-ray bound

Retain the regular limiting set and the connected actual
tripod. Let \(N\) be the number of lifted components of
\(Z\setminus\{0\}\), and let their common radial winding
number be \(m>0\). Set \(\lambda=r^m\). Then
\[
 N\le3,\qquad
 N=\#\{\,i:V_i\ne\varnothing\,\}.                            \tag{LB3}
\]
If all labels have a nonempty pure phase, \(Z\) consists
of exactly one proper curve for each pair, and multiplication
by \(r\) preserves each curve. The regular limit is then
three radial-periodic curves with one common logarithmic
angular winding. Each actual pair ray has the corresponding
whole limiting curve as its unique compactified Hausdorff
limit. No other label support meets that curve away from
the punctures.

To prove the bound, quotient first by \(\lambda\), which
preserves every lifted component of \(Z\). In that quotient
each component is a simple circle of radial winding one.
The complement consists of \(N\) annuli between consecutive
circles, with one annulus if there is just one circle.
For example cutting the torus along an essential simple
circle gives an annulus, in which the other disjoint
essential parallel circles are nested. Every annulus is
assigned the label of its open pure phase. Choose one
simple core circle in each annulus, disjoint from \(Z\),
and lift it. Each lift is a proper curve invariant under
\(\lambda\) in the corresponding pure region, since the
circle has radial winding one in this quotient.
These give \(N\) disjoint access curves, one between each
pair of consecutive strands of \(Z\).

A compact fundamental segment of an access curve belongs
to one \(V_i\). Locally uniform purity from (PE7) implies
that all its sufficiently far dilated copies belong to
the same actual strict winner \(O_i\). Thus the complete
far tail of each access curve is a region of known actual
label, and no actual jump can cross it.
[Uniform purity on compact subsets of a limiting phase](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#geometric-convergence-of-the-essential-interfaces)

There is a Jordan transversal around the origin meeting
each access curve once, whose successive dilates are
nested. To construct it in the quotient torus, connect
the successive core circles by transverse arcs in the
annuli between them. The resulting simple closed
transversal has intersection one with a core circle.
Choose the joining arcs, allowing a turn within an
annulus, so its radial winding is zero. This adjustment
is possible since each core circle has radial winding
one. It then has angular winding of absolute value one,
by the intersection determinant, and lifts to the
claimed Jordan curve. Distinct dilates of the lift are
disjoint since its projection is embedded. Each lift
separates zero from infinity, so they are nested.

Take one such transversal sufficiently far out. Its
exterior minus the \(N\) pure access tails is divided
into \(N\) corridors. After leaving a compact part,
each of the three actual pair rays lies entirely in
one corridor: it is proper, it starts at the finite
junction, and it cannot cross the actual pure access
tails. Each corridor must contain at least one actual
pair ray. In fact between its neighboring access curves
there is a strand of \(Z\), and we may choose a finite
point of that strand at positive distance from the
access curves and from the origin. By (PE9), scaled
actual interfaces approach it along the subsequence
of scales \(\lambda^n\). The corresponding physical
points escape inside the same corridor because the
access curves are \(\lambda\)-invariant. This proves
\(N\le3\).

A corridor containing just one actual pair ray must
have different labels on its bounding access curves.
Indeed, a sufficiently far transversal crosses that
actual ray an odd number of times. It surrounds the
finite junction and the ray's other end is outside
every compact set. All intersections with that ray
lie in its assigned corridor if the transversal is
far enough. The transversal can be perturbed slightly
to make these intersections transverse while retaining
the access order. Crossing just one pair type an odd
number of times changes the label between the two
bounding access points. The label change is precisely
that pair. This parity argument may also be made in
the compactified exterior corridor, a topological disk
after including its boundary arcs at infinity.

For \(N=3\), every corridor has exactly one actual
ray. Hence every consecutive pair of accesses has
different labels and all three labels are present.
For \(N=2\), equal labels of the two accesses would
require at least two actual rays in each of the two
corridors, which is impossible. The case \(N=1\) has
one pure label. This proves (LB3). Since multiplication by \(r\) preserves
the labels and each nonempty pure label now has exactly
one region, it fixes each such region. Orient all proper
strands from zero to infinity. Dilation preserves both
the orientation of the plane and of these strands, so it
also preserves the two sides of each region individually.
It fixes every strand. For a single strand this is
immediate. Consequently their common radial winding in
the original quotient is one.

If all labels are present, each actual pair ray has
its own corridor between the two associated pure
labels. All finite nonzero points of any subsequential
tagged limit in (LB2) belong to the one strand in
that corridor: the other corridors are separated
by the \(\lambda\)-periodic exact pure accesses.
First apply this localization at scales \(\lambda^n\).
The three pure regions each have a distinct label
and multiplication by \(r\) preserves the label, so
it fixes each region and their incident strands.
The localization therefore holds also at the remaining
\(m-1\) phases of the original scale sequence \(r^n\).
Each tagged limit is the entire compactified strand,
by its connectedness and its two endpoints. In any such
corridor a third label cannot persist arbitrarily far,
because it would need an interface with that label
inside the corridor between the pure access curves.
That interface would belong to a different actual
ray from the unique pair already assigned there.
The same argument on a transverse arc, using openness
and taking a smaller corridor if needed, excludes the
third label from the support at any point of the strand.

## Excluding collapsed layers under \(C^1\) sheet convergence

Suppose, in addition to the regular limiting set and the
connected actual tripod, that the scaled walls converge
locally as sheets in the following sense. In a fixed small
rectangle centered on a point of a limiting strand, the
actual scaled interface consists of one graph for each
assigned pair ray, with all the graphs converging in
\(C^1\) to the limiting strand in that rectangle. The
graphs have a common tangential coordinate range, and
there are no extra branches in the rectangle. Multiple
sheets are allowed to converge to the same strand. Under
this hypothesis, all three pure phases are nonempty and
there are exactly three distinct limiting strands.

Here is the proof. By (LB3), if there are just two pure
labels \(i,j\), one corridor has the single actual \(i,j\)
ray and the other has the two \(i,k\) and \(k,j\) rays.
The latter corridor has actual order \(i,k,j\) between
its two accesses. If there is only one pure label \(i\),
all three actual rays are in the same corridor. Between
the same label \(i\) on the two sides the actual order is
\(i,j,k,i\), up to reversal and renaming of \(j,k\).
The orders are fixed by the pair tags of the graphs and
the labels on the two sides. Those side labels follow
from purity on compact subsets to either side of the
limiting strand.

A label with no open pure phase has bounded inradius in
physical coordinates, by (OT10) with its pure-phase
distance identically zero. Between two consecutive graphs
with bounded slopes, a midpoint of a vertical segment of
length \(w\) has distance at least \(c w\) to the two graphs
for some \(c>0\) depending only on the slope bound.
Use points in a slightly smaller rectangle, so the
distance to its other edges is much larger than \(w\),
since the scaled gaps tend to zero. It follows that
the physical widths of the middle layers for missing
pure labels are uniformly bounded throughout that
smaller rectangle. In either pattern choose physical
centers \(p_n\) on a fixed normal cross-section in the
rectangle, midway inside one of the middle layers. Then
\(r^n p_n\) tends to the corresponding point of \(Z\).
Every missing pure label has a strict winner within
bounded distance of \(p_n\).
[The pure-phase interior-distance bound, OT10](GAUSSIAN_OUTWARD_THRESHOLD_LIMIT.md#exact-interior-distances-and-bounded-thick-components)

These labels continue to be present in fixed physical
windows at the successive contracted centers. For a
strict win of a label \(j\) at \(x\), its conditional
probability is at least \(1/3+\beta_j>0\). Choose a
fixed \(C\) so the conditional mass outside
\(B_C(rx)\) is less than half this bound for every
label. Thus the Euclidean \(j\)-volume in \(B_C(rx)\)
has a positive lower bound, using the upper bound
on the conditional Gaussian density. A strict winner
of this label within distance \(D\) of \(r^h p_n\)
therefore gives a fixed positive amount of its area
within \(C+rD\) of \(r^{h+1}p_n\), as well as a
strict winner there. Taking \(D\ge C/(1-r)\) and
large enough for the initial points gives uniform
bounds for all the inward indices. In particular
both middle labels in the four-slab pattern have
positive mass in their limiting windows.
[Positive winning scores and contraction recurrence](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#a-positive-own-label-score-on-its-winning-set)

For each fixed inward index \(h\ge1\),
the center \(r^h p_n\) in scale \(r^{n-h}\)
still converges to the same macroscopic point of
the limiting strand. The \(C^1\) convergence of
the rescaled graphs makes their physical local slopes
converge to the common tangent slope of that strand.
The middle layers have bounded physical widths and
positive area in fixed balls at these centers. Thus
the sheet intercepts relative to the centers stay
bounded, and every middle layer has limiting positive
width. After a diagonal subsequence the physical
windows at all inward indices \(h\ge1\) converge
to ordered one-dimensional strips with exactly
the label pattern identified above. They satisfy
the exact scale-linked winner equations.
The ordered-strip exclusion for actual exterior
chains rules out both patterns. Consequently all
three pure labels must occur, which gives the
claimed three distinct strands by (LB3).
[Exclusion of ordered interval chains](THREE_CELL_ORDERED_STRIP_EXTERIOR_EXCLUSION.md#scale-linked-chains-and-approximate-strips)

If, furthermore, the three limiting strands are straight
rays from the origin whose successive opening angles are
all strictly obtuse, the actual maximizing partition is
the regular simplex. To prove this, use (LB3) and the
noncollapsed sheet conclusion. Each \(K_i\) is then the
closure of its pure sector: away from \(Z\) this follows
from (LB1), and along each open ray the only supports
present are the two incident sectors' supports. Fix one
ray with outward direction \(v\), and let \(k\) denote
its spectator. The closed half-plane \(z\cdot v\ge0\)
in a compact annulus of nonzero radii misses \(K_k\) by a
positive distance, because both adjoining opening angles
are strictly obtuse. Uniform convergence of support
distances to \(K_k\), applied in a fundamental annulus
and then at all dilation scales, removes label \(k\)
from the full far forward half-plane. Outside any fixed
narrow conical neighborhood of the ray, the same argument
gives the corresponding pure incident label, uniformly
on the appropriate side of that half-plane.

Inside a sufficiently narrow conical neighborhood the
single-sheet hypothesis on compact pieces of the limiting
ray gives just one graph for the actual interface at every
sufficiently large longitudinal coordinate. One can check
on a compact fundamental segment bounded away from zero,
using finitely many overlapping graph rectangles, then
pass to all large physical coordinates by dilation.
The convergences are in the ray's common longitudinal
direction and the graph heights are sublinear. Thus there
is one sublinear isolated full-half-plane graph end for
each pair. The exact straightening theorem makes them
bounded straight ends. Two of the strictly obtuse ends
then force the simplex by connectedness of their common
winner.
[Sublinear isolated ends straighten](THREE_CELL_TAIL_FLATNESS.md)
[Connected rigidity from two obtuse ends](THREE_CELL_TWO_END_CONDITIONAL_RIGIDITY.md)
