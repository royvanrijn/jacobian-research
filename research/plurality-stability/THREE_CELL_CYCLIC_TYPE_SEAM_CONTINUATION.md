# Analytic continuation of cyclic type seams

Assume the setup of [the all-equal/cyclic gluing theorem](THREE_CELL_CYCLIC_MONO_PURE_GLUING.md).
In particular no two-equal rotation orbits occur, the opposite
orientation has been merged, and the three phase variants
are actual maximizers with adjusted scores \(a+\zeta b\),
\(\zeta^3=1\). A type seam separates the all-equal from the
cyclic orbit type. Each clean type-seam arc extends uniquely
as a regular analytic branch across each of its finite
endpoints, with the same adjacent type labels. At a singular
type-seam point, exactly two branches can meet, tangentially
without crossing. In particular no simple closed type-seam
branch encloses the origin.

## Reduction to thin cusps

The finite local analytic stratification of the three phase
assignments gives a finite union of clean arc germs and
isolated vertices. A vertex at which both types have
positive-angle tangent sectors is an ordinary regular type
seam by the two-sided cone argument in the gluing theorem.
Thus at a singular type-seam vertex exactly one type occurs
in angular sectors of positive width. All other type
regions are thin. There is no noncollinear triple for any
phase at this point, since (OE3) forces local type constancy
at such a triple. There must be two distinct outside labels
of the positive-angle type. Indeed in the angular overlay
any change between two same-type tuples costs three
coordinate changes, and each variant has at most two
opposite angular rays. If only one tuple occurs in positive
angles, every variant has only one strict winner locally
by (G20), and there is no seam. Otherwise there are exactly
two tuples on opposite half-planes, with different
same-type labels. Each of the three variants has those two
corresponding labels on opposite half-planes.

Use \(s\) along the common tangent and \(t\) along the
normal. In a phase variant where its third label also
accumulates, the three label scores have strictly ordered
normal slopes at the vertex by (G20). In a variant with
only two accumulating labels, those two slopes differ by
(G20). Shrink the neighborhood to preserve the strict
ordering of every relevant pairwise normal derivative.
Along a line of fixed \(s\) moving in \(t\), the label of
each variant changes at most twice, by strict monotonicity
of every pair gap in the appropriate direction. It never
returns to a previously visited label. In the tuple of
all three phase winners each type change costs two label
changes, and each same-type label change costs three.
The outside tuples have the same type, so the number
of type changes is even. The total budget of six label
changes allows either a direct same-type interface,
a same-type thin region of the third label between the
outside labels, or a single thin region of the other
type with its own fixed label. The latter must occur for
at least one sign of \(s\) at a type-seam vertex. The
combinatorics on either side are fixed sufficiently near
the vertex by the analytic arc germs.

It suffices to treat outside all-equal labels \(i,k\).
The opposite case interchanges \(a,b\), since global
relabeling of the phase variant by \(\bar\zeta\) gives
adjusted scores \(b+\bar\zeta a\) in the cyclic labels'
frame. In this analysis "outside" refers only to the
two opposite normal sides of the local junction.

## The thin type must occur on both tangential sides

Suppose the cyclic type with label \(j\) is the thin
region for \(s>0\). A direct outside \(i,k\) interface
for \(s<0\) is impossible by the direct-arc
continuation argument of the gluing theorem.

Suppose instead the thin region for \(s<0\) has the third
all-equal label \(l\). Its two interfaces are the local
analytic graphs \(t=h_{il}(s)\), \(t=h_{lk}(s)\). On both,
\(b=0\) by the all-equal/all-equal trace. The respective
pair gaps of \(a\) vanish along the two graphs. These
identities extend along the analytic graphs across \(s=0\).
The analytic field \(b\) therefore factors locally as
\[
 b(s,t)=(t-h_{il}(s))(t-h_{lk}(s))c(s,t).
\]
To justify both factors, divide first by the first
linear graph equation. The resulting analytic quotient
vanishes on the second graph wherever the graphs are
distinct, hence along that entire graph by analyticity,
and admits the second division. In particular \(Db=0\)
at the vertex.

Write \(a_q=\operatorname{Re}(\bar q a)\) for the score
of root \(q\) in field \(a\). Let \(t_0(s)\) be the simple
zero graph of \(a_i-a_k\), and set
\(q_0(s)=(a_l-a_i)(s,t_0(s))\). The three normal slopes
are distinct by (G20) and \(Db=0\). The mean value theorem
gives \(h_{il}-t_0=O(q_0)\), \(h_{lk}-t_0=O(q_0)\).
Consequently \(b(s,t_0(s))=O(q_0(s)^2)\).
For every phase variant the outside pair gap
has a simple zero \(t_\zeta(s)\), which differs from
\(t_0(s)\) by \(O(q_0(s)^2)\). The third score's height
above the outside tie there is
\[
       q_\zeta(s)=q_0(s)+O(q_0(s)^2).
\]
All estimates are uniform over the three phases.
With slopes in fixed strict order, the third label
wins on this normal line precisely when the height is
positive. If it is positive, it wins at the outside
tie. If it is nonpositive, on either side one of the
outer labels beats it by strict monotonicity of the
appropriate pair gap. Thus all three phases either
have or lack the third-label region together near
the vertex, including when \(q_0=0\). In the cyclic
thin region only the one phase with \(\zeta j=l\)
has that region. This is a contradiction.

## The two thin sides have the same label

Let the thin cyclic labels on the two sides be \(j_+,j_-\).
Suppose they differ. There is a unique phase \(\zeta_0\)
mapping these two labels into \(\{i,k\}\).
It has just an \(i,k\) binary interface on both sides.
This is one analytic zero curve through the vertex by
(G20), and each half of this curve is one of the clean
type seams. The vertex satisfies \(a=b=0\): if \(b\ne0\),
(MP1) already gives a regular seam. By the conjugate
price identity (MP2), \(b\) lies on the real line through
\(j_+\) along one half and on the real line through \(j_-\)
along the other half. These two lines in \(\mathbb C\)
differ, so analytic continuation makes \(b=0\) along
the entire curve. The seam identity makes \(a=0\)
there also.

Without loss of generality
\(\zeta_0 j_+=i,\ \zeta_0 j_-=k\).
The seam on one half of this curve then separates
cyclic \(j_+\) from outside all-equal \(k\), and on the
other it separates cyclic \(j_-\) from outside all-equal
\(i\). Their merged phases are
\(\zeta_0 k/i\) and \(\zeta_0 i/k\), distinct because
\(i,k\) are different cubic roots of unity. In each
merged phase the adjusted complex score has zero
gradient on the corresponding half. This follows as
in (MP2) of the gluing theorem from a constant winner
on both sides and a full tie. Analytically continue
each gradient identity along the curve. Their
difference gives \(Da=Db=0\), contradicting the
active binary interface for \(\zeta_0\).

Thus \(j_+=j_-\). The phase with \(\zeta j_+=i\)
has one analytic \(i,k\) interface through the
vertex, continuing the cusp boundary adjacent to
\(k\) on both sides. The phase with \(\zeta j_+=k\)
continues the cusp boundary adjacent to \(i\) in the
same way. Their order on the \(t\)-lines is the same
on both sides, so these two analytic branches touch
without crossing. Both preserve their adjacent type
labels along the continuation.

## A closed branch cannot encircle the origin

Let \(\Gamma\) be a simple closed type-seam branch
enclosing the origin. Its rotated copy \(R\Gamma\)
is another such branch. If they share a local analytic
arc, they agree globally, giving a forbidden invariant
analytic curve by the gluing theorem. If not, they
are distinct embedded closed curves, and any contact
is noncrossing by the local description above.
As both bounded interior regions contain the origin,
one must be contained in the other. For instance, on
every arc of one curve outside the other curve the
inside/outside relation is constant and cannot switch
at a same-side contact of the two curves. Equal
enclosed area by rotation forces the bounded regions
and their boundaries to coincide, again a contradiction.

## Both orbit-type supports cannot be connected

Define the open support of a type to consist of the points having
a neighborhood on which that type occurs almost everywhere.
This includes an ordinary label wall with the same type on both
sides. If the two orbit types both occur, their two open supports
cannot both be connected. Consequently an actual balanced
maximizer with no two-equal orbits and with connected open
supports of its occurring types is the simplex at every positive
correlation.

Suppose both supports are connected. At a singular seam point
the two analytic branches in the continuation theorem cut a small
disk into four sectors, alternating in type around its boundary.
Each type has two connected components in that disk, each meeting
one of the four respective boundary arcs. A path in the first
open support connecting its two local components must leave the
disk. Trim such a path at its last departure from the first
component before its first arrival in the second. Its exterior
portion is an arc joining the two boundary arcs of its type and
avoiding the other support. The second open support has the same
property. These exterior arcs can be taken simple and disjoint,
with endpoints on alternating boundary arcs. This is impossible
by Jordan separation in the complement of the disk, viewed as a
disk on the one-point compactification of the plane. Thus the
type seam is regular everywhere.

Every connected component of the closed regular seam is a proper
embedded analytic curve without boundary. Such a component is a
simple circle or a proper line, each of which separates the plane
into two components by the Jordan curve theorem. The two
connected type supports lie on opposite sides since both occur
locally along the seam. A distinct seam component would lie in
one of these sides and require both supports in that side. It
follows that the seam has only one connected component. Rotation
preserves the type supports and hence this analytic curve,
contradicting the invariant-seam theorem (MP2).

If only the all-equal type occurs, its centroids all vanish by
rotation invariance. If only all-distinct orbits occur, all
circular widths equal \(1/3\), which gives the simplex by the
strict circular balance comparison. Any remaining mixed-type maximizer therefore has a disconnected
type support. Each closed regular type-seam branch lies off the
origin and bounds a region that excludes the origin.

The [closed-interface energy estimates](THREE_CELL_CYCLIC_CLOSED_SEAM_ENERGY.md)
further constrain closed branches through the second variation.
The [cyclic core replacement](THREE_CELL_CYCLIC_CORE_PURIFICATION.md)
excludes centered and separated off-center bounded orbit supports
under its explicit geometric conditions.
