# Directional interface signs of three-cell Gaussian maximizers

At an actual planar three-cell noise-stability maximizer, the signs of
a translation mode on the three pairs cannot be chosen independently.
If two cyclically oriented pairs have only nonnegative normal
components in a direction, the remaining pair has only nonpositive
components there. The labels are then ordered along almost all fibers.
If all normals on one pair are parallel, the third label is monotone
along the common tangent, the other two labels have exclusive fibers
in that direction, and every strict-winner component is unbounded.

A nonsimplex maximizer agreeing with the simplex outside a compact set
therefore needs mixed normal signs on at least two pairs in every
direction. This bounds the angular spread of its three pair interfaces.
Each pair must also have a curved arc in the compact discrepancy.

## A cut on one oriented sign class

Fix \(0<r<1\) and an actual planar maximizer with positive prescribed
masses. Orient the pairs \(12,23,31\) cyclically, with
\(d_{ij}=e_i-e_j\) and \(N_{ij}\) pointing from \(i\) to \(j\). The three
incidence vectors have squared norm two and mutual dot product minus
one. Write \(\nu_e\) for Gaussian surface measure and
\(a_e=|\nabla T_r(1_i-1_j)|\) on the corresponding interface.

Use the form \(Q^{(1)}(f)=\int a f^2d\nu-r\langle f,K f\rangle\) of
the first extra-coordinate block. It is nonnegative, and for each
vector \(v\), \(s_v(e,x)=v\cdot N_e(x)\) is a null vector. Fix a
nonzero \(v\). For \(e=12,23,31\), let \(D_e^\pm\) be the regions
where \(s_v\) has the indicated strict sign. Integrals between sets
of interface points will use
\[
 [E,F]_v=\iint_{E\times F}M_r(x,y)|s_v(x)s_v(y)|\,d\nu(x)d\nu(y).
\]
If \(D=D_e^+\), the translation equation and the cyclic dot products give
\[
 \sum_{f\ne e}[D,D_f^-]_v
 \ \ge\ 2[D,D_e^-]_v+\sum_{f\ne e}[D,D_f^+]_v .
                                                               \tag{DO1}
\]
Indeed \(Q^{(1)}(1_Ds_v)=r\langle 1_Ds_v,K1_{D^c}s_v\rangle\).
In the cross integral the opposite sign on the same tag has coefficient
minus two. The other tags have coefficient plus one for an opposite sign
and minus one for the same sign. The inequality with \(+\) and \(-\)
interchanged follows from \(-v\). In (DO1) the right side can also include
\((1-r)\|1_Ds_v-P_V(1_Ds_v)\|_{L^2(a\nu)}^2/r\), where \(P_V\) projects
onto translations in \(L^2(a\,d\nu)\). This is the known first-block gap
applied to the cut field. All cut fields are bounded, with finite pair
integrals by the extra-coordinate form bounds.
[Translation equations and the extra-coordinate gap, G17–G18](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#negative-index-and-the-higher-hermite-blocks-at-a-maximizer)

The directional field \(s_v\) is nonzero because the active space is
two-dimensional. It cannot be supported on only one tag. In that case
taking absolute values on that tag strictly improves the interaction
if both signs occur, since its self-kernel is strictly positive.
It follows that the field has one sign there. Its interaction is then
nonzero on each of the other tags, because the cross coefficient is
minus one and the Mehler kernel is strictly positive. This contradicts
the translation equation \(rKs_v=a s_v\) where the field vanishes.
All three tags have positive measure by complete adjacency.
[Full active rank and complete adjacency](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#complete-adjacency)

## Ordered fibers and a pair with parallel normals

Suppose the fields on \(12\) and \(23\) are both nonnegative. The
field on \(31\) cannot have a positive sign set of positive measure.
Otherwise (DO1) for that positive sign set forces the negative part of
\(31\) and both other tags' fields to vanish, by strict positivity of
\(M_r\). This would leave only one nonzero tag. Thus
\[
 s_v(12)\ge0,\quad s_v(23)\ge0
                      \quad\Longrightarrow\quad s_v(31)\le0 .
                                                               \tag{DO2}
\]
The same conclusion holds after cyclic permutations or negating \(v\).
The distributional derivative of a label indicator is its inward
normal measure on each incident interface. In (DO2) the first
indicator has nonpositive directional derivative, and the third
has nonnegative directional derivative. By slicing the distributional
identity along \(v\), almost every fiber has label 1 on a lower
half-line and label 3 on an upper half-line, allowing empty or full
fibers. The middle interval carries label 2. The same fiber conclusion
holds when a crossing has a zero normal component, with empty intervals
allowed.

If \(s_v(12)=0\) everywhere on that tag up to surface-null sets, the
restriction to tags \(13,23\), now both oriented toward label 3,
has a strictly positive scalar kernel, including between tags. The
restricted \(s_v\) is still null, since it vanishes on the omitted
tag. Taking absolute values as above shows that it has one sign
on the two tags together. Thus the directional derivatives of
labels 1 and 2 have the same sign, opposite to that of label 3.
After choosing the sign of \(v\), label 3 is an epigraph and labels 1
and 2 each occupy lower half-lines. Their disjointness makes them
exclusive on almost every fiber parallel to \(v\). In particular this
applies when the normals on \(12\) are parallel in the unoriented
sense and \(v\) is perpendicular to them.
[Null-space comparison on a retained bipartite component](GAUSSIAN_MAXIMIZER_ADJACENCY_NORMAL_RANK.md#the-translation-kernel-restricted-to-a-bipartite-subgraph)

Whenever a cell indicator is monotone in \(v\), every component of
its strict-winner set is unbounded. Start with a ball in that strict
winner and translate the ball arbitrarily far in the monotonicity
direction. The union of those balls is an unbounded open tube occupied
almost everywhere by the same label, by the fiber description.
Continuity of the adjusted scores implies that the cell's label
weakly wins everywhere in the tube. Any dormant tie is isolated in
the tube, by the point-transfer test in an almost-everywhere pure
ball. The union of the exceptional ties over the two other labels
is locally finite in the tube, since the score equalities are closed
there. The open tube minus those points is path connected, by
detouring around finitely many points on compact subpaths. It is
contained in the strict winner and joins the original ball to
arbitrarily distant points. Thus in (DO2) the two outer labels have
only unbounded components. In the parallel-pair case this is true
for every label.
[Dormant tie isolation, FC4](THREE_CELL_FIRST_CONTACT_VARIATIONS.md#point-transfers-at-a-dormant-interior-score-tie)

## Angular constraints when every label has a bounded component

Assume every label has a bounded strict-winner component. For any
nonzero \(v\), at most one pair can have a field \(s_v\) of one
sign, counting an identically zero field as one-signed. If one
field is identically zero then all cells are monotone in that
direction, as shown above. If two fields have the same cyclic sign,
(DO2) gives monotonicity of two cells. If the two fields have opposite
cyclic signs, their shared label has one sign for its directional
distributional derivative, regardless of the third field. All
three alternatives conflict with the bounded components.

Let \(\omega_e\in[0,2\pi]\) be the length of the shortest closed
arc containing the essential range of the oriented normals on
pair \(e\). Then
\[
                     \sum_{e}\min(\omega_e,\pi)>2\pi .          \tag{DO3}
\]
For the proof, the unit directions in which a pair has one sign
form a closed subset of the direction circle, the union of the
spherical polar of its essential normal support and the antipode
of that polar. Its length is \(2(\pi-\omega_e)_+\): for
\(\omega_e<\pi\) the nonnegative directions form an arc of length
\(\pi-\omega_e\) and the two arcs have no overlap of positive length,
while at or above \(\pi\) the one-sign set has length zero.
The three one-sign sets are pairwise disjoint. Each is proper
because none of the pairs has parallel normals. They cannot cover
a connected circle as a finite collection of pairwise disjoint
proper closed sets. Their total length is therefore strictly
less than \(2\pi\), giving (DO3).

## Application to a compact simplex discrepancy

Suppose a balanced maximizer agrees outside a compact set with
a centered simplex \(T\). If the discrepancy is nontrivial, each
label has a bounded strict-winner component. Moreover all pair
prices coincide. These are the consequences of the exact exterior
pair lines. Thus (DO3) applies. If \(\delta_e\) is the essential
maximum angle between the oriented normals on tag \(e\) and its
constant exterior normal, then \(\omega_e\le2\delta_e\). It follows that
\[
                     \sum_e\min(\delta_e,\pi/2)>\pi .           \tag{DO4}
\]
In particular at least one tag has a deviation greater than
\(60^\circ\), and at least two tags have deviations greater than
\(30^\circ\).
[Bounded components and zero prices from compact exterior agreement](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)

Every straight open \(i,j\) arc in such a maximizer lies on the
corresponding reference line. The full-line score equality and the
exterior limits for the two ends of that line give this restriction.
[Uniqueness of the supporting line of a straight pair segment](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#other-straight-active-segments-lie-on-their-reference-lines)

A tag consisting entirely of straight regular arcs would
therefore have parallel normals, contrary to the bounded-component
criterion. On each tag there is a regular analytic arc whose
curvature is nonzero on an open subarc. Since the exterior walls
are straight, these subarcs occur inside the compact exceptional
region. The argument excludes polygonal compact discrepancies
and candidates with small directional turning. It leaves
general curved candidates at a right contact open.


## Intersections of full score lines

If two nonparallel affine lines are full adjusted-score equalities
for different pairs, their intersection is a genuine noncollinear
triple junction. This applies to supporting lines of straight arcs,
even where the arcs themselves do not reach the intersection.

In fact, at the intersection all three scores agree. If only one
strict winner approaches, its ordinary label occupies a whole
neighborhood up to null sets. One of the two equality lines involves
that label, giving nonisolated dormant ties in a pure neighborhood.
This contradicts the point-transfer test (FC4). If exactly two
strict winners approach, their genuine pair wall near the
intersection is regular by (G20). The third label is absent in a
neighborhood. Each equality line involving the absent label must be
tangent to the actual wall. Otherwise it would cross into the side
occupied by its incident active label and give nonisolated dormant
ties there. An equality line for the two active labels is also
tangent to their wall by nonvanishing of their contrast gradient.
Thus two input lines cannot be nonparallel when exactly two labels
approach. All three approach, and their pair gradients at a genuine
triple are nonzero. Each gradient is perpendicular to its full
equality line. The nonparallel lines force noncollinearity.
[Regularity at a finite endpoint, G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
[Dormant tie isolation, FC4](THREE_CELL_FIRST_CONTACT_VARIATIONS.md#point-transfers-at-a-dormant-interior-score-tie)

As a consequence, suppose all the regular arcs are straight and
the partition has at most one genuine triple point. Then the
balanced maximizer is the simplex. To prove this, there must first
be at least one genuine triple. With none, an actual straight pair
wall continues along its whole line. A finite endpoint would have
both incident winners in its closure, with the third winner absent
in a neighborhood. Nonvanishing of the gradient at the endpoint
continues the pair level curve, and the two signs on its sides
continue the actual pair wall. Any third score equality along the line leaves this local
interface a reduced jump wall, since the third strict winner is
absent and the incident labels occupy opposite sides. Complete nonparallel lines of different pairs would meet in
a genuine triple by the intersection result. Two complete
nonparallel walls of the same pair would meet with zero gradient,
contrary to (G20). Hence all walls would be parallel, violating the
full active dimension.

At a genuine triple, the all-straight hypothesis excludes a
collinear junction. Its two separated cusp walls would lie on
the same straight line through the vertex, which is impossible.
Thus the triple provides one full equality line of each pair,
and all three directions are distinct. Any additional supporting
line of a given tag crosses at least one of the two other-tag
lines nonparallely. It cannot cross at the existing triple, since
two distinct same-tag lines through the triple would make that
contrast gradient zero there. Therefore it produces a second
genuine triple. Under the one-triple hypothesis all regular arcs
lie in the three lines through the same point \(p\).
Their normals give \((x-p)\cdot D1_{A_i}=0\) distributionally
for each cell. In polar coordinates this makes the cells conical
about \(p\). The conical maximizer theorem makes a balanced
partition of this form the centered regular simplex.
[Conical maximizers about arbitrary centers](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#cones-centered-at-an-arbitrary-point)
