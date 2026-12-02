# A smooth Gaussian cell boundary cannot switch neighboring labels

Let \(A\) be an actual planar three-cell Gaussian noise-stability
maximizer with three positive prescribed masses at \(0<r<1\).
Let \(O_i\) be the open strict-winner regions of its adjusted scores
\(V_i=T_r1_{A_i}-\beta_i\), and let \(C_i=\overline{O_i}\) be its
essential closed cell. A connected, one-sided embedded \(C^\infty\)
boundary component of \(C_i\) cannot contain open jump arcs of
both pair types \(i,j\) and \(i,k\). In particular, a whole cell
cannot agree up to null sets with a bounded \(C^\infty\) Jordan
domain. This excludes all bounded smooth convex cells, without
a reflection hypothesis.

## The analyticity obstruction at a switch

By one-sided embedded boundary we mean that locally the component
is a smooth curve, and \(C_i\) lies on one closed side and fills
that side in a neighborhood. This applies to an ordinary smooth
domain representative since \(O_i\) agrees almost everywhere
with the given cell, and \(C_i\) is its essential support. The
adjacent phase is determined on each nongenuine-triple part of
the boundary. Indeed \(i\) approaches from its interior, and at
least one other strict winner approaches from the outside. The
strict winners cover the plane up to a null set. If just one of
\(j,k\) approaches the point, the other has no strict winners
in a neighborhood. Thus the exterior phase is locally constant
along the boundary away from the genuine triples. Continuity of
the scores gives \(V_i=V_j\) or \(V_i=V_k\) on the corresponding
boundary arcs, including any points of dormant equality.

The genuine triple set is locally finite. If the two different
neighbors occur on open arcs of the same connected smooth
boundary component, follow the curve between the arcs. Its
compact subarc contains finitely many genuine triples, so there
is a point \(p\) at which consecutive boundary intervals have
different neighbors. The strict winners of all three labels
approach \(p\). In particular the pairwise score gradients at
\(p\) are nonzero by the distinct-gradient result at genuine
triples. The same interface regularity gives locally analytic
pair level curves through \(p\).
[Regular pair arcs and locally finite genuine triples, G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

Choose coordinates tangent and normal to the smooth boundary at
\(p\). The two analytic score level curves \(V_i=V_j\) and
\(V_i=V_k\) are graphs over that tangent direction, since they
agree with the boundary on the respective approaching arcs.
The boundary is a single \(C^\infty\) graph, so the two analytic
graphs have the same Taylor coefficients of every order at
\(p\), by their equality to the boundary on respective sides.
The analytic graphs therefore coincide near \(p\). All three
scores are equal on this common curve.

The tangential derivatives at \(p\) now agree. The three normal
derivatives are distinct because the three gradients are distinct.
In a smaller neighborhood this strict order of the normal
derivatives persists. Integrate each score difference from the
common curve in the transverse direction. The highest normal
derivative wins on one side and the lowest on the other, with
strict inequalities. Hence the middle label has no strict
winner near \(p\), contrary to a genuine triple. This proves
the connected boundary component assertion. At a triple where
the same neighbor occurs on the two incident arcs, this argument
has only one analytic graph and does not give an obstruction.

Complete adjacency gives open \(i,j\) and \(i,k\) arcs for the
whole label \(i\). A bounded Jordan domain has a single
boundary component, so the asserted domain is impossible.
More generally, suppose a whole label has a bounded connected
smooth domain representative with finitely many boundary
components. Each component is a Jordan curve with one
neighbor on its regular open arcs. There must be two components
with different neighbors by complete adjacency. The two
components belong to boundaries of different complementary
domains of this connected bounded cell. If \(O_j,O_k\) were
both connected, each would lie in its respective complementary
domain, since neither strict winner can cross \(C_i\). The
closures of these different complementary domains are disjoint
for a smooth compact boundary with distinct embedded components.
This would preclude \(j,k\) adjacency. Thus at least one of the
other strict-winner sets must be disconnected.
[Complete adjacency](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#complete-adjacency)

## Finite smoothness at a continuous-tangent switch

At a switch with a one-sided \(C^1\) boundary, the triple
cannot have three positive sector angles strictly below
\(\pi\), since the tangent winner of the smooth cell has
opening \(\pi\). In the collinear case use analytic local
coordinates \((s,t)\) where the two extreme labels have
contrast \(t\). The middle score minus the lower extreme
score is \(q(s)+\lambda(s,t)t\), with \(q(0)=q'(0)=0\)
and \(0<\lambda(0,0)<1\). The cell with a one-sided smooth
boundary is an extreme label, since the middle winner has
zero tangent opening. Its adjacent label switches exactly
when \(q\) changes sign. The two interface graphs are
\(t=0\) and the analytic graph of its equality with the
middle score. Their difference vanishes to the order of
\(q\), since the transverse derivative of that pair contrast
is nonzero. A genuine switch therefore has an odd contact
order \(m\ge3\), and the glued boundary is \(C^{m-1}\) but
fails to be \(C^m\) at that point. The order is finite, since
an analytic \(q\) with all Taylor coefficients zero would
give a common-score wall, with the middle label absent
locally.
[Local coordinates at collinear triples](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

There is a uniform finite order on the following restricted
families. Fix a compact positive-correlation band \(J\),
a finite radius \(R\), and a family of actual balanced
maximizers closed under strong planar convergence at
parameters in \(J\). Suppose every maximal triple tie of
every member in a neighborhood of \(\overline B_R(0)\) has
pairwise distinct gradients with a uniform positive separation.
Suppose also that no member has a regular open two-label jump
arc in that neighborhood on which the third adjusted score
equals the two maximal scores and the third label is absent
locally. Then the finite contact orders of collinear genuine
triples in \(\overline B_R(0)\) are uniformly bounded.
The maximal-gradient hypothesis holds in the common
central-radius range of the central interface compactness
theorem. The hypothesis excluding dormant common-score
walls is separate. Both hypotheses hold for all balanced maximizers
on compact correlation bands in \([339/500,1)\), on every closed
disk of radius \(R<3\). In that regime a switching boundary on
such a disk fails to be \(C^N\) for a finite uniform \(N\).
[Central dormant-wall exclusion](THREE_CELL_CENTRAL_DORMANT_WALL_EXCLUSION.md)
[Uniform maximal-tie gradient separation in a central disk](THREE_CELL_CENTRAL_INTERFACE_COMPACTNESS.md#uniform-separation-at-every-maximal-tie)
[Regular dormant common-score walls](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#a-dormant-score-along-an-entire-interface-component)

To prove uniformity, suppose the orders tend to infinity.
Use strong compactness and convergence of centered prices,
spatial score derivatives, positions of the triples, and
their common gradient directions after subsequences. Keep
the ordered extreme and middle labels fixed. The limiting
scores tie at the limiting point, and the extreme contrast's
normal derivative there is bounded away from zero. All
fixed-order derivatives of the extreme score equality graph
converge by repeated implicit differentiation, since all
score derivatives converge locally and the normal derivative
stays nonzero. Hence every Taylor coefficient of the middle
contrast restricted to the limiting analytic equality graph
vanishes. The three scores then agree along a segment of
the graph. The ordering of the normal derivatives persists
by the assumed gradient separation. As before the two
extremes win on opposite sides and the middle label is absent
locally. This is the excluded dormant common-score wall of a
member of the closed family, a contradiction.
