# Throughgoing interfaces in cleared binary collars

Let \(A\) be an actual balanced planar three-cell maximizing
partition. Let \(T\) be a centered labeled simplex,
\(\delta=\gamma_2(A\ne T)\), \(s=\sqrt{1-r^2}\), and
\(e=\sqrt{2(1-r)}\). Use
\[
 \ell=\sqrt\delta+s\sqrt{8\log(1/s)},\qquad R_c=4\cdot10^6\ell .
\]
Assume the following near-one and proximity bounds:
\[
 \ell\le10^{-11}, \qquad e\le (4\cdot10^{15}U_8)^{-1},
\]
where \(U_8\) is the explicit binary graph support constant
in (BP1) with observation radius \(8\) and slope \(1/100\).

For each of the three reference rays, take physical coordinates
\((u,v)\) respectively tangential outward and normal from its
reference phase \(i\) to its phase \(j\). Consider its rectangular
corridor
\[
       [a,b]\times[-w,w],\qquad
       a=1/16,\quad b=1/8,\quad w=4R_c+2\ell .
\]
For generic cuts \(a',b'\) in the two end intervals
\([a,a+1/256]\) and \([b-1/256,b]\), the actual pair interface
in the intervening rectangle has exactly one arc joining the
two cuts. It has no closed loops there. Any other arc has
both endpoints on the same cut and penetrates by less than
\(10^8\ell\) in the tangential coordinate. Thus in the
trimmed middle every pair-interface point belongs to the
same throughgoing arc. Multiple crossings of a section by
that one arc remain possible.

There is also a centered equilateral triangle with those
three rays as outward side normals, intersecting the actual
interface once on each side, transversely, with the three
different pair tags. The portion of the actual interface
inside the triangle has a single connected component reaching
its boundary. This component meets all three cuts and
contains a genuine triple junction. Other components entirely
inside the triangle remain possible.

## Binary windows and the signed energy

By
[local phase clearing (NCW1)–(NCW2)](THREE_CELL_LOCAL_PHASE_CLEARING.md),
every point in \(B_{1/2-3R_c}\) whose distance from \(T_k\)
exceeds \(3R_c+\ell\) has an open neighborhood without
actual label \(k\). In the selected corridor the reference
spectator \(k\) has angular separation greater than
\(\pi/2\), so its distance is at least \(a\).
Every point of the corridor has norm less than \(1/4\).
The conditions are stable on physical balls of radius
\(4eU_8\le10^{-15}\) about its points. Therefore these balls
contain only the two indicated actual labels, and the
lateral sides \(v=-w,v=w\) of each corridor are pure
\(i,j\), respectively. They are at distance at least \(w\)
from every wrong reference phase. The coarse mismatch is
within the scope of
[the binary window graph result (BP1)–(BP2)](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md#polynomial-support-for-the-binary-collar),
since \(\delta\le\ell^2\).
Every actual pair tie in the corridor thus has a unique
local graph in the square of half-width \(8e\) in its own
normal coordinates with slope at most \(1/100\).

Retain the full signed residual of the
[symmetric pair comparison (NCW2)](THREE_CELL_LOCAL_PHASE_CLEARING.md#a-signed-midpoint-comparison-localizes-the-raw-cut),
\[
 \mathcal E=
 \mathbb E\big[1_{\{A(X)\ne A(Y)\}}\big]-\sum_{e'}J_{e'}(A).
\]
Its pair integrand is nonnegative, and that proof gives
\(\mathcal E\le80s\ell\).
On an actual \(j\)-to-\(i\) disagreement oriented by
\(n_{\rm ref}\cdot(Y-X)>0\), its value is at least \(1/2\).
In fact the cutoff for the matching reference pair reinforces
the wrong-sign disagreement, while either other pair's
contrast has a spectator endpoint, giving signed contribution
of magnitude at most \(1/2\). The cutoffs are disjoint.

## A uniform charge for each reverse crossing

At a pair tie \(q\) in the chosen corridor, let \(n\) be
the actual normal pointing into \(i\). A reverse crossing
at a section \(u=t\) is one with \(n\cdot n_{\rm ref}>0\).
The following test also works for equality. Set
\[
       v_0=\frac{n+n_{\rm ref}}{|n+n_{\rm ref}|}.
\]
It has scalar product at least \(1/\sqrt2\) with both
normals. In the actual graph at \(q\), the two balls of
radius \(s/8\) centered at \(q-sv_0/2\) and \(q+sv_0/2\)
are pure \(j\) and \(i\), respectively. Their normal depths
relative to the tangent line exceed \(s/(2\sqrt2)-s/8\),
whereas the slope bound allows height change at most
\((5s/8)/100\). The graph square includes both balls since
\(s\le e\). On ordered pairs from the first to the second
ball, the normal displacement measured using \(n_{\rm ref}\)
is at least \(s/\sqrt2-s/4>0\). The other endpoint order
gives the same residual since sign and contrast both reverse.

For either order, \(|Y-rX|\le(5/4+1/10)s\): both endpoints
are within \(5s/8\) of \(q\), remain in \(B_{1/2}\), and
\((1-r)|X|<s/10\). Using \(5/4+1/10=1.35\), the joint
Gaussian density is greater than \(1/(140s^2)\). Indeed the
first marginal is greater than \(1/8\), the conditional
normalizing factor is greater than \(1/(7s^2)\), and
\(\exp(-1.35^2/2)>2/5\). Both ordered ball pairs together,
with residual at least \(1/2\) each, contribute more than
\[
     \frac{\pi^2}{140\cdot8^4}s^2>\frac{s^2}{100000}.
                                                               \tag{BCN1}
\]
They are supported in the longitudinal interval of radius
\(5s/8\) about \(t\).

Let \(E\) be the set of regular section positions with a
reverse crossing. Select a finite maximal \(4s\)-separated
set in \(E\). Their \(4s\) neighborhoods cover \(E\), while
their pair test regions for (BCN1) are disjoint. Thus
\[
                    |E|\le 8\cdot10^5\,\mathcal E/s
                       \le 6.4\cdot10^7\ell.               \tag{BCN2}
\]
Regular sections are the noncritical values of the
longitudinal projection restricted to the interface.
These have full measure by Sard's theorem. The set \(E\)
is measurable because a transverse reverse crossing
persists on a neighboring interval.

## Through arcs, caps, and loops

All zeros of the adjusted \(i,j\) contrast in the rectangle
are active pair ties. The spectator cannot be strictly
above both scores there, since that would give an open
spectator phase. The central pair-gradient theorem and
(BP1) ensure the two strict phases on opposite local sides.
At regular end cuts the pair interface is consequently a
compact analytic one-dimensional manifold with boundary.
It has finitely many arcs and loops. For completeness,
the finitely many components follow by a finite subcover
of regular implicit-graph charts on this compact set,
using transversality at the two cuts and the absence of
ties at the lateral sides.

Orient each curve so its tangent in coordinates \((u,v)\)
is the counterclockwise quarter-turn of the normal into
\(i\). Then its longitudinal tangent component is
\(-n\cdot n_{\rm ref}\). At any regular section the signed
crossing sum is \(1\), by the prescribed labels on the
lateral sides. A through arc contributes \(+1\) if oriented
from the inner cut to the outer cut and \(-1\) if oriented
oppositely. Closed loops and arcs returning to the same cut
give zero signed crossing number. These facts also follow
by viewing the signed sum as the change of
\(1_{\{u>t\}}\) along the oriented curve. In particular
a reverse-oriented through arc gives a reverse crossing
on every regular section between the cuts, contrary to
(BCN2). The cuts have separation greater than
\(6.4\cdot10^7\ell\). Hence exactly one forward through
arc remains. An arc returning to the same cut has a
reverse crossing on every regular section between
that cut and its most deeply penetrating point.
By (BCN2) its penetration is less than \(10^8\ell\).

If there is a closed interface loop, use an innermost
one. Its Jordan interior is a connected component \(S\)
of one of the two strict phases. In fact no curve from a
rectangle cut can enter the loop, there is no smaller loop,
and the entire outer trace of this interface has the
other label. Its Gaussian mass is positive and less than
\(1/50\) since the whole rectangle has area at most
\(2w(b-a)\) and lies in \(B_{1/2}\).
If a point of the same label outside \(S\) were within
\(7s\) of a point in \(S\), their line segment would meet
the loop at a tie \(q\). Both points lie in the square
of half-width \(8e\) in the actual frame at that tie.
By (BP1) both would lie in one connected side of a
single graph. This would put them in the same component
\(S\), a contradiction. Thus the remainder of this label
has distance at least \(7s\) from \(S\).
With the conditional drift from \(B_{1/2}\), this
implies \(|y-rx|>6s\) on the own-label recurrence.
The [balanced auxiliary island comparison (NG6)](THREE_CELL_BALANCED_AUXILIARY_ISLAND_EXCLUSION.md#a-noise-scale-moat-exclusion-up-to-correlation-one),
including its extension to all small positive masses,
rules out the loop.

## One central network component meets all three cuts

For all three corridors use one common position
\(t\in[a+1/256,b-1/256]\) outside their exceptional
sets \(E\) and the critical values. A choice exists by
(BCN2), since \(3(6.4\cdot10^7)\ell< b-a-1/128\).
At this section every corridor has just one intersection:
the signed crossing sum is one and no reverse crossings
occur. If \(v_j\) is the outward direction of reference
ray \(j\), take the triangle given by the three halfplanes
\(x\cdot v_j\le t\). On each side the part in its reference
corridor is the chosen transversal. The rest of the side
has the corresponding pure labels: the side directions
relative to its own ray lie in \([-60^\circ,60^\circ]\),
so the other reference rays are at distance at least
\((\sqrt3/2)t\), while the distance to the side's own ray
is at least \(w\) off the corridor. Its largest radius
is \(2t\le1/4\). Phase clearing therefore applies all
along these remaining side portions. There are exactly
three boundary intersections, one from each pair.

Inside the triangle, take the essential interface as a
finite graph by local analytic stratification and
compactness. Degree-two subdivisions may be added.
The strict winner regions are defined by analytic
inequalities. The closure and local finiteness of the
essential boundary strata follow from Corollaries 2.8
and 2.11 of [Bierstone and Milman](https://www.numdam.org/item/PMIHES_1988__67__5_0/).
On a small surrounding circle of each interior vertex,
the number of changes involving any one label is even:
the label is entered and exited equally often in a cyclic
list of strict winners. This is equivalent to even incidence
for each label on the edges at that vertex. On summing
these parities over all interior vertices of a connected
component of the graph, each interior edge contributes
twice. The boundary edge tags of that component therefore
have even incidences for each label. A nonempty subset of
the three distinct pair tags has this property only if it
contains all three. Hence precisely one graph component
reaches the boundary and it meets all three crossings.
It contains a genuine triple: away from such a junction,
a local interface carries a single pair tag, and two-label
interfaces are regular at these central radii.
Continuation to infinity and the number of central junctions
remain open.


## Selecting the three tagged cuts near the center

Under the same hypotheses, the entire comparison also works
on the three corridors with
\[
 a_{\rm in}=10^9\ell+100eU_8,\qquad
       [a,b]=[a_{\rm in},2a_{\rm in}]
\]
and the same \(w\). In particular one connected component
meeting all three tagged cuts and containing a genuine
triple junction lies within the corresponding triangle
in \(B_{4a_{\rm in}}\).

Indeed \(a_{\rm in}<.011\) from the imposed bounds on
\(\ell,e\), and \(w<.017a_{\rm in}\).
The physical graph-support radius obeys
\(4eU_8\le .04a_{\rm in}\).
Thus each binary-support ball still stays far from the
reference spectator and inside \(B_{1/2-3R_c}\),
and each lateral side is pure.
The reverse-crossing comparison (BCN2) is unchanged.
Use the relative end intervals
\([a,a+a/16]\) and \([2a-a/16,2a]\) for generic cuts,
so the shared interval of regular selection has length
\(7a/8>3\cdot6.4\cdot10^7\ell\).
This gives the common transversal and its triangle
entirely in \(B_{4a_{\rm in}}\).
