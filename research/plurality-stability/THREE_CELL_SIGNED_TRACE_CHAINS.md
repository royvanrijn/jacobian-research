# Signed traces through Gaussian three-cell networks

Let \(A\) be an ordinary balanced planar noise stability maximizer,
\(0<h=\sqrt{1-r^2}\le .008\). Use \(b=h/\sqrt r\) and
\(D=\overline B_{.09/h}(0)\) in physical coordinates. All graph
pieces tested below are in \(D\). Measure lengths and areas in
units of \(b\) and \(b^2\), respectively. No derivative comparison,
two-step inequality or assumption of a central tie is needed.

A **passage** is a finite connected piece of the actual jump graph
with just two incident exterior half-edges. Its attachments \(p,q\)
are genuine junctions. All incidences at its vertices other than
the two specified exits must be included. We allow \(p=q\).
A **chain** alternates passages and ordinary regular connecting arcs.
Truncate the two outside arcs if desired. Count each arc by
arclength and each passage by \(|p-q|\), its straight chord length.
Call the resulting parameter \(t\). No open edge is used twice.
An endpoint of a passage is marked, even for a chord of length zero.

The following conclusions concern actual interfaces, including
four-valent contacts. A chain can turn through arbitrary angles.

* **ST1.** On parallel cuts, disjoint directed returns of the
  labels pay the sum of their squared crossing counts divided
  by their transverse spans, as in (2). In particular even
  isolated thin folds have a scale-dependent obstruction.
* **ST2.** Across each passage the exterior tag is conserved.
  One direct transition or two transitions through the remaining
  label suffice on almost every cut across its chord. Formula (3)
  controls their combined local cost.
* **ST3.** A chain continuing at least 25 each way from a mark
  must encounter a passage of diameter greater than \(.01\)
  in this window. In fact for the passages meeting the window
  in positive parameter length,
  \[
                 \sum_B \operatorname{diam}(B)^2 > .054^2 .
  \]
  Thus an isolated passage between two such arms must have
  diameter greater than \(.054\). Neither bound uses the number,
  topology or total internal length of the passages.
* **ST4.** Every compact jump component in \(D\) has outer
  perimeter greater than \(5.5\) and encloses area greater than
  \(2.23\), including all bounded faces. This holds for arbitrary
  compact networks.
* **ST5.** A whole compact component cannot be a closed chain
  of passages of diameter at most \(.01\) and ordinary connectors,
  with at least one mark. There is no length restriction.

* **ST6.** A connected junction core of diameter at most
  \(.002\) whose exits all have disjoint continuations of
  length 25 through passages of diameter at most \(.00025\)
  must be one trivalent vertex with quantitative rank.

Here is a wider version of ST3 and ST5. On the open chord of each
positive-length passage, at almost every longitudinal coordinate,
take all transverse intersections of that passage with the normal
line. Let \(a(t)\) be the larger of their transverse span and their
maximum distance from the chord line. Use zero on connectors.
It suffices for the first exclusion of ST3 that \(a\le .01\) and
there be at least two intersections on those passage cuts.
The multiplicity is automatic if removing any single interior
edge leaves the attachments connected. For ST5 also require the
entire passage to lie within \(.01\) of the closed chord, including
at zero length. Thus long narrow passages are allowed.

## Stability and directed returns

Use scaled positions \(X=x/b\), scores \(F_i=T_r1_{A_i}\)
evaluated at \(x\), and \(f=\phi(0)\). The gradients below are
in \(X\). Write
\[
 G_i=\nabla F_i/(2f\sqrt r),\quad \alpha_{ij}=|G_i-G_j|,
 \quad w(x)=\sqrt r\,\exp\!\left(\frac{h^2|x|^2}{2(1+r)^2}\right),
 \quad W=1.00102 .
\]
Then \(w\le W\) in \(D\). On disjoint regular arc pieces, with
\(d\) an oriented label difference divided by \(\sqrt2\), we have
\[
 \int w\alpha v^2\,ds \ \ge\
 \iint \phi(|X-Y|)\langle d_X,d_Y\rangle v_Xv_Y\,ds_Xds_Y .
 \tag{1}
\]
This is [JA6](THREE_CELL_JUNCTION_ARCLENGTH.md), with
[FM2](THREE_CELL_PROJECTED_INTERFACE_MULTIPLICITY.md) giving the
measurable-speed and projection argument. The translation and
normal identities of [Heilman and Tarter, Lemmas 4.8 and 5.4](https://arxiv.org/pdf/2011.05583)
concern maximizing partitions. The unconstrained speeds here
use the additional coordinate of the maximizing cylinder.

By [KC2](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md)
the Lipschitz bounds for \(G_i\) and \(G_i-G_j\) are
\(.607\) and \(1.214\). The single-label estimate uses half the
absolute second Hermite moment since that moment before taking
absolute values is centered. Also \(|\nabla F_i|\le f\sqrt r<.4\).
By [JA3–JA4](THREE_CELL_JUNCTION_ARCLENGTH.md), \(F_i\ge .3317\)
in the closure of strict wins of \(i\), and
\(\alpha_{ij}\le1-\pi F_k^2/4\) for the other label \(k\).
At a genuine junction all three pair norms are at most \(1-.086\).

Take coordinates \((t,u)\) along a line and its positive normal
\(n\). A transverse crossing from \(i\) to \(j\) in increasing
\(u\) is a directed edge \(i\to j\) on the three labels. Its
projection Jacobian \(J=|dt/ds|\) satisfies
\[
                   \alpha J=(G_j-G_i)\cdot n>0 .
\]
Indeed the adjusted pair score vanishes on the interface
and increases across it. The speed \(Jv(t)\) in (1) gives local
cost \(w\alpha J v^2dt\) and a kernel mass \(v(t)dt\) there.

On each cut choose disjoint simple directed cycles of these
label edges, with no crossing reused. Their order in \(u\)
does not matter. For a cycle \(C\) of \(m_C=2\) or \(3\) edges
let \(D_C\) be its span in \(u\). On summing \(\alpha J\)
around it, each \(G_i\) occurs with opposite signs at two
positions. The cyclic sum of the distances is \(2D_C\), so
the total is at most \(1.214D_C\).

Suppose all selected crossings lie in a rectangle of length
\(L\) and width \(H\). Then
\[
 \boxed{\quad \int\sum_C\frac{m_C^2}{D_C}\,dt
       \le \frac{1.214 W}{\chi f}\exp((L^2+H^2)/4) .\quad}     \tag{2}
\]
Here \(\chi=1,\ 3/4,\ 1/2\) if the entire selection uses at
most one, two or three tags, respectively. With a single tag
the integral of the sum of inverse spans is consequently below
\(.762\exp((L^2+H^2)/4)\).

To prove this take \(v_C=m_C/D_C\) on that cycle, using
the Jacobian above. First restrict to bounded weights on
finitely many pieces, keeping whole cycles. The local side
is at most \(1.214W\) times the integral in (2). That integral
is also the total scalar kernel mass. With two tags orient
towards their common label. Projection of the two unit vectors
onto their bisector gives \(\sqrt{3/4}\) on both, and the
perpendicular kernel form is nonnegative. With three tags
sum tests multiplied by the components of \(d\), giving
squared inner products. Their matrix is \(3I/4+\mathbf1
\mathbf1^\mathsf T/4\), which dominates \(\mathbf1
\mathbf1^\mathsf T/2\). These comparisons use positivity of
the spatial Gaussian kernel, also immediate by expanding
\(\exp(X\cdot Y)\) after factoring out the radial terms.
Jensen on two independent normalized mass samples bounds
the scalar pairing below by the squared mass times
\(f\exp(-\operatorname{Var}X)\), where the trace variance
is at most \((L^2+H^2)/4\). Cancel the mass and exhaust.
All choices can be made measurably by ordering transverse
crossings and taking the first admissible finite selection.

For example a returning pair with span at most \(c t\)
on \(\epsilon<t<T\) contributes at least
\(\log(T/\epsilon)/c\) to the inverse-span integral.
A lens with labels \(i,k,j\) in that order is an open path
on the labels. Applying this return test to it would be invalid.

## From a passage to an exterior tag

Orient each spatial edge arbitrarily. Give it the vector of the
label on its left minus that on its right, using coordinate
vectors. This vector changes sign with the edge orientation.
The sum for edges pointing out of a vertex vanishes by cycling
around that vertex. This includes tangencies by the
[local graph after G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions).
Summing over a passage shows the two exterior vectors are
opposite, hence the connectors of a chain share one fixed tag.

For \(p\ne q\) use the chord from \(p\) to \(q\) as horizontal
axis and the left normal as \(n\). Cut the passage between
its attachments. Summing conservation on the part to the
left, with subdivision at crossings, gives a net label
difference \(\mathbf e_j-\mathbf e_i\) across the cut, with
\(ij\) the connector tag. In fact an edge pointing right has
its left label above it and its right label below. Thus the
directed crossings contain a path \(i\to j\) or
\(i\to k\to j\), by deleting cycles. Critical cuts and vertex
cuts are null by coarea and finiteness. This argument uses
only edges of the passage and tolerates backtracking.

Let \(a\) be the cut quantity defined above. For a cut of
multiplicity one use the passage diameter instead, unless
it is already bounded by the chosen allowance. The diameter
is always an admissible upper bound, since the cut meets
the chord and both endpoints belong to the passage.
For the selected path,
\[
                 \sum \alpha J\le 1-.086+1.214a .             \tag{3}
\]
For a two-edge path evaluate both differences at the first
point at an error of at most \(1.214a\). There \(k\) is a
winner in closure, so JA4 bounds the telescoped pair.
For a direct crossing, if some crossing involves \(k\),
then \(F_k\ge(.3317-.4a)_+\) at the direct one. This gives
(3) by JA4. If all crossings have tag \(ij\) and there is
more than one, a reverse crossing is present. Subtract its
opposite-signed projected derivative to bound the positive
one by \(1.214a\). In the single-crossing case compare to
the junction at \(p\) using the diameter. This proves ST2.

## One comparison along the chain

Replace each passage by its chord, obtaining a unit-speed
curve \(Z(t)\). On connectors use their actual arclength.
Take the origin at any mark, \(L=25\) and
\(v(t)=(1-|t|/L)_+\). On each passage cut use ST2 and
speed \(Jv(t)\) on the selected crossings. Project the kernel
in (1) onto the unit label vector of the connector tag.
Orient the direct edge for projection 1 and both edges of
the two-step path for projection \(1/2\) each. The omitted
orthogonal form is nonnegative, even though its pairings
have both signs. The retained scalar measure at time \(t\)
has total mass \(v(t)dt\) supported within \(a(t)\) of \(Z(t)\).
The test uses no division by a small projection.

Put \(g(y)=2\bar\Phi(1.73+y)\) for \(y\ge0\). On a connector
at distance \(y\) from a mark along that connector, JA2 gives
\(\alpha\le1-g(y)\). Indeed \(g(0)<.086\). On the interval
from the origin each connector starts at a mark in the
direction of travel, so we can use \(g(|t|)\). More generally
use the nearest mark on either end if available. Denote the
saving by \(s(t)\), taking \(.086\) on passages. By (3) the
local side is bounded by
\[
           \int (W-s(t)+1.216a(t))v(t)^2\,dt ,
\]
using \(1.214W<1.216\).

For \(z=|t-u|\) and \(\delta=a(t)+a(u)\), the shifted
kernel is at least
\[
 \phi(z+\delta)\ge
 \phi(z)(1-z\delta-a(t)^2-a(u)^2).
\]
Since \(v(u)\le v(t)+z/L\), integrating the loss costs at most
\[
 \int \left[(4fa+2a^2)v^2+(2a+4fa^2)v/L\right]dt .
\]
Indeed the absolute first and second Gaussian moments are
\(2f\) and 1. The unshifted line cost
\(\int v^2-\langle v,\phi*v\rangle\le\|v'\|_2^2/2=1/L\)
follows by integrating squared differences. Hence
\[
 \int s v^2\le
 \underbrace{1/L+(W-1)2L/3}_{=.057}
 +\int \left[C(a)v^2+E(a)v/L\right]dt,                       \tag{4}
\]
where \(C(a)=(1.216+4f)a+2a^2,\ E(a)=2a+4fa^2\).
This is a simultaneous test with the actual widths and
distances to junctions.

The integral of \(g(|t|)v^2\) on \([-3,3]\) exceeds
\(.057+.0089\). If the sum of squared passage diameters
were at most \(.054^2\), each diameter \(d\) would be at
most \(.054\). Then \(C(d)+E(d)/L\le3.01d\), and the time
spent on this chord is at most \(d\). The right correction
in (4) is at most \(3.01(.054)^2<.0089\).

To cover arbitrarily many passages assume \(a\le .01\).
On the passage portions only, use
\[
 E(a)v/L\le .00415v^2+E(.01)^2/(4\cdot .00415L^2).
\]
The integrated constant is below \(.002\), and
\(.086-C(.01)-.00415>.0535\). Thus (4) requires
\[
 2\int_0^3\min(g(t),.0535)(1-t/L)^2\,dt\le .059 .
\]
The integral including the factor two exceeds \(.0603\).
This proves ST3.

## Compact components and closed chains

Take a compact connected component of the jump graph. Its
outer face has one closed boundary walk. Indeed it is a
finite connected plane graph by local finiteness, allowing
subdivision of a regular circle. The walk can also be
obtained by tracing the outside of a small regular neighborhood.
There is no bridge, since conservation summed on either side
would give a single nonzero exterior vector. Thus each outer
edge occurs once. The exterior label \(j\) is fixed around
the walk by the adjacent exterior sectors, even at a repeated
vertex. Other components stay away from a sufficiently small
neighborhood of this graph.

Write \(P\) for the walk length and \(S\) for all enclosed
area, including bounded faces with other components in them.
The [PC4 flux calculation](THREE_CELL_ISOLATED_SUBCLUSTERS.md)
and (1) on the outer walk give
\[
 \frac{4r}{e} S \ \ge\ 2f\sqrt r\int_{\rm outer}\alpha\,ds
 \ \ge\ \frac{2f\sqrt r}{W}\frac34 P B(P),\qquad
 B(P)=\sqrt{2\pi x}\,e^{-x} I_0(x),\quad x=P^2/(4\pi^2).       \tag{5}
\]
For the first inequality integrate the Laplacian of \(F_i-F_j\)
on **every** enclosed part of label \(i\), taking zero on \(j\).
Internal jumps contribute with the same sign as the outer
normal derivative. All Laplacians have magnitude at most
\(4r/e\) in scaled coordinates. For the second inequality
project the at most two outer tags onto their bisector as in
(2), then use the [KC7 mean chord bound](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md#binary-loops-at-arbitrary-length-inside-a-fixed-physical-disk).
Its Fourier proof applies to a periodic Lipschitz walk even
with repeated vertices.

Consequently \(P^2/(4\pi)\ge S\ge c P B(P)\) with
\(c=3fe/(8W)\) and \(4\pi c>5\). On \(0<P\le3.21\),
\(B(P)/P\) decreases by the angular integral of
\(\exp(-x(1-\cos t))\), and \(B(3.21)>1\). On
\([3.21,4]\) use \(B>1\) from KC7. On \([4,5.5]\)
both endpoint values exceed \(1.1\), and there is no
interior minimum by the same KC7 derivative calculation.
In each range \(P\ge4\pi c B(P)\) fails. Hence \(P>5.5\),
so \(S>5.5c>2.23\), proving ST4.

For ST5 let \(P_0\) be the length after replacing passages
by chords. If \(P_0\le5.2\), the component is in the convex
hull of this closed curve enlarged by radius \(.01\).
The hull has perimeter at most \(P_0\). For any inscribed
polygon the variation of the curve's projection is at least
twice the polygon's width in every direction. Integrating
over a half-circle gives the perimeter bound, by summing
absolute projections on the polygon boundary and then
approximating the hull. Enlargement adds \(2\pi(.01)\) by
the same width formula, also for a segment or point.
The enclosed area is at most \((5.2+2\pi(.01))^2/(4\pi)
<2.23\), impossible by ST4.

If \(P_0\ge50\), cut opposite any mark and apply ST3.
For \(5.2<P_0<50\) use the chain comparison with \(v=1\)
around the circle. The shorter circular distance bounds
the chord. The line kernel integrated over the nearest
representative loses \(2P_0\bar\Phi(P_0/2)\). The displacement
estimate still holds using the moments on this shorter
domain, with no cutoff error. Since \(.086-C(.01)>.0535\),
measuring from a mark in both directions gives
\[
 2\int_0^{2.6}\min(g(t),.0535)\,dt
 \le (W-1)P_0+2P_0\bar\Phi(P_0/2).
\]
The left side exceeds \(.060\). The right side is below
\(.056\) by splitting at 7 and bounding the decreasing
tail product at each left endpoint. This proves ST5.

## Clusters with several exits

**ST6.** Let a nonempty finite connected core of the actual
jump graph in \(D\) have diameter at most \(.002\), with at
least one genuine junction. Include whole edges between the
vertices chosen for the core, allowing a single vertex as core.
At each omitted incidence suppose one can follow a chain
from the core to parameter length 25 within \(D\), starting
on that incident edge. Require these chains to be disjoint
in open edges from the core and from one another, and every
intervening passage to have diameter at most
\(\epsilon=.00025\). Then the core consists of a **single
trivalent vertex**, and
\[
           \min_{|u|=1}\max_{ij}|(G_i-G_j)\cdot u|>.013 .
\]
This permits arbitrarily many changes inside passages on
every arm, including ones arbitrarily close to the core.
The [SJ3 comparison](THREE_CELL_SHORT_JUNCTION_NETWORKS.md)
has a stronger rank conclusion for uninterrupted launches.

Take two exits and set up the triangular test on opposite
half-intervals as in (4), with a jump of length at most
\(\eta=.002\) at zero. If the tags agree use the projected
test of ST3. The loss from moving all samples off the
connector and chord curve is covered by replacing \(\phi(z)\)
by \(\phi(|z|+2\epsilon)\), at cost at most
\(4f\epsilon\int v^2\) by its kernel mass and
\(2v(t)v(u)\le v(t)^2+v(u)^2\).
Across opposite halves the additional shift costs at most
\[
 2\int_0^\infty z[\phi(z+2\epsilon)-
             \phi(z+2\epsilon+\eta)]\,dz\le\eta .
\]
This follows by integrating the derivative in the shift
and using \(\int_0^\infty z(z+c)\phi(z+c)\,dz=\bar\Phi(c)\).
On the passages \(.086-1.214\epsilon>g(0)\).
The extra costs sum to less than \(.0089\), contradicting
the full saving in ST3. Thus there are at most three exits.

For distinct tags we prove that the two starting pair norms
sum to more than \(.94\). Suppose otherwise. On each arm
write \(x\) for the larger of its starting pair norm and
\(.05\). The average of the two values is at most \(.495\)
if at least one norm exceeds the floor, and at most \(.05\)
otherwise. Put
\[
 R_t(x)=2\Phi(Q(x)+t)-1,\qquad Q(x)=\Phi^{-1}((1+x)/2).
\]
These increasing maps compose by adding times and are
1-Lipschitz in \(x\) by JA2.

Along a connector JA2 propagates the upper bound by \(R_t\).
Along a passage chord of length \(d>0\), let \(H=G_i-G_j\)
for the exterior pair. Its tangential component at either
end has magnitude at most \(.607d\) since the pair score
has equal values at the ends and the component is
\(1.214\)-Lipschitz. Its component on a fixed perpendicular
unit vector satisfies the JA2 derivative bound along the
chord, even off the interface. In the tilted normal proof
of JA2 the perpendicular and longitudinal Gaussian coordinates
are still independent, and one uses the signed component
in place of the norm, reversing the perpendicular if needed.
Thus the absolute terminal component is at most
\(R_d(|H(p)|)\). When \(|H(q)|\ge .05\), the loss in passing
from the component to the norm is at most
\((.607d)^2/.05\), by the difference of squares. Otherwise
the floor suffices. A zero chord incurs no loss.

Induction now bounds the pair norm on connectors through
time \(t\le3\) by \(R_t(x)+3(.607)^2\epsilon/.05\), using
\(\sum d^2\le3\epsilon\) for completed chords. Inside a
passage the selected sum of projected derivatives is at
most the incoming norm plus \(2(1.214)\epsilon\), by moving
both terms to its entrance. Thus on the first three units
the total unweighted cost density is at most \(R_t(x)+.0062\).
Farther out it is at most one by (3). Convexity of
\(1-R_t\) and \(Q(.495)<.67\) give an integrated saving
before the \(.0062\) errors of at least
\[
 4\int_0^3\bar\Phi(.67+t)(1-t/25)^2\,dt>.577 .
\]

For the kernel, keep the full signed vector. Orient both
exterior vectors for inner product \(1/2\) and each selected
path so its normalized differences sum to its arm's unit
vector. In the Hilbert space of the Gaussian kernel let
\(k_X\) denote the point vector at \(X\). Then
\(\|k_X-k_Y\|\le\sqrt f\,|X-Y|\) by expanding its square.
Collapsing every selection to its chord changes the integrated
vector of label differences tensored with \(k_X\) by norm
at most \(M=2\sqrt f\,\epsilon\int v=50\sqrt f\,\epsilon\).
By (1) the original norm is at most \(\sqrt{W\,50/3}\),
since (3) is below one on all passages. Thus the increase in squared norm under collapse is at most
\(2M\sqrt{W\,50/3}+M^2<.066\). The collapsed comparison costs
at most \(\eta+f\) beyond the line cost, by the shift
integral above and the half-strength interaction between
opposite arms. The entire allowance for the saving is therefore
\[
 .057+\eta+f+.066+6W(.0062)<.577 ,
\]
contradicting the lower bound.

Summing vertex conservation over the core excludes one
exit. Zero exits contradict ST4 by containment in a disk
of radius \(.002\), and two would have equal tags. So
there are three distinct tags. If there are two distinct
vertices, project the label gradients at one of them along
their joining line and order them in the perpendicular
direction. Each pair component along the line is at most
\(.607\eta\) in magnitude by equal adjusted scores. The
two consecutive perpendicular gaps sum to at most \(.914\).
Moving these pairs to the corresponding exits shows their
starting norms sum to at most
\(.914+2(.607)\eta+2(1.214)\eta<.94\), impossible.
At a single vertex the same ordering for any direction
with all pair components at most \(.013\) would give
\(.914+2(.013)=.94\), also impossible. The local graph
classification and three exits force trivalence.

## Scope and checks

The [EM4 covering](THREE_CELL_EARLY_MERGERS.md) permits
repeated mergers inside a disk. For the example
\(y=\pm\eta x(1-x)\) on \([0,1]\), a two-sided passage
has \(a\le\eta/2\). At \(\eta\le.02\) ST3 covers chains
of these lenses even with intervening curved connectors
of arbitrary lengths, provided the two continued lengths
reach 25. The [balanced short lens examples](THREE_CELL_BALANCED_SHORT_LENS_CLUSTER_OBSTRUCTION.md)
are only optimal against changes inside prescribed windows.
Neither extension of the scores to stationary exterior arms
nor cylinder stability is available there.

Beyond the small-core test, a cycle with three or more
exterior incidences need not have
a conserved single tag across its cuts. Equally, a covering
disk of radius \(.28\) gives no \(.01\) transverse bound.
These cases and short chains ending at other branches remain
open. There is no new unrestricted correlation interval.

Run `.venv/bin/python -B research/plurality-stability/check_three_cell_signed_trace_chains.py`
with python-flint and assertions enabled. The checker uses
right rectangles of mesh \(1/4000\) for decreasing integrands
and positive-series lower bounds for the Bessel endpoint
tests. The graph, coarea and variation arguments are analytic.
