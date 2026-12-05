# Delete disjoint compact interface networks at relative stress cost

Let \(9/10\le r<1\), \(h=\sqrt{1-r^2}\), and consider an
ordinary planar three-cell partition whose interface contains
three proper disjoint tagged arms from a common apex \(p\),
with distinct tags and only the apex shared. The three
arms form the skeleton. Assume all remaining interfaces
are a finite family of disjoint compact connected finite
analytic graphs, contained in \(B_M(0)\). Each graph lies
entirely in an open component of the complement of the
skeleton, so no extra component touches or attaches to
the skeleton. Fill the bounded complementary regions of
each graph, discarding nested fills, and use the undisturbed
exterior label of the corresponding skeleton component on
each filled set. The result \(B\) has only the skeleton
interfaces and the same tags on them.

Let \(E_{\rm ext}\) be the sum of the label-plane surface
interactions with at least one endpoint on the extra
interfaces, in the normalization of (LO5) or (OA2).
Then
\[
                         d(A,B)\le C_M h E_{\rm ext}.       \tag{CE1}
\]
The constant is uniform in \(r\in[9/10,1)\). No lower bound on
the lengths or separations of the extra components is needed.
[The positive tag interaction (OA2)](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#an-unoriented-surface-bound-from-stability)

## A connected component

Take one extra graph \(K\) of total Euclidean arclength
\(\ell>0\). Its connected finite graph admits a closed
Euler traversal after doubling every edge. Parametrize
that traversal by arclength on \([0,2\ell]\); its occupation
measure is exactly twice arclength on \(K\).
Divide this interval into \(N=\lceil 2\ell/h\rceil\)
pieces of equal length at most \(h\). For any pair in a
single piece, its image points have Euclidean separation
at most \(h\) and both have norm at most \(M\).
The product absolute surface density is therefore at least
\[
       (2\pi)^{-2} h^{-2}\exp[-M^2/(1+r)-r/2]
                         \ \ge\ c_M h^{-2}.
\]
In the label-plane interaction every ordered pair of
tags has coefficient at least \(1/2\). Restrict the
Euler-parametrized pairs to the union of the \(N\) same-piece
squares, and divide by four for the two traversals of each
endpoint. If \(E_K\) denotes the self-interaction of the
entire graph with all its tags, this gives
\[
   h E_K\ge c'_M\frac{\ell^2}{hN}
       \ge c''_M\,\ell\min(\ell/h,1).                        \tag{CE2}
\]
For the last bound use \(hN\le2\ell+h\). This estimate
is also valid for isolated closed analytic loops.

## Area of the filled components

The fill of \(K\) is its union with all bounded
components of the planar complement. It lies inside
\(B_M\) and inside the same skeleton component.
The latter follows because a proper skeleton arm
disjoint from \(K\) cannot enter a bounded
complementary component of \(K\).
The fill has Euclidean perimeter at most \(\ell\):
the perimeter is supported on the outer analytic arcs
of \(K\), each counted at most once.
The Euclidean isoperimetric inequality and the area
of \(B_M\) therefore give
\[
      |\operatorname{Fill}K|
          \le \min\{\ell^2/(4\pi),\pi M^2\}
          \le C\min\{\ell^2,M\ell\}.
\]
When \(\ell\le h\), compare its first bound to
\(\ell^2/h\) in (CE2), using \(h\le1\).
When \(\ell>h\), use the \(M\ell\) bound.
Thus \(\gamma_2(\operatorname{Fill}K)\le C_M h E_K\).

Fills of disjoint compact connected planar graphs are
disjoint or nested. This follows by placing either graph
in one connected component of the complement of the
other and using the unbounded complement to define
the fill. After retaining the maximal fills, the
undisturbed exterior label around each fill is well
defined in its skeleton component. One can see this
by a sufficiently small regular neighborhood of the
finite analytic graph, whose outer boundary is a
connected closed contour in that component, disjoint
from the other retained graphs and the skeleton. The
ordinary partition has constant label in a neighborhood
of this contour. Filling the bounded parts changes
no label along the skeleton. Equivalently, after
filling the extra networks the resulting indicators
have zero distributional derivative on each open
skeleton component, so are constant there. Summing
the fill estimates and using the positivity
\(E_{\rm ext}\ge\sum_K E_K\) proves (CE1).

## A uniform variant without a fixed location bound

Keep the disjoint compact finite analytic graphs and the
nonattachment hypothesis, with at most a countable locally
finite family and no prescribed location bound. If a filled
graph meets \(B_R(p)\), then its graph meets that ball.
Otherwise the connected ball would lie in one bounded
complementary component of the graph, contrary to its
containing the skeleton point \(p\). Hence the fills are
locally finite, and every nested chain has a maximal fill.
The exterior labels and deletion are defined as above.
The energy estimates sum by monotone convergence.
Let \(\mathfrak E=hE_{\rm ext}\) and \(|p|\le1\).
There are absolute \(c,C>0\) such that, if \(0<\mathfrak E<c\),
\[
                            d(A,B)\le C\mathfrak E^{9/10}.
                                                               \tag{CE3}
\]
To prove this, fix a radius \(R\ge2\) temporarily and
let \(D\) denote one fill. Every circle about \(p\)
has a point on the proper skeleton and thus outside
the fill. At almost every positive radius \(t\), if
a positive part of this circle lies in \(D\), its
angular width is at most \(\pi\) times the number of
outer-boundary intersections. In fact there are at
least two intersections and the circle's width is at
most \(2\pi\). The ratio of largest to smallest
Gaussian density on this circle is at most
\(e^{2|p|t}\). Polar integration and arclength coarea
therefore give, with \(\nu=\phi_2\,d\mathcal H^1\) on the interfaces,
\[
  \gamma_2(D\cap B_R(p))\le
             \pi R e^{2|p|R}\,\nu(K\cap B_R(p)).
                                                               \tag{CE4}
\]
The bound uses the Euclidean radial derivative of
magnitude at most one on the arcs of \(K\).

For a graph of length \(\ell\ge h\), use its doubled
Euler traversal as a closed path. For each point of
the traversal in \(B_R(p)\), retain its next
arclength interval of length \(h/2\), interpreted
periodically. If \(x\) is the initial point and \(y\)
a retained partner, then \(|x-y|\le h/2\) and
\[
  K_r(x,y)\ge
       c h^{-2}\phi_2(x)
        \exp[-\kappa(R+2)^2-C h(R+2)],\qquad
                   \kappa=\frac{1-r}{2(1+r)}\le \frac1{38}.
\]
Indeed divide (OA3) in its absolute surface
normalization by \(\phi_2(x)\) and use
\(|y|^2\le |x|^2+h|x|+h^2/4\). Integrating the next
interval of length \(h/2\), dividing by the doubled
multiplicities and keeping the factor \(1/2\) for the
tags gives
\[
 hE_K\ge c e^{-\kappa(R+2)^2-C h(R+2)}
                            \nu(K\cap B_R(p)).
\]
Combine with (CE4).

If \(\ell<h\) and the fill intersects \(B_R(p)\), all
of \(K\) lies in \(B_{R+h}(p)\). Indeed the fill is
contained in the convex hull of \(K\), and the
diameter of this hull is at most \(\ell\).
Use the same kernel comparison for all pairs
\(x,y\in K\), allowing \(|x-y|\le h\).
The Gaussian densities across \(K\) and its fill
have multiplicative ratio at most
\(e^{C h(R+2)}\). Euclidean area of the fill is
at most \(\ell^2/(4\pi)\), so in this case
\[
 \gamma_2(D\cap B_R(p))
    \le C e^{\kappa(R+3)^2+C h(R+2)} hE_K
\]
using \(h\le1\).
Summing these two comparisons over the graphs gives
\[
 d(A,B)\le C(1+R)e^{\kappa(R+3)^2+C R}\mathfrak E
                       +\exp[-(R-|p|)^2/2].
\]
The last term charges the entire exterior union just
once. Set \(R^2=(19/10)\log(1/\mathfrak E)\) for sufficiently
small \(\mathfrak E\). Since \(\kappa\le1/38\), the leading
power of \(\mathfrak E\) in both terms is at least \(19/20\).
The factors polynomial or exponential in \(R\) cost less
than \(\mathfrak E^{-1/20}\) for small \(\mathfrak E\).
This gives (CE3).

## Use in the arclength comparison

Suppose now that \(A\) is balanced, maximizing, and
has \(S'_r(A)\le S'_r(T)\). Keep the three skeleton
arms in the uniform arclength comparison, and replace
its reserve \(G\) by \(G+hE_{\rm ext}\).
The same kernel lower bound preserves this extra
nonnegative term and gives (UAO2) with the enlarged
reserve. The relative Gaussian strip estimate applies
to \(B\). As soon as \(G+hE_{\rm ext}\) is small,
(CE1) gives its three masses \(1/3+O_M(G+hE_{\rm ext})\);
without a location bound use \(1/3+O((G+hE_{\rm ext})^{9/10})\)
from (CE3). Both suffice in the fixed phase-separation check.
The alignment of the three anchored ray widths
therefore acquires only the same-order mass error,
which is absorbed by the square-root term. Consequently \(G+hE_{\rm ext}=O(|p|^2)\),
with a constant depending on \(M\) only if one uses
the bounded-location estimate. In the signed coarea
and apex cancellation, use the skeleton partition \(B\)
in place of \(A\) for label areas. Its balance error is \(O_M(|p|^2)=o(|p|)\) in the
bounded-location version, and \(O(|p|^{9/5})=o(|p|)\)
without that assumption.
The stress comparison itself remains on the actual
maximizer \(A\). The signed relation
\(\int\phi(s)S(s)\,ds=-3p/4+o(|p|)\) is unchanged.
Then the nonnegative remainder contradiction forces
\(p=0\) for sufficiently small \(|p|\) and \(h\).
Using (CE3), the required smallness is independent of
the locations of the extra components. With \(p=0\) the whole reserve vanishes,
so (CE2) also excludes positive-length extras. Thus the
graph-free apex closure extends to the specified compact
extra components.
[Uniform arclength control](THREE_CELL_UNIFORM_ARCLENGTH_STRESS_BALANCE.md)
[Apex cancellation](THREE_CELL_UNIFORM_ARCLENGTH_APEX_CANCELLATION.md)

## Uniform exclusion across positive correlations

There is a single \(p_\circ>0\) such that, at any \(0<r<1\),
a balanced planar maximizer satisfying \(S'_r(A)\le S'_r(T)\)
and the stated skeleton and compact-extra hypotheses is the
simplex whenever \(|p|\le p_\circ\).

Indeed the graph-free cancellation gives this for \(r>r_0\)
for some \(r_0<1\), which may be chosen larger than \(.9\).
Below \(.881\) the global comparison already applies. On
\(I=[.881,r_0]\), (OA6) gives a positive uniform lower bound
\(g_I\) for \(S'_r(A)-\mathcal L_r(A)\) over nonsimplex
maximizers. The skeleton alone gives
\(\mathcal L_r(A)\ge S'_r(T)-C_I|p|^2\) by (OA9);
the remaining interface interactions are positive.
Thus \(|p|^2<g_I/C_I\) contradicts the upper simplex
derivative on this compact band. Taking the minimum
of the two smallness neighborhoods gives \(p_\circ\).
[Compact-band surface gap and displaced-arm comparison](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#quadratic-loss-at-a-common-displaced-junction)
· [Global comparison through \(.881\)](THREE_CELL_D875_EXTERIOR_0881.md)

The extension allows arbitrary finite internal graph topology
in each extra component. Entry for networks attached to the
skeleton or with additional unbounded components remains open.
