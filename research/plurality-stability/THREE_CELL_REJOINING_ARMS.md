# A surface comparison for paths that split and rejoin

Let \(A\) be an actual balanced planar Gaussian three-cell maximizer,
\(0<r<1,\ h=\sqrt{1-r^2}\le .008\), and \(T\) the regular simplex.
Throughout assume
\[
 S'_r(A)\le S'_r(T),\qquad W_A\le W_T,\qquad
 p\text{ an adjusted triple tie},\quad P=|p|\le .00002 .
\]
Keep the partition fixed in the derivative. The two-step disagreement
is \(W_A=2N_A(\theta)-N_A(2\theta)\) with
\(N_A(t)=1-S_{\cos t}(A)\) and \(\theta=\arccos r\).
[RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
gives both comparisons at a minimum-ratio witness.
[RT1](THREE_CELL_RECEIVER_TRANSFER.md) makes the tie a regular
trivalent junction. Measure lengths in physical arclength.

**Consequence (RA3).** Cut the jump graph transversely at any generic
radius between 21.1 and 22 about zero. Take the component of \(p\)
and contract the connected pieces left on deleting all bridges
(edges whose deletion disconnects the component). This gives a tree.
If \(A\) is nonsimplex, one of the following must occur.

* A cycle passes through \(p\).
* On some branch from \(p\), **before its first further branching in
  the tree**, there is a piece with just two incident bridges and
  distinct attachment points at internal distance less than \(6h\).
  In fact it fails the two-route test below. If it consists of two
  edges between the attachments, their **combined** length is below
  \(5h\), and the interior label has substantial additional source
  outside the lens near both endpoints.

The conclusion holds with four-valent vertices away from the root.
In particular arbitrary networks beyond the first branching in the
tree are harmless for this test. [BA1](THREE_CELL_BRANCHING_ARMS.md)
had forced a cycle somewhere along the traced paths. Here many cycles
can be passed, including repeated splits on the same arm. We have no
general exclusion of the two alternatives or proof of a central tie.

## A test on an arbitrary finite family of paths (RA1)

Use any finite probability distribution on embedded triples of simple
unit-speed paths in the actual graph, disjoint in each triple except
at \(p\), starting along its three different germs and of individual
lengths in \([20,21]\). Different triples may overlap. On each path
mark any finite collection of subarcs whose two incident labels, in
left-right order, agree with those at the starting germ. A tag is the
unordered pair of labels. Vertices and endpoints can be ignored in
surface integrals. The marks may depend on the realization.

For actual ordered points \(x,y\) of the graph let \(b(x,y)\) be the
probability that both occur and are marked, and \(v(x,y)\) the
probability that both occur with at least one unmarked. Write
\(c(x,y)=2\) for equal tags and \(1/2\) otherwise. On the chosen
paths write \(c_{ij}=2\) for \(i=j\), \(1/2\) otherwise, and use
the straight simplex reference densities \(J_{ij}(s,t)\) of
[UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md). In particular
\(hJ_{ii}=hJ_d\) is the standard correlated bivariate normal
density divided by \(2\pi\).

**RA1.** The following inequality suffices for \(A\) to be the simplex,
up to the usual symmetries and null sets:
\[
 {\mathbb E}\sum_{ij}\iint_{\text{at least one unmarked}}
 h c_{ij}J_{ij}(s,t)
 \log\!\left(\frac{.88(1-b(x,y))c(x,y)}
                   {v(x,y)c_{ij}}\right)\,ds\,dt\ \ge 0.       \tag{1}
\]
Here \(x,y\) are the chosen points at parameters \(s,t\).
Only events of positive probability contribute. In particular
\(1-b\ge v>0\) in the integral. The test allows a loss on one
subgraph to be covered on another. It uses arclength, tags and
path probabilities, with no curvature or angle input.

### Allocating the actual interaction

Use the positive functional \(\mathcal J_r\) of
[OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md) with planar joint
density \(K=K_r\) against ordinary arclength. For each realization
reserve the full \(hcK\) on marked pairs and \(.12hcK\) on **every**
other ordered pair of the entire graph, even if a point is absent
from the chosen paths. The expectation leaves
\(.88(1-b)hcK\) at each pair. Distribute this equally per unit
probability over the events counted by \(v\), discarding it if
\(v=0\). Simple paths and disjointness give multiplicity one.
For \(\zeta=\log(K/J_{ij})\) and \(a>0\),
\[
                   ae^\zeta\ge 1+\zeta+\log a .
\]
Use the ratio in (1) as \(a\). On marked pairs \(c=c_{ij}\).
Retain their full exponential remainder \(H\), the integral of
\(hc_{ij}J_{ij}(e^\zeta-1-\zeta)\). Set
\[
 Q=H+.12E,\qquad E=h\iint_{\text{not both marked}} cK
\]
on the actual graph, with absent points counted as unmarked.

Thus the actual scaled functional dominates the expectation of \(Q\)
plus the usual linear comparison on the chosen triples, by (1).
Extend each path \(p+u_i(s)\) artificially by a unit-speed straight
ray after its end. Write \(D_i=s^2-|u_i(s)|^2,\ G=\sum_i\int\phi D_i\),
\(S=\sum_i u_i\), with \(\phi\) the scalar normal density. The
truncation in [FR (1)](THREE_CELL_FINITE_ARM_RIGIDITY.md#truncating-the-surface-comparison)
costs at most \(\epsilon=10^{-79}\) for each triple. The linear
bound only uses common origin and unit speed. Since
\(h(\mathcal J_r(A)-\mathcal J_r(T))\le0\), some **one** realization
satisfies
\[
 Q+\frac{\int\phi f(\sum_iD_i-3P^2-2p\cdot S)}{\pi(1+r)}
       \le\epsilon,\qquad
 .119G+Q\le .252P^2+.34P\int\phi|S|+\epsilon,                 \tag{2}
\]
using the marginal \(f\) of UA1. Choose it by the first inequality,
which implies the second. Fix this realization hereafter.
As in BA1, \(G<.00007,\ Q<.0000083\).

### Recovering balance when marks have gaps

We verify the changes needed in
[FR (2)–(10)](THREE_CELL_FINITE_ARM_RIGIDITY.md#the-charge-for-replacing-the-inside-of-a-disk).
Stop the three paths at their first hits of a common circle about
\(p\) as in FR. The resulting three faces define the comparison
assignment by the germ labels. Its traces agree on every marked
open portion before stopping, by preservation of sides along a
simple arc. Write \(\mu=\sqrt{2\pi}\gamma_2(\,\cdot-p)\).
For stopping radius \(T_0\le R\) as there, the normalized mismatch
inside is bounded by
\[
 \pi R e^2 G+C Q,\qquad
 (R,C)=(2.35,4600),\ (7,14000),\ (12,24000).                 \tag{3}
\]

Here are the charges proving (3). For first point \(x\) at
\(t=|x-p|\le R\) and \(|x-y|\le uh,\ 0\le u\le1\),
\[
 h^2K(x,y)\ge .999(2\pi)^{-3/2}\phi(t)
 \exp[-(u+.0041(R+.0001))^2/2].
\]
This follows by conditioning at \(x\), using \(h/(1+r)<.0041\).
On any component of length at least \(h\) the length in
\(B_{uh}(x)\) is at least \(uh\), by a path to the sphere or
containment. Thus a decreasing radial lower bound integrates
against at least \(h\,du\) on the unit interval, by layer cake.

Charge the full circle at every radius with an unmarked crossing
on these components, including all points off the chosen paths.
The first point supplies coefficient at least \(.12/2=.06\)
in \(Q\). For later returns of the paths use an inward crossing
as in FR. At \(D_i<4\) use the unchanged \(\pi R e^2G\) bound.
At a marked inward crossing with \(D_i\ge4\), take the preceding
\(h\) on that path, available since \(s\ge2\). For a marked
neighbor the log ratio is at least
\((4-2P(2R+h)-2P^2)/4\), by the same-path chord bound.
The remainder fraction \(1-(1+\zeta)e^{-\zeta}\) exceeds .25.
For any unmarked neighbor use \(.12E\). In both cases the
coefficient is at least .06. These first endpoints are disjoint
from the unmarked ones. Thus radial coarea for both charges uses
the single coefficient
\[
 \frac{2\pi R(2\pi)^{3/2}}{.06\cdot.999
 \int_0^1\exp[-(u+.0041(R+.0001))^2/2]\,du}<C .
\]

Fill short components of length \(l<h\) as in FR. They cannot
contain part of the connected chosen triple, which reaches
radius at least 2.35 by (2) and FR (2). For an outermost fill
meeting the disk its area is at most \(\pi l^2\), and the
translated density there is at most \(1.11\) times the minimum
original density on the component, since the diameter is at most
\(h\). Use all ordered pairs of this component in \(.12E\).
The resulting coefficient is at most
\[
 \frac{1.11\sqrt{2\pi}\,4\pi^2h}{.12}
 \exp[(1+.0041(R+h+P))^2/2]<C .
\]
These first endpoints are again separate. On almost every
remaining circle all crossings are stopped marked crossings
with the correct sides. At least one such crossing exists and
the two assignments agree throughout the complementary intervals.
This proves (3).

At 2.35 the direction separation of FR holds since
\[
 \frac{.67+4(.21)}{2\pi}+1-e^{-.005}+e^{-2.35^2/2}
 +\frac{\pi(2.35)e^2(.00007)+4600(.0000083)}{\sqrt{2\pi}}
 +.00002<1/3 .
\]
For the later stops both coefficients in (3) fit the original
FR1 allowances. All the signed width calculations concern the
comparison faces, including along unmarked pieces. Consequently
[FR (4)–(9)](THREE_CELL_FINITE_ARM_RIGIDITY.md#finding-the-directions-and-integrating-the-widths)
apply with \(X=\max(P,10^{-27})\), giving
\(\sqrt G<X,\ Q<.035X^2,\ \max_i|\angle(v_i,\tau_i)|<9X\)
in the recovered frame.

### The diagonal squares with holes

Suppose \(P=X\). In the diagonal remainder calculation following
FR (9) keep marked pairs only. For the unmarked parameters
\(U_i\subset[0,20]\) of each path, conditioning as above with
\(R=20\), and using the first \(h\) of available component
length, gives
\[
 Q\ge .002\sum_i\int_{U_i}\phi(s)\,ds .
\]
Indeed \(t\le s\), and the coefficient at \(u=1\) including
\(.06\) exceeds .002. In FR's lower bound \(Y^2/2-YZ\) the
subtracted term is nonnegative before its sign, so it suffices to
charge the omitted positive term. Use \(Y\le40P/1.9\), both
orders and \(h\int J_d(s,t)\,dt\le\phi(s)/(2\pi)\).
Including the diagonal coefficient two, the loss is at most
\(80000QP^2<10^{-5}P^2\). The FR tail and mixed error still
leave \(H>.038P^2\), impossible. Therefore \(P<10^{-27}\)
and FR (5) with the recovered frame gives
\(d(A,T_\tau)<10^{-25}\) as in FR (10).
[FR3](THREE_CELL_FINITE_ARM_RIGIDITY.md#a-uniform-first-moment-test)
now yields exact rigidity. This proves RA1.

## Two routes through a piece (RA2)

On each of the three arms allow ordinary stretches with the
original ordered sides, interspersed with pieces offering two
edge-disjoint simple routes to the same next point. Mark just
the ordinary stretches. Allow a final split with two such routes
continuing separately to total length at least 21 from \(p\).
Require that all choices give simple embedded triples, that
distinct pieces, stretches and arms use disjoint edges, and
that every choice reaches length at least 20. The two
alternatives in one piece may share vertices. Choose fairly
and independently in each piece. Stop at 20 on ordinary
stretches or at a piece boundary if first reaching 20 there.
If 20 is reached inside a piece finish that route or stop at
21, whichever comes first. At a final split take the chosen
route to 21.

**RA2.** It suffices that each returning piece admit routes
satisfying the following table, testing each route separately,
or that both routes have constant tag individually and their
lengths sum to at least \(5h\).

| Number of different tags on the route | Sufficient route length |
| --- | ---: |
| 1 | \(2.25h\) |
| 2 | \(4h\) |
| 3 | \(6h\) |

There is no tag condition on final splits. More generally one
may sum the bounds (4) below in expectation over the whole triple
and require a nonnegative total. This permits individual losses.

Indeed on every unmarked pair \(b=0,\ v\le1/2\), since even
one specified unmarked point requires one particular choice.
Across arms the logarithm in (1) is positive. Within an arm,
the log term **including** the multiplier \(c_{ii}=2\) is at
least \(-1.65\), since \(2\log(.88/2)>-1.65\). On the square
of one chosen route the lower bound is
\(2\log(.88)+2\log(4)\,1_{\rm equal\ tags}\).
At least \(1/n\) of the \(J_d\) mass there has equal tags if
there are at most \(n\) types. In fact \(J_d\) is a positive
semidefinite kernel, by removing positive one-point factors and
expanding \(\exp(rst/h^2)\) in powers. Apply the squared norm
inequality for a sum of \(n\) vectors to the tag indicators.

For a chosen route interval \(I=[a,d]\), write
\[
 M=\int_I\phi,\qquad C=2\pi h\int_{I\times(\mathbb R\setminus I)}J_d .
\]
The square has scaled mass \(M-C\) in these units. Charging
both orders of every other same-arm pair involving the route
gives the lower bound, in units of \(1/(2\pi)\),
\[
 g_n(M-C)-3.30 C,\qquad
 (g_1,g_2,g_3)=(2.51,1.13,.66).                              \tag{4}
\]
Between two distinct routes in that realization we have charged
the potential loss twice, which is safe. Every relevant interval
starts at \(a<20\), ends at \(d\le21\), and truncation at 21
leaves at least a full unit if applied.

### The two exits from an interval

For either boundary \(w\in[0,21]\), the one-way crossing
probability of a standard correlated normal pair is at most
\(.445h\phi(w)\). Condition on the variable above \(w\),
bound its density by \(\phi(w)\), and integrate to obtain
\[
 \frac{h\phi(w)}r[\phi(\alpha)+\alpha\Phi(\alpha)],
 \qquad \alpha=hw/(1+r).
\]
Use exchangeability at the upper exit. Therefore
\(C\le .445h(\phi(a)+\phi(d))\).

If \(d-a\ge lh\) for \(l\le6\), replace \(d\) by \(a+lh\)
in this upper bound and in a lower bound for \(M\).
Set \(c=h(a+lh/2)\le .161\). By log concavity of \(\phi\),
\[
 M\ge h\phi(a)(1-e^{-cl})/c,\quad
 C\le .445 h\phi(a)(1+e^{-cl}),\quad
 \frac C M\le .445 c\coth(cl/2).
\]
The last expression increases with \(c\), by \(\sinh u\ge u\).
Substitution at .161 and the three indicated lengths gives
\(C/M<g_n/(g_n+3.30)\). This proves the table.

### Unequal lengths

Condition on the preceding choices, so \(a\) is common to
the two alternatives. For constant tags with total length
at least \(5h\), use lower lengths \(xh,(5-x)h\) in increasing
order with \(0\le x\le2.5\), taking \(x\) to be the smaller
actual length in units of \(h\) capped at 2.5. Truncation does
not affect either lower bound. In units \(h\phi(a)\), (4) at
a lower length \(l\) is at least
\[
 B(l)=2.51(1-e^{-.161l})/.161-5.81(.445)\,2 .
\]
For \(l\ge2.5\) replace the last 2 by \(1+e^{-.161l}\),
calling the result \(B_+(l)\). Indeed the derivative in \(c\)
of \(2.51\int_0^l e^{-ct}dt-5.81(.445)(1+e^{-cl})\) is at most
\(le^{-cl}(5.81(.445)-2.51l/2)<0\).
If \(x\le1\), the actual short interval loses at most \(3.30\)
since \(C\le M\le h\phi(a)\), and \(B_+(4)>3.30\).
For \(1\le x\le2.5\), \(B(x)+B_+(5-x)\) is concave and
positive at both ends. Fair averaging proves the assertion.
This proves RA2, including arbitrarily many successive pieces
in a finite graph.

## Reading the test from the graph (RA3)

Use [G20 and the local continuation facts](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#the-local-graph-and-its-three-faces).
The cut component is a finite plane graph with interior degrees
three or four after suppressing ordinary points and leaves on
the cutting circle. A generic circle avoids vertices and cuts
transversely by local finiteness and the one-dimensional critical
value theorem on the regular arcs. We need no connectivity of
the strict winners. Edges not on any cycle are exactly the
bridges, and contracting the remaining components gives a tree.

Every subtree beyond a bridge contains an original boundary leaf.
Otherwise the bridge alone cuts off an interior subgraph. At
each interior vertex the number of incident edges containing
any fixed label is even, by reading the sectors in cyclic order.
Sum this parity on the subgraph for a label on the bridge.
Internal edges contribute twice and the bridge once, impossible.

Suppose no cycle contains \(p\). Its three edges are bridges.
Root the tree at \(p\). On each branch follow bridges through
successive pieces having just one outgoing bridge, until a
boundary leaf or a piece with at least two outgoing bridges.

* At a piece with one outgoing bridge the incoming and outgoing
  bridges have the same ordered sides in the direction of travel.
  Both attach through the exterior face of the piece, since
  the two outside subtrees each reach the cutting circle without
  meeting the piece again. On the exterior boundary walk insert
  the two bridge stubs. The walk between the stubs follows a
  single adjacent label, because at every turn it follows the
  sector between consecutive edges. The reverse side gives
  the other label. Equivalently a thin regular neighborhood
  of the piece has an outer boundary crossing just the two
  stubs, with a constant label on each intervening arc. Other
  components are disjoint and can be avoided by taking the
  neighborhood sufficiently thin. This also covers coincident
  attachment vertices, where one may continue directly.
* For distinct attachments there are two edge-disjoint simple
  routes through the piece. At a branching piece there are
  two such routes from the entry to distinct outgoing bridges,
  allowing a route of length zero inside the piece. To see the
  latter, add a sink joined by one edge for each outgoing bridge
  at its attachment. Every separating cut has size at least two:
  a proper split of the piece crosses at least two edges since
  every internal edge lies on a cycle there. A cut leaving the
  whole piece together crosses all sink edges. The same cut
  argument works for two distinct attachments without the sink.
  For completeness, send one unit along a simple path. Allow
  traversal of unused edges and reversal of used edges. If the
  target cannot be reached, the reachable set has only saturated
  outward edges on its cut, whose total flow is one, impossible.
  Augment along a second path, cancel reversals and discard cycles
  to obtain two edge-disjoint paths.
* At the branching piece continue the two routes through their
  different outgoing bridges to boundary leaves, selecting any
  simple continuation in each subtree. Each completed path
  has length greater than 21 by the radius of the cut. Since
  only one alternative at a time is taken, shared internal
  vertices of the alternatives do not matter. Distinct branches
  of the tree are disjoint. In particular no condition on later
  two-attachment pieces is needed.

This realizes RA2 whenever each two-attachment piece encountered
before branching passes its test. Internal distance at least
\(6h\) suffices since every route then has that length.
The contrapositive proves RA3.

### Where a surviving two-edge lens must get its label

For such a piece the two exterior bridges reach the outside and
the two edges form a Jordan curve. The remaining sector at each
endpoint, between the two edges on the inside, has the same
third label \(k\). The length bound in RA3 and the planar
isoperimetric inequality give area below \(25h^2/(4\pi)\) for
the entire interior, including any other components there.
At either endpoint \(z\), the internal-cut consequence
[JA3](THREE_CELL_JUNCTION_ARCLENGTH.md#the-initial-cost-at-a-junction)
gives \(T_r1_{A_k}(z)>.331\).
Under \(Y\sim N(rz,h^2I_2)\) the entire interior has probability
at most \(1-\exp(-25/(8\pi^2))<.272\), by taking a centered disk
of the same area in this radially decreasing density. Hence
\[
 \Pr(Y\in A_k\text{ outside the lens},\ |Y-rz|\le2.5h)>.015 .
\]
The ball lies in \(B_{2.59h}(z)\) since \(|z|\le22\).
This is a necessary source condition at **each** end. The
argument does not exclude nearby sources from a different
part of the network.

Run the [directed scalar checks](check_three_cell_rejoining_arms.py)
with the repository Python environment and assertions enabled.
They verify the new numerical inequalities. The surface,
topological and signed balance arguments are analytic inputs.
