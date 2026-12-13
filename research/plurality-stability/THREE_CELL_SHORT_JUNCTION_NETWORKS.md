# Short junction networks at the Gaussian noise scale

Take an ordinary balanced planar three-cell maximizer at
\(r=\sqrt{1-h^2}\), \(0<h\le .008\). Use
\(F_i=T_r1_{A_i},\ V_i=F_i-\beta_i\) with centered winner prices,
\(b=h/\sqrt r,\ \lambda=h/r,\ f=\phi(0)\), and
\[
 a_*=2f/\lambda,\qquad
 \alpha_{ij}=|\nabla(F_i-F_j)|/a_*,\qquad D=\overline B_{.09/h}.
\]
A triple tie means equality of all three \(V_i\). A genuine vertex
belongs to the closures of all three strict winner sets. Edges end
at the next genuine vertex, including four-valent contacts,
unless we explicitly continue by tag. The disk contains \(B_{11.1}\)
even at the largest width.

* **SJ1.** There are absolute \(c>0\) and \(N<\infty\). At every
  maximal tie in \(D\) each tied pair satisfies \(b|\nabla(V_i-V_j)|\ge c\).
  Each \(B_b(p)\), \(p\in D\), contains at most \(N\) triple ties,
  including ties without a junction.
* **SJ2.** For some absolute \(\delta>0\), join genuine vertices
  in the plane at distance at most \(\delta b\). Each nonsingleton
  component meeting \(D\) has at most \(N\) vertices in a single ordered chain.
  Between consecutive vertices the jump set locally is a single
  edge or the two sides of a lens of one fixed middle label.
  Four-valent contacts can be continued by tag. After this
  continuation the trivalent vertices alternate between splitting
  and merging. In particular no mesh with branching inside the
  chain can be built out of arbitrarily many sufficiently short
  steps. Under \(W_A\le W_T\) as in
  [GP1](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md), even the sum of
  \(e^{-|p|^2/2}\) over **all** triple ties in \(D\) is at most
  \(4.7N\), without incident length factors.
* **SJ3.** Every nonempty set of genuine vertices in \(D\) of
  diameter at most \(.001b\) either consists of one vertex
  satisfying [JA1](THREE_CELL_JUNCTION_ARCLENGTH.md) or has
  an edge to a vertex outside the set of length less than \(25b\).
  Thus every nonsingleton SJ2 component contained in \(D\) has an outgoing edge
  of length in \((\delta b,25b)\). In particular, keeping edges
  shorter than \(25b\), a nontrivial component entirely in \(D\)
  cannot consist solely of edges of length at most \(\delta b\).
* **SJ4.** In (6b) of GP1 the two sides of a short lens pay an
  additional directional cost proportional to its span, together
  with curvature and chord costs. Formula (5) below sums over
  lenses without a bound on their number. Formula (6) also
  handles unequal incident paths without a lens hypothesis.

Only the isolation test and the lens cost have numerical constants
independent of compactness. The scale \(\delta\) is existential.
The remaining possibility includes chains attached to a network
at intermediate lengths. None of these conclusions requires
the fixed-partition derivative sign.

## Separation and counting through vanishing width

The issue in SJ1 is uniformity as \(h\) tends to zero, including
centers going to infinity. First consider widths bounded below.
Write \(k=(1-r)/(2(1+r))=h^2/(2(1+r)^2)\).
On \(|p|\le .10/h\) we have
\(k(|p|+2)^2<.002<1-\log 2\).
Thus the [central gradient theorem](THREE_CELL_CENTRAL_INTERFACE_COMPACTNESS.md)
applies with room to spare. The same enlargement works in
[CD4 and the short closed wall test](THREE_CELL_CENTRAL_DORMANT_WALL_EXCLUSION.md).
With half-length \(3/2\), the left side in CD4 exceeds
\(e^{-.002}\) while the right side is below \(1/(3\cdot .86)\).
On a shorter closed wall \(k m_2<.002\), contradicting NT4.
This excludes open triple arcs. The compactness and local
zero count in the same references now apply, by taking a
convergent sequence of rates and centers. The extra collar
contains every \(B_b(p)\) in SJ1.

### A limit with a drift

Consider \(h_n\to0\), \(|p_n|\le .10/h_n\), and pass to a
subsequence with \(b_np_n\to u\), \(|u|\le .10\).
Work in coordinates \(x=p_n+b_nX\). On every fixed ball \(B_R\)
the scaled regular jumps of any single tag obey
\[
 \int \alpha^{-1}ds\le
 \frac{\sup_{B_R}\sqrt{r_n}\exp(k_n|p_n+b_nX|^2)}{\phi(2R)} .
                                                               \tag{1}
\]
Indeed use \(v=1/\alpha\) on compact pieces in
[JA6](THREE_CELL_JUNCTION_ARCLENGTH.md#two-arms-from-the-same-small-region),
then exhaust. Here \(ds\) is scaled length. Since \(\alpha\le1\),
this bounds the local perimeter of every label by
[regularity of the jump graph](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions).
Local BV compactness and a diagonal subsequence give an ordinary
partition \(E\) in the limit in local \(L^1\). The conditional
source in these coordinates has mean
\(r_n X-(1-r_n)p_n/b_n\to X-u/2\) and covariance \(r_n I\).
Prices tend to zero by [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md).
Thus the limiting scores and density relative to the center are
\[
 G_i(X)=\int_{E_i}\phi_2(Y-X+u/2)\,dY,\qquad m(X)=e^{-u\cdot X}.
\]
Score convergence holds with all derivatives, even locally
uniformly on complex compact sets, by the integrable Gaussian
majorant there. Each \(E_i\) wins almost everywhere on itself.

For every bounded measurable \(S\subset E_i\) and rival \(j\),
\[
 \int_S m(G_i-G_j)\,dX
 \ \ge\ e^{-|u|^2/8}
 \iint_{S^2}\sqrt{m(X)m(Y)}\,\phi_2(X-Y)\,dX\,dY .              \tag{2}
\]
Use the one-rival comparison immediately before
[ILC2](THREE_CELL_INTERNAL_CUT.md#use-the-two-binary-endpoints-to-price-finite-changes)
on \(S\) intersected with the rescaled \(i\)-cell. Before
normalization the error in bounding self-interaction by
integrated score difference is at most \(3N(T)/2\) times
the edited mass, where \(N(T)\le3\arcsin(h_n)/(2\pi)\).
Divide by \(b_n^2\phi_2(p_n)\). The density ratios converge
uniformly on bounded sets even when this denominator is tiny.
The kernel identity in (2) follows by completing the square.

### A coincident pair of gradients is impossible

Suppose two maximal scores agree to first order at a point,
taken as zero by translating the limit coordinates (the constant
factor of \(m\) cancels). If all three agree to first order,
use the unit disk \(H\) and all three labels. Otherwise use
a sector \(H\) of the open unit disk with aperture \(\pi-.01\),
excluding its apex. Choose it strictly inside the half-plane
where the common linear part beats the third if the third
also ties. If the third is strictly lower any such sector
works. On \(\epsilon H\) for sufficiently small \(\epsilon\)
only the two selected labels can win in the sector case.

The limit perimeter in \(\epsilon H\) is \(o(\epsilon)\).
Indeed the relevant pair gradients in scaled coordinates are
bounded by \(C|X|\) by the Hessian bound. On every relatively
compact open subset of the punctured small sector or disk,
the prelimit gradients obey the bound with \(C+1\) eventually
and the third label is excluded in the sector case. As
\(b_na_{*,n}=2f\sqrt{r_n}\), (1) and lower semicontinuity of
weighted variation bound the integral of \(1/|X|\) against
the limit perimeter there by a common constant. Exhaust, then
use continuity of this finite measure on shrinking punctured
sets. A point has zero planar perimeter measure.

Rescaling to \(H\), the relative perimeter tends to zero.
By BV compactness on this connected Lipschitz domain one label
fills all but a vanishing fraction along a subsequence.
Take its part as \(S\) in (2), and as rival another of the
selected labels. By the [KC2 Hessian bound](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md)
the score difference is at most \(4\phi(1)|X|^2/2\).
Divide (2) by \(\epsilon^2\int_S m\). The limiting upper
bound on the left is \(\phi(1)<.242\) since the mean squared
radius is \(1/2\). The right tends to at least
\(e^{-.10^2/8}(\pi-.01)/(4\pi)>.242\), a contradiction.
This includes an absent tied label. Convergence of gradients
now gives uniform separation by contradiction.

### Excluding an entire triple arc in the limit

On such an arc all gradients differ in the common normal
direction. The two extremes \(U,L\) win on opposite sides
and the middle label \(M\) is absent locally. Continue along
the regular \(U,L\) equality curve. Analyticity preserves the
third equality and at any finite accumulation point the three
gradients are still distinct. The local implicit graph therefore
continues the same wall with the same ordering. It is a proper
line or a simple closed curve.

On a compact simple segment of length \(l\) use (2) separately
on each side, transferring a normal strip of thickness
\(\epsilon m^{-1/2}\) to \(M\). Divide by \(\epsilon^2\) and
let \(\epsilon\) decrease to zero. Normal coordinates on the
compact smooth segment give half the integral of the inward
score derivative on each left side. Adding the two tests gives
\[
 \int|\nabla(G_U-G_L)|\,ds
 \ \ge\ 4e^{-|u|^2/8}\iint\phi_2(X(s)-X(t))\,ds\,dt .           \tag{3}
\]
The same calculation holds around a closed curve. For \(l=2\)
the left is at most \(2fl\) while the right is at least
\(4e^{-.10^2/8}f(l-2f)>2fl\), using the arclength chord bound
and \(\int_{\mathbb R}|s|\phi(s)ds=2f\). For a closed curve
of length \(l<2\), the divergence theorem and isoperimetry
bound the left by \((4/e)l^2/(4\pi)\). Indeed the contrast has
Laplacian bounded by \(\mathbb E||Z|^2-2|=4/e\) for a standard
planar normal \(Z\), and its normal derivative has constant
sign on the curve. The right is at least
\(4e^{-.10^2/8-1/2}l^2/(2\pi)\), again impossible.

Consequently any triple tie in the limit has a regular
pair equality graph on which the other equality has a
nonidentically zero analytic restriction. If counts in the
scaled unit ball diverged, a point would have unbounded counts
in every neighborhood along a subsequence. Use a fixed local
holomorphic implicit graph there and a small complex parameter
disk with no zeros on its boundary. Uniform convergence and
Rouché's theorem bound the nearby counts by the finite limiting
multiplicity. This proves SJ1.

## One ordered chain, including the contacts

Decrease \(c\) to at most \(.1\), put \(t=c/1000\) and choose
\(\delta=t/(10(N+1))\), increasing \(N\) to at least two.
A component meeting \(D\) with more than \(N\) points
would have a connected subset of \(N+1\) points in the scaled unit ball
about a member in \(D\), by successive addition of neighbors. Thus its
diameter is at most \(N\delta<t/10\)
in units of \(b\).

At a vertex \(p\in D\) take the direction to any other vertex in
the component as horizontal. Taylor's formula at these two
equal targets bounds all horizontal pair derivatives at \(p\)
by \(.968t/20\) in scaled coordinates. By SJ1 order the
vertical derivatives at \(p\) as \(U>M>L\). Throughout the
square of half-side \(2t\) centered at \(p\), each vertical
gap exceeds \(.99c\) while each absolute horizontal difference
is below \(.004c\), by the Hessian bound. Each equality is
therefore a graph of slope less than \(.01\) across the square.
Indeed at fixed horizontal coordinate the values at top and
bottom have opposite signs by integrating the two derivative
bounds from \(p\).

On the \(U,L\) equality graph restrict \(Q=V_M-V_L\).
Where \(Q>0\) there is a band of \(M\) between the \(U,M\)
and \(M,L\) graphs. Where \(Q<0\) only the \(U,L\) interface
is active. The zeros are isolated by the finite-width wall
exclusion. Sign changes are trivalent vertices, positive signs
on both sides give a four-valent contact and negative signs
on both sides give a dormant tie. A tie between two component
vertices in horizontal order lies closer to each than their
mutual distance, since all slopes are less than one (take the
dot product of successive secants). Thus all intervening genuine
vertices belong to the component
by applying this observation to its connecting steps.
A path of length at most \(\delta b\) between component
vertices cannot leave this chart. This proves the claimed
description, with length at most \(1.01\) times horizontal
span on each graph. Continuing contacts by tag joins adjacent
bands and the sign changes alternate. Equivalently, on the
two vertical ends just beyond the extreme vertices one sees
one or two edges on each end, regardless of the number inside.

For the weighted count, integrate [GP1 (5)](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md#the-path-integral)
on \(|y-p|\le .47h\) at each triple tie. The Gaussian integral
of the nonnegative conditional slack there exceeds
\[
 h^2 e^{-|p|^2/2} e^{-.09(.47)-h^2(.47)^2/2}
 \int_0^{.47}t(.33013-.572t-.27t^2)\,dt
 >.0128h^2 e^{-|p|^2/2}.
\]
At any receiver the contributing centers are within \(.94h<b\)
of any one of them, so multiplicity is at most \(N\). Use
\(W_A\le W_T<.0601\lambda^2\) by [RR12](THREE_CELL_RANK_ROUNDING.md)
to finish SJ2.

## The forced edge outside the cluster

We extend [JA2–JA10](THREE_CELL_JUNCTION_ARCLENGTH.md) to \(D\).
Here are the changes in the estimates, with lengths in units of
\(b\). Through distance 25 from any start in \(D\),
\[
 \sqrt r\le w_0(x)=\sqrt r\,e^{k|x|^2}\le1+\eta,\qquad
 \eta=.00106,
\]
since \(h|x|\le .09+25h^2/\sqrt r\). At every triple tie
\(\alpha_{ij}<.914\) by JA4 and the PRJ2 floor \(1/3-.20h\).

On two arms of length 25 whose starts are within \(.001\),
take the triangular function \(v=(1-|s|/25)_+\) on the
comparison line in JA6. The line cost is at most
\(\|v'\|_2^2/2=1/25\). The radial excess costs at most
\(50\eta/3\), displacement at most \(.001\), and different
tags cost at most another \(f\), as in JA5. By JA2 the
gradient saving for average starting gradient at most \(x\)
is at least
\[
 4\sqrt r\int_0^3\bar\Phi(q+s)(1-s/25)^2ds,\qquad
 q\ge\Phi^{-1}((1+x)/2).
\]
For equal tags use \((x,q)=(.914,1.73)\), for different
tags \((.54,.74)\). The savings exceed \(.065,.51\)
respectively, both greater than the corresponding costs.
Thus the tags must differ and the starting gradients sum
to more than \(1.08\).

For an edge returning between two vertices of the set, write
\(d\le .001\) for endpoint distance and \(l\) for length.
We show \(l\le44d\). At \(l\ge50\) the two initial arms
already contradict the preceding same-tag test.

* For \(7\le l<50\), use the JA8 circle argument with constant
  test one. The periodized Gaussian preserves constants.
  Removing the other representatives loses at most
  \(2l\bar\Phi(l/2)<.0033\), the closing jump costs at most
  \(.001\), and the radial excess costs \(50\eta\) at most.
  Together these are below \(.065\).
* For \(3.21\le l<7\) the JA8 mean chord estimate on the
  curve closed by its chord gives interaction above \(l\)
  before deleting the chord. Deletion and radial excess
  cost at most \(2(.001)8f+7\eta\), less than the same-tag
  saving even with the integral stopped at one.
* For \(l<3.21\) the enclosing disk and
  [KC1](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md)
  give total absolute curvature at most
  \(4\pi\phi(1)\exp(\eta+(l+.001)^2/16)\), since
  \(r e^{k|x|^2}\le1+\eta\).
  At \(l\ge.5\), (1) on an initial \(.1\) with diameter
  \(.1\) gives \(\int ds/\alpha\le(1+\eta)e^{.005}/f\).
  Since \(\alpha(s)\le\alpha(0)+.8s\) by JA2, each endpoint
  has \(\alpha>.01\). The normalized pair gradient has
  Lipschitz constant below \(1.214\), so the endpoint normals
  differ by angle less than \(.13\). The curvature bound
  is below \(5.81<2\pi-.13\). Thus a tangent lift has endpoint
  difference below \(.13\) and range below \((5.81+.13)/2<3\).
  Projection gives \(d\ge l\cos(1.5)>.001\). For \(l<.5\)
  the curvature bound is below \(3.094\), giving
  \(d\ge l\cos(1.547)>l/44\).

Suppose all exits have length at least 25. At most one exit
per tag is possible by the two-arm test. The three exit
counts have equal parity because each trivalent vertex
contributes one of each tag, each contact two of two tags,
and each internal edge subtracts two of its tag. With no
exits a whole connected component lies in the scaled ball
of radius \(.023\) around a vertex. The contour and exterior
flux argument of [JA9](THREE_CELL_JUNCTION_ARCLENGTH.md#counting-the-outgoing-arms)
applies there. Explicitly, enclose it in the ball of radius
\(.05\) by a contour in one label \(j\), using a small regular
neighborhood and local finiteness. Take a nonempty component
of the complement of the closed strict \(j\) winners inside.
Its exterior has diameter at most \(.1\). On that exterior
JA6 with orientations towards \(j\) has average tag factor
at least \(3/4\). In scaled coordinates this gives
\[
 (1+\eta)\int\alpha\,ds
 \ge \tfrac34 f e^{-.005}P^2,\qquad
 2f\sqrt r\int\alpha\,ds\le (4r/e)P^2/(4\pi)
\]
for scaled perimeter \(P\), by the JA9 divergence estimate
and isoperimetry. These imply \(3e^{-.005}\le4(1+\eta)/e\),
impossible.

With three exits, two distinct vertices would give two tags
whose starting gradients sum to at most
\(.914+3(.001214)<1.08\), ordering perpendicular to their
chord as in JA10 and transporting to the starts. A singleton
has no self-loop by the return bound, hence is trivalent.
The same ordering in any direction gives the JA1 conclusion
since \(.914+2(.068)<1.08\). This proves SJ3. Applying it
to a whole SJ2 component forces the stated intermediate edge
since a shorter or equal step would join the component.

## Simultaneous charge on paired paths

Consider any collection of the preceding bands between
successive trivalent vertices after continuing by tag, with
both ends in \(B_{11.1}\). Use each band once. Use **\(h\)**
as length unit in this section. For one such lens let \(D_0\)
be its horizontal span, \(L\le2.02D_0\) the total length of
both sides and \(\omega\) the sum of the two opening angles.
Put \(m_0=\min_{p\text{ end}}e^{-|p|^2/2}\).
Use \(K,J,E,b_x,b_0,d=\lambda|\kappa|\) and \(Z\)
from [GP1 (6)–(6b)](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md#curvature-in-the-same-integral)
with the first row. Set \(K_*=K(.01)>0\).
At each point use the nearer end **in arclength** on that
path, so the two half-path charges together cover both sides.
Here \(s<.01\). Write \(B_x=b_x/b_0\). Before replacing this
ratio by \(R_s(d)\), GP1 gives the excess integrand
\(K(s)(e^{.94E}B_x-1)\) with the end weight. Since \(b_0<1.11\)
and \(4f^2 b_0<1\), we have
\[
 e^{.94E}B_x-1\ge .94 E+\tfrac12(B_x-1)
                       +\tfrac14(\sqrt{1+d^2}-1).              \tag{4}
\]
Indeed \(B_x\ge R_s(d)\ge1\) by (6a). This divides the
gradient saving between two uses.

At the two points over the same horizontal coordinate, the
two normalized pair gradients sum to at most \(.92\).
At \(p\) in the SJ2 chart the vertical gaps telescope
to at most \(.914\) in normalized units. The two horizontal
errors together are at most \(1.214(.001)\) by the equal
targets. Transport to the two graphs costs at most
\(2(1.214)(.001)\) since each point is within \(.001b\)
of \(p\) by the chart size and slopes. Thus integrating
\(B_x=1/(\alpha b_0)\) on the two paths gives at least
\(4D_0/(1.11\cdot .92)\) by the reciprocal sum inequality.
Consequently the middle term of (4) pays at least \(.94D_0\).

Orient both graphs to the right. Their tangent-angle
difference has opposite weak signs at the two ends and
absolute values equal to the openings. Hence the sum of
their absolute turning integrals is at least \(\omega\),
also for tangential openings and intervening contacts.
It follows that \(\int d\,ds\ge\omega\) since
\(\lambda/h\ge1\). Integrate (4) using the triangle inequality
for \((1,d)\). With the integral of \(E\) taken over both
paths from their respective nearer ends, we obtain
\[
 3ZJ(f)+K_*\sum_{\rm lenses}m_0
 \left[.94D_0+.94\int E\,ds+
          \tfrac14\big(\sqrt{L^2+\omega^2}-L\big)\right]
 \le 4\pi f e^{36h^2}W_A/h^2 .                                \tag{5}
\]
This follows from the proof of (6b) with the stronger ratio
retained. Only nonnegative excesses on unused pieces were
dropped. No vertex curvature is charged. In particular (5)
also works on any disjoint paired paths satisfying the same
slope, length, gradient sum and incidence hypotheses.

### An incidence estimate without the chain hypothesis

There is also a version for **every** trivalent start in
(6b), including starts with unequal path lengths and no
identified lens. At each start \(p\) choose a measurable
portion of each GP1 half-path, for example the first
\(\min(q_i,.05)\) units. In this paragraph integrate over
these portions, and put
\[
 M_i=\int_i K/b_0,\quad H_i=\int_i K,\quad
 t_i=.8\int_i s K/b_0\,/M_i,\quad a_i=\alpha_i(p).
\]
Here \(i\) indexes the three tags. Set \(t_i=0\) on an empty
portion. By JA2 along the smooth tag, also through contacts,
\(1/b_x\le a_i+.8s\). Jensen with density proportional to
\(K/b_0\) therefore gives
\[
 \sum_i\int_i K(B_x-1)\,ds
 \ge \sum_i M_i/(a_i+t_i)-\sum_i H_i .
\]
An empty term contributes zero. The initial gradient vector
satisfies \(\|a\|_2\le\sqrt{27}/4\). Indeed the three Gaussian
first moments of the posterior labels have sum zero and sum
of squares at most \(P_*^2=(3f/2)^2\) by the triangle
perimeter argument in GP1. Their pair differences have
three times this squared norm sum, and are divided by \(2f\)
in \(a\). Hence one lower bound for the excess is
\[
 D_1=\frac{(\sum_i M_i^{2/3})^{3/2}}{\sqrt{27}/4+\|t\|_2}
            -\sum_i H_i
\]
by Hölder. If any other triple tie is within \(.001b\), the
two consecutive tags \(i,j\) ordered perpendicular to that
chord satisfy \(a_i+a_j\le .914+.001214\) by JA10.
Keeping just those two nonnegative integrated excesses
and applying Cauchy gives a second bound
\[
 D_2=\frac{(\sqrt{M_i}+\sqrt{M_j})^2}
                 {.915214+t_i+t_j}-H_i-H_j .
\]
If the order is unknown use the minimum over pairs, and
without such a neighbor set \(D_2=0\). For example on two
equal initial portions of length at most \(.05\) this gives
\(D_2>1.6H_i\) for the ordered pair of nonempty portions,
using \(b_0<1.11\) and \(t_i,t_j\le .04\).

Thus a second usable bound is
\[
 3ZJ(f)+\sum_p e^{-|p|^2/2}\left[
 \tfrac12\max(0,D_1,D_2)+
 \sum_i\int_0^{\min(1,q_i)}
 K(s)\left(.94E+\tfrac14(\sqrt{1+d^2}-1)\right)ds\right]
 \le 4\pi f e^{36h^2}W_A/h^2 .                                \tag{6}
\]
Use (4) on the full incidences and retain the directional
part on just the selected portions. One can optimize their
choice separately at each start. The curvature integral here
is on regular pieces only. To combine with (5), remove the
half-paths already used for a lens from both the selected
portions and the integrals in (6), add that lens's bracket
with its weight from (5), and keep \(3ZJ(f)\) just once.
This permits charging unequal exterior arms together while
charging the two sides of an internal lens across its width.

### What the estimates still allow

The extra payment can vanish with the span. For instance
in the graph model take \(y=\pm x(a-x)\) on \([0,a]\).
These are the two boundaries for local scores
\(y,-y,x(a-x)\). The angles are \(O(a)\), curvature is
bounded and the integrated chord saving is \(O(a^5)\).
This tests the geometric terms alone. The
[balanced short lenses](THREE_CELL_BALANCED_SHORT_LENS_CLUSTER_OBSTRUCTION.md)
even resist all edits on the prescribed small disks. They
admit a larger improving edit, so the maximizer tests (1)
and SJ3 are unavailable there. The
[thin spectator examples](THREE_CELL_THIN_SPECTATOR_SURFACE_OBSTRUCTION.md)
also rule out relying on the unsigned surface comparison.
Neither example supplies a maximizing network with the
required outgoing edge.

The useful remaining case is a network containing edges of
intermediate length between these ordered groups, possibly
with returns through several groups. A proof still needs
to control those interactions or rule out the groups by a
larger comparison. No numerical improvement to the GP1 count,
the GP3 minimum-ratio interval or the unrestricted correlation
interval follows here.

Run `python3 research/plurality-stability/check_three_cell_short_junction_networks.py`
with python-flint and assertions enabled for the
[directed scalar checks](check_three_cell_short_junction_networks.py).
The compactness and graph arguments are analytic.
