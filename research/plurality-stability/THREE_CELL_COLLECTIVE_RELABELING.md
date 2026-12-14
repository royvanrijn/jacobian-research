# Collective relabeling of nearby Gaussian triple ties

Take an ordinary balanced planar three-cell maximizer at
\(r=\sqrt{1-h^2}\), \(0<h\le .008\). Use
\(F_i=T_r1_{A_i}\), centered winner prices \(\beta_i\), and
\[
 b=h/\sqrt r,\qquad D=\overline B_{.09/h},\qquad
 v_i=1/3+\beta_i,\qquad a=.14,\quad s=2a=.28 .
\]
Measure lengths in units of \(b\) unless specified. Positions
are physical. Include every adjusted triple tie \(F(p)=v\)
in \(D\), even without a genuine junction. For a step bound
\(\delta\), join any such points at distance at most \(\delta\)
by their straight segment. A chain may wind, backtrack, or
switch between branches. Its polygonal realization stays in \(D\).

* **CF1.** Disjoint disks of radius \(a\) about points on
  these segments satisfy the mutual interaction bound (4)
  below whenever every center has another center at distance
  \(s\). The same statement holds on the entire approximate
  level set \(\|F-v\|_\infty\le .061\delta^2\).
* **CF2.** Every connected group of ties with the indicated
  steps has diameter **strictly below** the listed bound.
* **CF3.** A closed chain cannot wind nontrivially around
  a point while avoiding the open disk of the listed radius
  about that point. This applies to arbitrary closed walks.
* **CF4.** For \(h\le .008,\ \delta\le .12\), three chains
  starting together cannot each reach distance \(1.68\) from
  the start while staying pairwise at least \(.28\) apart
  outside the open start disk of radius \(.28\). For four
  chains the forbidden reach is \(.84\). The separation
  concerns the portions of different polygonal paths outside
  the start disk, with all pairs of points tested.

| Maximum \(h\) | Step \(\delta\) | Diameter bound | Excluded winding radius | \(n\) | \(m\) |
|---:|---:|---:|---:|---:|---:|
| .008 | .05 | 15.40 | .90 | 56 | 20 |
| .008 | .10 | 23.24 | .90 | 84 | 20 |
| .008 | .12 | 36.68 | 1.08 | 132 | 24 |
| .004 | .15 | 15.96 | .81 | 58 | 18 |
| .002 | .15 | 10.92 | .72 | 40 | 16 |
| .0004 | .20 | 15.96 | .81 | 58 | 18 |

These results use neither a derivative sign nor the two-step
disagreement comparison. The table concerns connectivity at
explicit scales. [SJ1–SJ3](THREE_CELL_SHORT_JUNCTION_NETWORKS.md)
also give an ordered chain and a forced outgoing edge at an
existential smaller scale. We do not substitute the numerical
steps above into the ordered-chain theorem.

For example, consider any cycle of actual edges between ties
in \(D\) with all edge lengths at most \(.10\). It cannot
enclose a disk of radius \(.95\) with nonzero winding. Each
edge and its chord lie in the closed ball of radius \(.05\)
about the edge's arclength midpoint. Straightening preserves
winding about the proposed disk center and the resulting
polygon avoids the open concentric disk of radius \(.90\).
More generally CF2, CF3 and CF4 hold for continuous paths
in the approximate level set itself. In CF2 this means
the diameter of a path or path-connected subset.

## One comparison on every union of windows

Write \(P_r(S,S)\) for joint membership at correlation \(r\),
\(N(A)=1-S_r(A)\), and \(\rho\) for standard planar Gaussian
density. For any measurable \(S\) recolor its whole mass with
one label \(j\), leaving the exterior unchanged. The mean over
the three choices of the total variation distance of the new
quotas from balance is \(2\gamma(S)/3\). Consequently
[ILC8](THREE_CELL_INTERNAL_CUT.md#the-sharp-relative-cost-of-arbitrary-mass-errors)
bounds the mean gain in agreement by \(N(A)\gamma(S)\).
Expanding that gain, the mean linear term is
\(2\int_S(1/3-F_{A(x)}(x))\,d\gamma(x)\). At a pair of points
in \(S\) the mean quadratic coefficient is
\(1/3+1_{\{A(x)=A(y)\}}\), by averaging the dot products of
the changes in the two label vectors. The integral of the
indicator term is at least \(P_r(S,S)/3\), by subtracting
\(1_S/3\) from each restricted label and using positivity
of \(T_r=T_{\sqrt r}^2\). Thus
\[
 \tfrac23 P_r(S,S)\le
 \int_S [N(A)+2(\max_i F_i(x)-1/3)]\,d\gamma(x).              \tag{1}
\]
In particular the quadratic side contains **all** ordered
pairs of distinct windows. Choosing an independent color for
each window would lose this lower bound. The balance cost is
paid through the volume value inequality. No ability to repair
quotas in the windows is assumed.

## A disk centered between two ties

Use \(H\) for the row's maximum width, \(\epsilon=.061\delta^2\),
\(k=.091,\ g=.3658,\ c=.6001\). On any joining chord the error
from \(v\) is at most \(\epsilon\). Indeed in scaled coordinates
each score has directional second derivatives bounded by
\(2r\phi(1)<.484\) by Gaussian differentiation, so linear
interpolation costs at most \(.484\delta^2/8\).
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region)
and \(N(A)\le N(T)\le3\arcsin(h)/(2\pi)\) give
\[
 -.16h\le\beta_i\le .20h,\qquad N(A)\le .478h .
\]
Use the first PRJ2 bound for the lower price and the span
below \(.30h\) with centering for the upper price.

At a proposed center \(p\) put \(G_i=b\nabla F_i(p)\).
Their sum is zero. Sorting a standard normal at fixed
posterior mass gives
\[
 |G_i|\le\sqrt r\,\phi(\Phi^{-1}(F_i(p)))\le g,
 \quad F_i(p)\le1/3+.20H+\epsilon<\Phi(-.418).
\]
If another proposed center has distance \(s\), the absolute
projections of all three \(G_i\) along the chord are at most
\(T=.242s+2\epsilon/s\), by the second derivative bound.
This gains a direction even when the path making the connection
is far from straight.

Let \(P\) be the perimeter of the triangle of the \(G_i\),
counting a segment twice. We use
\[
 P\le P_1=\sqrt{4g^2+T^2}+\sqrt{g^2+T^2}
                      +\sqrt{g^2+4T^2}+10^{-30}.
\]
Order the perpendicular projections as \(p_0,q_0-p_0,-q_0\).
The polygon \(0\le p_0,q_0\le g,\ p_0/2\le q_0\le2p_0\)
has vertices \((0,0),(g,g/2),(g/2,g),(g,g)\).
The chord projections are in the convex hull of permutations
of \((T,0,-T)\). Perimeter is convex on the product. The checker
evaluates all vertex types, using overall sign reversal of the
chord projections to reduce six orders to three. If the
largest pair distance of gradients is below .52, we also
have \(P\le P_2=1.04+4T\) by summing absolute projections.

### Directional growth and the price average

For a unit direction \(e\), \(f_i(t)=F_i(p+bte)\) satisfies
\(f_i''+f_i'\le c\). Indeed the Gaussian multiplier is
\(r(Z^2-1)+\sqrt r Z\), with \(Z\) standard normal. The mean
positive part is increasing in either positive coefficient
by convexity and evenness in the linear coefficient, and
convexity with right derivative zero at zero in the quadratic
coefficient. The latter derivative is
\(\mathbb E[(Z^2-1)1_{\{Z>0\}}]=0\). At coefficients one
its value is \((1+u)\phi(u)+u\phi(1+u)<c\) with
\(u=(\sqrt5-1)/2\). Thus for \(l=1-e^{-t}\) we have
\[
 \max_i f_i(t)-1/3\le\epsilon+c(t-l)+B(te),\qquad
 B(te)=\max_i(\beta_i+lG_i\cdot e).                            \tag{2}
\]
For uniform angle, the mean of \(\max_i G_i\cdot e\) is
\(P/(2\pi)\). Indeed the range of three scalars is half
the sum of the three absolute differences, and reflection
halves the mean range.

For the average on a uniform radius-\(a\) disk, pair opposite
points. When the maximizing indices in \(B\) differ, the
mean price of this pair is at most \(.08h\) by centering.
When they coincide the linear terms cancel and the pair
mean is at most \(.20h\). Thus compared to the unpriced
support term plus \(.08h\), a loss of at most \(.12h\)
is possible only when \(l\) times the projected range is
less than \(.24h\). In the case of a gradient pair at distance
at least .52, \(l\ge .9t\) shows this event lies in a strip
of half-width \(.24h/(.9\cdot .52)\). Bounding its area by
width times diameter gives the following two choices of
perimeter and price allowance:
\[
 (P_1,B_1),\quad B_1=.08H+.12H\frac{4(.24H)}{\pi(.9)(.52)a}
 \qquad\text{or}\qquad
 (P_2,B_2),\quad B_2=.20H .
\]

### Keeping the density

In disk coordinates \(y=te\), the density ratio is at most
\(e^{-bp\cdot y}\), with \(b|p|\le k\). The integrand in
(1) is nonnegative. Pair opposite points again. The even
part costs at most \(\cosh(ka)\). The odd part from \(2B\)
inside this factor costs at most
\[
 k\left(.20H\frac{4a}{3\pi}+g\frac{a^2}{\pi}\right)
\]
since \(0\le B(te)\le .20H+gt\), \(|\tanh z|\le |z|\),
and the angular mean of the absolute cosine is \(2/\pi\).
For \(m_i=P_i/(2\pi)\), use \(t-l\le t^2/2\),
\(\mathbb E t=2a/3,\ \mathbb E t^2=a^2/2\). The right side
of (1) on this disk is at most \(\pi a^2 b^2\rho(p)\,aC\)
where \(C\) is the larger of
\[
 \frac{\cosh(ka)}a\left[
  .478H+2\left(\epsilon+B_i+\frac{2am_i}{3}
                        +\frac{(c-m_i)a^2}4\right)
   +k\left(.20H\frac{4a}{3\pi}+g\frac{a^2}{\pi}\right)
 \right].                                                     \tag{3}
\]

## A finite matrix of Gaussian interactions

Take any finite list of proposed centers in \(D\) with
pairwise scaled distances \(d_{ij}\ge s\) for distinct indices,
each having at least one neighbor at distance exactly \(s\).
Set \(w_i=\sqrt{\rho(p_i)}\) and \(L=(a/3)e^{-a^2/2-.00105}\).
We obtain
\[
 \boxed{\quad L\sum_{i,j}w_iw_j e^{-d_{ij}^2/2}
                      \le C\sum_i w_i^2 .\quad}                \tag{4}
\]
Indeed take \(S\) to be the union of the disks in (1). For
a pair of uniform independent offsets in the disks, the mean
squared scaled distance is \(d_{ij}^2+a^2\).
The joint Lebesgue density at \(x,y\) equals
\[
 \frac{\sqrt{\rho(x)\rho(y)}}{2\pi h^2}
 \exp\left[-\frac{|x-y|^2}{2b^2}
   -\frac{h^2(|x|^2+|y|^2)}{4(1+r)^2}\right].
\]
The mean log correction to \(w_i w_j\) from the square roots
of density is \(-b^2a^2/4\). Its magnitude plus the last
radial cost is below .00105 since
\(h|x|,h|y|\le .09+a h^2/\sqrt r\). Apply Jensen, then
\(b^2/h^2=1/r\ge1\). Together with (3) this proves CF1.

## Successive windows and the closing gap

Use
\[
 G_j=\frac{\exp(-(js)^2/2)}{\cosh(kjs/2)},\qquad
 q_j(M)=\frac{1-e^{-ksj}}{2(1-e^{-ksM})}.
\]
A pair at distance at most \(js\) contributes at least
\(G_j(w_i^2+w_{i'}^2)/2\) per order before the common factor
\(L\), since \(|\log(w_i/w_{i'})|\le kjs/2\) in the convex
disk \(D\).

Suppose there are \(N\ge2M\) centers in a row at successive
distances \(s\) satisfying the packing condition. Write
\(W=\sum w_i^2\). For \(1\le j<M\), summing both orders
of partners \(j\) steps apart gives at least
\(2WG_j(1-q_j(M))\). In fact exactly the first and last
\(j\) squared weights are missing once from \(2W\).
The first \(j\) weights squared sum to at most
\(2q_j(M)\) times the sum over the first \(M\), since
\(w_i^2 e^{ksi}\) is nondecreasing. Apply the same argument
backwards to the last \(M\). These blocks do not overlap.

If the final gap back to the first center is at most \(2s\),
the missing partners can be paired across this gap at
distance at most \((j+1)s\). These pairs are distinct from
the line pairs and each other for \(j<M\). Therefore a
necessary condition is
\[
 L\left[1+2\sum_{j=1}^{M-1}
       \big(G_j-q_j(M)(G_j-\eta G_{j+1})\big)\right]\le C,      \tag{5}
\]
where \(\eta=0\) for the open chain and \(1\) for the closing
gap. The checker contradicts (5) at \(2M=n\) and \(2M=m\)
respectively in every row. For example at \(H=.008,\delta=.10\)
the cost is below .391107 and the two left sides exceed
.391437 and .391260. These are bounds after division by
the common positive weight. No lower bound on the Gaussian
density of the group is needed.

### Selection on a path

Starting from one end, repeatedly take the **last** future
point at distance \(s\), stopping if the remaining path
stays at distance strictly below \(s\) or if the endpoint
is reached. If the endpoint is closer than \(s\) at some
stage one can simply stop there without selecting it.
For precision, continue only while the endpoint is at
distance at least \(s\) from the current center. Every
later selection then stays at distance at least \(s\)
from every earlier center by continuity. If a last contact
is the endpoint, stop upon selecting it. With fewer than
\(n\) selections including the start, the endpoint distance
from the start is strictly below \((n-1)s\), using the
remaining gap. Selecting \(n\) contradicts (5), which proves
CF2. Only the chosen centers have to satisfy the packing
condition, irrespective of how often the path visits a disk.

### Selection on a winding path

Repeat the closed walk indefinitely and lift its angle
about the omitted point to a real continuous function.
Reverse if necessary so the lift tends to positive infinity.
Let \(R\) denote the excluded radius in the table. Starting
at any point take the last future time at distance at most
\(s\) whose lifted angle differs from the current angle
by at most \(\pi\). This exists, is strictly later, and
has distance exactly \(s\). Indeed opposite directions
have distance at least \(2R>s\). Each lifted step has
absolute angle at most \(\alpha=2\arcsin(a/R)<2\pi/m\).

In the compact image there is a first selection \(j\)
within distance strictly less than \(s\) of an earlier
selection \(i\). By the last-time rule the lifted angle
difference exceeds \(\pi\) in absolute value. Since the
physical angular separation is at most \(\alpha\), this
difference has magnitude at least \(2\pi-\alpha\).
Thus \(N=j-i\) satisfies \((N+1)\alpha\ge2\pi\), giving
\(N\ge m\). Keep \(i,\ldots,j-1\). These centers are
pairwise separated by at least \(s\), with closing gap
at most \(2s\) via the discarded point. Equation (5) is
impossible. This proves CF3 without a simplicity assumption.

## The gain from three different directions

For CF4 use (3) at \(H=.008,\delta=.12\).
Keep the common start and \(n_0\) successive selections
on each of \(d\) paths, with \((d,n_0)=(3,6)\) or \((4,3)\).
Reaching \(n_0s\) suffices by the path selection above.
The selected points other than the start lie outside its
open \(s\)-disk. Separation ensures disjoint interiors
across the paths. Normalize the start weight to one.

First replace each distance by its bound along this tree.
The pair estimate preceding (5) gives a lower bound for
the left side of (4) divided by \(L\) minus its right
side divided by \(L\). With \(T_0=C/L\), it is
\[
 B=1+d\sum_{i=1}^{n_0}G_i-T_0+
 d\sum_{i=1}^{n_0} R_i\exp(-\operatorname{sgn}(R_i)ksi),
\quad
 R_i=G_i-T_0+\sum_{j=1}^{n_0}
            \big(G_{|i-j|}+(d-1)G_{i+j}\big).
\]
Here the coefficient of each squared weight is its row sum
minus \(T_0\). Its sign dictates which bound on that weight
to use. For four paths \(B>1.58\). For three paths
\(-5.72<B<-5.71\), so this estimate alone is inconclusive.

For three paths let \(X_\nu,Y_\nu\) be the displacement vectors
at steps \(i,j\) of path \(\nu\), in scaled coordinates.
The mean of \(|X_\nu-Y_\mu|^2\) over the six ordered pairs
\(\nu\ne\mu\) is at most
\[
 s^2 A_{ij},\qquad A_{ij}=\tfrac32(i^2+j^2)+\tfrac14(i-j)^2 .
\]
Indeed the sum equals
\[
 3\sum_\nu(|X_\nu|^2+|Y_\nu|^2)-\sum_\nu|X_\nu-Y_\nu|^2
             -2\left(\sum_\nu X_\nu\right)\cdot\left(\sum_\nu Y_\nu\right).
\]
Bound the last term by half the squared norm of the sum
of the differences, then use Cauchy and
\(|X_\nu-Y_\nu|\le s|i-j|\). Before the row estimate each
cross pair had a nonnegative difference between its actual
kernel and the kernel at the tree distance. Its weight
product is at least \(e^{-ks(i+j)/2}\). Jensen therefore
adds to \(B\) at least
\[
 6\sum_{i,j=1}^{n_0}e^{-ks(i+j)/2}
 \left[e^{-s^2 A_{ij}/2}-e^{-s^2(i+j)^2/2}\right]_+ .
\]
This makes the lower bound greater than one, contradicting
(4) and finishing CF4. The gain uses all three directions
together, with no specified opening angles or curvature.

## Scope and replay

An isolated pair of nearby ties need not supply even two
disjoint edit disks with the required centers. This is
consistent with the [balanced small-window examples](THREE_CELL_BALANCED_SHORT_LENS_CLUSTER_OBSTRUCTION.md).
The [thin spectator construction](THREE_CELL_THIN_SPECTATOR_SURFACE_OBSTRUCTION.md)
does not have the global maximality hypothesis of (1).
The test allows compact groups below the diameter thresholds,
thin returns and mergers before the branch separation test.
It also allows connections longer than the step bound. In
particular the long edges near a central tie in
[TVP1](THREE_CELL_TRIVALENT_PASSAGES.md) still require an
argument. The unrestricted PIS interval is unchanged.

Run `.venv/bin/python -B research/plurality-stability/check_three_cell_collective_relabeling.py`
with python-flint and assertions enabled for the
[directed scalar checks](check_three_cell_collective_relabeling.py).
The geometric selections and variation argument are analytic.
