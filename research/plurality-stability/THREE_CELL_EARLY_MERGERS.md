# Early mergers of Gaussian triple-tie groups

Take an ordinary balanced planar three-cell maximizer with
\(r=\sqrt{1-h^2}\), \(0<h\le .008\). Use
\(F_i=T_r1_{A_i}\), centered winner prices \(\beta_i\), and
\[
 b=h/\sqrt r,\quad D=\overline B_{.09/h},\quad
 v_i=1/3+\beta_i,\quad \epsilon=.061(.12)^2,\quad
 K=\{p\in D:\|F(p)-v\|_\infty\le\epsilon\}.
\]
Lengths below are divided by \(b\). The segment between any
adjusted triple ties in \(D\) at distance at most .12 is in
\(K\), by [CF1](THREE_CELL_COLLECTIVE_RELABELING.md).
We consider **any connected subset** \(E\) of \(K\). In
particular one can join all such ties by their short chords
and take an entire connected group, allowing arbitrary early
mergers. No two-step or derivative comparison is assumed.

## A covering with one possible interior branch site

Set \(s=.28\). Choose centers in \(E\) with mutual distances
at least \(s\), joining centers at distance exactly \(s\).
Call these links contacts. The open radius-\(s\) disks of a
connected packing can cover \(E\). Indeed, start with any
point. If the remaining set is nonempty, distance to the
finite set of chosen points takes the value \(s\) somewhere
on \(E\) by connectedness. Add that point. The disjoint open
disks of radius \(s/2\) lie in a bounded set, so this stops.
An empty set needs no test.

Take **any** spanning tree of the contacts and any longest
simple path \(p_0,\ldots,p_l\) of that tree. We call this
path the spine. At \(p_i\) the margin is
\(m_i=\min(i,l-i)\). A site is an index with some tree
edge off the spine. Its height is the greatest number of
edges from \(p_i\) in the trees attached there.

* **EM1.** At most one site has margin at least three, and
  \(l\le130\). More generally two different branch vertices
  cannot both occur on any tree path at least three edges
  from its ends, each with a neighbor off that path.
* **EM2.** At the possible site with margin at least three
  the following bounds apply. Zero excludes the site.
  At margin at least four there is at most one edge leaving
  the spine at that site.

| Width | Margin 3 | Margin 4 | Margin 5 | Margin at least 6 |
|---|---:|---:|---:|---:|
| \(h\le .008\) | 3 | 2 | 1 | 1 |
| \(h\le .006\) | 2 | 1 | 1 | 1 |
| \(h\le .004\) | 2 | 1 | 1 | 0 |
| \(h\le .002\) | 2 | 1 | 0 | 0 |
| \(h\le .001\) | 2 | 0 | 0 | 0 |

* **EM3.** If the radius-\(s\) closed disks at two vertices of
  a simple contact path meet, the number of edges between the
  vertices on that path is bounded as follows. The end margin
  counts the edges available before the first and after the
  second, taking the smaller count.

| End margin at least | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Maximum separation | 22 | 11 | 8 | 7 | 6 |

* **EM4.** The whole set lies within distance \(1.12\) of
  the spine centers, improving to \(.84\) at \(h\le .006\).
  Outside the open disks of radius \(1.96\) about the two
  ends and a single possible open disk of radius \(.56\)
  about a spine center, \(E\) is covered by open radius-\(.28\)
  disks centered on the spine. At \(h\le .002\) the single
  exception is unnecessary.

Here and below the covering assertions refer to a packing
that covers \(E\). EM1–EM3 work on any finite connected
packing, whether or not maximal. They concern the auxiliary
tree. They do not assert that the jump graph is a tree or
that nearby distinct arms coincide.

To see EM4, any attached tree has height at most the margin
by the longest path property. Add one step for the covering
radius. At margin at most four, the distance of an off-path
disk point to the nearer end is strictly below
\((m_i+\text{height}+1)s\le7s\). The first five and last
five spine disks also lie in those end neighborhoods. All
remaining off-path disk points lie within \(2s\) of the
one possible site of margin at least five.

There is a useful consequence for paths that repeatedly
merge. In the region left after removing those neighborhoods,
any connected subset meeting spine disks of indices \(i<j\)
must pass within \(4s\) of **every** \(p_k\) between them.
Indeed the finite cover restricted to this subset has a
connected intersection graph. Successive indices along a
route in it differ by at most six by EM3, so at least one
index is within three steps of \(k\). This conclusion makes
no assumption on how many times the paths approach, touch
or separate.

## A branch lowers the cost in neighboring disks

Apply the [finite relabeling inequality CF (1)–(4)](THREE_CELL_COLLECTIVE_RELABELING.md)
on the disjoint radius-\(a=.14\) disks of a connected packing
with at least two centers. Write
\[
 G_i(p)=b\nabla F_i(p),\quad T=.242s+2\epsilon/s,\quad
 w_p=\sqrt{\rho(p)},\quad k=.091,\quad
 L=\tfrac a3 e^{-a^2/2-.00105},
\]
where \(\rho\) is the standard planar Gaussian density.
For each contact direction \(u\) at \(p\),
\(|G_i(p)\cdot u|\le T\) by the CF chord estimate.
At any vertex with three contacts, all three label gradients
have norm at most \(g_0=2T\). Indeed if one were larger, the
allowed directions would lie in two open angular intervals
each shorter than \(60^\circ\). Any two contact directions
are at least \(60^\circ\) apart by the disk packing.

For \(j=0,1\) set
\[
 g_{j+1}=\sqrt{(g_j+.319s)^2+T^2},\qquad g_3=.3658 .
\]
At graph distance \(j=1,2\) from a branch the gradient
norms are at most \(g_j\). Along the last step the
perpendicular component changes by at most \(s/\pi\).
Indeed the scaled mixed second derivative is \(r\) times
the expectation of \(Z_1Z_2\) times a label indicator for
independent standard normals. The mean positive part of
\(Z_1Z_2\) is \(1/\pi\). For the parallel component use
the contact bound at the new center. Beyond two steps
use the uniform CF bound \(g_3\).

For clarity the cost calculation uses the following
substitutions into CF (3), with row width \(H\).
For \(j=0,1,2,3\) put \(d_j=.16,.31,.50,.52\) respectively,
\(g=g_j\) and
\[
 P=\sqrt{4g^2+T^2}+\sqrt{g^2+T^2}+\sqrt{g^2+4T^2}+10^{-30}.
\]
Take the larger cost in CF (3) using \(g\) for the odd
density term and using the perimeter and price pairs
\[
 \left(P,\ .08H+.12H\frac{4(.24H)}{\pi(.9)d_j a}\right),
 \qquad (2d_j+4T,\ .20H).
\]
Call the result \(C_j\). The CF polygon comparison with the
new caps is checked at every vertex of the two polygons.
The opposite-point strip argument there splits according
as a gradient pair is separated by at least \(d_j\) or all
pairs are closer. The bound \(1-e^{-t}\ge .9t\) is unchanged.
At \(H=.008\) the four costs are below
\(.231,.305,.380,.396\), respectively. Costs increase
with \(j\) in each row. Thus for any selected contacts
forming a tree we have
\[
 \sum_{p,q} w_p w_q e^{-|p-q|^2/(2b^2)}
 \le \sum_p w_p^2 C_{j(p)}/L,                                \tag{1}
\]
where the displayed positions are physical. Here \(j(p)\)
is tree distance to the nearest designated branch, capped
at three. We may ignore additional contacts, or use index
three everywhere. The proof of CF (4) adds the individual
disk costs before the common comparison, so the bounds
can vary from point to point.

## Two attachment sites and returns

Every simple contact path has at most 131 vertices by the
open-chain test [CF (5)](THREE_CELL_COLLECTIVE_RELABELING.md#successive-windows-and-the-closing-gap)
at step tolerance .12. For a finite choice of centers let
\(D_{pq}\) bound their scaled distance in units of \(s\),
for example their tree distance. Put
\[
 G(t)=\frac{e^{-(st)^2/2}}{\cosh(kst/2)},\qquad
 R_p=\sum_q G(D_{pq})-C_{j(p)}/L .
\]
Since \(|\log(w_p/w_q)|\le ksD_{pq}/2\), the left side
of (1) minus the right is at least \(\sum_p R_pw_p^2\).
To check signs relative to a site \(x\) at distance at
most \(ms\), a row contributes at least
\[
 w_x^2 R_p\exp(-\operatorname{sgn}(R_p)ksm).                 \tag{2}
\]
With two sites assign each row to the nearer by the
indicated distance bound, splitting ties equally.

For EM1 keep the path between the two sites, three further
contacts on either side, and one off-path neighbor at each
site. These neighbors are distinct and outside the path
because the selected graph is a tree. Use tree distances
and designate the two sites as branches. With \(q\) edges
between them, \(1\le q\le124\) by the path bound. In all
124 cases (2) gives a coefficient greater than .6 for each
site square, contradicting (1). Neither the number nor
the locations of other contacts enter this test.

For EM3 keep the path between the proposed return points
and \(m\) further edges on both ends. Number from the
first return point so indices range from \(-m\) to \(q+m\).
Use \(j(p)=3\) everywhere. The meeting of the closed
covering disks supplies a shortcut of length at most \(2s\).
Take
\[
 D_{ij}=\min\{|i-j|,\ |i|+2+|j-q|,\ |i-q|+2+|j|\}.
\]
Use sites 0 and \(q\) in (2), with distances to the nearer
site given by \(\min(|i|,|i-q|)\). For \(m=0,1,2,3,4\)
test all \(q\) from \(23,12,9,8,7\) respectively through
\(130-2m\). Each site coefficient exceeds .06. This proves
EM3, including exact tangency of covering disks.

## Unequal arms at a single attachment

We give a joint estimate for two arms of \(n\) contacts
each plus additional points at tree distances in a list
\(J\) from the root. The list \(1,1\) denotes two different
neighbors and \(1,2,\ldots,d\) denotes one arm of length
\(d\). Use just the root as designated branch in (1)
and site in (2). Denote the resulting lower bound divided
by the root square by \(B\). For several tests it is
negative. We recover the cost from the directions of the
two long arms relative to **each** additional point.

Write the positions relative to the root in scaled units
as \(siU_i,siV_i\) on the two long arms and \(sjW\) for
one additional point of index \(j\). All vectors \(U_i,V_i,W\)
have norm at most one. For this point let
\[
 x_i=-\tfrac12(U_i+V_i)\cdot W,\quad |x_i|\le1,\qquad
 H_{il}=\exp[-(s^2(i+l)^2+ks(i+l))/2].
\]
The following is an additional payment, summed over the
list \(J\), using a separate vector \(x\) for each point:
\[
 \begin{split}
 Q_j(x)={}&4\sum_{i=1}^{n} H_{ij}
                   (e^{s^2ij(1-x_i)}-1)\\
 &+\frac{2}{|J|}\sum_{i,l=1}^{n}H_{il}
                   (e^{s^2il(x_i+x_l)^2/2}-1).                \tag{3}
 \end{split}
\]

Indeed first subtract the tree-distance kernel from the
actual kernel on every pair. These surpluses are nonnegative,
so in them we can lower bound the weight product relative
to the root square by \(e^{-ks(i+j)/2}\) for layers \(i,j\).
For the additional point versus the two arms, the squared
distance savings over the two tree bounds, averaged and
divided by \(s^2\), are at least \(2ij(1-x_i)\). Apply
Jensen and count both orders. For the two long arms,
\[
 (i+l)^2-|iU_i-lV_l|^2\ \ge\ il|U_i+V_l|^2 .
\]
Project onto \(W\) and average with the term interchanging
\(i,l\). The average squared projection is at least
\((x_i+x_l)^2\). Jensen and both orders give the second
term after dividing these pairs equally among the additional
points. All other surpluses are discarded. Applying the
row comparison only to the tree-distance kernels now gives
the necessary inequality \(B+\sum_{j\in J}Q_j(x^{(j)})\le0\).

Each function in (3) is convex, so any trial point \(z\)
gives the rigorous bound
\[
 Q_j(x)\ge Q_j(z)-\sum_i
      \big(|\partial_i Q_j(z)|+z_i\partial_i Q_j(z)\big).
\]
The [checker](check_three_cell_early_mergers.py) includes the
trial vectors as integers in units of \(10^{-4}\).
No numerical optimization is assumed in this bound.
The following lower bounds include the row contribution.

| \(H\) | \(n\) | \(J\) | Total above |
|---:|---:|:---|---:|
| .008 | 4 | 1,1 | 2.51 |
| .008 | 4 | 1,2,3 | 3.34 |
| .008 | 5 | 1,2 | 1.57 |
| .006 | 3 | 1,2,3 | .68 |
| .006 | 4 | 1,2 | 1.32 |
| .004 | 6 | 1 | 1.55 |
| .002 | 5 | 1 | 2.16 |
| .001 | 4 | 1 | .39 |

At a site with margin at least \(n\), keep the first
\(n\) contacts each way. If the listed additional points
exist, the positive lower bound contradicts (1). This
proves EM2. In particular with two length-five arms and
one length-two arm at \(H=.008\), the row bound alone
is below \(-3.10\). The directional contribution exceeds
\(4.67\), reversing the sign.

## What is left

The packing only uses the connected set of near-target
points. The actual interface can have several paths in the
same covering disk. For example, two curves
\(y=\pm\eta x(1-x)\) on \(0\le x\le1\) can be arbitrarily
close while forming a cycle. The packing cannot charge
two copies of the same disk. This example tests geometry
alone. The [balanced short lenses](THREE_CELL_BALANCED_SHORT_LENS_CLUSTER_OBSTRUCTION.md)
also show why a proof by edits confined to arbitrarily
small windows would need further hypotheses. Here the
edit acts on the entire packed family, and maximality
is used via the volume value inequality.

Thin repeated mergers inside the cover and longer gaps
between groups remain possible. The result gives no new
unrestricted PIS interval or single-junction conclusion.
Run `.venv/bin/python -B research/plurality-stability/check_three_cell_early_mergers.py`
with python-flint and assertions enabled for the directed
scalar checks. The packing and projection arguments are analytic.
