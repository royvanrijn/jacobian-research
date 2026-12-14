# Three principal paths and the cost of their ends

Let \(A\) be an ordinary balanced planar three-cell maximizer at
\(r=\cos\theta>0,\ 0<\theta<\pi/2\), let \(T\) be the regular
simplex and set \(h=\sin\theta,\ b=h/\sqrt r,\ e=2\sin(\theta/2)\).
Assume the two inequalities at fixed partitions
\[
  W_A\le W_T,\qquad S'_r(A)\le S'_r(T),\qquad
  W_A=2N_A(\theta)-N_A(2\theta),\qquad N_A(t)=1-S_{\cos t}(A).
                                                               \tag{C}
\]
Write \(\phi,\Phi\) for the standard normal density and cdf,
\(f=\phi(0),\ \rho(x)=f^2 e^{-|x|^2/2}\) and \(P_*=3f/2\).
Count Gaussian interface length once.

* **PPR1.** On \(.000039\le h\le .0001\), clip on a generic
  circle of radius in \((10.99,11)\), using a constant exterior
  label. There is a repainting of the nonprincipal faces with
  perimeter below \(P_*+.262h\). The path comparison pays for
  all intervening passages collectively. Its endpoint cost
  depends on just two regions of the graph. The original
  partition has linear regret below \(13.05h\) in its polar frame.
* **PPR2.** On this band there is one regular adjusted triple
  tie in the plane, with three proper arms of distinct tags.
  The original clipped perimeter is below \(P_*+500h^3\).
* **PPR3.** For \(0<h\le .0001\) under (C), \(A=T\) up to
  symmetries and null sets. In particular every nonsimplex
  [RR8 minimum-ratio witness](THREE_CELL_RANK_ROUNDING.md) obeys
  \[
                 \arcsin(.0001)<\theta<\arccos(.90264).
  \]
  For \(0<t\le\arcsin(.0001)\), a failure of optimality or
  uniqueness in \((0,t]\) forces a strict value failure in
  \((t,2t]\).

The first comparison is on a different partition. Only after
finding the actual junction do we cancel the linear and quadratic
perimeter terms on the original partition. We give the details
because charging the missing ends of all constant-tag pieces
individually loses this cancellation.

## The graph with three distinguished faces

Work on the PPR1 band, with \(u=.0001001\) bounding
\(h,e,\theta\). Write \(A^c\) for the clipping and
\(J=h\mathcal J_r(A)/(2f)\) for the
[OA2 interaction](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md).
As in [CN2](THREE_CELL_CONDITIONAL_NORMALS.md),
\[
             J\le P_*-.075h,\qquad P(A^c)<P_*+1.835h.          \tag{1}
\]
For the latter bound use the proof of
[PF1](THREE_CELL_PRINCIPAL_FACES.md) including its short-cycle
exclusion and its [NI1](THREE_CELL_NETWORK_INTERACTIONS.md)
row with \(z=.432,\ c=.045\). Use
[GP (5)–(7)](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md) at
\((u,.33329,.417)\). The path tests at auxiliary tilt 1.002
give 37. With actual tilt bounded by 1.012 take 37.4.
For \(\ell=1900u+10^{-20}/.000039\) the resulting excess
divided by \(h\) before clipping is at most
\[
 \frac{P_*\ell-.075+2f(.0601)(37.4)e^{36u^2}/(1-u^2)^2}
      {1-u\ell}<1.834 .
\]
The seam costs at most \(11e^{-60}\). The changed mass and
first absolute moment are below \(e^{-60},12e^{-60}\).

Separate four-valent contacts by tag as in
[TVP3](THREE_CELL_TRIVALENT_PASSAGES.md). All lengths, kernels
and areas below are on the original realization. The separated
drawing determines which arcs connect and which sectors form
faces. Equivalently take the limit of the drawings in TVP3.
The added seam has only trivalent joins or ordinary corners,
since the cut is transverse. Suppress ordinary vertices.

The grouping proof of PF1 applies in this drawing. In particular
each label has a principal face of mass above .3327, and all
other faces together have mass \(m\) with \(m+e^{-60}<.00054\).
All such estimates
pass to the limit because there are finitely many faces, the
arcs converge in length and changed areas tend to zero.
Let \(S\) be the union of the other faces and let \(P_1,P_0\)
denote lengths with respectively one and zero principal sides.
Repainting all of \(S\) with one uniformly random label deletes
\(P_0+P_1/3\) in expectation. Each outcome has perimeter at
least \(P_*-6(m+e^{-60})^2\) by [CPV (3)](THREE_CELL_CENTROID_PENALTY.md).
Thus
\[
 P_1\le 3[1.835h+6(m+e^{-60})^2],\qquad I(m)\le P_1 ,
\]
where \(I=\phi\circ\Phi^{-1}\) by Gaussian isoperimetry.
Using the initial bound gives \(P_1<5.65h<I(.00016)\). For \(m\le.00016\) use
\(I(m)\ge3.55m\) by concavity and the halfspace tail bound.
Substituting once more gives
\[
      P_1<5.52h,\qquad m<1.56h,\qquad
      \int_S |x|\,d\gamma_2<7.26h .                            \tag{2}
\]
For the last estimate integrate the radial tail past 4.5,
giving at most \(4.5m+e^{-4.5^2/2}/4.5\).

Every pair of principal faces shares length above .12. Indeed
their individual perimeters exceed .36, and their sum counts
only their mutual edges twice in (1). The three faces are
incident to one connected component of the spherical graph.
To see this form the incidence graph of components and faces,
with one link per incidence. It is connected by transverse
paths and is a tree. For each connected component its own
complementary disks give its incident faces, one per disk
even when other components lie inside. Summing these counts
gives the tree edge count by Euler's formula. Three pairwise
adjacent faces therefore have one common component. We can
ignore the other components by filling them according to their
surrounding faces in the chosen component. This preserves the
principal labels on their original faces. In particular the
arcs with one principal side in the chosen component still
count toward \(P_1\).

### The dual drawing

In the chosen component each edge separates different faces,
so there is no bridge. The component is cubic and each face
boundary is simple, since a repeated vertex would give two
sectors of the same label there. In the planar dual retain
only the three principal vertices and **all** edges between
them. The result is a triangle with parallel edges. Its faces
are digons and exactly two triangles. Indeed there are no
cut vertices, so face walks have length two or three, and
Euler's formula gives two triangles. Each pair of vertices
gives a sequence of parallel edges between the two triangles,
with a digon between successive edges.

Return to the original graph, cutting the edges dual to the
retained edges at interior points. Each dual face contains a
connected piece with two or three stubs respectively. This
also follows by walking between the small triangles of the
full dual within that face. The exterior walks between
successive stubs follow the corresponding principal face.
A walk may have zero length after removing the stub segments.
For a triangle these walks give three sides. Their open edges
have just one principal side and, along each walk, one fixed
incident label. No edge is shared between these walks. We
include the full cut edges in the three sequences from now on.

In a digon between \(i,j\) the incoming and outgoing tags are
\(ij\) with the same ordered sides in the direction of travel.
Use the directed construction of TVP3 with \(k\) the remaining
label. The edges involving \(k\) form simple alternating cycles.
The \(k\)-side is the disk away from the stubs, since the
remaining germs are on the opposite side and the piece connects
to the stubs. Contract these disks and orient the \(ij\) edges
with \(i\) on the left. Alternating directions at every
contracted cycle give a directed path between the stubs by
flow balance. Erase repetitions and use either arc of a visited
cycle to lift the path. The attachment vertices are distinct
because just one \(ij\) edge is incident at each vertex.
These disks are disjoint on the sphere and contain no principal
face. For a cycle of length below \(5h\) its small planar
interior has to be the disk away from the stubs, since the
other disk contains the principal faces, which cannot fit
in the small interior.

Thus there are three simple routes, one per pair, between
the two triangular pieces. Along each, the ordinary portions
all have the same tag. Each alternative pair uses the two
other tags in union. Simple paths across digons split them
into the two sides of the indicated principal faces. Repaint
accordingly. In a triangle give the interior to the principal
label with the longest side in Gaussian length, erasing that
side. More explicitly, the disk in the dual drawing has three
principal sectors at its corners. Keep the two walks bounding
the other sectors and extend the chosen sector through all
remaining faces. The two retained walks meet at the attachment
between those sectors. This works also for a single trivalent
vertex. Filling unused components gives a partition \(B\)
agreeing on the three principal faces and with boundary three
paths from \(p\) to \(q\), one attachment in each triangle.
Its perimeter is at most the sum of route lengths plus two
thirds of the sum of the six side lengths, all Gaussian.
It uses only original edges and the seam.

## A flux identity for the two attachments

Use the simplex vectors \(c_i\) of pair distance one and
linear regret \(L\) of [MR1](THREE_CELL_RATIO_REGRET.md).
We record the polar bounds used twice below. Write
\(D=P_*^2-W_1\) for the partition in question, \(y\) for the
traceless coefficient in MR1. The support calculation in RR7
uses no balance and gives \(L\le14D\). The integrated Hessian
bound of [WD1](THREE_CELL_NESTED_WINNER_DISKS.md) gives
\[
 D\ge(2P_*-14D)L-y^2,\qquad
 L\ge t(y-\lambda)-Ct^2/2,\quad 0\le t\le t_0 .               \tag{3}
\]
Here \(\lambda\) can be \(2f\) times the mass changed from
balance, by the price term in MR1 and the unit pair distances.
The checker bounds the Hessian integral by 100 right endpoint
panels with the exact linear weights. For \(D\le dh\) use
the following rows.

| Partition | \(d\) | \(\lambda/h\) | RR7 bound on \(y\) | \(t_0\) | \(C\) | \(L/h\) below |
|---|---:|---:|---:|---:|---:|---:|
| \(A\) | 33.4 | 0 | .105 | .18 | .17 | 44 |
| \(B\) after the interaction test | 4.88 | 1.25 | .04 | .07 | .132 | 5.78 |

At \(t=t_0\) concavity in \(y\) excludes the interval from
\(t_0/4\) to the indicated upper bound by its endpoints.
Take \(t=4y\) next, so \(y^2\le(L+t_0\lambda)/(4-8C)\).
This proves the last column. For the first row apply CN1 to
\(A^c\) using (1) and the clipping errors.

Fix the first row's frame. For every choice of \(B\), (1)–(2)
give \(L=L(B)<.0052\) in this frame and orientation error
\(E=P(B)-P_*+L<.0054\). Write \(d\nu=\rho\,ds\) on its boundary.
Orient from \(i\) to \(j\) in cyclic order with unit normal
\(n\), and put \(a=c_j-c_i\), \(\tau=Jn,\ \omega=Ja\), where
in this paragraph \(J\) denotes a fixed quarter turn. The
three tangents all run from one vertex to the other, say from
\(p\) to \(q\). Put \(d(x)=\max_i c_i\cdot x-c_{B(x)}\cdot x\),
\(V=\int |x|^2 d(x)\,d\gamma_2\),
\(M=\int |x|^2d\nu,\ Z=\int (x\cdot a)^2d\nu\).
Gaussian divergence gives
\[
 M\le P_*+2L+121E,\qquad
 \int(x\cdot n)(x\cdot a)\,d\nu=3L-V .
\]
Indeed use the fields \(|x|^2c_i\) and \(x(x\cdot c_i)\)
and subtract their simplex values. In the first identity
restore \(1-a\cdot n\) at cost at most \(121E\) by NI2.
In the second, the simplex flux is zero. Consequently
\(Z\le3L-V+k\sqrt Z,\ k=\sqrt{2EM}\).

The three matrices \(a\omega^\top+\omega a^\top\) sum to
zero by the tight frame identity. Hence they are differences
of three label matrices. Their flux, against \(x\) and \(n\),
differs from the simplex flux \(3f^2\) by at most
\(2\int |x|d(x)\,d\gamma_2\le2\sqrt{LV}\). Indeed each
difference is traceless and its quadratic form is
\(2(x\cdot a)(x\cdot\omega)\). On the other hand
\[
 n\cdot(a\omega^\top+\omega a^\top)x
     =\tau\cdot x+2(n\cdot\omega)(a\cdot x).
\]
The first term integrates to \(3(\rho(p)-\rho(q))\) by
differentiating \(\rho\) on the paths. The second costs
at most \(2\sqrt{2EZ}\). Completing the square in \(\sqrt Z\)
and using Cauchy–Schwarz yields
\[
 3f^2-3(\rho(p)-\rho(q))
 \le \sqrt{2E}\,k+2\sqrt{(2E+L)(3L+k^2/4)}
 < .11(3f^2).                                                 \tag{4}
\]
In particular \(|q|>1.95\). By (2) every attachment of that
triangle has radius greater than 1.91, since
\(.04\rho(1.95)>5.52h\). Thus the sum of the two upper
bounds on \(e^{-|x|^2/2}\) at the respective triangles is
at most \(1+.162\). This argument allows paths to turn
arbitrarily far out.

## Paying for the three paths

Return to \(J\) in (1). Set
\[
  w(x)=e^{-|x|^2/(2(1+r))},\quad G_b(t)=\phi(t/b)/b,\qquad
  D(\Gamma)=\frac{f^2}{\sqrt r}\iint_{\Gamma^2}
                   w_s w_t G_b(s-t)\,ds\,dt
\]
for a path parametrized by arclength. The exact ordered
interaction has the same factor and weights, with chord
distance instead of parameter distance, and multiplier 1
on equal tags and \(1/4\) on different tags. This is the
normalization of [NP3](THREE_CELL_NESTED_PASSAGES.md)
multiplied by \(f^2/(2\sqrt r)\) in physical lengths.

We claim the following inequality for the three full routes
\(\Gamma_i\) between triangles and the six triangle sides
\(\Lambda_j\). Write \(P_\Gamma\) for the Gaussian length
of a path.
\[
 J+ .001h^2\ \ge\
   \sum_i\mathbb E D(\Gamma_i)
    +\sum_j\big[.455(.988)P_{\Lambda_j}
                              +D(\Lambda_j)/4\big].             \tag{5}
\]
The expectation uses the following choices on each sequence.
It does not require the locations of the two triangular
pieces, nor a central junction.

### The two-ended comparison

Treat successively all visited cycles of a given pair as
passages on one interval. For a genuine short boundary take
the shorter route, breaking ties once. By NP2 a cycle wholly
inside the clipping circle has perimeter below \(2.30h\)
or above \(5h\), with the seam convention below. For a long
cycle take either arc fairly through total length \(9b\).
For larger lengths choose the shorter with probability .6
and the longer with probability .4. Make the choices independently.
The estimates apply to the untruncated arcs, even when they
share tangencies in the original realization.

Here are the allocations for applying the proofs of NP3 and
[TVP2](THREE_CELL_TRIVALENT_PASSAGES.md) on this finite interval.
We need only the same-path comparison to \(D\). There is no
linearization at a root or demand for any cross-path target.

1. Use the actual square on the ordinary portions and both
   alternatives of all visited cycles. In addition take .958
   of the ordered interaction **from** the short patches
   **to** the boundary of the remaining \(k\)-set, excluding
   double use as described below. The patches consist of the
   short cycles and points within \(2h\) along adjacent ordinary
   portions, ending at long passages or the ends of the interval.
   The remaining set is obtained by deleting all visited short
   interiors of this sequence from \(A_k\). As in TVP3 and
   [LCH2](THREE_CELL_LENS_CHAINS.md), a deleted boundary has
   no length on the remaining boundary. None of the ordinary
   stretches belongs to it either. Its conditional perimeter
   pays the NP3 profile with \(z=.746\) and \(\eta=.478\).
2. Within each interval between long passages use NP3 (5)–(6).
   These estimates retain the positive quadratic form on the
   union of short cycles, including pairs on different cycles.
   They dominate the ordinary, short and mixed parts of the
   parameter square on the chosen path. The endpoint version
   follows from the initial-integral bound preceding NP3 (6),
   which allows either side of the interval to stop immediately.
   Empty short families need only the chord inequality.
3. For an interaction between a patch and a long route of
   this same sequence, the payment in step 1 is taken out
   of the two orders of the same square. Only the patch
   starts such a payment. In NP3 units at least .24 per
   order remains even after the .04 reserve. Between distinct
   intervals use the end charges NP3 (3), including straddling
   pairs. NP3 (4) pays those charges through total length
   \(9b\), since \(5h>4.99b\). Above that use TVP2 (1)–(2)
   with both alternative arcs together. They use just two
   tags in union. These estimates charge every intervening
   long interval and allow arbitrary lengths before and after
   it. No terminal continuation is needed.

This proves the route part of (5). In particular all costs
at either end of a passage are internal to this comparison.
If a patch uses a point on another sequence or triangle as
its second point, only the stated **one order** is used.
The reverse order remains available there. There is no other
demand on pairs between sequences. All these uses precede
taking expectations, with disjoint physical first-point
sets for distinct sequences. Thus a cluster of short passages
close to another cluster in the plane incurs no multiplicity
factor.

### Triangle sides

All rows starting on the sides remain available. On a regular
point of tag \(ij\), decompose the multiplier as one quarter
for each common label and a further half for equal tags.
For the common-label part use the full two incident cell
perimeters in the \(10h\) disk, as in NI (2). In the
normalization with first density \(\rho(x)\), changing to
the exact joint kernel costs a factor no worse than
\(\exp(-111h-121h^2)>.988\) on this disk. The Gaussian
profile test in (1) gives at least \(.455(.988)\) per row.

For the extra half restrict the second point to the same
side. There are at most two tags on that side. The same-tag
kernel on the whole square dominates half the untagged one,
since the difference is half the Gaussian quadratic form
with opposite signs on the two tags. This uses positivity
of the Gaussian kernel before replacing chords by arclength.
The result is at least \(D(\Lambda_j)/4\), proving the
second part of (5).

### Accounting for the artificial seam

For precision one may add the seam interactions to the budget.
A cycle meeting the seam with perimeter at least \(5h\) uses
only the long comparison, which is geometric. If it is shorter,
use its shorter route as a single ordinary \(ij\) portion
for accounting, giving it a separate artificial copy with
this tag. The other route may be ignored. Neither artificial
type is required to satisfy the winner rule. For such an
ordinary portion pay the NP3 exterior profile directly if
it belongs to a patch. For other ordinary points in that
patch the shift estimate from the genuine short end still
holds, since distance is bounded by the traveled length.
Only genuine short cycles are deleted from the actual
\(k\)-set. If a cycle has merely a contact with the clipping
circle the same convention applies. Triangle side points
on the seam receive the constant part of (5) directly.

Here is a bound for all artificial costs. On the actual
interfaces \(\Sigma\) in \(B_{12}\) the SPK1 window bound gives
\[
 \int_\Sigma e^{-|x-y|^2/h^2}\,ds_x\le 6h
\]
at every center. Integrate in \(y\) on \(B_{12}\) for the
portion in \(B_{11}\), using the full radius \(h\) around
each point. Total length in the clip including seam is
below \(1500/h\). Averaging the same window over a Gaussian
center of coordinate variance \(b^2-h^2/2\) gives the bound
\(12h/r<13h\) with exponent \(-|x-y|^2/(2b^2)\).
The circle adds at most \(70h\) to this last bound. For
example if the center has radius below half the circle
radius use the minimum distance, otherwise integrate in
angle using \(1-\cos t\ge 2t^2/\pi^2\) for \(|t|\le\pi\).
The artificial portions together are subsets of the clipped
graph up to length zero, with original copies still available
for exterior payments. All added squares and products can
therefore be bounded by charging both orders at such points
against one clipped graph, using their artificial tags.
The first points are beyond 10.98. Within distance .01 use
\(w_xw_y\le e^{-10.95^2/2}\). Farther away one can use the
total length bound twice and the factor \(e^{-.01^2/(2b^2)}\).
The direct profile and constant payments cost less than
\(2\rho(x)\) per unit artificial length in (5) units.
Thus a bound, with ample slack, is
\[
 400(1500/h)e^{-10.95^2/2}
   + 2(1500/h)^2 h^{-1}e^{-.01^2/(2b^2)}
                       <.001h^2 .
\]
This handles any number of visits to the seam. No truncation
of actual exterior interactions in the short-cycle test
is required.

### The endpoint debit

In units \(b\), the log weight along each path is .001-Lipschitz.
By \(\operatorname{sech} z\ge1-z^2/2\), integrate the
arithmetic mean of the squared weights with that correction.
Use \(w^2\ge e^{-|x|^2/2}(1-h^2|x|^2/(2(1+r)^2))\).
The row loss from the log weight is at most
\(121b^2/(2(1+r)^2)\) by the full second moment.
The two missing tails at the ends cost at most
\(f^2 b/\sqrt r\) times the squared endpoint weight times
\(\int_0^\infty e^{.002t}\bar\Phi(t)\,dt\), where
\(\bar\Phi=1-\Phi\). This integral is bounded by
\(\int_0^\infty t e^{.002t}\phi(t)\,dt\). Thus
\[
 D(\Gamma)\ge (1-31h^2)P_\Gamma-
 .401h\sum_{\text{ends }x}\rho(x).                            \tag{6}
\]
The side coefficient in (5) now exceeds \(2/3\).
At each triangle there are three route ends and six side
ends at quarter weight. The total weighted length used
for the \(31h^2\) error is below .599 by (1), since the
chosen paths are edge-disjoint. From (4)–(6),
\[
 \mathbb E P(B)\le J+20h^2+
             3(1+.162)(1+.5)(.401)f^2h < P_*+.262h .
\]
Choose one realization satisfying this last bound. No
selection of favorable endpoints was used.

Apply CN1 to \(B\) with squared quota distance at most
\(2(1.561h)^2\) by (2). This gives \(D<4.88h\).
The second row of (3) gives \(L(B)<5.78h\) in its polar
frame. Transferring to \(A\) costs at most \(7.26h+12e^{-60}\).
Its own polar frame minimizes regret. Thus \(L(A)<13.05h\),
and both regret and orientation error on \(A^c\) in that
frame are below \(14.9h<.00150\). This proves PPR1.

## Locating the junction

We give the parameter changes to WD1 and CN2 in detail. From
now on use the original polar frame and actual winners. Put
\(\epsilon=.00150\). The radial divergence estimate above on
\(A^c\) gives
\[
 M\le P_*+2L(A^c)+121E(A^c)\le P_*+1850h<.784 .
\]
This bounds every directional moment as well. In (3) for
\(A\) we already have \(y<.045\), so the least centroid
singular value exceeds \((P_*-\epsilon-.045)/\sqrt2>.39\).
Use [SPK (4)](THREE_CELL_SLACK_PACKING.md) with .79.
In the PF2 retained-level argument of WD1 take
\(\tau=.019\), search radius \(6.5h\), threshold \(10^{-7}f\),
\(D_C\le350\theta\). The translated mass error is
\(\eta=6[(350u+.8\tau)(.64u)+.16\tau^2]+10^{-7}\).
As \(e^{9\tau}/2<.60\), the price span divided by \(h\)
is bounded by
\[
 \frac{\sqrt2[\eta+T_9+.60(.79)\tau^2+5.51u e^{9\tau}]}
      {.39(1+r)k_0r\tau}<.093,\qquad k_0=1/(2f),
\]
with .000039 in the denominator of the [DF1](THREE_CELL_DIRECTIONAL_FLUX.md)
tail \(T_9\).

### Density and strips

In this subsection \(b\) denotes a disk radius as in WD1.
In the [SE1](THREE_CELL_SECTOR_ESCAPE.md) radial cuts start
at radius 50 in noise units. At \(|x|\ge40,\ |z|\le10\)
the outward displacement is at most \((z_n)_++z_t^2/60\)
by subtracting \(|x|+z_n\) from the square root. At smaller
radii a crossing requires \(|z|\ge10\). For MR2 use conditional
density ratios bounded above by \(\exp(.0013+.0003|z|)\)
and below through norm five by \(e^{-.0013}\), since
\(|x_0|+b<4\). The SE1 tilt is smaller. The outward cost is
below \(e^{.0013}(f+1/60+.0015+.00001)<.42\), using
\(.0003\sqrt{24}\) and \((\sqrt{24}e^{-50})^{1/2}\)
for the exponential correction and the tail as in CN2.

With lower and upper density factors \(l,v\) in SE (2) put
\(k=(lD-.6vb\sqrt\pi)/(3v(.42))\). For \(D=.84\) both
rows give \(k(n-50)>20\), hence area above 100 at \(n\)
in noise units. Restart with \(D=1.36\). The last column
bounds \([k(1-nu/b)/2]^2\) below at that value.

| Center radius at most | \(b\) | \(l\) | \(v\) | \(n\) | Area coefficient |
|---:|---:|---:|---:|---:|---:|
| 3.61 | .055 | .81 | 1.23 | 110 | .047 |
| .6 | .017 | .989 | 1.011 | 90 | .05 |

At an actual winner of radius at most \(R<3\) start MR2
at \(110e\), using only the initial disk of the first row.
For \(.012\le b\le.2,\ w=(R+b/2)b<.68,\ q=1.5w\) the WD1
lower mass factor becomes
\[
 M_b=\left(\frac{1.36b(1-e^{-q})/q-.0155-
                   .3\sqrt\pi b^2e^{w/2}}{6(.42)}\right)^2
\]
when the numerator is positive. Indeed
\(1.36(110u+.0013(.2))<.0155\), and the bracket stays
positive since \(1.36e^{-1.5(.68)-.0013}>
.6(.2)\sqrt\pi e^{.34}\). The Gaussian mass is at least
\(\rho(R)M_b\) and area at least \(e^{-Rb}M_b\).
Apply WD (2)–(4) with this factor, using zero lower mass
at .010 and .011, and \(\epsilon\) for both budgets.
The same first full slice and joint depth tests exclude
the opposite winner on all wedges enlarged by .001 from
.329 through 1.2.

### Propagation and count

In the axial construction SPK2 start at \((1.05,.77)\).
Use 120 circular arcs with normal \(n(t)=(\sin t,\cos t)\),
steps \(\pi/240\) and curvature \(p\cdot n-.28\) at each
start \(p\). The two-rival tests pass on all 121 covering
rectangles. The upper tip lies in
\((2.076,2.077)\times(.065,.066)\). On every arc the support
exceeds curvature by more than .278 by the endpoint test.
On arclength .005 either way the turn is at most .010,
and \(2.4(.010+1-\cos^3(.010))<.025\). Thus use the tangent
graph with \(K_p=p\cdot n-.253\) through collar radius .0025.
This contains the test through norm ten, including at the
joins. The mean bracket in SPK (6) is at least
\(.1255-11h^2\), so twice the surplus over one half exceeds
\(.25fh-10000h^3-2e^{-50}>.093h\). This allows steps
\(.001h^2\) indefinitely.

In the SPK2 removal by [ILC1](THREE_CELL_INTERNAL_CUT.md)
the separation is still .09. For every receiver outside
\(B_{.33}\) the \(3h\) disk about the contracted point starts
beyond .329 and changes angle by less than .001. The omitted
coordinate excludes exterior triple ties and gives absolute
degree one on the .33 circle at width \(\sqrt{8/5}h\).
For the rank and packing calculation of SPK2 take
\(M=1.33338>4/3+.4u\) there and \(C=.063465\).
The checker repeats the single and pair charge bounds,
the predictor shift and the exclusion of three centers.
At most two regular preimages with absolute degree one
give exactly one. Continuation through the widths and along
the price segment as in SPK2 gives one regular adjusted tie
globally, and three proper arms of distinct fixed tags.
Binary components may still be present.

## Cancellation through second order

Return to \(b=h/\sqrt r\). Let \(P_0\) now denote the
original perimeter inside the clipping circle, excluding
the seam. By CPV (3), \(P_0\ge P_*-12e^{-60}\).
On each actual curve retain the ordered pairs of intrinsic
distance at most \(10b\). There is no overlap around a
short binary loop by PF1 (the same proof excludes length
below \(20b\) since
\((20/(2\pi))^2<11\) and a loop meeting the clip at this
length lies in \(B_{12}\)).

Use the symmetric comparison of (6), now retaining the
prefactor. Each squared-weight term can be integrated with
its own first point inside the clipping disk, whether or
not its partner is inside. At displacement \(bz\) the
log-weight difference has magnitude at most
\(R_x b|z|/(1+r)\), where \(R_x=|x|+10b\).
Use
\(R_x^2\le |x|^2+221h\) and
\[
 \frac{1+1/r}{2(1+r)^2}\le\frac14+h^2,\qquad
 \frac1{\sqrt r}\ge1+h^2/4 .
\]
Thus before subtracting missing starts the lower bound is
\[
 (1+h^2/4)
 \left[P_0-h^2(1/4+h^2)(M+221h(.6))-2\bar\Phi(10)\right].
                                                               \tag{7}
\]
Indeed the two coefficients are from the squared weight
and the second moment in the hyperbolic secant estimate.
We used \(P_0<.6\).
The leading term in \(M\le P_*+1850h\) cancels against
the normalization in (7).

Write \(p\) now for the radius of the tie and \(a=e^{-p^2/2}\).
Along an arm at arclength \(bt\le10b\) the density relative
to the start is at most \(e^{pbt}\le1+1.001pht\).
Integrating the missing tail against this linear upper
bound costs at most
\[
    3 f^3ha(1+.63ph)/r
\]
over all three arms, since the first two integrals of
\(\bar\Phi(t)\) on the half-line against \(1,t\) are
\(f,1/4\). Use the full prefactor here.

Keep all six ordered pairs of distinct arms. By the
full-quadrant comparison in [MR4](THREE_CELL_RATIO_REGRET.md#cancellation-at-a-single-junction)
the gain is at least \(a(1-.887ph-.014h^2)C_*\), where
\(C_*\) is the corresponding simplex integral. Indeed the
mean sum of reference arclengths in units of \(h\) is at
most \(\sqrt\pi\), and \(p<.33\). Also
\(J\le P_*-3f^3\theta+C_*\) with \(0<C_*<.116h\) by (1)
applied to the simplex and the exact simplex formula.
Together the net debit beyond \(P_*\) from these terms
is at most
\[
 -.036p^2h+.224ph^2+(.501(3f^3)+.014(.116))h^3<.45h^3 ,
\]
using \(1-a\ge p^2(1/2-.33^2/8)\) and completing the
square. This saves the whole quadratic term without a
prior \(O(h)\) location bound. Substitution in (7), with
\(P_0\ge P_*-12e^{-60}\) for the positive normalization
term and the seam added back, gives
\[
                      P(A^c)<P_*+500h^3 .
\]
This proves PPR2.

## Rigidity and the remaining interval

CN1 now gives first Hermite deficit below \(.94h^2\)
after clipping errors. MR1 gives \(L(A)<1.13h^2\).
The orientation integral with the [AA1](THREE_CELL_ARM_ALIGNMENT.md)
cutoff is below \(2h^2+10^{-19}\). Use the second density
row with \(b=.017,\ s=90u\). At depth .024 or more the
layer integral of CN2 gives regret at least
\[
 .05\rho(.617)b^2(.024-b+(b-s)/3)>1.13u^2 .
\]
The first row gives all three depth exclusions in SE (3)
using .047. AA (2)–(3) give displacement below .00162 and
directions within .0015 radians.

Use [UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md) through
displacement \(2\cdot10^{-13}\). Otherwise take .0017 in
the SE3 returns and .002 in the final diagonal estimate.
Use the AA rotation and centroid bounds as in DF3, with
the centered marginal correction of CPV3. The corrected
coefficients \(56,135,685,.025,.085\) give the strict
contradiction in SE (6). CN2 covers \(h<.000039\).
RR8 and the doubling argument of WD2 now prove PPR3.
The two tests (C) have not been established at an arbitrary
fixed-rate maximizer. In particular a strict value failure
in the next doubled band is still an open possibility.

## Replay

From the repository root with Python, python-flint and assertions enabled run

    python3 research/plurality-stability/check_three_cell_principal_paths.py

The checker verifies the directed scalar estimates and reuses
the disk, packing, path and signed comparison routines. The
routing, interaction allocations and flux identities are
analytic arguments above.
