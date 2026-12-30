# Three approximate pair cuts force the tripod at an explicit scale

Let \(A\) be a balanced planar Gaussian three-cell global maximizer
at \(.9335\le r<1\). Put \(h=\sqrt{1-r^2}\) and \(\lambda=10^{-5}h\).
For each of \(12,23,31\) choose a unit vector \(n_e\) and a threshold
\(c_e\). Positive \(l_e(x)=n_e\cdot x-c_e\) favors the first label,
negative favors the second. Count a point as an error if its actual
label loses either of its two comparisons. Ignore the null tie lines.

**AP1.** If the union of errors has Gaussian mass at most
\(\lambda^{70}\), then \(A\) is the centered regular tripod up to
symmetries and null sets. In particular any nonsimplex maximizer
satisfies
\[
                      \sum_e\tau_e>(10^{-5}h)^{70}
\]
by the threshold consequence of [AW3](THREE_CELL_AFFINE_WITNESS_COST.md#from-four-points-to-maximal-matched-mass).
This bound only controls the sum. A single exact cut already suffices
by [the separate one-pair argument](THREE_CELL_SEPARATED_COMMON_LEVEL.md).
The small constants here allow uniform estimates without any lower
bound on the angles between the input lines.

## Finding an intersection in a disk

Suppose the error bound holds. Write \(R=\sqrt{2\log(1/\lambda)}\).
Then \(R>4\), \(\gamma(B_R^c)=\lambda\),
\((R+2)^2\le1/\lambda\) and
\[
             \min_{B_{R+2}}\phi_2\ge\lambda^3 .                \tag{1}
\]
Indeed \(R^2-2R-2\ge\log(2\pi)\) for \(R\ge4\), and
\((R+2)^2e^{-R^2/2}\) decreases there. Each line crosses the
open disk since each side must contain at least \(1/3-\lambda^{70}\)
Gaussian mass.

First consider any modified triple of cuts whose error inside
\(B_R\) is at most \(4\lambda\), with no crossing of distinct
lines inside that disk. Coinciding lines are allowed. Each label
wins both comparisons on a nonempty open region in the disk,
and every line still meets the disk by balance. That region is
the intersection of two open caps. For two disjoint chords
it is either a single cap or the region between the chords
bounded by both of them. For coincident chords only a single
cap can occur. At most one label has a region bounded by both
chords. Indeed two such labels share their mutual chord and
choose opposite sides of it. Their two other chords must then
lie on opposite sides. The third label would have to be on the
outer side of both of these chords, which are disjoint caps.
This is impossible. More explicitly, each of the two proposed
regions extends from the shared chord to its other chord, so
the side of the latter facing away from the shared chord is
reserved for the third label in that comparison.

Thus two labels agree with halfspaces in the disk except on the
error set. Each differs from its halfspace on at most \(5\lambda\)
mass globally. Moving each threshold to give mass \(1/3\) at most
doubles its error. This contradicts
[TH1](THREE_CELL_TWO_HALFSPACE_EXCLUSION.md), since \(20\lambda<.005h\).

It follows that in the original triple two lines intersect at
\(p\in B_R\) with smaller unoriented angle at least \(\lambda^2\).
Indeed if there are at least two crossing pairs but all crossings
have angle below \(\lambda^2\), align all lines parallel to the
line common to two such pairs. Retain the signed thresholds and
choose the closer normal orientation. On \(B_R\) each score changes
by at most \(R\lambda^2\), so the change of each sign costs at most
\(2\phi(0)R\lambda^2\) by projection. If just one pair crosses at
a smaller angle, make those lines coincide, keeping their intersection
and rotating just one. Its score changes by at most \(2R\lambda^2\)
there and the retained line has no crossing with the third. Either
operation is within the preceding error allowance. Zero crossings
already give the same contradiction.

## Closing the cuts into three sectors

If the remaining line has distance at least \(\lambda^{31}\)
from \(p\), its sign is fixed on the open disk of that radius
about \(p\). The two crossing comparisons both have this same
sign on a sector of aperture at least \(\lambda^2\). The three
cyclic comparisons there have no winner, costing at least
\(\lambda^3\lambda^2\lambda^{62}/2>\lambda^{70}\) by (1).
Shift the remaining line parallel to itself through \(p\). This
costs at most \(\phi(0)\lambda^{31}\), so the error is now at
most \(2\lambda^{31}\).

The three regions of double wins are sectors with apertures equal
to the pairwise angles of the three directed normals. They are
disjoint and each has positive mass. If the normals have no
circular gap exceeding \(\pi\), these three apertures sum to
\(2\pi\), giving a partition. Otherwise unwrap them on their
shortest containing arc of length \(b<\pi\). Their pairwise
angles sum to \(2b\), so the missing angle \(2(\pi-b)\) costs
at least \(\lambda^3(\pi-b)\) in \(B_1(p)\). Hence
\(\pi-b\le2\lambda^{28}\). Rotate one extreme normal away from
the middle one by \(\pi-b\), keeping the line through \(p\).
The two extreme normals are now opposite and there is no missing
angle.

For any angular set of length \(t\) about \(p\), its Gaussian mass
is at most \(t/\lambda\). Indeed the radial integral per angle
is bounded by
\[
  \frac1{2\pi}\int_0^\infty s\,e^{-(s-|p|)^2/2}\,ds
       \le 1+R \le 1/\lambda .
\]
Thus the rotation changes a comparison on at most
\(4\lambda^{27}\) mass. We have a genuine partition \(F\) into
three sectors of angles \(\alpha_i\le\pi\) at \(p\), with
\[
 \delta=\gamma(A\ne F)\le\lambda^{26},\qquad \alpha_i\ge\lambda .
                                                               \tag{2}
\]
For the angle bound, each sector has mass at least \(1/3-\delta\),
hence mass above \(.18\) inside \(B_2\). Its area there is at most
\(\alpha_i(R+2)^2/2\) and its Gaussian density at most \(1/(2\pi)\).

## The winner equations along a ray

Take a widest sector \(i\) and a narrowest sector \(j\), with
\(\omega=\alpha_i-\alpha_j>0\). The equal-angle case goes directly
to the last step. Let \(t\) be their shared outward ray direction,
and \(e_i,e_j\) their other ray directions at angles
\(\alpha_i,-\alpha_j\) from \(t\). If \(p\cdot(e_i-e_j)\le0\),
reflection in the bisector of their union through \(p\) sends
sector \(j\) into sector \(i\) without decreasing Gaussian density.
Indeed at angle \(-u\), \(0<u<\alpha_j\), the reflected direction
has angle \(\omega+u\), and the change in unit direction is a
positive multiple of \(e_i-e_j\). The unpaired wedge has mass
at least \(\lambda^3\omega/2\) by (1) on \(B_1(p)\).
Balance and (2) give \(\omega\le4\delta/\lambda^3\).

Suppose therefore \(p\cdot(e_i-e_j)>0\). Define the raw fan contrast
\(G(s)=T_r(1_{F_i}-1_{F_j})(p+st)\) and put
\[
 z=(rs t-(1-r)p)/h,\qquad
 w_l=\int_0^\infty \phi_2(u e_l-z)\,du\quad(l=i,j).
\]
Differentiating in the conditional mean and integrating the Gaussian
density on the sector edges gives
\[
             G'(s)=\frac rh(\sin\alpha_i\,w_i-\sin\alpha_j\,w_j).
                                                               \tag{3}
\]
The shared ray has zero normal component in direction \(t\).
On the other two edges the inward normal components in that
direction are respectively \(\sin\alpha_i,\sin\alpha_j\).
For \(h/2\le s\le h\), we have \(z\cdot e_i\le z\cdot e_j\) since
\(\cos\alpha_i\le\cos\alpha_j\). Thus \(w_i\le w_j\), and
\(w_j\ge\lambda^3\) by integrating on \([0,1]\), since
\(|z|\le1+R\). With \(k\) the remaining label,
\(\pi-\alpha_k\ge\alpha_j/2\) because \(\alpha_i\ge\alpha_k\).
It follows that
\[
 \sin\alpha_j-\sin\alpha_i
     =2\sin((\pi-\alpha_k)/2)\sin(\omega/2)
     \ge \lambda\omega/\pi^2 .
\]
Integrating (3) gives \(G(h/2)-G(h)\ge .04\lambda^4\omega\).

At either endpoint \(x=p+st\) of this test, a disk of radius
\(\eta=\lambda^{10}\) is bisected by the shared ray into labels
\(i,j\) of \(F\). Indeed the distance to the other rays is at least
\((h/2)\sin\lambda>\eta\), using distance to the apex for an obtuse
angle. Each half has mass at least \(\pi\eta^2\lambda^3/2>\delta\).
Thus there are actual winners of both labels within \(\eta\) of \(x\).
The [adjusted winner contrast](THREE_CELL_AFFINE_WITNESS_COST.md#from-four-points-to-maximal-matched-mass)
is \(1/h\)-Lipschitz by differentiating the conditional Gaussian
and bounding each directional derivative by \(r\mathbb E|Z|/h\)
for a standard scalar normal \(Z\). Its absolute value at \(x\)
is at most \(\eta/h\). Also
\(\sup_y M_r(x,y)=h^{-2}\exp(|x|^2/2)\le h^{-2}\lambda^{-3}\)
by completing the square and (1). Consequently
\[
 |G(s)-(\beta_i-\beta_j)|\le \eta/h+2\delta h^{-2}\lambda^{-3}
                         \le 2\lambda^9 .
\]
Subtracting cancels the unknown prices. Comparing with (3) gives
\(\omega\le100\lambda^5\), valid in both cases.

## Recentering

Keep one ray fixed and replace the angles by \(2\pi/3\), moving
each other ray by at most \(\omega\). The resulting regular tripod
\(Y\) about \(p\) has \(\gamma(A\ne Y)\le\delta+2\omega/\lambda\).
Center it by changing the constants of its three linear scores.
As in the [mass flow argument after SX4](THREE_CELL_SPATIALLY_SELECTIVE_BLOCK_EXCHANGE.md#small-inversion-implies-proximity-to-a-balanced-affine-fan),
a label change goes strictly toward a larger score increment almost
everywhere. The transfers are acyclic, so each unit of net excess
travels at most two edges. The total excess of \(Y\) over the balanced
masses is at most \(\gamma(A\ne Y)\), by balance of \(A\). Thus the
centered tripod differs from \(A\) on mass at most
\(3(\lambda^{26}+200\lambda^4)<.0004h^2\).
[Gaussian distance isolation (1)](THREE_CELL_GAUSSIAN_DISTANCE.md)
now gives AP1.

This estimate uses simultaneous accuracy of all three cuts. It leaves
open the existence of even one exact cut for a general maximizer.
