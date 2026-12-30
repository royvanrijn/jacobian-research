# A Hopf plumbing obstruction for the four longitudinal sutures

Let \(L=L_1\cup L_2\) be a nonsplit link of unknots in \(S^3\)
with linking number zero. Let \(F\) be a connected oriented genus-one
Seifert surface for \(L\). Suppose a Hopf plumbing along an arc
joining its different boundary circles gives a minimal Seifert surface
\(S\) of a knot \(P\) with \(\Delta_P=1\). For any surface \(B\)
write \(M_B=S^3\setminus\operatorname{int}N(B)\), with sutures
\(\partial B\) and faces \(R_\pm\) the two copies of \(B\).
Suppose the cokernel of a push \(H_1(F)\to H_1(M_F)\) is infinite
cyclic. Homology here has integral coefficients.

Then **the four-longitude model for \(M_S\) is impossible**.
Specifically, it cannot be the case that cutting \(M_S\) along a
maximal collection of disjoint nonparallel nontrivial product annuli
leaves products and one solid torus with four longitudinal sutures,
independently of the maximal collection. This is the model from
[the nearly fibered reduction](NEARLY_FIBERED.md), using
[Li–Ye, (1.2), Theorems 1.3 and 1.4 and Claim 1](https://arxiv.org/pdf/2208.05382v3#page=2).
We need only one sign of the plumbing. The two link sutures after
deplumbing are crucial.

## A product disk and two annuli

There is a product disk in \(M_S\) whose decomposition gives
\(M_F\) **as a sutured manifold**. This is the Hopf case of the
construction in [Banks, Figure 3 and the proof of Corollary 2.50](https://arxiv.org/pdf/1101.1412#page=10).
We spell out the local identification, which only uses the product
on the Hopf side. Use the plumbing sphere meeting the surface in
the square \(Q\), with \(F\) and the Hopf annulus \(H\) on
opposite sides. The complementary disk of \(Q\) in the sphere
gives a disk \(E\) gluing \(M_F\) to \(M_H\). Indeed, thicken
the two summands in their balls, meeting the sphere in a
thickening of \(Q\) there. Taking the exterior in each ball gives
the usual exterior of that summand, up to restoring a ball along
\(E\), which just extends a boundary collar. In each exterior
\(E\) is the copy of the plumbing rectangle on the face towards
the other ball. Two opposite edges of \(E\) belong to the suture
of \(M_F\), and the other two to the sutures of \(M_H\).
In the glued exterior the suture follows the portions outside
the rectangle, joined at the four corners.

The Hopf exterior \(M_H\) is an annulus times an interval as a
sutured manifold, for either sign of the twist. For example its
underlying solid torus has two longitudinal sutures since the
core of \(H\) is unknotted and its surface framing is \(\pm1\).
On one horizontal annulus \(E\) is a strip joining its two
boundary circles. Take a spanning arc in that annulus disjoint
from the strip and cross it with the interval. This is still a
product disk in \(M_S\). Cutting it converts the Hopf side into
a ball with a single equatorial suture. Here we use the
[product disk convention of Ni, §3](https://www.its.caltech.edu/~yini/Published/3Braids.pdf#page=8)
of reconnecting by a diameter on each new disk.
The strip now runs across a disk, so the two suture arcs outside
the strip run parallel to its other two edges, one on each side.
Restoring those two edges by isotopy across the ball recovers
exactly the sutures of \(M_F\). In particular we may work in the
usual embedding of \(M_F\) in \(S^3\), with the two sutures \(L_i\).

Conversely \(M_S\) is obtained from \(M_F\) by a product
one-handle joining the two sutures. Take thin annular collars
of the two boundary curves in each horizontal face of \(M_F\).
The corresponding thickened collars together with the handle
form a pair of pants times an interval. Their frontier consists
of two disjoint product annuli \(A_1,A_2\). The other side is
\(M_F\) with its suture collars shortened.

By the [Seifert form calculation](T4_PLUMBING.md) each suture of
\(M_F\) represents a nonzero primitive class in \(H_1(M_F)\).
These classes stay primitive in \(H_1(M_S)\) since adding a
one-handle adds a free summand. In particular the \(A_i\) are
incompressible and cannot be parallel into the sole suture of
\(M_S\), which is null-homologous. They are nonparallel to one
another. On either horizontal face cutting at their boundaries
gives a pair of pants and a genus-one surface with two boundary
curves, neither an annulus.

Extend \(A_1,A_2\) to a maximal system as above. The pants
product contributes no further nontrivial annulus. Indeed an
incompressible annulus joining its two faces is parallel to a
vertical boundary annulus. Its boundary loops must be parallel
to the same boundary circle of the pants, by projection.
Move the loops into collars of this circle, then cut the pants
by an arc between the other two cuffs, disjoint from both
loops. Its product disk can be made disjoint
from the annulus by removing intersection circles, by
incompressibility and irreducibility. The cut gives a solid
torus, where the boundary loops are longitudes. A meridian
disk in minimal position meets the annulus in one spanning arc.
Cutting there gives a disk in a ball, parallel to either boundary
disk with the same boundary. This gives parallelism towards
the designated cuff, away from the first cut.
Thus any such annulus would be parallel to one of the \(A_i\)
or to the original suture.
Consequently \(M_F\) itself decomposes into products and a
solid torus \(G\) with four longitudinal sutures.

## The possibilities for the products

Reassemble all adjoining product pieces of \(M_F\) first.
Gluing along vertical boundary annuli matches the horizontal
faces, so gives products again. Indeed the gluing map can be
isotoped to preserve interval fibers when the two boundary
circles can move, as they can in this reconstruction.
We thus have \(G\) joined to a possibly disconnected product
\(B\times I\) on four vertical annuli. A suture of \(G\) left
external can be given an annular product collar. A gluing of
two annuli of \(G\) directly to one another can likewise be
written with an annulus times an interval between them.
There are four attaching circles and two external circles in
\(\partial B\). Every component of \(B\) has at least one
attachment, by connectedness. No component is a disk. Such a disk
would compress an attaching annulus coming from the original
system, and the added collars have annular bases.

Call a component of \(B\) isolated if none of its boundary
circles is external. Let \(g\) denote a generator of \(H_1(G)\).
Every attaching circle represents \(g\) or \(-g\) there. By
Alexander duality \(H_2(M_F)=0\) and \(H_1(M_F)\) is free.
Mayer–Vietoris gives an injection
\[
  \mathbb Z^4\longrightarrow H_1(G)\oplus H_1(B)
\]
from the four attaching annuli, with torsion-free cokernel
since the latter embeds in \(H_1(M_F)\). On projection to
\(H_1(B)\) its kernel has one generator for each isolated
component, the sum of its oriented boundary curves. Indeed the
only relation on all the boundary circles of a connected
oriented surface is the boundary sum. Thus there is at most
one isolated component. If one occurs this sum must map to
\(\pm g\) on the \(G\) side. It cannot map to zero by injectivity,
and a proper multiple would give torsion in the cokernel.
In particular its number of boundary circles is odd and the
image of \(g\) in \(H_1(M_F)\) vanishes.

Each face of \(G\) consists of two annuli. It follows that
\(\chi(B)=\chi(F)=-2\). With six boundary circles this says
that the number of components of \(B\) minus their total genus
is two.

* Without an isolated component, \(B\) consists of two planar
  surfaces each with one external circle. Each external circle
  represents a signed sum of the attached copies of \(g\).
  Primitivity and nonvanishing rule out any even number of
  attachments. Hence there are **one and three** attachments.
* With an isolated component the two external circles must be
  together, since a lone one would represent a multiple of the
  now zero class of \(g\). Again both surfaces are planar. The
  isolated one must have three attachments since its number is
  odd and a disk is impossible. Thus we get **two pairs of
  pants**, with both external circles on the same pair.

This count does not require connectedness of the product region
in the knot exterior or any exclusion of isolated products there.

## Surgery in a solid torus

We use the following consequence of
Gabai, *Surgery on knots in solid tori*, Topology 28 (1989), 1–6,
as stated in [Scharlemann, p. 481, Gabai's theorem](https://web.math.ucsb.edu/~mgscharl/papers/reducible.pdf#page=1).
If \(C\) is an unknot and \(J\) is a knot in its exterior with
\(\operatorname{lk}(C,J)=0\), then **zero surgery on \(J\) in
the exterior of \(C\) is irreducible with incompressible boundary
unless \(J\) lies in a ball in that exterior**.

Indeed, outside the ball case the geometric wrapping number
is positive, since cutting at a disjoint meridional disk would
give such a ball. The surgery slope is the preferred longitude,
distinct from the meridian. The resulting first homology is
\(\mathbb Z^2\), since the link exterior has two meridian
generators and zero linking makes the longitude zero there.
This excludes both the solid-torus outcome and the connected
sum with a closed manifold of finite nontrivial first homology
in Gabai's theorem. The remaining outcome is the stated one.
In particular, throughout the proof **zero surgery on \(L_1\) in
the exterior of \(L_2\)** has these two properties by nonsplitting.

Take the central copies of the product bases \(B\) in \(M_F\).
These give disjoint embedded surfaces outside \(G\) in \(S^3\)
with exterior boundary curves \(L_i\) and other boundary curves
parallel on \(\partial G\). Write \(J\) for the core of \(G\).
Its four suture curves each have winding one in absolute value
and a common framing relative to the preferred longitude of
\(J\). We check the framing separately in the two cases.

### One and three attachments

Label the annulus side by \(L_1\). The annulus identifies
\(L_1\) with one longitudinal curve on \(\partial G\), and
the planar four-boundary surface joins \(L_2\) to the three
others. We can slide \(L_1\) along the annulus to that first
curve and into \(G\) as its core, avoiding the other surface.
Each of the three other curves links this core by the same
framing integer up to sign. Their oriented sum has linking zero
by the planar surface and \(\operatorname{lk}(L_1,L_2)=0\).
An odd sum of signs cannot vanish, so the framing is zero.

In zero surgery on \(L_1\) all three curves therefore bound
disjoint meridian disks of the filling torus. Capping the
planar surface gives an embedded disk bounded by \(L_2\).
Removing a small tubular neighborhood of \(L_2\) leaves a
compressing disk of the remaining boundary torus, a
contradiction.

### Two pairs of pants

The isolated pair of pants \(Q\) has three boundary curves
on \(\partial G\). Since \(Q\) misses \(J,L_1,L_2\), linking
its boundary sum with each of them gives zero. The same
odd-sum argument gives framing zero on \(\partial G\) and
\(\operatorname{lk}(J,L_i)=0\) for each \(i\).

First perform zero surgery on \(J\) in the exterior of \(L_1\).
Capping \(Q\) by three meridian disks gives a nonseparating
sphere, since the core of the filling torus intersects it an
odd number of times. The solid-torus result forces \(J\) to
lie in a ball in the exterior of \(L_1\).

Return to the original configuration and now perform zero
surgery on \(L_1\). The other pair of pants has boundary
\(L_1,L_2\) and a parallel of \(J\). Its boundary slope at
\(L_1\) is the preferred longitude, since both other boundary
curves have linking zero with \(L_1\). Thus capping there gives
an annulus identifying \(L_2\) with the parallel of \(J\),
hence with \(J\) itself. It follows that \(L_2\) lies in a ball
in \(S^3_0(L_1)=S^1\times S^2\). Its exterior contains a
nonseparating sphere, since a ball can be moved off a standard
sphere by an ambient isotopy. This contradicts irreducibility
for zero surgery on \(L_1\) in the exterior of \(L_2\).

Both possibilities have now been excluded. The argument is an
internal written proof under the stated hypotheses.
