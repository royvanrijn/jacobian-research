# Principal faces and escape from a central junction

Let \(A\) be an ordinary balanced planar three-cell maximizer at
\(r=\cos\theta>0\), \(h=\sin\theta\), and \(T\) the simplex.
Assume the simultaneous tests
\[
 W_A\le W_T,\qquad S'_r(A)\le S'_r(T),\qquad
 W_A=2N_A(\theta)-N_A(2\theta),\quad N_A(t)=1-S_{\cos t}(A).
 \tag{C}
\]
Differentiate at fixed partitions. These are necessary tests at
a [minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md).
Use \(f=\phi(0)\), \(\rho(s)=f\phi(s)\) for the planar density
at radius \(s\), and \(P_*=3f/2\). Perimeters count jumps once.

* **PF1.** For \(.0000174\le h\le .0001\), clip at a generic
  radius in \((10.99,11)\) and give the exterior any constant
  label. The full clipped perimeter is below \(P_*+.00026\).
  Each label has one principal face. All its other faces together
  have mass below \(.00017\) and perimeter below \(.000523\).
  By repainting only nonprincipal faces one obtains a partition
  with boundary consisting of three simple paths between two
  vertices, deleting less than \(.000262\) Gaussian length.
* **PF2.** On this band, given an adjusted triple tie \(p\)
  with \(|p|\le .00002\), each incident sector connects in its
  original face to infinity. In the three-path comparison of
  PF1 the second vertex has radius greater than \(3.18\).
* **PF3.** For \(0<h\le .0001\) under (C), an adjusted triple
  tie within \(.00002\) of zero forces \(A=T\) up to symmetries
  and null sets. In particular there is no further assumption
  on cycles, contacts, passages or the number of junctions.

The central input in PF2 is a signed area estimate. Two paths
that return too soon have to enclose a macroscopic cell. Charging
the angular motion needed for this leaves a small common budget
for deviations of all three paths from outward rays.

## Full perimeter, including cycles

Work on the PF1 band. Use the actual finite jump graph of
[G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md), continued by tag at
four-valent contacts as in [TVP1](THREE_CELL_TRIVALENT_PASSAGES.md)
for the perimeter computation. First exclude every constant-tag
cycle of length \(l<20h\) in \(B_{12}\). These are simple closed
curves with continuous tangent, analytic off finitely many
contacts. At a contact the opposite germs of the same tag are
paired. The total absolute curvature on the open arcs is at least
\(2\pi\) by turning, with no corner terms. The whole curve fits
in a disk of radius \(l/4\). Take the midpoint of two points half
a period apart and use the sum of distances to them on either arc.

Put \(b=h/\sqrt r\), \(\beta=(1-r)/(2(1+r))\).
By [KC1 and KC7](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md),
\[
 1\le 2\phi(1)\exp(144\beta+l^2/(16b^2)),\qquad
 B(x)=\sqrt{2\pi x}e^{-x}I_0(x)\le \sqrt r\,e^{144\beta},
 \quad x=(l/(2\pi b))^2.
\]
The tests on regular subarcs pass by exhaustion, since the finite
contacts have zero length and the periodic chord estimate only
uses arclength. The first inequality gives \(l>3.21b\). Thus
\(.26<x<11\). The minimum of \(B\) on this interval is bounded
below by the smaller endpoint value by the derivative test after
KC7. Both exceed \(e^{144\beta}\).

Consequently \(P_0\) in [NI1](THREE_CELL_NETWORK_INTERACTIONS.md)
counts the full perimeter in \(B_{11}\). Here are the changes
to the proof of [SPK1 (1)–(2)](THREE_CELL_SLACK_PACKING.md)
for this band. We use its proof with new bounds throughout.
The initial price span is below \(.30h\) by
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md). Take \(z=.432,c=.045\)
in the NI1 row estimate, including the center shift
\(11fh/(1+r)\). In the charge \(K(s)\) of SPK1 replace
\(.33332,.33334,.9999\) by \(.33329,.33336,.999\), respectively.
These cover \(1/3-.4h,\ 1/3+.25h\) and the minimum receiver
density ratio through radius \(.417h\) about an end in \(B_{11.1}\).
Use \(1.012\) for the upper density tilt through ten noise units.
The half-path bounds (2) and the subsequent long-path bound of SPK1 hold
with multiplier 48. The checker uses right sums at spacing .001
for the decreasing charge and the left endpoint for the decreasing
average tail, testing the long-path integral at .700.

By [MR (2), MR5](THREE_CELL_RATIO_REGRET.md) and the SPK1
summation over disjoint half-paths,
\[
 P_*-.075h\ge J\ge e^{-1900h^2}
 \left[(1-10^{-20})P_0-48(2f)e^{36h^2}W_A/h\right].
\]
Here \(J=h\mathcal J_r(A)/(2f)\), and \(W_A\le .0601(h/r)^2\)
by RR12. Hence \(P_0<P_*+2.5h\). Clipping costs at most
\(11e^{-60}\), giving the asserted bound with \(\delta=.00026\).
The mass changed is at most \(\epsilon=e^{-60}\).

## Grouping faces without introducing interfaces

Use the connected open faces of the complement of the clipped
jump graph on the sphere, keeping only actual jumps on the seam.
Labels on these faces are understood almost everywhere. Two
sectors meeting only at a vertex need not be connected. Write
\(I(m)=\phi(\Phi^{-1}(m))\). We use
[Milman–Neeman, Theorem 1.1](https://arxiv.org/abs/1805.10961)
for two and three cells in the plane.

Consider any union of faces of one label of mass \(m\) at most
half the mass of that label. Set \(a=.084,\ d=.00017\).
If \(m\ge a\), applying binary isoperimetry separately to both
parts and the two other labels gives, with \(v=1/3-10^{-24}\),
\[
 2P\ge I(a)+I(v-a)+2I(v)>2(P_*+\delta).
\]
Here the split sum increases up to the midpoint by concavity.
There are no shared arcs between faces of one label.

For \(m\le a\), recolor the union with whichever rival shares
more of its perimeter \(P_m\). This removes at least \(P_m/2\).
The mass vector now has Euclidean distance \(q\le\sqrt2(m+\epsilon)\)
from balance. In the translated tripod proof of
[CPV1 (3)](THREE_CELL_CENTROID_PENALTY.md), take translation
radius \(3.8q\). Indeed
\[
 \frac{3(3.8)}{4\sqrt\pi}-.3425(3.8)^2q>1.
\]
The same Taylor homotopy and Jensen estimate give perimeter
at least \(P_*\exp(-(3.8q)^2/2)\). Therefore
\[
 I(m)/2\le P_m/2\le\delta+8.7(m+\epsilon)^2 .
\]
This fails at both \(d,a\) and hence throughout \([d,a]\) by
concavity of the difference. Thus \(m<d\), \(P_m<.000523\).
There must be one face above half the label mass, since otherwise
one could accumulate faces of mass below \(d\) just past \(d\).
Apply the result to the union of all the others.

Start with these three principal faces and repeatedly give an
unassigned face the assigned label of a neighbor across an arc.
The dual graph is connected by generic paths. Erase every arc
with equal final labels on both sides. The resulting partition
\(B\) has three connected faces and differs from \(A\) on mass
below \(.00054\). In particular all masses exceed \(.3327\).
By CPV1 (3), \(P(B)\ge P_*-6(.00054)^2\), so the total Gaussian
length erased is less than \(.000262\).

Every pair must be adjacent, since otherwise the nonadjacent
pair alone costs at least \(2I(.3327)>P_*+\delta\).
The boundary has cycle rank two by Euler's formula. Every edge
separates distinct faces, so there are no bridges. Suppressing
degree two, the alternatives to three paths between two vertices
are two disjoint circles and two loops touching at one point.
Each of these uses at most two tags. This proves PF1.

## A radial estimate for the meeting point

Assume the tie in PF2. By [RT1](THREE_CELL_RECEIVER_TRANSFER.md)
and [UC1](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md), it is trivalent
and there is no other triple tie within radius \(.1-5.2h/r\).
Each incident arc must run at least .09 inside \(B_{.1}\),
since it cannot return to a different tag at \(p\). Even one
such arc costs more than \(.000523\). Thus all three incident
faces are principal and \(p\) survives as a vertex of \(B\).

Let \(q\) be the other vertex and sort the three paths from
\(p\) to \(q\) by maximum radius. Denote the middle maximum by
\(L\). The first two form a Jordan cycle enclosing mass
\(m\ge .3327\), so \(L>.85\). Put
\[
 F(t)=\int_0^t\rho(s)\,ds,\quad T_0(t)=f/2-F(t),\quad
 M(s)=1-e^{-s^2/2},\qquad k=\frac{L}{e^{L^2/2}-1}.
\]
In polar coordinates \((s,\alpha)\) use
\(c(s)=k(e^{s^2/2}-1)/s\le s/L\) on \([0,L]\) by convexity
in squared radius. On the cycle, with \(dl\) arclength,
\[
 \rho\,dl\ge \rho\sqrt{1-c^2}\,|ds|+
                      k M(s)|d\alpha|/(2\pi).
\]
The last term integrates to at least \(km\) by Green's theorem,
since \(M(s)d\alpha\) extends smoothly at zero. The radial term
covers \([|p|,L]\) twice. Its loss against the same two radial
integrals without the square root is at most
\[
 2\int_0^L(1-\sqrt{1-c^2})\rho\,ds
 \le \frac{k}{\pi}\int_0^1\frac{1-\sqrt{1-x^2}}x\,dx
 =\frac{k(1-\log 2)}\pi<.098k .
\]
Use \(\rho c=kM/(2\pi s)\) and monotonicity of
\((1-\sqrt{1-c^2})/c\). The third path costs at least
\(2F(L)-F(|p|)-F(|q|)\). Adding yields
\[
 P(B)\ge P_*+T_0(|q|)-3F(|p|)+(.3327-.098)k-4T_0(L).
\]
Here \(4T_0(L)<.21k\), by upper and lower endpoints in steps
of .01 through 2 and the normal tail bound
\(T_0(L)\le\rho(L)/L\) thereafter. Consequently
\(T_0(|q|)<.00027\), so \(|q|>3.18\). On the three paths,
oriented from \(p\) to \(q\), we have the shared estimate
\[
 \sum E_i=P(B)-3(F(|q|)-F(|p|))<E=.00108,\qquad
 E_i=\int_i(1-s')\rho\,dl,\quad s'=ds/dl.                 \tag{1}
\]
In particular the total inward radial variation with weight
\(\rho\) is at most \(E/2\).

## Clear rectangles in the three comparison faces

Call a radius good if it is transverse and each path crosses
exactly once. Within \([.15,2.7]\) each other generic radius
has an inward crossing. By coarea in (1), the total Gaussian
mass of excluded radii, including the exterior of this annulus,
is at most
\[
 b_0=M(.15)+1-M(2.7)+\pi(2.7)E<.0465 .
\]
Choose a good reference radius in \([1.29,1.31]\), possible
since \(.02\rho(1.31)>E/2\). Use the three crossings as anchors.

For \(s\in[i/100,(i+1)/100]\), \(15\le i<270\), set
\(a=\min(i,129)/100,\ d=\max(i+1,131)/100\).
Between the anchor and **any** point of that radius on the same
path, the radial coordinate stays in \(J=[a-.01,d+.21]\).
Indeed an excursion beyond either end spends more than \(E/2\)
in inward variation. With \(w(s)=1/(s^2\rho(s))\), let
\[
 C_i=\int_a^d w(s)\,ds+E\sup_J w/\rho .
\]
The angular distance along that subarc, allowing a lifted angle,
is bounded by \(\sqrt{2E_j C_i}\) on path \(j\). In fact
\(s^2(\alpha')^2=1-(s')^2\le2(1-s')\), and in the second
Cauchy–Schwarz factor \(\int w\,dl\) write \(1=s'+(1-s')\)
along the forward parametrization. The signed integral of
\(w\,ds\) is bounded by the first term of \(C_i\).
The checker uses upper endpoint maxima on hundredth panels for
\(w\), and endpoint maxima on \(J\) for \(w/\rho\), by their
logarithmic derivatives.

Every deviation is below \(\pi/3\). The ray through the midpoint
of the largest anchor gap therefore stays free throughout the
annulus. Use it to cut the angles. On all good circles the labels
occur in the same order, because each path is crossed outward
and has fixed oriented sides. The label on the cut is fixed too.
Thus a width differs from its reference gap by at most
\(\sqrt{4E C_i}\), adding the errors of its two paths by
Cauchy–Schwarz. With \(m_i=M((i+1)/100)-M(i/100)\), every
reference gap is at least
\[
 g=\frac{2\pi(.3327-b_0)-\sum_i m_i\sqrt{4E C_i}}{1-b_0}
 >1.727 .
\]
Indeed integrate the upper width bound on good circles and
allow the whole excluded mass to belong to that face. The lower
bound decreases with the excluded mass.

For each label choose the midpoint of its reference gap as the
positive \(x\)-axis. Consider two rectangles \(Q\), with the
listed enlargement \(m\) on **every** side,
\[
 [1.04,1.7]\times[-.78,.78],\quad m=.03,\qquad
 [1.7,2.21]\times[-.78,.78],\quad m=.09 .
\]
For each enlarged rectangle \([x,y]\times[-z,z]\) the checker
verifies on every panel meeting \([x,\sqrt{y^2+z^2}]\) that
\[
             \arctan(z/x)+\sqrt{2E C_i}<g/2.
\]
Thus these rectangles miss all paths, including returns on bad
circles. The midpoint ray connects them to the reference gap
by the same bound, since the radial ranges together contain
the reference radius. They belong to the indicated face of \(B\).

## Crossing back to the original labels

In the enlarged rectangle every actual jump was erased.
Its total ordinary length there is at most
\(H=.000262/\rho(\sqrt{y^2+z^2})\). In either coordinate,
the lines missing all jumps omit at most \(H\) of the parameter
interval by projection. All such lines inside the rectangle
have one common label by intersection with perpendicular lines.
It is the indicated label, since even the grid of clean lines
in a square of side .45 has mass at least
\((.45-H)^2\rho(\sqrt{y^2+z^2})>.00054\). Fix one clean line
in each direction in the central square of that size.

Suppose a rival has support in \(Q\). By
[ILC5](THREE_CELL_INTERNAL_CUT.md), there is a finite chain
of intersecting open balls, centered in that support, from
this point to an exterior center. The rival has mass \(1/3\)
and at most \(.00054\) here. Consecutive centers up to and
including first exit have distance below \(5.01h\), since for
distance \(l\) the ball radii sum to at most
\(5h+h^2(5+l)\). Stop at the first center at distance at most
\(7h\) from the boundary, before exit. At least one coordinate
has changed by at least \(m-7h\).

Each of these centers projects in that coordinate to the
projection of a jump at distance at least \(7h\) from the
boundary. For an interior rival point follow its coordinate
line to a perpendicular clean line through the central square, keeping the projected
coordinate fixed. For instance, to preserve the first coordinate use a
vertical segment ending on a clean horizontal line. The segment
stays in the inset rectangle.
For a point on the jump graph use the point itself. These
possibilities exhaust the support, since each open face has
a constant label almost everywhere.

Every connected piece of the jump graph in the closed enlarged
rectangle reaching this inset has length at least \(5.5h\).
It either reaches the boundary or is a compact component, in
which case [ST4](THREE_CELL_SIGNED_TRACE_CHAINS.md) applies
since the rectangle is in \(B_{.09/h}\). Their projected
intervals have total length at most \(H\) and number at most
\(H/(5.5h)\). Enlarging each by \(3h\) on both sides covers
the full coordinate change along the chain, impossible since
\[
                 (1+6/5.5)H+10h<m .
\]
Thus in \(Q\) there is only one supported label. This argument
allows arbitrarily many erased interfaces. The rectangle belongs
to the original principal face since its mass exceeds \(.00017\)
and it lies inside the clipping disk.

## Translation prices from the radial budget

For the clipped partition \(A^c\), (1) gives
\[
 \int |x|^2\,dP(A^c)\le P_*+121(E+.000262)<.77.
\]
Indeed along each oriented comparison path the signed integral
of \(s^2\rho(s)\,ds\) is at most \(f/2\), and all deleted arcs
have radius at most 11. Thus in [SPK1 (4)](THREE_CELL_SLACK_PACKING.md)
with \(X=v\cdot x\) for any unit vector, \(k_0=1/(2f)\), and
\(d(x)=\Pr(A(rx+hZ)\ne A(x))\), we have
\[
 \frac{k_0r}{h}\int_{|x|\le9}X^2d(x)\,d\gamma_2
 \le .77+2\theta^2+162k_0\epsilon/h<.78 .
\]
Use the crossing proof there on \(A^c\), changing both endpoint
labels only on the clipping tail. By CPV (13),
\(D=P_*^2-W_1(A)<.00867\), since the clipped first absolute
moment error is below \(12\epsilon\). The least centroid
singular value on centered vectors exceeds .285 by
[RR7](THREE_CELL_RANK_ROUNDING.md). Its square is
\((P_*^2-D)(1-x)/2\) with
\(0\le x\le 2(1+\sqrt2)\sqrt{1-\sqrt{1-D/P_*^2}}\).

Use the translated rounding proof of
[DF1](THREE_CELL_DIRECTIONAL_FLUX.md), with
\(U=.0001001>\theta,\ \tau=.017\).
Discard levels below \(10^{-7}f\). The argument of MR1 works
with search radius \(6.5h\), since
\(2\exp(-(6.5-11h)^2/2)<10^{-7}f\). Thus the integration
disk has radius \(7h\) and on retained levels
\[
 D_C\le e^{301h}(14^2/.29)(3/(2\pi))\theta+e^{-60.5}
 <350\theta,\qquad \mathbb E D_C\le .64\theta
\]
where the mean bound uses all levels. The translated quota
distance is below \(\sqrt2(350U+.4\tau)<1/12\).
Averaging the square as in CPV2 gives error
\(\eta=6[(350U+.8\tau)(.64U)+.16\tau^2]+10^{-7}\).
On \(B_9\) use tilt majorant \(1+\tau X+.6\tau^2X^2\).
Consequently the translation identity of DF1 gives
\[
 \frac{\operatorname{osc}\beta_A}{h}\le
 \frac{\sqrt2\,(\eta+T_9+.6(.78)\tau^2+5.51Ue^{9\tau})}
 {\tau(1+r)(.285)k_0r}<.13 ,
\]
where \(\beta_A\) denotes the price vector and \(T_9\) uses
the DF1 formula with denominator .0000174.

## Escape and rigidity

Use the moving boundary of [SPK2](THREE_CELL_SLACK_PACKING.md)
with horizontal side ending at \((1.05,.78)\), 120 equal
normal-angle steps on \([0,\pi/2]\), and curvature
\(k=p\cdot n-.4\) set at the start of each circular arc.
Here \(p\) denotes a boundary point in this construction.
Reflect and close vertically. The upper endpoint is within
\([2.20,2.21]\times[.046,.047]\). The initial cap \(K\)
cut at \(x\ge1.04\) is contained in the two original rectangles.
On the curved pieces \(.37<k<2\), and on the whole boundary
\(\kappa\le p\cdot n-.399\) wherever curvature is defined.
The endpoint check suffices as in SPK2, since each circle
center has positive horizontal coordinate.

For clarity, in SPK2 (6) use surplus \(.13h/2\) over \(1/2\).
At a nearest boundary point within \(11h\) of the tested
\(z\in K,\ x_z\ge1.049\), follow .011 arclength each way.
The turn is at most .022 and the support changes by at most
\(2.4(.022)\). The graph bound with \(K_p=p\cdot n-.34\)
holds because
\[
  (p\cdot n-.399+2.4(.022))/\cos^3(.022)<K_p .
\]
The SPK2 tangent projection and inward displacement argument
gives the interior side throughout distance .0025. This covers
the test at \(|Z|\le10\) since \(22h+4h^2<.0025\).
For a shift of norm at most \(.001h^2\) the same normal test
has mean bracket at least \(.169-11h^2\), using tangential
shift in noise units at most \(3h\). Its absolute bracket is
bounded by \(3+3Z_t^2\), so twice the surplus exceeds
\(.337fh-10000h^3-2e^{-50}>.13h\). For interior points
farther than \(11h\) the Gaussian tail suffices.

The initial cap has the specified label almost everywhere.
Translate by successive intervals of size \(.001h^2\) as in
SPK2. For a new translation \(s\) past a known interval
\([0,L]\) test against the translate at \(\min(rs,L)\).
The front \(x\ge1.049+s\) then has strict preference by the
price bound. The trailing portion is already covered by the
previous cap. This proves escape along an infinite strip.

For **each** incident label perform the clipping with an exterior
label different from it. Its principal face then connects its
germ to the rectangle inside the original disk, with no possible
shortcut through the artificial exterior. The strip continues
that connection to infinity. This proves PF2. A Jordan cycle
through the trivalent vertex in the actual graph would trap
at least one such germ, which is impossible. Apply TVP1 on its
generic cut in \((21.1,22)\). For \(h<.0000174\) use
[GP3](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md) directly. This proves PF3.

## Why the perimeter bound alone cannot locate a junction

**PF4.** There is a balanced planar partition with three connected
faces, three proper arms, perimeter below \(P_*+.00016\) and a
single junction at radius greater than \(.00002\). It agrees
with the simplex outside radius \(.000043\).

Map the Gaussian plane radially to the open disk of radius
\(\sqrt2\) by replacing \(s\) with \(t=\sqrt{2M(s)}\). Since
\(t\,dt=s e^{-s^2/2}\,ds\), the image density is \(1/(2\pi)\).
In those coordinates rotate around \((.000012,0)\) by an angle
depending only on distance \(u\) to this point. Use \(\pi\)
through \(u=.000015\), decrease linearly to zero at \(u=.000030\)
and use zero thereafter. This preserves area by polar integration.
Conjugate back and apply this homeomorphism to the tripod.
The image of zero has \(t=.000024\), so its physical radius is
at least \(.000024\). The three faces remain connected.

The twist is supported in \(t\le .000042\), hence in
\(s<.000043\). On this disk both singular values of the radial
map are in \([.9999,1.0001]\), by
\(s e^{-s^2/4}\le t\le s\) and \(dt/ds=(s/t)e^{-s^2/2}\).
The twist has derivative norm at most \(1+2\pi\) off the two
joining circles, since the shear in orthonormal polar frames
is at most \(u\pi/.000015\) in the transition annulus. Thus
the conjugated map increases lengths by a factor below 7.3
there. Even charging the entire new length in the disk costs
at most \(3(.000043)(7.3)/(2\pi)<.00016\).

This tests the geometric inference from balance, perimeter and
connectivity alone. We make no claim of stationarity, maximality
or (C) for the example. In particular it is no obstruction to
using the winner equations to localize an adjusted tie.

## Scope and replay

Repainting in PF1 can change the incident labels at a vertex.
PF3 leaves open the existence of a tie in the specified disk
above the GP3 range, and gives no unrestricted interval extension.

Run [check_three_cell_principal_faces.py](check_three_cell_principal_faces.py)
with the repository Python environment and assertions enabled.
It imports the quantile and normal functions from the
[center](check_three_cell_balanced_centers.py) and
[interaction](check_three_cell_network_interactions.py) checkers.
It checks scalar bounds by Arb interval arithmetic. The graph,
area, connectivity and propagation arguments are analytic.
