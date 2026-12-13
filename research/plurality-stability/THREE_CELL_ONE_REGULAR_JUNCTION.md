# One regular junction by fitting the three observed crossings

Let \(A\) be an ordinary balanced planar three-cell Gaussian
noise-stability maximizer. Write \(e=\sqrt{2(1-r)}\) and
\(\sigma=\sqrt{1-r^2}\). Winners maximize \(T_r1_{A_i}-\beta_i\)
with centered prices. We show the following.

* **RJ1.** At \(0<e\le10^{-85}\) there is exactly one adjusted
  triple tie in \(B_5\). It is regular, has the orientation of
  the reference tripod, and the two successive score contrasts
  have Jacobian of least singular value greater than \(1/(3e)\)
  there. There is no comparison assumption at a second angle.
* **RJ2.** In every dimension at least two the balanced regular
  simplex uniquely maximizes three-cell Gaussian stability up
  to orthogonal maps, permutations and null sets on
  \(1-10^{-230}/2\le r<1\).

The key is to match a single crossing on each arm **exactly**.
Force balance determines their tangent directions up to rotation.
Torque balance makes the common rotation needed to interpolate
the three points almost zero. The only boundary interaction in
the compact comparison then involves errors on both sides of
the same circle. We need a fit on disks of radius five in noise
units, even when the original cluster spans many such disks.

We use the [multiscale tilt estimates MT1–MT3](THREE_CELL_NEAR_ONE_MULTISCALE_TILT.md).
For \(e\le10^{-140}\) the previous exact result suffices. For the
tripod the only tie of all three labels is the origin by reflection,
and the singular value there is \(3r/(4\sqrt\pi\,\sigma)\).
Hence suppose \(10^{-140}<e\le10^{-85}\). The MT1 frame gives
\[
 L(A)\le2\cdot10^{36}e,\quad
 d(A,T)\le4\sqrt{L(A)}<10^{-8},\qquad |\beta|\le195N<100e .
\]
By MT2 there is an adjusted triple tie \(p\) inside \(B_{.01}\),
and every such tie in \(B_5\) lies within \(3\cdot10^{30}e\) of it.

## A binary estimate on the required scale

Use noise coordinates \(x=x_0+ez\), with physical centers of norm
below one. All radii in the local arguments are in noise units.
Set \(U=10^{33}\). We give details on extracting a short graph
when a ball of radius \(4U\) at the tie carries only two labels.
The starting point is the opposite-change argument of
[Cinti, Serra and Valdinoci, Lemmas 2.1–2.4 and Theorem 1.19](https://arxiv.org/abs/1602.00540).
Their theorem concerns stable sets for a translation-invariant
kernel. Here we use the weighted volume-constrained
[SL4–SL10 calculation](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md).
We strengthen the conversion from opposite changes to directions.

At any zero of the pair contrast with a binary \(2U\)-ball,
both labels win. The
[pair-gradient estimate](THREE_CELL_NEAR_ONE_QUANTITATIVE_TRANSVERSALITY.md)
gives \(g_0=9\cdot10^{-10}\) in these coordinates. Orient the
normal \(N\) into the first phase. For each unit vector \(v\),
on the interface inside \(B_{U/2}\) we have
\[
 \iint K(x,y)(v\cdot N(x))_+(-v\cdot N(y))_+\,dl_xdl_y
 \le 1.1\cdot10^7/U .                                      \tag{1}
\]
Indeed use SL8–SL9 with cutoff \(U\), then the chart limits
in [QS2](THREE_CELL_NEAR_ONE_QUADRATIC_BINARY_SUPPORT.md)
on any finite collection of disjoint subarcs and exhaust.
The numerator before division by \(4U\) is at most
\(4\cdot10^7+1.5\cdot10^{47}(eU)^3/g_0^2\).
The SL1 guards hold with \(eU\le10^{-52}\). Throughout these
comparisons \(K(x,y)\ge\exp(-|x-y|^2/2)/(4\pi)\).

### Recover a substantial score gradient

Center at a zero. Each label has area at least two in the
side-four square centered there. Indeed the third score is
negligible by the binary ball, both incident probabilities exceed
.49, the conditional mass outside radius two is below .14 and
the density is below .17. The length in the square exceeds 1.2.
For an indicator of area \(a\) there, integrate its absolute
difference over ordered pairs, changing the coordinates one
at a time. This gives
\(2a(16-a)\le32(|D_1|+|D_2|)\le32\sqrt2\,P\),
where \(P\) is the interior interface length. Each one-dimensional
jump counts at most eight ordered pairs, with factor four for
the unused coordinate.

In \(B_{4.5}\) the positive and negative projection integrals
in any direction have product at most
\(4\pi\exp(40.5)\,1.1\cdot10^7/U<(.0008)^2\) by (1).
Choose the direction \(n\) of the integrated normal, using
any direction at zero. The negative projection integral along
\(n\) is below .0008, and total absolute transverse projection
below .0016. Consequently the positive projection on the square
is at least \(1.2-.0016-.0008\). The conditional Gaussian
density on that square exceeds .0028. Integrate the derivative
of the first label score by parts in \(B_{4.5}\), in direction
\(n\). The weight on the negative part is at most .17.
The boundary term and omitted derivative tail together cost
less than .001, using mean shift below \(10^{-10}\), deviation
in \([1-10^{-10},1]\), and the planar Rayleigh tail and its
first moment at 4.49. For example their sum is below
\(12\exp(-4.49^2/2)\). The mean derivative factor is \(r>.99\).
The third score derivative is below \(10^{-10}\) by the
binary ball. Thus the contrast gradient exceeds
\(g=.001\). This estimate applies at every recentered zero used below.

### Compare a point to an average direction

At zeros at distance at most five, let \(d\) be the distance
between the unit normals. In direction of their difference the
two opposite projections each integrate to at least \(gd^2/256\)
on short arcs, by the Hessian argument of SL10. These arcs
are within distance six of one another. Hence
\[
 d^4\le 65536\,4\pi\exp(18)\,(1.1\cdot10^7)/(Ug^2)<.04^4.
\]
This suffices for uniqueness along short normal segments.

For a sharper endpoint comparison use any interval of arclength
\(1/4\) on an injective track within distance \(1/2\) of a zero.
Its mean normal has length at least .99 by the preceding bound.
Let \(d\) now measure the difference between the normal at the
zero and the **normalized** mean. In the direction of their
difference one projection integrates to at least \(gd^2/256\)
as before, and the opposite one to at least \(.99d/8\) on the
interval. Here \(K>1/24\), so (1) gives \(d<4\cdot10^{-6}\).
Overlap of the two arcs is harmless because (1) counts the product
of the two sign measures.

Follow an oriented zero track from a seed, up to arclength \(l\)
or its first return. QS3–QS4 on successive full intervals of
length \(1/4\) give the bound \(2\cdot10^{11}/U\) on the sum
of cubes of consecutive mean differences, since the total
interaction is bounded by (1) in every direction. Normalizing
vectors of length at least .99 costs a factor at most \(1/.99\).
The pointwise comparison at both ends and Hölder therefore give
\[
 |N(l)-N(0)|\le 8\cdot10^{-6}
      +1.02\big[(5l)^2\,2\cdot10^{11}/U\big]^{1/3}             \tag{2}
\]
when there is a full interval. For a shorter initial segment,
continue to length \(1/4\) and use the same interval for both
ends. A return before that length is impossible by the .04
bound. The right side at \(l=41000\) is below .0003,
and at \(l=140\) below .000016. Positive projection excludes
a return and gives continuation in either direction.

We record the two-track test, also used on a larger disk below.
In a binary disk of radius \(T\ge40000\) the ordered unweighted
cut touching the disk is less than \(2.52T\) on our scales
\(T\le10^{35}\). The better constant fill costs at most
\(2T\mathbb E|Z|=\sqrt{2\pi}T\) by disk slicing and averaging
the two incident labels, up to the distant spectator tail if
the binary neighborhood extends by at least 1000. In that case
charge the extra ordered crossings by \(2\pi T^2\exp(-1000^2/2)\).
Divide by the midpoint density at the disk center. FA1 costs at
most \(101e\pi T^2\) and the MF8 flattening estimates apply
with radius \(T\), physical scale \(e\), giving
\(\chi=4eT,\ E_0=16\pi T^2 e\) on each side.

For the short graph take \(T=40100\) and all seeds in \(B_{800}\).
By (2) each track covers tangent coordinates \([-T,T]\) in
its own initial frame with slope below .001. The
[short crossing test SC1](THREE_CELL_NEAR_ONE_SHORT_COLLAR.md)
applies with the .04 normal bound within distance five.
In detail, if two measured portions \(|s|\le .97T\) come
within 4.2, project to the same tangent coordinate on the
first graph. The matching segment has length below five and
every zero crosses it positively in the first frame. The
tracks coincide there and on the common projection by local
uniqueness. Otherwise the strips of normal radius 2.1 are
disjoint. Each contributes more than \(1.27T\) by the SC1
integration on \(|s|\le.95T, |z_t|\le3, |z_n|\le2\),
contradicting the fill. Thus on the square of half-width 400
there is one binary graph with its indicated pure sides.
On the central tangent interval \([-129,129]\) its slope
is at most \(2\cdot10^{-5}\), using (2) through length 140.

## From short graphs to the three crossings

In noise coordinates about \(p\) put \(R=1.2\cdot10^{35}\).
Apply the separation proof of MT1 on scale \(2R\), now with
\[
 \epsilon=2\cdot10^{-5},\quad
 \lambda=\epsilon^2/(2\cdot10^{13}),\quad
 t=\lambda/10^{10},\quad u=\epsilon/700000,\quad w=4\lambda u/25.
\]
The changed physical scale is \(2Re\le2.4\cdot10^{-50}\).
The minimality error \((101\pi+67\cdot101)2053^2(2Re)\)
is below \(\lambda\), and \(\delta=1/(2R)\le t/100\).
The same factorial tail, trace, drift, grazing and MQ2–MQ3
tests hold at these values. In \(B_{2R}\) the area error is
strictly below \(.00008R^2\). Every winner in \(B_{1.9R}\)
has area at least this much on its radius-\(.04R\) disk
by the MT1 density test. Thus each lies within \(.04R\)
of its own model sector. Applying this at the triple tie shows
the model is a tripod with apex \(o\) within \(.047R\) of \(p\).

Use \(o\) as coordinate origin now. On the annulus
\(.35R\le |x|\le1.65R\) each tie lies in the strip
of width \(.04R\) on either side of one outgoing ray, between
its incident labels. Indeed the two sectors must both be
within \(.04R\), and behind the apex their distances cannot
both be this small at these radii. All points off the strips
are pure with the model labels. At such a tie the \(4U\)-ball
is binary by the same test, since its tangent coordinate
exceeds \(.34R\) and the spectator sector is in the negative
tangent half-plane. The short-graph proof only uses the
\(2U\)-ball at centers within 100000 of the tie.

### Transport along a track

At each such tie the force across its normal cut of half-length
\(H=128\), divided by the local midpoint density, differs from
\(\sqrt{2/\pi}\) times the oriented tangent by less than .0006.
Here is a useful refinement of
[RF2](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md).
In the mollified [WS1 stress](THREE_CELL_NEAR_ONE.md) integrate
along the normal cut **before** bounding the area error. For
fixed displacement \(z\), \(|z|\le H\), interpolation parameter
and mollifier shift of length at most one, the two endpoints
have tangential coordinates bounded by \(1+|z|\).
Their normal coordinates run at unit speed, inside the short
chart. For each endpoint the disagreement with the tangent
halfplane occupies at most \(2\cdot10^{-5}(1+|z|)\) of the
cut parameter. The relative weight is below 1.01, so the error
is bounded by
\[
  1.01\cdot 4\cdot10^{-5}
        \mathbb E[(2+|Z|^2)(1+|Z|)] < .00043 .
\]
The remaining weight, pressure and tail terms of RF2 cost
less than \(10^{-10}\).

From any zero on the ray strip at tangent coordinate in
\([.8R,1.2R]\), follow each direction for length \(.36R\).
The whole track stays in the indicated annulus. Stop at a
first normal change of .003. Up to this stop the tangent
projection is positive. As in the
[translated paths proof](THREE_CELL_NEAR_ONE_FORCE_TRANSPORT_171.md),
translate the track by \(\pm HN(0)\), joining the terminal
points to the actual normal cut. The side paths have phase
depth \(H/2\) by the short graphs, including the terminal
adjustments of length below \(.003H\). The signed strip has
multiplicity at most two, by using the parallel translates
and the two end triangles. RF1 with radius \(R\) and \(M=1\)
bounds the normalized flux difference by
\[
 10^6[2(eR+e|\beta|R^2)+|\beta|R+R\exp(-256)]<10^{-39}.
\]
The endpoint midpoint weights agree relatively within \(10^{-48}\).
Thus \(.003\sqrt{2/\pi}\) would be at most .0013, impossible.
This gives the entire track, with slope below .004 in its
initial frame. The projection of its initial tangent onto the
launch normal is at most \(.08/.36+.003<.23\), since the
whole track remains in the same strip. All these tracks are
graphs also in the launch frame with slope below .26.

For each fixed launch tangent \(t\in[.8R,1.2R]\) there is a
crossing by the two pure sides. If there are several, there
are at least three since all are transverse and the signs
alternate. Use a disk of radius \(T=.3R\) centered at the
point \(t\) of the launch ray. This disk and its 1000-neighborhood
are binary by the winner fit. The three seeds are within
\(.04R\) of its center. Use the SC1 test this time on
\(|s|\le.8T\) in each initial frame. The endpoint strips are
inside the disk since \(.04R+.81T<T\). Distinct tracks
cannot approach within 4.2 on \(|s|\le.81T\), by the same
positive-crossing test and continuation in the common launch
projection back to \(t\). Each contributes at least
\(1.6T[.99\cdot2(\phi_1(0)-\phi_1(2))-.01]>.9T\),
where \(\phi_1\) is the scalar normal density. This contradicts
the fill. We have proved one graph in each strip on this whole
tangent interval.

## Interpolate the crossings and pin the interior

We improve the local slope twice using the same force transport.
At a graph point of launch tangent in \([.9R,1.1R]\), use
its actual tangent frame. The graph over the intrinsic tangent
interval \([-.05R,.05R]\) has slope below .006 by the track
estimate. All points within \(.01R\) of the graph for
\(|s|\le .02R\) have the indicated binary sides by uniqueness
in the launch frame. Extend by constants. Apply
[AF5, AF17, AF23 and AF24](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
with \(L=.02R\) and forcing errors below \(10^{-80}\)
using physical center norm below one and binary depth \(.01R\).
On \(|s|\le3H\) the coefficient in AF23 is bounded by
\[
 A_1=.006/(1+.02R-3H)+3\cdot10^{-80}/.39<3\cdot10^{-36}.
\]
As in the short cut proof, the slope vanishes at zero and
is bounded by \(46A_1(1+|s|/2)\). The mismatch area in
\(B_{3H}\) from the tangent halfplane is below \(230A_1H^3\).
Thus the original RF2 error is below \(2\cdot10^{-25}\).
RF1 between any two such points on the same graph gives normal
variation below \(10^{-23}\), since the intervening graph has
length below \(.36R\) and the side paths above still apply.

Repeat in the actual frames on \([.97R,1.03R]\) with
\(L=.005R\), binary depth \(.002R\), and slope \(10^{-22}\)
on twice that tangent interval. Now
\[
 A_2=10^{-22}/(1+.005R-3H)+3\cdot10^{-80}/.39<2\cdot10^{-55}.
\]
Every such graph lies within \(10^{-42}\) of its own tangent
for \(|s|\le3H\), by \(46A_2(|s|+s^2/4)\). These estimates
are relative to the tangent at the center of each chart.

### Force and moment at one common circle

Choose a radius \(\rho\in[R,1.001R]\) at which AF9–AF10 hold,
with pivot \(o\). The three intersections \(X_i\) are unique
and transverse since the derivative of radius on each launch
graph is above .9 near that circle. Write \(\tau_i\) for the
actual outward unit tangents. Use arcs of length 400 centered
at the crossings. In AF12 take \(d=128,\ D=150,\ \nu=.8\),
and strip half-width \(10^{-42}\). Indeed the radial component
of the tangent is above .9, the arc normal-coordinate derivative
changes by at most \(400/R\), and the \(d\)-neighborhood lies
in the chart just estimated. The other arcs have single-phase
depth at least 100. To see the latter, any interface point
within 100 of the circle is on one of the three graphs.
In a given strip the distance along the graph to its crossing
is at most \(100\sqrt{1+.26^2}/.9<116\) by radial monotonicity.
More precisely, if a circle point is within 100 of the graph,
its tangent-coordinate distance **along the actual tangent**
from the crossing is at most 216. Within this chart its
distance from the tangent line is at most \(100+10^{-42}\).
It is within 216 of the crossing, so the shorter circular
arc to the crossing has length below 217. Along this arc
the normal-coordinate derivative exceeds .8, forcing the
arc length below 126.

Use the unnormalized midpoint weight \(W\) in AF9, and put
\(A_0=\sqrt{2/\pi}W(o)>.1\). With \(J\) denoting positive
quarter turn, the force and corrected torque of each arc satisfy
\[
 |F_i-A_0\tau_i|<10^{-39},\qquad
 |M_i-JX_i\cdot F_i|<10^{-38},\qquad
 |\textstyle\sum_i F_i|+|\textstyle\sum_i M_i|/R<10^{-42}.
\]
Indeed \(W_{\max},\gamma_{\max}\le1,\ \sup|\nabla W|\le e\)
and \(|W(X_i)-W(o)|\le2eR\). In AF8–AF10 use
\(\Xi_\rho\le40\rho\) from JD4 and \(|\beta|\le100e\).
The source, boundary pressure and tail sum after dividing
the torque by \(R\) is at most
\(10^4 eR+10^8 R\exp(-5000)\).
The arc estimates use the unmollified stress throughout,
with AF12 applied to the tangent line itself.

Consequently
\[
 |\textstyle\sum_i\tau_i|<10^{-37},\qquad
 |\textstyle\sum_i JX_i\cdot\tau_i|<10^{-37}R.
\]
There are regular tripod directions \(v_i\) within \(10^{-36}\)
of the respective tangents by the unit-vector estimate after AF11,
using the order supplied by the strips. Rotate them together
through angle \(\psi\) so that
\(\sum_i JX_i\cdot v_i^\psi=0\). At zero the sum is below
\(4\cdot10^{-36}R\) in modulus and its derivative is
\(\sum_i X_i\cdot v_i^\psi>2R\) for \(|\psi|\le.01\).
Thus \(|\psi|<3\cdot10^{-36}\). Put \(n_i=Jv_i^\psi\).
The three equations \(n_i\cdot v=n_i\cdot X_i\) are consistent,
with
\[
 v=\tfrac23\sum_i(n_i\cdot X_i)n_i .
\]
This is the interpolation identity MG3 in the frame selected
by the tangents. Since the initial tangents have transverse
projection below .23 and the strip heights are at most \(.04R\),
\(|n_i\cdot X_i|<.28R\), hence \(|v|<.56R\).
Each crossing is on the outgoing ray since \(X_i\cdot v_i^\psi>.9R\).
The tripod \(Y\) at \(v\) with these directions passes through
the same points, with the same labels on the two sides.

### Mixed interaction and a local fit at every possible tie

Let \(D=\{A\ne Y\}\) in these coordinates. In the shell
\(\big||x|-\rho\big|\le100\), each graph and its corresponding
ray meet every concentric circle once. Both intersections stay
within 120 of \(X_i\) by radial monotonicity, also for the
fitted line since its radial derivative exceeds .89 there.
In the local tangent chart the displacement between the line
and graph is less than \(10^{-32}\), by the common crossing,
the direction error \(4\cdot10^{-36}\) and the strip estimate.
On the circle the normal coordinate changes at speed above .8
between these points. The mismatch length on each circle is
therefore at most \(3\cdot10^{-31}\), since the three outgoing
rays have the same cyclic order and incident labels.
Thus the mixed interaction of [AG1](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md)
satisfies
\[
 I=\int_{|x|\le\rho<|y|}G(x-y)1_D(x)1_D(y)\,dx\,dy
 \le (6\cdot10^{-29})^2+\pi\rho^2\exp(-5000)<10^{-56}.
\]
The tail covers pairs with at least one endpoint outside the shell.

Take the profile equal to \(A\) in the circle and \(Y\) outside.
Write \(m\) for its total changed area relative to \(Y\),
\(\mathcal J\) for its Euclidean ordered relative cut, and
\(\mathcal J_W\) for the cut with midpoint weight normalized
at \(v\). The support lies inside \(B_Q(v)\), \(Q=2R\).
The physical position of \(v\) has norm below .02. Therefore
in [WP2](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)
we have \(|\nu|\le .03e,\ \eta\le e^2\),
\((|\nu|+\eta Q)Q^2<10^{-13}\) and
\(|\nu|Q+\eta Q^2<1/4\). The full midpoint weight ratio
is below two. Replacing the actual interior by \(Y\), the
weighted AG1 identity bounds the gain below by
\(\mathcal J_W-8I\). By [FA1](THREE_CELL_WORST_RATIO_ARMS.md)
it is at most \(101e m\) in the same normalization, since
the mass error is bounded by the changed mass, the marginal
ratio is below 1.01 and the cut unit is \(e^2\) times the
midpoint density. Hence WP2 gives
\[
 \mathcal J\le420e m+32I,\qquad
 \sqrt{\mathcal J}\le420\cdot3000 eQ^{3/2}+\sqrt{32I},
\]
using [QJ6](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md).
By [MQ2](THREE_CELL_NEAR_ONE_LOCAL_MESOSCOPIC_DEFECT.md)
the area mismatch on **any** radius-five disk inside the circle
is bounded by
\[
 20000\sqrt Q\sqrt{\mathcal J}<1/2000 .                       \tag{3}
\]
The translated observation disk in MQ2 is essential here.

For any adjusted triple in \(B_5\) its radius-five noise disk
is inside the circle by MT2. Apply the
[two-row score test](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#a-quantitative-rank-two-check-for-a-fitted-tripod)
with the **same** \(Y\) at every tie. The mean shift in recentered
noise coordinates is at most \(3e\), the deviation is
\(\sqrt{1-e^2/4}\) and differentiation adds a factor \(r\).
The score and gradient perturbations from these substitutions
are below \(100e\) by integrating the first two Gaussian
derivatives and the scale derivative of the gradient. For
example the latter has \(L^1\) norm bounded by
\(2\mathbb E[|Z|(3+|Z|^2)]<20\) at these deviations.
Together with the prices, (3) and the radius-five tails, the
score errors are below \(10^{-4}\) per label and the contrast
gradient errors below \(10^{-2}\) per row. Every tie is within
\(1/20\) of the same model apex. Each two-row derivative is
within \(\sqrt2(.05+.01)\) in operator norm of the **same**
vertex matrix with smallest singular value \(3/(4\sqrt\pi)\).
They are invertible with common orientation and smallest singular
value above \(1/3\). Homotoping on the .01 circle as in MT2
gives degree of absolute value one. All zeros in \(B_5\) are
inside that circle by MT2 and the bound on their position there.
They are isolated and finite by compactness, hence there is
exactly one. Rescaling the derivative proves RJ1.

## Consequence for the unrestricted interval

Suppose \(10^{-140}<e\le10^{-115}\) and in addition
\(S'_r(A)\le S'_r(T)\). We verify the inputs to the
[whole-arm comparison WR2–WR9](THREE_CELL_WORST_RATIO_EXCLUSION.md)
without the doubled-angle hypothesis. Use \(a=2\cdot10^{-27}\).
MT2 gives every winner depth below \(a\) through radius 6.2,
and the junction position satisfies \(P=|p|<2a\).
For \(6.2\le |x|\le13\) every winning depth is below .01.
Otherwise the radius-\(10^{-7}\) winner test of MT1 with
density above \(10^{-39}\) gives
\(L(A)\ge .009\cdot10^{-39}\cdot10^{-14}/20>2\cdot10^{-79}\).
Thus the inequalities of FA4 hold up to 13. The least linear
label cannot win on the annulus from 5 to 13.

We have \(d(A,T)<2\cdot10^{-39}\), so
\(\lambda=\sqrt d+e<5\cdot10^{-20}\).
Use [CF3–CF4](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
with cutoff 80 and multiplier and Lipschitz bounds
\(4\cdot10^5,2\cdot10^7\). The normalized variation error
per repair field is at most
\[
  8\cdot10^7\lambda^2+1100(4\cdot10^5)\lambda+
        819200\exp(-800)<3\cdot10^{-11}.
\]
The volume inverse norm \(2\cdot10^5\) gives
\(\operatorname{osc}\beta<10^{-4}\sigma\).
Consequently the radius-1.01 seeds at radii 6 to 6.1 and the
foreign-label removal beyond 13 in WR apply verbatim, using
the same \(1/5\) aperture. There are no further genuine triples.
The germs at the regular junction continue to infinity by G20,
with all other components allowed in WR.

For precision, WR2 uses only the derivative inequality. The
FA6 estimate there uses \(P<2a\) and the two winning labels
at one arclength between .5 and .9, supplied by the new depth
bound. Thus WR3 gives
\[
 U_{\rm WR}\le (4+6000/.025)a^2<10^{-47}.
\]
In WR4–WR9 the remaining uses of entry are the direction error
at arclength .5, bounded by \(40a\) by the same geometry, the
small angle bound \(200a\), and the centroid Taylor error
\(\sqrt d+100a+P<10^{-15}\). All other estimates use
\(U_{\rm WR}\le10^{-47}\), the tagged arms and the noise
upper bound \(\theta<10^{-90}\). In particular (WR9) bounds
\(.05G+H+E\) by \(3\cdot10^{-5}U_{\rm WR}\), while the final
same-arm comparison bounds it below by \(U_{\rm WR}/10001\).
Thus \(U_{\rm WR}=0\) and the maximizer is the regular tripod.

Finally a value or equality failure in the added interval
would by [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)
and MT3 give a rightmost failure with a nonsimplex maximizer
satisfying precisely this derivative inequality.
[Heilman and Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces that maximizer to a plane. This proves RJ2.

Run the [rational guard checks](check_three_cell_one_regular_junction.py)
with Python 3 and assertions enabled. These test constants in
the argument, with the cited analytic results as inputs.
RJ1 gives no angle equality at a general junction. RJ2 leaves
the intermediate correlation interval open.
