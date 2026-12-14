# Fixed-radius pinning for arbitrary compact changes of a tripod

Let \(T\) be the regular centered planar tripod. For **any** ordinary
partition \(A\) equal to \(T\) outside the physical disk of radius \(4\cdot10^{-5}\),
\(S_r(A)<S_r(T)\) for every \(r\in[.892,1)\) unless \(A=T\)
almost everywhere. There are no balance, stationarity, separation or interface hypotheses.
For balanced partitions the exterior tripod and the disk may also
be translated together, with no restriction on the translation.
We prove the square-weight comparison [FP4](THREE_CELL_EXACT_PRODUCT_CORE_PINNING.md)
for all six transfer types together. The key is to subtract a sum of
three tangential weights that agrees with the radial weight to first
order on every pair line. Only the remainder needs the minimum of
two endpoint weights.

## Unit kernel comparison

Work first in unit kernel coordinates. Let \(D=\{A\ne T\}\subset B_Q\),
\(Q\ge1\), \(d=1_A-1_T\), \(G\) the standard planar Gaussian density,
\(W(z)=\exp(-\eta |z|^2)\), \(w=\sqrt W\) and
\(\epsilon=\eta Q^2\le10^{-9}\), \(\eta\ge0\).
Use \(\mathcal L,\mathcal Q\) from FP1 at \(b=1\),
\(J=2\mathcal L(d)-\mathcal Q(d)\) and write \(J_V\) for the ordered
cut difference with midpoint factor \(V((x+y)/2)\). On the transfer
\(i\to j\) at \(x\), let \(a_x\) be the distance to the full
reference pair line and \(H=\int_D a_x\,dx\). By reflection,
Gaussian differentiation and [RC3](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md),
\[
  0\le \mathcal L(Wd)\le\mathcal L(d)\le H
                         \le 1.2\cdot10^7 Q^2 J .
\]
In particular \(J>0\) for nonnull \(D\). We will show
\[
 J_W\ge .35 J,\qquad
 2\mathcal L(Wd)-\mathcal Q(wd)\ge .2 J
        \ge \frac{1.6\cdot10^{-8}}{Q^2}\mathcal L(Wd).       \tag{1}
\]

### Matching the three lines

On \([-Q,Q]\) set
\[
 p(s)=\frac13+\sum_{n\ge1}
       \frac{(-\eta s^2)^n}{n!(1+2\cdot4^{-n})}.
\]
Beyond \(Q\) interpolate its derivative linearly to zero at \(2Q\),
then keep the function constant, extending evenly on the left.
The first term of \(p''\) is \(-4\eta/3\), and the rest has
absolute value at most
\(\eta[(2+4\epsilon)\exp(\epsilon)-2]\). Thus \(p\) decreases
weakly for \(s>0\), its derivative is \(1.34\eta\)-Lipschitz and
\(\inf p\ge1/3-1.34\epsilon\) by integrating on both intervals.
For the three outgoing unit rays \(\tau_k\), put
\[
 A_0(z)=\sum_k p(\tau_k\cdot z),\qquad V=W-A_0.
\]
Along each line, \(p(s)+2p(s/2)=\exp(-\eta s^2)\) for
\(|s|\le Q\). Both functions are invariant under the pair reflections,
so the normal derivatives also agree. By
\(\sum_k\tau_k\tau_k^t=3I/2\) and \(\|\nabla^2W\|\le2\eta\),
\(\nabla V\) is globally Lipschitz with constant \(M=4.1\eta\).
Projecting onto the transfer line gives
\[
        |\nabla V(x)|\le M a_x,\qquad |V(x)|\le M a_x^2/2.      \tag{2}
\]
These estimates hold anywhere in the disk for any chosen pair.
The tangential calibration [EP3](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md)
gives \(J_{A_0}\ge (1-4.02\epsilon-1.1\cdot10^8(1.34)\epsilon)J\).

### Charging the remainder

First,
\[
           \iint_{D^2}|x-y|^2G(x-y)\,dx\,dy\le10.5H.          \tag{3}
\]
Indeed \(|z|^2G(z)\le3G_{\sqrt2}(z)\) by \(8/\exp(1)<3\).
The positive semidefinite convolution by \(G_{\sqrt2}\) bounds the
form of a sum of six indicators by six times the sum of their
self-forms. For each transfer in its own pair coordinates, with
normal fiber lengths \(l(s)\), the normal density is at most
\(1/(2\sqrt\pi)\) and tangential convolution contracts \(L^2\).
The self-form is at most \(\int l^2/(2\sqrt\pi)\). Each fiber lies
on one side of the line, so its first absolute moment is at least
\(l^2/2\). This proves (3).

Use \(V(x)\) in the linear term and \(\min(V(x),V(y))\) in the
quadratic term. The resulting comparison is at least
\(-MQ^2J/2\). Indeed, adding \(MQ^2/2\) makes the endpoint weight
nonnegative on \(D\), which suffices to integrate the nonnegative
unweighted cut differences for changes restricted to its superlevel
sets as in [EP2](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md).
At the endpoint \(x\) attaining the smaller value, (2) bounds the
quadratic weight error by
\(M(a_x|x-y|/2+|x-y|^2/8)\).
Use \(|d(x)\cdot d(y)|\le2\), sum over both possible minimizing
endpoints for the first term and use (3) for the second. The cost
is at most \(M(2\cdot1.3+10.5/4)H\), since a standard planar normal
\(Z\) has \(\mathbb E|Z|<1.3\).

For the linear term set \(C=1_{T_i}-1_{T_j}\) and
\[
 R(x)=\int G(y-x)[V((x+y)/2)-V(x)]C(y)\,dy .
\]
For \(a_x\ge1\) direct Taylor estimation gives
\(|R(x)|\le M(1.3a_x/2+2/8)\). Otherwise \(R\) vanishes at the
projection by reflection. Differentiate along the segment from
there to \(x\), keeping \(y\) fixed. With \(t=|Z|\), the kernel
derivative and then the bracket derivative cost at most
\[
 M\mathbb E[t(t/2+t^2/8)+1/2+t/4]<2.4M
\]
by (2) along the segment and \(\mathbb E t^3=3\mathbb E t\).
Thus the cost including the factor two is at most \(4.8MH\).
Adding these bounds to the calibration proves the first inequality
of (1), with loss at most
\[
 [4.02+1.1\cdot10^8(1.34)+4.1/2+
    4.1(2.6+10.5/4+4.8)1.2\cdot10^7]\epsilon < .65
\]
at the upper endpoint.

### Returning to products

The product \(w(x)w(y)\) equals
\(W((x+y)/2)\exp(-\eta|x-y|^2/4)\). By (3) the quadratic cost of
this replacement is at most \(5.25\eta H\).
For \(F=G*C\) and \(k=1+\eta/2\), completing the square gives
\[
  \int G(y-x)W((x+y)/2)C(y)\,dy
           =k^{-1}\exp(-\eta|x|^2/k) F(x/\sqrt k).
\]
The scalar factor differs from \(W(x)\) by at most
\((1+\epsilon)\eta/2\). The dilation costs at most
\(9a_x\log(k)/2\). Indeed \(x\cdot\nabla F=-\Delta F\) by
differentiating \(G_{\sqrt t}*C(x)=F(x/\sqrt t)\) at \(t=1\)
using the heat equation. The Laplacian vanishes on the pair
line and its gradient is bounded by
\(\mathbb E[|Z|(|Z|^2+4)]<9\).
Integrate along the radial segment in logarithmic scale.
Since \(|F(x)|\le a_x\), the total linear cost is at most
\(6\eta H\). Now \(.35-(5.25+6)1.2\cdot10^7\,10^{-9}>.2\),
proving (1).

## Physical radii and approximate agreement

In FP1 put \(x=bX\), so the new exponent is \(q=(1-r)/r\).
Apply (1) with \(Q=\max(1,R/(eb))\) for physical radius \(R\).
Both forms acquire the same factor \(b^2\). In the original
coordinates FP4 holds with \(c=1.6\cdot10^{-8}\) for any
support radius \(Q_0\ge1\) satisfying \(q\max(1,Q_0/b)^2\le10^{-9}\),
since \(b\ge1\). For \(r\ge1/(1+10^{-9})\) and \(R=4\cdot10^{-5}\),
\[
 qQ^2=\max(q,R^2/(1+r))\le10^{-9},\qquad
                (2-2r^3)Q^2\le6qQ^2.
\]
Thus FP3 gives strict loss on every nonnull change.

For the remaining correlations write \(u=R/(eb)\) with the
same \(R=4\cdot10^{-5}\), so \(q u^2=R^2/(1+r)<10^{-9}\).
Now \(u<1\). There is a cheaper estimate at this scale,
\[
                           H\le3000J .                        \tag{3a}
\]
Use the [QJ1 exterior fibers](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#explicit-tripod-coercivity-with-a-fixed-exterior)
with \(|s|\le1\) and \(1<t<1.3\) along one reference pair
ray and normal coordinate \(v\). The unchanged outer labels on
\(t\) are the two halflines at zero. The sorted outer thresholds
on \(s\) are \(a=c-h,b_*=c+h\), \(h\ge0\), both in
\([-\sqrt3,\sqrt3]\) by mass matching. The centering slack
before the tangential factor is at least \(2\phi(\sqrt3)c^2\)
by the QJ1 second difference. Here \(\phi\) is the standard
one-dimensional density.

Write \(f\) for the actual right indicator on \(s\) and
\(f_*=1_{\{v>b_*\}}\). Its sorting slack against the exterior
fiber before the tangential factor is exactly
\[
  \int (f-f_*)(v)[(1-2\Phi(v))-(1-2\Phi(b_*))]\,dv
       \ge 2\phi(\sqrt3)\int |f-f_*|(v)|v-b_*|\,dv .
\]
This follows by integrating the binary disagreement against the
unchanged halfline and subtracting a constant by mass matching.
The mismatch is supported in the same threshold interval.
Consequently the integral of \((-v)_+ f\) is at most
\((-b_*)_+^2/2\) plus the last integral without its coefficient,
by subtracting \((-b_*)_+\) from the test on \(f-f_*\).
Reflect for the left label, using \(a_+^2+(-b_*)_+^2\le c^2\).
These two moments dominate the transfers between this pair.
Keep the two sorting slacks and the centering slack in the
nonnegative decomposition of QJ1, taking both orders to cancel
the cut factor one half. The tangential integral is at least
\(.3\phi(2.3)\). Thus the three pairs cost at most
\(3J/[.3\phi(2.3)2\phi(\sqrt3)]<3000J\).

For \(q\le10^{-5}\) the linear term in FP3 retains a fraction
at least \(r^3\exp(-qu^2)\ge1-4q\) of the linear term in \(J\).
In the quadratic term \(|w(x)w(y)-1|\le q\) on the support.
The proof of (3) with kernel \(G\) itself gives
\(\iint_{D^2} G(x-y)\le12H/\sqrt{2\pi}<5H\).
Thus FP3 is at least \(J-18qH\ge .46J\).

For \(q>10^{-5}\) the scaled support radius \(u\)
is below .14 and \(qu^2<10^{-9}\).
At zero the derivative of \(F\) normal to the pair line into
sector \(i\) is \(3/(2\sqrt{2\pi})\), by integration over the
two sectors. Its Hessian has norm at most \(\sqrt2\) by the
second derivative of the Gaussian in a unit direction and
Cauchy–Schwarz. Hence \(F(x)\ge .39a_x\) on the transfer by
integrating from its projection. For each of the six transfer areas
\(m_j\), \(m_j^2\le4u H_j\) by the fiber estimate in (3), with
\(H_j\) its contribution to \(H\). The positive parts of the
pairwise inner products of the six transfer vectors have row
sum four. Using \(G\le1/(2\pi)\), \(w\le1\) and
\(2m_i m_j\le m_i^2+m_j^2\) therefore gives
\[
 \mathcal Q(wd)\le \frac{8u}{\pi}H
     < 2(.892)^3(.39)(.99)H\le 2r^3\mathcal L(w^2d)
\]
for a nonnull change. Here \(w\) uses exponent \(q\).
This proves the assertion over the whole interval.

There is also a quantitative test for an imperfect exterior.
In the range \(q\le10^{-9}\) use scaled coordinates and split \(d\)
into \(d_c,d_o\) inside and outside the disk. In units of FP1
after removing \(b^2\), the deficit is at least
\[
 .12J(d_c)+2r^3\mathcal L(w^2d_o)-\mathcal Q(wd_o)
       -2\langle wd_c,G*(wd_o)\rangle .                       \tag{4}
\]
Indeed \(6qH_c\le .072J(d_c)\) by RC3. In particular a competitive
partition with nonnull core and nonnegative exterior FP3 term
requires a strictly positive cross interaction at least
\(.06J(d_c)\) before doubling. No claim is made that the exterior
term has this sign for arbitrary maximizers.

## Translated comparison with a seam

In the unit **midpoint** coordinates of (1) take
\(W_\nu(z)=W(z)\exp(-\nu\cdot z)\), \(|\nu|\le .1\sqrt\eta\).
Then
\[
          J_{W_\nu}\ge .34J-16|\nu||D| .                     \tag{5}
\]
For \(P=W_\nu-W\), differentiate in the drift parameter from
zero to \(\nu\). With \(t=\sqrt\eta|z|\) this bounds the gradient by
\[
 |\nu|(1+2t^2+.1t)\exp(-t^2+.1t)\le4|\nu|,
\]
using \(.1t\le t^2/2+.005\) and
\(.1t\le .1(1+t^2)\). Also \(P(0)=0\), so shifting by
\(4|\nu|Q\) suffices on \(D\). Apply the general estimate EP2
with this shift. The case \(\eta=0\) is immediate.
If a splice gives an upper bound \(J_{W_\nu}\le a|D|+I\)
with \(a,I\ge0\), [QJ6](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)
and the quadratic formula give
\[
 \sqrt J\le 9000(a+16|\nu|)Q^{3/2}+2\sqrt I.                  \tag{6}
\]
By [local rigidity](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md)
and its [off-center version](THREE_CELL_NEAR_ONE_ORIENTED_LOCAL_CHART.md),
the right side times \(1460 M^2\) controls the disagreement area
on any radius-\(M\) disk, \(M\ge1\), with a translated copy of
the original oriented tripod. The translation can vary with the disk.
In particular the seam cost in this local test is independent of \(Q\).

The [binary taper obstruction](THREE_CELL_BINARY_PRODUCT_PINNING.md)
concerns fractional changes. Here the fiber first moment in (3)
and the layer comparisons use actual changes of labels. The
absolute difference of the two weights in FP4 still has a
first-order term. Estimate (2) pays for it after subtracting the
three tangential contributions. The estimates leave the exterior
and the linear drift or volume price in (6) to be controlled.
## The exterior tripod may also be translated

Let \(A\) be balanced and agree with \(T+p\) off \(B_R(p)\),
\(R=4\cdot10^{-5}\), with **any** \(p\in\mathbb R^2\).
Then throughout \([.892,1)\) the same strict comparison holds
unless \(p=0\) and \(A=T\) almost everywhere. Here balance
itself controls the price of moving the vertex.

Use noise coordinates \(x=(X-p)/e\), \(Q_*=R/e,\ m=|D|\),
\(a^2=(1+r)/2,\ \eta=e^2/(2a^2),\ \nu=ep/a^2\), with \(J,H\)
computed for the recentered partition. Choose the sector containing
\(p\). Translating it by \(p\) tightens both defining linear
inequalities, one by at least \(\sqrt3|p|/2\). The two inward
normal coordinates of a standard Gaussian have correlation \(1/2\).
Thus the mass lost is at least
\(\phi(1)\sqrt3\min(1,|p|)/4>.1\min(1,|p|)\) for \(p\ne0\),
by taking the strip in the first coordinate up to the smaller of
one and the tightening, with the other coordinate nonnegative.
By balance the loss is at most \(e^2 m/(2\pi)\le R^2/2\). Hence
\[
 |p|\le1.6 e^2 m,\qquad |\nu|\le1.1e|p|\le .1\sqrt\eta .
\]

Write \(N=1-S_r\). In the Gaussian midpoint law with variance
\(a^2\), conditional on disagreement of the centered tripod,
the midpoint has mean zero by rotation. Translating both ends
by \(p\) and applying Jensen gives
\(N(T+p)\ge \exp(-|p|^2/(2a^2))N(T)\).
Since \(N(T)\le e\) by the three supporting line crossing
probabilities \(3\arccos(r)/\pi\le e\) on this band,
the possible gain is at most \(e|p|^2\).
The exact remaining cut difference in the
[translated midpoint normalization](THREE_CELL_NEAR_ONE_PRICED_MOVING_POSE_PINNING.md#relative-compact-comparison-with-these-prices)
is \(e^2\phi_a^{(2)}(p)J_{W_\nu}\), with \(\phi_a^{(2)}(p)>.15\).
Use the drift proof of (5), shifting only on \(B_{Q_*}\).
After dividing by this cut unit the total deficit is at least
\[
 J_W-4|\nu|Q_*J-16|\nu|m-\frac{|p|^2}{.15 e}
                    \ge J_W-.001J-50e^3m^2.                  \tag{6a}
\]
This drift estimate uses no lower bound on \(Q_*\).

* If \(\eta\le10^{-9}\), use \(Q=\max(1,Q_*)\) in (1).
  By QJ6, \(50e^3m^2\le4\cdot10^8\max(e,R)^3J<.001J\).
* For \(10^{-9}<\eta\le10^{-5}\) we have \(Q_*<1\). On a
  transfer the midpoint linear score in the completed square
  above is at least \((1-3\eta)F(x)\) by FP2, since
  \(k^{-3}\exp(-\eta Q_*^2/k)\ge1-3\eta\).
  The quadratic weight costs at most \(10\eta H\) as in (3a).
  Thus \(J_W\ge J-16\eta H\ge .52J\). By the six fiber estimates
  \(m^2\le24Q_*H\), so \(50e^3m^2\le1200e^2RH<.004J\).
* For \(\eta>10^{-5}\), \(Q_*<.01,\ k<1.06\). At \(x/\sqrt k\)
  the unit contrast is at least \(.39a_x/\sqrt k\) on a transfer.
  The midpoint linear term including the factor two therefore
  exceeds \(.68H\) if \(H>0\). The quadratic term costs at most
  \(8Q_*H/\pi\) by the same row sums used above. Finally \(J\le2H\)
  and \(50e^3m^2\le1200e^2RH<.011H\).

In all cases (6a) is strictly positive on a nonnull compact change.
If the change is null, the mass estimate forces \(p=0\).

## Unrestricted application near one

For \(0<e=\sqrt{2(1-r)}\le10^{-49}\), every balanced planar
maximizer has one regular adjusted triple in \(B_5\), and the
mixing set \(G=\{\min_i T_r1_{A_i}>1/3000\}\) there lies within
\(10e\) of it. In some regular frame the linear regret is at
most \(5\cdot10^5e\). Consequently in all dimensions at least
two the balanced three-cell maximizer is uniquely the simplex
cylinder up to orthogonal maps, permutations and null sets for
\[
                        1-10^{-98}/2\le r<1.                   \tag{7}
\]
The following proof extends [BNE1–BNE3](THREE_CELL_BINARY_NORMAL_ENERGY.md).
Use that result for \(e\le10^{-53}\) for the value statement
and hence also the geometric and regret statements for the
simplex. For \(10^{-53}<e\le10^{-49}\) we give the changes
to that proof, retaining its notation. None of the estimates
use a second angle.

### Packing around the midpoint of two mixing points

Keep \(R=10^{19}, K=305, U=.08R\), and set
\(a=10^{17}e,\ b=2\cdot10^{-22}\) for the spacing argument.
In the separation row take
\(\delta_0=1/(2\cdot10^{17}),\lambda=3.3\cdot10^{-13}\).
Keep the junction row as written. The BNE winner area test
with coefficient .26 holds through physical radius \(6\cdot10^{-6}\)
for centers in \(B_{101}\) and radii at least \(16000e\).
Indeed the midpoint and marginal log corrections in
[SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md) are bounded by .0007
on the lower test and by \(.0007+.0001|z|\) above. This keeps
the factors .999 and 1.001, and the subtraction uses the new
upper radius. In the two-circle construction the flattening
cost is bounded by \((101\pi+67\cdot101)K^2\max(2b,2Re)\)
for separation and by the same coefficient times \(2Re\)
for the junction. The trace surcharge remains below .045,
the incidence cost below \(\lambda\), and the halfspace
test \(4(30800)K(200\lambda)<(.26m)^2\) holds in both rows.
The mean shifts in BNE (1) are below .037 and .0035 respectively.
BNE (2)–(3) with the new \(j=200\lambda\) still give the
two fits. This excludes separations in \([a,b]\).

Use \(Y,y,W\) of BNE (4), so that
\(y\le700e+400aW\), and the tilt of the rounding and the
linear regret of the maximizer are each bounded by \(257Y\).
At a deletion at scale \(d<10^{-6}\) let the actual distance
to the retained center be \(s\in[d,2d)\). Take six disks of
radius \(.42s\) at the witnesses within \(6e\) of these two
centers. They fit in the **one disk of radius \(.921s\)
about the midpoint**. Its expected mismatch area is at most
\(6es\) by [MT (2)](THREE_CELL_NEAR_ONE_MULTISCALE_TILT.md)
as extended in BNE. With probability at least .99 the total
mismatch is at most \(600es\), so each witness retains area
above \(.045s^2\) of its own label. In every frame a score
difference projects by at least \(\sqrt3/2\) on the unit
displacement. Since \(.84s+12e<\sqrt3s/2\), the two
oppositely ordered groups give reversed pairs. Counting both
orders in the [tilt disk bound](THREE_CELL_TILT_INVERSION_COMPARISON.md)
gives ordinary tilt at least \(.045^2s/.921^3\) in that disk.

The midpoint disk is within \(1.421s\) of its deleted center.
At a fixed scale at most 46 such disks cover one point by
packing the disjoint radius-\(d/2\) disks there, since
\((1+4(1.421))^2<46\). The density on each disk exceeds .99
times that at the deleted center. Summing and taking expectations
as in MT1, then summing the geometric series over scales, costs
at most
\[
 \frac{2(46)(257)(.921)^3}{.99^2(.045)^2}\frac yb
                       <10^7 y/b .
\]
The final survivors except at most one cost \(2\cdot10^{26}y\)
as in BNE. Hence \(W_{\rm bad}\le1.05\cdot10^7 y/b\), with
\(400a(1.05\cdot10^7)/b\le .21\). Substituting
\(W\le.16+W_{\rm bad}\) gives \(y<90a,\ W_{\rm bad}<.061\).
In an outcome with \(Y\le100a\), \(L(A)\le25700a\).
A winning depth .001 through radius 6.2 would now cost at least
\(.0009\cdot10^{-10}(.26)(3\cdot10^{-7})^2\) by the area test.
Thus the same degree argument on the .01 circle gives an adjusted
triple \(p\), and the same two-center contradiction gives
\(G\cap B_5\subset B_a(p)\).

### Matching and fitting without a common fitted apex

The binary estimate BNE (6) and its short-track proof are
unchanged. The midpoint ratios on \(B_{2U}\) are within .001
of one, \(2Ue<10^{-7}\), the exterior tail is bounded by the
same \(100(U+1)^2\exp(-U^2/16)\) per point, and the pressure
span is at most \(200e\). Thus the junction row gives the
three launch crossings as in BNE with the following updated
transport bounds.

* RF1 costs at most \(10^6[2(eR+100(eR)^2)+100eR+
  R\exp(-256)]<1.1\cdot10^{-22}\). The endpoint density
  difference is below \(10^{-28}\) in relative units.
  The .0043 test and the strip count still apply.
* The [AF5 and AF24](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
  forcing bounds are below \(10^{-50}\) since each physical
  center has norm below .02, the collar height is at most
  \(2R\), and the binary depth is at least \(.001R\).
  Keep the first three BNE tangent rows. In row four allow
  normal change \(3\cdot10^{-22}\). In row five take slope
  \(6\cdot10^{-22}\), \(A=7\cdot10^{-38}\). Indeed each
  transport uses twice the RF2 error \(100(230)AH^3+10^{-40}\)
  plus the preceding RF1 and density errors, with \(H=128\).
  The last strip has half-width below \(2\cdot10^{-31}\).
* In BNE's matching notation the AF12 force and local moment
  errors are below \(10^{-29}\) and \(2\cdot10^{-29}\).
  The summed force plus summed moment divided by \(R\) costs
  at most \(10^4 eR+10^8 R\exp(-5000)<2\cdot10^{-26}\).
  Dividing by \(A_0>.1\) bounds each tangent sum and normalized
  tangent moment by \(1.2\cdot10^{-24}\). Regularization and
  rotation cost \(4\cdot10^{-24}\) and \(7\cdot10^{-24}\)
  respectively. Therefore the matching tripod has direction
  errors below \(1.5\cdot10^{-23}\), with the same vertex
  and transversality bounds as before. Each shell circle has
  mismatch length below \(10^{-20}\), so
  \(I\le(3\cdot10^{-18})^2+\pi\rho^2\exp(-5000)<10^{-34}\).

Splice to this tripod outside the circle. As in
[RJ1](THREE_CELL_ONE_REGULAR_JUNCTION.md) the cut in midpoint
units at its physical vertex of norm below .02 is at most
\(101e|D|+8I\) by FA1 and AG1. We have \(Q=2R\),
\(\eta=e^2/(1+r),\ |\nu|\le .03e\). Apply (6) above on
every radius-12 noise disk about the cluster. Each disk is
inside the splice circle since \(a/e=.01R\) and its center
is within \(.047R+.01R\) of the circle center. The area
error on each disk against its own translated model is at most
\[
 1460(12)^2\left[9000(101+16(.03))eQ^{3/2}
                              +2\sqrt{8I}\right]<2\cdot10^{-9}.
\]
Thus at every point with radius-five disk inside this observation
disk the adjusted score errors are below \(10^{-4}\) per label
and the contrast gradient errors below .01 by the RJ1 Gaussian
transfer. At each triple the [rank test](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#a-quantitative-rank-two-check-for-a-fitted-tripod)
gives smallest singular value above \(1/3\) in noise coordinates.
All these derivatives have the same orientation since translating
the labeled tripod leaves its vertex matrix unchanged. The degree
already obtained therefore gives exactly one triple.

For any mixing point in the cluster its local model gives all
three probabilities above \(1/3000-10^{-4}\). Thus its model
vertex lies within \(10/\sqrt3\) by the sector tails of JL1.
On the circle of radius .05 about this vertex all radius-five
tests still fit. The model score spread there exceeds
\(.05\sqrt3/400>2\cdot10^{-4}\) by the same pair margin as
in the rank test. The straight homotopy to the adjusted scores
has no zero on that circle. The model has a single regular zero
inside, so an actual triple lies inside as well. This must be
the unique one. Hence all mixing points are within \(10e\)
of it in physical units.

### Returning to stability

Restarting the covering at the triple as in BNE gives
\(y\le1340e+.21y\). Choose \(Y\le1800e\), giving
\(L(A)\le5\cdot10^5 e\le5\cdot10^{-44}\). In BNE3 take the
winner test radius \(6\cdot10^{-6}\) to exclude depth one
through 12 and .01 through 7.11. At \(p\) first exclude depth
\(10^{-7}\) by radius \(10^{-8}\), then for depth \(d\ge10^{-13}\)
the disk of radius \(d/10\) costs at least
\(.9(.1)(.26)d^3/100\). Thus \(|p|<2\cdot10^{-13}\).
In [UA2](THREE_CELL_UNIFORM_ARM_COMPARISON.md#a-translation-price-estimate)
use \(\sqrt{d(A,T)}+e<3\cdot10^{-11}\) and the same clip at 32.
The normalized disagreement moment is below \(5.3\cdot10^{-7}\),
so the price span is below \(10^{-6}h\) for \(h=\sqrt{1-r^2}\).
These are the hypotheses used for the proper arms and remote
repair in BNE3. If (7) failed, its rightmost failure argument
using AC6, planar dimension reduction, UA1 and OA2 would again
give a contradiction.

This leaves an unrestricted gap. In particular with these
spacing parameters even \(a<b\) requires \(e<2\cdot10^{-39}\).
The fixed-radius comparison removes the shrinking radius from
centered compact pinning alone. It supplies neither the initial
spacing nor an exterior estimate at general correlations.

## Replay

Run with python-flint and assertions enabled.

    python3 research/plurality-stability/check_three_cell_matched_tangential_weights.py

The checker evaluates the numerical margins in the comparisons,
packing, transport, local score test and continuation. The analytic
arguments above and their cited inputs remain necessary.
