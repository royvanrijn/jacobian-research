# Three sector anchors and a nearest-neighbor tilt bound

Write \(r\) for the correlation, \(e=\sqrt{2(1-r)}\),
\(h=\sqrt{1-r^2}\), and put
\[
             g=5\cdot10^{-10},\qquad a=42000,\qquad b=76000 .
\]
Use the standard Gaussian densities \(\phi,\rho\) on the line
and plane and \(f=\phi(0)\). We use ordinary measurable partitions
and the adjusted winner scores of [STT1](THREE_CELL_SEPARATED_TRIPLE_TIES.md).

* **SAH1.** For a compact change of a Euclidean tripod inside
  the radius-\(Q\) disk about its vertex, with unit ordered
  relative cut \(J\), \(Q\ge3000\), \(J\le .00025Q\), the
  changed area satisfies
  \[
                 m\le6.3Q^{3/2}\sqrt J+490QJ .                 \tag{1}
  \]
* **SAH2.** At every adjusted triple tie in \(B_9\) of a balanced
  planar three-cell maximizer for \(0<e\le g\), a comparison
  circle with radius \(H\in[a,b]\) in noise units admits a
  tripod with positive signed mixed integral below .181.
* **SAH3.** In this range the adjusted triple ties in \(B_9\)
  are regular and have mutual distances greater than \(40000e\).
* **SAH4.** For
  \[
                         1-1.25\cdot10^{-19}\le r<1
  \]
  the regular three-cell simplex cylinder uniquely maximizes
  balanced Gaussian noise stability in each dimension \(d\ge2\)
  up to orthogonal maps, permutations and null sets. The
  low-influence voting bound follows at each fixed rate.

For (1) count changes by the label lost. In the frame opposite
that label, the reference cell is the middle interval, present
only on the negative axis of sections. Beyond half a disk radius
its two boundaries miss the support. On those sections sorting
detects a change even if the new label has very large mass.
This lets us start three short integrations. At a contact there
is a second use of local geometry. Each junction has its own
nearest-neighbor distance. Integrating a single radial function
counts overlapping comparison disks at all those distances.

## SAH1. Starting inside a pure sector

### A lag estimate

Use the ray frames of [QJ8–QJ12](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#the-third-label-pays-for-large-width-increments)
and the normalization of [SRB2](THREE_CELL_SHARED_RADIAL_BUDGET.md#integrating-the-large-increments-with-their-lag-dependence).
At tangential coordinate \(s\) write \(c_s,q_s\) for the center
and half-width after sorting the two outer labels. The reference
half-width is \(q_Y(s)=\sqrt3(-s)_+\). For \(s>t,\ l=s-t\le L=1.35\)
put
\[
 \lambda=\sqrt3l,\quad u=|c_s-c_t|,\quad
 w=|q_s-(q_t-\lambda)_+|,\quad m_0=\max(u,w).
\]
Let \(Z=C+W\) be the sum of centering and width slacks.
For each frame separately \(\iint_{s>t}Z(s,t)\,dt\,ds\le J\).
With \(k(l)=\exp(-2l^2)/\pi\),
\[
 \begin{split}
 m_0&\le\sqrt{Z/k(l)}+12.2\exp(2l^2)Z,\\
 u+w&\le\sqrt{2Z/k(l)}+31\exp(2l^2)Z .                         \tag{2}
 \end{split}
\]
Indeed let \(d=.47,\ z=\sqrt3L\). For \(m_0\le d\), the
symmetrized centering estimate and the full width triangle
of [MO2](THREE_CELL_MOMENT_ORIENTATION.md#mo2-retaining-the-width-integral-in-the-area-estimate)
give
\[
       Z\ge k(l)\exp(-\lambda m_0-m_0^2)(u^2+w^2).
\]
This follows using \(|q_s-q_t|\le\lambda+w\) and keeping the
minimum density on the width triangle. For the first estimate
the required linear coefficient is at most
\(\pi[\exp((z+d)d)-\exp((z+d)d/2)]/d<12.2\), by the
nonnegative power series after division by \(m_0\).
For the second use \(u+w\le2m_0\), costing at most twice
this coefficient.

For \(m_0\ge d\) use the MO2 tangent estimate
\[
 Z\ge2\phi(l)\int_0^d(m_0-v)\phi(\lambda+v)\,dv
 \ge k(l)c\,d(m_0-d/2),\qquad c=\exp(-zd/2-d^2/6).
\]
The two decreasing factors in the integral have nonnegative
covariance under uniform measure. Apply Jensen to the Gaussian
exponential in the second factor. Now \(c>1/2\),
\(\pi/(cd)<12.2\) and \(2\pi(2-\sqrt c)/(cd)<31\).
These verify (2) at \(d\), and the linear terms alone have
sufficient slopes thereafter.

Use [IL1](THREE_CELL_INTEGRATED_LAGS.md#il1-from-increments-to-a-pinned-estimate)
with
\[
 M=\int_0^L l^2 k(l)dl>.046,\quad A(l)=lk(l)/M,\quad
 p(v)=\int_v^L A(l)dl\le\exp(-2v^2)/(4\pi M).
\]
For \(F(s)=\max(|c_s|,|q_s-q_Y(s)|)\) one has
\(F(s)-F(s-l)\le m_0\) by clipping. Its left average
\(\bar F(s)=\int_0^L p(v)F(s-v)dv\) has derivative
\(\int_0^L A(l)(F(s)-F(s-l))dl\) almost everywhere.
In (2) the integrated linear coefficients against \(A\)
are bounded pointwise by 114 and 291, and against \(p\)
by 22 and 55. Also \(\int p^2/k\le L/(4M)<15\), using
\(p/k\le1/(4M)\) and \(\int p=1\).

### Charging a missing middle label

Fix a reference sector, taking its opposite ray as positive
axis. Let \(\delta_i(s)\) be the two outer symmetric difference
lengths from the mass-matching halflines. By
[RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md#sorting-all-fibers-with-one-width-correction)
\[
                 \int\sum_i\min(\delta_i,1)^2\le20J .
\]
Call a section good if both errors are below one.
On \(-Q\le s\le-.501Q\) the reference middle interval
contains the support chord with margin greater than one,
since \(\sqrt3(.501)-\sqrt{1-.501^2}>1/Q\).
Each outer label there can only gain mass, say \(a_i\).
The matching threshold moves inward by \(a_i\). Its new
halfline includes at least \(\min(a_i,1)\) of the unchanged
middle in the margin. Hence on good sections \(a_i\le\delta_i/2\),
and \(F(s)=(a_1+a_2)/2\). This handles arbitrarily placed
islands inside the chord.

On \([-.52Q,-.501Q]\) good sections have length above
\(.0139Q\), since the excluded length is at most \(20J\).
There \(q_s\ge\sqrt3(.501)Q-1\). With
\(D_s=\int_0^L Z(s,s-l)dl\), the reverse difference
\(F(s-l)-F(s)\) is at most \(1.01m_0\). In fact if
\(q_{s-l}\ge\sqrt3l\) the width discrepancy changes by at
most \(w\). Otherwise \(w=q_s\) and the extra \(\sqrt3l\)
is at most \(.01w\). By (2)
\[
 \bar F(s)\le F(s)+1.01(\sqrt{15D_s}+22D_s).
\]
On these good sections \(\int F^2\le10J\) and
\(\int D_s\le J\). Averaging therefore supplies an anchor
\(s_0\) with
\[
             \bar F(s_0)\le62\sqrt{J/Q}+1600J/Q .
\]
This step is needed because clipping only controls forward
increments on general sections.

Put \(D=.52Q+L\). By positivity and the support of \(p\),
\[
 \int_{s_0}^0 F\le\int_{s_0}^L\bar F
 \le D\bar F(s_0)+\sqrt{D^3J/(3M)}+114DJ.
\]
For the last inequality integrate the derivative against \(L-s\)
and use \(\int A^2/k=1/M\).
On good sections above the anchor the missing middle mass is
at most \(2F+(\delta_1+\delta_2)/2\). The sorted loss is
bounded by the sum of the two absolute threshold shifts, and
any additional outer gain is bounded by the two half-errors.
Below the anchor just the half-errors suffice. On bad sections
charge the diameter. Altogether the sector loses at most
\[
 2D(62\sqrt{J/Q}+1600J/Q)+2\sqrt{D^3J/(3M)}
                   +228DJ+\sqrt{10QJ}+40QJ .
\]
Every changed point belongs to exactly one original sector
up to null sets. Summing three such estimates proves (1).

## SAH2. Selecting the comparison disk

Work in coordinates \(p+ex\) at the tie \(p\). Use
[STX1](THREE_CELL_SIGNED_TRANSFERS.md#stx1-a-circle-and-its-six-transfer-masses)
for the signed interaction \(I_+\), the ordered unit cut \(K(q)\)
on pairs touching the radius-\(q\) disk, and the normalization
by the midpoint density at \(p\). We detail the changes needed
at the smaller radii. All initial winning probabilities still
exceed .331 by the unconditional [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md)
and the same three-ray estimate.

### Lower cut at smaller radii

Use [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
for the area \(V_i\) of one winning label and its same-label
flux to the exterior. Through physical radius .0004 the density
factors .993 and 1.007 and upper exponent allowance
\(.0001|z|\) apply for centers through norm ten. In the
integrated flux estimate starting from \(s_0=24,62,200\), the
outward displacement constants can be taken as .50, .434,
.411 respectively. Indeed at source norm at least \(s_0/2\)
in noise coordinates use \(f+2/s_0+.0001\sqrt{24}\) by
concavity of the radius. At smaller norm crossing requires
displacement at least \(s_0/2\) and costs below .0001 by
the Rayleigh tail and Cauchy–Schwarz as in SE.
Using the .84 lower coefficient from 24 gives \(V_i(62)>100\).
Restarting with 1.36 gives \(\sqrt{V_i(q)}\ge.51(q-62)\)
from 62 and \(.54(q-200)\) from 200.

We claim throughout the search through \(32b\)
\[
                           K(q)\ge6fq-660 .                     \tag{3}
\]
Use the geometric mean radius and truncated half-variance
sampling of [CSX2](THREE_CELL_CROSSING_STRIPS.md#label-mass-on-average).
For \(250\le q\le500\) the same-label flux is above \(.17q\)
by the .51 slope. Mean label length in units of radius \(q\)
exceeds 8.1. Otherwise the exterior flux estimate of CSX2
bounds it by
\[
 .001q+1.001(q+20)(3(8.1)/q+2\pi(.009))<.17q .
\]
The complement has the same length bound. In CSX2 (1) call
lengths below 4.5 deficient, for the label or its complement.
On good slices the corresponding lengths at geometric mean
radius exceed four. Keep lags through four, giving binary
self cost at least \(B=4f-4\phi(4)\). The signed cross bound
has coefficient .91 since the radius ratio is at least .92
and the row includes lags through four. A deficient slice pays
for itself by \(.91(8.1-4.5)>2B\) exactly as in CSX2.

From 500 through 3000 use CSX2 unchanged. From 3000 to
\(32b\) the physical radius is below .002. With factors
.966 and 1.035, the SE slope from 200 still gives
\(V_i(q)>.20q^2\) and flux above \(.19q\).
In [RSO2](THREE_CELL_RADIAL_SORTING.md#radial-probabilities)
the local upper factor through displacement 20 can be taken
as 1.015. Since
\[
          .001+1.015(3(.04)+2\pi(1+20/3000)(.009))<.19 ,
\]
the mean length measured at radius \(q+20\) is at least
\(.04q\). Thus the CSX2 comparison with lags through eight
works on the full interval above 500. Integrating the three
binary bounds with factor one half, the missing initial
and terminal lengths cost \(6f(270)\) and the lags through
four lose at most \(6\phi(4)(250)\). The remaining tail and
row errors cost below .001, proving (3).

### A pointwise bound on circular energy

Use the smoothed label probabilities \(u_i\) of deviation
\(1/\sqrt2\), clock scores \(v_i\), and \(U=\sum u_i(1-u_i)\)
of [WT1](THREE_CELL_WINNER_TRACE.md). Write
\(M(q)=\int_{\partial B_q}U/(2f)\) in arclength.
By [sharp smoothing](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md)
\(M(q)\) dominates half the sum of tangential variations.
Also
\[
 K(q-40)-10^{-40}\le \int_{B_q} U
                           \le K(q+40)+10^{-40} .              \tag{4}
\]
Indeed sample two independent points of deviation \(1/\sqrt2\)
about the same Lebesgue center. Their difference has unit
deviation. In either omitted family at least one sample is
farther than 40 from the center. For the lower bound integrate
first at a sample inside \(B_{q-40}\), and for the upper
bound at a center in \(B_q\).

For \(b\le q\le32b\), each \(u_i\) has integral above
\(.038q\) on the circle. To see this, integrate its convolution
over the receiving angle first. For source radius \(t\)
within 20 of \(q\), use \(2qt(1-\cos\theta)\le qt\theta^2\).
In the resulting product of radial density \(\eta(t-q)\)
and the source angular measure, the length factor is at least
\(\sqrt{qt}(1-2\phi(8)/8)\) by the tangential Gaussian integral.
Use the preceding \(.04q\) mean at radius \(q+20\), allowing
also for the omitted radial probability below \(10^{-170}\).

Consequently if \(M(q)<5\), the sum of peak deficits of \(v_i\)
is at most \(1.2(2f)M(q)/(.038q)\), by integrating
\(u_i(1-v_i)\le1.2u_i(1-u_i)\).
The sum of the three ranges is at least three minus twice
that deficit by [RTR1](THREE_CELL_RADIAL_TRACE.md).
A repeated confident run at confidence \(1-\gamma\) adds
at least \(1-2\gamma\) to half the total variation as in STX1.
Hence always
\[
 M(q)-3+300/q\ge0,\qquad
 M(q)-3+300/q\ge1-2\gamma
               \quad\text{if the trace has over three jumps}. \tag{5}
\]
This also holds trivially when \(M(q)\ge5\).

### The search

For \(2900\le q\le32b+1000\) the STX1 estimates on the
midpoint and mass cost apply with \(9.3eq<.015\) and
\(.6\exp(.015)<.61\). The constant fills give \(K(q)<3.422q\)
and a supported improvement costs at most \(68eq^2+10^{-99}\).
Use (4) and [TRF (3)](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range)
with disk bounds \(8.22q\) on the clock mismatch integral
and \(4.30q\) on the smoothed variation above \(b\).
For confidences .99, .95, .85 the exterior error integrates to
at most 360, 72, 28 times the upper radius, respectively.
As in STX1 a filling with at most four jumps, length \(kq\)
and exterior error at most \(T\) gives
\[
 K(q)/(2f)\le kq+B(q,T),\qquad B(q,T)=80+(2T+1+68gq^2)/(2f).
\]
Thus for \(b\le l\le q-40\) the integral of the nonnegative
left side of (5) over \([l,q-40]\) is bounded by
\[
                 (k-3)q+B(q,T)+1600+300\log(q/l).              \tag{6}
\]
Indeed subtract the lower bound (4) at \(l\) using (3).
The constant covers \(660/(2f)\), both shifts of 40 and tails.

1. Choose \(q_1\) on \([8b,32b]\) at confidence .99 with
   exterior error at most 18000 and variation below 4.9.
   This follows from (3)–(4) since
   \[
   4.30(32b)-3(8b)+1200<4.9(24b-360(32b)/18000).
   \]
   There are at most four jumps. The filling has \(k\le3.58\).
   Indeed in the \(ABAC\) case of
   [JL1](THREE_CELL_JUNCTION_LOCALIZATION.md) let \(4z\)
   be the combined angle of the two \(A\) arcs. Cutting off
   \(B,C\) costs at most \(4\cos z\) in radius units.
   For \(z\le\arctan(1/2)\) cut off both \(A\) arcs by
   chords and join their midpoints to separate \(B,C\).
   The segment lies in the convex remainder. Both half-angles
   are below \(\pi/2\), so the total cost is at most
   \(4\sin z+2\cos z\) by concavity and the triangle inequality.
   The two regimes give \(8/\sqrt5<3.58\). Alternating labels
   use the shorter arc pair and fewer jumps use at most three radii.
2. Set \(w=1.38b\). On \([w,q_1-50]\) use .95 confidence
   and allowance 2000. For \(8b\le q\le32b\),
   \[
   .58q+B(q,18000)+1600+300\log(q/w)
                    <.90(q-w-200-72q/2000).
   \]
   Check the endpoints by convexity, since \(136g/(2f)>300/(8b)^2\).
   By (5)–(6) some \(q_2\) has at most three jumps and \(k\le3\).
3. In turn for \(L=8b,3b,2b\), if \(q_2>L+50\) replace
   it by such a radius on \([w,L]\). For the corresponding
   previous upper bounds \(Q=32b,8b+50,3b+50\) the tests are
   \[
   B(Q,2000)+1600+300\log(Q/w)<.90(L-w-200-72L/2000).
   \]
4. On \([b+100,w-60]\) take .85 confidence and allowance 200.
   With \(Q=2b+50\),
   \[
   B(Q,2000)+1600+300\log(Q/b)<.70(w-b-200-28w/200).
   \]
   This gives \(q_3\) with \(K(q_3)/(2f)\le3q_3+B(w,200)\).

### From the circle to a signed fit

Apply the full angular factorization of
[SRB1 and SRB3](THREE_CELL_SHARED_RADIAL_BUDGET.md) on
\([a-20,b+20]\), using (3) off this interval in the same
radial integral. The multiplier on the angular excess is at
least \(1-187/x\). Thus the integrated SRB1 (2) excess is below
\[
 K_0=1.005\big(661+450\log((b+20)/(a-20))+2fB(w,200)\big).
\]
Use 1650 and 825 in place of 10000 and 5000 in the SRB1
deficient-slice argument, since
\(.999(.04(a-20)-9)-8f>1650\) and \(4f/1650<.001\).
The mark coefficient remains 106 by
[RSO1](THREE_CELL_RADIAL_SORTING.md#sorting-on-a-circle).
Putting \(M_0=(1+40/a)^2(6f+K_0/(b-a))\), some radius
\(H\in[a,b]\) has full-variance sorting excess at most
\[
 D=(1+106/(a-20))(2.001M_0-1.001(6f-2\cdot10^{-12}))
                  +10^{-27}-6f<.121 .
\]
The two-sided mismatch is below 1.05. Exactly as in STX1
the three-spoke length deficit is at most
\[
 \Delta=(660+2f(60)+8)/(2fa)+68gb/(2f)<.75(.182)^2.
\]
Here \(1+\sqrt{6\Delta}<\sqrt2\), ensuring the minimizing
vertex is interior. Its offset is below \(.182H\). The swept
arcs still use factor 1.003 at radii within 20 of \(H\).
The six transfer masses of STX1 (1) therefore give
\[
 I_+\le\tfrac12\left(\sqrt{2D/1.4}+
       .182/\sqrt{1-.182^2}+10^{-30}\right)^2<.181 .
\]
This completes SAH2.

## SAH3. Four comparisons on smaller disks

Use the splice, \(J\), \(E=\sqrt{J/H}\), and motion rules of
[STX2](THREE_CELL_SIGNED_TRANSFERS.md#stx2-five-refits).
Here \(H\) denotes the current radius of agreement with the
actual partition about the starting tie. Truncate the mixed
integral at 11 in noise units. In all comparisons
\[
                   .99J\le8em+4.04 I_++10^{-14}.               \tag{7}
\]
Indeed the projected weight on the radius-\(4b\) disk lies
between .99 and 1.002. At physical vertex norm through 9.001
the gradient coefficients 9.1 and .001 in the SRB2 (4) proof
still suffice, by \(4gb=.000152\) and the Gaussian gradient
formula. The Hessian bound \(300e^2\) is unchanged. The tail
from 11 costs at most \(8\pi(2b)^2\exp(-11^2/2)\), and
that for projection through displacement 32 still fits.
The support about each vertex is within \(2b\) and each
vertex is within \(2b\) of the original tie by the geometry below.

### Selection and motion

Use \(\sigma=.45,\ H'=\sigma H\) and support in a disk of
radius \(Q=qH\) about the vertex, with \(q=1.19\) initially
and \(q=.92/\sigma<2.05\) thereafter. The following tests
are made simultaneously with the cut recursion. In particular
\(E<.0054\). Apply (2) as in STX2 to the **sum**
\(|c_s|+|q_s-q_Y(s)|\) on sections with \(D_s\le10^{-5}H\).
The height divided by \(H\) is below
\[
      \sqrt{4q/.046}\,E+291E^2+\sqrt{.0003/H}+.00055<.074 .
\]
A winner farther than \(.108H\) from its assigned sector
in \(B_{.966H}(p)\) would therefore have area on its
radius-\(.034H\) disk, divided by \(H^2\), at most
\[
             .068(100000/H+20)E^2+\sqrt{1.36}\,E/H .
\]
This is STX2 (4), using the label as an outer one. The bound
is below \(\alpha(.034)^2\) for \(\alpha=.008\) from radius
55 by [RSO3](THREE_CELL_RADIAL_SORTING.md#rso3-refitting-on-shorter-disks)
and .06 from 130 by the .51 slope in SAH2. Even the last
disk has \(.034H>55\). Thus the vertex offset is below
\(.125H\) and all adjusted ties through \(.96H\) lie within
\(.25H<.96H'\) of the starting tie.

Use the three independent sections of
[TRF (8)–(10)](THREE_CELL_TRANSVERSE_REFITTING.md#a-smaller-comparison-from-three-independent-cuts)
on \([.58H,.80H]\) and cap at radius \(.836H\) about the
old vertex. For the first comparison use the right pinning
estimate in STX2 with (2) and the same exclusion of length
at most \(.001H\). The center is bounded in units of \(EH\) by
\[
 \sqrt{(q-.58)/.046}+114E+\sqrt{15000}/H+22000E/H<4.4 .
\]
On subsequent binary sections use [RTR2 (4)](THREE_CELL_RADIAL_TRACE.md#pinning-the-center-from-the-right)
with \((q-.58)\) in place of 1.415, obtaining a bound of 3.3.
At zero cut use the exact rigidity argument of RTR2.
The corresponding slopes are bounded by \(8E,6E\).
Motion of the vertex is below
\(2(4.4+.80(8))EH/\sqrt3<.08H\).
The support radius for the next step is therefore at most
\(.92H\). The domain contains \(B_{H'}(p)\) by \(.58-.125>.45\).

Each parent has \(H>3800\), hence \(11/H<.003\).
Mixed pairs remain inside the observation disk by
\(.836+.125+.003<.966\). At the circular crossing the interior
point has distance from every old ray at least
\(\sqrt{.833^2-.80^2}H>.22H\), above the sector error and
the ray motion. Flat crossings have positive forward coordinate
in both frames and no spectator. On the new actual part any
new forward coordinate above \(.57H'\) implies an old one
above \((.57\sigma-.08-8(.0054))H>.108H\).
Thus the next splice is binary throughout those forward sections.

### Error recurrence

Apply the half-unit cell argument of STX2 with neighborhoods
of radius 11. The factor 81 for their enlarged length becomes
45. On the first cut the remaining fraction is at least
\(D=.219-1800E^2\), and each averaged mismatch is at most
\(cE\) with
\[
                 c=\sqrt{40/D}+\sqrt{21/D}+6.4+560E/D .
\]
Indeed the center chain estimate in STX2 is positive termwise
and integrates lags through 20, so it bounds the shorter
window. The linear part changes from 180 to at most
\(180(12.2)/24\) by (2). The sorting charge is still 468.
For the binary cuts the cells meeting the window are binary by
\(.01H>23\). Use \(D=.219-900E^2\) and
\[
                 c=\sqrt{10/D}+\sqrt{4.14/D}+4.8+103E/D .
\]
As in STX2 the three sections can be chosen independently
using the common slope bounds, giving \(4.04 I'_+\le3.03c^2 E^2\).

Here are details of the simultaneous verification, including
the smallness hypothesis of (1). For each interval \([l,u]\)
of length 250 partitioning \([a,b]\), initially put
\(F=4.04(.181)\), an upper bound on the mixed term in (7).
At each stage define
\[
 B(A,B_1,x)=(.99-8B_1guq)x^2-8Aguq^{3/2}x .
\]
First apply the original area inequality SRB2 (6), valid by
direct substitution for \(Q\ge3000\). The test
\[
        B(15.4,960,\sqrt{.00025q})>(F+10^{-14})/l
\]
shows \(J<.00025Q\) by (7). Only now use SAH1. Take the
positive root of \(B(6.3,490,x)=(F+10^{-14})/l\) as upper
bound for \(E\). Check the displayed height, area and motion
tests with this bound, using \(H\ge l\). Before the terminal
stage replace \(F\) by \(3.03c^2E^2\) using the upper bound
just found and scale both interval endpoints by \(\sigma\).
All expressions for \(c\) increase with the error bound.

After four recuts \(E\sqrt u<.05\). The exact conditional
observation of [MO3](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk)
then has its radius-five window inside the actual part at
every adjusted tie in the final \(.96H\) disk. Probabilities
exceed .33 and inversions are at most
\(2f\sqrt{14}(.05)^2/(1-g^2/4)^{3/2}<.015\).
MO1 and the TRF degree test give regularity, a common
orientation and absolute degree one by the sector exclusion
on the boundary. Uniqueness passes through the preceding disks.
Since \(.96a>40000\), this proves SAH3.

## SAH4. One comparison at the nearest distance

Use [STX4](THREE_CELL_SIGNED_TRANSFERS.md#stx4-location-and-unrestricted-transfer)
for \(e\le10^{-10}\). In the additional band take an ordinary
balanced planar maximizer satisfying the right contact test
\(S'_r(A)\le S'_r(T)\) at fixed shapes. Write \(d_0=40000e\).
Use the same clipping as in [STX3](THREE_CELL_SIGNED_TRANSFERS.md#stx3-interactions-at-every-separated-junction)
at \(a_0\in(8.90,8.91)\) with junction weight \(W\) through
\(a_0+16h\), clipped perimeter \(P\), mass error \(m\),
\(P_*=3f/2\), and \(Y\) the larger of linear regret and tilt
in the polar frame of the clipping. We first prove
\[
                W\le f^2+10^{-16}/h+1900Y/d_0 .               \tag{8}
\]

### Packing across different scales

For a finite set of points of mutual distances at least \(d_0\)
let \(s_p\) be the nearest distance at \(p\). Use infinity
if alone. At any \(x\) and for \(C>0\),
\[
 \sum_{\substack{s_p<\infty\\ |x-p|\le C s_p}}\frac1{s_p}
 \le\frac4\pi\int_{\mathbb R^2}
       \max(d_0,|x-y|/(C+1/2))^{-3}\,dy
 =\frac{12(C+1/2)^2}{d_0}.                                   \tag{9}
\]
Indeed the open radius-\(s_p/2\) disks are disjoint, and the
integrand on each counted disk is at least \(s_p^{-3}\).
Split the radial integral at \((C+1/2)d_0\). The estimate
includes repeated use of the same partner and arbitrarily
many different distances.

Take the set of counted junctions. For centers with
\(|p|\ge8.85\), use disjoint radius-\(d_0/2\) disks outside
radius 8.84 with density at least \(\rho(p)/1.001\).
The total of these densities times \(h\) is at most
\[
      \frac{4(1.001)\exp(-8.84^2/2)}{\pi(40000)^2(10^{-10})}
                 <10^{-16}
\]
since \(h\le e,\ e>10^{-10}\).

Set \(\tau=\sqrt{d_0}<.0045\). For each remaining \(p\)
take a nearest partner at distance \(s=s_p\) in the full
counted set if either

* \(s\le2\tau\), or
* \(|p|\le.1\) and \(s\le.2\).

In the first case \(.12s\le.00108\), and in the second
both centers have norm at most .3 and \(.12s\le.024\).
In both the radius is at least \(4700e\). At each center
each label occupies area at least \(.25(.12s)^2\) by the
winner table below. Therefore [CSX1](THREE_CELL_CROSSING_STRIPS.md#csx1-exits-on-crossing-lines)
gives ordinary tilt at least \(.021s\) in the midpoint disk
of radius \(.68s\). This disk is inside the clip and within
\(1.18s\) of \(p\), with density at least \(.89\rho(p)\).
For the first case use norm bound ten along the segment, and
in the second use .34. Integrating (9) with \(C=1.18\)
against Gaussian tilt bounds the total of these junction
densities by
\[
                 \frac{12(1.68)^2Y}{.89(.021)d_0}
                          <1820Y/d_0 .
\]

Among the remaining centers with \(|p|\le.1\) there is at most
one, since any two would be at distance at most .2. This
accounts for \(f^2\). All others have disjoint radius-\(\tau\)
disks inside the clip. At their centers the least linear label
has gap at least \(\sqrt3/20\). Thus throughout each disk
the gap is at least \(\sqrt3/20-.0045\), the label has area
at least \(.20\tau^2\), and the density ratio is at least .95.
Their total weight is below \(70Y/d_0\) by the linear regret.
Here the choice \(\tau^2=d_0\) makes the area charge scale
the same way as the pair charge. This proves (8).

For clarity, these are the winner area bounds used here and
for the location test, with physical disk radius \(t\).
At a winning point the area of its label is at least \(\alpha t^2\).

| Center norm through | Maximum \(t\) | Minimum \(t/e\) | Lower and upper factors | \(\alpha\) |
| ---: | ---: | ---: | ---: | ---: |
| 9 | .00108 | 4700 | .988, 1.012 | .25 |
| .3 | .024 | 4700 | .99, 1.01 | .25 |
| 9 | .0045 | 100000 | .955, 1.047 | .20 |
| 5 | .04 | 100000 | .78, 1.28 | .10 |

Use the same SE calculation from 200 as in SAH2, with
log coefficients \(10,.4,10,6\) respectively for physical
radius and upper allowance \(.0001|z|\) at displacement \(z\).
The lower test only needs displacements through five.
For factors \(l,u\) and minimum radius \(N\) in noise units
the square root of the fraction is bounded below by
\((1-200/N)(1.36l-.6tu\sqrt\pi)/(6u(.411))\).
In row three \(\tau/e=\sqrt{40000/e}>100000\).

### The contact estimate

SAH3 permits all six incident cross terms on each initial
arclength square of side \(16h\) in STX3. In the preliminary
packing estimate use radius 19900 in noise units.
Since \(2(19900+32)<40000\) and \(.99(6f(19900)-661)>46000\),
(3) and the three-ray bound give \(hW<.48/46000\).
Thus the interior perimeter is below .61 as in STX3.
The same central cancellation with
\(0<\kappa=(3f^3-C_*/h)/f^2<.49\) gives
\[
 P-P_*+12m^2\le
 \epsilon=2\cdot10^{-15}+\kappa h(W-f^2)+1000h^2W .           \tag{10}
\]
Indeed \(h>9.99\cdot10^{-11}\), the multiplier is still
\(1-10000h^2-10^{-55}\), and seam, mass and multiplier loss
together cost below \(1.7\cdot10^{-15}\). The reference
quadrant tail fits inside the quadratic allowance as before.

Write \(D,L,y\) for first Hermite deficit, linear regret
and traceless norm of the clipping. By
[CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and STX3,
\(0\le D\le200\epsilon/11,\ L\le14D,\ D=(2P_*-L)L-y^2\).
In particular \(\epsilon\ge3\cdot10^{-16}\) by the slack
in (10). For the larger starting bound use the translated
support function of [MR1](THREE_CELL_RATIO_REGRET.md)
through parameter \(u=.08\). The vertex and normal offset
bounds there become \(v=2fu/(1-u)\), and its Hessian bound is
\[
 \frac{1.5f}{1-u}\left(
   \frac{1-2/\pi}{2(1-u)^2}+2v^2+
                vf(v/(1-u)+2f+v)^2\right)<.18 .
\]
This follows from the same half-normal second moment on each
ray and the extra interval of length \(v\). The price error
from clipping is at most \(u(2f)\exp(-8.9^2/2)<10^{-18}\).
Thus for \(ty<.08\),
\(L\ge(t-.09t^2)y^2-10^{-18}\).

Use \(y^2\le2P_* L\) for the domain and \(L\le14D\)
in the coefficient. First \(t=1.9\) gives
\(D+.01\epsilon\ge.55L\), hence \(Y\le35\epsilon\).
Now \(t=4.5\) gives \(D+.01\epsilon\ge.82L\), hence
\(Y\le24\epsilon\). Substituting (8) into (10) the coefficient
on \(Y\) is at most \(24(.49+1000g)1900/40000<.56\).
It follows that \(Y<2\cdot10^{-13}\).

### Location and transfer

The weight aside from the possible single survivor is below
\((10^{-16}+1900Y/40000)/h<\rho((.1,0))\). Thus at most
one junction lies in \(B_{.1}\). The .03 and .04 winner
disks from the last row of the table bound every winner gap
on \(B_1\) by .08 and on \(B_{4.51}\) by .136, respectively,
by the same regret test as STX4. The STT2 covering argument
gives existence inside \(B_{.1}\) and the second test excludes
further junctions through radius 4.51.

For [SRB5 (7)](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip)
the radius \(10^{-6}\) is at least \(2000e\), giving area
fraction above .20 by the .54 slope from 200. Its projection
has length at least \(.10\cdot10^{-6}>2Y/.14\), so the
same strip with length .000059 is available in the event of
a gap at least .0000605. Since
\(\sqrt{2Y}(\sqrt{8.01}+\sqrt{2.33})<.000059\), this is
impossible. The junction lies within .00007 of the origin.
Use [AS4](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
as in STX4, since \(2.5/r+2<4.51\) and
\(2.5(\sqrt3/2-.01)-2>.136\).
The starting wedges and pure balls exclude further junctions
through radius 21 by the same propagation and PRJ2. Thus
[FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) gives the centered
simplex, with no two-step assumption.

A strict or equality failure outside the orbit would produce
such a nonsimplex maximizer by
[AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583).
As \(g^2/2=1.25\cdot10^{-19}\), this proves SAH4.
The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply with no uniform power width asserted up to one.

## Checks and limitations

Run with assertions enabled and python-flint installed

    python3 check_three_cell_sector_anchors.py
    python3 check_three_cell_signed_transfers.py
    python3 check_three_cell_shared_radial_budget.py
    python3 check_three_cell_crossing_strips.py
    python3 check_three_cell_moment_orientation.py

The [directed arithmetic](check_three_cell_sector_anchors.py)
checks the new scalar estimates and the interval recursion.
These are internal checks. The analytic comparisons and changes
of range require mathematical review.

The [open unrestricted interval](THREE_CELL_COVERAGE.md)
is \((.9335,1-1.25\cdot10^{-19})\).
The charge in (8) no longer contains a fixed inverse cube of a
final separation. It still needs a lower bound on mutual distances.
In (1) the full \(J\) is used on each of three frames. The
corresponding positive terms come from the same partition.
An estimate coupling the three directional slacks could lower
the initial area cost and the center errors simultaneously.
