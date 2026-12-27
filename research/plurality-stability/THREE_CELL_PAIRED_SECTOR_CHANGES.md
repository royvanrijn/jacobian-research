# Pairing sector changes and separating circular transfers

Let \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2}\), and fix
\[
             g=1.5\cdot10^{-9},\quad a=38000,\quad b=59000 .
\]
Use standard Gaussian densities \(\phi,\rho\) on the line and
plane, \(f=\phi(0)\), and the ordered cuts, adjusted scores and
noise coordinates of [SAH1–SAH4](THREE_CELL_SECTOR_ANCHORS.md).

* **PSC1.** For any compact change of a Euclidean regular tripod
  inside the disk of radius \(Q\ge3000\) about its vertex,
  the changed area \(m\) and unit relative cut \(J\) satisfy
  \[
    m\le 3.1Q^{3/2}\sqrt J+B QJ,\qquad
    B=\begin{cases}
          276 & J\le .0001Q,\\
          332 & .0001Q<J\le .0007Q .
       \end{cases}                                             \tag{1}
  \]
* **PSC2.** At every adjusted triple tie in \(B_9\) of an ordinary
  balanced planar three-cell maximizer with \(0<e\le g\), there
  is a tripod fit on a disk of radius \(H\in[a,b]\) in noise
  units with positive signed mixed integral \(I_+<.163\).
* **PSC3.** All these ties are regular and have mutual distances
  greater than \(36000e\).
* **PSC4.** For every \(d\ge2\) and
  \[
                         1-1.125\cdot10^{-18}\le r<1
  \]
  the regular three-cell simplex cylinder uniquely maximizes
  balanced Gaussian noise stability up to orthogonal maps,
  label permutations and null sets. The low-influence voting
  bound follows at each fixed rate.

Two estimates use the same label change in different ways.
In the disk, both the losing and the gaining label see the change
except in a region whose area is quadratic in the threshold
errors. On the circle, a preliminary fit lets us place the cuts
between transitions inside long arcs of almost constant color.
This separates the three pairs of labels in the mixed integral.

## PSC1. How often a change is counted

Use the frame with positive axis opposite sector \(i\), with
tangential coordinate \(s_i=s\) and normal coordinate \(x\).
On \(s<0\) the reference middle interval has half-width
\(q_Y(s)=\sqrt3|s|\). Use the sorted thresholds \(c_s\pm q_s\),
their outer symmetric difference errors \(\delta_1,\delta_2\)
and \(F=\max(|c_s|,|q_s-q_Y(s)|)\) of SAH1. Write \(D_i(s)\)
for the symmetric difference length of the actual and reference
indicators of \(i\). Let \(R_i(s)\) count the length lost by
\(i\) to labels \(j\) for which \(s_j\ge0\) at the point lost.
Then
\[
                     m=\tfrac12\sum_i\int_{s<0}(D_i+R_i)\,ds .
\]
A change from \(i\) to \(j\) is always seen in the losing frame.
It contributes to the gain in frame \(j\) precisely when it
does not contribute to \(R_i\), up to null sets.

For the outer label on the right, \(s_j=-s/2-\sqrt3 x/2\).
A loss to that label counted by \(R_i\) must therefore be at
least \(2|s|/\sqrt3\) inside the right reference boundary.
Reflect for the other label. The absolute threshold shifts sum
to \(2F\). In the sorted comparison subtract this depth from
each inward shift, keeping the positive parts. Their sum is
at most \((2F-2|s|/\sqrt3)_+\). Each outer indicator can gain
at most half its symmetric difference with the matching halfline.
Consequently
\[
 \frac{D_i+R_i}{2}\le F+(F-|s|/\sqrt3)_+
                         +\tfrac34(\delta_1+\delta_2).           \tag{2}
\]
Here \(D_i\) alone costs at most \(2F+\delta_1+\delta_2\)
by taking complements of the two outer labels. The second
term of (2) is the cost of the missing count.

### Integration from the anchor

In each frame \(\int\sum\min(\delta_i,1)^2\le20J\) by
[RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md#sorting-all-fibers-with-one-width-correction).
The length where some error reaches six is at most \(7J\).
Indeed the square of side three in RSO1 (1) with density
\(\eta(t)=\exp(-t^2)/\sqrt\pi\) gives inversion energy at least
\(4\int_0^3 t\eta(t)dt=2(1-\exp(-9))/\sqrt\pi\). Use the
first inequality of (7a). On those sections pay the diameter
\(2Q\) for the left side of (2). Elsewhere the integrated
sorting term is bounded by
\[
                    \tfrac34\sqrt{40QJ}+150J
\]
using Cauchy–Schwarz on the capped errors and \(5(20J)\)
for their total excess.

For the other terms use [SAH1 (2)](THREE_CELL_SECTOR_ANCHORS.md#sah1-starting-inside-a-pure-sector)
with the same average \(\bar F\), lag limit \(L=1.35\),
moment \(M>.046\), and section slack \(D_s\) with
\(\int D_s ds\le J\). For \(J/Q\le t\), take
\[
 (t,c,d)=(.0007,102,4500)\quad\text{or}\quad(.0001,55,1310).
\]
There is an anchor \(s_0\in[-.52Q,-.501Q]\) with
\(\bar F(s_0)\le A_0=c\sqrt{J/Q}+dJ/Q\). Indeed sections
with both errors below one have length at least
\((.019-20t)Q\) there. The SAH1 averaging proof requires
\(c\ge(\sqrt{10}+1.01\sqrt{15})/\sqrt{.019-20t}\)
and \(d\ge1.01(22)/(.019-20t)\).
Below the anchor no threshold terms are needed. The margin
\((\sqrt3(.501)-\sqrt{1-.501^2})Q>6\) implies each outer
gain is at most its half-error on the retained sections by
the margin argument of SAH1. There \(D_i\) counts only losses
and \(R_i\le D_i\).

Put \(D=.52Q+L\). The derivative and local estimates in SAH1
give
\[
 \begin{split}
 \int_{s_0}^0 F &\le DA_0+\sqrt{D^3J/(3M)}+114DJ,\\
 \bar F(s)&\le H_*:=A_0+\sqrt{.52QJ/M}+114J,\qquad s_0\le s\le0,\\
 F(s)&\le\bar F(s)+\sqrt{15D_s}+22D_s .
 \end{split}
\]
For the last line use only forward increments. Integrating
the positive part of \(H_*-|s|/\sqrt3\) on the negative
half-line now gives
\[
        \int_{s_0}^0(F-|s|/\sqrt3)_+
          \le \sqrt3 H_*^2/2+\sqrt{7.8QJ}+22J .                \tag{3}
\]
Sum (2) with these allowances over all three frames. Use
\(H_*/\sqrt{QJ}\le(c+d\sqrt t)/Q+\sqrt{.52/.046}+114\sqrt t\)
for \(J>0\). This gives (1), with the case \(J=0\) immediate
from the integral bounds. We charged the full cut to each frame.
No independence between their slacks is required.

We also need an unconditional preliminary estimate. In
[SRB2 (6)](THREE_CELL_SHARED_RADIAL_BUDGET.md#integrating-the-large-increments-with-their-lag-dependence)
use SAH1's integrated linear coefficient 114 on the full
projection. For \(Q\ge3000\),
\[
 m\le 2\sqrt{(2Q+L)^3J/(3M)}
     +228(2Q+L)J+40QJ+\sqrt{80QJ}
 \le15.4 Q^{3/2}\sqrt J+500QJ .                               \tag{4}
\]

## PSC2. A second choice of the cuts on the circle

### Finding the first trace

Work at the proposed tie \(p\) in coordinates \(p+ex\).
Use [SAH2 (3)–(6)](THREE_CELL_SECTOR_ANCHORS.md#sah2-selecting-the-comparison-disk)
for the ordered unit cut \(K(q)\) touching \(B_q\), circular
energy \(M(q)\) and confidence traces. We give the changes
of range. The unconditional [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md)
prices and three-ray comparison still give posterior above
.331 at every winner used here. Up to \(R=22b+1000\) the
physical radius is below .002. Through 3000 the small-radius
proof of SAH2 is unchanged. For the rest the factors .966,
1.035 still apply and the local upper factor through displacement
20 can be taken as 1.021 since the center has norm at most nine.
The flux test is
\[
             .001+1.021(3(.04)+2\pi(1+20/3000)(.009))<.19 .
\]
Thus \(K(q)\ge6fq-660\) through \(22b\) and the radial
mean lengths are at least \(.04q\) from 3000. In particular
\(M(q)-3+300/q\) is nonnegative above \(b\), and at least
\(1-2\gamma\) on traces with more than three jumps at
confidence \(1-\gamma\).

For \(2900\le q\le R\) the midpoint error through displacement
32 is at most \(9.3eq<.019\), by the exponent
\(9.01eq(1+20/2900)\). The mass term costs at most \(.62e\)
per changed area. Averaging constant fills as in
[STX1](THREE_CELL_SIGNED_TRANSFERS.md#choosing-the-outer-filling)
gives \(K(q)<3.473q\) and flattening costs at most
\(68eq^2+10^{-99}\). Thus the clock mismatch and variation
disk bounds above \(b\) are \(8.34q,4.36q\), respectively.
The integrated exterior error in [TRF (3)](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range)
costs at most 365, 74, 29 times the upper radius for confidences
.99, .95, .85. Put
\[
                  B(q,T)=80+(2T+1+68gq^2)/(2f).
\]
As in SAH2, at a filling of length \(kq\), at most four jumps
and exterior error at most \(T\), we have \(K(q)/(2f)\le
kq+B(q,T)\). The integral of \(M-3+300/x\) from \(l\ge b\)
through \(q-40\) is at most
\((k-3)q+B(q,T)+1600+300\log(q/l)\).

1. On \([5.3b,22b]\) take .99 confidence and allowance 12000.
   A trace with five or more jumps costs at least 4.9 in
   variation by summing the changes between confident labels.
   The integral of \(M-3+300/x\) is at most \(1.36(22b)+2000\)
   by SAH2 (3)–(4) at the endpoints. This is below
   \(1.89(22b-5.3b-365(22b)/12000)\). Thus some \(q_1\) has
   at most four jumps and meets the allowance.
2. The four-jump cost is at most \(2\sqrt3<3.465\) in radius
   units. For \(ABAC\) let \(4z\) be the total angle of the two
   \(A\) arcs. Cutting off \(B,C\) by chords costs at most
   \(4\cos z\), sufficient for \(z\ge\pi/6\). Otherwise for
   each \(A\) arc of half-angle \(\alpha\le\pi/3\), join its
   endpoints to the point on its bisector at radius
   \(\cos\alpha-\sin\alpha/\sqrt3\), then join that point to
   the origin. These trees stay in their respective wedges,
   cut off both \(A\) arcs and separate \(B,C\) through the
   origin. Each costs \(\cos\alpha+\sqrt3\sin\alpha\).
   Concavity and monotonicity up to \(\pi/3\) give the bound
   at mean half-angle \(z\le\pi/6\). Alternating labels use
   chords on the shorter pair of arcs, and fewer jumps use
   at most three radii.
3. Put \(w=1.44b\). Search on \([w,q_1-50]\) at .95 confidence
   with allowance 2000. For \(5.3b\le q\le22b\),
   \[
     .465q+B(q,12000)+1600+300\log(q/w)
                    <.90(q-w-200-74q/2000).
   \]
   The difference is convex, so the two endpoint tests suffice.
   We obtain \(q_2\) with at most three jumps. As in SAH2
   replace it on \([w,L]\) if it exceeds \(L+50\), successively
   for \((Q,L)=(22b,8b),(8b+50,3b),(3b+50,2b)\), using
   \[
     B(Q,2000)+1600+300\log(Q/w)<.90(L-w-200-74L/2000).
   \]
4. On \([b+100,w-60]\) take .85 confidence and allowance 210.
   With \(Q=2b+50\) we have
   \[
     B(Q,2000)+1600+300\log(Q/b)<.70(w-b-200-29w/210).
   \]
   This gives \(q_3\) with \(K(q_3)/(2f)\le3q_3+B(w,210)\).

Use [SRB1–SRB3](THREE_CELL_SHARED_RADIAL_BUDGET.md) exactly
as in SAH2 on \([a-20,b+20]\), with
\[
 \begin{split}
 K_0&=1.006(661+450\log((b+20)/(a-20))+2fB(w,210)),\\
 M_0&=(1+40/a)^2(6f+K_0/(b-a)),\\
 D&=(1+106/(a-20))(2.002M_0-1.002(6f-2\cdot10^{-12}))
                         +10^{-27}-6f<.218 .
 \end{split}
\]
Indeed \(1.006(1-187/(a-20))>1\), and use 1500 and 750 in
the deficient-slice argument since \(.999(.04(a-20)-9)-8f>1500\)
and \(4f/1500<.002\). We obtain \(H\in[a,b]\) and its full
variance mean profile on the circle of radius \(H+40\), of
angular cost \(J_c\) with \((1+106/(a-20))J_c+10^{-27}-6f\le D\).
The three-arc trace of [RSO1](THREE_CELL_RADIAL_SORTING.md#sorting-on-a-circle)
has mismatch at most \(3\sqrt D<1.41\). The same bound 1.41
holds on the two shells after the tail \(4\pi b\exp(-400)\).

### Putting marks far from jumps

For any such trace the three jump directions \(y_i\) satisfy
\[
 3-\min_z\sum|y_i-z|\le
 \Delta=(660+2f(60)+8)/(2fa)+68gb/(2f)<.75(.205)^2 .
\]
This is the SAH2 variable-vertex comparison, since the radial
exterior error costs at most \(1.26(1.41)\). Testing at
\(\sum y_i/3\) gives \(|\sum y_i|\le\sqrt{6\Delta}\), whence
\(|y_i+y_j|<1.45<2\cos(.75)\). All gaps exceed 1.5 radians.
They are also less than \(\pi\), since for a gap at least
\(\pi\) the two extreme vectors on the complementary arc have
sum with nonnegative projection on the middle one, contradicting
\(|\sum y_i|<1\). Thus every inscribed angle is acute.
As in [WT1](THREE_CELL_WINNER_TRACE.md#correcting-the-ray-directions)
the minimizer is interior and the spokes form a regular triple.
The length estimate of SRB3 gives \(|z|<.205\).

Rechoose the three marks of RSO1 in the preliminary trace,
each at distance at least 120 from both ends of its arc.
Each available interval has length above 56000. By averaging
the sum of the mean-profile mismatches on the three radius-24
neighborhoods can be made less than
\(48(1.41)/56000<.0013\). The sum of the mark charges in
RSO1 is then at most
\[
 2(.0013+ 6\pi(b+40)\phi(24)/24)<106J_c/(a-20),
\]
since \(J_c>2.3\) by nonnegativity of the original sorting
excess. Thus the same \(D\) applies when sorting again at
these marks. On each intervening arc the preliminary and
new traces have the same endpoints and a single jump.
The shifts sum to at most \(2(1.41)\) by the triangle
inequality against the mean profile. In particular the
neighborhoods still have their original labels. Use the
new trace \(T\) and its own minimizing tripod \(Y\) from now on.

### The two shells

Use the positive signed mixed integral of
[STX1 (1)](THREE_CELL_SIGNED_TRANSFERS.md#charging-by-source-and-target)
on crossing pairs through displacement 20. The kernel is
bounded by the product of the radial densities \(\phi(t)\)
in the two offsets from \(H\). Measure shell masses with
these densities times arclength. For a relevant pair the
angular separation measured at \(H+40\) is below 21, by the
chord at \(H-20\). Hence pairs crossing a mark have both
angles in its radius-24 neighborhood. Their total contribution
is below \(.0013^2\) plus the negligible radial truncation error.

In detail, split indicator differences as
\[
                         A-Y=(A-T)+(T-Y).
\]
Bound the positive part of the half dot product term by term.
On mark arc \(i\) with end labels \(j,k\), each principal
direction \(j\to k,k\to j\) of \(A-T\) has total mass over
both shells at most \(u_i\), the smaller matching half-error
of RSO1, by the STX1 transfer argument. Transfers to the
third label have total at most \(b_i\) there. Write
\(B=\sum b_i\). Then \(1.4\sum u_i^2+.87B\le D\).
These mass bounds include all angular subsets by domination
by the mean profile as in SRB1 (3), apart from a common
omitted mass below \(4\pi b\exp(-400)\).

For \(T-Y\) the sweep at jump \(i\) uses opposite directions
in the two shells, each of mass at most
\[
 \delta_i=1.003 f\,|d_i^\perp\cdot z|/\sqrt{1-|z|^2},\qquad
 \|\delta\|_2\le d=1.003 f\sqrt{3/2}\,(.205)/\sqrt{1-.205^2}
\]
by STX1, where \(d_i\) are the regular spoke directions.
The sweep lies within five length units of that jump at
\(H+40\), hence cannot meet a pair crossing a mark.
This also justifies the preceding charge for those pairs.

For the remaining pairs work separately on each mark arc.

* Equal principal directions contribute at most \(u_i^2/2\)
  in all, using the product of the two masses at fixed sum
  for each direction. Opposite directions cost zero.
* Two sweeps cost zero. Principal against sweep costs at most
  \(2u_i\delta_i\) using only equal directions.
* Each transfer to the third label pairs positively with
  just one principal direction, with coefficient \(1/2\).
  Including the sweep this costs at most
  \(b_i(u_i+\delta_i)/2\). Two third-label transfers together
  cost at most \(b_i^2/4\).

Putting \(u(B)=\sqrt{(.218-.87B)/1.4}\) gives
\[
 I_+\le \tfrac12u(B)^2+2du(B)+\tfrac12B(u(B)+d)+B^2/4
                                  +.0013^2+10^{-27}<.163 .      \tag{5}
\]
The last allowance covers the omitted mass even multiplied
by ten. The maximum is bounded by the value at zero. Indeed
the first two terms are concave with derivative there
\(-.87/2.8-.87d/(1.4u(0))\), and the next two terms are
at most \(B((u(0)+d)/2+.218/(4(.87)))\). This proves PSC2
without requiring a binary profile anywhere on the circle.

## PSC3. Sector exclusion from a single negative projection

Use the splices of [SAH3](THREE_CELL_SECTOR_ANCHORS.md#sah3-four-comparisons-on-smaller-disks)
and write \(H\) for the current agreement radius about \(p\),
\(Q=qH\) for the support radius about the fitted vertex,
and \(E=\sqrt{J/H}\). Take \(q=1.21\) initially and
\(q=.93/.45\) thereafter. The weighted comparison is
\[
                   .99J\le8em+4.04I_++10^{-14}.                \tag{6}
\]
Indeed the projected weight through \(4b\) lies between .99
and 1.004, the vertex norm is below 9.001 and the gradient
coefficients 9.1 and .001 still suffice since \(4gb=.000354\).
Use the Hessian bound \(300e^2\), local mass cost \(.61e\)
and the same tails at 11 and 32 as in SAH3. The supports
and vertex offsets are within \(2b\) in noise coordinates.

At a winner of a label outside its model sector take the
incident ray farther in angle from the point relative to
the vertex. Its forward projection is at most minus half
the distance to the vertex. Moreover the distance to the
violated half-plane of the nearer ray is at least
\(\sqrt3/2\) times the distance to the sector. Indeed if
the angular distance from the bisector is \(\beta\in[\pi/3,\pi]\),
the ray angles relative to the point are \(\beta\pm\pi/3\).
For the nearer ray the half-plane distance equals sector
distance until \(\beta=5\pi/6\), and thereafter the sine
is at least \(\sqrt3/2\).

Suppose sector distance exceeds \(.096H\) in \(B_{.96H}(p)\).
The whole radius-\(.04H\) disk has negative projection on
the chosen farther ray. In this frame the label is outer.
Its reference boundary on negative sections has slope of
absolute value \(\sqrt3\), so half-plane distance is half
the horizontal discrepancy. The sorted threshold moves by
at most \(2F\). On sections from the anchor through zero,
except where \(D_s>3\cdot10^{-5}H\), PSC1 gives
\[
 F/H\le
 \frac{55E}{\sqrt q H}+\frac{1310E^2}{qH}
 +\sqrt{.52q/.046}\,E+114E^2+\sqrt{.00045/H}+.00066
 <.096\sqrt3/2-.04 .                                          \tag{7}
\]
Below the anchor, on sections with both errors below one,
the thresholds move by at most one by the margin argument.
Thus the sorted outer label misses the disk away from the
exceptional sections. By (7a) of RSO3 its actual area in the
disk divided by \(H^2\) is at most
\[
             .08(34000/H+20)E^2+\sqrt{1.6}\,E/H .
\]
This is below \(\alpha(.04)^2\) using \(\alpha=.008,.06,.15\)
from radii 55, 130, 300 respectively. Use RSO3 and the SAH2
slope .51 from 62. The simultaneous tests below include
these inequalities. Hence the vertex offset is below
\(.111H\) and all ties through \(.96H\) are within \(.222H\)
of \(p\).

Take four recuts with \(H'=.45H\), sections on
\([.58H,.80H]\) and cap radius \(.84H\) about the old vertex.
Use [TRF (8)–(10)](THREE_CELL_TRANSVERSE_REFITTING.md#a-smaller-comparison-from-three-independent-cuts)
with SAH3's right pinning and \(.001H\) exclusion. The center
bounds divided by \(EH\) are
\[
 \begin{array}{ll}
 \sqrt{(q-.58)/.046}+114E+\sqrt{15000}/H+22000E/H<4.6
                                                   &\text{initially},\\
 \sqrt{(q-.58)/.178}+27E+\sqrt{44000}/H+44000E/H<3.3
                                                   &\text{thereafter}.
 \end{array}
\]
The second uses [RTR2 (4)](THREE_CELL_RADIAL_TRACE.md#pinning-the-center-from-the-right)
on binary sections. At zero cut use rigidity as there.
The slopes are at most \(8E,6E\), respectively. Throughout
\(E<.007\), so vertex motion is below
\(2(4.6+.80(8))EH/\sqrt3<.09H\). The new support radius is
at most \(.93H\) and \(.58-.111>.45\).

Each parent has \(H>3400\), so \(11/H<.004\).
Mixed pairs are inside the observation disk by
\(.84+.111+.004<.96\). At the circular crossing the interior
point has distance from all old rays at least
\(\sqrt{.836^2-.80^2}H>.22H\), exceeding both sector error
and ray motion. Flat crossings remain forward and binary in
the observed region. Every new forward coordinate above
\(.57H'\) on the actual part implies an old one above
\((.57(.45)-.09-8(.007))H>.096H\). This excludes the spectator
on the full forward sections of the next splice.

Use the [STX2 lag and sorting bounds](THREE_CELL_SIGNED_TRANSFERS.md#combining-all-the-lags-before-cauchyschwarz)
with the radius-11 exclusions of SAH3. The first and subsequent
available fractions \(D\) and mismatch coefficients \(c\) are
\[
 \begin{array}{ll}
 D=.219-1800E^2,&c=\sqrt{40/D}+\sqrt{21/D}+6.4+560E/D,\\
 D=.219-900E^2,&c=\sqrt{10/D}+\sqrt{4.14/D}+4.8+103E/D .
 \end{array}
\]
The binary cells have the required room since \(.01H>23\).
The three independent choices give \(4.04I'_+\le3.03c^2E^2\).

### Simultaneous verification

Partition \([a,b]\) into intervals \([l,u]\) of length 250.
Start with \(P=4.04(.163)\) bounding the mixed term in (6).
At each stage use
\[
 R(A,B,x)=(.99-8Bguq)x^2-8Aguq^{3/2}x,\qquad
                       C=(P+10^{-14})/l .
\]
Here \(ql>3000\). By (4) and (6), \(R(15.4,500,E)\le C\).
The test \(R(15.4,500,\sqrt{.0007q})>C\) gives \(J<.0007Q\).
Next \(R(3.1,332,\sqrt{.0001q})>C\) gives \(J<.0001Q\) by
(1). Only then take the positive root of \(R(3.1,276,x)=C\)
as upper bound for \(E\). Check (7), the area and the motion
tests with this bound and \(H\ge l\). Before the terminal
stage replace \(P\) by \(3.03c^2E^2\) using the upper bound,
and multiply both interval endpoints by .45.

At the last stage \(E\sqrt u<.067\). The radius-five exact
conditional observation at every tie in the final \(.96H\)
disk lies in the actual part, with probabilities above .33
and inversion bounds \(2f\sqrt{14}(.067)^2/(1-g^2/4)^{3/2}<.015\).
Thus [MO1 and MO3](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk)
give regularity with common orientation. The TRF degree test
gives absolute degree one by sector exclusion on the boundary.
Since \(.222<.96(.45)\), uniqueness passes through all the
preceding disks. This proves PSC3 by \(.96a>36000\).

## PSC4. Contact and transfer

Use SAH4 through \(e=5\cdot10^{-10}\). For the added band
take a balanced planar maximizer satisfying the right contact
test \(S'_r(A)\le S'_r(T)\) at fixed shapes. Use the clipping
of [STX3](THREE_CELL_SIGNED_TRANSFERS.md#stx3-interactions-at-every-separated-junction)
at \(a_0\in(8.90,8.91)\) with junction weight \(W\) through
\(a_0+16h\), clipped perimeter \(P\), mass error \(m\),
\(P_*=3f/2\), and \(Y\) the larger of linear regret and tilt.
Put \(d_0=36000e\). We obtain
\[
             W\le f^2+10^{-16}/h+2020Y/d_0 .                   \tag{8}
\]

Indeed repeat [SAH4 (8)–(9)](THREE_CELL_SECTOR_ANCHORS.md#packing-across-different-scales)
with \(\tau=.6\sqrt{d_0}<.0045\). The disjoint rim disks of
radius \(d_0/2\) beyond 8.84 cost at most \(10^{-16}/h\)
using \(e>5\cdot10^{-10}\). For the other centers take a
nearest partner at distance \(s\) if \(s\le2\tau\) or if
the center lies in \(B_{.1}\) and \(s\le.2\). The two disks
of radius \(.12s\) have radius above \(4300e\). The first two
rows of the SAH4 winner table still give fraction .25 with
this minimum, by the same [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
test from 200. Thus [CSX1](THREE_CELL_CROSSING_STRIPS.md#csx1-exits-on-crossing-lines)
and SAH4 (9) give total weight below \(1820Y/d_0\).
At most one unpaired center in \(B_{.1}\) remains. For
the others the disjoint radius-\(\tau\) disks have radius
above \(90000e\), giving fraction .20 by row three with
this reduced minimum. Each costs at least
\((\sqrt3/20-.0045)(.20)(.95)\tau^2\rho(p)\) in regret,
so their total weight is below \(200Y/d_0\). This proves (8).

The preliminary packing now uses radius 17900 in noise units,
since \(2(17900+32)<36000\) and \(.99(6f(17900)-661)>41500\).
Thus \(hW<.48/41500\), the interior perimeter is below .61,
and the six incident cross terms on the initial squares of
side \(16h\) can be kept as in SAH4. With exactly its coefficient
\(0<\kappa=(3f^3-C_*/h)/f^2<.49\), we have
\[
 P-P_*+12m^2\le
 \epsilon=1.6\cdot10^{-14}+\kappa h(W-f^2)+1000h^2W .           \tag{9}
\]
The multiplier is still \(1-10000h^2-10^{-55}\). The seam,
mass and multiplier together cost below \(1.5\cdot10^{-14}\).
The quadrant tail fits in the quadratic term as
\(h>4.99\cdot10^{-10}\).

Use [CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and the SAH4
translated support test. For first Hermite deficit \(D\),
linear regret \(L\) and traceless norm \(y\),
\[
 0\le D\le200\epsilon/11,\quad L\le14D,\quad
 D=(2P_*-L)L-y^2,\quad L\ge(t-.09t^2)y^2-10^{-18}
                      \quad(ty<.08).
\]
The slack in (9) gives \(\epsilon\ge10^{-15}\). Using
\(y^2\le2P_*L\) for the domain and \(L\le14D\) in the coefficient,
first \(t=1.8\) gives \(D+.01\epsilon\ge.52L\), hence
\(Y\le36\epsilon\). Next \(t=4.5\) gives
\(D+.01\epsilon\ge.82L\), hence \(Y\le24\epsilon\).
Substitution of (8) in (9) returns a coefficient at most
\(24(.49+1000g)2020/36000<.67\), giving \(Y<1.3\cdot10^{-12}\).

The weight aside from the single possible survivor is below
\((10^{-16}+2020Y/36000)/h<\rho((.1,0))\). The radius-.03
and .04 tests in SAH4 still bound winner gaps by .08 on
\(B_1\) and .136 on \(B_{4.51}\). Hence the [STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md)
covering argument gives existence inside \(B_{.1}\), and
there are no further junctions through radius 4.51.
The radius-\(10^{-6}\) disk is above \(660e\), giving area
fraction above .14 by the .54 slope from 200. Its projection
has length at least \(.07\cdot10^{-6}>2Y/.14\), sufficient
for the same strip of length .000059 in
[SRB5 (7)](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip).
Since \(\sqrt{2Y}(\sqrt{8.01}+\sqrt{2.33})<.000059\), this
excludes a gap of .0000605 on \(B_{.1}\). The junction lies
within .00007 of the origin.

As \(2.5/r+2<4.51\) and \(2.5(\sqrt3/2-.01)-2>.136\),
the [AS4](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
starting wedges and pure balls of SAH4 are available. The
same propagation and PRJ2 exclude further junctions through
radius 21. Thus [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md)
gives the centered simplex without any two-step assumption.
By [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
a strict or equality failure outside the orbit would produce
a nonsimplex maximizer at such a contact. This proves PSC4
since \(g^2/2=1.125\cdot10^{-18}\). The
[fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply, with no uniform power width claimed up to one.

## Checks and limitations

Run with assertions enabled and python-flint installed

    python3 check_three_cell_paired_sector_changes.py
    python3 check_three_cell_sector_anchors.py
    python3 check_three_cell_signed_transfers.py
    python3 check_three_cell_shared_radial_budget.py
    python3 check_three_cell_crossing_strips.py
    python3 check_three_cell_moment_orientation.py
    python3 check_three_cell_radial_sorting.py

The [directed arithmetic](check_three_cell_paired_sector_changes.py)
checks scalar margins and all four recuts. The geometric
comparisons and transfers remain subject to mathematical review.
The [open unrestricted interval](THREE_CELL_COVERAGE.md)
is \((.9335,1-1.125\cdot10^{-18})\).

The preliminary test (4) still pays for a full projection.
Removing it would require an estimate uniform in \(J/Q\), or
an anchor that can be found even with a large exceptional set.
In (5) the sweep against a principal transfer is still charged
using its entire opposite-shell mass. A bound on that mass
conditioned on its position relative to the jump could reduce
the cost of fitting the first tripod.
