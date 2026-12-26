# Transport along a pair direction and refitting with large slice errors

Let \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2}\), and put \(g=2\cdot10^{-17}\).
Use the adjusted scores and the distinction between triple ties and
genuine junctions in [STT1–STT3](THREE_CELL_SEPARATED_TRIPLE_TIES.md).
The following statements concern ordinary measurable partitions.

* **STR1.** A wrong label on a disk must either persist in a strip or
  pay for an interface pointing against a prescribed direction.
  Equation (1) gives a quantitative bound for any finite-perimeter
  triple on the strip. Its cost involves both linear regret and tilt.
* **STR2.** For a compact change of a Euclidean tripod inside a disk
  of radius \(Q\ge196000\) about its vertex, with unit Gaussian
  displacement and ordered relative cut \(J\), the changed area is at
  most \(20.2Q^{3/2}\sqrt J+8800QJ\). The estimate on heavily
  disordered slices in (2) also controls where one may cut again.
* **STR3.** For \(0<e\le g\), all adjusted triple ties of a balanced
  planar three-cell global maximizer in \(B_{15.5}\) are regular
  and distinct ones are farther than \(2\cdot10^9 e\) apart.
* **STR4.** For every \(d\ge2\) the regular simplex cylinder uniquely
  maximizes balanced three-cell Gaussian noise stability, up to the
  usual symmetries and null sets, for
  \[
                          1-2\cdot10^{-34}\le r<1 .
  \]
  The balanced low-influence voting bound follows at each fixed rate.

A disk test alone charges linear regret of order the cube of the
score gap. The strip estimate gives a quadratic scale when tilt and
regret have a common bound. For separation, a second distinction is
important. A badly sorted slice can have arbitrarily large error at
bounded cost. To control the fit and the next cut simultaneously we
count the slices with large errors, then charge differences **within**
short intervals containing enough well sorted slices.

We use [integrated lags IL1–IL3](THREE_CELL_INTEGRATED_LAGS.md)
and [transverse refitting TRF1–TRF2](THREE_CELL_TRANSVERSE_REFITTING.md).
The stable-set estimate of
[Cinti, Serra and Valdinoci, Theorem 1.19](https://arxiv.org/abs/1602.00540)
concerns one set for a translation-invariant kernel subject to their
conditions (1.3)–(1.7). Here all three labels can vary, and both
the midpoint density and the mass constraint enter the comparison.

## STR1. Strip estimate

In a regular centered frame with vertices \(c_i\) at pair distance
one use the [TI1 conventions](THREE_CELL_TILT_INVERSION_COMPARISON.md).
Let \(P,\mathcal T,L\) bound the Gaussian interface perimeter, tilt
and linear regret in the region under consideration. For \(i\ne j\)
take the unit vector \(v\) with
\(c_i\cdot v=c_j\cdot v>c_k\cdot v\), \(k\) the remaining label.
Assume \((c_j-c_i)\cdot p\ge d>t>0\). Suppose the region contains
the swept disk \(B_t(p)+[0,s]v\), \(s>0\), on which the planar
Gaussian density is at least \(\rho_0>0\). Then
\[
  \frac{|A_i\cap B_t(p)|}{2t}
       \le \frac{1}{\rho_0}
          \left(\sqrt{2P\mathcal T}+\frac{L}{s(d-t)}\right).          \tag{1}
\]
Indeed on an interface with label \(l\) the normal \(n_{il}\)
points into \(i\). As \((c_i-c_l)\cdot v\ge0\), the negative
variation along \(v\) is bounded by the integral of
\(|n_{il}-(c_i-c_l)|\). On the swept disk this is at most
\(\sqrt{2P\mathcal T}/\rho_0\) by Cauchy–Schwarz. On a line in
direction \(v\), for almost every starting point in the disk,
the indicator is bounded by its mean on the next length \(s\)
plus all its downward jumps on the swept chord. Integrate over
the starting chord of length at most \(2t\), and then over the
transverse coordinate, using BV slicing as in TI1. The integral of
the mean costs at most \(2t/s\) times the swept area of label \(i\).
The \(j\)-over-\(i\) gap there remains at least \(d-t\), proving (1).

In particular, at a winning point with disk area at least
\(\alpha t^2\), putting \(t=d/2\) yields
\(\alpha\rho_0 d^2/4\le d\sqrt{2P\mathcal T}+2L/s\).
For bounded \(P\) and fixed positive lower bounds on \(\alpha,\rho_0,s\),
this gives \(d=O(\sqrt{\mathcal T+L})\) whenever the disk hypothesis
holds at that radius. The argument allows arbitrary junctions along
the strip.

## STR2. Counting large sorting errors

Use the full fibers in any one ray frame of IL1. Write \(c_s,q_s\)
for center and half-width, \(\delta_1,\delta_2\) for the two outer
sorting errors and \(S_1,S_2,C,W\) for the four slacks of
[QJ10](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md).
We claim
\[
      |\{s:\max_i\delta_i(s)\ge10\}|\le240J.                       \tag{2}
\]
For a single binary fiber let \(E_f\) be four times the inversion
integral with deviation \(1/\sqrt2\) as in IL1. A mismatch of
at least ten from its matching step forces \(E_f\ge.15\).
Indeed if \(E_f<.15\), the half-unit cell occupancies \(w_j\) of
the [absolute sorting proof](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md#an-absolute-sorting-estimate)
satisfy \(\sum(1-w_j)w_{j+1}\le5E_f<.75\).
Each summand dominates \(w_{j+1}-w_j\). After the first occupancy
below .12 all occupancies are below .88. Use a descending step
at that first cell's left endpoint. Outside the two cells meeting
the step the mismatch is at most \(.5(5E_f)/.12\), by charging
each hole to its right neighbor before the step and each excess
to its left neighbor afterwards. The two cells cost at most one.
Matching total mass costs at most the mismatch again, giving a
total below ten. Reflect for a right halfline.

Use tangential lag \(l\in(0,.32)\). If both threshold shifts are
at most 1.05 in magnitude, the number of bad ends of this pair
is at most
\[
       \frac{2\sqrt2\exp(1.05^2)}{.15\phi(.32)}(S_1+S_2)
\]
by the positive Gaussian form used in IL1, where \(\phi\) is the
standard normal density. Otherwise write \(u,v,d\) as in IL1 (3)
for center, width and clipped width differences. If \(v>.80\),
take \(j=.80/\sqrt3-.32<d\) there to obtain
\(W\ge6\phi(.32)\phi(.80)j^2\). If \(v\le.80\) we have \(u>.25\)
and \(C\ge2\phi(.32)\phi(\sqrt{.80^2+.25^2})\,.25^2\).
In either case \(240(.64)(C+W)>2\). The coefficient for the good
shifts is also below \(240(.64)\). Each fiber is counted with
weight .64, proving (2).

Now set \(F=\max(|c_s|,|q_s-q_Y(s)|)\). Its positive increment
is at most \(\max(u,\sqrt3d)\). In the small-increment case of
IL1 (3) the two squares are separately paid by \(C,W\). All
other cases there still apply. Thus use IL1 (2) with \(A=1\)
and \(B=740\), and the same \(k=.23\exp(-2l^2)\).
The mismatch after sorting is at most \(2F\) since
\(|c+x|+|c-x|=2\max(|c|,|x|)\). On the exceptional fibers in (2)
charge the full diameter for the original change. Elsewhere the
sum of the two squared errors integrates to at most \(160000J\)
by IL1 (5). For \(Q\ge196000\) the changed area \(m\) therefore obeys
\[
 m\le 2\sqrt{\frac{(2Q+1)^3 J}{3(.0265)}}+4000(2Q+1)J
        +480QJ+\sqrt{640000QJ}
 \le20.2Q^{3/2}\sqrt J+8800QJ .                                \tag{3}
\]

For [one-sided binary removal MF7](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md#convert-the-gain-bound-into-area-closeness)
use both orders on \(0<l<2\) with
\(k(l)=2\phi(l)\phi(1)\). The slice cost dominates
\(Z=k(l)\min(|\Delta F|^2,|\Delta F|)\) for the added normal
length \(F\). Use IL1 (2) with \(A=1,B=1/k(2)\), changing the
lag endpoint and extra unit there to two. The moment is
\(M=2\phi(1)(\Phi(2)-1/2-2\phi(2))\), and
\(\|a\|_\infty=2\phi(1)^2/M\). For a disk of radius
\(H\ge2.25\cdot10^9\) and binary gain \(J_b\) this gives
\[
                  m_b\le\sqrt{15.1H^3J_b}+54H J_b .            \tag{4}
\]

## STR3. Refitting about a tie

Fix a proposed tie \(p\in B_{15.5}\) and use noise units of
length \(e\) about \(p\) as in TRF1. Put
\(a=2.25\cdot10^9,\ b=2.1\cdot10^{10}\).

### Winner disks and comparisons

For each winner at a point of norm at most 16 the following are
lower bounds on its ordinary area in a disk of **physical** radius
\(t\) there.

| Radius range | Area |
| --- | ---: |
| \(16000e\le t\le.0004\) | \(.26t^2\) |
| \(3000e\le t\le.002\) | \(.20t^2\) |

Indeed [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md) still gives price
span below \(.30h\) and a winning score above .331. As in IL2
use [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
with log bounds \(-17t\) through displacement five and
\(17t+.0001|z|\) everywhere above. Take \((l,u)=(.993,1.007)\)
and \((.966,1.035)\) respectively. Use the same outward coefficient
.411, start at 200 with \(D=.84\) and restart at 300 with \(D=1.36\).
The quadratic lower bounds give the table.

The volume cost is still at most \(1.5e\) times the mass change
in total variation by [STT, replacement](THREE_CELL_SEPARATED_TRIPLE_TIES.md#a-replacement-bound-and-winner-disks).
In [TRF (1)](THREE_CELL_TRANSVERSE_REFITTING.md#normalization-and-comparisons)
use \(a\le R\le204b+1000\). The unweighted disk cut is at most
\(3.352R\), since the ratio differs from one by at most \(16eR\)
through displacement 32 and is everywhere below \(\exp(130)\).
The same \(120eR^2+10^{-99}\) improvement bound holds by
\(2(3.352)16+1.6\pi<120\).

For a splice in \(B_Q(o)\) with \(196000\le Q\le2b\) and
\(|o-p|\le2b\), normalize at the tripod vertex \(o\). The projected
midpoint weight in TRF (2) lies between .99 and 1.01 with Lipschitz
bound \(16e\) by the Gaussian exponent. The projected argument
is within \(4b\) of \(o\). In the general
[EP2 bound](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md#relative-gaussian-pinning-beyond-the-cubic-launch-scale)
retain \(\mathbb E|Z|=\sqrt{\pi/2}\) for a standard planar normal.
The quadratic transfer and linear score error cost at most
\(16e\sqrt{\pi/2}\,m\) each. Including the mass cost \(1.6em\)
gives, with the mixed mismatch integral \(I\) of IL2 (7),
\[
                     .99J\le42e m+4.04I+10^{-49}.              \tag{5}
\]
The mixed tail through displacement 32 and beyond has the TRF
bound with \(Q=2b\). The weight projection changes only pairs
of displacement at least \(2Q\).

### Starting scale

Use [the TRF first fit](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range)
with the following parameters. The variation and integrated shell
bounds \(4.21R,350L,98L\) hold since \(2.4(3.352)<8.05\).
Search first on \([17b,204b]\) with shell threshold \(5\cdot10^7\).
The variation is below 4.9 at some acceptable \(q_1\) by the
ratio 12. For acceptable radii \(q\ge b\) the filling coefficient
increase is below .020 by
\[
  \frac{2\phi(0)80+10^8+1}{2\phi(0)b}
    +\frac{120g(204b+1000)}{2\phi(0)}<.020 .
\]
Thus \(3.67q_1\) suffices for the search on \([b+100,q_1-50]\)
with variation threshold 3.92. At the infimum use coefficient
3.02, and subtract the intervening variation as in TRF. The result
is at most \(3.02(b+140)+3.92(350)q_1/(5\cdot10^7)<3.03b\).
As \(3.03/3.72+98/1350<1-a/b\), this supplies \(H\in[a,b]\)
with at most three jumps and mixed integral at most 1430 including
the incidence allowance.

In the default and chord cases \(J_b/H\le\xi=120gb+5900/a\).
By (4), \(\sqrt{15.1\xi}+54\xi<.26(.35)^2\). This contradicts
the first winner bound on the \(.35H\) disk for a missing label
in a default fit. Twice this cost contradicts the same bound on
the \(.9H\) disk for a chord. Thus the fit is a tripod with
\(Q=2H\). Put \(X=\sqrt J,\ E=X/\sqrt H,\ E_0=.0018\).
From (3) and (5), \(E<E_0\), since
\[
 (.99-84\cdot8800gH)E_0^2>
       42\cdot20.2\cdot2^{3/2}gH E_0+5800/H .
\]
Check the endpoints by concavity. The square coefficient is positive.

### Subsequent scales

Maintain the actual partition on at least \(B_H(p)\), with
\(Q\le2.05H,\ E\le E_0\). Shrink to \(H'=.56H\) until
\(H<350000\), so the last radius is at least 196000.
Use the sector argument of IL2 with winner disk radius \(.016H\)
and \(D_s\le2\cdot10^{-6}H\) in IL1 (4). Here \(D_s\) integrates
\(C+W\) over the preceding unit of lags. The height bound on
these fibers is below \((.0585-.016)H\), using \(s+Q\le2Q\).
For a winner farther than \(.0585H\) from its assigned sector
in \(B_{.984H}(p)\), take that label as an outer one. Its area
on the small disk would be bounded by
\[
 .032H(500000J/H+240J)+\sqrt{160000(.032H)J}
                   <.20(.016H)^2
\]
using (2) and the remaining squared errors in (3). The second
winner bound applies since \(.016H\ge3000\). Thus the vertex
offset at \(p\) is below \(.068H\) by \(2(.0585)/\sqrt3<.068\).
All triple ties in \(B_{.96H}(p)\) lie within \(.136H<.96H'\)
of \(p\).

Use [TRF (8)–(10)](THREE_CELL_TRANSVERSE_REFITTING.md#a-smaller-comparison-from-three-independent-cuts)
on \([.635H,.86H]\) with cap radius \(.912H\). Exclude
\(D_s>1000J/H\), costing length at most \(.001H\). For \(J=0\)
use QJ6 directly. Otherwise the center-only version of IL1 (4)
gives \(|c_s|\le15\sqrt{JH}\), using \(s+Q\le3.05H\).
For any three retained sections the fitted slope has magnitude
at most \(24E\), and the vertex moves less than \(.075H\)
by \(2(15+.86\cdot24)E_0/\sqrt3<.075\).
The next domain contains \(B_{H'}(p)\) since \(.635-.068>.56\),
and \(Q'=1.01H<2.05H'\) suffices. Mixed pairs through distance
20 remain in the observation disk by
\(.912+.068+.0002<.984\). On the circular crossing the distance
to each ray exceeds \(.29H\) by \(.911^2-.86^2>.29^2\),
more than either the sector error or the ray motion. The flat
cuts have positive forward coordinate in both frames throughout
the crossing region, with the spectator absent by sector inclusion.
Thus TRF (9) applies without a width restriction.

Partition each tangential axis into half-unit cells. Call a cell
bad when over four fifths of its length has some \(\delta_i\ge10\).
By (2) the bad cells have total length at most \(300J\). Exclude
their 20-neighborhoods in selecting a section. On each remaining
cell meeting the lag window there is length at least .1 where
both errors are below ten. For each point compare with that
subset. An excess \((\delta_i-11)_+\) is bounded by the
corresponding \(\Psi\) of the difference, with
\(\Psi(z)=\min(|z|,z^2)\). By TRF (4) integrated over both
orders the total excess costs at most \(10(2)1800J=36000J\).
Between .04 and 11 use
\((\min(x,11)-.04)_+\le25\min(x,1)^2\) for \(x\ge0\), costing
\(40000J\) by IL1 (5). The sum capped individually at .04 has
squared integral norm at most \(208J\).

The remaining section length exceeds \(DH\) if
\(.225-.001-81(300)E^2>D\). Averaging as in IL2, the center
differences cost at most \(\sqrt{271/D}\,E+6100 E^2/D\)
by splitting the lag into equal steps of length at most one.
The slope costs at most \(48\phi(0)E\). Thus each section can
independently be chosen with averaged mismatch at most \(C_1E\),
\[
     C_1=\sqrt{208/D}+82100E/D+\sqrt{271/D}+20 .
\]
The product bound \(I'\le3(C_1E)^2/4\) applies as in TRF.
The square coefficient from (3) and (5) is at least
\(.99-42(8800)(1.01)gb>.83\). Hence
\[
                  X'\le1050gH^{3/2}+B E,\qquad
                  B>\sqrt{3(4.04)/(4(.83))}\, C_1             \tag{6}
\]
with the following choices. The first coefficient absorbs
\(10^{-24}\) for the tail.

| Upper bound on \(E\) | \(D\) | \(B\) |
| ---: | ---: | ---: |
| .0018 | .14 | 2250 |
| .0000231 | .22 | 190 |

Initially \(N=X/(gH^{3/2})\le40100\). After every step we have
\(N'\le11500\). Indeed
\(1050+BN/\sqrt H<11500(.56)^{3/2}\) first with \(H\ge a\)
and \(B=2250\), then with \(N\le11500\) and either
\(H\ge10^8,\ B=2250\) or \(H\ge350000,\ B=190\) for smaller
parents. The small row is available there since
\(E\le11500g10^8<.0000231\). This also preserves \(E\le E_0\)
for small parents, and for large ones use
\(1050gb+2250E_0/10^4<E_0\sqrt{.56}\).

At termination \(X<11500g(350000)^{3/2}<.000048\).
The [common orientation argument](THREE_CELL_TRANSVERSE_REFITTING.md#a-common-orientation-on-the-last-disk)
uses \(X<.000057\), full fibers, and the radius-five windows in
the actual part of the splice. The conditional kernel errors
\(1000e\le2\cdot10^{-14}\) and price error fit the same score
and gradient margins with tail cutoff \(5-10^{-12}\).
The sector exclusion omits every lowest linear label on the
\(.96H\) circle about \(p\), so absolute degree one and the
common sign give a unique regular zero there. Nesting takes
uniqueness back to the starting disk. Since \(.96a>2\cdot10^9\),
this proves STR3.

## STR4. Locating the junction at contact

For \(e\le4\cdot10^{-19}\) use IL3. On the additional band
consider an actual balanced planar maximizer with
\(S'_r(A)\le S'_r(T)\) at fixed shapes. Apply the clipping and
packing argument of [STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md#from-separation-to-a-single-junction-at-a-contact)
as in IL3. Here are the modified estimates.

With \(h>3.99\cdot10^{-19}\) clip at a generic
\(a_0\in(15.40,15.41)\). By STR3 we have singletons at spacing
\(d_0=2\cdot10^9 e\). Write \(W\) for the sum of their planar
Gaussian densities through radius \(a_0+16h\). For the clipped
partition use its polar frame and let \(Y=\max(L,\mathcal T)\).
The same path and window estimates in STT (2)–(3) give
\[
             P-P_*+12q^2\le .005h+11hW,\qquad
             Y\le257(.005h+11hW) ,
\]
where \(q\) is the Euclidean imbalance. The loop bound keeps
its Bessel interval, the kernel corrections use \(h\le g\),
and the seam divided by \(h\) is smaller. Here
\(P_*=3\phi(0)/2\), and \(\mathcal T=P-P_*+L\).

Cap the doubling of separations at .0008. A deletion with
partner distance \(s\) uses winner disks of radius \(.42s\)
within the first range of STR3, with each label area above
\(.045s^2\). The tilt charge in the radius-\(.921s\) midpoint
disk keeps density ratio .96 by \(\exp(-16(3)(.0008))>.96\).
The overlap 46 and dyadic sum still cost at most \(40000Y/d_0\).
The rim estimate uses \(15.40-4.5(.0008)>15.39\) and costs
below .001. At the final spacing take \(t=.0002\).
Centers of norm at least \(2t\) pay at least \(.7t\) per unit
area of their least linear label in disjoint radius-\(t\) disks.
That area exceeds \(.26t^2\), giving total weight below
\(8\cdot10^{11}Y\). At most one other center survives. Hence
\[
             W\le .161+(40000/d_0+8\cdot10^{11})Y .
\]
The coefficient returned to \(Y\) is below .11. Thus \(Y<550h\),
\(P\le P_*+Y<.6\), and outside the possible central survivor the
weight is below .03. At most one genuine junction lies in \(B_1\).

* On \(B_5\) a winner gap above .04 would cost at least
  \((.04-.002)(.20)(.002)^2\phi(5.002)\phi(0)>550g\)
  by the second disk bound of STR3.
* On \(B_1\) use (1) with \(d=.00006,\ t=.00004,\ s=.4\).
  The density in the strip is at least \(\phi(1+t+s)\phi(0)\).
  The right side of (1) is below \(1.95\cdot10^{-6}\), whereas
  the first winner bound gives a left side at least
  \(.26t/2=5.2\cdot10^{-6}\). Thus every winner has gap below
  .00006. The direct disk charge \((d-t)(.26)t^2\phi(1+t)\phi(0)\)
  alone would fall short of the \(550g\) budget.

As in STT2, omission of every lowest linear label on the circle
of radius .1 forces a genuine junction by the covering argument.
Every genuine junction in \(B_5\) lies first in \(B_1\), then
within \(2(.00006)/\sqrt3<.00007\) of zero by the two gap tests.
[AS4, uniform propagation](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
uses just the unchanged .04 gap test, PRJ2 and the internal cut
to exclude further junctions through radius 21.
[FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) forces the simplex.

A failure including a tie off the simplex orbit would supply such
a nonsimplex maximizer by [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)
and [Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583).
Since \(g^2/2=2\cdot10^{-34}\), this proves STR4.
The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply as in IL3. No power neighborhood uniform to \(r=1\) follows.

## Verification and limits

With assertions enabled and python-flint installed, run in this directory

    python3 check_three_cell_strip_transport.py
    python3 check_three_cell_integrated_lags.py
    python3 check_three_cell_transverse_refitting.py
    python3 check_three_cell_separated_triple_ties.py

The [directed arithmetic](check_three_cell_strip_transport.py) checks
scalar margins. The inherited checkers use their original parameters.
The arguments above supply the analytic steps and the extensions of
the earlier estimates. These are internal checks.

The [remaining unrestricted interval](THREE_CELL_COVERAGE.md)
is \((.9335,1-2\cdot10^{-34})\). Estimate (1) separates the
central location test from the more expensive local fitting step.
The latter still needs a first disk with small relative error and
a last disk with small absolute error in (6).
