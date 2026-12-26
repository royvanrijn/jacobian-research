# Signed label transfers and the cost of separated junctions

Let \(r\) be the Gaussian correlation and set
\[
 e=\sqrt{2(1-r)},\quad h=\sqrt{1-r^2},\quad
 g=10^{-10},\quad a=95000,\quad b=160000 .
\]
Use \(\phi,\Phi\) for the standard normal density and distribution,
\(f=\phi(0)\), and \(\rho\) for the standard planar density.

**STX1.** At any adjusted triple tie in \(B_9\) of an ordinary
balanced planar three-cell maximizer with \(0<e\le g\), there
is a comparison circle of radius \(H\in[a,b]\) in noise units
with sorting excess below .102 and a fitted regular tripod
with positive signed mixed integral below .15.

**STX2.** In this range the adjusted triple ties in \(B_9\)
are regular, and distinct ties there are farther than \(90000e\)
apart in physical units.

**STX3.** For \(10^{-11}<e\le g\), at a right contact the
clipping below has linear regret and tilt both below
\(2\cdot10^{-14}\). The only extra contact hypothesis on a
maximizer is \(S'_r(A)\le S'_r(T)\) at fixed shapes, where
\(T\) is the centered regular tripod.

**STX4.** In every dimension \(d\ge2\) the simplex cylinder is
the unique maximizer among balanced Gaussian triples up to
orthogonal maps, permutations and null sets for
\[
                         1-5\cdot10^{-21}\le r<1 .
\]
The low-influence voting bound follows at each fixed rate.

There are two uses of the three label directions. At a comparison
circle, we record both ends of each label change. This lets the
squared sorting errors enter the gluing estimate directly. At a
contact, we keep the interactions of different arms near **every**
junction before counting any of them. The resulting first-order
cost depends on the excess of total junction density over the
density of one central junction.

## STX1. A circle and its six transfer masses

We use [SRB1–SRB3](THREE_CELL_SHARED_RADIAL_BUDGET.md) with
new scales. Work in coordinates \(p+ex\) at the proposed tie.
As there, \(K(q)\) counts the ordered unit Gaussian cut on
pairs touching \(B_q\). The unconditional
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md) price and initial
posterior estimates apply by the three-ray bound and the binary
halfspace comparison. In particular every winning probability
is above .331 and the price span is below \(.30h\).
For replacements in disks through \(R=56b+1000\) the physical
radius is below .001. The total variation mass change is below
\(1/3\), so the SRB2 volume estimate costs at most \(.61e\)
per unit changed area after normalization at \(p\). The marginal
density ratio is at most \(\exp(.009)\), using the inward radial
displacement and the midpoint variance correction at the center.

### Choosing the outer filling

For \(2900\le q\le R\) through displacement 32 the midpoint
factor differs from one by at most \(9.3eq<.009\), using exponent
\(9.01eq(1+20/2900)\). Use the same global bound \(\exp(130)\)
and the tails of SRB3. Averaging the three constant fills as in
[TRF1](THREE_CELL_TRANSVERSE_REFITTING.md) gives
\[
 K(q)/q\le
 \frac{2f(4\pi/3)(1+9.3eq)+.61\pi eq+10^{-99}}{1-9.3eq}<3.405 .
\]
Flattening both cuts for an improvement costs at most
\(68eq^2+10^{-99}\), using \(2(9.3)(3.405)+.61\pi<68\).
In [WT1](THREE_CELL_WINNER_TRACE.md#the-common-excess-budget)
the integral of \(1-v_A\) is therefore at most \(8.18q\),
and the smoothed variation \(P(B_q)\) at most \(4.34q\),
or \(4.27q\) above \(a\), allowing the extra 40 in the
radius. We use these bounds up to \(56b+100\).

The area and flux proof of [RTR1](THREE_CELL_RADIAL_TRACE.md)
uses the row through physical radius .002 above \(3000e\).
The log bounds with coefficient 17 through norm 16 apply here
since the centers are within norm ten, displacements through
five add at most \(2.5e\) to the midpoint radius and the upper
tail exponent allowance is \(.0001|z|\) at displacement \(z\).
The first area row starts at \(130e\), as in SRB3.
Thus the width-three shell in WT1 still contains area above
\(.15q\) of each label. For the peak deficit \(D_p\) of the
three clocks, the integral per dyadic interval from 3000 is
below \(2(3(8.18)+9(8.68))/.15<1400\).
For circular variation \(V\) we have \(V\ge3-2D_p\).
Charge the first 3000 by 9000. The integrated shortfall from
three is below 45000 through \(56b+100\) (12 intervals), or
32000 through \(4b+100\) (eight intervals).

Write \(w=1.8b,\ B(q,T)=80+(2T+1+68gq^2)/(2f)\).
At confidence .99 or .92, the exterior error integrates to
at most 350 or 46 times the upper radius, respectively, by
[TRF (3)](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range).
A straight filling of length \(kq\) with at most four jumps
and exterior error at most \(T\) gives both \(K(q)/(2f)\)
and \(P(B_{q-40})\) at most \(kq+B(q,T)\) as in WT1.

1. On \([14b,56b]\) take .99 confidence and \(T=18000\).
   The variation bound \(4.27(56b)-3(14b)+45000\) is below
   \(4.9(42b-350(56b)/T)\). This gives \(q_1\) with at most
   four jumps and \(k\le3.65\) by TRF1.
2. On \([w,q_1-50]\) keep .99 confidence and take \(T=16000\).
   At both endpoints of the possible range of \(q=q_1\),
   hence throughout by convexity,
   \[
   3.65q+B(q,18000)-3w+45000
             <3.92(q-w-200-350q/T).
   \]
   This gives \(q_2\) with at most three jumps and \(k\le3\).
3. If \(q_2>8b+50\), replace it by such a radius on \([w,8b]\).
   If still above \(4b+50\), repeat on \([w,4b]\).
   For \((Q,L)=(56b,8b),(8b+50,4b)\) we have
   \(B(Q,T)+45120<.92(L-w-200-350L/T)\).
   The left side bounds the integral of positive excess above
   three through \(q_2-40\) before replacement, by subtracting
   \(3(q_2-40)\) and adding the shortfall.
4. On \([b+100,w-60]\) take .92 confidence and allowance 450.
   Integrate \(V+2D_p-3\) from 3000 through \(q_2-40\).
   It is nonnegative, with integral at most
   \[
       B(4b+50,16000)+32120<.84(w-b-200-46w/450).
   \]
   A repeated confident run of one label costs at least .84
   beyond the sum of the three ranges. Indeed for that coordinate
   there are two peaks at least .92 separated on both sides by
   values at most .08. In half the total variation one ascent
   between the global extrema pays the range and the extra
   excursion pays at least .84, by splitting at the extrema
   and counting variation in both directions. The sum of ranges
   is at least \(3-2D_p\) by RTR1. Thus even allowing missing
   labels we find \(q_3\) with at most three jumps and
   \(K(q_3)\le2f(3q_3+B(w,450))\).

### Sorting and fitting

Through \(w+1000\) we have \(16g(w+1000)<.001\).
The radial mass and lower cut proofs of
[CSX2](THREE_CELL_CROSSING_STRIPS.md#label-mass-on-average)
and [RSO2](THREE_CELL_RADIAL_SORTING.md#radial-probabilities)
apply with their original constants. In particular
\(K(q)\ge6fq-1300\) through \(w\). Use the full angular
kernel of SRB1 on \([a-20,b+20]\). Its excess in SRB1 (2)
has multiplier at least \(1-187/x\) by SRB3, hence integral
below
\[
 1.003\left(1301+450\log((b+20)/(a-20))+2f B(w,450)\right)<3075.
\]
Use two independent truncated half-variance displacements as
in SRB1. In its deficient-slice argument replace 10000 by 3700
and 5000 by 1850, since \(.999(.04(a-20)-9)-8f>3700\).
The coefficient 2.001 in the variance estimate still suffices.
Putting \(M=(1+40/a)^2(6f+3075/(b-a))\), some \(H\in[a,b]\)
has sorting excess at radius \(H+40\) bounded by
\[
 D\le(1+106/(a-20))(2.001M-1.001(6f-2\cdot10^{-12}))
                  +10^{-27}-6f<.102 .
\]
Here the marks of [RSO1](THREE_CELL_RADIAL_SORTING.md#sorting-on-a-circle)
use denominator at least \(.04(a-20)-48\).
The expected mismatch of the resulting three-arc trace is
below .96, including the tail \(4\pi b\exp(-400)\) when
passing to radial density \(\phi(t)\) on \(|t|\le20\).

With jump directions \(y_i\), the exterior error is at most
\(1.26(.96)\) by the normal tail ratio. Filling from a variable
vertex and comparing with the lower cut as in SRB3 gives
\[
 3-\min_z\sum_i |y_i-z|\le
 (1300+2f(60)+8)/(2fa)+68gb/(2f)=:\Delta<.75(.161)^2 .
\]
By [WT1](THREE_CELL_WINNER_TRACE.md#correcting-the-ray-directions)
the minimizer is interior since \(1+\sqrt{6\Delta}<\sqrt2\).
The three directions \(d_i\) from the minimizing vertex \(Hz\)
form a regular triple and the sum of lengths in units of \(H\)
is at most \(3-3|z|^2/4\) by SRB3. Thus \(|z|<.161\).

### Charging by source and target

For reference \(Y\) the fitted tripod put \(d=A-Y\) in
indicator coordinates and write
\[
 I_+=\int_{|x|\le H<|y|,\ |x-y|\le20}
          G(x-y)(d(x)\cdot d(y)/2)_+\,dx\,dy ,
\]
where \(G\) is the unit planar Gaussian. This is the term
allowed by [AG1](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md).
For a transfer \(i\to j\) from reference to actual label
record its mass in the two shells \(H+t\), \(-20\le t\le0\)
and \(0<t\le20\), integrating arclength against \(\phi(t)dt\).
Call the six-entry vectors \(m^-,m^+\), their sum \(m\), and
write \(S,T\) for the source and target marginal maps.

The positive pairing is at most half the sum of the indicators
of equal source and equal target. On crossing pairs the kernel
is bounded by the product of the two radial densities. Hence
\[
 I_+\le\tfrac12(Sm^-\cdot Sm^++Tm^-\cdot Tm^+)
 \le\tfrac18(|Sm|^2+|Tm|^2)\le\tfrac12|m|^2 .                \tag{1}
\]
The last step uses two possible destinations per source and
two sources per destination. Opposite transfers contribute zero.

First take the radial continuation of the trace for reference.
On mark arc \(i\) of RSO1 write \(u_i\) for the smaller matching
half-error and \(b_i\) for third-label mass. The two transfers
between the end labels have mass at most \(u_i\) each. One
side matches a single label's mass, and on the other side the
third label can only reduce the reverse transfer. The three
unordered pairs are distinct. All remaining transfers together
have mass at most \(B=\sum b_i\). Since
\(1.4\sum u_i^2+.87B\le D\), the norm is at most
\[
 \sqrt{2(D-.87B)/1.4}+B\le\sqrt{2D/1.4}
\]
by differentiation for \(D\le.102\). These estimates on the
mean profile at \(H+40\) dominate the actual shell masses
componentwise up to total error \(4\pi b\exp(-400)\), exactly
as in SRB1 (3).

For ray \(i\) let \(z_i=d_i^\perp\cdot z\). Its boundary moves
monotonically in angle with radius, sweeping opposite sides of
the radial jump in the two shells. The swept regions of distinct
jumps are disjoint by the quarter-turn separation and the speed
bound below. By the line derivative in
[ACE1](THREE_CELL_ANGULAR_CENTROID_EXCESS.md#mixed-pairs)
the swept mass on **each** side is at most
\[
 \delta_i=1.003 f |z_i|/\sqrt{1-|z|^2}.
\]
Indeed use the ratio \((1+20/H)/(1-20/H)\), denominator
\(\sqrt{(1-20/H)^2-|z|^2}\), and \(\int_0^\infty t\phi(t)dt=f\).
Each side adds transfers with just one new source, and the two
sources are different. Each source occurs at two jumps, so even
assigning all new targets adversarially the squared norm of
the additions is at most \(4\sum\delta_i^2\). This allows third
labels throughout the swept regions. Since \(\sum z_i^2=3|z|^2/2\),
(1) yields
\[
 I_+\le\tfrac12\left(\sqrt{2(.102)/1.4}+
       .161/\sqrt{1-.161^2}+10^{-30}\right)^2<.15 .
\]

## STX2. Five refits

Write \(J\) for the ordered relative cut of the splice against
its tripod, \(X=\sqrt J,\ E=X/\sqrt H\), now with \(H\)
the current radius of the disk about \(p\) on which the splice
agrees with the actual partition. For support in any radius-\(Q\)
disk, \(Q\ge6000\), the SRB2 (6) calculation still gives changed
area \(m\le15.4Q^{3/2}X+960QJ\). The interval of projected
support has length at most \(2Q\) regardless of its center.
For our splices
\[
                 .99J\le8em+4.04 I_++10^{-49}.                 \tag{2}
\]
Indeed use the two endpoint changes in SRB2 (4), retaining the
positive pairing in AG1. The physical vertex norm is below 9.001
and the projected midpoint factor on the radius-\(4b\) disk
in noise coordinates is between .99 and 1.001. The directional
gradient estimate uses 9.1 in place of 15.8, since \(4gb=.000064\).
The Hessian bound \(300e^2\) and the tail estimates through
displacements 20 and 32 are unchanged. Thus the area coefficient
is at most \(9.1(2f)+.005\sqrt{\pi/2}+.61<8\).
All supports below lie within \(2b\) of their vertex and the
vertices within \(2b\) of \(p\) in noise coordinates.

Initially \(Q=H\). With \(E_0=.0036\) we have
\[
 (.99-8(960)gH)E_0^2>8(15.4)gH E_0+4.04(.15)/H
\]
with room for the tail by checking \(a,b\) and using concavity.
Hence \(E<E_0\).

### Heights and motion

Use the ray coordinates and slacks of
[SRB2 (5)](THREE_CELL_SHARED_RADIAL_BUDGET.md#integrating-the-large-increments-with-their-lag-dependence).
For \(s>t,\ l=s-t\le L=1.35\), let \(u=|c_s-c_t|\),
\(w=|q_s-(q_t-\sqrt3l)_+|\) for sorted centers and half-widths,
\(Z=C+W\) for centering and width slacks.
With \(k(l)=\exp(-2l^2)/\pi\) we have
\[
          u+w\le\sqrt{2Z/k(l)}+64\exp(2l^2)Z .                 \tag{3}
\]
For \(m_0=\max(u,w)\le d=.25\) add the two small-increment
bounds of [MO2](THREE_CELL_MOMENT_ORIENTATION.md) to obtain
\(Z\ge k(l)\exp(-\sqrt3 l m_0-m_0^2)(u^2+w^2)\).
The shortfall of the square root is at most
\((\sqrt3 L+d)m_0^2\), covered by the linear term using
\(\pi(\sqrt3 L+d)\exp((\sqrt3 L+d)d)<48\).
Above \(d\) the SRB2 tangent bound gives
\(Z\ge .54 k(l)d(m_0-d/2)\). The right side of (3) then
pays \(2m_0\) at \(d\) and its linear term alone has slope
above two.

Maintain support within \(1.85H\) of the vertex, initially
by STX1. Use [IL1 (2)](THREE_CELL_INTEGRATED_LAGS.md)
for \(F=|c_s|+|q_s-q_Y(s)|\) whose forward increment is
at most \(u+w\). Put \(M=\int_0^L l^2 k(l)dl>.046\).
The averaging density \(p(v)=\int_v^L lk(l)dl/M\) is at
most \(\exp(-2v^2)/(4\pi M)\). On the support interval,
if \(\int_0^L Z(s,s-l)dl\le\lambda H,\ \lambda=4\cdot10^{-6}\),
then
\[
 F/H\le\sqrt{7.4/.046}\,E+600E^2+\sqrt{30\lambda/H}+112\lambda<.064 .
\]
Indeed apply (3) first to the average over length at most
\(3.7H\), then to the discrepancy from that average, using
\(\int p^2/k\le L/(4M)\) and \(\sup p\exp(2v^2)\le1/(4\pi M)\).
The final inequalities here and below are checked together
with the recursion.

Take a winner disk of radius \(.022H\) in noise coordinates.
A winner in \(B_{.978H}(p)\) farther than \(.086H\) from
its assigned sector would have area in that disk, divided by
\(H^2\), at most
\[
           .044(250000/H+20)E^2+\sqrt{20(.044)}\,E/H .         \tag{4}
\]
Indeed take its label as an outer one. The exceptional fibers
have length at most \(J/(\lambda H)\) by integration. On the
others charge that label's sorting error, using
[RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md#sorting-all-fibers-with-one-width-correction)
and charging the whole diameter above one. This is the sector
test of [STR3](THREE_CELL_STRIP_TRANSPORT.md). Expression (4)
is below \(\alpha(.022)^2\) with \(\alpha=.008\) from
radius 55 by RSO3 and \(\alpha=.03\) from 300 by the
CSX2 slope .54 from 200. Thus the sector error is at most
\(.086H\). The farthest sector has distance at least
\(\sqrt3/2\) times distance to the vertex. Hence the vertex
offset at \(p\) is below \(.1H\) and all ties through
\(.96H\) are within \(.2H\) of \(p\).

Take \(\sigma=.53,\ H'=\sigma H\), sections in
\([.635H,.83H]\) and cap radius \(.87H\) as in
[TRF (8)–(10)](THREE_CELL_TRANSVERSE_REFITTING.md#a-smaller-comparison-from-three-independent-cuts).
For the first cut remove sections with
\(\int_0^L Z(s+l,s)dl>1000J/H\), losing at most \(.001H\).
Apply SRB2 (5) to the absolute center increment from the
right as in [RTR2](THREE_CELL_RADIAL_TRACE.md#pinning-the-center-from-the-right).
Only \(1.215H\) to the right of the section can meet the support.
As above this gives
\[
 |c_s|/H\le\sqrt{1.215/.046}\,E+225E^2+
             \sqrt{15000}\,E/H+42000E^2/H<6.2E .
\]
For subsequent binary cuts use RTR2 (4) with its own
\(.001H\) exclusion and bound \(3.4E\) after division by \(H\).
Zero cut uses exact rigidity as in RTR2.
The slopes are at most \(10E\) and \(5.4E\), respectively.
Vertex motion is at most \(2(6.2+.83(10))E H/\sqrt3<.068H\).

The cap and halfplanes contain \(B_{H'}(p)\), since
\(.635-.1>.53\). The new support is within \(1.85H'\)
of the new vertex by \(.87+.068<1.85\sigma\).
Each parent has \(H>7490\), hence \(20/H<.003\).
Mixed pairs through 20 remain in the observation disk by
\(.87+.1+.003<.978\). On the circular crossing the interior
point has distance from every old ray at least
\(\sqrt{.867^2-.83^2}H>.23H\), exceeding the sector error
and the ray motion. Flat crossings have positive forward
coordinate in both frames and no spectator by the same
bounds. On the new actual part any forward coordinate above
\(.63H'\) gives old forward coordinate at least
\((.63\sigma-.068-10E_0)H>.086H\). Thus the entire next
splice is binary on those sections by RTR2.

### Combining all the lags before Cauchy–Schwarz

The first cut uses TRF (9). The center term averaged over
selected sections \(s\) and Gaussian lags \(v\) through 20
involves \(|c_s-c_{s+v}|\). Split into \(n=\lceil |v|\rceil\)
steps and change variable to \(l=|v|/n\). For each summand
translate the section variable to the right endpoint of that
step. Enlarging the translated set to the whole line bounds
the unnormalized integral by
\[
 \int_0^1 A(l)\int_{\mathbb R}|c_t-c_{t-l}|\,dt\,dl,\qquad
 A(l)=2\sum_{1\le n\le20,\ nl>n-1}n^2\phi(nl).
\]
Here the factors count the two signs, the steps and the
Jacobian. The resulting bounds are
\[
       \int_0^1 A(l)^2/k(l)\,dl<21,\qquad
       24\sup_l A(l)\exp(2l^2)<180 .
\]
For 1000 equal intervals take the active indices at the right
endpoint, the density at the left and the increasing exponential
at the right. Cauchy–Schwarz **in the section as well as the lag**
needs care after translation. For the square-root term keep the
translated indicators, with summed weight \(a(t,l)\le A(l)\).
If the original selection length is \(s_0\), then
\(\int a(t,l)dt=s_0 A(l)\). Thus \(\int a^2/k\le21s_0\).
Using SRB2 (5) and dividing by \(s_0\ge DH\), the center cost
is at most \(\sqrt{21/D}\,E+180E^2/D\).

In half-unit cells call a point bad if either outer error
\(\delta_i\) reaches one. Discard cells with more than half
bad points and exclude their 20-neighborhoods in selecting
a section. By RSO3 (7a) this leaves fraction at least
\(D=.194-3240E^2\), including the earlier exclusion.
The capped sum has squared integral at most \(40J\).
Excess up to nine costs at most \(180J\). For larger values
use the [SRB4](THREE_CELL_SHARED_RADIAL_BUDGET.md#large-deviations-of-a-full-fiber)
difference bound \(3S_i+36Z+8\) against the good subset of
length at least .25. Each unordered pair is used at most once
per error, so the remaining excess costs at most \(4(72)J\).
Including the slope, each averaged mismatch is at most \(cE\)
where
\[
              c=\sqrt{40/D}+\sqrt{21/D}+8+648E/D .
\]

On later cuts the two outer errors coincide. For this single
error the capped square costs \(10J\), hence take
\(D=.194-1620E^2\). Cells meeting the lag window are binary
since \(.005H>23\). Excess to five costs at most \(50J\).
On these cells the SRB4 shift calculation gives
\[
 |\delta_s-\delta_t|\le3S_i+2u+4f\le3S_i+12C+4 ,
\]
using RTR2 (3) at lag through .5, so \(u\le1+6C\).
Comparing to the good subset costs at most \(48J\) more.
With the binary center term of RTR2, take
\[
             c=\sqrt{10/D}+\sqrt{4.14/D}+4.4+103E/D .
\]

### Recursion and degree

Choose the three sections independently with these averaged
bounds. The ordinary mixed product in TRF bounds \(I'_+\)
by \(3(cE)^2/4\). Apply (2) with support disk radius
\(Q=.87H\) about the previous vertex. The square coefficient
after the area term exceeds .88 and
\(8(15.4)(.87)^{3/2}/.88<114\). Thus upper tests for
\(X'\) above \(10^{-8}\) can use
\[
             (X')^2\le115gH^{3/2}X'+(3.03/.88)c^2 E^2 ,
\]
where the extra unit absorbs the tail. For each initial interval
\([l,u]\) of length 500 partitioning \([a,b]\), start with
\(E_0\) and repeat five times, with \(T=115gu\),
\[
 E\gets \frac{T/2+\sqrt{T^2/4+(3.03/.88)c^2E^2/l}}{\sqrt\sigma},
 \qquad [l,u]\gets[\sigma l,\sigma u].
\]
The right sides used for \(c\) increase with \(E\). All bounds
stay within \(E_0\), every observation radius exceeds 3970,
and the terminal \(E\sqrt u<.03\).

At each tie in the final \(.96H\) disk the actual conditional
observation of [MO3](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk)
has its radius-five window inside the actual part. Probabilities
exceed .33 and inversions are bounded by
\(2f\sqrt{14}(.03)^2/(1-g^2/4)^{3/2}<.015\).
MO1 gives regularity and a common orientation. The TRF degree
test gives absolute degree one by exclusion of the lowest label
on the boundary. Since \(.2<.96\sigma\), uniqueness passes
through all preceding disks. Finally \(.96a>90000\).

## STX3. Interactions at every separated junction

Suppose \(10^{-11}<e\le g\) and \(S'_r(A)\le S'_r(T)\)
for a balanced planar maximizer. Clip to one exterior label
at a generic \(a_0\in(8.90,8.91)\). Write \(P_0\) for the
original Gaussian perimeter inside, \(P\) for the clipped
perimeter, \(m\) for the Euclidean distance of the clipped
masses from balance, \(P_*=3f/2\) and
\[
               W=\sum_{|p|\le a_0+16h}\rho(p)
\]
over genuine junctions. STX2 makes all these junctions regular
with spacing above \(d_0=90000e\).

### The excess weight

Use the nonnegative surface bound
[OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md)
in normalization \(h/(2f)\). The same-tag terms give at least
\[
      (1-10000h^2-10^{-55})P_0-3f h\exp(256h)W
\]
by [STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md#from-separation-to-a-single-junction-at-a-contact)
and [RTR4](THREE_CELL_RADIAL_TRACE.md#rtr4-charging-actual-ends-at-a-right-contact).
The loop exclusion there uses the larger disk of norm 16
and applies unchanged. Continue paths past the clipping circle
to a generic radius in \((8.95,9)\). Each incident arm has
at least \(16h\) available. A path cannot return to its own
regular vertex since its tag would occur twice there.

At every counted vertex keep also the six ordered different-tag
interactions on the initial arclength square \([0,16h]^2\).
They are disjoint between centers by spacing and disjoint from
the same-tag rows even when the vertex is just outside the clip.
Put \(r=\cos\theta\). By [D3](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)
the normalized reference derivative is \(P_*-3f^3\theta+C_*\),
where
\[
 \frac{C_*}{h}=\frac{3}{4\pi f\sqrt{1-r^2/4}}
       \left(\frac14-\frac{\arcsin(r/2)}{2\pi}\right)<.116 .
\]
For arclengths \(hs,ht\) use the pointwise centered comparison
[OA4–OA5](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#a-pointwise-arclength-comparison)
as in [MR3](THREE_CELL_RATIO_REGRET.md#cancellation-at-a-single-junction).
Restoring \(p\) multiplies the kernels by at least
\[
 \exp(-(|p|^2+h(s+t)|p|)/(1+r))
             \ge (\rho(p)/f^2)(1-300h).
\]
In reference coordinates the exponential is
\(\exp(-(s^2+t^2+rst)/2)\). The omitted integral outside
the square costs below \(10^{-50}h\) by the product Gaussian
tail, using the prefactor \(3hf^4/(2f)\) from OA2.
Thus the cross terms contribute at least
\(W(1-300h)(C_*-10^{-50}h)/f^2\).

Set \(\kappa=(3f^3-C_*/h)/f^2\in(0,.49)\).
The derivative inequality first gives \(P_0<.61\).
Indeed the packing argument of [SRB5](THREE_CELL_SHARED_RADIAL_BUDGET.md#srb5-from-a-contact-to-the-unique-junction)
with radius 44900 in noise units gives
\(hW<.48/105000\), since \(2(44900+32)<90000\) and
\(.99(6f(44900)-1301)>105000\) by the STX1 cut lower bound,
tail removal and the midpoint factor. This uses only the
three-ray bound on the actual cut. The seam costs at most
\(8.91\exp(-8.9^2/2)\) and \(m^2\le2\exp(-8.9^2)\).
Combining the rows, using \(\theta\ge h\), gives
\[
 P-P_*+12m^2\le
 \epsilon=2\cdot10^{-16}+\kappa h(W-f^2)+1000h^2W .           \tag{5}
\]
Indeed the seam, mass term and multiplier loss together cost
less than \(1.3\cdot10^{-16}\), and
\(3f(256)\exp(256g)+300(.116)/f^2<999\).
The remaining reference tail fits in \(h^2W\) since
\(h>9.99\cdot10^{-12}\).

### From excess weight to tilt

Use the SRB5 polar notation for regret \(L\), first Hermite
deficit \(D\), traceless norm \(y\) and \(Y=\max(L,P-P_*+L)\).
By [CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and the mass-independent
support formula, \(0\le D\le200\epsilon/11,\ L\le14D\),
and \(D=(2P_*-L)L-y^2\). The slack just kept in (5) gives
\(\epsilon\ge7\cdot10^{-17}\).
With \(ty<.031\), the [MR1](THREE_CELL_RATIO_REGRET.md)
translated test gives \(L\ge(t-.07t^2)y^2-10^{-18}\).
Indeed the mass transfer changes the price average by at most
\(.031(2f)\exp(-8.9^2/2)\).
The following successive tests use \(y^2\le2P_* L\) for the
domain, and \(L\le14D\) in the coefficient.

| Input bound on \(L\) | \(t\) | Lower bound on \(D+.02\epsilon\) | Upper bound on \(Y\) |
| --- | ---: | ---: | ---: |
| \(14D\) | 1.1 | \(.21L\) | \(88\epsilon\) |
| \(88\epsilon\) | 1.9 | \(.588L\) | \(33\epsilon\) |
| \(33\epsilon\) | 2.7 | \(.739L\) | \(26\epsilon\) |
| \(26\epsilon\) | 3.6 | \(.824L\) | \(24\epsilon\) |

Use the [CSX4 deletion](THREE_CELL_CROSSING_STRIPS.md#deleting-close-pairs)
from \(d_0\), doubling to the cap .008 as in SRB5.
For partner distance \(s\) we have \(10000e\le.12s\le.002\).
The area fraction .25 holds down to this lower radius by
[SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
from 200, where the winner area exceeds 100 by RTR1.
Indeed the lower bound on the square root of the fraction is
\[
 .98\,\frac{.966(1.36)-.6(.002)(1.035)\sqrt\pi}
                    {6(1.035)(.411)}>.50 .
\]
The two larger disk tests of SRB5 at .00399 and .04 still
hold using \(1-200g/t\) at their respective radii \(t\).
The rim lies above \(8.90-4.5(.008)>8.86\), so its total
weight times \(h\) is at most
\(20000\exp(-8.86^2/2)/90000<3\cdot10^{-18}\).
Using CSX1 at each deletion with density ratio .85, overlap
33 and ordinary tilt at least \(.021s\), and the .00399
disks at final separation, we obtain
\[
 W\le f^2+3\cdot10^{-18}/h+(3700/d_0+1.3\cdot10^8)Y .
\]
Here \(f^2\) pays for at most one survivor in the central
disk of radius .00798. Substituting in (5) gives coefficient
\(24(.49+1000g)(3700/90000+1.3\cdot10^8g)<.65\) on \(Y\).
Hence \(Y<2\cdot10^{-14}\), proving STX3.

## STX4. Location and unrestricted transfer

The weight apart from the possible central survivor is below
\(\rho((.1,0))\) by the preceding estimate and the lower bound
on \(h\). Thus at most one junction lies in \(B_{.1}\).
As in SRB5 the .03 disk test on \(B_1\) bounds every winner
gap by .08, giving existence by the STT2 covering argument.
The .04 disk test bounds every gap on \(B_{4.51}\) by .136,
so there is no further junction there. For the strip estimate
[SRB5 (7)](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip)
the radius \(10^{-6}\) is at least \(10000e\). The area fraction
is above .25 by the preceding estimate, and above .26 here
by the CSX2 slope \(.54(1-200/10000)\) at physical radius
below .0004. Thus the initial projection has length at least
\(.13\cdot10^{-6}\). The same strip integrals with the new
bound on \(Y\) exclude a gap of .0000605 on \(B_{.1}\).
The unique junction lies within .00007 of the origin.

Use [AS4](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
as in SRB5. The starting radius-two balls with center radii
from 2.5 through \(2.5/r\) within .01 radians of the axes
lie inside \(B_{4.51}\) with gaps above .136. The absent
opposite label on the initial wedges and propagation by the
pure-ball and internal cut comparisons exclude further junctions
through radius 21 by PRJ2. Thus [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md)
gives the centered simplex without any two-step assumption.

For \(e\le10^{-11}\) use SRB5 directly. Otherwise a failure
of optimality or uniqueness in the claimed interval would give
a nonsimplex maximizer at such a contact by
[AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583).
Since \(g^2/2=5\cdot10^{-21}\), this proves STX4.
The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply with no uniform power width asserted up to one.

## Checks and scope

With python-flint and assertions enabled run

    python3 check_three_cell_signed_transfers.py
    python3 check_three_cell_shared_radial_budget.py
    python3 check_three_cell_crossing_strips.py
    python3 check_three_cell_moment_orientation.py

The [directed checks](check_three_cell_signed_transfers.py)
cover scalar margins. The extensions of the estimates cited
above are analytic. These are internal checks. No independent
replay or formal verification is asserted.

The [unrestricted interval still open](THREE_CELL_COVERAGE.md)
is \((.9335,1-5\cdot10^{-21})\). Even perfect local separation
alone would leave a cost in (5) for junctions outside the central
disk. In the present argument the deletion coefficient contains
both the inverse spacing in noise units and \(1.3\cdot10^8g\).
The latter comes from the fixed final disk radius. Continuing
the tilt comparison with position-dependent disk radii could
replace the cubic area-times-gap charge at final separation.
