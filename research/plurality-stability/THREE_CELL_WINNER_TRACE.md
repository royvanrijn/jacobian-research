# A winner estimate for circular traces and a smaller contact cost

Use \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2}\), and put
\[
        g=5\cdot10^{-14},\qquad a=9\cdot10^6,\quad b=17\cdot10^6 .
\]
Use the ordinary balanced Gaussian three-cell problem. In the planar
argument a tie means equality of all three price-adjusted scores,
as in [STT1](THREE_CELL_SEPARATED_TRIPLE_TIES.md).

* **WT1.** At any such tie in \(B_{15.5}\) of a planar maximizer,
  \(0<e\le g\), there is a tripod fit on a disk with radius
  \(H\in[a,b]\) in noise units and mixed integral \(I<3.5\).
  The estimate (2) below charges the radial part of the trace error
  to the excess in a single smoothed cut comparison.
* **WT2.** On this band all these ties are regular and distinct ties
  in this ball have distance greater than \(8.5\cdot10^6 e\).
* **WT3.** In every dimension \(d\ge2\) the regular simplex cylinder
  uniquely maximizes balanced three-cell Gaussian noise stability up
  to symmetries and null sets for
  \[
                          1-1.25\cdot10^{-27}\le r<1 .
  \]
  The balanced low-influence voting bound follows at each fixed rate.

There is no assumption on a second angle or on the junction graph.
We use [RTR1–RTR4](THREE_CELL_RADIAL_TRACE.md). Two features of
the maximizer allow us to work with smaller disks. First, the
posterior bound at a winner constrains the trace at a different
smoothing scale. Second, at contact we can charge disjoint disks to
the total disagreement **before** estimating the number of nearby
junctions from the tilt. This makes the priced polar estimate usable
even for the first clipping.

## WT1. Comparing the trace to the actual winner

Fix the tie \(p\). In coordinates \(p+ex\), let \(G\) be the unit
planar Gaussian kernel, \(f=\phi(0)\) for the scalar standard normal
density \(\phi\), and \(K(R)\) the unweighted ordered disagreement
touching \(B_R\). Write \(u_i=G_{1/\sqrt2}*1_{A_i}\),
\(v_i=F(u_i)\) for the [clock transformation CSP1](THREE_CELL_SMOOTHED_SCORE_PENALTY.md),
and \(U=\sum_i u_i(1-u_i)\). Write \(P\) for half the summed
variation of \(v\), \(V(R)\) for the corresponding tangential
variation on the circle, and \(D(R)=\sum_i(1-\max_{\partial B_R}v_i)\).

### A mismatch inequality

Let \(x\) have actual winning label \(i\) at physical norm at most
16. Every rival has true posterior at most \((1+.30h)/2\) by
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md). Its unit-kernel
probability is below .50001. Indeed the conditional shift is at
most \(8e\) and its deviation is \(\sqrt{1-e^2/4}\). On the
radius-ten disk the density ratio differs from one by less than
\(10^{-9}\) by the Gaussian exponent, and the two tails are below
\(10^{-19}\) each. Among sets of given unit-kernel probability \(z\)
the concentric disk maximizes probability at deviation \(1/\sqrt2\)
by the decreasing density ratio. This probability is \(1-(1-z)^2\).
Consequently every rival has \(u_j<.751\).

If \(T_q\) is the radially continued circular trace at confidence .65
of [TRF1](THREE_CELL_TRANSVERSE_REFITTING.md), then for
\(x=(q+t)\omega,\ 0\le t\le20\),
\[
  1_{\{A(x)\ne T_q(x)\}}
    \le 2.7 U(x)+3\int_q^{q+t}\sum_j|\partial_\rho v_j(\rho\omega)|\,d\rho .
                                                               \tag{1}
\]
Indeed if \(u_i\le.751\), the largest possible sum of squares is
\(.751^2+.249^2\). Otherwise \(v_i\ge u_i\) by CSP1 and a mismatch
implies \(v_i(q\omega)\le.65\). Now
\(2.7(2z(1-z))+3(z-.65)>1\) on \([.751,1]\) by concavity.
This proves (1), including points where no score on the trace
reaches the confidence threshold at that angle.

For the annulus \(L=[a,b+20]\) use its radii also as integration
limits. Put \(M=\int_L U\,dx/(2f)\) and
\(\Delta=M-\int_L V\,d\rho\). By pointwise
[sharp smoothing](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md)
\(M\ge P(L)\). The identity
\(|\partial_\rho v_j|^2=(|\nabla v_j|-|\partial_\tau v_j|)
(|\nabla v_j|+|\partial_\tau v_j|)\), with unit tangent \(\tau\),
and Cauchy–Schwarz bound half the integrated radial variation by
\(\sqrt{2M\Delta}\). Thus the exterior error of TRF (3) satisfies
\[
 \int_a^b E_{.35}(q)\,dq
 \ \le\ 2.7 f(2f)M+1.001(6/4)\sqrt{2M\Delta}.                 \tag{2}
\]
As in TRF one may integrate the measurable majorant. The shell
weight \(\Phi(-t)\) has zeroth and first moments \(f,1/4\) on
the positive axis, and the radial term has arc-length ratio below
1.001. The first term remains even when \(\Delta=0\).

### The common excess budget

Through \(R=27b+1000\) the RTR1 estimates hold for radii at
least 2900. Indeed \(gR<.0004\), the midpoint factor differs
from one by at most \(16eR\) through displacement 32, and
its global bound is \(\exp(130)\). Thus \(K(R)\le3.352R\)
and a supported improvement is at most \(120eR^2+10^{-99}\).
Also \(\int_{B_R}(1-v_A)\le8.05R\),
\(\int_{B_{R-40}}U\le K(R)+10^{-40}\) by the two independent
Gaussian samples, and \(P(B_R)\le4.27R\), or \(4.21R\) above
\(a\), allowing the extra 40 where needed. The RTR1 winner
area table still applies. Its exponent factors, the starting
mass above .331 and the outward coefficients are unchanged
at \(g\), using [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md).
The [STT replacement estimate](THREE_CELL_SEPARATED_TRIPLE_TIES.md#a-replacement-bound-and-winner-disks)
uses only \(3(1-S_r(T))<1.5e\), valid here by the ray bound.

Use the same-label flux \(>.19R\) from RTR1 for \(3000\le R\le27b\).
For sources deeper than **three**, bound the tilt by
\(1.035\exp(.0001|z|)\). Through displacement 20 use the factor
\(1.035\exp(.002)\), and for the rest use
\(1.035\exp(|z|^2/4)\). When integrating over depth, the
latter tail contributes at most \(2(1.035)\int_{20}^\infty
t^2\exp(-t^2/4)\,dt/2<41\exp(-100)\) per unit circumference by Fubini.
Thus every label occupies area \(>.15R\) in the inner shell of
width three. Here the first part contributes at most \(1.035\exp(.002-4.5)/3\) per unit circumference by the Rayleigh tail.

The proof of RTR1 (2) now gives on a dyadic interval starting
at \(R\ge3000\), truncated at \(27b\),
\[
 \int D\le 2(3\cdot8.05+9\cdot8.54)/.15<1350,\qquad
 V\ge3-2D .
\]
Using 18 intervals and charging the initial disk by 9000 gives
\(\int_0^{27b}(3-V)_+<58000\).

We give the search for the outer comparison explicitly. At
confidence .99 the integrated exterior error is at most \(350R\)
on any interval in \([a,R]\) by TRF (3). For error at most
\(T\), at most four jumps, and straight filling of length \(kq\),
the same comparison as RTR1 yields
\[
 \frac1{2f}\int_{B_{q-40}} U\le kq+B(q,T),\qquad
 B(q,T)=80+(2T+1+120gq^2)/(2f).
\]
Here the extra unit covers tails and the comparison also bounds
\(K(q)/(2f)\) with the same allowance.

1. On \([9b,27b]\) take \(T=100000\). The integrated variation
   is at most \(4.21(27b)-27b+58000\), below
   \(4.9(18b-350(27b)/T)\). Choose \(q_1\) with \(V<4.9\).
   The four-jump bound gives \(k\le3.65\) and
   \(B(q_1,T)<.014q_1\) by the two endpoints.
2. On \([1.8b,q_1-50]\) take \(T=60000\). The variation is at
   most \(3.664q_1-3(1.8b)+58000\), below
   \(3.92(q_1-1.8b-200-350q_1/T)\). Take \(q_2\) with \(V<3.92\),
   giving \(k\le3\).
3. On \([b+100,1.8b-60]\) take \(T=3000\). The integrated
   positive excess over three is at most \(B(27b,60000)+120+58000\),
   below \(.92(.8b-200-350(1.8b)/T)\). Take \(q_3\) with
   \(V<3.92\), again giving \(k\le3\).

In particular, writing \(\ell=b+20-a\),
\[
 \Delta+\int_L(V-3)_+\le B(1.8b,3000)+120+58000<75000,\qquad
 M\le3\ell+75000 .
\]
Indeed subtract the angular lower bound on the rest of the disk
and use the shortfall there and on \(L\) just once. Retain
\(V\le3.24,\ D\le.025\) on \([a,b]\), leaving length at least
\(b-a-75000/.24-1350/.025\). Equation (2) gives a retained
\(H\) with exterior error below 3.3. All three labels reach
.975 there. The cyclic .65 trace has just three jumps by the
repeated-peak argument of RTR1, since a repeated label would
cost at least \(.65-.35=.30\) above the sum of ranges, which
is at least \(3-2D\).

### Correcting the ray directions

For unit jump directions \(y_i\) let \(k(z)=\sum|y_i-z|\).
Filling from any vertex \(Hz\) in the disk as in RTR1 gives
\[
 3-\min k\le (58000+180+8/(2f))/a+120gb/(2f)<.21^2/6 .
\]
Testing \(z=\sum y_i/3\) gives \(|\sum y_i|<.21\).
Thus \(|y_i+y_j|<1.21<\sqrt2\), so all circular gaps are
between a quarter and half a turn. Every inscribed angle is
acute. The minimizer is interior, since at each triangle vertex
moving toward the angle bisector strictly shortens the sum.
For the three outward directions \(d_i\) from this minimizer
\(z\), stationarity gives \(\sum d_i=0,\ \sum d_i d_i^\top=3I_2/2\).
Solving for the ray lengths gives
\[
 \sum y_i=\tfrac32 z+
 \sum_i d_i\left(\sqrt{1-|z|^2+(d_i\cdot z)^2}-1\right).
\]
To bound \(|z|\) first, project on its direction. Among the
three projections of \(d_i\) the sum of the positive ones is
at most one. Hence the error in this projection from below
is at most \(1-\sqrt{1-|z|^2}\le |z|\). Thus \(|z|<.42\).
Also the norm error in the formula is at most \(1.5|z|^2\)
by rationalizing. Substitution three times gives \(|z|<.23\).
The tangential speed relative to a radial continuation, per
unit radial increment, is at most \(.23/\sqrt{1-.23^2}\)
since each supporting line has distance at most \(.23H\) from
the center. Including the arc-length ratio it is below .25.
The exterior integral increases by at most \(3(.25)/4\).
This gives WT1 for the mixed product \(I\) of TRF (2), which
is bounded by the exterior integral alone.

## WT2. Local separation

### Directional weight and support interval

Use the notation of [RTR3](THREE_CELL_RADIAL_TRACE.md#rtr3-closing-the-induction)
and [STR2–STR3](THREE_CELL_STRIP_TRANSPORT.md). In particular
\(J=X^2\) is the Euclidean ordered relative cut of the splice
against its exterior tripod of vertex \(o\), \(m\) the changed area,
and \(E=X/\sqrt H\). With support radius \(Q\le2b\) about \(o\),
\(|p-o|\le2b,\ Q\ge8680\), we have
\[
                  .99 J\le27.5 e m+4.04 I+10^{-49}.             \tag{3}
\]
To see this, project the midpoint argument onto the radius-\(2Q\)
disk as in TRF (2), and subtract .99 before the layer integral
in [EP2](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md).
At displacements \(|z|\le32\) involving a changed point there
is no projection. If \(n\) is a unit vector along the **physical**
vertex (arbitrary at zero), the difference from either endpoint
weight has magnitude at most
\[
             \tfrac e2(15.8|n\cdot z|+.001|z|).
\]
Indeed the gradient of the normalized weight at offset \(x\)
is the weight times \(-e(o_{\rm phys}+ex)/(1-e^2/4)\),
with weight below 1.001 and \(|ex|\le4bg\). The bound holds
also for the difference from the minimum of the two weights.
In EP2 the quadratic transfer and the linear score term thus
each cost at most \(e m(15.8(2f)+.001\sqrt{\pi/2})\).
Use \(1.6em\) for the volume cost. As in RTR3 the mixed tail
past 20 and all terms past 32 fit the allowance, using the
global ratio \(\exp(130)\) past 32.

Initially \(Q=2H\), but the support is the disk of radius \(H\)
about \(p\). In STR2 (3) the projection of the change in each
frame has length at most \(2H\), and each fiber change has length
at most \(2H\). Translate the integration interval in
[IL1 (2)](THREE_CELL_INTEGRATED_LAGS.md) without translating
the reference widths. Thus
\[
                 m\le20.2H^{3/2}X+8800HJ
\]
on this first disk, regardless of vertex offset. With \(E_0=.0018\),
WT1 gives \(E<E_0\) by
\[
 (.99-27.5(8800)gH)E_0^2 > 27.5(20.2)gH E_0+15/H .
\]
Check both endpoints by concavity.

### Large errors on good cells

Use the geometry and section choices of RTR2–RTR3 with
\(H'=.56H\) and \(Q'=1.01H\). Use \(D=.14\) for the available
fraction of the section interval, increased to .22 if \(E\le.0003\).
These choices follow from \(.225-.001-81(300)E^2>D\).
Let \(\delta_i\) be the two outer sorting errors of STR2.
On good half-unit cells the integral of the sum of their
excesses over .04 is at most \(35600J\). Indeed
\((\min(x,11)-.04)_+\le11\min(x,1)^2\) for \(x\ge0\),
costing \(17600J\) by IL1 (5). For a point where some error
exceeds 11, compare with the subset of length at least .1
on its cell where both are below ten. Pay the sum of the
excesses above 11 by TRF (4) as in STR3. The two sets are
disjoint, so each unordered pair contributes at most once.
This costs \(10(1800)J\). The first cut consequently has the
STR3 averaged mismatch bound \(C_1 E\) with
\[
 C_1=\sqrt{208/D}+\sqrt{271/D}+20+41700E/D .
\]

On all subsequent cuts the complete forward fibers in the
lag window are binary by RTR2. Write \(\delta\) for one binary
sorting error, \(C\) for the centering slack and \(S_1,S_2\)
for the sorting slacks as there. In the window on a pair with
lag \(l\le.5\), with \(u\) the absolute center difference,
\[
 \min(\delta_s,1)^2+\min(\delta_t,1)^2\le142(S_1+S_2+C).
\]
For \(u\le.75\) use the aligned positive Gaussian form of IL1
(5), summing both equivalent labels and then dividing by two.
The coefficient is \(20\sqrt2\exp(.75^2)/\phi(.5)\).
For larger \(u\), RTR2 (3) pays for two. Integration costs
\(142J\), counting each section with total weight one.
The lag windows can be enlarged on each side by one for the
cells and these comparisons since \(.635H-23>.63H\).

If \(d=|\delta_s-\delta_t|>2\), we also have
\(d\le64(S_1+C)\). For \(u>d/4\) use
\(C\ge2\phi(.5)\phi(1)\min(u,u^2)\).
Otherwise, on normal displacements of magnitude at most .25,
the [QJ12 sorting argument](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#the-sorting-and-centering-slacks)
gives pointwise slack at least \(d-2(u+.25)\ge d/4\).
Integrate over this half-unit interval. On good cells compare
points above 12 with those below ten as before. Thus
the integral of \((\delta-.04)_+\) on the good cells in use
is at most \((12(142)+640)J\).
Using RTR2 (3)–(5) for the remaining terms gives on these cuts
\[
 C_1=\sqrt{6/D}+\sqrt{4.14/D}+4.2+2400 E/D .
\]

### Descent and orientation

The product estimate \(I'\le3(C_1E)^2/4\), STR2 (3) at radius
\(Q'\), and (3) above yield
\[
 \begin{split}
 X'&\le A(H)gH^{3/2}+BE,\qquad
 A(H)=\frac{565}{.99-27.5(8800)(1.01)gH}<725,\\
 B&=\begin{cases}
 1270 &\text{first cut},\\
 33+35000E &\text{later cuts},\\
 28+35000E &\text{later cuts if } E\le.0003 .
 \end{cases}                                                    \tag{4}
 \end{split}
\]
The denominator exceeds .78, \(B\ge\sqrt{3.03/.78}\,C_1\),
and 565 absorbs the tail. As in RTR3 stop at \(H<15500\)
so the last radius is at least 8680. Maintain
\(N=X/(gH^{3/2})\le6000\) and \(E\le E_0\).

* Initially \(E_0<6000ga\). On the first cut check
  \(725gH+1270E_0/\sqrt H<E_0\sqrt{.56}\) by convexity at
  \(a,b\), and \(725+1270E_0/(ga^{3/2})<6000(.56)^{3/2}\).
* On later cuts \(B/\sqrt H<.28\) using
  \(E\le\min(E_0,6000gH)\). As in RTR3 check 15500 and
  the crossing point. Now \(725+.28(6000)<6000(.56)^{3/2}\)
  and \(725gb+.28E_0<E_0\sqrt{.56}\).
* The sector and geometry checks in RTR3 apply throughout.
  The only change in the area test below 187500 is to insert
  \(E\le6000g(187500)\) in
  \(.032(500000/H+240)E^2+\sqrt{160000(.032)}E/H\),
  still below \(.008(.016)^2\). Thus the error on \(B_{.984H}(p)\)
  is at most \(.0585H\), the apex offset is below \(.068H\),
  and all ties in \(B_{.96H}(p)\) lie within \(.136H\) of \(p\).
  The vertex motion, circular cap and binary recut hypotheses
  are unchanged. In the zero error case use the tripod directly.

For the last six steps start with \(n=6000\) and, for \(i=6,\ldots,1\),
put \(R_i=15500/(.56)^i\) and replace
\[
   n\ \longleftarrow\
   \frac{A(R_i)+(28+35000ngR_i)n/\sqrt{.56 R_i}}{(.56)^{3/2}} .
\]
Indeed the parent radius belongs to \([.56R_i,R_i)\),
\(R_6<a\), and these are all binary steps with \(E\le.0003\).
This gives \(N<2510\) and \(X<.000243\).

Use [TRF1, common orientation](THREE_CELL_TRANSVERSE_REFITTING.md#a-common-orientation-on-the-last-disk)
with twenty half-unit cells on the projected length-ten window
and the seed in the preceding cell. At every lag up to one
use the **maximum** increment estimate in STR2 with
\(Z=C+W\), where \(W\) is the width slack. More explicitly
the maximum of the absolute center and half-width errors from
the seed tripod can increase by at most
\(\sqrt{33Z}+740Z\). This follows by the same clipping as in
IL1 (3), since the translated reference also evolves by
\(q\mapsto(q-\sqrt3 l)_+\). The sum of the absolute threshold
errors is twice that maximum. Choose the seed by averaging its
first edge, then sample each cell independently. The expected
sum of the edge slacks is at most \(4J\) by disjoint pair
rectangles and the uniform densities. Thus every cell has mean
threshold cost at most \(2\sqrt{20(4)(33)}X+5920J\).
The upper sum of the tangential Gaussian density times cell
length is at most \(1+f\) for either deviation by total variation.
Use IL1 (5) with cap one and charge the disk diameter on
exceptional fibers. The weighted mismatch length is bounded by
\[
 B_*=(1+f)(2\sqrt{20(4)(33)}X+5920J)+\sqrt{3200f}\,X+16000J .
\]
Here Cauchy–Schwarz uses that the squared density integrates
to at most \(f\). The score and gradient row errors
\(fB_*+.00001,\ 4\exp(-1/2)fB_*+.0001\) remain below .024 and
.057. The radius-five conditional perturbations are below
\(1000e\), fitting the TRF allowances with tail cutoff
\(5-10^{-11}\). Hence every zero has the same regular orientation.
The boundary degree is of absolute value one by the sector
test. Uniqueness propagates through the nested disks, and
\(.96a>8.5\cdot10^6\) gives WT2.

## WT3. A preliminary packing estimate at contact

For \(e\le2\cdot10^{-15}\) use RTR4. In the added band suppose
that a balanced planar maximizer satisfies \(S'_r(A)\le S'_r(T)\)
with the partitions fixed, \(T\) the centered tripod. Use
the RTR4 clipping \(B\) at generic radius in \((15.40,15.41)\)
and the junction sum \(W=\sum_p\rho(p)\) there through an
additional \(16h\), with \(\rho\) standard planar Gaussian
density. Each junction has three ends by WT2. For the clipped
perimeter \(P\), mass distance \(q\) in Euclidean norm from
balance and \(P_*=3f/2\), the same end integral gives
\[
 P-P_*+12q^2\le\epsilon=.005h+1.21hW .                         \tag{5}
\]
Indeed \(h>1.9\cdot10^{-15}\). The short-loop exclusion,
multiplier \(1-10000h^2-10^{-55}\), and seam estimates of
[STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md#from-separation-to-a-single-junction-at-a-contact)
are unchanged. The coefficient from missing ends is at most
\(3f\exp(256h)\) before division.

At every counted junction take radius \(R=4\cdot10^6\) in
noise units. By WT1's variation lower bound,
\(K(R)\ge 2f[3(R-40)-58000]-10^{-40}\). Restrict to
displacements through 32 at cost below .1. These families of
pairs are disjoint by WT2. Each contributes above
\(9\cdot10^6 e^2\rho(p)\) to the original disagreement since
the midpoint density is at least \(.99\rho(p)\).
Consequently
\[
                  9\cdot10^6 e^2 W\le 1-S_r(T)<.48e,
                  \qquad hW<6\cdot10^{-8}.                    \tag{6}
\]
This estimate has no perimeter or tilt on its right side.

Write \(D=P_*^2-W_1(B)\) for the first Hermite deficit.
By [CN1](THREE_CELL_CONDITIONAL_NORMALS.md),
\(D\le200\epsilon/11<1.4\cdot10^{-6}\). In the polar frame
of \(B\) use the linear regret \(L\) and traceless coefficient
\(y\) of [MR1](THREE_CELL_RATIO_REGRET.md). The support bound
in [RR7](THREE_CELL_RANK_ROUNDING.md) and the matrix identity give
\[
 L\le14D,\quad D=(2P_*-L)L-y^2,\quad
 4y\le4\sqrt{2P_*14D}<.031 .
\]
Thus the MR1 translated linear score test at \(t=4y\) is
available. Its Hessian is below .14. Since the clipping changed
at most \(\exp(-118)\) in Gaussian mass, the price term costs at
most \(2ft\exp(-118)\) by the unit pair distances. This gives
\(L\ge2.88y^2-.00001h\), and hence
\(D\ge.849L-.00001h\). For the tilt \(\mathcal T=P-P_*+L\),
\[
                Y=\max(L,\mathcal T)\le23\epsilon .             \tag{7}
\]
Only the polar calculation of MR1 is used.

Apply the dyadic deletions of RTR4 with spacing
\(d_0=8.5\cdot10^6 e\), capped at .002. The .25 area estimate
on the \(.42s\) disks and the .90 density ratio still apply.
The rim bound is below .001 using the new lower bound on
\(e\). Hence
\[
           W\le .161+(42000/d_0+5.1\cdot10^{10})Y .
\]
The coefficient returned to (7) is below .22. This yields
\(Y<6h,\ P<.6\), with weight below .05 outside the possible
central survivor. Thus at most one junction lies in \(B_1\).

On \(B_5\) a gap above .04 would cost at least
\((.04-.01)(.20)(.01)^2\phi(5.01)f>6g\). The STT2 covering
argument on the radius-.1 circle gives a genuine junction, and
all junctions in \(B_5\) lie within .05 of zero. On \(B_{.05}\)
use [STR1](THREE_CELL_STRIP_TRANSPORT.md#str1-strip-estimate)
with \(d=.00006,\ t=.00004,\ s=.4\). The strip bound is
\[
 \frac{\sqrt{2(.6)(6g)}+6g/[(d-t)s]}{\phi(.05+t+s)f}
      < .26t/2 .
\]
This excludes a gap above \(d\) at a winner and places the
junction within .00007 of zero. The same .04 estimate on
\(B_5\), PRJ2 and the internal cut allow
[AS4](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
as in RTR4. Hence there is no further junction through radius
21 and [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) forces the simplex.

A failure of optimality or uniqueness would give such a
nonsimplex planar maximizer by
[AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583).
Since \(g^2/2=1.25\cdot10^{-27}\), this proves WT3.
The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [real-power openness](REAL_POWER_TRIPOD_PHASES.md) on compact
subsets at power two apply as in RTR4. No power neighborhood
uniform to one is asserted.

## Verification and remaining gap

Run with assertions enabled and python-flint installed in this directory.

    python3 check_three_cell_winner_trace.py
    python3 check_three_cell_radial_trace.py
    python3 check_three_cell_strip_transport.py
    python3 check_three_cell_integrated_lags.py
    python3 check_three_cell_transverse_refitting.py
    python3 check_three_cell_separated_triple_ties.py

The [new directed checks](check_three_cell_winner_trace.py)
bound scalar margins. The inherited checks use their original
parameters. The changes of range are analytic. These are internal
checks. The [unrestricted gap](THREE_CELL_COVERAGE.md) remains
\((.9335,1-1.25\cdot10^{-27})\). In (2) radial motion is paid
by the excess, but the \(M\) term charges even a straight interface.
A sharper estimate would need to distinguish genuine winner
errors from the smoothing of an exact step. The orientation
test also still needs absolute smallness on the final disk.
