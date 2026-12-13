# A multiscale count of triple mixing regions

Write \(e=\sqrt{2(1-r)}\), \(\sigma=\sqrt{1-r^2}\), \(r=\cos\theta\).
For a balanced planar Gaussian noise-stability maximizer \(A\), let
\(F_i=T_r1_{A_i}\), \(d_A=1-F_{A(x)}(x)\), and \(N=\int d_A\,d\gamma\).
Write \(\phi\) for the planar Gaussian density and \(P\) for Gaussian
perimeter, counting each interface once. The tripod \(T\) has perimeter
\(P_*=3/(2\sqrt{2\pi})\). Its linear scores are \(c_i\cdot x\) for
centered equilateral vertices of side one. Put
\[
 L(C)=\int(\max_j c_j\cdot x-c_{C(x)}\cdot x)\,d\gamma .
\]
Use the usual adjusted-score winners for \(A\), including all ties.

We prove three estimates.

* **MT1.** If \(0<e\le10^{-85}\), some orientation and labeling give
  \(L(A)\le 2\cdot10^{36}e\). No derivative or two-angle test is needed.
* **MT2.** A wrong winner at depth \(h\) forces either local mismatch
  of order \(h^2\), or linear regret or interface tilt of order
  \(h^{7/3}\) in a comparison partition, with explicit scale and density
  factors below. Throughout the MT1 range, all triple mixing points
  in \(B_5\) lie in one cluster of diameter at most \(3\cdot10^{30}e\)
  containing an adjusted triple tie. Every winning depth on \(B_{6.2}\)
  is below \(10^{-36}\) for \(e\le10^{-140}\).
* **MT3.** In every dimension at least two the balanced three-cell
  maximizer is uniquely the regular simplex cylinder up to orthogonal
  maps, permutations and null sets for
  \(1-\tfrac12\,10^{-280}\le r<1\).

The count in MT1 charges each discarded center to the tilt **of the
same rounding** whose perimeter estimate requires the count. The
charge is proportional to the distance to another center. This avoids
first obtaining a coarse alignment and then doing a second packing.
We work with \(10^{-165}\le e\le10^{-85}\). Below this range the
[previous upper interval](THREE_CELL_NEAR_ONE_CLOCK_165.md) gives
the assertions directly, including the winning labels by continuity
and the ordinary tripod score ordering.

## A joint budget for rounding and tilt

Use the random ordinary partition \(B\) of
[RR1–RR7](THREE_CELL_RANK_ROUNDING.md). Set
\(D=\gamma(A\ne B)\), \(D_1=\int_{A\ne B}|x|d\gamma\),
\(G=\{\min_i F_i>1/3000\}\) and \(k=\sqrt{\pi/2}\).
The pointwise proof of RR3–RR4 removes the correction when the
smallest score is at most \(1/3000\). Elsewhere \(d_0\le d_A\).
Consequently
\[
 \Pr(B(x)\ne A(x))\le4d_A(x)/3,\qquad
 \mathbb EP(B)\le P_*+72k\cot\theta\int_G d_A\,d\gamma .
\]
Here \(N\le N_T\le3\theta/(2\pi)<e/2\) and \(\theta\cot\theta\le1\).
The volume inverse in RR5 needs only this value comparison. Indeed
the step chain gives \(N_A(.25)<.120\), so for \(D\le.003\) the
centered covariance lower bound is
\(1/3-D-2D^2-.120-2D>.2\).
The dilation variation RR6 and price variation RR17 thus apply
without the second-angle assumption in that article. They give
\(\int |x|d_A\,d\gamma\le29N\) and \(|\beta|\le195N\) for the centered
prices. In particular \(\mathbb ED\le2e,\ \mathbb ED_1\le40e\).

For each outcome put \(Y=P(B)-P_*+300D+D_1\). Then \(Y\ge0\), and
one common labeled frame gives
\[
 L(A),L(B)\le8400Y,\qquad \mathcal T_\gamma(B)\le8401Y .
 \tag{1}
\]
Indeed when \(D\le.003,\ P(B)\le1\), RR5 balances \(B\) at perimeter
cost at most \(32D\). Apply the balanced part of RR7, which uses
[Heilman, Problem 1.4 and Theorem 1.5](https://arxiv.org/pdf/1901.03934)
with three equal masses, zero shift and penalty \(1/300\).
The linear regret of the repaired partition is at most 8400 times
its perimeter excess. Returning to \(B\) costs at most \(24D\)
by the score transport in RR7, then returning to \(A\) costs
\(D_1\). Also \(Y\ge268D\) here. On the exceptional branch
\(Y>.30\) and \(L\le\int |x|d\gamma<2\) suffices.
Gaussian integration by parts gives
\(\mathcal T_\gamma(B)=P(B)-P_*+L(B)\) in the convention of
[TI1–TI3](THREE_CELL_TILT_INVERSION_COMPARISON.md).
Only \(Y\) and mismatch events will be averaged.

### Local tests at every center

For \(|x|\le101\), \(4e\le R\le10^{-7}\), each winner at \(x\)
has area at least \(R^2/400\) in \(B_R(x)\), and at least \(R^2/20\)
if \(R\ge16000e\). For the first assertion apply the proof of
[FA2](THREE_CELL_WORST_RATIO_ARMS.md) with the price bound above
(which ensures conditional probability above \(1/4\)) and FA1.
For the second, in noise units use the same midpoint ratio bounds
\(1.01\exp(|z|/100)\) above and .99 below for \(|z|\le5\).
For dimensionless radii \(u\ge1000\) up to \(R/e\), FA2 gives
area \(V(s)\ge625\) on \([u/2,u]\). In the
[WD3a disk comparison](THREE_CELL_LARGE_WINDOW_PHASE_DENSITY.md)
the cut exceeds \(1.37\sqrt{V(s)}\) and FA1 costs at most
\(101eV(s)<.005\sqrt{V(s)}\). Thus the interaction with the
same label outside radius \(s\) exceeds \(.455\sqrt{V(s)}\).
Its integral is at most \(.42V(u)\) by WD3a. Hence
\(q(u)=V(u)/u^2\ge .27\sqrt{q(u/2)}\).
Four steps from \(1/400\) give more than \(1/20\).
For \(p\in G\cap B_{100}\), each label has a winner within \(6e\)
of \(p\), since the conditional Gaussian outside that ball has
mass at most \(\exp(-25/2)<1/3000\).

On the same center range, for \(e\le R\le10^{-7}\),
\[
 \int_{B_R(x)}d_A\,d\gamma\le4eR\phi(x),\qquad
 \mathbb E|\{A\ne B\}\cap B_R(x)|\le6eR .                 \tag{2}
\]
Average the three constant fills of the disk. By FA1 the ordered
cut touching the disk is at most \(100e\gamma(B_R(x))\) plus
\(4/3\) times the one-way disk crossing probability. For displacement
\(ez\), the area of starting points crossing out is at most
\(2Re|z|\) by slicing. The midpoint density divided by \(\phi(x)\)
is at most \(1.01\exp(|z|/100)\) by the FA2 exponent estimate
(including the factor \((1-e^2/4)^{-1}\)). The weighted first
moment is below 1.3 as in WD1. This proves the first bound,
and the pointwise rounding estimate and density ratio .99 give
the second. All changed masses here are below .003.

### Separation before rounding

Put \(a=3\cdot10^{30}e,\ b=10^{-30}\). No two points of
\(G\cap B_{100}\) have separation \(s\in[a,b]\).
Rescale by \(\ell=2s\) at the first point and use the normalized
ordered cut of [MF1](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md).
Write \(K=2053,\ \delta=e/\ell\). In the midpoint normalization
of MF8, FA1 gives weighted minimality with error
\(101\pi K^2\ell\). Indeed the changed mass is at most
\(1.01\pi K^2\ell^2\) times the midpoint density at the center,
and the cut unit is \(e\ell\) times that density. This replaces
the price-dependent step in MF8. Its flattening estimate with
\(M=100\) applies directly. The constant fill of MF2 gives
unweighted cut below \(4K\) after flattening, so the two
flattening errors for any improving replacement cost at most
\(67(101)K^2\ell\). Thus
\[
 \eta\le(101\pi+67\cdot101)K^2\ell<\lambda,\qquad
 \epsilon=.002,\quad \lambda=\epsilon^2/(2\cdot10^{13}).
\]

Here are the changes to the fit proof for this tolerance. Use
[sharp smoothing](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md),
[transverse gluing](THREE_CELL_NEAR_ONE_TRANSVERSE_MESOSCOPIC_SEAM.md)
and [integrated drift](THREE_CELL_NEAR_ONE_CLOCK_REBUDGET.md) with
\[
 t=\lambda/10^{10},\quad u=\epsilon/700000,\quad w=4\lambda u/25.
\]
We have \(\delta\le1/(6\cdot10^{30})\le t/100\) and
\(4\pi K^2\delta^{-1}\exp[-\min(w,t)^2/(2\delta^2)]<\lambda\).
The factorial majorant of order 100 increases with \(\delta\).
The smoothed variation times \(\sqrt{2/\pi}\) is bounded by the
cut on the enlarged disk plus \(\lambda\), and the integrated
mismatch on \(B_{2049}\) by \(3\cdot10^4\delta\). With the
doubled neutral-point coefficient in MF4 the extra trace integral
is at most \((6.015\cdot10^6t+180w)/\lambda<.001\).
Hence MF4–MF6 give the four-jump filling and then the trace with
at most three jumps and shell error at most \(20w\lambda\).
The transverse drift adds at most \(6(1+w)w^2/u<w\lambda\).
For grazing exits \(20(2048+1)u<\epsilon/16\), with \(u<10^{-8}\).
Thus the pinned cut gain is at most \(200\lambda\).
Use [MQ2–MQ3](THREE_CELL_NEAR_ONE_LOCAL_MESOSCOPIC_DEFECT.md)
directly on the unit observation disk. The squared tripod error
is at most \(14000000\cdot4100\cdot200\lambda<\epsilon^2\),
and the two halfspace errors together are at most
\(2\sqrt{30800\cdot2053\cdot200\lambda}<\epsilon/8\).
These checks give the MF1 conclusion at the indicated parameters.

Each witness disk of radius \(.4s\) at either point lies inside
the observation disk and has its label area at least
\((.4s)^2/20=\epsilon\ell^2\). The fit error is strictly smaller.
The model must therefore be a tripod. Each of the two centers is
within \(.4s+6e\) of every sector, hence within
\(2(.4s+6e)/\sqrt3\) of the apex by the farthest sector.
Twice this is less than \(s\), a contradiction.

### Charging the count to the same partition

Take a maximal \(a\)-separated set in \(G\cap B_{100}\). It is
finite and its spacing exceeds \(b\). Write \(W=\sum_p\phi(p)\)
over this set and \(y=\mathbb EY\). Covering by the \(a\)-disks
and using (2) gives
\[
 y\le700e+400aW .                                             \tag{3}
\]
Indeed \(72k\cot\theta<91/e\), and the exterior contributes
at most \(91\exp(-5000)/e<e\).

Starting at \(d=b\), keep a maximal \(2d\)-separated subset of
the current \(d\)-separated set and double \(d\). Stop once the
spacing is at least \(10^{-9}\). Pair each deleted \(p\) to a
survivor at distance in \([d,2d)\). In \(B_{3d}(p)\) take the
six winner disks of radius \(d/8\) at the two points. Each has
its label area at least \(d^2/1280\). With probability at least
\(1/2\) all retain area at least \(d^2/3000\) of that label
in \(B\), by (2) and Markov applied to the entire disk.

In **every** frame some score difference projects by at least
\(\sqrt3/2\) on the unit displacement. Choose the opposite
ordering of these two labels in the two groups of disks.
Every cross pair is reversed since \(d/4+12e<\sqrt3 d/2\).
Counting both orders and using the TI2 disk estimate gives
\[
 \mathcal T(B;B_{3d}(p))\ge d/(27\cdot3000^2).
\]
On that disk the density exceeds \(\phi(p)/2\). At each scale
the disks overlap at most 49 times by packing. Sum over successful
events in the frame of (1), then take expectations. Thus
\[
 \sum_{\text{deleted at }d}\phi(p)
 \le4\cdot49\cdot8401\cdot27\cdot3000^2\,y/d<10^{15}y/d .
\]
This needs no measurable choice of frame.

At most one final survivor has norm below \(4\cdot10^{-10}\).
For each other survivor use a disk of radius \(10^{-11}\) about
a witness for the minimum linear score at the survivor. The
score gap there is at least \(\sqrt3\,|p|/2\) at the center
\(p\), so on the witness disk the loss for that label exceeds
\(10^{-10}\). The selected disks are disjoint, with densities
at least \(\phi(p)/2\). Each costs at least
\(2.5\cdot10^{-34}\phi(p)\) in \(L(A)\). Apply (1) and sum the
geometric series over deleted points to get
\[
 W\le .16+(4\cdot10^{37}+2\cdot10^{15}/b)y\le .16+10^{46}y .
\]
In (3), \(400a\,10^{46}\le1.2\cdot10^{-6}\), so \(y\le65a\).
Choose an outcome with \(Y\le66a\) and \(D\le200e\), possible
since \(65/66+2/200<1\). Then
\[
 \max(L(A),L(B),\mathcal T_\gamma(B))\le2\cdot10^{36}e .
 \tag{MT1}
\]

## Depth from reversed pairs

The following local alternative is useful independently of (3).
Suppose label \(i\) wins for \(A\) at \(x\), while \(j\) maximizes
the reference linear score, with gap \(h=(c_j-c_i)\cdot x>0\).
Suppose \(A_i\) occupies area at least \(h^2/2000\) in
\(B_{h/10}(x)\). For any locally finite-perimeter comparison \(C\)
and \(R\ge16h\), one of the following holds, with ordinary area,
unweighted regret and ordinary tilt on \(B_R(x)\):
\[
 |\{A\ne C\}|\ge h^2/4000,\qquad
 L_{\rm Leb}(C)\ge Rh^2/128,\qquad
 \mathcal T(C)\ge h^3/(128000 R^2).                       \tag{MT2}
\]
Indeed use normal coordinate \(v=(c_j-c_i)\cdot z\) and tangent
\(t\) pointing out the \(ij\) ray. We have \(t(x)\ge-h/\sqrt3\)
by comparison to the third label. In the rectangle
\[
 t-t(x)\in[R/4,R/2],\qquad h/4\le v\le h/2
\]
inside the disk, label \(j\) beats both others by at least \(h/4\).
Unless the second alternative holds, \(C_j\) occupies area at least
\(Rh/32\) there. Unless the first holds, \(C_i\) occupies at least
\(h^2/4000\) in the small disk where \(v\ge.9h\). All cross pairs
are reversed. Apply the disk bound \(2R^3\mathcal T\) to both
orders to obtain the third alternative. Choosing \(R=h^{1/3}\)
equalizes the powers of \(h\) in the two geometric costs.

### One cluster of triple mixing points

On the entire MT1 range, in its frame, set
\[
 H(e)=(3\cdot10^{51}e)^{3/7}.
\]
Every winning depth in \(B_{6.2}\) is below \(H(e)\). Indeed
take the comparison \(C=B\) from MT1. On \(B_{6.3}\) density
exceeds \(10^{-10}\), hence the three left sides in MT2 are
bounded by \(2\cdot10^{12}e,2\cdot10^{46}e,2\cdot10^{46}e\)
on any subdisk. A gap at least \(10^{-9}\) in \(B_{6.2}\)
already contradicts MT1 by the winner area test at radius
\(10^{-10}\). If \(H(e)\le h<10^{-9}\), then \(h/10>16000e\),
so the area hypothesis holds. Take \(R=h^{1/3}\le .001\).
Even the smallest of the three right sides is at least
\(h^{7/3}/128000>2\cdot10^{46}e\). This proves the bound.
In particular \(H(e)<10^{-36}\) for \(e\le10^{-140}\).

In \(B_5\) there is an adjusted triple tie, and **the entire set**
\(G\cap B_5\) has diameter at most \(3\cdot10^{30}e\).
To see existence, on the circle of radius .01 no label with
minimum linear score can win, since the linear score spread is
at least \(\sqrt3\,|x|/2\) and \(H(e)<10^{-14}\).
Interpolate the centered adjusted scores \(F_i-\beta_i-1/3\)
linearly to the reference score vector. A zero in this homotopy
on the circle would make a minimum linear label an adjusted
winner. Thus the degree at zero is that of an invertible linear
map, of absolute value one. Each adjusted triple tie belongs
to \(G\) by the price bound.

For the diameter statement, start the separated set of MT1
with any two proposed points at distance at least \(a\).
The total weight of deleted points and survivors of norm at
least \(4\cdot10^{-10}\) is at most \(10^{46}y\le
10^{46}\cdot65a<2\cdot10^{-7}\). Each of the two proposed
points has density above \(5\cdot10^{-7}\). Both would have
to be the sole possible remaining survivor. This contradiction
proves the claim. Also every \(p\in G\cap B_5\) has
\(\sqrt3\,|p|/2\le H(e)+6e\) by taking a winner within \(6e\)
for its minimum linear label. Below the earlier interval's
noise cutoff the same results follow directly for the tripod
using these \(6e\) witnesses and the tie at the origin.

The diameter bound localizes all central triple ties. It allows
multiple ties in the same cluster and does not assert regularity
of any of them.

## Passing to exact optimality

We detail the parameter changes in the
[exterior](THREE_CELL_NEAR_ONE_LINEAR_REGRET_EXTERIOR.md),
[relative seam](THREE_CELL_NEAR_ONE_RELATIVE_SEAM.md) and
[rotation gauge](THREE_CELL_NEAR_ONE_ROTATION_GAUGE.md) proofs.
Their stated intervals alone would not give the result here.
Take \(10^{-165}\le e\le10^{-140}\) and impose
\(S'_r(A)\le S'_r(T)\) for this step only. Use fixed lengths
\[
 \ell=2\cdot10^{-38},\quad s_0=2\cdot10^{-26},\quad
 q=8s_0/5,\quad \ell\ge\sigma^{1/3},\quad s_0\ge7\cdot10^{11}\ell .
\]
Here \(\ell\) measures a depth allowance. MT2 supplies the
depth test directly, so \(\ell\ge L(A)^{1/3}\) is unnecessary.

### Binary cones and graphs

The three-line strip estimate with width \(\sqrt{L(A)}\)
gives \(d(A,T)\le4\sqrt{L(A)}<10^{-50}\) (take a limit at zero).
In CF3–CF4 the parameter \(\sqrt{d(A,T)}+e<2\cdot10^{-20}\),
so the exterior proof gives \(\|\beta\|<10^{-5}e\).
For \(6.2\le |x|\le12\), test at radius \(10^{-16}\) with
density above \(10^{-33}\). For \(12\le|x|\le20.1\), use the
weighted exterior seed proof there with \(a=1/4000\). Its
midpoint and repair bounds use only \(21a\le.0105\), the price
bound and \(4e\le a\). The area fraction in units of \(a^2\)
is at least \(1/16384\). Density through \(20.101\) exceeds
\(2.4\cdot10^{-89}\). A winning gap of \(1/2000\) would cost
at least \(2.4\cdot10^{-89}/(4000^3\cdot16384)>2\cdot10^{-104}\)
in the outer range and more in the inner range.
Thus MT2 and the cone depth \(|x|/18\) give the pure exterior
and the two incident labels in the \(1/17\) cones from
\(8192\ell\) to 20.1. The radius-1.01 seeds at distances
\([69/4,173/10]\) are pure as in CF5. Its rolling argument
and EG0 at 20 give the same conclusion out to infinity.

For clarity we obtain the common crossings from the actual-tie
graphs. Use the weighted long-collar proof with center norm at
most seven and \(1\le b,\ eb\le10^{-28}\) as in the global
outgoing graphs of the rotation gauge. Put \(T_b=100(b+1)\).
Here are the smallness tests in that proof.

* At \(b_0=10^{26}, U_0=10^{93}\) we have
  \(10^{34}T_{b_0}^2<U_0,\ eU_0\le10^{-47}\).
  At all recentered points use \(M=8\) in
  [SL1](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md) with \(R=U_0,L=6\)
  and \(e10^{25}(M+1)(T_{b_0}+1)^2<1\) in
  [QS1](THREE_CELL_NEAR_ONE_QUADRATIC_BINARY_SUPPORT.md).
  The ball of radius \(8U_0+8T_b\) in noise units supplies the
  binary support. For \(H=1024,\ L_0=b_0/4\) the AF5 and AF24
  terms from center drift, variance and plateau truncation are
  bounded by \(10^{-130}\) even allowing a factor \(10^6\) on
  \(8e+e^2(L_0+1)+(L_0+1)\exp(-L_0^2/2)\).
  Substitution in AF23 gives
  \(2\cdot10^{-6}/(1+L_0-3H)+3\cdot10^{-130}/.39<9\cdot10^{-32}\).
* The RF2 local area error remains below \(2.23\cdot10^{-20}\)
  and the calibration error below \(3\cdot10^{-18}\).
  For RF1 use \(R=2T_b,\ eR<4\cdot10^{-26}\),
  \(R<400\cdot10^{137}\) and the same price bound. These are
  within the rotation gauge's force and midpoint ratio tests
  (\(4\cdot10^{-19}\) and \(10^{-23}\), respectively).
  The weighted one-fill test uses \(\exp(16eT_b+8e|z|)\)
  and the SL4 errors divided by \(T_b\) are bounded by
  \(4\sqrt2\pi10^{-5}eT_b+1.5\cdot10^{23}\pi^2(eT_b)^3\).
  Thus the two-track exclusion with upper bound \(2.52T_b\)
  and the slope \(10^{-13}\) in the actual frame persist.

For each old tangent \(s_0/2\le t\le6.1\), take
\(eb=\min(t/8000,10^{-28})\). The required physical radius
\(8eU_0+8eT_b<.11t\) stays binary at an outgoing tie.
The graph points at intrinsic tangents \(\pm b/2\) lie inside
\(B_{6.2}\), and MT2 gives depth \(<10^{-36}<10^{-4}eb\).
The old tangent projection is therefore strictly monotone with
old graph slope below .001. Any two crossings on one fiber are
within \(2\cdot10^{-4}eb\) and lie in the same actual chart.
The two pure sides give existence. This gives the finite graphs
and their orientation. Use the small-radius EG2 proof in the
rotation gauge with \(R=s_0\), since \(\sigma/R<10^{-20}\)
and \(s/\sigma\ge10^{12}e^{-2/3}\) for \(s\ge7.9R\).
This gives the three outgoing graphs up to infinity.

### Common sections and relative costs

At the common tangent \(s_0\) the old heights are below
\(10^{-36}<256\ell\). By MG3 the exact fit has
\(|p|\le3\cdot10^{-36}\), \(|\tan\vartheta|\le5\cdot10^{-11}\).
Thus \(|p|/s_0<1.1\cdot10^{-9}\) and the fitted crossing
tangents satisfy \(|b_*/s_0-1|<3\cdot10^{-19}\).
The normal observation window to \(q/8\) has pure sides by
MT2. The exterior proof now gives height below .00051 through
fitted tangent 20, as
\(1/2000+20.1|\vartheta|+|p|<.00051<1/(16\cdot60)\).
The separation tests use \(q\ge8\cdot10^{11}\sigma^{1/3}\),
\(q<5\cdot10^{-26}\), \(q/4>3\sigma\). In MP3 check the
curvature term directly at the **smallest** noise length:
\[
 1.66\cdot10^{10}q^7/e<.012 .
\]
The remaining terms use \(q<5\cdot10^{-26}\),
\(\log(1/e)<380,\ |p|<10^{-30}\), giving the same compact
reserve \(J_{\rm ph}/2-10^{-7}e|p|^2\).
The low and high profile estimates use the same height and
separation bounds, \(10(1-r)/\sigma<10^{-50}\) and
\(|p|(6+2L_{\rm tail})<10^{-28}\) with \(L_{\rm tail}<43\).

For RS1 choose \(b=10^{-32}/e,\ L=b/32\). Its support radius
is below \(s_0/100\), \(32eL\) is below the fitted distance
from the apex and the angle guards follow from the finite graph.
We have \(10^{106}<L<e^{-1}\), \(eL=10^{-32}/32\). In RS2 the
midpoint logarithm is bounded by \(10(e^2+eL/4+(eL)^2)\),
well below the kernel allowance \(10^{-5}\) together with the
squared slope. The relative exponential tails use only
\(L>10^{97}\) and \(\log(1/e)\le848\).
In the seam cost replace \(e^{-1}L^{-2}\) by
\(32^2\,10^{64}e\). Relative to the half reserve
\((10^{-11}/2)(1-r)L_{\rm out}\), the leading debit is below
\(1.3\cdot10^{31}10^{128}e^2\). The \(e^{42}\) remainders
are absorbed as in RS1.

Finally the rotation gauge uses its own patch length
\(\min(s_0/100,10^{-30})/(4e)>10^{97}\). Its relative
slope comparison RGA–RGG and cyclic price cancellation use
the graph slopes, crossing tolerances and \(q,p\) bounds just
verified. Hence either the compact reserve pays the rotation
term or \(\mathfrak g^2\le M_\circ/400\) in the high branch.
MG8 with the preceding seam allowance is strict unless the
partition is the fitted centered tripod, as in the conclusion
of the rotation gauge.

If uniqueness or optimality failed in the added interval,
[AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and the previous
upper interval would give a rightmost failure with
\(10^{-165}<e\le10^{-140}\), a nonsimplex maximizer and
\(S'_r(A)\le S'_r(T)\). The dimension reduction of
[Heilman and Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
puts the maximizer in a plane. The preceding strict comparison
excludes it, proving MT3.

Run the [scalar checks](check_three_cell_near_one_multiscale_tilt.py)
with Python 3 and assertions enabled. They check the new numerical
inequalities. The analytic estimates and the earlier proofs remain
inputs. The interval between .90264 and the upper range remains open.
