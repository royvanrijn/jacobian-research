# Charging perimeter before tilt near correlation one

Put \(e=\sqrt{2(1-r)}\). For \(0<e\le2\cdot10^{-48}\) we obtain
the following two conclusions.

* **PT1.** Every balanced planar maximizer \(A\) has a unique
  regular adjusted triple tie in \(B_5\). Every point there of
  \(G=\{\min_i T_r1_{A_i}>1/3000\}\) lies within \(10e\) of it.
  Some regular simplex frame gives linear regret \(L(A)\le5\cdot10^4 e\).
* **PT2.** In every dimension at least two the balanced Gaussian
  three-cell maximizer is uniquely the simplex cylinder up to orthogonal
  maps, label permutations and null sets for
  \[
                          1-2\cdot10^{-96}\le r<1 .
  \]

For \(e\le10^{-49}\) use [matched tangential weights (7)](THREE_CELL_MATCHED_TANGENTIAL_WEIGHTS.md#unrestricted-application-near-one),
including zero regret for the simplex itself. Work on
\(10^{-49}<e\le2\cdot10^{-48}\) below. We give the changes to the
proof there, using the notation of [BNE1–BNE3](THREE_CELL_BINARY_NORMAL_ENERGY.md).
The key is a preliminary perimeter estimate before trying to bound
the number of mixing points by tilt. It permits the sharper polar
estimate for a rounding even though the rounding need not be balanced.

## Spacing

Keep \(R=10^{19}, U=.08R,K=305\). Set
\[
 a=9\cdot10^{16}e,\quad b=2.4\cdot10^{-22},\quad
 \delta_0=1/(1.8\cdot10^{17}),\quad \lambda=3.5\cdot10^{-13}
\]
in the separation row. Keep the junction row of BNE unchanged.
Use the winner area lower bound \(.26t^2\) for
\(16000e\le t\le8\cdot10^{-6}\) through radius 101.
In [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md) the log corrections
are bounded by .0009 below and \(.0009+.0001|z|\) above. This
retains factors .999 and 1.001, with the larger radius in the
subtraction and the same two steps from .84 to 1.36 as in BNE.
The flattening bounds are \((101\pi+67\cdot101)K^2\) times
\(2b\) and \(2Re\) respectively. The trace surcharge remains
below .045, the incidence cost below each row's \(\lambda\), and
\(4(30800)K(200\lambda)<(.26m)^2\) for \(m=.2,.02\) respectively.
The two mean shifts in BNE (1) are below .038 and .0035. The
exceptional length and sorting bounds BNE (2)–(3) still give the
two fits. Thus separations in \([a,b]\) in \(G\cap B_{100}\)
are impossible.

## A first estimate with no orientation

Take any maximal \(a\)-separated set in \(G\cap B_{100}\) and
let \(W\) be the sum of the standard planar Gaussian densities at
its points. For the [RR1 rounding](THREE_CELL_RANK_ROUNDING.md)
\(B\), let \(D,D_1\) be the Gaussian mass and first absolute
moment of mismatch with \(A\), \(P\) perimeter counted once and
\(P_*=3/(2\sqrt{2\pi})\). By BNE (4),
\[
 Y=P(B)-P_*+300D+D_1,\qquad y=\mathbb E Y\le700e+400aW .
\]
By [CN1](THREE_CELL_CONDITIONAL_NORMALS.md), the nonnegative
centroid deficit \(\delta=P_*^2-W_1(B)\) satisfies
\[
 \delta\le(200/11)(P(B)-P_*+24D^2)\le(200/11)Y,\quad
 Y\ge276D+D_1 ,
\]
using squared quota error at most \(2D^2\) and \(D\le1\).

The open disks \(K\) of radius \(b/2\) about the centers are
disjoint. Each contains disks of radius \(.49b\) about witnesses
of all three labels within \(6e\) of the center. Each label has
area at least \(.26(.49b)^2\) there in \(A\). By
[MT (2)](THREE_CELL_NEAR_ONE_MULTISCALE_TILT.md) the expected
ordinary mismatch area in \(K\) is at most \(3eb\). With
probability at least .99 it is at most \(300eb\), leaving all
three areas \(m_i\) in \(B\) above \(.06b^2\).

For an indicator \(u\) on \(K\) with mean \(\bar u\),
\[
              \int_K|u-\bar u|\le 2b\,|Du|(K).
\]
Indeed average the absolute difference at two uniform points.
For smooth functions integrate the gradient along their segment
of length at most \(b\). Holding one endpoint fixed, change the
other to the intermediate point, using Jacobian factor
\(\min(t^{-2},(1-t)^{-2})\) by choosing the endpoint appropriately.
This integrates to two. For BV functions mollify on smaller
concentric disks and let their radii increase to \(b/2\).
Summing the left sides gives
\[
 2\left(|K|-\sum_i m_i^2/|K|\right)
 \ge2b^2\left(4(.06)-6(.06)^2/(\pi/4)\right)>.42b^2 ,
\]
since the largest sum of squares puts two masses at their minima.
The sum of variations is twice the ordinary perimeter inside
\(K\), so that perimeter exceeds \(.105b\). Allow .99 for density
and .99 for probability. Summing expectations gives
\[
 .1bW\le\mathbb E P(B)\le P_*+y,\quad
 y\le700e+4000(a/b)(P_*+y)<1.81\cdot10^{-6}                 \tag{1}
\]
where the last estimate follows by solving with \(a/b\le7.5\cdot10^{-10}\).

## Tilt on low-cost outcomes

Let \(\mathcal E=\{Y\le.000019\}\). By (1),
\(\Pr(\mathcal E^c)<.096\). On \(\mathcal E\) take the polar
frame of \(B\) and put \(L=L(B)\). Write \(z\) for the traceless
coefficient of [MR1](THREE_CELL_RATIO_REGRET.md). By RR7
\[
 L\le14\delta,\qquad z^2=2P_* L-L^2-\delta,\qquad z<.077 .
\]
Use the unbalanced estimate [principal paths (3)](THREE_CELL_PRINCIPAL_PATHS.md#a-flux-identity-for-the-two-attachments)
with \(\lambda_0=2\phi(0)D\le Y/276\), where \(\phi\) is the
one-dimensional standard Gaussian density. The mass can be corrected
by changing at most \(D\) since \(A\) is balanced. Integrating the
[WD1 Hessian](THREE_CELL_NESTED_WINNER_DISKS.md) with 100 right
endpoint panels gives
\[
       L\ge t(z-\lambda_0)-.17t^2/2,\qquad 0\le t\le.18 .
\]
At \(t=.18\) the lower bound for \(z\ge.045\) exceeds
\(14(200/11)(.000019)\). Hence take \(t=4z\) to obtain
\(2.64z^2\le L+.18\lambda_0\). Thus
\[
 (2P_*-14\delta-1/2.64)L
      \le\delta+.18\lambda_0/2.64,\qquad L\le23Y .
\]
Adding \(D_1\) or \(P(B)-P_*\) as in BNE gives
\(L(A),\mathcal T_\gamma(B)\le24Y\) on this event.

Now repeat the [midpoint deletion argument](THREE_CELL_MATCHED_TANGENTIAL_WEIGHTS.md#packing-around-the-midpoint-of-two-mixing-points)
on dyadic scales from \(b\) to spacing at least \(10^{-6}\).
For each deleted pair at distance \(s\) the six witness disks
of radius \(.42s\) fit in the midpoint disk of radius \(.921s\).
The event of mismatch at most \(600es\) in that disk has probability
at least .99 by MT (2) as extended in BNE. Its intersection with
\(\mathcal E\) has probability at least .89. There the reversed
groups have areas above \(.045s^2\) and force ordinary tilt at
least \(.045^2s/.921^3\) in every frame by
[TI2](THREE_CELL_TILT_INVERSION_COMPARISON.md).
Sum the local tilts multiplied by \(1_{\mathcal E}\), using overlap
46 at each scale and density factor .99. The probability bound is
needed separately for each pair. The final survivors except at most
one retain the BNE bound \(2\cdot10^{26}y\) from the unconditional
\(257Y\) estimate. Consequently
\[
 W_{\rm bad}\le
 \left(\frac{2(46)(24)(.921)^3}{.89(.99)(.045)^2}
                 +2\cdot10^{26}b\right)y/b
 <1.05\cdot10^6 y/b
\]
for \(y>0\), with zero cost if \(y=0\). Substituting
\(W\le.16+W_{\rm bad}\) gives feedback at most .315,
\(y<100a,\ W_{\rm bad}<.079\). Choose \(Y\le110a\). Then
\(L(A)\le2640a\), so \(4\sqrt{L(A)}<10^{-8}\).
Depth .001 through radius 6.2 costs at least
\(.0009(10^{-10})(.26)(3\cdot10^{-7})^2>2640a\).
The degree argument of BNE on the .01 circle gives a triple \(p\),
and \(G\cap B_5\subset B_a(p)\) since starting with two such
separated points would charge more than .15 to \(W_{\rm bad}\).

## Local fitting and continuation

The binary estimate BNE (6) and short-track argument apply unchanged.
In particular \(2Ue<10^{-7}\), the midpoint ratios are within .001
of one on that disk, the exterior bound per point remains
\(100(U+1)^2\exp(-U^2/16)\), and price span is at most \(200e\).
Use the junction fit and [matching argument](THREE_CELL_MATCHED_TANGENTIAL_WEIGHTS.md#matching-and-fitting-without-a-common-fitted-apex)
with these allowances.

* RF1 costs \(10^6[2(eR+100(eR)^2)+100eR+R\exp(-256)]<2.1\cdot10^{-21}\).
  The relative endpoint density error is below \(10^{-27}\), so
  the .0043 test and strip count hold.
* AF5 and AF24 cost less than \(10^{-48}\) with center norm below
  .02, height at most \(2R\) and binary depth at least \(.001R\).
  Keep the first three BNE tangent rows, allow normal change
  \(3\cdot10^{-21}\) in row four and slope \(6\cdot10^{-21}\),
  \(A_{\rm row}=7\cdot10^{-37}\) in row five. The RF2 allowance
  per end is \(100(230)A_{\rm row}128^3+10^{-40}\), including
  pressure and tail. The last strip half-width is below \(2\cdot10^{-30}\).
* The AF12 errors in each force and corrected local moment are
  below \(10^{-28}\) and \(2\cdot10^{-28}\). The summed force plus
  normalized summed moment costs at most
  \(10^4eR+10^8 R\exp(-5000)<3\cdot10^{-25}\).
  Since \(A_0>.1\), the tangent sum and its normalized moment
  are each below \(1.2\cdot10^{-23}\). Regularization and rotation
  cost \(4\cdot10^{-23}\) and \(7\cdot10^{-23}\), so direction errors
  are below \(1.5\cdot10^{-22}\). The shell mismatch length is
  below \(10^{-19}\) per circle. Hence
  \(I\le(3\cdot10^{-17})^2+\pi\rho^2\exp(-5000)<10^{-32}\).

With \(Q=2R\), \(a/e=.009R\), the observation disks of radius
12 still fit. By the translated estimate (6) in the matched proof,
the area error per disk is below
\[
 1460(12)^2\left[9000(101+.48)eQ^{3/2}+2\sqrt{8I}\right]<4\cdot10^{-8}.
\]
Thus the same Gaussian transfer gives adjusted score errors below
\(10^{-4}\) and contrast gradient errors below .01. The rank test,
common orientation and degree give exactly one regular tie. The
local model test on radius .05 about each fitted vertex puts every
mixing point in \(B_5\) within \(10e\) of the tie.

Restart the covering at that tie. It survives the deletion estimate,
and its contribution uses radius \(10e\). Hence
\(y\le1340e+.315y\). Choose \(Y\le2000e\) and obtain
\(L(A)\le5\cdot10^4e\le10^{-43}\), proving PT1.
Use radius \(8\cdot10^{-6}\) in BNE3 to exclude depth one through
12 and .01 through 7.11. At \(p\) first exclude depth \(10^{-7}\)
with radius \(10^{-8}\). Depth \(d\ge10^{-13}\) would then cost
at least \(.9(.1)(.26)d^3/100\) using radius \(d/10\). Thus
\(|p|<2\cdot10^{-13}\). In [UA2](THREE_CELL_UNIFORM_ARM_COMPARISON.md#a-translation-price-estimate)
clip at 20 with \(\lambda_*=\sqrt{d(A,T)}+e<3.6\cdot10^{-11}\).
The normalized disagreement moment is at most
\[
 (4\lambda_*^2+1100(20)\lambda_*)/2+42\exp(-200)10^{49}<4.1\cdot10^{-7}.
\]
The price span is below \(10^{-6}\sqrt{1-r^2}\).
These depth, price and location bounds give the pure seeds,
proper arms and remote repair exactly as in UA3. At a rightmost
failure supplied by AC6, planar reduction and UA1 with OA2 would
contradict the fixed-partition derivative comparison as in BNE3.
This proves PT2.

The spacing argument still requires \(a<b\), and the absorption
of the tilt cost requires the stronger \(400a(1.05\cdot10^6)<b\).
The preliminary perimeter estimate alone does not remove either
restriction.

## Replay

Run the [directed arithmetic checks](check_three_cell_perimeter_before_tilt.py)
with python-flint and assertions enabled.

    python3 research/plurality-stability/check_three_cell_perimeter_before_tilt.py

These check the changed numerical margins. The analytic proofs of
the local estimates, rounding, matching and continuation are inherited
as indicated above.
