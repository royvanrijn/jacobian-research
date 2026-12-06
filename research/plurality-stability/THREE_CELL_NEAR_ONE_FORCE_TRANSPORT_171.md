# Short cut transport and the near-one comparison at noise length 10^-171

The centered regular three-cell simplex uniquely maximizes Gaussian
noise stability among ordinary balanced partitions in every
dimension \(d\ge2\) for
\[
                        1-\tfrac12\,10^{-342}\le\rho<1 .
\]
The sharp asymptotic balanced low-influence voting bound follows on
the same interval. The new comparison covers \(10^{-172}<e\le10^{-171}\),
where \(e=\sqrt{2(1-\rho)}\), and the previous composition covers the
smaller noise lengths. The change to the binary collar input is
proved first.
[Previous composed comparison](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_172.md)

## A wide collar from short calibrated cuts

Let \(A\) be an actual ordinary balanced planar Gaussian noise-stability maximizer. In the notation of (SL1) write \(e=\sqrt{2(1-\rho)}\) and suppose that the coarse label mismatch from a centered simplex is at most \(10^{-8}\). Suppose \(0<e\le10^{-160}\), the original physical center \(x_0\) is a pair tie with \(|x_0|\le15\), and the actual centered score prices satisfy
\[
                            |\beta|\le2\cdot10^{56}e^2 .
\]
In noise coordinates suppose that almost every point of \(B_{8\cdot10^{93}}\) has one of the two incident labels. Then in the oriented normal frame at the tie the square \([-10^{36},10^{36}]^2\) contains exactly one active interface graph. It has slope at most \(10^{-15}\), passes through the center, and separates the two incident labels. This replaces the support of order \(10^{111}\) used for the same half-width in the latest composed near-one argument. The statement assumes the indicated two-label window.

### Short cuts at all ties

Put \(b=10^{36}\), \(T=100(b+1)\), \(b_0=10^{24}\), \(U_0=10^{93}\), and \(H=128\). At every tie \(y\in B_{3T}\), (QS1) with half-width \(b_0\) and support \(U_0\) supplies a binary graph of slope at most \(\Lambda=2\cdot10^{-6}\) in its own actual oriented normal frame. The support at \(y\) lies in the original binary ball with room to spare. The same quantitative binary regularity gives smooth local graphs. The physical centers of all these local charts have norm at most sixteen.

Extend a graph in this frame by constants beyond its endpoints. This preserves its slope bound. The extension and true configuration agree in the centered square of half-width \(b_0\). On the tangent interval \(|s|\le L=b_0/4\) about the tie, the Euclidean score comparison has agreement radius at least \(b_0/4\). Its height there is at most \(\Lambda L\). Apply (AF5) and (AF24), using \(R=L/2\) in those bounds, to get \(\epsilon_1,\epsilon_0<10^{-158}\). The primitive estimate (AF23) at all \(|s|\le3H\) is bounded by the constant
\[
      A_*=\frac{\Lambda}{1+b_0/4-3H}
                  +\frac{3\cdot10^{-158}}{\phi(0)}
                         <9\cdot10^{-30}.
\]
The graph passes through the local origin with derivative zero there. Using (AF17) in subintervals of lengths at most two and continuity of the derivative gives
\[
 |f'(s)|\le 46 A_*(1+|s|/2),\qquad
 |f(s)|\le 46 A_*(|s|+s^2/4)\quad (|s|\le3H).
\]
Its ordinary area mismatch from the actual-tie tangent halfplane in \(B_{3H}\) is therefore at most \(230 A_* H^3\). On the cross-cut \(\Gamma_y=[y-HN(y),y+HN(y)]\), (RF2) compares its force to \(c w_y J^\mathsf{T}N(y)\) with error below \(5\cdot10^{-19}w_y\). Here \(N\) is the same oriented normal into the first incident label, \(w_y\) the physical midpoint density at the center, and \(c=\sqrt{2/\pi}>3/4\). The calibration controls the direction and magnitude together.

### Continuing the tracks

Follow the oriented tangent of a zero starting at a point \(x\in B_{2b}\), separately in either direction for length \(101T/100\). Local score regularity gives a smooth unit-speed track for as long as it stays in the indicated ball. Stop provisionally at the first point with \(|N(y)-N(x)|=5\cdot10^{-16}\), if this occurs at or before the prescribed length. Up to such a point the track projects with strictly positive derivative onto its initial tangent, so it is an injective graph over that direction. Its points remain in \(B_{3T}\).

Join the corresponding endpoints of the seed and terminal normal cuts as follows. Translate the entire track by \(+HN(x)\) for one side and by \(-HN(x)\) for the other. At the end append the short segments to \(y\pm HN(y)\). The resulting side paths have total length below \(3T\). They have actual phase depth at least \(H/2\): in the short graph centered at an arbitrary track point, the translated point has normal coordinate into the appropriate phase greater than \(.99H\), tangential distance less than \(.01H\), and every point of its \(H/2\)-ball is on the correct side by the local slope at most \(2\cdot10^{-6}\). The endpoint adjustments of length at most \(5\cdot10^{-16}H\) satisfy the same inequalities after allowing a \(10^{-12}H\) extra tangential error. The same argument applies after reversing the direction of traversal.

For the force comparison use (RF1) with \(R=2T\), and depth \(H/2\) on the two side paths. This use for curved joins follows directly from the Stokes proof of (RF1). The strip between the two parallel translates of the graph is a Lipschitz domain. The final tilted cut can be substituted for the vertical cut by adding or subtracting the two small signed triangles at the interface point. The resulting signed area has multiplicity in absolute value at most two, and its only joining boundary is the two paths just described. This is precisely the multiplicity bound in (RF1). All of the region lies in \(B_R(x)\).

The error in (RF1), normalized by the seed's density \(w_x\), is below \(10^{-37}\). Indeed its drift terms are bounded using \(e\le10^{-160}\), \(|\beta|\le2\cdot10^{56}e^2\), and \(R=2T\), and its tail is below \(10^6 R\,100!/256^{100}<10^{-37}\). The density ratio differs from one by less than \(10^{-116}\), from the exact midpoint Gaussian weight at distance at most \(2eT\). Comparing both calibrated short cuts and this ratio gives
\[
       c|N(y)-N(x)| < 2\cdot10^{-18}.
\]
This rules out a first stopping point. In particular there is no return to the seed, since the continued tangent projects strictly positively onto the initial tangent. The track extends to the specified length and projects to an interval containing \([-T,T]\). Its slope is less than \(10^{-15}\) in the initial frame.

At every point of a track the normal segment of half-length \(21/10\) in its initial frame has the indicated labels on either side. Use the short graph through that point and (SL2) for the segment's crossing direction. This is the single-track input in the arclength proof of (QS1) and the two-track test of (SC1). If two tracks approach within \(4.2\) on their measured subarcs, compare at the same tangent coordinate on the first track. The second point and its matching first graph point differ by less than five in that normal direction. The (SL2) bound with \(L=6\) makes each zero on the segment a strictly upward crossing in the first track's frame. Hence the tracks meet. The common contact normals and the uniform normal drift along each track then give a common positively projected frame, where local score uniqueness propagates the coincidence along the overlap. Otherwise the two measured first-endpoint strips are disjoint. They contribute more than \(2.54T\) to the widened ordered cut in \(B_T\). The one-fill competitor and repair in (SC1) give cut less than \(2.52T\). Its noise and density guards hold here. This excludes all other tracks through \(B_{2b}\). The regular interface through zero is the required unique graph on the square.

The calibration and transport use the same normalized midpoint stress
on both cuts. The no-second-track step uses actual balanced
maximality through the constant-fill comparison.
[Fixed local collar, QS1–QS4](THREE_CELL_NEAR_ONE_QUADRATIC_BINARY_SUPPORT.md)
· [Two-track cut test, SC1](THREE_CELL_NEAR_ONE_SHORT_COLLAR.md)
· [Normalized force comparison, RF1–RF2](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md#relative-force-comparison-at-bounded-physical-centers)
· [Gaussian score and slope estimates, AF5 and AF17–AF24](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md#inverse-radius-fitting-on-a-small-slope-binary-collar)

## Coarse bounds for the added noise decade

In the unpriced entrance retain the clock, transfer, and volume
estimates of the preceding proof. Its perimeter excess is at most
\(2.27\cdot10^{144}e+108\sqrt e\). Here \(\sqrt e\le3.17\cdot10^{-86}\).
The same perimeter deficit comparison gives \(d(A,T)<10^{-8}\)
at \(e=10^{-171}\) and throughout the added decade. Thus all later
applications of priced local minimality use the established coarse
alignment.

In the second packing use physical cutoff \(M=100\). The planar
Gaussian tail outside this ball is \(e^{-5000}<10^{-2000}<e^3\)
on the added decade. Keep the witness displacement cutoff
\(L=4(n+1)\), independent of \(M\), with \(10^{-(n+1)}<e\le10^{-n}\).
The model transfer uses the same \(67(M+3)\) multiplier and smaller
\(M\). With packing length \(1.3\cdot10^{-43}\) the rough clock
gives \(d<2\cdot10^{-29}\) by the pre-Young inequality. Use central
split radius \(3\cdot10^{-25}\) in its rough inversion and the
coarea fit on \(B_{9s/8}\) at packing separation \(s\). The three
phase-witness areas, rough model tolerance, and correct-label
companion prism pass the same checks with these numbers. The
intrinsic count then bounds the packed weight by one as before.

The refined balanced clock still has perimeter error at most
\(10^{48}e\), label change at most \(5\cdot10^{13}e\), and linear
regret bounded by \(8400\cdot10^{48}e\). At the larger noise
endpoint its actual label mismatch is below \(10^{-59}\) and
its square root below \(3.2\cdot10^{-30}\). The centered dyadic
pivot and pressure estimates give
\[
                 |p_{\rm phys}|<2.6311\cdot10^{-57},
                 \qquad |\beta|\le2\cdot10^{56}e^2 .
\]
The numerical bounds are taken at the largest noise length
and the worst inherited packing index. The minimum noise
length for a tail estimate can be kept at \(10^{-368}\).
[Unpriced local-gradient entrance](THREE_CELL_NEAR_ONE_UNPRICED_ENTRANCE.md)
· [Triple-centered fit and rough inversion of the previous composition](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_172.md)

## Revised far inversion, launch and chart

Use far fitting length \(6.55\cdot10^{-26}\), allowed far depth
\(3.07\cdot10^{-30}\), and physical inversion disk radius
\(1.13\cdot10^{-16}\). The scale \(3.07\cdot10^{-30}/(5e)\)
in the far inversion is above \(16000\) with the required binary
neighborhood and the same density floor \(2.9\cdot10^{-44}\).
Formula (WD2) gives the same phase witness coefficient \(1/8\)
on that radius. The fixed-orientation fit still has smaller
area error than that witness. If a pair tie lay past the new
allowed depth, the same opposite-phase strip calculation
from the preceding proof would give linear regret strictly greater
than \(8400\cdot10^{48}e\). The longer far angle comparison
uses the unchanged test radius \(5\cdot10^{-24}\).
[Far inversion geometry](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_172.md#packing-and-the-far-phase-depth-test)
· [Large-window phase density, WD1–WD2](THREE_CELL_LARGE_WINDOW_PHASE_DENSITY.md)

In the mesoscopic binary fits keep the phase depth ratio
\(\alpha_{\rm b}=.129\) and enlarge the area tolerance to
\(\xi_{\rm b}=2\cdot10^{-6}<\alpha_{\rm b}^2/400\).
For an actual winner at distance at least \(\alpha_{\rm b} t\)
from its model phase, (WD1) now rules it out directly by the
area tolerance on the ball of radius \(\alpha_{\rm b}t\).
The other inclusion follows by measuring the model halfplane
inside a test ball as in the previous proof. The actual
windows have \(\alpha_{\rm b}t\ge4\), bounded physical centers,
and \(16\alpha_{\rm b}et(M+2)<10^{-14}\). This permits the
enlarged far scale without enlarging the winner-set depth
error relative to each local window.

The wide anchored graph input for the launch and the chart is
now supplied by the short cut transport proved above. Both
original required widths \(4\cdot10^{32}\) and \(10^{33}\)
are inside its square of half-width \(10^{36}\). Use its
slope \(10^{-15}\) for the phase-side joins. This is smaller
than the \(7\cdot10^{-8}\) slope allowed in the preceding
wide graph argument. The force calibration on the starting
half-cut of length \(65\) uses the direct AF17/AF23 fit in its
actual tie normal frame. The area error there is below
\(6\cdot10^{-22}\). Thus the force argument uses this area
error in place of a more stringent long-graph slope.

Take launch radius \(R=3\cdot10^{114}\), with arm length
\(5.5\cdot10^{112}\), observation radius \(5\cdot10^{113}\),
and chart scale \(2\cdot10^{94}\). The original binary
regions of the launch and the chart contain all the new
support balls of radius \(8\cdot10^{93}\). The shorter launch
uses the triple-centered fit on \(B_{9eR}(p)\) with
\(\xi_{\rm launch}=10^{-28}\) and
\(\alpha_{\rm launch}=2.2\cdot10^{-13}\). The area allowance
remains below \(\alpha_{\rm launch}^2/400\), and the
normalized (QCG5) estimate stays below
\(\xi_{\rm launch}/81\). The descending crossing and launch
force comparisons retain their former angle and slope bounds.
[Triple-centered launch fit, QCG4–QCG5](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_172.md#a-smaller-three-phase-fit-at-a-true-triple)

## Relative comparison and replay

At the good shell the bound for \(\sqrt{\mathcal E_{\rm loc}}\)
is \(4\cdot10^{-112}\) and the fitted shell height is below
\(10^{-87}\). The mass prefactor is at most \(2.04\cdot10^{174}\)
at \(Q=21R/80\). The directed shell, curvature, and pressure
calculations give linear pinning coefficient less than \(.43\)
times the target \(51\cdot10^{-54}\), with annular error less
than \(10^{-74}\) times its square. These bounds retain the exact
pinning and inverted exterior comparisons. The two final signed
comparison coefficients exceed \(.0019\).
[Relative midpoint comparison](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md)

The inherited strict equality characterization in the
aligned core and exterior comparison rules out any other
maximizer. The same dimension reduction and balanced
low-influence implication as in the previous theorem apply.

Run the directed scalar checks and inherited comparison replay
from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_near_one_force_transport_171.py
~~~

[Checker](check_three_cell_near_one_force_transport_171.py)
· [Inherited phase, pressure and exterior checker](check_three_cell_near_one_short_launch_172.py)
