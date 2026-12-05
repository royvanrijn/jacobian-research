# Triple-centered launch fitting on the observation disk

The centered regular three-cell simplex uniquely maximizes Gaussian
noise stability among ordinary balanced partitions in every
dimension \(d\ge2\) for
\[
                        1-\tfrac12\,10^{-344}\le r<1 .
\]
The sharp asymptotic balanced low-influence voting bound follows on
the same interval. Put \(e=\sqrt{2(1-r)}\). The composition below
covers \(10^{-368}<e\le10^{-172}\). The preceding near-one theorem
already covers the smaller noise lengths.
[Previous composed comparison](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_177.md)

## A smaller three-phase fit at a true triple

In a physical disk \(B_w(p)\), use the fixed reference label vectors
\(c_i\) of side length one. Let \(B\) be the ordinary rounded clock
partition. Define its ordinary perimeter \(P\) and its ordinary
reference tilt \(\mathcal T\) on this disk as in (TI1). Suppose that
\(\mathcal T/w\le .01\) and that each label of \(B\) has area greater
than \(2\sqrt{3w^3\mathcal T}\) on \(B_{w/1000}(p)\).
There is a translated regular tripod \(Y\) of the stated
orientation with
\[
                     |(B\ne Y)\cap B_w(p)|
                         \le16 w^{3/2}\sqrt{\mathcal T}.
                                                               \tag{QCG4}
\]
To see this, equalize the two wrongly ordered masses \(m_{ij}\)
for each pair of labels on \(B_w(p)\), using the projected
threshold in (TI3). The reversed-pair bound on this same disk
gives \(\sum_{i<j}m_{ij}^2\le w^3\mathcal T\). Put
\(\delta=2\sum_{i<j}m_{ij}\le2\sqrt{3w^3\mathcal T}\).
The total area of points whose actual label fails its thresholds
is at most \(\delta\). Thus each label has a good point inside
\(B_{w/1000}(p)\). With the origin at \(p\), every pair threshold
has absolute value at most \(w/1000\) by testing its two good
points. The two-normal inverse bound places all three intersections
in \(B_{w/500}(p)\).

Let \(S\) be the sum of the three cyclic thresholds and let the
threshold regions be \(P_i\). On any centered circle with radius
in \([w/100,w]\), the three active threshold rays cross once each
and the threshold regions cover the circle in their cyclic order.
As in (TI1), their labeled circulation has absolute magnitude
\(|S|\). The distributional curl of the clock label vector
\(F=\sum_i c_i1_{B_i}\) in \(B_w(p)\) has total variation at most
\(\sqrt{2P\mathcal T}\). By coarea and Stokes, one circle in
the given interval has length mismatch at most
\(\delta/(.99w)\) and bounds
\[
                        |S|\le
                     \sqrt{2P\mathcal T}+\delta/(.99w).
\]
Move each cyclic threshold by \(-S/3\).
These three consistent thresholds define the single translated
tripod, and the total strip area of their changes in \(B_w(p)\)
is at most \(2w|S|\). This gives
\[
   |(B\ne Y)\cap B_w(p)|
       \le (1+2/.99)\delta+2w\sqrt{2P\mathcal T}.
\]
The label vector flux gives \(P/w\le\mathcal T/w+2\pi/\sqrt3\).
The resulting coefficient is
\(2\sqrt3(1+2/.99)+2\sqrt{2(.01+2\pi/\sqrt3)}<16\).
All uses of a circular trace or flux are at almost every radius,
with exhaustion from inside the disk for the perimeter bound.
[Reversed pairs and threshold circulation, TI1–TI3](THREE_CELL_TILT_INVERSION_COMPARISON.md)

Apply this at the designated actual triple \(p\). The local clock
choice (TC4) supplies an ordinary balanced \(B\) with
\[
 |(A\ne B)\cap B_w(p)|\le4\cdot10^9 ew,\qquad
 \mathcal T/w\le b_*=\frac{8401E_B}{.13w}.
\]
The latter inequality uses the Gaussian density floor \(.13\)
on the physical disk. The actual winners at the triple have
area at least \(w^2/(16384\cdot10^6)\) each on
\(B_{w/1000}(p)\), by (DP2). After subtracting
\(4\cdot10^9 ew\), each still exceeds
\(2\sqrt3 w^2\sqrt{b_*}\). Thus the rounded clock fits the fixed
orientation by (QCG4), and the actual partition has normalized
mismatch on this disk at most
\[
                           16\sqrt{b_*}+4\cdot10^9 e/w.
                                                               \tag{QCG5}
\]
The directed check verifies these conditions for \(w=9eR\)
at the chosen launch \(R\), including the smaller
physical phase-witness radius. No exact ordinary balance of
the mass inside the observation disk is required.
[Local ordinary clock choice, TC4](THREE_CELL_NEAR_ONE_TILT_CLOCK.md)

The launch argument needs the phase-depth comparison on
\(B_{8R}(p)\) in noise coordinates. A fit on \(B_{9R}(p)\)
contains every phase test ball of radius \(\alpha_{\rm launch}R\)
with center in \(B_{8R}(p)\). Require ordinary fit area below
\(\xi_{\rm launch}R^2\), now obtained by the normalized test
\(\xi_{\rm launch}/81\) in (QCG5).
The two-sided sector comparison at depth \(\alpha_{\rm launch}R\),
the bound on the model apex, and all launch force and shell
constructions then use the same geometry. In particular
the other ternary fits of the bounded chart retain their
original transfer estimate.
[Use of the launch fit, CB3–CB4](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md#explicit-annular-graph-collars)

## Packing and the far phase-depth test

The unpriced \(10^{-48}\) entrance and its clock coefficient
from the preceding result are unchanged. The ordinary
\(10^{-8}\) coarse entrance passes at \(e=10^{-172}\).
In the priced comparison increase the packing length to
\(3.5\cdot10^{-44}\), with the same model tolerances and the same
uniform pressure bound in that step. Its rough count gives
\(d<7\cdot10^{-30}\).

Use central split radius \(2\cdot10^{-26}\).
For two retained centers at separation \(s\) at least the packing
length, apply the same threshold proof on \(B_w\), \(w=9s/8\),
about the first center. It suffices in this case to have good
points of all three labels in \(B_{w/8}\).
All pair threshold intersections then lie in \(B_{w/4}\).
Choosing the circulation circle in \([w/2,w]\) yields a length
error at most \(2\delta/w\) and area error at most
\(5\delta+2w\sqrt{2P\mathcal T}\).
The flux bound gives \(P/w<5\), since the normalized rough tilt
is below one. This proves an error at most
\(24w^{3/2}\sqrt{\mathcal T}\) on \(B_w\).

The three winner witnesses at the first retained center are
within \(4(n+1)e\) of it. The physical disks of radius \(w/16\)
at those points are within \(B_{w/8}\) and meet the radius
guards for (WD1). Every label has ordinary area at least
\(w^2/(400\cdot256)\) there. After subtracting the fixed rough
clock's transfer and the area of its bad-threshold points,
each label still has a good point. The normalized model error
relative to \(s^2\) now fits the two-center tolerance even at
the minimal separation. This comparison uses the same fixed
rough balanced \(B\) for the two retained centers.
The correct-label companion prism and the at-most-one-center
argument therefore apply at the enlarged central split.
The scalar inverse bound has coefficient below \(.1\) and
additive error below \(10^{-67}\), so the intrinsic packing
weight is again below one.
[Stronger winner density, WD1](THREE_CELL_LARGE_WINDOW_PHASE_DENSITY.md)

The refined balanced clock \(B\) therefore obeys the preceding
bounds \(\Delta\le5\cdot10^{13}e,\ E_B\le10^{48}e\),
\(L_{\rm lin}(B)\le8400E_B,\ \mathcal T_\gamma(B)\le8401E_B\).
The actual mismatch and its root are below \(3\cdot10^{-60}\)
and \(1.8\cdot10^{-30}\), respectively. The signed dyadic
pivot gives \(|p_{\rm phys}|\le8.3\cdot10^{-58}\) on the
added range. The price bound \(2\cdot10^{56}e^2\) is retained.
Both coarse phase-depth tests keep the preceding signed
regret proof using (QCG3).

For the tight far-depth test again use \(d_f=1.51\cdot10^{-30}\).
Take the fixed-orientation binary-fit disk of radius
\(b_f=6\cdot10^{-17}\). The actual binary neighborhood
contains the ball of radius \(2d_f/5\) about the tie.
The radius \(d_f/(5e)\) in noise coordinates exceeds \(16000\)
and is still within the physical radius guard. Thus (WD2)
makes the phase witness area \((d_f/5)^2/8\).
The fit error, including the clock mismatch, is below this
area with the same Gaussian floor \(\phi_f=2.9\cdot10^{-44}\).
Consequently the fitted line lies within \(d_f/5\) of the tie. If that tie lay beyond depth
\(d_f\) in the reference phase, the fitted opposite phase
would occur in an inside strip at depth at least \(d_f/2\).
Indeed the normal coordinates relative to the tie are
between \(-d_f/2\) and \(-d_f/5\) on that strip, with the
sign adjusted to the incident pair. The strip's area in
the disk is at least
\(2\sqrt{b_f^2-d_f^2/4}\,(d_f/2-d_f/5)\).
After the fit discrepancy its area exceeds \(.59b_f d_f\).
The surviving rounded wrong-label Gaussian mass is therefore
at least \(.59\phi_f b_f d_f-\Delta\). The corresponding
linear score regret is at least
\[
            \frac{d_f}{2}(.59\phi_f b_f d_f-\Delta)
                      >8400E_B .
\]
This contradicts the rounded clock estimate. This tight
inversion directly uses the correction's linear score loss.
The binary observation and density buffers contain the
enlarged disk, and the far calibration retains the same
tight depth, size and aperture.
[Far binary fit and strip geometry](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_188.md#fit-the-far-inversion-disk-in-the-fixed-centroid-orientation)

## A shorter full comparison

Use the following auxiliary radii and launch tolerances:
\[
 R=3\cdot10^{115},\qquad R_{\rm arm}=5.5\cdot10^{113},
 \qquad R_{\rm obs}=5\cdot10^{114},\qquad
 \Lambda=9.9\cdot10^{-11},\quad
 \alpha_{\rm launch}=2.2\cdot10^{-13},\quad
 \xi_{\rm launch}=3\cdot10^{-29}.
\]
The new fit at radius \(9eR\) meets its area target, and
\(\xi_{\rm launch}<\alpha_{\rm launch}^2/400\)
by the stronger winner density (WD1),
\(\alpha_{\rm launch}<\Lambda/400\).
The calibrated force and normal bounds, and the geometry of
the descending tests, apply at these values. The actual
good-shell direction estimate stays below \(10^{-10}\).

Use wide binary fit radius \(10^{36}\) in noise units
with slope \(7\cdot10^{-8}\).
For \(p_{\rm sup}=100(4\cdot10^{36}+1)\) the actual
quadratic support \(U=\max(10^{93},10^{34}p_{\rm sup}^2)\)
makes the sum of neighboring normal differences less than
\(6.4\cdot10^{-8}\) in (QS4).
The two endpoint comparisons cost at most \(2\cdot10^{-12}\)
each because \((10^{64}/U)^{1/4}<2\cdot10^{-12}\).
Hence the total normal difference is below \(6.5\cdot10^{-8}\)
and the projected graph slope is less than \(7\cdot10^{-8}\).
The single-sheet comparison continues on the same supports.
The support \(U\) is less than \(1.61\cdot10^{111}\), and the
chart scale is \(1.7\cdot10^{111}\). The (AF5) forcing cap is
\(2\cdot10^{-170}\). Its slope budget still has square root
below \(7\cdot10^{-26}\), so the original half-cut length
\(65\) and the short-cut area bound stay valid.
The final chart applies with the same graph accuracy as in
the preceding composition.
[Anchored binary support](THREE_CELL_NEAR_ONE_QUADRATIC_BINARY_SUPPORT.md)

For \(Q=21R/80\) the pinning mass prefactor is at most
\(6.42\cdot10^{175}\). The square root of the local shell
slope budget is below \(4\cdot10^{-113}\), and the lifted shell
height below \(10^{-87}\). The replay verifies that the
annular contribution is below \(10^{-74}\) times the squared
cut target, and the pinning linear term below \(.43\) times
the target. The two final comparison coefficients exceed
\(0.0019\).
The inherited strict relative comparison and exterior
confinement finish the result.
[Relative midpoint comparison](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md)

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B research/plurality-stability/check_three_cell_near_one_short_launch_172.py

[Unpriced clock coefficient replay](check_three_cell_unpriced_gradient_clock_172.py)
· [Composed directed replay](check_three_cell_near_one_short_launch_172.py)

The improvement is an unrestricted interval adjacent to one.
The intermediate correlation gap remains open.
