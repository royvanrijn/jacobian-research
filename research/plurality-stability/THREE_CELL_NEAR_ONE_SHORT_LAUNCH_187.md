# Signed centroid anchor for the dyadic physical pivot

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-374}\le r<1 .
\]
Write \(e=\sqrt{2(1-r)}\). Retain the short-launch comparison
of the preceding result on \(10^{-368}<e\le10^{-187}\),
with the changes below. The earlier theorem covers the smaller
noise lengths.

## Reduce the packing cost

Use \(S_0=2.4\cdot10^{45}\), \(\alpha=.1245\) and
\(\xi=9.4\cdot10^{-7}\) in both packings. The integrated
angular seam is wider at this tolerance and its Gaussian
tail still meets the transfer bound at the smaller \(S_0\).
The model geometry retains \(8\alpha<1\) and
\(\xi<\alpha^2/16384\).

In the unpriced entrance take length \(1.35\cdot10^{-58}\).
The packed weight is below \(1.4\cdot10^{116}\).
The local-gradient coefficient \(12500eS_0\) gives expected
perimeter excess below \(4.3\cdot10^{165}e\). After conditioning
and square repair the excess is at most
\(8.7\cdot10^{165}e+108\sqrt e\) in expectation.
The sharp centroid score bound of the preceding comparison
therefore gives
\[
 d(A,\operatorname{Orb}T)\le
      20e+\sqrt{80640(8.7\cdot10^{165}e+108\sqrt e)}<10^{-8}
                       \qquad(e\le10^{-187})
\]
on the covered decades. This first step uses the unpriced
transfer and the unpriced one-label fill.

In the priced packing take length \(\ell=2.15\cdot10^{-49}\).
The sector area lower bound \(.58(\ell/16)^2\) and the count
\(W\le1+(900/\ell^2)d\) still hold. The smaller blend radius
makes the nonnegative clock excess expectation coefficient
less than \(3.01\cdot10^{49}\) before the factor \(e\max(1,W)\).
The same \(11/10\) allocation and exact balance correction
give \(E_B\le3.4\cdot10^{49}e\max(1,W)\) and
\(\Delta\le5\cdot10^{13}e\).
The sharp pre-Young inequality gives the rough bound
\(d<6\cdot10^{-33}\) at \(e=10^{-187}\) and below.
For the two-center coarea test use a disk of radius \(9s/8\)
where \(s\) is the separation. This contains the two sets of
phase test disks since \(1+\alpha+4(n+1)e/s<9/8\).
The revised fit bound at \(s=\ell\) and the largest noise
is still below \(\xi s^2\), and the normalized error decreases
with \(s\) for the same rough clock.
Use central split radius \(1.3\cdot10^{-29}\).
The outer inversion sees the companion correct-label prism
with mass at least that radius divided by \(2000\).
As before \(W\le1/4+\lambda(1+W)+b\), now with
\(\lambda<.1\) and \(b<10^{-73}\). Hence \(W<1\).
The refined rounding gives
\[
  E_B\le3.4\cdot10^{49}e,\quad
  \Delta\le5\cdot10^{13}e,\quad
  d<5.3\cdot10^{-67},\qquad \sqrt d<7.3\cdot10^{-34}.
\]
The weaker upper coefficient \(2\cdot10^{56}\) in the
quadratic pressure bound remains valid.

## Anchor at a scale where linear regret controls the displacement

Use the same rounded \(B\) for the dyadic tripod fits.
Take \(R_0=1/800\) and \(R_{\min}=10^{17}\sqrt e\).
The phase witnesses in (DPV3) and its ordinary fit
bounds hold on this radius range. In particular its
normalized error at \(R_{\min}\) stays below \(4\cdot10^{-20}\).
Every fitted vertex is within one eighth of its fitting
radius from the actual triple \(p\). The coarse chart
estimate also gives \(|p|<R_0/8\).
Thus the reference apex \(0\) and the largest-scale fitted
apex \(a\) are both in \(B_{R_0/8}(p)\).

Choose an edge normal \(n\) with
\(\delta=|n\cdot a|\ge |a|/\sqrt2\).
Use the same outgoing strip from the dyadic comparison,
with tangential coordinate in \([R_0/4,3R_0/8]\) from
\(p\) and normal coordinate between the two edge lines.
Its two labels are distinct between the two tripods and
the spectator is absent. Its tangential width is \(R_0/8\).
The fit error of \(B\) to \(Y_a\) is at most
\(D=64R_0^{3/2}\sqrt{\mathcal T_\gamma(B)/.13}\)
on \(B_{R_0}(p)\), by (TI1). The strip therefore retains
at least \((R_0\delta/8-D)_+\) ordinary area of \(B\)
with the wrong reference label.

The linear reference score regret at a retained point is its
normal distance toward the opposite label. On the strip the
least possible integrated distance at fixed area \(m_*\) is
\(m_*^2/(2(R_0/8))\). Indeed the area at distance at most
\(u\) is at most \((R_0/8)u\); integrating the complementary
area bound gives this inequality. With the Gaussian floor
\(\phi_0=.13\), this gives
\[
 L_{\rm lin}(B)\ge
     \frac{\phi_0R_0}{16}(\delta-8D/R_0)_+^2 .
\]
Consequently
\[
 |a|\le 12D/R_0+\sqrt{32L_{\rm lin}(B)/(\phi_0 R_0)}.
\]
Use \(L_{\rm lin}(B)\le8400E_B\).
The reference anchor no longer charges the total Gaussian
label mismatch divided by \(R_0\).

With \(T_{\rm rate}=8401(3.4\cdot10^{49})\), the tilt term
from this anchor and the remaining dyadic differences, divided
by \(\sqrt e\), is at most
\[
 12\cdot64\left[1+\frac{1+2^{-3/2}}{1-2^{-1/2}}\right]
                       \sqrt{T_{\rm rate}R_0/.13}
                                   <2.3\cdot10^{29}.
\]
The other anchor term divided by \(\sqrt e\) is less than
\(2.4\cdot10^{29}\). The reciprocal radii sum keeps the
transfer term below \(24\Delta/(\phi_0R_{\min})\). The final
apex witness adds at most \(R_{\min}/4\).
Together these bounds give
\[
                       |p_{\rm phys}|\le4.8\cdot10^{29}\sqrt e .
\]
In particular the noise-normalized linear midpoint drift
uses physical pivot enclosure \(1.51824\cdot10^{-64}\)
throughout the added interval. Changing the center of the
midpoint formula alone would leave the linear drift from the
physical Gaussian origin.

## Complete the chart comparison

Use near physical patch \(7\cdot10^{-26}\), loose far depth
\(6\cdot10^{-10}\), and the same tight far depth \(1.51\cdot10^{-30}\).
The far inversion retains the true reference-normal fit
on radius \(10^{-27}\), still inside the \(14.028\) density
buffer. Its local phase test and the wrong-label/correct-label
mass product remain strict at the added endpoint.
The near and far fit-transfer multipliers \(103\) and \(1013\)
respectively stay within their old bounds.
Use the same \(R=5\cdot10^{129}\), arm radius and binary
support. The (AF5) forcing cap can be \(10^{-184}\)
without changing the squared slope and short-cut area targets.

Use (RC1), the relative fitted-apex bound, and the improved
physical pivot in the pinning calculation. The replay gives
a linear pinning ratio below \(0.169\), shell height below
\(3\cdot10^{-95}\), and annular error below \(10^{-75}\) times
the squared target. The two final comparison coefficients
remain above \(0.0019\).
With the inverted exterior seeds and confinement this proves
strict simplex comparison for all nonsimplex maximizers on the
added interval. Dimension reduction and the balanced voting
transfer retain their prior scope.

[Previous composition and far inversion](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_188.md)
· [Dyadic pivot](THREE_CELL_NEAR_ONE_DYADIC_PIVOT.md)
· [Relative midpoint-curvature estimate](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md)
· [Unpriced entrance replay](check_three_cell_unpriced_gradient_clock_187.py)
· [Composed directed replay](check_three_cell_near_one_short_launch_187.py)
