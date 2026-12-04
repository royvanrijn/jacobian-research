# Extend the composed near-one interval through noise length \(10^{-190}\)

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-380}\le r<1 .
\]
Write \(e=\sqrt{2(1-r)}\). Use the same short-launch architecture
as for \(e\le10^{-191}\), now with the relative curvature estimate
(RC1). The changes below are uniform for \(10^{-368}<e\le10^{-190}\).
The earlier theorem covers the smaller noise lengths.

## Enlarge the unpriced packing windows

For the unpriced entrance take \(\alpha=.12\), \(\xi=8\cdot10^{-7}\),
\(S_0=9\cdot10^{45}\), and \(\ell_{0,u}=8.5\cdot10^{-59}\).
The integrated seam and the direct comparison (UR3) satisfy the
new trace, tail and transfer guards. In particular
\(8\alpha<1\) and \(\xi<\alpha^2/16384\) still allow the same
two-center phase-density exclusion. The disks of radius
\(\ell_{0,u}/2\) now bound the total packed weight by
\(3.6\cdot10^{116}\).
The one-label fill still gives \(\Xi_{S_0}\le40S_0\)
in the unpriced local-gradient proof.
With the same \(12500eS_0\) coefficient, the expected perimeter
excess is at most \(4.1\cdot10^{166}e\). After conditioning and
square repair its upper bound is \(8.3\cdot10^{166}e+108\sqrt e\).
The resulting (PSR3) estimate
\[
      d(A,\operatorname{Orb}T)\le
      20e+\sqrt{10^7(8.3\cdot10^{166}e+108\sqrt e)}
                   <10^{-8}
\]
holds at \(e=10^{-190}\) and below. This step uses no prior
alignment to the simplex.

In the second packing retain \(\ell=8\cdot10^{-50}\),
\(S_0=9\cdot10^{45}\), \(\xi=6\cdot10^{-7}\) and \(\alpha=.1\).
The rough count gives \(d<2\cdot10^{-32}\); the balanced rough
clock has \(E_B<3.126\cdot10^{-71}\) and
\(\mathcal T_\gamma(B)<2.627\cdot10^{-67}\).
Take the central packed region of radius \(a_*=4\cdot10^{-30}\).
For two retained centers in it with separation \(s\ge\ell\),
use the coarea fit on \(B_{6s/5}\) about the first center.
The phase-density disks around both sets of winners are inside
this observation disk, since \(1+\alpha+4(n+1)e/s<6/5\).
The comparison on the enlarged disk of radius \(18s/5\)
keeps the density floor \(.13\). The fit upper bound relative
to \(s^2\) is
\[
 64(6/5)^{3/2}\sqrt{\frac{8401E_B}{.13s}}
                 +\frac{\Delta}{.13s^2}<\xi.
\]
It follows from the same argument as (SL191.2) that at most
one center is in the central region. For every other center
use the signed companion prism of width \(a_*/32\).
The rough linear score-regret estimate keeps
\(d(B,T_B)<a_*/2000\). The resulting packed-weight inequality
is again \(W\le1/4+\lambda(1+W)+b\), with \(\lambda<.02\)
and \(b<10^{-74}\).
Hence \(W<1\) and the refined rounding has
\[
 \Delta\le5\cdot10^{13}e,\qquad
 E_B\le1.25\cdot10^{50}e,\qquad
 d<3.6\cdot10^{-67},\qquad \sqrt d<6.1\cdot10^{-34}.
\]
The bounded clock weight integral and the other selection shares
remain as in the previous composition. The dyadic pivot with
these inputs still gives \(|p_{\rm phys}|\le10^{31}\sqrt e\),
now enclosed by \(10^{-64}\). The quadratic pressure and the
inverted exterior seeds keep their quoted estimates.

## Far depth and chart

Use \(\ell_c=6\cdot10^{-26}\), \(\ell_f=3.18\cdot10^{-26}\)
for the physical patches. The loose far depth stays
\(5\cdot10^{-10}\). Increase the tight far depth to
\(d_f=1.51\cdot10^{-30}\), keeping binary observation radius
\(d_f/2\) for the inversion test.
The inversion disk is centered at a far tie in \(B_{14.027}\).
Its radius \(d_f/2\) keeps the disk in \(B_{14.028}\), so the
previous density floor still applies. The lower mass product is
\[
 \left(\phi_f \tfrac75(d_f/2)^2-\Delta\right)\frac{d_f}{300},
                 \qquad \phi_f=2.9\cdot10^{-44}.
\]
It exceeds \(8401E_B\) at the larger noise endpoint.
The short-fit force chain uses the same cut fraction \(.57\).
The pure far join has depth at least
\[
       [.57-.129-8192d_f/\ell_f]\,t>t/20,
                              \qquad t=\ell_f/(4096e).
\]
Its other geometric buffers and the far continuation chart
hold at the actual enlarged \(d_f\).

All far binary centers for the near/far switch and continuation
lie within radius \(14.1\), since the former outer buffer ended
at \(14.028\) and the added fit widths are substantially smaller
than \(14.1-14.028\).
Use \(1+67(1+14.1)<1013\) for their small-price (MF8) coefficient.
With \(K=20\), the width \(4\ell_f/4096\) then still meets
the (WT1) binary transfer tolerance.
The centered coefficient \(103\) still works for the enlarged
central patch. The cut geometry, anchor support, upper
observation radii and launch \(R=5\cdot10^{129}\) are unchanged.
The (AF5) forcing cap increases to \(10^{-187}\); the same
squared slope and short-cut area tolerances remain valid.

The radial midpoint and fitted-apex terms are absorbed using
(RC1) and the local phase-density bound for the apex displacement.
The linear pinning coefficient divided by its target is below
\(0.000111\), and the same shell and annular margins pass.
Both final comparison coefficients exceed \(0.0019\).
Together with exterior confinement this excludes every nonsimplex
maximizer on the added interval. The dimension reduction and
balanced voting transfer keep their established scope. The middle
correlation gap remains open.

[Previous short-launch composition](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_191.md)
· [Relative midpoint-curvature estimate](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md)
· [Unpriced entrance replay](check_three_cell_unpriced_gradient_clock_190.py)
· [Composed directed replay](check_three_cell_near_one_short_launch_190.py)
