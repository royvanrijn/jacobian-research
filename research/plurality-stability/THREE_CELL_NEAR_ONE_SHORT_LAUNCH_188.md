# Centroid-aligned clock localization and far-interface inversion

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-376}\le r<1 .
\]
Write \(e=\sqrt{2(1-r)}\). Use the composition through
\(e=10^{-190}\) with (RC1), with the following changes covering
\(10^{-368}<e\le10^{-188}\).

## Use the aligned linear score regret in both clock stages

For every balanced ordinary \(B\), the Gaussian linear score
regret against its centroid-aligned simplex is at most \(8400E_B\)
by (TI4). Score-gap slicing in (DPV2) gives
\[
           d(B,T_B)\le 2\sqrt{(12/5)8400E_B}
                           =\sqrt{80640E_B}.
\]
This covers degenerate centroid data by the zero-rank and
polar-factor cases of (TI4), and zero regret has zero mismatch.

In the unpriced entrance use the same gradient-clock packing
with \(\alpha=.12\), \(\xi=8\cdot10^{-7}\),
\(S_0=9\cdot10^{45}\), and \(\ell_{0,u}=8.5\cdot10^{-59}\).
Once a clock realization has been square-repaired, it is an
ordinary balanced partition, so the sharp score bound applies.
Use Jensen on the same conditional perimeter expectation.
The entrance bound becomes
\[
 d(A,\operatorname{Orb}T)
       \le20e+\sqrt{80640(8.3\cdot10^{166}e+108\sqrt e)}
                   <10^{-8}\qquad(e\le10^{-188})
\]
on the covered decades. This argument uses no prior alignment
of \(A\). The unpriced model transfer and gradient-clock
parameters stay within their explicit bounds at this noise.

In the second packing retain \(S_0=9\cdot10^{45}\) and use
\[
        \ell=1.8\cdot10^{-49},\qquad
        \alpha=.1235,\qquad \xi=8.9\cdot10^{-7}.
\]
The same integrated seam and local transfer give the tripod
models. Their phase exclusions use \(8\alpha<1\) and
\(\xi<\alpha^2/16384\). For the selected-center test at
\(t=\ell/16\) the centered subdisk in the fitted sector has
radius greater than \(3t/4\), since the witness distance is
at most \(4(n+1)e\) and \(2(\alpha+4(n+1)e/t)<1/4\).
The sector area after the fit error exceeds \(.58t^2\).
Consequently the old count is \(W\le1+C_\ell d\), with
\(C_\ell=900/\ell^2\), since \(2\cdot16^2/.58<900\).

Use \(80640\) after balancing in this packing as well.
The pre-Young inequality is
\[
 d\le 5\cdot10^{13}e+
      \sqrt{80640\,(1.25\cdot10^{50}e)(1+C_\ell d)}.
\]
At \(e=10^{-188}\) its right side at \(d=3\cdot10^{-33}\)
is strictly below that \(d\), and its ratio to \(d>0\)
decreases with \(d\). The corresponding rough clock has
\(E_B\le1.25\cdot10^{50}e(1+C_\ell\,3\cdot10^{-33})\).
Use the \(B_{6s/5}\) coarea fit for two centers at separation
\(s\ge\ell\) and enlarge the central split radius to
\(a_*=8\cdot10^{-30}\). Both phase test disks fit within the
observation ball and the ordinary fit error is below \(\xi s^2\).
It follows that there is at most one central center. Outside it,
the companion prism of width \(a_*/32\) again retains
rounded correct-label mass at least \(a_*/2000\).
The one disk per outer center has wrong-label mass at least
\((.58/2)t^2\phi^{(2)}(c_j)-\Delta_j\).
The reversed-pair count then gives
\(W\le1/4+\lambda(1+W)+b\), with \(\lambda<.1\)
and \(b<2\cdot10^{-74}\).
Hence \(W<1\) and the refined rounding gives
\[
 \Delta\le5\cdot10^{13}e,\quad E_B\le1.25\cdot10^{50}e,\quad
      d<3.2\cdot10^{-67},\qquad \sqrt d<5.7\cdot10^{-34}.
\]
The refined \(d\) bound uses the same score inequality.
The previously quantified dyadic argument and the quadratic
pressure estimate give \(|p_{\rm phys}|\le10^{31}\sqrt e\)
and \(\|\beta\|_2<2\cdot10^{56}e^2\).
The pivot enclosure at \(e=10^{-188}\) is \(10^{-63}\).

## Fit the far inversion disk in the fixed centroid orientation

Retain \(d_f=1.51\cdot10^{-30}\), the two physical patch radii,
and the far density floor \(\phi_f=2.9\cdot10^{-44}\).
For the tight far-depth test at a far tie take observation
radius \(b=10^{-27}\), now using (TI3) and (TC6).
The original loose phase-depth bound gives a binary window
around the tie because \(20b+4(5\cdot10^{-10})<10^{-3}/4\).
Both incident labels are the two labels of the reference pair.
The observation is centered in \(B_{14.027}\), so
\(14.027+b<14.028\) verifies its density floor. The center
bound \(14.1\) for the transfer multiplier is a separate bound.

The balanced fixed centroid clock provides a halfplane of the
reference pair normal with ordinary mismatch on this disk
at most
\[
        2b^{3/2}\sqrt{\frac{8401E_B}{\phi_f}}+\frac{\Delta}{\phi_f}.
\]
A third rounded label contributes only to the transfer term,
since the actual window is binary. Write \(s=d_f/100\).
The last displayed bound is below \(s^2/16384\).
The radius \(s\) meets the (DP2) physical and noise guards.
Both actual winning phases occur with at least \(s^2/16384\)
area in the disk of radius \(s\) about the tie. Therefore both
model phases occur there and the fitted line is within \(s\)
of the tie.

Suppose the tie is at reference normal depth greater than \(d_f\).
In coordinates centered at the tie with reference inward
normal \(n\), the strip \(-d_f/2\le n\cdot z\le-s\) inside
\(B_b\) belongs to the opposite fitted phase, since the fitted
normal has the reference orientation. Its projection in the
original coordinates is greater than \(d_f/2\) into the
correct reference phase. The strip area is at least
\(2\sqrt{b^2-d_f^2/4}(d_f/2-s)\).
After the fit discrepancy its wrong ordinary area exceeds
\(.96 b d_f\). The rounded wrong Gaussian mass is therefore
at least \(.96\phi_f b d_f-\Delta\).
Keep the central correct-label prism of rounded mass
at least \(d_f/300\) and projection at most \(d_f/4\).
These sets give reversed pairs. Their probability exceeds
\(8401E_B\) at \(e=10^{-188}\) and below, contradicting (TI2).
This gives the same tight far depth. Its normal-segment test,
later force joins, physical density buffers and far MF8
transfer continue with their previous parameters.

## Composition

The short force calibration keeps its squared slope and area
tolerances with an (AF5) forcing cap \(10^{-185}\).
The launch, shell, graph support, far patch and phase buffers
are those of the previous composition. Use (RC1) and the
relative fitted-apex drift estimate in pinning.
At \(e=10^{-188}\), the composed directed linear pinning
ratio is below \(0.111\), the height of the comparison shell
is below \(3\cdot10^{-97}\), and its relative annular error
is below \(10^{-75}\) times the squared cut target.
Both final comparison coefficients exceed \(0.0019\).
Together with exterior confinement this proves strict simplex
comparison for every nonsimplex maximizer on the added
range in the plane. The established dimension reduction and
balanced voting transfer give the claimed scope.
The endpoint reaches the sharpened unpriced entrance.

[Prior expanded chart composition](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_190.md)
· [Centroid inversion and binary fit](THREE_CELL_TILT_INVERSION_COMPARISON.md)
· [Relative midpoint-curvature estimate](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md)
· [Unpriced entrance replay](check_three_cell_unpriced_gradient_clock_188.py)
· [Composed directed replay](check_three_cell_near_one_short_launch_188.py)
