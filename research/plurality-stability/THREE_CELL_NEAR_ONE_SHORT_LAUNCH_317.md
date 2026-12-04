# Shorter launch after far orientation transfer

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-634}\le r<1 .
\]
This covers \(10^{-368}<e\le10^{-317}\),
where \(e=\sqrt{2(1-r)}\). Use the longer force comparison for
far orientation. Its proof uses short calibrations at the
same binary fitting scale and is independent of the launch scales
changed below.

## Coarse input and physical chart

Use the second packing length \(8\cdot10^{-50}\), center separation
parameter \(S_0=9\cdot10^{45}\), and the same common clock allocations
as in the longer force collar theorem. For \(317\le n\le367\),
\(W(4\sqrt{n+1})\le10^{n/77}\), checked at \(n=317\) and
extended by the same derivative estimate. The translation costs
use the uniform bound \(10^{n/77}<10^6\). The pre-Young inequality
is unchanged:
\[
 d\le 5\cdot10^{13}e+
       \sqrt{1.44\cdot10^{101}e(1+1.6\cdot10^{107}d)}.
\]
At \(d_*=1.35\cdot10^{-108}\), \(e=10^{-317}\) its right side
is strictly below \(d_*\). Monotonicity then gives \(d<d_*\) and
\(\sqrt d<3.68\cdot10^{-54}\) throughout the added range.
The phase-depth, orientation, and exterior tests of the longer force
collar theorem all still apply. In particular its far phase test
allows \(d\le2.54\cdot10^{-108}\).
The normalized price is below \(7\cdot10^{-50}\), from the
centered translation formula, and the pivot is below \(9\cdot10^{-51}\).
The (CT1) multiplier in the central physical patch is below \(10^{-24}\)
as in the longer force collar theorem, with the increased prices
included in that bound.

## Centered ternary onset and the observation radii

Keep the centered ternary tolerance \(\xi_c=3.2\cdot10^{-14}\) and
phase depth \(\alpha_c=2.3\cdot10^{-5}\).
For the centered chart, replace the previous sufficient lower
mesoscopic scale \(10^{203}\) by \(S_c=10^{165}\).
Use (MF1) without changing its smaller tolerance
\(\lambda_c=(\xi_c/256)^2/(2\cdot10^{20})\).
The size test \(10^{44}<(16S_c)^2\lambda_c^5\) and
\(\alpha_c S_c>4\) both hold. The comparison transfer still uses
\(16\ell_c\) as the greatest physical width and the actual
centered price from the coarse input, so it remains valid at
every centered chart scale from \(S_c\) up to the physical cap.
The same estimates apply at the first centered fit about
every actual triple in its near patch.

Keep the bounded-chart binary support cap \(10^{150}\).
Decrease the arm and observation radii to \(D=10^{174}\)
and \(10^{175}\), respectively. In particular
\(D/16>4\cdot10^{150}\), \(D/1024>S_c\),
\(D/800>S_b\), and \(8D+10^8<10^{175}\).
The uniform radius-\(10^8\) pose fits, score-jet comparison,
and short central calibrated cuts of (OL1) still use their
same tolerances. The degree argument and the separation
of actual triples use the ternary models at scales from
\(2D\) upwards, which are still above \(S_c\).
The local exterior binary chains and mixed joins satisfy
the same depth conditions.

## Annular launch and pinned cut

Take \(R=4.01\cdot10^{175}\). The rough binary support remains
below \(2\cdot10^{149}\) and is smaller than the available
binary launch collars. The observation radius \(10^{175}\)
and the uniform pose-fit disks of radius \(10^8\) still fit
strictly within \(R/4\). Keep the launch tolerance
\(\xi=6\cdot10^{-45}\), \(\alpha=10^{-20}\), and the existing
transverse seam in the launch fit. At \(\delta=1/(16R)\)
its trace size and Gaussian tail test still pass. The
largest normalized width at launch is \(16eR\);
apex-centered (CT1) with multiplier below \(10^{-24}\)
gives the required tolerance there. The force, pure joins,
and binary mesoscopic transfer checks use this \(R\).

Keep the annular selection scale, the strip cutoff, the taper,
and the definition \(Q=21R/80\) of the pinned support radius.
Their coordinate windows and separations still hold within the
shorter launch. For the polynomial pinned bound
\(m\le\sqrt{8\cdot10^6Q^3}\sqrt{\mathcal J}\), the new coefficient
is at most \(0.97\cdot10^{266}\).
The shorter support reduces the amplification of the linear
price and midpoint errors by more than fifty orders of magnitude.
The replay bounds the pinned linear coefficient by
\(10^{-38}\) times its target, and the annular term by
\(10^{-180}\) times the squared target. The original upper
allocation for the quadratic exact volume repair is unchanged.
The resulting bound on the pinned cut is sufficient for the
same uniform local fits. Combined with the weighted exterior
confinement and far orientation transfer, the final strict
core and exterior comparison proves the stated inequality
and its equality case. The dimension reduction and voting
transfer retain their prior scope.

[Longer far force collar](THREE_CELL_NEAR_ONE_LONG_FORCE_COLLAR_324.md)
· [Centered ternary transfer](THREE_CELL_NEAR_ONE_CENTERED_CHART_TRANSFER.md)
· [Oriented local fits and (OL1)](THREE_CELL_NEAR_ONE_ORIENTED_LOCAL_CHART.md)
· [Directed checker](check_three_cell_near_one_short_launch_317.py)
