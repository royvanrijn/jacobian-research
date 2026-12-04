# Nested tripod fits extend near-one simplex optimality

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-438}\le r<1 .
\]
This covers \(10^{-368}<e\le10^{-219}\), with
\(e=\sqrt{2(1-r)}\). The previous comparison covers the
remaining smaller noise lengths. The new proof uses a
square-root physical pivot bound and obtains the exterior
seeds directly from Gaussian inverted pairs.
[Quadratic-pressure comparison](THREE_CELL_NEAR_ONE_QUADRATIC_PRESSURE_230.md)
· [The two new geometric inputs](THREE_CELL_NEAR_ONE_DYADIC_PIVOT.md)

## Retained entrance and pressure estimates

The unpriced local-gradient entrance applies through
\(e=10^{-191}\). In the second packing retain
\(\ell=8\cdot10^{-50}\), center separation \(9\cdot10^{45}\),
the same integrated seam, and the same two-stage local clock
proof. For \(219\le n\le367\), where \(10^{-(n+1)}<e\le10^{-n}\),
the weighted translation guard now uses
\(W_{\rm per}(4\sqrt{n+1})\le10^{n/62}<10^6\).
At \(n=219\) use \(4\sqrt{220}<60\),
\(W_{\rm per}(60)<2700\), and \(2700^{62}<10^{219}\).
The previous logarithmic derivative test with \(1/62\)
gives the later decades.

With the old packing count the coarse pre-Young inequality
of (QP1) first gives \(d<2\cdot10^{-61}\).
This ensures that each comparison prism in the intrinsic
packed-weight estimate still has the required companion mass.
Solving that same inequality for the packed weight gives \(W<1\).
The refined rounding thus retains
\(E_B\le1.25\cdot10^{50}e\), \(\Delta\le5\cdot10^{13}e\), and
\[
  d<1.2\cdot10^{-81},\qquad \sqrt d<3.5\cdot10^{-41}.
\]
It also retains the two local clock allocations when local
transfer is used. Since \(W<1\) and the upper bound on
\(E_B/e\) are the same as in (QP3), the pressure proof and
its clipped tails give \(\|\beta\|_2<2\cdot10^{56}e^2\)
on the entire added range.

## Chart, pivot and exterior propagation

Use the central physical patch \(\ell_c=4\cdot10^{-33}\)
and retain the far patch \(\ell_f=3.1\cdot10^{-26}\).
The coarse central depth \(4\cdot10^{-6}\ell_c\) and
loose far depth \(5\cdot10^{-17}\) pass the ordinary
phase-density tests. The tighter far binary depth and the
orientation tests follow from the same weighted comparisons
(TC6) and its companion-prism argument as before.
The actual triple lies within twice the coarse central depth.
In particular its radius is below \(10^{-27}\), so
(DPV1)–(DPV3) give \(|p|\le10^{31}\sqrt e<3.163\cdot10^{-79}\)
on this range. Use this last bound for the physical pivot
in the midpoint and relative pinning tests.

Use the same direct ternary fits at onset \(10^{137}\) and
launch radius \(9\cdot10^{152}\).
The bound (TC5) depends on \(E_B/e\) and the noise-coordinate
model scale, and therefore retains its original tolerances.
The larger central physical observation width still obeys
its compact density and transfer guards. Keep arm radius
\(2\cdot10^{151}\), observation radius \(2\cdot10^{152}\),
and binary chart support \(2.1\cdot10^{149}\).
All terminal centered joins lie above their model onset.

The refined clock and the new price bound give the coarse
volume directions and the small-price input of the exterior
density lemma. Apply the inverted seed comparison to the
same compact and remote ray tubes and seed balls. The wrong
label density would give inverted product mass exceeding
the total calibrated tilt in either seed range.
The standard Gaussian ball propagation now provides exterior
confinement for this composition.

Use the quadratic tangential weight as in the previous
composed comparison. The replay verifies the pinned linear
charge below half its target, with ratio about \(0.47351\)
at the upper endpoint in \(e\). The annular error and
quadratic repair remain within their separate budgets.
The final core and exterior coefficients both exceed
\(0.0019\), giving strictness away from the simplex.
Planar dimension reduction and the established balanced
Gaussian-to-discrete transfer give the dimension and voting
conclusions.

    .venv/bin/python -B research/plurality-stability/check_three_cell_near_one_nested_pivot_219.py
