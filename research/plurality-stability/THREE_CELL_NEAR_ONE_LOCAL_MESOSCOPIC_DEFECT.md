# Localized mesoscopic defect comparison

Balanced three-cell Gaussian simplex optimality and uniqueness hold
in each admissible dimension for
\[
                        1-\tfrac12\,10^{-750}\le\rho<1 .
\]
This adds \(10^{-389}<e\le10^{-375}\) to the transverse-seam
interval. The comparison only needs to bound defect in the
unit observation disk. Applying the existing fiber
propagation estimate directly on that disk allows a
larger mesoscopic tolerance and further sharpens the second
weighted packing.

## Fiber propagation in a translated observation interval

In (QJ7) suppose \(0\le f\le4R\) is supported on \([-R,R]\),
\(R\ge1\). Retain its grid of length \(1/4\), the exterior
initial interval of value zero, and its sum \(E_f\) of
positive-increment edge energies. Consider integration of
\(f\) over an arbitrary interval \(I\) of length \(2M\), with
\(1\le M\le R\). At most \(10M\) endpoint cells can intersect
\(I\). Repeating the \(L^1\) chaining argument of (QJ7)
with these endpoint cells only gives
\[
 \int_I f \le 30M\sqrt{R E_f}+40M E_f ,
 \qquad
                  \left(\int_I f\right)^2\le1540 M^2R E_f .
\tag{MQ1}
\]
Indeed an edge integral enters with weight at most
\(10M\), and there are at most \(9R\) edges.
The coefficient of \(E_f\) is thus at most \(40M\),
and Cauchy–Schwarz bounds the sum of the square-root
terms. For the second inequality use
\(\int_I f\le8MR\) and the same Young inequality as in
(QJ7). Positions of the endpoint cells do not enter these
bounds. A window meeting the exterior of \([-R,R]\)
uses only its cells in the support.

Apply (MQ1) to the four fiber functions in (QJ13).
For a modification supported in \(B_R\) centered at the
tripod apex, and a disk \(B_M(x)\) with arbitrary center \(x\),
integrate the pointwise normal-fiber mismatch bounds over
its tangential projection. This projection has length
\(2M\), and restricting the normal fibers can only lower
the mismatch. The same coefficient as in (QJ13) yields
\[
   |\{B\ne Y\}\cap B_M(x)|^2
                         \le14\,000\,000\,M^2 R\,\mathcal J(B).
\tag{MQ2}
\]
For the one-sided halfspace comparison (MF7), keep the
same normal displacement energy and its lower bound
\(E_q/20\), where \(q\) is the added fiber length.
Its incremental energy has the same edges as (QJ7)
and \(q\le2R\). Apply (MQ1) to \(q\) and project the
observation disk to the tangent coordinate. If \(D\)
is the added set and \(\mathcal J_{\rm remove}\) is
its ordered cut gain on removal, this gives
\[
   |D\cap B_M(x)|^2
                        \le30800 M^2R\,\mathcal J_{\rm remove}.
\tag{MQ3}
\]
Here the comparison support has radius \(R\) about
its own center, and the tangential coordinate for
the chain is centered at the projection of that
support center. The observation interval is again arbitrary.

## Use in the sharp-smoothing fit

For \(0<\epsilon\le10^{-4}\), apply the transverse seam proof with
\[
           \lambda=\epsilon^2/(2\cdot10^{13}),
        \qquad u=\epsilon/10^6,\qquad
        w=\lambda u/100,\qquad t=\lambda/10^{11}.
\]
It still gives the cut gain bound \(200\lambda\) on the
chosen pinned profiles. The sharp smoothing,
boundary trace, displacement-tail, and first
four-jump filling estimates depend on the indicated
size and ratio guards at these widths. They hold
with the same constants. In particular
\((6.015\cdot10^6t+180w)/\lambda<.001\) and
\(48w/u<\lambda\). For the non-grazing tripod,
use (MQ2) instead of (QJ6). In noise units
the observation radius is \(1/\delta\), the
support radius is at most \(4100/\delta\) from
the apex, and the noise-scale cut is the
physical normalized cut divided by \(\delta\).
Multiplying the squared area by \(\delta^4\)
cancels the scale factors. The squared area
error on \(B_1\) is therefore below
\(14\,000\,000\cdot4100\cdot200\lambda<\epsilon^2\).

In the halfspace cases replace (MF7) by (MQ3),
with the same cancellation upon dilation,
using support radius at most \(2053/\delta\).
Each wrong-label area bound is
\(\sqrt{30800\cdot2053\cdot200\lambda}\).
Their sum in two halfspaces is less than
\(\epsilon/8\), which also leaves the wedge
allowances in the grazing proof unchanged.
Thus the larger \(\lambda\) gives the same
ordinary area tolerance \(\epsilon\) in the
sharp-smoothing fit with transverse seams.

## Propagate the shorter scale

For \(375\le n\le389\) keep the first unpriced
entrance and the second-packing parameters
\(\xi=6\cdot10^{-7}\), \(\alpha=1/10\),
\(\ell_0=10^{-57}\), but take \(S_0=10^{48}\)
using the larger \(\lambda\) just proved.
The length, seam tail, and transfer guards
are checked at these parameters.
The weighted blend mass is at most
\(4\cdot10^{96}e^2(1+10^{123}d)+e^3\)
and the expected clock perimeter variable is
below \(2\cdot10^{98}e(1+10^{123}d)\).
Use the same clock weight bound
\(W(4\sqrt{n+1})\le10^{n/90}\), now evaluated
first at \(n=375\), where \(4\sqrt{376}<79\)
and \(12000^{90}<10^{375}\).
The common clocks and translation repair give
\[
 P_\gamma(B)-P_*
          \le2\cdot10^{99}e(1+10^{123}d),\qquad
 d(A,B)\le10^5e^{89/90}.
\]
The perimeter theorem and Young's inequality
then imply \(d\le10^{54}\sqrt e+25\cdot10^{229}e\).
At \(e\le10^{-375}\) the existing chart inputs
\(d<3.17\cdot10^{-134}\) and
\(\sqrt d<1.79\cdot10^{-67}\) follow.

Use the same physical chart patches and observation
radius \(10^{210}\). At the common launch take
\(R=4.01\cdot10^{210}\). The new ternary
launch fit uses the wider seam (MS1) with its
prior tolerance \(\xi=6\cdot10^{-45}\), so even
the original smaller \(\lambda=(\xi/256)^2/(2\cdot10^{20})\)
suffices at that scale. Apply the same trace and
seam tail checks and the inherited direct force
guard. This avoids changing any launch
phase-depth or binary transversality constant.
In particular \(R/4>10^{210}+10^8\).
The anchored binary slope residual is less than
\(10^{-371}\) and still yields the previous
short force accuracy.

The local shell slope energy satisfies
\(\sqrt{E_{\rm loc}}<10^{-210}\).
At \(Q=21R/80\), the quadratic pinning mass
factor is bounded by \(0.97\cdot10^{319}\sqrt{\mathcal J}\).
All pinning fractions of the previous proof hold
at the larger noise, including the linear coefficient
below \(1/500\) of the stated cut target.
The remaining chart, exterior, and relative comparison
assumptions follow as in the centered-chart proof.
Hence the strict optimality and uniqueness conclusion
holds on the enlarged unrestricted interval.

[Neighboring-fiber propagation (QJ7), (QJ13)](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)
· [Direct mesoscopic comparison (MF7)](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
· [Transverse seam (MS1)](THREE_CELL_NEAR_ONE_TRANSVERSE_MESOSCOPIC_SEAM.md)
· [Centered chart transfer](THREE_CELL_NEAR_ONE_CENTERED_CHART_TRANSFER.md)
· [Composed checker](check_three_cell_near_one_local_mesoscopic_defect.py)
