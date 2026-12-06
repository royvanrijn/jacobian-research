# The linear-regret clock at noise length \(10^{-165}\)

Let \(A\) be a balanced planar Gaussian noise-stability maximizer. For
\(10^{-368}<e=\sqrt{2(1-r)}\le10^{-165}\), a centered labeled
regular simplex \(T\) can be chosen so that the linear score regret
from (LR1) satisfies \(L_1(A)\le10^{52}e\). This estimate uses global
maximality. It needs no assumption on the correlation derivative.

## Unpriced coarse entrance

Use the unpriced local-gradient entrance with the same model radius
\(2.4\cdot10^{45}e\) and packing length \(1.4\cdot10^{-48}\). Its
model transfer, threshold witnesses, volume correction and comparison
with the Gaussian perimeter stability estimate use the unchanged
inequalities. The packing weight is bounded by
\[
  rac4{.99\cdot3.14(1.4\cdot10^{-48})^2}<.67\cdot10^{96}.
\]
Thus the same multiplication by \(360(2.4\cdot10^{45})\)
gives coefficient below \(.58\cdot10^{144}\), including the
remaining additive terms. The resulting perimeter excess is at most
\(1.17\cdot10^{144}e+108\sqrt e\). With
\(\sqrt e\le3.17\cdot10^{-83}\) at \(e\le10^{-165}\), the perimeter
comparison yields \(d_3(A,T)<10^{-8}\) after a rotation and a
relabelling. The checker verifies the model-fit guards over the
full noise range with index \(165\le n\le367\).

[Unpriced local-gradient entrance](THREE_CELL_NEAR_ONE_UNPRICED_ENTRANCE.md)

## Priced intrinsic packing

Use the packing proof of the \(10^{-171}\) composition, beginning
with the preceding coarse alignment. Keep its physical cutoff
\(M=100\), witness displacement \(4(n+1)e\), and normalized direct
model tolerance \(9.4\cdot10^{-7}\). Increase the packing length
to \(b=7.6\cdot10^{-43}\). In the initial charged estimate the
packing count coefficient is \(900/b^2\). The pre-Young orbit
inequality at \(d=1.4\cdot10^{-25}\) and \(e\le10^{-165}\)
gives rough mismatch below this value. Above the proposed bound
\((d-5\cdot10^{13}e)^2/(1+(900/b^2)d)\) is increasing. Use the
resulting tilt bound for the same fixed rough balanced clock in
both of the following witness tests.

Take the central split radius \(c=4\cdot10^{-22}\). Suppose two
retained centers are in \(B_c\) at separation \(s\in[b,2c]\).
Apply the rough coarea comparison about the first center on
\(B_w\), \(w=1.42s\), using the enlarged normalized tolerance
\(\xi_{\rm rough}=.0065\). The preceding direct model transfer
keeps its original tolerance.

Each of the three winner witnesses at the first center is
within \(4(n+1)e\) of it. The disk of radius \(.12w\) about
each witness lies in \(B_{w/8}\) and meets (WD2), since
\(.12w\ge16000e\) and \(102(.12w)<10^{-14}\). Each label has
ordinary area at least \(.12^2w^2/20\) there. Subtract the fixed
rough clock's transfer and the area of its bad-threshold points.
The checker verifies that each label still has a good point.
The coarea argument with these good points in \(B_{w/8}\)
gives the previous \(24w^{3/2}\sqrt{\mathcal T}\) area error.
The proof uses \(w\) and these normalized radii. Together
with the same rounding transfer, this yields mismatch less than
\(\xi_{\rm rough}s^2\). The worst separation in both normalized
fitting errors is \(s=b\).

For each witness at either center, now use a disk of radius
\(.4s\). These disks are inside the fitted \(B_w\), since
\(1+.4+4(n+1)e/s<1.42\). The physical and noise guards for
(WD2) hold on these disks too. Each witness label therefore
occupies ordinary area at least \(.4^2s^2/20>\xi_{\rm rough}s^2\).
Every disk must meet its fitted sector. For a point \(x\) and
the fitted apex \(p\), at least one of the three sectors has
angular distance at least \(60^\circ\) from \(x-p\).
Its distance from \(x\) is at least \(\sqrt3\,|x-p|/2\): use
the perpendicular projection onto the boundary ray for angular
distances up to \(90^\circ\) and the apex for larger distances.
It follows that each center is within
\[
       \frac2{\sqrt3}\big(.4s+4(n+1)e\big)
\]
of \(p\). The sum of the two bounds is less than \(s\).
This contradiction leaves at most one retained center in \(B_c\).

The correct-label companion prism uses the larger split radius
\(c\) and the new length \(b\). Its inverse coefficient remains
below \(.1\), and its additive error is below \(10^{-64}\).
The actual constants satisfy the same strict scalar inequality
which bounds the intrinsic summed packing weight by one. Re-round
with that bound to obtain a balanced ordinary partition \(B\)
with perimeter excess \(E_B\le10^{48}e\), label change
\(d_3(A,B)\le5\cdot10^{13}e\) in the same label frame, and
\(L_1(B)\le8400E_B\). The Gaussian tail outside the packing cutoff is
\(\exp(-5000)<10^{-2000}<e^3\) over the stated range.

[Priced \(M=100\) packing](THREE_CELL_NEAR_ONE_FORCE_TRANSPORT_171.md#coarse-bounds-for-the-added-noise-decade)
· [Two-center coarea and companion prisms](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_172.md#packing-and-the-far-phase-depth-test)
· [Phase-density bound](THREE_CELL_LARGE_WINDOW_PHASE_DENSITY.md)

## Transfer and interval overlap

On any point of label change the absolute change in linear score
regret is at most \(|x|\). Put \(z=5\cdot10^{13}e\). Among
sets of Gaussian mass at most \(z\), the largest integral of
\(|x|\) is the planar outer shell of that mass and is at most
\[
 z\left(\sqrt{2\log(1/z)}+rac{1}{\sqrt{2\log(1/z)}}
ight)
 \le 44z .
\]
Indeed \(z<1/10\) and \(2\log(1/z)\le2(368)\log(10)<43^2\)
on this range. Therefore \(L_1(A)\le8400\cdot10^{48}e+
44\cdot5\cdot10^{13}e<10^{52}e\). The maximizing alignment
for the linear score may replace the inherited label frame
because it can only decrease this regret.

[Transfer to the actual partition](THREE_CELL_REGRET_PHASE_CLEARING_AND_CUTS.md#scope-of-the-phase-and-exterior-comparisons)
· [Exact replay](check_three_cell_near_one_clock_165.py)

### Composition with the relative rotation comparison

The [relative rotation comparison](THREE_CELL_NEAR_ONE_ROTATION_GAUGE.md)
excludes every nonsimplex
balanced planar maximizer with \(S'_r(A)\le S'_r(T)\) on
\(10^{-368}\le e\le10^{-165}\) once the preceding clock
holds. The previously established unrestricted interval
contains \(0<e\le10^{-171}\). If optimality or uniqueness
failed at a rate with \(10^{-171}<e\le10^{-165}\), the
rightmost member of the failure set in (AC6) would have
\(10^{-171}<e_*\le10^{-165}\). It has a nonsimplex balanced
maximizer and \(S'_{r_*}(A)\le S'_{r_*}(T)\). The dimension
reduction theorem puts this maximizer in a plane. The clock
and the rotation comparison then give a contradiction.
This proves unrestricted optimality and uniqueness for
\[
        1-	frac12\,10^{-330}\le r<1 .
\]
In admissible dimensions at least two the equality partitions
are the regular simplex cylinders up to rotations,
relabelling and null sets.

[Rightmost failure including equality, AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md#the-rightmost-boundary-includes-equality-failures)
· [Previous upper interval](THREE_CELL_NEAR_ONE_FORCE_TRANSPORT_171.md)
