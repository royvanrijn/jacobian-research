# Transverse mesoscopic seams for weighted packing

Balanced three-cell Gaussian simplex optimality and uniqueness hold
in each admissible dimension for
\[
                        1-\tfrac12\,10^{-778}\le\rho<1 .
\]
This adds \(10^{-445}<e\le10^{-389}\) to the centered-chart
interval. The improvement comes from changing the mesoscopic
seam comparison used in the second packing. The chart and
common launch radii are those of the centered-chart theorem.

## A wider gluing seam

In the version of (MF1) using the sharp ternary
smoothing of (DP3), retain \(K=2053\),
\(\lambda=\epsilon^2/(2\cdot10^{20})\),
the smoothing trace width \(t=\lambda/10^{11}\), and
\(\eta\le\lambda\). The seam parameter may be increased to
\[
                u=\epsilon/10^6,\qquad
                w=\lambda u/100.
\tag{MS1}
\]
Assume the same \(\delta\le t/100\) and exact Gaussian tail bound
\(4\pi K^2\delta^{-1}\exp[-w^2/(2\delta^2)]<\lambda\)
at this seam width. The conclusion is the same fit on \(B_1\)
with ordinary area error below \(\epsilon\).

In the sharp smoothing argument the perimeter and discrepancy
bounds use the tail estimate and \(\delta\le t/100\).
In (MF4), the only additional width term is \(180w/\lambda\).
Its sum with the remaining \(6.015\cdot10^6t/\lambda\)
is below \(0.001\) by (MS1) and \(\epsilon\le1\).
Radial continuation, the first four-jump filling,
and the second trace selection are then unchanged.
In particular there is a good \(r\in[2,2048]\) with
at most three jumps and error at most \(20w\lambda\)
from its radial trace on the shell to \(r+2w\).

For a chord or ray crossing \(\partial B_r\), define its
incidence as the dot product between its outward-pointing
direction and the radial unit vector at the crossing.
On the straight outward continuation this dot product is
nondecreasing as the radius increases. When the incidence
is at least \(u\), the continuation to radius \(r'\in[r,r+2w]\)
has length at most \(2w/u\). Relative to the radial continuation
of the endpoint, its chord distance on \(\partial B_{r'}\)
is at most \(2w/u+2w\le4w/u\). The shorter circular distance
is at most twice this. The displacement is small enough
that this shorter arc is precisely the one swept by the
continuous intersection branch, since the total displacement
stays below the semicircle distance on the whole interval.
For at most three such exits the shell mismatch from radial
continuation is at most \(48w^2/u< w\lambda\).
Thus the same (MF6) bound and the averaged gluing proof apply
whenever the regular tripod or chord has only exits of
incidence at least \(u\). Constant and degenerate cases
that use radial continuation already have no model seam
drift. It remains to construct useful comparison profiles
when an exit grazes.

## Grazing binary chords

In the two-jump case with chord incidence below \(u\),
the arc between its endpoints on its shorter side has angle
at most \(4u\), since the incidence is the sine of half that
angle. Call its label the minority label.
Extend the full two-label trace radially.
For each endpoint of the minority arc take a halfplane
through the origin with boundary containing that endpoint
and with interior directions avoiding the minority arc.
There is one such oriented halfplane per endpoint, since
the arc has length in angle less than \(\pi\).
The union of the two halfplanes misses only the angular
wedge of the minority arc in the disk, of area at most \(2u\)
on \(B_1\). On each halfplane the default label outside
\(B_r\) is the majority label. The pinned profile of the
averaged seam estimate therefore gives two applications of
(MF7), one for each of these halfplanes. The mismatch with
the majority constant label on \(B_1\) is at most \(2u\)
plus the sum of those two area error bounds.

## Grazing tripod rays

Suppose there are three jumps with an interior Fermat apex
\(p\), and the unit ray \(\tau_1\) to \(y_1\in\partial B_r\)
has incidence \(a\le u\). Write \(y_1=p+\ell_1\tau_1\).
The identity
\(r^2-|p|^2=2r\ell_1 a-\ell_1^2\) gives
\[
 \ell_1\le 2ru,\quad r^2-|p|^2\le r^2u^2,\quad
      |p\cdot\tau_1|\le ru,\quad |p\cdot J\tau_1|\ge .99r .
\]
Here \(J\) denotes a quarter turn.
The other two ray directions are
\(-\tau_1/2\pm(\sqrt3/2)J\tau_1\).
Label them so that \(p\cdot\tau_2>.8r\) and
\(p\cdot\tau_3<-.8r\).
Their lengths to the circle satisfy
\(\ell_2\le ru^2\) and \(\ell_3\ge1.6r\),
by the equations
\(r^2-|p|^2=2\ell_i p\cdot\tau_i+\ell_i^2\).
Consequently \(|y_1-y_2|\le3ru\) and both
\(|y_3-y_1|,|y_3-y_2|\) exceed \(1.5r\).
The short arc between \(y_1,y_2\) therefore omits \(y_3\).
Call its label \(A\). Call the remaining arc
from \(y_1\) to \(y_3\) the \(B\)-arc and from \(y_2\)
to \(y_3\) the \(C\)-arc.

The chords \(y_1y_3,y_2y_3\) have incidence greater than
\(3/4\) at both ends, because their incidence equals
their chord length divided by \(2r\).
Let \(H_B\) be the chord halfspace bounded by \(y_1y_3\)
whose circle arc is \(B\). Define \(H_C\) analogously
for \(C\). In \(B_r\) their interiors are disjoint.
Indeed the two chords have common endpoint \(y_3\),
their other endpoints lie in the stated cyclic order,
and the \(B,C\) arcs are the two exterior arcs of
the disk separated by these chords. The remaining
part in the disk is within the inward wedge at \(y_3\).
The difference of the two normalized directions from
\(y_3\) is at most
\(2|y_1-y_2|/\min_i|y_i-y_3|\le4u\).
Their angle is at most \(2\pi u<10u\).
A point in the remaining wedge within \(B_1\) has
distance to the first line at most \(10(r+1)u\).
The wedge in \(B_1\) therefore has area at most
\(20(2048+1)u<\epsilon/16\), by slicing the one-sided
strip in \(B_1\).

Take separate exterior profiles \(v_B,v_C\).
For \(v_B\), put \(B\) on all of \(H_B\) outside \(B_r\).
On its complement keep the radial trace where it is
\(A\) or \(C\), and give a non-\(B\) label to a radial
\(B\) point. Then the disagreement from the radial trace
is exactly the symmetric difference between \(H_B\)
and the radially continued \(B\)-arc, outside \(B_r\).
The chord has the transverse shell bound already
proved, with two exits. Define \(v_C\) the same way
with default label \(C\).
Run the averaged seam estimate separately for each
exterior profile. Each yields a comparison radius
\(s_i\in[r,r+w]\) with a pinned profile \(U^i_{s_i}\)
agreeing with the original profile on \(B_r\) and
having exact default label \(i\) on \(H_i\setminus B_{s_i}\).
The gluing mismatch on the shell is below \(22w\lambda\)
and the exterior-tail error is below \(\lambda\),
so every compact replacement in \(U^i_{s_i}\)
gains at most \(200\lambda\) by the same calculation
in (MF6). These are independent comparisons, so the
two exterior profiles need no compatibility away from
the relevant halfspaces and do not need a common \(s_i\).

Apply (MF7) to the nondefault points in each halfspace
inside \(B_{s_i}\), merging the two nondefault labels
for this lower gain estimate. The area of either
wrong-label set inside its halfspace in \(B_1\)
is at most \(\sqrt{200\lambda\cdot20000 K^3}\).
Use the binary model \(B\) on \(H_B\) and \(C\) outside
\(H_B\). Its mismatch on \(B_1\) is at most the sum
of the two halfspace errors and the area of the uncovered
wedge. The two halfspace errors together cost less than
\(\epsilon/8\) at the retained \(\lambda\), so this is
below \(\epsilon\). The same area calculation gives the
grazing chord estimate above. The transverse or
degenerate cases use (MF7) or (QJ6) in the original way.
This completes the proof of (MS1).

## Shorter second packing and composition

Take the same second packing as in the centered-chart
theorem with \(\alpha=1/10\), \(\xi=6\cdot10^{-7}\),
\(\ell_0=10^{-57}\), but replace its lower mesoscopic
scale by \(eS_0\) with \(S_0=10^{55}\).
In (MS1) use \(\epsilon=\xi/256\).
At \(\delta\le(16S_0)^{-1}\) both new sharp
smoothing inequalities hold, with a direct finite
tail bound using \(\exp(-x)\le200!/x^{200}\).
The model transfer, Gaussian density and clipped
witness guards apply uniformly in \(389\le n\le445\)
for \(10^{-(n+1)}<e\le10^{-n}\).
The first unpriced entrance still supplies \(d<10^{-8}\)
before this step.

With the shortened \(S_0\), the weighted blend
mass is at most \(4\cdot10^{110}e^2(1+10^{123}d)+e^3\)
by the same forbidden separation and weighted count.
Thus the expected nonnegative clock perimeter
variable is below \(2\cdot10^{112}e(1+10^{123}d)\).
Use the same \(W(r)=(r+1/16)e^{r/16}\) as before,
with bound \(W(4\sqrt{n+1})\le10^{n/90}\).
At \(n=389\), \(4\sqrt{390}<79\),
\(W(4\sqrt{390})<12000\), and \(12000^{90}<10^{389}\).
The logarithmic derivative is below \(1/90\) at and after
this decade, and the same tail integral bound applies.
The common clock and exact balance repair yield
\[
 \mathcal P_\gamma(B)-P_*
          \le2\cdot10^{113}e(1+10^{123}d),\qquad
 d(A,B)\le10^5e^{89/90}.
\]
The remaining use of (PSR3), triangle inequality,
and Young's inequality now yields
\(d\le10^{61}\sqrt e+25\cdot10^{243}e\).
At \(e\le10^{-389}\) this gives
\(d<3.17\cdot10^{-134}\) and \(\sqrt d<1.79\cdot10^{-67}\).

These are exactly the inputs for the physical chart
of the centered-chart theorem. The same binary and
ternary fits, chart and observation radii, and common
launch \(R=4.01\cdot10^{235}\) pass their size, phase
and force guards at the new length, using the
shortened collar of (QS1).
The anchored binary slope residual is less than
\(10^{-385}\), still below the allowance giving the
calibrated short-cut area error \(1.6\cdot10^{-18}\).
In the through-crossing shell use
\(\sqrt{E_{\rm loc}}<10^{-221}\);
the same annular error and linear pinning fractions pass.
Thus the inherited chart, exterior and final strict
relative comparisons establish the larger interval and
its uniqueness, with the same dimension reduction
and balanced discrete transfer.

[Direct mesoscopic comparison (MF1)–(MF7)](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
· [Sharp smoothing with trace averaging](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md)
· [Centered chart transfer](THREE_CELL_NEAR_ONE_CENTERED_CHART_TRANSFER.md)
· [Short binary support](THREE_CELL_NEAR_ONE_QUADRATIC_BINARY_SUPPORT.md)
· [Composed checker](check_three_cell_near_one_transverse_mesoscopic_seam.py)
