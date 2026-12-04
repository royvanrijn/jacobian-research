# Rebudgeted clocks in the near-one comparison

The balanced regular three-cell simplex uniquely maximizes
Gaussian noise stability in each admissible dimension for
\[
                       1-\tfrac12\,10^{-736}\le r<1 .
\]
This adds \(10^{-375}<e\le10^{-368}\), where
\(e=\sqrt{2(1-r)}\), to the local mesoscopic defect theorem.
The final physical comparisons, the chart geometry, and the
launch radius all use their previous constants.

Write \(10^{-(n+1)}<e\le10^{-n}\), \(368\le n\le374\).
The unpriced entrance still gives \(d=d(A,\operatorname{Orb}T)
<10^{-8}\) before the second packing. In that packing keep
\(\xi=6\cdot10^{-7}\), \(\alpha=1/10\), and
\(\ell_0=10^{-57}\). Retain (MQ1)–(MQ3) and their mesoscopic
tolerance \(\lambda=\varepsilon^2/(2\cdot10^{13})\),
where \(\varepsilon=\xi/256\).

## Integrate the angular drift across the seam

Keep the transverse and grazing alternatives of (MS1).
In the transverse estimates let \(\rho\) be the current
circle radius and \(\theta(\rho)\) the continuously
lifted angle of one exiting ray or chord. If \(\tau\)
is its outgoing unit direction, the radial and angular unit
vectors satisfy
\[
 |\theta'(\rho)|
 =\frac{|\tau\cdot e_\theta|}{\rho\,\tau\cdot e_r}
 \le\frac1{\rho u},
\]
since the incidence \(\tau\cdot e_r\) is nondecreasing
along the straight outgoing part and initially at least \(u\).
At radius \(\rho\) between the trace radius \(s\) and
\(s+2w\), the arc length swept from its radial
continuation is at most \(\rho|\theta(\rho)-\theta(s)|\),
which is bounded above by
\((1+2w/s)(\rho-s)/u\).
The label discrepancy on that circle from all moving
exits is contained in the union of their swept arcs.
Integrating the length bound over the shell and allowing
at most three exits gives
\[
                  6(1+2w/s)w^2/u\le6(1+w)w^2/u ,
\]
using \(s\ge2\).
This replaces the cruder constant 48 in the previous
transverse seam estimate. Each separate halfspace model
used for grazing tripod rays has only two exits, so uses
the same bound. The radial exterior in the other grazing
case has no seam drift.

Take
\[
                 u=\varepsilon/700000,\qquad
                 w=4\lambda u/25,\qquad
                 S_0=9\cdot10^{45}.
\]
The original proof still applies. The transverse mismatch
is below \(w\lambda\) because \(6(1+w)w/u<\lambda\);
the trace-average contribution
\((6.015\cdot10^6t+180w)/\lambda\) remains below \(0.001\).
The grazing wedge estimate retains its required bound
\(20(2048+1)u<\varepsilon/16\). All other trace and
pinning steps use the same estimates.
At \(\delta=(16S_0)^{-1}\), its trace guard and the
inequality \(4\pi K^2\delta^{-1}e^{-w^2/(2\delta^2)}<\lambda\)
hold by the same directed factorial bound of order 200.
Since the resulting polynomial tail majorant is increasing
in \(\delta\), all smaller \(\delta\) are covered.
The phase-density, normalized minimality, physical size,
and witness guards of the previous packing are checked
with the same constants on the enlarged noise range.

## Choose the common clocks

Put \(a=eS_0\). The weighted counting argument bounds the
triple-score Gaussian mass by \(4a^2(1+10^{123}d)+e^3\).
For a common clock realization \(B_0\), write
\[
 \Delta=d(A,B_0),\qquad
 Z=P_\gamma(B_0)-P_*+200\Delta,\qquad
 P_W=\int W\,dP_\gamma(B_0),\quad W(s)=(s+1/16)e^{s/16}.
\]
All three variables are nonnegative, the second by (PSR5).
The clock bounds give \(\mathbb E\Delta\le5e\).
Multiplying the blend mass by \(40/e\), including the binary
and exterior errors and adding \(200\mathbb E\Delta\),
gives
\[
               \mathbb E Z\le1.30\cdot10^{94}
                                  e(1+10^{123}d).
\]
Here the leading coefficient is
\(40\cdot4 S_0^2=1.296\cdot10^{94}\).
The previous weighted perimeter expectation uses
\(R=4\sqrt{n+1}\) and \(P_\gamma(B_0)\) expectation below
two. The bound \(W(R)\le10^{n/90}\) still holds, since at
\(n=368\) one has \(R<79\) and \(12000^{90}<10^{368}\).
Its logarithmic derivative is below \(1/90\) at and after
that decade. The integrated Gaussian exterior tail remains
less than one after multiplication by \(40/e\).
Thus \(\mathbb E P_W\le3\cdot10^{n/90}\).

Select one realization by putting the mismatch and weighted
perimeter thresholds at one hundred times these mean bounds,
and the excess threshold at \(11/10\) times its mean bound.
The sum of the three failure probabilities is at most
\(1/100+1/100+10/11<1\). Hence for some ordinary realization
\[
       \Delta\le500e,\quad P_W\le300\cdot10^{n/90},\quad
       Z\le(11/10)1.30\cdot10^{94}e(1+10^{123}d).
\]
Both coarse alignment and \(\Delta\) satisfy (CSP11), so
translate this realization by \(|z|\le10\Delta\) to obtain
an exactly balanced partition \(B\).
Its perimeter increase is at most \(10\Delta P_W\).
The added label mismatch is at most \(32|z|P_W\) by the
interface sweep bound in (PSR4), using \(e^{s/16}\le16W(s)\).
Since \(10^{n/90}\le10^6\) over the relevant decades,
these errors give
\[
 \begin{split}
 P_\gamma(B)-P_*&\le1.44\cdot10^{94}e(1+10^{123}d),\\
 d(A,B)&\le5\cdot10^{13}e .
 \end{split}
\]
The perimeter repair term before absorption is at most
\(1.5\cdot10^{12}e\). No choice of a particular clock
outcome is required beyond its certified existence.

The perimeter relation (PSR3) and the triangle inequality give
\[
       d\le 5\cdot10^{13}e+
                  \sqrt{1.44\cdot10^{101}e(1+10^{123}d)}.
\]
Let \(d_*=4\cdot10^{-134}\).
At \(e=10^{-368}\) the right side evaluated at \(d_*\)
is strictly below \(d_*\), by squaring after subtracting
the first term. Its value divided by \(d\) decreases
strictly for \(d>0\): both \(1/d\) and
\(\sqrt{1+10^{123}d}/d\) decrease. It is also increasing
in \(e\) for each fixed \(d\).
Hence for every \(0<e\le10^{-368}\) where these packing
inputs apply, \(d<d_*\) and \(\sqrt d<2.01\cdot10^{-67}\).
This uses the original inequality before its Young estimate.

## Retained relative comparison

Both physical orientation bounds (AA2) continue to hold.
The stricter far mismatch threshold is \(5.04\cdot10^{-134}\).
Use the previous launch \(4.01\cdot10^{210}\),
observation radius \(10^{210}\), phase depth and
coercivity constants. At the higher noise the original
force calibration is still valid, with the anchored binary
slope residual in (AF5) below \(10^{-364}\).
In the centered translation price formula retain the
same cutoff and tail, using \(e>10^{-375}>10^{-590}\).
The exact estimate with \(\lambda_0=\sqrt d+e\) is
\[
 \|\beta\|_2/e \le \frac58\left[
     8\sqrt d\,\lambda_0+432\cdot61\,\lambda_0+122\cdot10^{-181}
                            \right] <4\cdot10^{-63}.
\]
The pivot bound \(2300\sqrt d\) is below \(5\cdot10^{-64}\).

The composed checker replays the original phase,
localized-slope, Gaussian midpoint, mass-repair,
exterior and core-comparison guards at \(e=10^{-368}\).
In the shell it retains the quadratic repair term
with mass prefactor \(.97\cdot10^{319}\sqrt{\mathcal J}\)
and verifies that it uses less than \(1/4\) of the pinning
energy. The linear pinning coefficient divided by
the cut target is below \(9\cdot10^{-59}\), while
the annular error divided by its square is below
\(10^{-275}\). All fixed physical products and clipping
tail bounds are checked as in the previous composition.
These estimates preserve the strict core and exterior
comparison. The planar conclusion extends by dimension
reduction, with the same balanced low-influence voting
transfer on the stated interval.

[Previous composed comparison and local mesoscopic defect](THREE_CELL_NEAR_ONE_LOCAL_MESOSCOPIC_DEFECT.md)
· [Clipped score clocks and weighted rounding](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md)
· [Translation repair (CSP11)](THREE_CELL_SMOOTHED_SCORE_PENALTY.md)
· [Centered translation price](THREE_CELL_NEAR_ONE_TRANSLATED_PRESSURE.md)
· [Directed replay](check_three_cell_near_one_clock_rebudget.py)
