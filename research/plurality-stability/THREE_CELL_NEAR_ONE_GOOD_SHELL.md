# Microscopic tripod fitting from one annular shell

A localized average of the slope energies in the three binary
collars suffices for the microscopic fit. A common shell supplies
both force and torque calibration. The annular interaction across
its middle circle only sees that shell, up to an explicit Gaussian
tail. This avoids requiring a uniformly accurate fit on an entire
annulus of radii comparable to the launch radius.

## A common shell with small slope excess

Use the hypotheses and notation of (CB3)–(CB4) and (NC1), with
pivot \(p\), launch radius \(R\), and collar slope bound
\(0<\Lambda\le 1/100\). In particular \(|\beta|\le e\),
\(R\ge10^7\), \(eR\le10^{-20}\), and the physical pivot lies in
\(B_1\). Retain the graph height bound \(\alpha R\) and launch
apex bound \(2\alpha R\) from (CB3), with \(\alpha\le10^{-6}\).
Let
\[
  L=10^5,\quad B=2\cdot10^4,\quad W=10^4,\quad
  q=\exp(-500000),\qquad q_R=\exp[-R^2/(2\cdot10^{12})].
\]
The graph radius \(r_i(s)\) from \(p\) of each arm has derivative
between \(0.99\) and \(1.01\) on the portion \(R\le r_i(s)\le2R\).
Indeed the graph relative to its launch apex has displacement at
most \(\alpha R\), the apex displacement has norm at most
\(2\alpha R\), and
\[
 r_i'(s)=\bigl[s+q_0\cdot\tau_i+
        (f_i(s)+q_0\cdot n_i)f_i'(s)\bigr]/r_i(s).
\]
Here \(q_0\) denotes the launch apex measured from \(p\).
On this portion \(s\) lies in \([0.9R,2.1R]\). Apply (AF2) with
half-radius \(3R/5\) centered at tangential coordinate \(3R/2\),
using the collar extension. The test interval \([0.3R,2.7R]\)
and the balls of radius \(R/10^6\) about its graph points are in
the binary collar. Formula (AF5), recentering at the graph point
at \(3R/2\), gives \(\epsilon_1\le3e+4R q_R\), as in (NC3).
Each of the three slope energy integrals on \([0.9R,2.1R]^2\)
is then at most \(20E\), where
\[
 E=200\Lambda^2/R+\Lambda(eR+R^2q_R).
\]

Partition \([R,2R]\) into disjoint intervals of length \(4L\),
ignoring the last incomplete one. There are at least \(R/(8L)\).
For each arm take their inverse images under \(r_i\). The interval
squares for a given arm are disjoint up to measure zero, and the
nonnegative energies sum to at most its above bound. There is one
common interval such that each inverse-image square has energy
at most
\[
                  E_{\rm loc}=480LE/R.                          \tag{GS1}
\]
Choose a flux-admissible reference radius \(s_*\) within one
unit of its center. For every \(|s-s_*|\le W\), the tangential
point of each arm's crossing has its full \(B\)-neighborhood in
the corresponding inverse-image interval, since
\(1+W+1.01B<2L\). The required radius for (BW1)–(BW3) is now
\(B\), with the actual energy upper bound \(E_{\rm loc}\).
Equations (BW1)–(BW3) use the energy only on this local slope
square. The graph itself is still extended from the entire
binary collar.

## Force and torque calibration in the selected shell

Use the arcs of (NC1) at radii \(|s-s_*|\le W\). Use
\(d=1000=B/20\) for the displacement truncation in (BW3), and
keep the finite normal-cut half-length \(D=R/10^5\) as in
(NC1). The arc geometry, transverse crossing, phase-side joins,
and monotonicity on each arc are unchanged. Formula (BW2) uses
its cutoff \(r_0=B/4\). Both its tail and the new tails in
(BW3) can be bounded by the powers of \(R\) times \(q\) in
(NC3). In this step assume \(R\ge10^9\), so the transport
and straight-cut tails keep their original depths, all at
least 1000, and can also use this larger \(q\). The resulting (NC3)
bounds are identical with \(E_{\rm loc}\) and \(q\) in place
of \(E\) and \(q_R\). For (BW3) the tails involving \(D\) or
the arc length are bounded by the same \(100R^3q\) and
\(100R^4q\). For (BW2) one has \(B/4\ge1000\),
\(B<R\), and the original polynomial majorant is below
\(100R^3q\). No use is made of (NC2).

Suppose
\[
 \Lambda+Z_{\rm loc}\le10^{-10},\qquad
 Z_{\rm loc}=\sqrt{E_{\rm loc}}+R E_{\rm loc}+eR^2+R^4q .
\]
The force and moment comparison (AF16), with the same constants
as in (NC1), gives a regular tripod \(Y\) with apex \(v\),
\(|v-p|\le R/8\), such that all three transitions on each
circle \(|s-s_*|\le W\) lie within distance
\[
                         H\le10^{10}Z_{\rm loc}                 \tag{GS2}
\]
of its corresponding outgoing rays. The coefficients in
(NC3) giving \(|v-p|\le R/8\), the lower force magnitude,
and cyclic outgoing order apply unchanged. The fixed supporting
strip intersections on any such circle are disjoint and the
signed distance to each supporting line is monotone near the
outgoing intersection. Therefore the mismatch on that shell
lies in the three supporting strips of half-width \(H\).
This use of (AF16) needs only flux comparison with the single
reference circle and the intrinsic moment calibration on the
other observed circles. No strip control at radii outside the
selected shell is required.
[Force and torque on arcs](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md#three-cut-lines-from-force-and-moment)
· [Launch collars and the annular calibration constants](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md#explicit-annular-graph-collars)

## Gluing across the middle circle

Let \(D_*= \{u\ne Y\}\), and suppose \(H\le h\le1\).
In coordinates centered at the original pivot \(p\), define
\(I(s_*)\) as in (AG1), using this defect set and the ball
\(B_{s_*}(p)\). Then
\[
          I(s_*)\le8h^2+4\pi R^2\exp(-W^2/2).                   \tag{GS3}
\]
A pair with at least one endpoint outside the shell must have
separation at least \(W\). Its contribution is at most the
area of \(B_{s_*}(p)\) times the unit planar Gaussian tail at
\(W\). The shell contribution can be split measurably among
the three supporting strips. In tangent and normal coordinates
relative to \(p\), a supporting strip has \(|t-c|\le h\)
with \(|c|\le R/8\). For normal coordinates \(t,t'\) in the
strip, put \(a(t)=\sqrt{s_*^2-t^2}\).
As \(s_*\ge R\), \(|t|\le0.15R\), and \(|t-t'|\le 2h\),
one has \(|a(t)-a(t')|\le h\). The one-strip bound in (AG4),
including its symmetrization in \(t,t'\), gives a contribution
at most \(4h^2\phi(0)[2\phi(0)+\phi(0)h^2]<2h^2\).
For a point in the shell on the first strip, its distance
from \(v\) is at least \(R-W-R/8\ge 3R/4\).
Its distance in the other supporting line's normal coordinate
from the second strip exceeds \(R/2\), since the supporting
lines meet at \(60^\circ\) and each strip has half-width at
most 1. The planar Gaussian mass of that strip from this point
is at most \(2h\phi(R/2)\). The area of the first strip in
\(B_{s_*+W}(p)\) is at most \(12Rh\). Summing over six
ordered pairs gives a bound \(144R h^2\phi(R/2)<h^2\).
This proves (GS3).
[Mixed-defect identity and same-strip integral](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md#thin-annular-defects)

Apply the proof of (AG17) about \(p\) to \(B_{s_*}(p)\),
using \(M=2\) and the reference \(Y\) with its fitted apex.
The midpoint-density and volume-repair estimates are centered
at \(p\), while the exact expansion (AG1) applies to any
reference tripod. Let \(U\) equal \(u\) on the replacement ball
and \(Y\) outside it, and let \(m\) be its defect area.
The bound is \(\mathcal J(U)\le4I(s_*)+ eC_Rm\), with
\(C_R=2\cdot 10^{19}+96(R+1)\). The replacement ball lies in
\(B_{3R}(v)\), so (QJ6) gives
\(m\le15000 R^{3/2}\sqrt{\mathcal J(U)}\).
Solving this scalar inequality and using (GS3) gives
\[
  \sqrt{\mathcal J(U)}
      \le6h+8R\exp(-W^2/4)+15000 eC_RR^{3/2}.
                                                               \tag{GS4}
\]
For \(b\ge1\) and \(B_b(p)\subset B_R(p)\), the off-center
pose-relative estimate following (BW3) yields mismatch at most
\(1460 b^2\) times the right side, allowing a new translation
of the fitted tripod. The proof uses the pinned exterior
radius \(3R\); the fit on \(B_b(p)\) concerns the original
candidate because the latter agrees with \(U\) there.
[Support-sensitive replacement (AG17)](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md#central-fitting-using-the-uniform-volume-directions)
· [Off-center pose localization](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md#direct-local-force-and-torque-calibration-on-an-arc)

## Inputs for the prescribed-tolerance bounded chart

Use the chart observation radius \(b=10^{1696}\) and mismatch
target \(m_*=10^{-33}\) from (BC1). Set
\[
    h=\frac{m_*}{10^5(1+b)^2},\qquad
    \Lambda=10^{-137},\quad R=10^{3320},\quad
    0<e\le10^{-11750}.
\]
Suppose the coarse localization gives
\(\gamma_2(A\ne T)\le10^{-1383}\).
The coarse part of (BC1) gives a triple \(p\).
For the launch (CB3), one has \(\alpha=10^{-145}\),
\(\xi=10^{-304}\), \(S=10^{1610}\), and
\(\ell_*=10^{-663}\). The binary seed bound is
\(U<10^{3306}\), so \(R\ge10^6U\).
The remaining noise conditions hold at the stated \(e\).

With these parameters \(h\ge10^{-3432}\),
\(E<10^{-3591}\), \(E_{\rm loc}<10^{-6903}\),
and \(10^{10} Z_{\rm loc}<h\).
In (GS4) the strip term contributes at most \(0.0876m_*\)
after multiplying by \(1460 b^2\). The shell tail is less
than \(10^{-3}m_*\). Since \(C_R\le10^3R\),
the replacement contribution is bounded by
\(10^{11} e b^2 R^{5/2}\le10^{-47}<10^{-3}m_*\).
This gives the (BC1) fit at \(p\) from the stated coarse
localization and noise bound.

The scalar budgets of (BC1) hold with \(e\le10^{-11750}\)
in place of its printed sufficient condition
\(e\le S_{\rm ch}^{-10}\). Use \(e\le 10^{-11750}\) in
the (BP2) check and all the force and score bounds.
Thus (BC1), (CF2), (CF5) and (R23) compose under the same
coarse mismatch assumption. The present argument supplies
the improved launch and comparison scales only. It also
requires a coarse localization theorem at the chosen noise
length for arbitrary maximizers.
[Prescribed-tolerance bounded chart](THREE_CELL_NEAR_ONE_NUMERIC_BOUNDED_CHART.md#chart-transfer-with-a-prescribed-normal-tolerance)
· [Relative comparison](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
· [Scalar checks](check_three_cell_near_one_good_shell.py)

## Use the physical position of the triple in the density error

The same parameters work at \(e\le10^{-10500}\) when the coarse
input comes from (PSR1). Let \(p_0\) be the physical point
represented by the noise-coordinate pivot \(p\). The coarse
chart puts \(p_0\) in \(B_{\ell/2}\). At least one of the
reference simplex phases is at distance at least \(|p_0|/2\)
from \(p_0\). Since all labels win at \(p_0\), (JD1) at
\(|p_0|/4\) and the Gaussian density bound \(1/20\) on \(B_1\)
give \(d(A,T)\ge (9\cdot10^{-13}/320)|p_0|^2\) if
\(|p_0|\ge16e\). Combining the two cases with (PSR1) yields
\[
 |p_0|\le10^{10}e^{1/8}\le10^{-1302}.                         \tag{GS5}
\]
The bound at the comparison center is therefore stronger than
the common physical radius cap used in (AG17).

Indeed the proof of (AG17) keeps its volume-repair term
\(2\cdot10^{19}e\,m\). For the midpoint-density term, put
\(v=x+z/2\) with \(|x|\le s_*\le2R\), and write
\(W(v)=\exp(-P-Q)\) where
\[
 |P|\le 2e|p_0|s_*+e|p_0||z|,
 \qquad 0\le Q\le 2e^2s_*^2+e^2 |z|^2/2.
\]
Use \(|W(v)-1|\le(|P|+Q)\exp(|P|)\) and
\(\exp(2e|p_0|s_*)\le2\). The bounds \(2,2,4\) on the
Gaussian expectations of \(\exp(|Z|/10)\),
\(|Z|\exp(|Z|/10)\), and \(|Z|^2\exp(|Z|/10)\) give
\[
 \sup_{|x|\le s_*}\mathbb E|W(x+Z/2)-1|
 \le 8e|p_0|s_*+4e|p_0|+8e^2s_*^2+4e^2 .
\]
The two endpoint orders in (AG17) thus permit
\[
 C_R=2\cdot10^{19}
      +128(R+1)(|p_0|+e(R+1))                                  \tag{GS6}
\]
in (GS4). All other launch, shell repinning and chart checks
continue to hold. The replacement term
\(1460 b^2\,15000 e C_R R^{3/2}\) with (GS6) is less than
\(10^{-3}m_*\) at the new cutoff. As before the boundary
error, the midpoint-density error and the volume repair concern
one common, ordinary balanced maximizing partition.
[Packed-score localization](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md)
· [Phase density (JD1)](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md#effective-phase-density-and-bounded-triple-uniqueness)
· [Exact replay at both noise lengths](check_three_cell_near_one_good_shell.py)
