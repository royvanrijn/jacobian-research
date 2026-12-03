# An explicit near-one interval for three-cell plurality

For every \(d\ge2\) and every correlation
\[
           1-\tfrac12\,10^{-750000}\le\rho<1,              \tag{NT1}
\]
the regular three-cell simplex maximizes Gaussian noise stability
among ordinary balanced partitions of \(\mathbb R^d\), uniquely
up to rotation, label permutation and null sets. The corresponding
balanced low-influence three-candidate plurality inequality holds
throughout the same interval. The estimate uses the polynomial binary collar, followed by
quantitative annular fitting and the bounded comparison.

The prescribed-tolerance comparison below enlarges this interval to
\[
           1-\tfrac12\,10^{-155702}\le\rho<1.                   \tag{NT3}
\]

Packing the three-score region and fitting on a single annular shell
give the stronger unrestricted interval
\[
           1-\tfrac12\,10^{-23500}\le\rho<1.                    \tag{NT4}
\]
Accounting for how close the physical junction lies to zero further gives
\[
           1-\tfrac12\,10^{-21000}\le\rho<1.                    \tag{NT5}
\]
The local chart and weighted balance repair give
\[
           1-\tfrac12\,10^{-6720}\le\rho<1.                     \tag{NT6}
\]
A shorter physical chart gives the interval
\[
           1-\tfrac12\,10^{-5980}\le\rho<1.                     \tag{NT7}
\]
Weighted tripod pinning and the actual local Gaussian force scale give
\[
           1-\tfrac12\,10^{-5080}\le\rho<1.                     \tag{NT8}
\]
Local fits of one orientation reduce the required microscopic
fit accuracy and enlarge the interval to
\[
           1-\tfrac12\,10^{-4140}\le\rho<1.                     \tag{NT9}
\]
A sharp binary mesoscopic fit shortens the calibration collars
and their launch scale. This gives
\[
           1-\tfrac12\,10^{-2660}\le\rho<1.                    \tag{NT10}
\]
Gaussian-weighted phase packing and sharper mesoscopic smoothing give
\[
           1-\tfrac12\,10^{-2046}\le\rho<1.                    \tag{NT11}
\]

Area-based alignment of binary collars and their shorter force calibration give
\[
           1-\tfrac12\,10^{-1770}\le\rho<1.                    \tag{NT12}
\]
The sharp relative comparison uses the same post-gauge tolerance \(6\cdot10^{-9}\)
at physical cutoff radius nine.
[Area alignment and complete numerical composition](THREE_CELL_NEAR_ONE_AREA_ALIGNMENT.md)

Tapered shell gluing now gives the larger unrestricted interval
\[
           1-\tfrac12\,10^{-1636}\le\rho<1 .
\]
This keeps the post-gauge tolerance and physical exterior
comparison from (R23). A longer selected shell reduces the
cost of the pressure-driven mismatch from (WP5).
[Exact tapered-shell comparison and composition](THREE_CELL_NEAR_ONE_TAPERED_SHELL.md)

## Cutoff and order of choices

Write \(e=\sqrt{2(1-\rho)}\) and define
\[
 \begin{split}
 S_{\rm ch}&=10^{2200}, & b&=10^6S_{\rm ch},\\
 m_*&=10^{-120},& h&=\frac{m_*}{10^5(1+b)^2}, &
 \Lambda&=10^{-2281},\\
 \alpha&=10^{-8}\Lambda,& \xi&=10^{-14}\alpha^2, &
 S_{\rm a}&=10^{90}\xi^{-5},\\
 \theta&=10^{-30}\Lambda^3,&
 U&=10^{650}\bigl(100(4S_{\rm a}+1)\bigr)^4(2\theta)^{-4},
 & R_{\rm a}&=10^{123000}.
 \end{split}                                               \tag{NT2}
\]
Here (NT1) gives \(e\le10^{-375000}\).
As \(1+b\le10b\), one has \(h\ge10^{-4539}\) and
\(\Lambda\le\sqrt h/10^{11}\).
Moreover \(S_{\rm a}=10^{23050}\) and
\[
              U\le10^{1742}\Lambda^{-52}=10^{120354}.
\]
This follows from \(100(4S_{\rm a}+1)\le10^3S_{\rm a}\)
and \(2\theta\ge10^{-30}\Lambda^3\).
The radius \(R_{\rm a}\) is for the microscopic launch annulus.
The final Gaussian comparison uses physical cutoff radius 9.

Consider an actual balanced planar maximizer at such a noise
length. The coarse bound (UR6) with \(p=4000\) gives a centered
simplex \(T\) with Gaussian mismatch at most \(10^{-4000}\).
The inequality \(375000>71\cdot4000+570\)
gives the coarse input, and \(e\le S_{\rm ch}^{-10}\)
gives the noise restriction for the chart transfer.
Using this alignment, the bounded-chart construction gives an
actual triple near zero by its fixed-circle winding test.
Denote its physical position by \(p_0\).
The chart will need a microscopic tripod fit of absolute area
error \(m_*\) on the radius-\(b\) noise ball centered at \(p_0\).
[Coarse power bound (UR6)](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md#explicit-input-and-example-for-gaussian-maximizers)
· [Bounded-chart target and actual triple](THREE_CELL_NEAR_ONE_NUMERIC_BOUNDED_CHART.md)

## Central fit and exact comparison

The constants (NT2) are chosen before taking \(e\) small.
Apply the explicit launch collar theorem (CB3)–(CB4) at \(p_0\),
with \(\Lambda,\alpha,\xi,S_{\rm a},U,R_{\rm a}\).
Its radius and noise conditions hold. In particular
\(R_{\rm a}\ge\max(S_{\rm a},10^6U)\), \(e\le(10^{16}U)^{-1}\),
\(\ell_*=10^{-55}\xi^2=10^{-9239}\), and
\[
 eR_{\rm a}\le10^{-252000}<\ell_*/2,\qquad
 eR_{\rm a}^2\le10^{-129000}<10^{-35}\Lambda.
\]
Thus the three annular binary graphs exist with actual slopes
at most \(\Lambda\) in the launch axes. Their one-sided
winner-set bounds and launch apex error are stronger than
those required in (NC1), since \(5R_{\rm a}+1<8R_{\rm a}\)
and \(\alpha<10^{-6}\).

Next (NC1)–(NC3) give a regular annular tripod with strip
half-width at most \(h\). For (NC2), the slope condition follows
from the definition of \(\Lambda\) and the lower bound on \(h\).
Also \(R_{\rm a}\ge10^{17}/h\) and
\(eR_{\rm a}^2\le10^{-129000}<h^2/10^{30}\).
The annular tripod apex \(v\) is within \(R_{\rm a}/8\) noise
units of the actual triple. Its physical position is still
in \(B_2\). The unweighted annular defect between radii
\(R_{\rm a}/2\) and \(3R_{\rm a}\), centered at \(v\), lies
in the three strips specified in (AG4).
[Explicit launch collars and annular fit](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md#explicit-annular-graph-collars)

Apply (AG19) at the physical center corresponding to \(v\), with
\(M=2,\ R=R_{\rm a}\). The radius-\(b\) disk about the original
triple lies in \(B_R(v)\) because \(R\ge8b\).
The radius condition follows from \(R\ge10^{17}/h\), which
in particular implies \(R^3\ge 10^4/h=10^9(1+b)^2/m_*\).
For the noise condition, use \((1+R)^3\le8R^3\) and
\[
 eR^3\le10^{-6000}<h/(24\cdot10^{25}).
\]
It follows that
\(e\le m_* / [10^{30}(1+M)(1+R)^3(1+b)^2]\).
The central comparison therefore gives the required area error
less than \(m_*\), for a tripod of free translation.
[Uniform-repair central fit (AG17)–(AG19)](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md#central-fitting-using-the-uniform-volume-directions)

The numerical bounded-chart transfer now gives the unique actual
triple on the comparison region and all the local graph and
rotation-gauge inputs of (R17). The independent exterior
confinement supplies the exterior tube condition, with angular
margin for the gauge rotation. The noise length here is also
below \(10^{-18}\). With \(R=9\), (R17) gives
\(N_\rho(A)-N_\rho(T)\ge (E_C+E_O)/512\).
Maximality forces both energies to vanish. The vanishing
criterion in the exact comparison gives \(A=T\) almost everywhere
in the selected gauge, including the annular cutoff where at
least one cutoff is positive. This finishes the planar proof.
[Numerical bounded chart](THREE_CELL_NEAR_ONE_NUMERIC_BOUNDED_CHART.md#chart-and-gauge-budget)
· [Exterior confinement](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Relative comparison (R17)](THREE_CELL_NEAR_ONE_WIDE_CHART.md)
· [Equality in the core and exterior energies](THREE_CELL_NEAR_ONE_EXACT.md#exact-comparison-and-equality)

## Composition with the prescribed chart tolerance

Assume \(e\le10^{-77851}\). The explicit coarse test (UR5) with
\[
 M=228,\qquad \xi=10^{-11102},\qquad s=10^{-22257}
\]
gives a centered simplex with Gaussian mismatch less than
\(10^{-1383}\). In the scalar evaluation, the mass error
\(b\) has \(\sqrt b\le10^{-5548}\). These constants use (UR5)
directly.
[Coarse localization](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md#explicit-input-and-example-for-gaussian-maximizers)

Take \(\theta=6\cdot10^{-12}\) in (BC1). Then
\(d_0=6\cdot10^{-119}\), and the coarse mismatch is below
\(10^{-1145}d_0^2\). The winding test gives an actual triple
\(p\) within \(10^{-100}/2\) of the physical origin.
It remains to fit a microscopic tripod to area error
\(m_*=10^{-33}\) on \(B_{b_{\rm ch}}(p)\), where
\(b_{\rm ch}=10^{1696}\) in noise coordinates.
[Prescribed-tolerance bounded chart (BC1)](THREE_CELL_NEAR_ONE_NUMERIC_BOUNDED_CHART.md#chart-transfer-with-a-prescribed-normal-tolerance)

Choose
\[
 h=\frac{m_*}{10^5(1+b_{\rm ch})^2},\qquad
 \Lambda=10^{-1728},\qquad R_{\rm a}=10^{28500}.
\]
Here \(h\ge10^{-3432}\) and
\(\Lambda\le\sqrt h/10^{11}\).
Use (CB3)–(CB4) at \(p\) with this \(\Lambda\) and radius
\(R_{\rm a}\). The fine mesoscopic tolerance in (CB3) is
\(\xi=10^{-3486}\) and its scale onset is \(S=10^{17520}\).
The intermediate fits use the fixed \(\xi_b=10^{-26}\).
For the binary seed, \(H=10^{1736}\) exceeds \(S_b=10^{220}\),
so \(100(4B+1)<10^{1739}\). The seed slope parameter in
(CB3) is \(10^{-5214}\), and \(U<10^{28462}\).
Thus \(R_{\rm a}\ge\max(S,10^6U)\).
The other bounds in (CB3) follow from
\[
 eR_{\rm a}\le10^{-49351},\qquad
 eR_{\rm a}^2\le10^{-20851},\qquad
 \ell_*=10^{-7027}.
\]
The graph slopes are at most \(\Lambda\) in the launch axes.
The apex and winner-set estimates of (CB3) are stronger than
the inputs of (NC1), including its required winner-set region
\(B_{5R_{\rm a}+1}\). For (NC2), we have
\(R_{\rm a}\ge10^{17}/h\) and
\(eR_{\rm a}^2\le h^2/10^{30}\).
We obtain a regular annular tripod of strip half-width \(h\)
and apex \(v\) within \(R_{\rm a}/8\) noise units of \(p\).
[Launch collars with two fit tolerances and numerical annular fit](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md#explicit-annular-graph-collars)

Apply (AG18) at the physical center corresponding to \(v\),
with \(M=2\) and \(R=R_{\rm a}\). The observation ball
\(B_{b_{\rm ch}}(p)\) lies in \(B_R(v)\).
The off-center pose-relative comparison bounds its area error
by \(1460 b_{\rm ch}^2\) times the right side of (AG18).
For the strip and Gaussian tail terms, use
\(h=m_*/[10^5(1+b_{\rm ch})^2]\),
\(\exp(-R^2/16)\le512/R^4\), and \(R^3\ge10^4/h\).
Those terms contribute at most \(0.0584m_*\) and \(0.006m_*\).
For the replacement error, the coefficient
\(2\cdot10^{19}+32(M+1)(R+1)\) in (AG18) is at most \(10^3R\).
The resulting contribution is at most
\[
  10^{11} e b_{\rm ch}^2 R^{5/2}
      \le 10^{-3198}<10^{-3}m_* .
\]
This proves the required fit on \(B_{b_{\rm ch}}(p)\).
[Central fitting (AG18)](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md#central-fitting-using-the-uniform-volume-directions)

Now (BC1) gives the unique actual triple and all the
bounded-chart conditions with post-gauge displacement
and clipped core slope at most \(6\cdot10^{-9}\);
annular heights and slopes also obey that bound.
The independent exterior confinement (CF2) and (CF5)
applies with margin for the gauge rotation.
The explicit relative comparison (R23) at cutoff radius 9 gives
\(N_\rho(A)-N_\rho(T)\ge (E_C+E_O)/512\).
Maximality forces both energies to vanish. Their vanishing
characterizes the regular simplex in this gauge.
This proves (NT3) for the planar maximizer and applies to
every maximizer in higher dimension by the same dimension
reduction as in (NT1).
[Exact relative comparison (R23)](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
· [Exterior confinement](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Zero energy](THREE_CELL_NEAR_ONE_EXACT.md#exact-comparison-and-equality)
· [Composed scalar budgets](check_three_cell_composed_near_one.py)

## Composition with packed-score localization and one good shell

Suppose \(0<e\le10^{-11750}\), and take any balanced planar
maximizer. The packed-score bound (PSR1), with the exact Mehler
scores at smoothing parameter \(\sqrt\rho\), aligns it to a
centered simplex with mismatch at most
\(10^5(10^{-11750})^{1/4}<10^{-1383}\).
Use (BC1) at target normal tolerance parameter
\(\theta=6\cdot10^{-12}\), observation radius \(10^{1696}\) and
microscopic area tolerance \(10^{-33}\).
The localized force and torque construction (GS1)–(GS4), with
\(\Lambda=10^{-137}\) and launch radius \(10^{3320}\), gives
this microscopic fit at the designated actual triple. Its launch,
gluing and bounded-chart noise guards hold uniformly throughout
\(0<e\le10^{-11750}\) by the exact scalar inequalities in the
good-shell checker.

The chart displacement and slopes are at most \(6\cdot10^{-9}\)
after the gauge, below the certified \(6.4\cdot10^{-9}\) in
(R23). The exterior estimates (CF2) and (CF5) apply as in (NT3).
Thus the same relative deficit is at least \((E_C+E_O)/512\).
Both energies vanish for a maximizer, so the simplex is the only
maximizer up to the stated equivalences. The conversion
\(\rho=1-e^2/2\) gives (NT4), including its lower endpoint.
[Packed-score localization](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md)
· [Annular shell fitting and chart guards](THREE_CELL_NEAR_ONE_GOOD_SHELL.md)
· [Exact relative comparison](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)

## Composition with the junction-dependent density bound

At \(0<e\le10^{-10500}\), the quadratic perimeter comparison
used in (PSR1) gives mismatch at most
\(10^5e^{1/4}\le10^{-1383}\). This also places the physical
junction within \(10^{-1302}\) of the origin by (GS5).
Use the same normal tolerance parameter, launch radius and
observation radius as in (NT4). The sharper midpoint-density
bound (GS6) supplies the central fit at this shorter noise
restriction. The remaining launch, exterior and chart
estimates and (R23) apply throughout this interval, using the
explicit replay in the good-shell checker. Thus the vanishing
of \(E_C+E_O\) gives the same conclusion with (NT5).
[Junction-dependent density error (GS5)–(GS6)](THREE_CELL_NEAR_ONE_GOOD_SHELL.md#use-the-physical-position-of-the-triple-in-the-density-error)

## Composition with local chart calibration and weighted balance repair

Suppose \(0<e\le10^{-3360}\), and take any balanced planar
maximizer. The weighted translated-clock comparison (PSR4)
gives an aligned centered simplex with Gaussian mismatch at
most \(10^{-1383}\). This supplies the physical coarse chart
and the actual triple \(p\). The short binary collar and
short starting cut (SC1)–(SC2) allow launch radius \(10^{1185}\)
and chart observation radius \(10^{1166}\) in noise coordinates.
The shell comparison and (LC1)–(LC2) give a fit of mismatch area
at most \(10^{-33}\) in every chart disk of radius \(10^8\), all
with the same microscopic tripod. The proof uses local score
and stress measurements with that common fit.

The chart gives post-gauge tolerance at most \(6\cdot10^{-9}\).
As in (NT5), exterior confinement and (R23) bound the relative
noise deficit below by \((E_C+E_O)/512\). Maximality forces
\(E_C=E_O=0\), which identifies the regular simplex. Both the
coarse mismatch and the short-collar estimates hold at the
endpoint. Substituting \(e=\sqrt{2(1-\rho)}\) gives (NT6).
[Weighted translated-clock localization (PSR4)](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md#weighted-translation-repair)
· [Local chart calibration (LC1)–(LC2)](THREE_CELL_NEAR_ONE_LOCAL_CHART_FIT.md)
· [Short collar and composed budgets (SC1)–(SC2)](THREE_CELL_NEAR_ONE_SHORT_COLLAR.md)

## Composition on the shorter physical chart

At \(0<e\le10^{-2990}\), (PSR4) gives mismatch at most
\(10^{-1200}\). This supplies the physical \(B_{24}\) chart
entrance in (SP1)–(SP2) and the separate exterior confinement.
The same bound and phase density place the actual physical
junction within \(10^{-592}\) of zero. The recomputed launch at
noise-coordinate radius \(10^{1174}\) uses that junction bound
in the midpoint-density estimate, and the local fit gives the
prescribed score and stress inputs.

The shortened annulus retains the buffer at each end of the
cutoff transition, so the relative comparison keeps the two
positive coefficients in (R23). For a maximizing partition its
core and exterior energies vanish. This gives (NT7) at the
endpoint and at every larger rate.
[Short physical chart and composition (SP1)–(SP2)](THREE_CELL_NEAR_ONE_SHORT_PHYSICAL_CHART.md)

## Composition with weighted tripod pinning

At noise length \(0<e\le10^{-2540}\), the same launch radius
and physical chart as in (NT7) suffice. The packed-score
bound gives label mismatch at most \(10^{-977}\).
The actual triple is within \(10^{-481}\) of the physical
origin, and the localized first-variation estimate bounds
the price norm by \(10^{-469}e\). Hence the force and torque
errors on the good shell use the centered scale in (WP4)
and (WP5). Direct weighted pinning yields the relative
cut bound (WP3) with the fitted apex as center. The gluing
and local chart errors meet (LC2). Apply the shortened
annulus and (R23), with exterior confinement as in (NT7),
to obtain (NT8) including equality at the lower endpoint.
[Weighted pinning and centered force estimates](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)

## Composition with local tripod fits

At \(0<e\le10^{-2070}\), the packed-score bound gives mismatch
at most \(10^{-744}\). The triple lies within \(10^{-364}\) of
the origin and the centered prices have norm at most
\(10^{-353}e\). Weighted pinning bounds the Euclidean cut of
the pinned launch partition by \((17\cdot10^{-55})^2\).
The off-center pose estimate then gives a local \(10^{-33}\)
area fit on every radius-\(10^8\) noise-coordinate disk used
by the chart. These fits share an orientation and may have
different apexes. The common orientation makes the oriented
score determinant have the same sign at every triple. The
mesoscopic fan has degree of magnitude one on its boundary
circle, giving uniqueness of the junction in the chart.
The short stress cuts transfer the local pair directions
to the bounded chart of (SP1) and the existing exterior
confinement supplies the remaining hypotheses of (R23).
Its two positive relative coefficients yield (NT9), including
equality at the lower rate endpoint.
[Local orientation chart and launch (OL1)–(OL2)](THREE_CELL_NEAR_ONE_ORIENTED_LOCAL_CHART.md)
· [Exact budget replay](check_three_cell_near_one_oriented_local_chart.py)

## Composition with shorter binary calibration collars

The binary fit (FB1) uses the sharp smoothing identity and a
single circular trace with at most two jumps. Its directed input
at noise radius \(10^{60}\) replaces the general mesoscopic fit
on known two-phase windows. For each such window the short force
calibration and the depth comparisons stay inside its reduced
chart. The mesoscopic fit at a tripod center continues to use the
three-phase theorem. The resulting bounded chart uses launch
radius \(10^{580}\) and central observation radius \(10^{576}\)
in noise coordinates.

At \(0<e\le10^{-1330}\), packed-score rounding gives mismatch
at most \(10^{-378}\). The physical junction displacement is
at most \(10^{-181}\), and the centered prices are at most
\(10^{-170}e\). Weighted pinning still gives the \(10^{-33}\)
local tripod fits of (OL1) with a shared orientation. The
shorter collars and local orientation chart give (SP1) and the
explicit relative comparison (R23), including their uniqueness
conclusion. This proves (NT10) including its lower endpoint.
The coarse mismatch bound now governs the cutoff.
[Binary mesoscopic fit and composition (FB1)–(FB2)](THREE_CELL_NEAR_ONE_FAST_BINARY_FIT.md)
· [Exact budget replay](check_three_cell_near_one_fast_binary_fit.py)

## Composition with Gaussian-weighted phase packing

For \(10^{-1330}<e\le10^{-1023}\), the scalar transformation in
(CSP1) sharpens the entrance scale for the ternary mesoscopic fit
used in phase packing. Each selected blended center away from the
origin supplies a disjoint mismatch patch. Charging its Gaussian
weight to that patch gives a self-improving coarse estimate of
\(3\cdot10^{133}\sqrt e\) in (ST1). This is at most \(10^{-378}\),
so the physical entrance condition in (SP1) holds.

Short binary calibration cuts at the relaxed slope tolerance
\(2\cdot10^{-34}\) supply the same final bounded chart. The
composed launch and observation radii in noise coordinates
are \(10^{550}\) and \(10^{546}\). Weighted pinning gives
(OL1), and the unchanged relative comparison (R23) gives
optimality and uniqueness. The previous composition covers
\(0<e\le10^{-1330}\). This proves (NT11) at its lower endpoint
and at every greater correlation below one.
[Weighted packing and comparison (ST0)–(ST2)](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md)
· [Exact budget replay](check_three_cell_near_one_sharp_weighted_blend_packing.py)

## Ambient dimension and the voting consequence

Existence and dimension reduction follow from Heilman–Tarter,
Lemma 2.3 and Theorem 1.9, with three positive prescribed masses
at positive correlation. Every optimizer is cylindrical over a
planar optimizer after rotation and null changes. Its planar
partition is balanced and satisfies the previous proof. This gives
the stated Gaussian optimum and equality throughout (NT11).
[Heilman–Tarter](https://arxiv.org/abs/2011.05583)

For any fixed \(\rho\) in (NT8) and any \(\epsilon>0\), there
are \(D\) and \(\tau>0\) such that every balanced
\(f:[3]^m\to\Delta_3\) under the uniform product measure with every
degree-\(D\) influence at most \(\tau\) has
\[
   \mathbb E\langle f(X),f(Y)\rangle
       \le \lim_{n\to\infty}\mathsf S_\rho(\operatorname{Plur}_{3,n})
                      +\epsilon .
\]
The product noise retains each vote with probability \(\rho\)
and resamples it uniformly otherwise. Isaksson–Mossel,
Theorem 7.1, gives an ordinary Gaussian partition of the same
masses whose stability differs by at most \(\epsilon\).
Apply (NT11) and their Lemma 7.3, which identifies the plurality
limit with the regular simplex stability. The condition on
ordinary influences implies the stated degree-\(D\) condition.
[Isaksson–Mossel](https://arxiv.org/pdf/0903.3362)

The loss from the binary collar is now polynomial in the observation
radius and inverse slope tolerance. The current comparison uses
local Gaussian density along the chart and bounds the weighted
replacement directly. The microscopic launch and the shell fit
still set a very small explicit noise length. The middle range
from the direct certificate to the near-one interval remains open.
[Exact scalar margins](check_three_cell_numeric_near_one.py)
