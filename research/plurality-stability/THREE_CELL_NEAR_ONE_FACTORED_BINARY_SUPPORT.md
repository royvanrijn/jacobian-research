# Factored binary support and the tighter coarse entrance

For every dimension at least two, the centered regular three-cell
Gaussian simplex is the unique balanced optimum up to rotations,
relabeling and null sets when
\[
                        1-\tfrac12\,10^{-1060}\le \rho<1.
\]
Write \(e=\sqrt{2(1-\rho)}\). The new comparison treats
\(10^{-554}<e\le10^{-530}\). The translation-pressure result
covers all smaller noise lengths. The price and weighted pinning
inequalities of that proof remain in force. The changes here
are to the binary support, the preliminary coarse entrance,
and the physical chart patches that use the resulting inputs.

## Factoring the quadratic error in the binary support

Use the notation of (SC1), with \(T_b=100(b+1)\),
slope allowance \(\varepsilon\), and
\(\theta=\varepsilon/(10^4 T_b)\). Set
\[
                         U_b=10^{80}T_b^4\varepsilon^{-4}.
\]
Suppose the binary support and all noise guards in the
(SC1) proof hold at this \(U_b\), and \(eU_b\le10^{-20}\).
Use (SL2) after recentering at each interior tie with
\(R=U_b\), \(L=6\), and \(g=9\cdot10^{-10}\). Keep its
quadratic repair contribution in factored form, using
the \(10^{24}U_b^2\) term of its minimum:
\[
 \theta_6^4
 \le \frac{65536\pi\exp(72)}{g^2 U_b}
       \left[4\cdot10^7+
                   \frac{2\cdot10^{47}}{g^2}(eU_b)^3\right].
\]
The entire coefficient of \(1/U_b\) is less than \(10^{64}\):
use \(\pi<22/7\) and \(\exp(72)<10^{32}\).
The second bound follows by the rational Taylor upper
estimate for \(\exp(9/4)<10\).
This gives \(\theta_6<\theta\) at the new support radius.
The rest of (SC1) uses that normal estimate and the same
two-track cut comparison. In particular it retains both
the one-graph conclusion and the binary phase orientation.

In the anchored-cut proof keep \(R_b=10^{55}\),
slope \(\varepsilon=10^{-3}\) and \(b=4R_b\).
The resulting support is less than \(3\cdot10^{322}\).
At \(e\le10^{-530}\) the condition \(eU_b\le10^{-20}\)
is automatic. The inherited noise and fit guards
for the physical recentered binary supports are checked
at this larger noise length. In (AF5) the new forcing
is less than \(10^{-526}\). The energy upper bound
\((3\cdot10^{-31})^2\) and the anchored-cut mismatch
\(1.6\cdot10^{-18}\) from the translation-pressure proof
are unchanged. Calibrate the short chart cuts with this
same area bound, including the actual-tie normal frame
and the shorter deep joins already in that proof.

Use chart support \(S_{\rm ch}=10^{324}\), outgoing
arm scale \(10^{329}\), and observation radius
\(10^{330}\). All comparisons to the binary support and
the mesoscopic scales still hold with these choices.
Take the common launch \(R=(401/100)10^{360}\).
In particular retain the earlier annular ternary minimum
radius \(10^{360}\), and keep every observation disk
inside the quarter launch radius. The known annular
ternary fit uses its preceding choices; only the
short binary support and the two physical chart fits
below are changed.

## Sharpening the active count in the coarse perimeter proof

In (UR4), disks of radius \(4s\) centered on the unjittered
grid of mesh \(s\) have pointwise overlap at most \(58\).
Indeed order the grid columns by the distance to the
point's horizontal coordinate. For the \(j\)-th nearest
column, indexed from zero, its horizontal distance is
at least \(js/2\), since an interval of length \(2d\)
can contain \(j+1\) equally spaced columns only if
\(2d\ge js\). The vertical interval in that column has
length at most \(s\sqrt{64-j^2}\). The upper counts on
columns \(j=0,\ldots,8\) are
\[
                         9,8,8,8,7,7,6,4,1 .
\]
There are no later columns. Thus the sum of the active
weights \(w_c s\) in the (UR4) argument is at most
\(4\cdot 58 P_v\), using its lower bound \(w_c s/4\)
for each active disk's smoothed perimeter.

Keep \(M=24\) for the preliminary entrance.
Take \(\sqrt\xi=7.8\cdot10^{-29}\) and mesh
\(s=5\cdot10^{-166}\). At these parameters the old
bound \(P_v\le\mathcal P_\gamma(T)+\omega\)
is below \(3/5\). The simplex perimeter is below
\(599/1000\), and \(\omega\) is below \(1/1000\),
as checked with \(e=10^{-530}\).
The per-active-tile cost in the translation-pressure
proof remains below \(873w_c s\sqrt{\xi}\).
Consequently the total tile excess is at most
\(122000\sqrt{\xi}\). No change is made to the
Gaussian exterior contribution or to the exact balance
repair in (UR4).

Use the same unpriced model transfer (UR3) before
coarse alignment. The checker verifies the scale
bounds in (MF1) at \(e=10^{-530}\) and Gaussian
mass error \(\sqrt b<10^{-26}\).
It checks the upper perimeter deficit \(E_{\rm per}\)
with the smaller tile coefficient and
\(10^7 E_{\rm per}<(10^{-8}-2b)^2\).
Thus the same quadratic Gaussian perimeter theorem
first gives \(d=\gamma_2(A\ne T)<10^{-8}\).
Next use (DP1)–(DP3) and the direct squared clock bound
from the translation-pressure proof. The checker
verifies the enlarged decade range \(530\le n\le554\),
while \(10^{-(n+1)}<e\le10^{-n}\). In particular
\[
 d\le 2\cdot 10^{101}\sqrt e+10^{359}e
                <2.01\cdot10^{-164},\qquad \sqrt d<1.42\cdot10^{-82}.
\]
We use the same pivot estimate from (DP2), in the form
\(|p_0|\le2300(1.42\cdot10^{-82})\).
The translation-price upper bound holds unchanged with
the new value of \(d\). In its tail term the same
upper constant \(122\cdot10^{-181}\) is valid since
\(e>10^{-554}>10^{-590}\).

## Physical patch inputs and strict comparison

Choose \(\ell_c=2\cdot10^{-71}\) and
\(\ell_f=5\cdot10^{-50}\). Use the same switch at
physical radius \(1/2\), Gaussian density floors
\(.13\) and \(10^{-44}\), and physical chart and
buffer radii \(14.026,14.027,14.028\).
The depth tests with \(d_j=4\cdot10^{-6}\ell_j\)
now use the \(1/16384\) phase density of (DP2).
All physical depth and orientation-area tests are
verified with \(d\le2.01\cdot10^{-164}\).
The far-case comparison remains at distance greater
than \(\ell_f/2\) from the true triple. Its larger
physical windows still fit the original buffers,
as do the near windows in \(B_{.51}\).

In the near ternary mesoscopic fits use
\(\xi=2\cdot10^{-17}\), with \(\alpha=2\cdot10^{-5}\)
and \(S_0=10^{203}\) unchanged.
The noise and size guards for the ternary fit (MF1)
and the final small-price version of (MF8) are checked
with this new \(\lambda=(\xi/256)^2/(2\cdot10^{20})\).
The (DP2) density gives \(\xi<(1/16384)\alpha^2\).
The deep joining lengths and depth margins depend on
\(\alpha\), so they keep their original values.
For the binary mesoscopic fits use
\(\xi_b=4\cdot10^{-16}\), \(\alpha_b=1/100\),
and \(S_b=10^{52}\).
In (FB1) this gives
\(\lambda_b=(\xi_b/16)^2/10^{12}=6.25\cdot10^{-46}\);
the same maximum normalized length \(1/(4S_b)\)
satisfies its smallness and Gaussian tail bounds.
The (DP2) density applies to the two-sided depth
checks used with this \(\xi_b\), so the allowed relative
depth error remains \(\alpha_b\).
The old upper physical scale tests for the binary
chains, now with the larger binary fit tolerance,
pass in the checker. The bounded chart orientation
comparison and all pure joins use those same depth
errors and the original angular target.
The final microscopic model mismatch, relative
comparison chart tolerance, and exterior confinement
remain unchanged.

Retain the shell step \(10^8\), shell half-width \(10^7\),
taper length \(10^6\), and displacement cutoff \(1000\).
The through-crossing shell fit, quadratic tangential
comparison (QW2), corrected taper (QT1), and priced volume
repair (PR1) apply with the new launch and price budget.
The mass factor at \(Q=21R/80\) is at most
\(0.97\cdot10^{544}\sqrt J\) by (QJ6).
The quadratic repair still consumes less than \(J/4\).
The linear bound for \(\sqrt J\) is below \(10^{-8}\)
times the target \(51\cdot10^{-54}\), and the ratio
of the squared annular budget to the squared target
is below \(10^{-240}\).
Their combination gives the inherited local tripod fit.
After the bounded-chart construction, the earlier
relative core and exterior coefficients greater than
\(0.00201255\) and \(0.00191650\) prove the strict comparison.
Dimension reduction and balanced low-influence voting
transfer extend the same conclusions to their stated
Gaussian and discrete settings.

The new positive-error budgets are checked at the largest
noise length on the added range, using the fixed clip-tail
bound valid throughout. In the guards involving physical
patch lengths the largest upper bounds use their
physical products, and the noise-dependent terms improve
as \(e\) decreases. The preliminary (MF1) noise guard is
the first failure at \(e=10^{-529}\) with these exact
coarse parameters. The microscopic price pinning budget
has ample margin.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_near_one_factored_binary_support.py
~~~

[Checker](check_three_cell_near_one_factored_binary_support.py)
· [Translation-pressure cutoff and anchored cut](THREE_CELL_NEAR_ONE_TRANSLATED_PRESSURE.md)
· [Binary local translation estimate, SL1–SL3](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md)
· [Short binary crossing and annular launch, SC1–SC2](THREE_CELL_NEAR_ONE_SHORT_COLLAR.md)
· [Coarse perimeter patching, UR3–UR4](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md)
· [Density and weighted packing, DP1–DP3](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md)
· [Binary mesoscopic scale, FB1–FB2](THREE_CELL_NEAR_ONE_FAST_BINARY_FIT.md)
· [Ternary mesoscopic fit and weighted transfer, MF1 and MF8](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
· [Through-crossing shell and earlier exterior cutoff](THREE_CELL_NEAR_ONE_THROUGH_CROSSINGS.md)
