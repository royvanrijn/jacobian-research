# Translation pressure and an anchored binary seed

The existing density, fitted-chart, and exterior comparisons compose
to give unrestricted balanced three-cell Gaussian optimality and
uniqueness in every dimension at least two for
\[
                        1-\tfrac12\,10^{-1108}\le \rho<1.
\]
Use \(e=\sqrt{2(1-\rho)}\). We cover the additional range
\(10^{-590}<e\le10^{-554}\); the density-assisted theorem
already covers the smaller noise lengths. The comparison uses a
shorter launch, recovers the centered prices from translations,
and retains the earlier core and exterior coercivity constants.

## The coarse entrance and weighted packing

In (UR4), the per-active-tile perimeter cost can be bounded by
\[
 w_c s\sqrt{\xi}\,[\,80+792+60(M+1)s+64\sqrt{\xi}\,].
\]
The four entries are the gradient comparison, the discarded
seam and apex strips of model boundary, the density variation
across normal strips, and the shifted-grid seam cost, respectively.
In the discarded length contribution the original \(396h\)
is charged at density at most \(2w_c\), with \(h=s\sqrt\xi\).
The old proof gives \(\sum_{\mathrm{active}\ c} w_c s\le648\).
Because \(s(M+1)\le1/100\) and \(\xi\le10^{-6}\), the total
perimeter term \(10^6(M+1)\sqrt{\xi}\) in (UR4)
can be replaced by \(566000\sqrt{\xi}\). The distance and
balance correction bounds are unchanged.

Apply this estimate with \(M=24\), \(\xi=10^{-58}\),
mesh \(s=10^{-169}\), and smoothing length \(h=s\,10^{-29}\).
Here the unpriced transfer (UR3) supplies the initial models
as in (UR4); the use of (MF1) does not assume closeness to the simplex.
With the old fit normalization
\(\lambda=(\xi/256)^2/(2\cdot10^{20})\), the checker
verifies the physical transfer bound and
\(e/(16s)\le \lambda^{5/2}/10^{22}\).
It checks the mass error bound \(b\le10^{-54}\), and
\[
 10^7 E_{\rm per}<(10^{-8}-2b)^2 ,
\]
where \(E_{\rm per}\) is the new right side of the
perimeter deficit in (UR4). The quadratic perimeter theorem
(PSR3) supplies the required \(d=\gamma_2(A\ne T)<10^{-8}\)
for a suitable alignment \(T\).

Use (DP1)–(DP3) with their original phase density,
tolerance and mesh at every decade
\(10^{-(n+1)}<e\le10^{-n}\), \(554\le n\le590\).
For \(R_{\rm clock}=4\sqrt{n+1}\), replace the intermediate
bound \(R_{\rm clock}/16\le(n+1)/96\) by the direct comparison
\[
           (n+1)/16\le \bigl((23/10)n/200\bigr)^2 .
\]
This holds at \(n=554\) and afterward since \((n+1)/n^2\)
decreases. The other packing hypotheses and their ratio test are
verified on the enlarged range. The resulting bound is unchanged:
\[
          d\le 2\cdot10^{101}\sqrt e+10^{359}e
            <2.01\cdot10^{-176},\qquad \sqrt d<1.42\cdot10^{-88}.
\]
The pivots used in the shell comparison obey
\(\lvert p_0\rvert\le2300\,(\,1.42\cdot10^{-88}\,)\).
Indeed the (GS5) argument at the selected physical triple
uses radius \(\lvert p_0\rvert/4\) and Gaussian density
\(1/20\). By (DP2) its lower bound becomes
\(d\ge\lvert p_0\rvert^2/(320\cdot16384)\) when
\(\lvert p_0\rvert\ge16e\).
Otherwise \(16e\) is already below the stated upper bound.

## Centered prices from translation

Use the signed and unsigned cut measures \(\nu_i^A,\mu_i^A\)
and reference cutoff \(\psi_i\) from (CF3)–(CF4), and write
\(\lambda=\sqrt d+e\). Improve the reference calibration error
\[
 D_T=\sum_i\int(d\mu_i^T-\psi_i\,d\nu_i^T)
\]
by retaining the actual onset of its radial cutoff.
The integrand is zero for
\(\lvert w\rvert\ge\max(2\lambda,8e\lvert z\rvert)\).
Indeed the radial cutoff is then one, and any crossed
reference ray has direction within \(e|z|/|w|\le1/8\)
of the midpoint direction. The angular cutoff for that
ray is one and there can be only one such crossed ray.
This keeps a residual only at
\(\lvert w\rvert\le2\lambda+8e|z|\).
For fixed displacement, parameterize a crossing segment by
its intersection with the ray and its signed displacement
along \(z\). For each of the six incident label rays the
midpoint area is at most \(e|z|(2\lambda+8.5e|z|)\).
The density \(\phi_a^{(2)}\) of the midpoint
(\(a^2=1-e^2/4\)) is at most \(1/6\).
The calibration loses at most twice the unsigned cut on these
pairs. Using \(\mathbb E|Z|<3/2\) and
\(\mathbb E|Z|^2=2\), obtain
\[
                  D_T\le6\lambda+34e\le40\lambda .
\]
The (CF4) reference-to-candidate inequality
\(D_A\le D_T+176\sqrt d\) still follows from (CF3) and
global maximality. For test functions \(F_i\) bounded by \(P\)
and \(K\)-Lipschitz in the midpoint, apply (CF3)
to \(F_i\psi_i\). It costs
\(4K\sqrt d\,\lambda+176P\sqrt d\),
because \(\operatorname{Lip}(\psi_i)\le34/\lambda\).
The residual cost is at most \(P(D_A+D_T)\). Thus in the
present range
\[
 \left|\sum_i\int F_i\,d(\mu_i^A-\mu_i^T)\right|
                  \le4K\sqrt d\,\lambda+432P\lambda .
\]

For each unit translation direction \(v\), use the exact
midpoint identity (R19) on the actual stationary partition.
The centroid linear map \(C\) has smallest singular value
at least \(3/(4\sqrt\pi)-\sqrt{2d}>2/5\)
by the simplex centroids and Cauchy–Schwarz. This identity
uses no prior chart: approximate the constant translation
field by smooth compact cutoffs in the first variation and
pass by the integrable differentiated Gaussian pair kernel.
It gives \(2\beta\cdot C v=\partial_v N_\rho(A)\).
The reference translation derivative is zero by symmetry.

Use the same clipped multiplier for every label,
\[
              F_i(w,z)=-\,a^{-2}\,
                         \mathrm{clip}_{[-60,60]}(w\cdot v).
\]
It has \(P\le61\) and \(K\le2\). After summing the three
unsigned density differences, the tail of the unclipped
multiplier has absolute contribution at most
\[
 \frac{2}{a^2 e}\int_{|w|>60}|w|\,d\gamma_{2,a}(w)
   \le \frac{122}{e}\exp(-1800)
   < 122\cdot10^{-181}.
\]
Here \(\gamma_{2,a}\) is the centered two-dimensional Gaussian
of covariance \(a^2 I\); the radius tail integral is at most
\((60+a^2/60)\exp(-1800/a^2)\).
The factor \(2/e\) follows since the summed unsigned density
difference is \(2(q_A-q_T)/e\) times the common pair density
in midpoint and displacement coordinates, where \(q_A,q_T\)
are the two ordered disagreement indicators. The last bound
uses \(e>10^{-590}\) and \(\exp(7/3)>10\).

Normalize the translation derivative by \(e\); it is half the
sum of the unsigned tests. With the singular value bound and
the supremum over all unit \(v\), this proves
\[
 \|\beta\|_2\le\frac{5e}{8}
       \bigl[8\sqrt d\,\lambda+432\cdot61\lambda
                          +122\cdot10^{-181}\bigr].
\]
Use this in the annular force and quadratic volume-repair
bounds. The estimate uses the centroid map for both price
directions and does not change the actual volume-repair fields.

## Anchoring the short binary cut

Use the same coarse binary slope \(\Lambda_b=10^{-3}\) and
same short cut half-length \(H=10^4\) as in the affine-seed
proof. Shorten its long graph half-width parameter to
\(R_b=10^{55}\), so (SC1) supplies the binary graph
on \(B_{4R_b}\) in its actual tie-normal frame.
The required support radius is bounded by
\[
  U_b=10^{137}(100(4R_b+1))^4\Lambda_b^{-4}<3\cdot10^{379}.
\]
The graph \(f\) has \(f(0)=f'(0)=0\), and its extension beyond
the graph window can be taken constant in the tangent
coordinate. For \(|s|\le2R_b\), the point \((s,f(s))\)
has agreement depth \(R_b\) in the same graph.
With the physical center bound \(100\), (AF5) gives forcing
\(\epsilon_1<10^{-550}\) throughout the added noise range.
Equation (AF2) gives \(E_{R_b}<(3\cdot10^{-31})^2\).

Let \(w=f'\), let \(I_j=[j/4,(j+1)/4]\) on \([-R_b,R_b]\),
and let \(m_j\) be the mean slope in \(I_j\). Write
\(E=E_{R_b}\). The kernel \(k_f\) is bounded below by \(1/8\)
on single-cell and adjoining-cell squares. Counting both
orders of adjoining cells and using Jensen, and using the
within-cell variance identity on each square, gives
\[
 \sum_j(m_{j+1}-m_j)^2\le64E,\qquad
 \sum_j\int_{I_j}|w-m_j|^2\le16E .
\]
It follows that \(\lvert m_j-m_0\rvert\le8\sqrt{|j|E}\).
Apply the slope equation (AF1) at \(0\) and use
\(w(0)=0\), the upper kernel bound \(k_f(0,u)\le\phi(0)\phi(u)\),
and \(\int k_f(0,u)du\ge\phi(0)/\sqrt{1+\Lambda_b^2}\).
Cauchy–Schwarz bounds the same-cell error in
\(\int\phi(u)|w-m_0|\,du\) by \(4\sqrt E\).
The means error is at most \(8\sqrt5\sqrt E\), because the
cell index satisfies \(|j(u)|\le4|u|+1\) and
\(\mathbb E|Z_1|<1\). The part outside the energy window
costs at most \(4\Lambda_b\overline\Phi(R_b)\).
Thus, with \(s_*=3\cdot10^{-31}\), the checker gives
\[
 |m_0|\le \sqrt{1+\Lambda_b^2}\bigl[
    \epsilon_1/\phi(0)+(4+8\sqrt5)s_*
                  +4\Lambda_b\overline\Phi(R_b)\bigr]<50s_* .
\]
This is an anchored mean estimate in the original frame.

For \(M=3H\) and \(|s|\le M\), integrate \(w\) from zero.
The cell fluctuation costs \(4\sqrt{M}s_*\).
The integral of the cell mean relative to \(m_0\) costs at
most \(8M\sqrt{4M+1}s_*\). The anchor adds at most \(50Ms_*\).
Multiplying the resulting height bound by \(6H\) gives
area mismatch less than \(1.6\cdot10^{-18}\) on \(B_{3H}\).
It is below \(18\cdot10^{-27}H^2\), so both short-cut force
calibrations retain their existing error allowances. The rough
graph is still used for long nested cuts up to the binary
mesoscopic scale \(S_b=10^{52}\), since \(4S_b<R_b\).
The joining depths and first-cut amplitude are unchanged.

Set \(S_{\rm ch}=10^{381}\), take the outgoing-arm scale
\(10^{386}\), and observation radius \(10^{387}\).
These retain the required binary support in the arm transfer,
and the same coarse and microscopic comparison tolerances.
The common microscopic launch is \(R=(401/100)10^{387}\);
its quarter radius still contains every observation disk.

## Enlarged bounded-chart patches and final comparison

Keep the same near/far switch at physical radius \(1/2\),
Gaussian density floors \(.13\) and \(10^{-44}\), and
bounded chart \(B_{14.026}\) with depth-test and density
buffers \(B_{14.027}\), \(B_{14.028}\) from the through-crossing
proof. Now take near patch \(\ell_c=2\cdot10^{-77}\) and
far patch \(\ell_f=5\cdot10^{-56}\).
Their depth tests use \(d_j=4\cdot10^{-6}\ell_j\) and the
stronger phase density \(1/16384\) of (DP2), under the same
size conditions as (JD1). The orientation tests (AA2) keep
their own geometric lower bounds and do not use that density
constant. The checker verifies both mismatch tests at
\(d\le2.01\cdot10^{-176}\). The enlarged patch windows
stay inside the same physical buffers, including \(B_{.51}\)
for the near tests and the small shifts of the annular
rectangles. The far branch remains at distance above
\(\ell_f/2\) from the actual triple.

For the ternary mesoscopic fits in the near patch use
\(\xi=2\cdot10^{-20}\), \(\alpha=2\cdot10^{-5}\), and
\(S_0=10^{203}\). With the previous final-chart small-price
coefficient \(1+67(M+1)\) of (MF8), the checker verifies
the physical size and noise guards using
\(\lambda=(\xi/256)^2/(2\cdot10^{20})\).
The strengthened density gives
\(\xi<(1/16384)\alpha^2\).
The orientation proximity and joining depth conditions
use the same \(\alpha\), including
\(1/10240-(2+1/1024)\alpha>1/20000\).
The microscopic mismatch \(10^{-33}\) for the observation
disks, the post-gauge tolerance, and the annular graph and
off-window bounds are unchanged. The price bound of (CF2)
still applies where needed by (MF8), since the coarse
bound obtained before these chart tests is below \(10^{-119}\).

Retain the selected shell step \(10^8\), shell half-width
\(10^7\), taper length \(10^6\), and displacement cutoff
\(D=1000\). Apply the through-crossing shell fit,
(QW2), (QT1), and the exact price-adjusted repair (PR1).
The support radius is \(Q=21R/80\). By (QJ6) the relative
mass factor is below \(0.97\cdot10^{584}\sqrt J\),
where \(J\) is the pinned Euclidean cut.
The quadratic volume-repair term still absorbs less than \(J/4\).
The checker gives the remaining linear bound for \(\sqrt J\)
less than \(0.57\) times the target \(51\cdot10^{-54}\).
The ratio of the squared annular budget to the squared target
is less than \(10^{-320}\), so the sum of the two bounds is
strictly below the target. With the inherited pose-relative
comparison this gives the required microscopic fit on every
observation disk.

All new positive-error budgets are enclosed at \(e=10^{-554}\),
using the stated constant tail bound throughout the additional
range. Scales involving the physical lengths \(\ell_j\)
are checked as physical products in the same guards. The clock
test holds throughout the added decades, and the remaining noise
budgets improve as \(e\) decreases. The exterior confinement
(CF2), (CF5) and the earlier exterior cutoff at five still
apply. The same strict core and exterior coefficients
above \(0.00201255\) and \(0.00191650\) give exact optimality
and uniqueness. The established dimension reduction and
balanced low-influence voting transfer give the same
conclusions over the larger interval.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_near_one_translated_pressure.py
~~~

[Checker](check_three_cell_near_one_translated_pressure.py)
· [Earlier density-assisted cutoff](THREE_CELL_NEAR_ONE_DENSITY_CUTOFF.md)
· [Coarse model patching and preliminary localization, UR3–UR4](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md)
· [Density and weighted packing, DP1–DP3](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md)
· [Price calibration and exterior confinement, CF2–CF5](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Midpoint translation derivative, R19](THREE_CELL_NEAR_ONE_WIDE_CHART.md)
· [Affine binary seed and final chart](THREE_CELL_NEAR_ONE_AFFINE_SEED_LAUNCH.md)
· [Slope equation, AF1–AF5](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
· [Through-crossing shell fit and earlier exterior cutoff](THREE_CELL_NEAR_ONE_THROUGH_CROSSINGS.md)
