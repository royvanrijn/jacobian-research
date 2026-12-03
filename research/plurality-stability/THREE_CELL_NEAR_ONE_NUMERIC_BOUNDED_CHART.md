# A numerical bounded chart from one microscopic tripod fit

Let \(A\) be an actual balanced planar Gaussian maximizer, with noise
length \(e=\sqrt{2(1-\rho)}\), aligned to a centered simplex \(T\).
The following implication supplies the bounded inputs of (R17) at
\(R=9\). The only input here that is not independently controlled by
a numerical condition on \(e\) is the stated microscopic fit at the
actual triple.

Use the constants
\[
 \begin{gathered}
 M=100,\qquad \ell=10^{-120},\quad d_0=10^{-200},\qquad
 \xi=10^{-30},\quad \alpha=10^{-7},\\
 H=10^9,\qquad S_0=10^{250},\quad b=10S_0,\qquad
 S=10^{2200},\qquad D=10^5 S.
 \end{gathered}
\]
Assume \(0<e\le S^{-10}\) and \(\gamma_2(A\ne T)\le10^{-4000}\).
The coarse distance follows from (UR6) if also \(e\le10^{-284570}\),
as is the case in (NT1).
There is an actual triple \(p\) in \(B_{\ell/2}\).
Suppose the actual labels agree to area tolerance \(10^{-120}\)
with a translated and rotated regular tripod \(Y_*\) on
\(B_{10D}(p)\), in noise coordinates. Then the triple in \(B_{72}\)
is unique, and in that physical ball every active pair normal is
nonzero and its normalized oriented vector is within \(10^{-21}\)
of the corresponding reference normal of \(T\).
The chart (JD6) and the rotation gauge give the bounded chart required
by (R17). The independent exterior confinement of (CF2) and (CF5)
supplies the far-field hypothesis.

### The two scales of pure-phase control

Use (JD1) at physical radius \(d_0\) and on centers in \(B_{99}\).
On \(B_{100}\) the standard Gaussian density exceeds \(10^{-3000}\).
This follows from \((2\pi)^{-1}>1/10\) and
\(\exp(-5000)>3^{-5000}>10^{-2500}\).
A winner farther than \(d_0\) from its reference sector would
contribute more than \(10^{-3000} c_{\rm den} d_0^2\) of Gaussian
mismatch in \(B_{d_0}\). This exceeds \(10^{-4000}\).
Conversely, a point in the reference sector at distance greater
than \(d_0\) from its actual winner set would contribute at least
\(10^{-3000}\pi d_0^2/3\), since the sector contains its tangent
\(120^\circ\) sector in that ball. Thus there is two-sided
winner-set inclusion with distance error \(d_0\) throughout
\(B_{99}\). In particular all triples in \(B_{90}\) lie in
\(B_{2d_0}\), since for each \(x\) one model cell is at distance
at least \(|x|/2\) from it. On \(\partial B_{\ell/2}\) the
strict-label intervals away from the three ray crossings and the
absence of the spectator label in each crossing interval follow
from the same depth comparison. The normalized score map on this
circle has winding one in absolute value, as in the effective
existence test of (JD2). It supplies the triple \(p\).

Independently, at every center in \(B_{90}\) and every noise
scale \(S_0\le s\le \ell/e\), (MF1) and (MF8) give a constant
phase, halfplane or tripod fit on \(B_{16s}\) with mismatch
at most \(\xi s^2\). Use \(\epsilon=\xi/256\), \(K=2053\)
and \(\lambda=\epsilon^2/(2\cdot10^{20})\).
Here \(\lambda>10^{-86}\), so
\(10^{22}/(16\lambda^{5/2})<10^{237}<S_0\) and
\[
 \ell<\min\left\{
 \frac{10^{-12}}{16K(M+2)},
 \frac{\lambda}{16(4.56\cdot10^{10}+67(M+1))K^2}
 \right\}.
\]
The two-sided winner-set error is \(\alpha s\) in \(B_{8s}\)
by the deep-join argument: \(\xi<c_{\rm den}\alpha^2\),
\(\alpha s\ge4\), and \(e\alpha s(M+2)<10^{-14}\).
These windows are used in physical coordinates only on radii
up to \(16\ell\).

All force integrals use the same physical Gaussian weight.
Changing the noise-coordinate origin translates the mollified stress
and does not change the flux at the physical cut. Use the relative
estimates (RF1) and (RF2). In each central chain the common physical
reference center is \(p\); in each outer comparison it is the first
tie \(x\). Every local origin for a calibration or for applying
(RF1) is within physical distance \(4\ell\) of the common center.
The ratio of their midpoint weights is between \(1/2\) and 2, by
the explicit local density ratio following (RF2). Therefore, in
units of the common midpoint density, the calibration amplitude
at any of these centers is at least \(\tfrac12\sqrt{2/\pi}>1/3\).
The price bound \(\|\beta\|_2<10^{-20}e\) follows from (CF2).

### Calibration of binary cut chains

For any active pair tie \(x\) whose noise-coordinate \(B_{4S}(x)\)
is binary, the polynomial theorem (BP1)–(BP2) supplies the graph
on the square of half-width \(b\), with slope at most
\(2\cdot10^{-120}\) in its oriented actual frame \(n_x\).
Indeed \(100(b+1)<10^{254}\), so using
\(\varepsilon=2\cdot10^{-120}\) in (BP1) gives
\(U_b\le10^{2146}<S\).
Equation (BP2) holds by \(e\le S^{-10}\) and \(M=100\).
The graph passes through the origin. Its mismatch in \(B_{3H}\)
from the centered halfplane with that normal is at most
\(18\cdot10^{-120}H^2\).
For the normal cut of half-length \(H\), (RF2) gives force within
\(10^{-97}\phi_a^{(2)}(x)\) of
\(\phi_a^{(2)}(x)\sqrt{2/\pi}\,J^{\mathsf T}n_x\).
The leading relative error is \(100\cdot18\cdot10^{-120}H^2\).

Suppose in addition that a larger physical or noise-scale binary
window allows centered fits at every scale from \(S_0\) to \(t\),
where \(t\ge S_0\). At each such scale \(u\) the model is binary
within \(B_{4u}(x)\), by the two-sided fit and absence of the
spectator in \(B_{8u}(x)\). Both incident phases of the model
are within \(\alpha u\) of the actual tie center. Its separating
line therefore lies at distance at most \(\alpha u\) from \(x\).
Use the normal cut of half-length \(u/10\) through the foot on
this line. Its endpoint depths in the model are at least \(u/10\).
Increasing the scale by a factor at most two allows comparison
of successive cuts by (RF1), with \(R=u\), as both cuts and
their joining paths are in the first \(B_{8u}\) window and the
second cut has the same local purity. The common-depth lemma
gives actual depth at least \(u/20\). Their joins have length
at most \(12u\).

To connect the starting cut at \(H\) to the cut at \(S_0\),
first use concentric cuts \([-r n_x,r n_x]\) with dyadic
\(H\le r\le S_0\) and the last scale possibly truncated to
\(S_0\). The intervening pieces of this normal line have
actual phase depth at least \(r/2\), by the small slope in
the square of half-width \(b\). The flux difference for nested
cuts is precisely the flux on the intervening pieces, and the
pure-depth bound in the proof of (RF1) gives the same relative tail estimate.
At \(S_0\), compare the last such cut to the first model cut
using the \(S_0\)-model as the common convex sector for each
join. The long cut's endpoint depth is at least \(S_0/2\)
in the actual phase, so the two-sided inclusion gives depth
at least \(S_0/2-\alpha S_0\) in the common model. The first
model cut has depth \(S_0/10\). The joins have actual depth
at least \(S_0/20\) and length sum at most \(12S_0\).

All these comparisons are uniform in the number of scales.
Every scale increase is dyadic except at most one final truncation
in each chain. For a dyadic sequence up to \(r_{\max}\le\ell/e\),
the sum of \(r\) is at most \(4r_{\max}\) and the sum of \(r^2\)
at most \(4r_{\max}^2\).
In (RF1) all radii in our comparisons are at most \(\ell/e\).
For depths at least \(r/20000\) with \(r\ge H\), the Gaussian tail
can be summed without counting the total number of scales:
\[
 r\exp\!\left(-\frac{r^2}{16(20000)^2}\right)
 \le r \cdot10^{13000}r^{-2000}
 \le 10^{-4991}(H/r)^{1999}.
\]
Use \(\exp(-u)\le1000!/u^{1000}\) for the first bound.
For each of the finitely many joins below the hypotheses of (RF1)
hold with \(R=r\) as indicated, in particular
\(e(8R+1)(M+2)<10^{-14}\).
In comparing any two calibrated forces below there are at most
six dyadic chains and eight single joins.
Even allowing a bound \(100\ell\) on their summed \(er\),
\(100\ell^2\) on their summed \((er)^2\),
and \(100\cdot10^{-4991}\) on their summed tail terms,
the total force transfer error from (RF1), in units of the common
midpoint weight, is below \(10^{-108}\), including the factor two
for local weight ratios. With calibration errors it is below
\(10^{-95}\). For two calibrated forces with amplitudes above
\(1/3\) in these same units, normalization gives oriented-normal
error below \(10^{-90}\).

### Transfer from the central tripod

The fitted tripod scores determine all oriented active pair normals
in \(B_{2D}(p)\) in noise coordinates up to \(10^{-90}\)
relative to the corresponding \(Y_*\) normals. Indeed (JD3a) at
radius \(2D\), with tail margin \(1000\), gives common score and
gradient error below \(10^{-119}\), and the microscopic normal
estimate in (JD3) applies. The same quantitative score spread puts
the fitted apex within one noise unit of \(p\).
For any competing triple in \(B_{2D}(p)\), the two-score
least singular value test in (JD3) gives local injectivity in
the small common ball of radius \(8\cdot10^{-8}\) about that apex.
Thus it equals \(p\).
For two triples at distance \(s>D\) in noise units their
physical separation is at most \(4d_0<\ell\), so use the mesoscopic
model centered at the first one at radius \(s\).
All three model phases come within \(\alpha s\) of both centers.
Thus the model is a tripod with apex within \(2\alpha s\) of
each center, contradicting their separation \(s\).
This proves uniqueness in \(B_{72}\).

For larger distances, calibrate the central positive-ray cut
of \(Y_*\) at ray distance \(D\) from its apex and of half-length
\(D/10\) by (RF2). The comparison halfplane agrees exactly
with \(Y_*\) on \(B_{3D/10}\) about this cut's center because the
spectator is across the perpendicular line at the apex.
The amount of profile mismatch is therefore at most \(10^{-120}\).
The remaining noise, price and Gaussian tail terms in (RF2)
give total relative calibration error below \(10^{-116}\).

Connect that cut to the canonical \(p\)-tripod cut at mesoscopic
scale \(D\). The fitted \(Y_*\) has two-sided winner-set error at
most 4 on \(B_{8D}(p)\) by (JD1) and the reverse-sector proof using
its absolute mismatch. Its cut and the mesoscopic cut have model
endpoint depths \(D/10\). Both endpoints of the mesoscopic cut
have actual depth at least \(D/10-\alpha D\), hence depth at least
\(D/10-\alpha D-4\) in \(Y_*\). Join endpoints of each phase
inside that convex \(Y_*\) sector and lose at most another 4
transferring back. The joins have length sum at most \(12D\)
and actual depth \(>D/20\). At any \(D\le s\le\ell/e\),
join to the canonical \(p\)-tripod cut at \(s\) by a dyadic chain
starting at \(D\). For this comparison use the co-centered case
of the deep-join lemma, at depth at least \(r/20\) at each step.

Now let \(x\) be an actual pair tie at distance \(s\in[D,\ell/e]\)
from \(p\) in noise units. In the \(p\)-model of scale \(s\), it
lies near a positive ray of its pair. The two sector inequalities
put its normal coordinate within \(\alpha s\) of that ray's line,
and its outward tangent coordinate above \(0.9s\) relative to the
model apex. The spectator is absent in \(B_{s/16}(x)\), as in the
cross-scale case of the deep-join lemma. This contains the binary
seed \(B_{4S}\). Apply the calibrated binary chain up to
\(t=s/1024\), and compare its final cut to the canonical
\(p\)-tripod cut at radius \(s\) as in the same lemma, with depth
at least \(s/20000\) and total join length less than \(12s\).
The comparison and normalization show that the actual pair
normal at \(x\) is within \(10^{-90}\) of the oriented normal
of \(Y_*\) for its label pair. Thus this uniform transfer holds
throughout \(|x-p|\le\ell\) in physical coordinates.

### Outer bounded patches and alignment to the reference

At any pair tie \(x\) with \(|x-p|\ge\ell/2\) in \(B_{72}\),
the two reference sector inequalities of each pair give physical
\(|n\cdot x|\le d_0\) and \(\tau\cdot x\ge -2d_0/\sqrt3\),
with \(\tau\) the positive outward tangent.
Since \(|p|\le2d_0\), this gives \(\tau\cdot x>.49\ell\).
The spectator reference sector lies in \(\{\tau\cdot z\le0\}\).
Hence \(B_{\ell/8}(x)\) is binary by the coarse winner inclusion.
All pair ties \(y\in B_{\ell/10^4}(x)\) have the same pair and
have binary \(B_{\ell/16}(y)\), containing \(B_{4eS}(y)\).
Take the same top noise scale \(t=\ell/(4096e)\) at \(x\)
and every such \(y\), applying the binary cut chain in each
window. The top cuts have actual endpoint depth at least
\(t/10-\alpha t\) in noise units. They therefore have depth
at least \(t/10-\alpha t-d_0/e\) in the coarse reference
sector. Joining endpoints there and converting back gives
actual depth at least \(t/20\). The total join length is below
\(12t\) because \(\ell/(10^4e)<t\). Apply (RF1) with \(R=2t\)
about \(x\). Normalization of the compared forces gives
\(|n_y-n_x|<10^{-90}\). The same proof applies to nearby
tie centers in the indicated ball even if just outside \(B_{72}\),
since the local tests and all coarse inclusions are on \(B_{90}\).

To turn common normal orientation into reference alignment, use
a descending crossing. Suppose a common unit vector \(u\) differs
from the reference inward normal \(n\) by \(d=|u-n|\ge10^{-22}\).
Set \(v=(u-n)/d\). Then \(v\cdot u=d/2\) and
\(v\cdot n=-d/2\). At a far collar centered at a tie \(x\),
take a segment centered on the projection of \(x\) onto its
reference positive ray, with direction \(v\) and half-length
\(\ell/10^5\). For the central \(Y_*\) orientation use the
same segment centered at \((\ell/2)\tau\).
In either case its endpoints have reference normal distances
\(\ell d/(2\cdot10^5)>d_0\), with first endpoint on the \(i\) side
and last on the \(j\) side, where \(n\) points into \(i\).
The coarse inclusion forces those actual strict labels and
excludes the spectator throughout the segment.
Every zero of the adjusted pair contrast is active there.
In the outer case all these ties belong to
\(B_{\ell/10^4}(x)\) and have unit normals within \(10^{-90}\)
of \(u=n_x\). In the central case all ties on the segment
lie within physical distance \(\ell\) of \(p\), so the analogous
claim holds for \(u\) equal to the corresponding \(Y_*\) normal.
At every zero the directional derivative of the contrast along
\(v\) is strictly positive, since \(d/2>10^{-90}\).
This is incompatible with a positive score at the first endpoint
and a negative score at the last. We conclude that every outer
tie and all three central orientations have their desired
reference error, and accounting for transfer the error is
less than \(10^{-21}\) on \(B_{72}\).

### Chart and gauge budget

Apply (JD6) at \(R=9\), with \(d=d_0\), \(|p|\le2d_0\)
and \(\theta=10^{-21}\). This gives exact signed-strip graphs
through the required annulus and initial slope at most
\(2\cdot10^{-21}\). In the cutoff gauge of (R16) use initial
bound \(\delta_0=3\cdot10^{-21}\).
The angular change is at most \(2\delta_0\) and gives slope
at most \(4\delta_0\) in each rotated original graph.
This change is permitted throughout the chart because the
graph bounds hold with radius margin through \(7R\), whereas
its annular inputs stop at \(6R\).
The shifted height has magnitude at most \(4\delta_0 r\)
at tangent coordinate \(r\) relative to \(p\), and the chart
height relative to the centered reference differs by at most
\(|p|\). In the cutoff transition the product rule using
\(|\chi'|,|\psi'|\le 8/(5R)\) and \(r\le2R+|p|\) gives
slopes of the clipped profiles below \(30\delta_0\).
The clipped inner profiles are constant beyond \(3R\).
All annular height and slope bounds are then less than
\(10^{-17}\) for the original and clipped graphs, and
\(|p|,\operatorname{Lip}(h_C)<2\cdot10^{-17}\).
The Gaussian mismatch to the rotated reference is less than
\(10^{-8}\), since the Gaussian angular mass changed by rotating
three rays by angle \(2\delta_0\) is at most \(3(2\delta_0)/(2\pi)\).
The unbounded confinement changes from aperture \(1/17\) to
at most \(1/16\) under this rotation by the angular margin
in the exterior argument. This verifies the stated bounded
(R17) inputs under the one microscopic fit.

## Proof sources

[Coarse localization (UR6)](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md)
· [Mesoscopic fitting (MF1, MF8)](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
· [Density, triple ties and stress comparisons (JD1)–(JD6), (RF1)–(RF2)](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md)
· [Prices and exterior confinement (CF2, CF5)](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Polynomial binary collar (BP1)–(BP2)](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md#polynomial-support-for-the-binary-collar)
· [Rotation gauge (R16)](THREE_CELL_NEAR_ONE_RELATIVE_ERROR_BUDGET.md)
· [Relative comparison (R17)](THREE_CELL_NEAR_ONE_WIDE_CHART.md)

[Exact scalar checks](check_three_cell_numeric_near_one.py)
