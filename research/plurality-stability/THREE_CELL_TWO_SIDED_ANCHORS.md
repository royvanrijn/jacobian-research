# Two-sided Gaussian increments for a tripod

Use the notation of [PSC1–PSC4](THREE_CELL_PAIRED_SECTOR_CHANGES.md),
in particular \(e=\sqrt{2(1-r)}\), \(h=\sqrt{1-r^2}\),
\(f=\phi(0)\) for the standard normal density \(\phi\), and
\[
             a=38000,\qquad b=59000,\qquad g=2.5\cdot10^{-9}.
\]

* **TSA1.** For every ordinary compact change of a Euclidean
  regular tripod inside the disk of radius \(Q\ge3000\) about
  its vertex, the changed area \(m\) and ordered relative
  unit Gaussian cut \(J\) satisfy
  \[
                   m\le3.1Q^{3/2}\sqrt J+160QJ.                \tag{1}
  \]
  For \(J\le .0001Q\) the coefficient 160 can be replaced by 110.
* **TSA2.** At every adjusted triple tie in \(B_9\) of an ordinary
  balanced planar three-cell maximizer with \(0<e\le g\), there
  is a tripod fit with \(H\in[a,b]\) in noise units and positive
  signed mixed integral \(I_+<.163\).
* **TSA3.** All these ties are regular and have mutual distances
  greater than \(36000e\).
* **TSA4.** For
  \[
                           1-3.125\cdot10^{-18}\le r<1
  \]
  the regular three-cell simplex cylinder uniquely maximizes
  balanced Gaussian noise stability in each dimension \(d\ge2\),
  up to orthogonal maps, permutations and null sets. The
  balanced low-influence voting bound follows at each fixed rate.

The key to (1) is to keep both errors from a tangent to the
smoothed absolute value. They give a single lower bound for
large center increments and large width increments. Its
asymptotic slope depends on the lag. Capping the averaging
weight at a multiple of that slope keeps the linear loss small
while still using the second moment of the lags.

## TSA1. An estimate uniform in the size of the change

### A convex lower bound for either increment

Use [MO2](THREE_CELL_MOMENT_ORIENTATION.md#mo2-retaining-the-width-integral-in-the-area-estimate)
and [RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md#sorting-all-fibers-with-one-width-correction)
in any ray frame. Write \(c_s,q_s\) for the sorted center and
half-width at tangential coordinate \(s\). For \(s>t\) write
\[
 l=s-t,\quad \lambda=\sqrt3l,\quad u=|c_s-c_t|,\quad
 v=|q_s-q_t|,\quad w=|q_s-(q_t-\lambda)_+|,\quad m_0=\max(u,w).
\]
Put \(Z=C+W\) for the center and width slacks, so
\(\int_{s>t}Z\le J\). With \(k(l)=2\phi(l)\phi(\lambda)\),
\(H_\lambda(z)=\exp(-\lambda z-z^2/2)\) for \(z\ge0\), put
\[
 B_\lambda(y)=2\int_0^{|y|}(|y|-z)H_\lambda(z)\,dz .
\]
Then at every positive lag
\[
                         Z\ge k(l) B_\lambda(m_0).              \tag{2}
\]
For \(w\) this is exactly the full width triangle lower bound
of MO2. For \(u\) write \(G(x)=\mathbb E|x+N|\) for standard
normal \(N\) and set
\(R(y)=G(\lambda+y)-G(\lambda)-G'(\lambda)y\).
Since \(G''=2\phi\) and \(\phi(\lambda-z)\ge\phi(\lambda+z)\)
for \(z\ge0\), we have \(R(y)\ge\phi(\lambda)B_\lambda(y)\)
on both sides of zero. If \(v\le\lambda\), the centering
slack divided by \(\phi(l)\) is
\(G(v+u)+G(v-u)-2G(v)\), decreasing in \(v\ge0\) by MO2.
At \(\lambda\) this equals \(R(u)+R(-u)\).
If \(v>\lambda\), write \(x=v-\lambda\). The width slack
pays \(2\phi(l)R(x)\) by RSO3. The sum divided by \(\phi(l)\)
therefore dominates \(R(x+u)+R(x-u)\).
By evenness and convexity
\(B_\lambda(x+u)+B_\lambda(x-u)\ge2B_\lambda(u)\).
This proves (2) also when the width moves beyond the tangent.

Let \(c(l)=\int_0^\infty H_\lambda(z)\,dz
=\Phi(-\lambda)/\phi(\lambda)\), where \(\Phi\) is the
standard normal distribution function. The tail
\(T(y)=\int_y^\infty H_\lambda(z)dz\) satisfies
\(T(y)\le c(l)H_\lambda(y)\) for \(y\ge0\), by translating
the integration variable. Hence \(T(y)\le c(l)\exp(-y/c(l))\).
Integrating \(B_\lambda'(y)=2(c(l)-T(y))\) for \(y\ge0\)
gives \(B_\lambda(y)\ge2c(l)^2(t-1+\exp(-t))\), \(t=y/c(l)\).
Now \((1-\exp(-t))^2\le2(t-1+\exp(-t))\) by differentiation.
Together these prove
\[
                  m_0\le\sqrt{Z/k(l)}+\frac{Z}{2c(l)k(l)}.      \tag{3}
\]
The linear coefficient is the reciprocal of the limiting
slope of the right side of (2) as a function of \(m_0\).
The tail comparison is only for the explicit scalar kernel.

### The averaging weight

Set \(L=1.6,\ d(l)=\min(l,1.4c(l))\) and
\[
 M=\int_0^L l d(l) k(l)dl,\quad N=\int_0^L d(l)^2 k(l)dl,\quad
 A(l)=d(l)k(l)/M,\quad p(v)=\int_v^L A(l)dl\quad(0\le v\le L).
\]
The directed bounds are
\[
 M>.04,\qquad \sqrt N/M<4.68,\qquad .7/M<17.3,\qquad
                   1/(8Mc(L))<10 .
\]
For the first two integrals use 16000 equal intervals,
bounding \(k,c\) by their values at opposite ends since each
decreases. The density \(p\) has unit mass and
\(p(v)\le k(v)/(4M)\) by integrating \(lk(l)\).
Thus \(\int p^2/k\le1/(4M)\) and \(\sup p/(2ck)<10\).

For \(F(s)=\max(|c_s|,|q_s-\sqrt3(-s)_+|)\) the forward
increment is bounded above by \(m_0\). As in
[IL1](THREE_CELL_INTEGRATED_LAGS.md#il1-from-increments-to-a-pinned-estimate),
the derivative of \(\bar F(s)=\int_0^L p(v)F(s-v)dv\)
is the integral of forward increments against \(A\).
With \(D_s=\int_0^L Z(s,s-l)dl\), (3) gives
\[
 \bar F'(s)\le4.68\sqrt{D_s}+17.3D_s,\qquad
 F(s)-\bar F(s)\le2.5\sqrt{D_s}+10D_s .                         \tag{4}
\]
These estimates use \(\int A^2/k=N/M^2\) and
\(\sup A/(2ck)\le.7/M\). For the absolute center alone the
same proof works from the right, with \(Z(s+l,s)\).

### Moving the anchor with the cut

The case \(J=0\) is exact rigidity. If \(J/Q\ge.02\),
\(160QJ\ge\pi Q^2\). Otherwise put \(z=\sqrt{J/Q}\) and
\(\ell=.508+7z^2\). In the interval
\([-\ell Q,-.501Q]\) discard sections where either outer
sorting error \(\delta_i\) reaches six. They have length at
most \(7J\) by PSC1, leaving at least \(.007Q\). The margin
there exceeds six, so each outer gain is at most \(\delta_i/2\).
Consequently \(F\le(\delta_1+\delta_2)/4\) and
\(\int_{\rm retained}F^2\le(36/8)20J=90J\) by RSO3 (7a).
On these sections \(q_s\ge\sqrt3(.501)Q-6\). The
[SAH1](THREE_CELL_SECTOR_ANCHORS.md#charging-a-missing-middle-label)
reverse increment bound \(F(s-l)-F(s)\le1.01m_0\) still
holds, since clipping in the previous section would give
\(w=q_s\) and \(\sqrt3L<.01q_s\).
Use the second estimate of (4) with this factor in reverse.
Averaging supplies an anchor \(s_0\) with
\[
                     \bar F(s_0)\le145z+1500z^2 .
\]

Use [PSC1 (2)–(3)](THREE_CELL_PAIRED_SECTOR_CHANGES.md#psc1-how-often-a-change-is-counted)
with this anchor. To specify all scalar tests let
\[
 \begin{split}
 d&=\ell+L/Q,\quad a_0=(145+1500z)/Q,\\
 H_*&=a_0+4.68\sqrt\ell+17.3z,\\
 U&=da_0+4.68\sqrt{d^3/3}+17.3dz,\\
 V&=(\sqrt3/2)H_*^2 z+(2.5\sqrt\ell+10z)/Q .
 \end{split}
\]
Indeed \(\bar F\le H_*\sqrt{QJ}\) from the anchor through zero.
The integral of \(F\) there is at most \(UQ\sqrt{QJ}\) by
integrating (4) against \(L-s\) through \(L\). The integral
of \((F-|s|/\sqrt3)_+\) is bounded by both \(VQ\sqrt{QJ}\)
and \(UQ\sqrt{QJ}\). Thus the paired count gives
\[
 \frac{m}{Q\sqrt{QJ}}\le3\left(U+\min(U,V)+14z+
                  \frac{150z+.75\sqrt{40}}{Q}\right).
\]
All terms increase with \(z\) and decrease with \(Q\).
At \(Q=3000\) check the right endpoint of each interval
of length .0001 through .1415 against \(3.1+160z\) at its
left endpoint, using 110 through .01. This proves (1).

## TSA2. Keeping the radial weight in the search

Use the circle construction of [PSC2](THREE_CELL_PAIRED_SECTOR_CHANGES.md#psc2-a-second-choice-of-the-cuts-on-the-circle)
including the second choice of marks. We justify the new range
and give the changed upper comparisons. The unconditional
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md) test still gives
winning probabilities above .331. Through \(R=22b+1000\)
the physical radius is below .0033. For the lower cut through
\(22b\) keep the PSC2 proof to radius 3000. Above 3000 the
[SE](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
density factors .966 and 1.035 suffice by the exponent
\(10(.0033)+.0001\) at centers of norm at most ten, using
the same allowance \(.0001|z|\) for upper tails. The area
fraction exceeds .20 and same-label flux exceeds \(.19q\).
The factor through displacement 20 may be taken as 1.04,
with \(.001+1.04(3(.04)+2\pi(1+20/3000)(.009))<.19\).
Thus the radial mean lengths, \(K(q)\ge6fq-660\) and the
pointwise circular energy lower bound in PSC2 all persist.

For \(2900\le q\le R\) the normalized midpoint weight through
displacement 32 differs from one by at most \(9.3eq<.031\)
and the mass cost is at most \(.62e\) per unit area. In the
average over the three constant fills the crossing disagreement
is identically \(2/3\), regardless of the exterior label.
Reflect both endpoints in the disk center. The average of
the two weights is at most \(\cosh(.031)<1.001\) by dropping
the nonpositive quadratic part of the midpoint exponent.
Consequently
\[
 K(q)/q\le\frac{1.001(2f)(4\pi/3)+.62\pi eq+10^{-99}}
                   {1-9.3eq}<3.473 .
\]
The resulting mismatch, variation and exterior-error bounds
are the same as in PSC2.

For \(a\le q\le22b\) let \(K'\) denote the unweighted cut
touching the disk after filling. For an original pair put
\(s=\min(|x|,|y|)\) in noise coordinates about the tie.
Through displacement 32 its midpoint weight is at least
\(1-9.1e(s+16)\) by the Gaussian exponent. The integral of
\(q-s\) against the original cut measure equals
\(\int_0^q K(t)dt\ge3fq^2-660q\). Thus
\[
 (1-9.1e(q+16))K(q)+9.1e(3fq^2-660q)
       \le(1+9.3eq)K'+.62\pi e q^2+10^{-99}.                   \tag{5}
\]
The tails on both sides fit by the global ratio \(\exp(130)\)
and the Rayleigh tail at 32 as in PSC2. This only uses the
radial minimum of the two endpoints.

For the first four-jump filling, \(q\ge5.3b\) and
\(K'\le2f(3.465q+80)+24001<2.85q\). For all subsequent
three-jump fillings \(K'\le2f(3q+80)+4001<2.51q\).
The latter estimate includes the variable-vertex test when
the spoke length sum is at most three in radius units, which
suffices for the minimizer. Subtract the coefficient of
\(K(q)\) times \(K'\) in (5) and divide. The resulting
bounds for \(K(q)-K'\) are \(50eq^2+10^{-98}\) and
\(40eq^2+10^{-98}\), respectively. The tail fits within
the unit allowance in the filling bounds, where the exterior
Gaussian truncation also costs less than \(10^{-40}\).

Use exactly the four searches of PSC2, with 50 replacing
68 in \(B(q,12000)\) and 40 replacing 68 thereafter,
including in \(\Delta\). The same endpoint tests hold, with
\(100g/(2f)>300/(5.3b)^2\) for convexity. The angular
excess is below .218 and the minimizing vertex offset
below \(.205H\) both times. The separated transfer estimate
PSC2 (5) therefore proves TSA2.

## TSA3. Motion and binary sections

Use the four recuts of [PSC3](THREE_CELL_PAIRED_SECTOR_CHANGES.md#psc3-sector-exclusion-from-a-single-negative-projection)
with the following changes. For current agreement radius \(H\)
take support radius \(Q=qH\) about the fitted vertex with
\(q=1.21\) initially and \(q=.87/.45\) thereafter. Write
\(E=\sqrt{J/H}\). The projected weight on the radius-\(4b\)
disk lies between .99 and 1.006 since \(4gb=.00059\).
The directional coefficients 9.1 and .001, Hessian bound
\(300e^2\), local mass coefficient .61 and the tails at 11
and 32 of PSC3 still suffice. Thus
\[
                        .99J\le8em+4.04I_++10^{-14}.            \tag{6}
\]

First use (1) with coefficient 160 to obtain \(J<.0001Q\)
as detailed below. Then \(\ell<.509\) in TSA1.
For the negative projection proof of PSC3 take \(D_s\le
3\cdot10^{-5}H\) as before. By (4) the left side \(F/H\)
in PSC3 (7) is bounded by
\[
 \frac{145E}{\sqrt q H}+\frac{1500E^2}{qH}
 +4.68\sqrt{.509q}\,E+17.3E^2
 +2.5\sqrt{.00003/H}+.0003 <.096\sqrt3/2-.04 .
\]
Below the anchor use the original margin argument on sections
with errors below one. The same winner disk test
\[
 .08(34000/H+20)E^2+\sqrt{1.6}\,E/H <\alpha(.04)^2
\]
holds with \(\alpha=.008,.06,.15\) from radii 55, 130, 300.
Thus the sector exclusion .096, vertex offset .111 and
tie localization .222 hold in units of \(H\) as in PSC3.

Take \(H'=.45H\), sections on \([.57H,.78H]\) and cap
radius \(.81H\) about the old vertex. Pin from the right
using (4) initially and [RTR2 (4)](THREE_CELL_RADIAL_TRACE.md#pinning-the-center-from-the-right)
subsequently, excluding length \(.001H\) as in PSC3.
The bounds on the selected centers divided by \(EH\) are
\[
 \begin{array}{ll}
 4.68\sqrt{q-.57}+17.3E+\sqrt{6250}/H+10000E/H<4.3
                                                  &\text{initially},\\
 \sqrt{(q-.57)/.178}+27E+\sqrt{44000}/H+44000E/H<3.3
                                                  &\text{thereafter}.
 \end{array}
\]
Use exact rigidity at \(J=0\). The respective slope bounds
are \(8E,6E\).

### Simultaneous control of the three intercepts

Write \(s,c\in\mathbb R^3\) for the three chosen sections
and their centers. The new intercept vector in
[TRF (8)](THREE_CELL_TRANSVERSE_REFITTING.md#a-smaller-comparison-from-three-independent-cuts)
is \(c-ks\), with \(k=\sum c_i/\sum s_i\).
This projects onto the plane of zero sum along \(s\).
Writing \(c=c_0+\bar c\mathbf1,\ s=s_0+\bar s\mathbf1\)
gives by Cauchy–Schwarz
\[
 |c-ks|\le |c|\sqrt{1+|s_0|^2/(3\bar s^2)}
             \le |c|\sqrt{1+.21^2/(4(.57)^2)} .
\]
Indeed the empirical variance is bounded by the mean square
about the midpoint of the allowed interval. The rotated
normal vectors in TRF (8) have frame operator
\(3(1+k^2)I/2\). Thus the vertex motion is at most
\(\sqrt{2/3}|c-ks|<1.45\max_i|c_i|\) for nonzero \(c\),
and zero otherwise. This gives motion below \(.06H\).

The new support radius is at most \(.87H\), and
\(.57-.111>.45\). Each parent has \(H>3400\) so
\(11/H<.004\). All mixed pairs through 11 are observed by
\(.81+.111+.004<.96\). At the circular crossing the interior
point has distance at least \(\sqrt{.806^2-.78^2}H>.20H\)
from every old ray, exceeding sector error and motion since
\(E<.009\). Flat crossings remain forward and binary in the
observation disk. New forward coordinates above \(.56H'\)
on the actual part imply old ones above
\((.56(.45)-.06-8(.009))H>.096H\), giving the next binary
half-strip. These comparisons use only the preceding fit.

### Selection costs

On the first cut call a half-unit cell bad if some outer
sorting error reaches four on more than half its length,
using the union of the two error events. By RSO3 (7a), the
sum of the lengths where each error reaches \(1,2,4\) is
bounded by \(20J,11J,7J\), respectively. For the latter
two use \(4\int_0^x t\eta(t)dt\) at \(x=1,2\) in the
inversion bound. Excluding radius-11 neighborhoods of bad
cells loses at most \(45(14J)\). In retained cells charge
the errors capped at one as in [STX2](THREE_CELL_SIGNED_TRANSFERS.md#combining-all-the-lags-before-cauchyschwarz).
The excess from one through twelve costs at most
\((20+2(11)+8(7))J\). For larger errors compare with the
subset where both are below four, of length at least .25.
The [SRB4](THREE_CELL_SHARED_RADIAL_BUDGET.md#large-deviations-of-a-full-fiber)
difference estimate \(3S_i+36Z+8\) charges the part above
twelve at most \(4(72)J\), exactly as in STX2. The center
chain uses the SAH3 linear bound \(180(12.2)/24<92\).
Thus the linear coefficient is below 510.

On later cuts use a stronger estimate for the single binary
sorting error \(\delta_s\). In RSO3 (7a) restrict to pairs of
binary sections \(s,t\ge.56H\) with \(0<s-t<3\).
Here \(v=0\), so both calibration shifts vanish. Use the
original density \(\phi\) directly in the convolution square.
With \(E_\phi(s)\) four times the single binary inversion
integral with this density, each pair pays at least
\[
                      \phi(s-t)(E_\phi(s)+E_\phi(t)).
\]
Indeed each of the two identical outer errors gives half
this bound. The cross disagreement dominates the mean of
the self disagreements by positivity of the Gaussian form,
and the signed subtraction is the self cost of a step.
By RSO1 (1) and the quadratic bound on the exponential,
\(E_\phi(s)\ge f(1-7/48)\min(\delta_s,1)^2\).
Both lag directions are available within 11 of all allowed
cuts since \(.01H>23\). Thus on this interval
\[
             \int\min(\delta_s,1)^2 ds\le3J
\]
by \((1-2\phi(3)/3)f(1-7/48)>1/3\).
Keep the previous binary exclusions and linear costs.

Consequently the available fractions and mismatch coefficients
in the two rows of PSC3 become
\[
 \begin{array}{ll}
 D=.209-630E^2,&c=\sqrt{40/D}+\sqrt{21/D}+6.4+510E/D,\\
 D=.209-900E^2,&c=\sqrt{3/D}+\sqrt{4.14/D}+4.8+103E/D .
 \end{array}
\]
Use the three independent choices as before,
\(4.04I'_+\le3.03c^2E^2\).

### Recursion

On each interval \([l,u]\) of length 250 partitioning \([a,b]\)
use PSC3's polynomial
\[
 R(A,B,x)=(.99-8Bguq)x^2-8Aguq^{3/2}x,\qquad
 C=(P+10^{-14})/l .
\]
Initially \(P=4.04(.163)\). At each step \(ql>3000\), and
\(R(3.1,160,\sqrt{.0001q})>C\) gives \(J<.0001Q\) by
(1) and (6). Use the positive root of \(R(3.1,110,x)=C\)
as upper bound for \(E\). Check the displayed geometry and
selection bounds with this value and \(H\ge l\), then take
\(P=3.03c^2E^2\) with the upper bound and multiply both
endpoints by .45. After four recuts \(E\sqrt u<.067\).
The [MO3 conditional observation](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk)
has inversion bound \(2f\sqrt{14}(.067)^2/(1-g^2/4)^{3/2}<.015\).
The same orientation and degree argument as PSC3 applies
since the last radius-five windows remain inside, and
\(.222<.96(.45)\). This proves TSA3.

## TSA4. The added contact band

Use PSC4 for \(e\le1.5\cdot10^{-9}\). For the additional
band take an ordinary balanced planar maximizer at a right
contact with \(S'_r(A)\le S'_r(T)\) at fixed shapes.
Use the [PSC4 clipping and notation](THREE_CELL_PAIRED_SECTOR_CHANGES.md#psc4-contact-and-transfer)
with junction weight \(W\), regret and tilt bounded by
their maximum \(Y\), and \(d_0=36000e\).
Set \(\tau=.45\sqrt{d_0}<.0045\). The rim charge and the
pair charge are unchanged. The radius-\(\tau\) disks of
unpaired centers outside \(B_{.1}\) have radius above
\(50000e\), giving fraction .20 by the same winner table
from 200. The coefficient for this last charge is at most
\[
        \frac{1}{(\sqrt3/20-.0045)(.20)(.95)(.45)^2}<330 .
\]
This gives
\[
 W\le f^2+10^{-16}/h+2150Y/d_0 .
\]
The packing at radius 17900 still gives \(hW<.48/41500\).
Use the same six cross terms and the multiplier
\(1-10000h^2-10^{-55}\). The seam, mass and multiplier loss
are below \(4\cdot10^{-14}\), so PSC4 (9) holds with
\[
 \epsilon=4.1\cdot10^{-14}+\kappa h(W-f^2)+1000h^2W,\qquad
                          0<\kappa<.49 .
\]
The two translated tests at 1.8 and 4.5 again give
\(Y\le24\epsilon\) with slack at least \(10^{-15}\) in
the perimeter bound. The feedback coefficient is at most
\(24(.49+1000g)2150/36000<.71\), giving
\(Y<3.7\cdot10^{-12}\).

The weight outside the single possible survivor is below
\((10^{-16}+2150Y/36000)/h<\rho((.1,0))\). The .03 and .04
disk tests still give gaps at most .08 and .136 on \(B_1\)
and \(B_{4.51}\). Hence as in PSC4 there is exactly one
junction through radius 4.51, inside \(B_{.1}\). At radius
\(10^{-6}\ge400e\) the .54 slope from 200 gives area fraction
above .07. The projection length \(.035\cdot10^{-6}\)
exceeds \(2Y/.14\), and
\(\sqrt{2Y}(\sqrt{8.01}+\sqrt{2.33})<.000059\).
Thus [SRB5 (7)](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip)
again puts the junction within .00007. The wedge margins
\(2.5/r+2<4.51\) and \(2.5(\sqrt3/2-.01)-2>.136\)
allow [AS4](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
and PRJ2 as before. [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md)
gives the centered simplex with no network hypothesis.

By [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
this excludes strict and equality failures outside the orbit
in every admissible dimension. Now \(g^2/2=3.125\cdot10^{-18}\).
The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply, with no power width uniform up to one asserted.

## Checks and limitations

Run with assertions enabled and python-flint installed

    python3 check_three_cell_two_sided_anchors.py
    python3 check_three_cell_paired_sector_changes.py

See also the [supporting checks for PSC1–PSC4](THREE_CELL_PAIRED_SECTOR_CHANGES.md#checks-and-limitations).
The [directed arithmetic](check_three_cell_two_sided_anchors.py)
bounds the capped moments, the full area range, all refits
and the contact margins. These are internal scalar checks.
The geometric arguments and transfer require mathematical review.

The [open unrestricted interval](THREE_CELL_COVERAGE.md)
is \((.9335,1-3.125\cdot10^{-18})\). The estimate (1) removes
the small-cut hypothesis from the area comparison. The first
circle still requires an excess below .24 and the contact
argument still needs quantitative separation. In (5) the
linear density term of the replacement is still bounded by
its largest value even for three nearly equiangular spokes.
