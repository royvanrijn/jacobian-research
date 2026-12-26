# Orienting Gaussian triple ties from directional moments

Write \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2}\). For the application put
\[
 g=6\cdot10^{-13},\qquad a=1900000,\qquad b=3150000.
\]
Use ordinary measurable partitions and the adjusted winner scores of
[STT1](THREE_CELL_SEPARATED_TRIPLE_TIES.md). The first two estimates
also apply without stationarity or balance.

* **MO1.** At a planar Gaussian observation with all three probabilities
  at least .33, six local inversion integrals at most .015 force the
  first moments to have the orientation of the prescribed tripod.
  For compact modifications of that tripod the test holds whenever
  the ordered relative cut \(J\le .005\). At most \(600J\) failures
  can occur on disjoint observation disks of radius five.
* **MO2.** For changes supported on a disk of radius \(Q\ge50000\)
  in noise units, the changed area is at most
  \(20.2Q^{3/2}\sqrt J+1700QJ\).
* **MO3.** For \(0<e\le g\), all adjusted triple ties of a balanced
  planar Gaussian three-cell maximizer in \(B_{15.5}\) are regular
  and distinct ones are farther than \(1820000e\) apart.
* **MO4.** For every dimension \(d\ge2\), the regular simplex cylinder
  uniquely maximizes balanced three-cell Gaussian noise stability up
  to orthogonal maps, permutations and null sets for
  \[
                          1-1.8\cdot10^{-25}\le r<1 .
  \]
  The balanced low-influence voting bound follows at each fixed rate.

The key to MO1 is that every label occurs in two outer positions.
A conditional variance in one direction could be zero even at a
triple tie. The two directions have angle \(60^\circ\). Their
conditional variances together force a lower bound involving the
product of the two directional first moments. This rules out a
change of orientation without fitting the position of a tripod.
In particular, no smallness of the **total** relative cut is required
if the six local tests are available.

## MO1. A local orientation test

Write \(f=\phi(0)\) for the standard normal density at zero,
\(\eta(t)=e^{-t^2}/\sqrt\pi\) and \(c=1.59\). Use tripod vectors
\(c_i\) of pair distance one and zero sum. Let \(Z\) be a standard
planar Gaussian and set \(p_i=\Pr(Z\in A_i)\),
\(b_i=\mathbb E[Z1_{A_i}(Z)]\). Translate the observation to zero.
For each ordered pair \(i,j\), put \(n=c_i-c_j\) and choose a unit
perpendicular \(t\). On the chord at \(st\) of the radius-five disk,
write \(U_s(x)=1_{A_i}(st+xn)\). Define
\[
 D_{ij}=4\int\phi(s)
       \iint_{x<y}\eta(y-x)U_s(x)(1-U_s(y))\,dx\,dy\,ds ,      \tag{1}
\]
where both points must belong to that disk. Assume \(p_i\ge.33\)
and \(D_{ij}\le.015\) throughout. We prove that the linear map
\(c_i\mapsto b_i\), well defined since both triples sum to zero,
has positive determinant.

### A one-dimensional estimate linear in the inversion cost

Take a binary fiber \(U\) equal to an increasing step off a compact
set. Put \(m=\int U\phi,\ d=\int xU(x)\phi(x)\,dx\), and let \(E\)
be four times the inversion integral in (1) on the full line, with
no tangential weight. We claim
\[
                         d\ge c m(1-m)-2E .                    \tag{2}
\]
For a step at \(z\) we have \(\phi(z)\ge4f\Phi(z)(1-\Phi(z))\).
Indeed the difference is even, vanishes at zero and tends to zero
at infinity. On the positive axis its derivative has the sign of
\(4f(2\Phi(z)-1)-z\), strictly concave with positive initial
derivative and eventually negative.

Place the step at the Lebesgue mass-matching position \(z\). Let
\(u\) be the mass on either wrong side. By the reflected
[RSO1 (1)](THREE_CELL_RADIAL_SORTING.md#sorting-one-transition)
with kernel \(\eta\), \(E\ge4(.399)\min(u,.5)^2\).
Indeed on the square of side .5 the mean density is at least
\((1-7/24)/\sqrt\pi\) by the quadratic lower bound. If \(u\ge.5\),
use \(d\ge-f\) and \(f+c/4<2(.399)\).

Otherwise let \(m_0\) be the step probability. By concavity of
\(m(1-m)\), the increase in \(cm(1-m)-d\) from its step value is
at most the integral of the change in \(U\) against
\[
                    G(x)=[c(1-2m_0)-x]\phi(x).
\]
Its Lipschitz constant is below \(.8\) since
\(\sup|1-x^2|\phi(x)=f\) and \(f+c\phi(1)<.8\).
Its oscillation is below \(2\phi(1)+cf<1.2\).

Let \(X(v),Y(v)\), \(0<v<u\), be the increasing distance quantiles
of the left excess and right holes from \(z\). Replacing both by
\(v\) costs at most \(5.2E/4\). Indeed for \(X\ge v\),
\[
 \min(.8(X-v),1.2)\le5.2\int_v^X\eta(t)\,dt .
\]
This follows at length 1.5 by \(v\le.5\) and
\(5.2\int_{.5}^2\eta>1.2\), then by concavity for shorter lengths
and monotonicity for longer ones. The integrals for both quantiles
are covered by the same-side inversions alone as in RSO1.
With the quantiles replaced, the cost is at most
\(\int_0^u 1.6v\,dv=.8u^2\). Thus the increase is below \(2E\)
for \(E>0\), and is zero for a step. This proves (2). The bound
remains valid for large exchanged blocks, whose inversion cost
stays bounded while their Lebesgue mismatch grows without bound.

### Two projections of one indicator

Set \(x=b_i\cdot n\) and \(V_n=\mathbb E\operatorname{Var}
(1_{A_i}(Z)\mid t\cdot Z)\). Extend chords in (1) by zero on the
left and one on the right, and use the step at zero on empty
chords. This adds no inversions. Integrate (2) against \(\phi(s)\).
The error in restoring the original function lies outside radius
five. Since \(m(1-m)\) is 1-Lipschitz and the radial first moment
there is at most \((5+1/5)e^{-12.5}\), we have
\[
             x\ge cV_n-\epsilon,\qquad \epsilon=.0301 .
\]
Take the second direction \(n'=c_i-c_k\), \(k\ne i,j\), with
\(y=b_i\cdot n'\). Then
\[
               V_n+V_{n'}\ge\tfrac34 p_i(1-p_i)+xy .           \tag{3}
\]
To see this, project the centered indicator onto the functions of
each tangential coordinate. In degree \(l\ge2\) the two unit
Hermite polynomials have inner product \((t\cdot t')^l\) by the
Gaussian exponential generating function. The sum of the two
squared projections costs at most \(1+2^{-l}\le5/4\) times
that degree's energy by the two-vector Gram matrix. In degree
one the two conditional variances together contribute \(x^2+y^2\)
exactly. Subtract the higher-degree projections from twice their
energy to get (3), using
\(x^2+y^2-3|b_i|^2/4=xy\) since \(n\cdot n'=1/2\).
Consequently for every row
\[
 x,y\ge-\epsilon,\qquad x+y\ge A+cxy,\qquad A=.202 .           \tag{4}
\]
Here \(.33\le p_i\le.34\) and \(|b_i|\le f\) by the positive
part of a standard normal.

### Orientation and counting

By (4), \(x+y\ge A-c\epsilon f>0\). Thus each \(b_i\) is
nonzero and within a strict right angle of \(c_i\). Order the
\(c_i\) counterclockwise and lift the arguments of the \(b_i\)
using these deviations. If every successive increment, including
the wrap, is positive then the cyclic order is preserved. The
sum-zero relation puts the origin inside the triangle, since a
collinear triple would have a repeated direction. Hence the
determinant is positive.

Otherwise two successive directions have crossed or coincided.
Use the normal \(c_i-c_j\) as first axis and the outward tangent
parallel to \(c_i+c_j\) as second. The reference angles are
\(30^\circ,150^\circ\), so the crossed angles are both between
\(60^\circ\) and \(120^\circ\). Write
\(b_i=(x,u),\ b_j=(-z,v)\). Thus \(u,v>0,\ xv+zu\le0\).
Interchange the labels and reverse the first axis if needed to
have \(x\le0\). The other projection of \(b_i\) is
\(y=x/2+\sqrt3u/2\). Equation (4) gives
\(y\ge(A-x)/(1-cx)\ge A\), hence \(u\ge2A/\sqrt3>f/2\).
But \(u+v\le f\) by the third moment vector, so \(v<u\) and
\(z\le\epsilon\). For \(z\le0\) we already get \(v\ge2A/\sqrt3\).
For \(0<z\le\epsilon\) the other projection of \(b_j\) is at
least \(A-z\) by (4). In either case
\(u+v\ge 2(2A-1.5\epsilon)/\sqrt3>f\), a contradiction.

For a compact modification of the tripod use
[RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md#sorting-all-fibers-with-one-width-correction)
in each ray frame. Either order of the two labels uses one of
that frame's outer inversion energies. Thus \(D_{ij}\le
2f\sqrt{14}J\). This is below .015 at \(J=.005\). Summing
over disjoint disks counts a pair of points at most once per
ordered label choice. The sum over all disks and six choices is
at most \(6f\sqrt{14}J\). Among observations with \(p_i\ge.33\),
at most \(600J\) disjoint disks can fail the test. This also
proves the counting statement for a family of arbitrary size
by testing finite subfamilies.

## MO2. Retaining the width integral in the area estimate

Use [IL1 (2)–(4)](THREE_CELL_INTEGRATED_LAGS.md#the-tripod-increment)
and the maximum in [STR2](THREE_CELL_STRIP_TRANSPORT.md#str2-counting-large-sorting-errors).
With \(s>t,\ l=s-t\le1,\ \lambda=\sqrt3l\), write \(u\) for the
absolute center increment, \(v=|q_s-q_t|\) for the absolute change
of half-width and \(w=|q_s-(q_t-\lambda)_+|\). The positive
increment of \(\max(|c_s|,|q_s-q_Y(s)|)\) is at most
\(m=\max(u,w)\). For the centering and width slacks \(Z=C+W\)
we have
\[
 m\le\sqrt{Z/k(l)}+150Z,\qquad k(l)=.23e^{-2l^2}.              \tag{5}
\]
Indeed the entire inversion triangle in RSO3 (7a) has side \(w\)
in scaled coordinates, so
\[
 W\ge4\phi(l)\int_0^w(w-z)\phi(\lambda+z)\,dz .
\]
For \(m\le.1\) use the small increment proof of IL1. For
\(.1\le m\le.25\), \(v\le\lambda+w\) and
\(C\ge2\phi(l)\phi(\sqrt{v^2+u^2})u^2\) by symmetrization.
Together these estimates give
\(Z\ge .19 e^{-2l^2}m^2\), which implies (5).

For larger \(m\) we claim
\[
 Z\ge2\phi(l)\int_0^m(m-z)\phi(\lambda+z)\,dz .
\]
It suffices to treat \(m=u\). Put \(F(z)=\int\phi(h)|z+h|\,dh\).
Then \(C/\phi(l)=F(v+u)+F(v-u)-2F(v)\) decreases in \(v\ge0\)
for fixed \(u\), since it convolves the even decreasing density
\(2\phi\) with the symmetric triangular weight (integrate centered
intervals). For \(v\le\lambda\) take \(v=\lambda\) and keep the
positive-side triangle. For \(v>\lambda\), \(W/\phi(l)\) pays
twice the difference of \(F(v)\) from its tangent at \(\lambda\)
as in RSO3. The sum then dominates the difference from that
tangent at \(v+u\), which is at least the difference at
\(\lambda+u\). This proves the claim. Keep \(0\le z\le.25\)
where \(\phi(\lambda+z)>.62\phi(\lambda)\). Then
\(Z\ge .62(.25)e^{-2l^2}(m-.125)/\pi\), so \(150Z\) pays
\(m-.125\) and the square root pays .125.

Use IL1 (2) with \(M>.0265,\ \|a_{\rm lag}\|_\infty<2.7\).
By RSO3 (7a) the fibers with some sorting error above one have
length at most \(20J\). Charge the disk diameter there and use
Cauchy–Schwarz on the remaining capped lengths. As in STR2 the
sorted error is at most twice the maximum. Thus the changed area
is bounded by
\[
 2\sqrt{(2Q+1)^3J/(3(.0265))}
   +810(2Q+1)J+40QJ+\sqrt{80QJ}
 \le20.2Q^{3/2}\sqrt J+1700QJ .
\]
The support disk need not be centered on the vertex. Only the
length of its projection and its diameter enter the integration.

## MO3. From an annulus to a common orientation

### The first comparison disk

Fix an adjusted triple tie \(p\) in \(B_{15.5}\) and use coordinates
\(p+ex\). We give the changes in [RSO2](THREE_CELL_RADIAL_SORTING.md#rso2-a-common-annular-budget).
The parameters \(g,a,b\) here are those at the start of this note.
Through \(R=27b+1000\) we still have \(gR<.0004\) and
\(16gR<.001\). Thus the [WT1](THREE_CELL_WINNER_TRACE.md#the-common-excess-budget)
midpoint and price estimates, the [RTR1](THREE_CELL_RADIAL_TRACE.md#winner-area-and-same-label-flux)
area table and the flux proof of RSO2 apply. In particular
the midpoint variation at radius \(q\ge2900\) through displacement
32 is at most \(16eq\), the global bound is \(\exp(130)\),
\(K(q)\le3.352q\), and the disk improvement costs at most
\(120eq^2+10^{-99}\). The physical radii, exponent bounds and
the initial score above .331 are the inputs to those estimates.

Repeat the three searches in RSO2 with the same ranges relative
to \(b\), the same additive offsets and exterior allowances
\(40000,30000,400\). With \(B(q,T)=80+(2T+1+120gq^2)/(2f)\),
the margins used are
\[
\begin{split}
 4.21(27b)-27b+58000 &<4.9(18b-350(27b)/40000),\\
 B(q,40000)&<.014q\quad(9b\le q\le27b),\\
 3.664q-3(1.8b)+58000 &<3.92(q-1.8b-200-350q/30000)
                      \quad(9b\le q\le27b),\\
 B(27b,30000)+58120&<.4(.8b-20200-18(1.8b)/400-1350/.04).
\end{split}
\]
The second test uses convexity after division by \(q\) and the
third is affine with worst case \(9b\). The radial lower bound
RSO2 (5) keeps loss 11000. Thus on \(L=[a-20000,b+20000]\)
of length \(\ell\), the angular excess integrates to at most
\(K=14300>1.001(11000+2f B(1.8b,400))\).

If \(k\) of this budget is spent on \(D_q>.24\), the mismatch
integral in RSO1 (2) is at most
\(3\sqrt{\ell(K-k)}+11k\le3\sqrt{\ell K}\), since
\(1.5\sqrt{\ell/K}>11\). The cutoff derivative cost in RSO2
is below 2000, with the same 20000 margins. Consequently the
two-sided mismatch of RSO2 (7) for some \(H\in[a,b]\) is below
\[
        2(1.001(3\sqrt{\ell K})+2001)/(b-a-40-K/.24)<.70 .
\]
For the three jump directions the length deficit in RSO2 is
at most \((11000+2f(60)+5)/(2fa)+120gb/(2f)<.216^2/6\).
Hence the sum of those directions has norm below .216.
Use [WT1](THREE_CELL_WINNER_TRACE.md#correcting-the-ray-directions)
with \(1.216<\sqrt2\), starting with .432 and iterating
\(x\mapsto.144+x^2\) seven times. The vertex offset is below
\(.18H\). Thus [ACE1 (3)](THREE_CELL_ANGULAR_CENTROID_EXCESS.md#mixed-pairs)
gives mixed integral \(I<(.70+9f(.18)/\sqrt{1-.18^2})^2/4<.47\).

### Refitting

Use the splice, sector and recut construction in
[RSO3](THREE_CELL_RADIAL_SORTING.md#rso3-refitting-on-shorter-disks)
with \(X=\sqrt J,\ E=X/\sqrt H,\ N=X/(gH^{3/2})\).
Take \(\sigma=.56,\ E_0=.0018\) and stop when \(H<50000\).
All support disks in MO2 have radius at least 50000.
The estimate [WT2 (3)](THREE_CELL_WINNER_TRACE.md#directional-weight-and-support-interval)
is unchanged since \(2gb<.00001\), the local weight is below
1.001 and the tail through and past displacement 32 still fits.
Initially \(E<E_1=.00165\) by MO2 with \(Q=H\) and
\[
 (.99-27.5(1700)gH)E_1^2>
       27.5(20.2)gH E_1+1.90/H
\]
at \(a,b\), hence throughout by concavity. Here \(4.04(.47)<1.90\).

On the first cut call a half-unit cell bad if more than half of
it has some sorting error at least ten. By RSO3 (7a) the bad
cells total at most \(40J\). Excluding their 20-neighborhoods and
the failed center test in STR3 leaves fraction at least
\(D=.215<.225-.001-81(40)E_1^2\) of \(H\).
On good cells cap each error at one. The squared sum of the two
capped lengths integrates to at most \(40J\). Up to 11 the
excess costs at most \(220J\). As in
[WT2](THREE_CELL_WINNER_TRACE.md#large-errors-on-good-cells),
compare errors above 11 to the subset of length at least .25
where both are below ten. Each unordered pair is used at most
once. This costs \(4(1800)J\). Keeping the STR3 center and slope
terms gives first averaged mismatch at most
\[
 E\left[\sqrt{40/D}+\sqrt{271/D}+20+13520 E_1/D\right].
\]
On subsequent cuts use the WT2 binary estimates unchanged.

The next support radius is \(1.01H\). By MO2 and WT2 the square
coefficient is at least \(R=.99-27.5(1700)(1.01)gb>.90\).
Consequently
\[
 (X')^2\le(565/R)gH^{3/2}X'+B^2E^2+10^{-48},\qquad
 B=327\text{ initially, then }33+35000E .                      \tag{6}
\]
As in WT2 the \(10^{-49}\) tail is absorbed in the linear
coefficient when testing a positive upper bound for \(X'\).
More precisely use \(565/R<628\) before the tail and test
bounds above \(10^{-8}\), which suffices for every step below.
The first \(B\) dominates the bracket above times
\(\sqrt{3.03/R}\). The binary estimates used only .78 in the
denominator.

Maintain \(N\le4000,\ E\le E_0\). Initially \(E_1<4000ga\).
For \(x=E_0\sqrt\sigma\) the first step obeys
\(x^2>628gHx+(327E_1)^2/H\) by convexity at \(a,b\).
Also \(628+327E_1/(ga^{3/2})<4000\sigma^{3/2}\) by the linear
upper bound on the positive root. Later \(H\le\sigma b\), and
\(B/\sqrt H<.20\) by \(E\le\min(E_0,4000gH)\), testing
50000 and the crossing point by convexity in \(\sqrt H\).
Now \(628+.20(4000)<4000\sigma^{3/2}\) and
\(628g\sigma b+.20E_0<E_0\sqrt\sigma\).

The geometric checks of RSO3 still apply. In particular the
observation radii stay above 28000, and below 187500 one has
\[
 .032(500000/28000+240)(4000g(187500))^2
       +\sqrt{160000(.032)}(4000g)<.008(.016)^2 .
\]
Above that scale use \(E_0\) as in RTR3. These tests give the
sector error \(.0585H\) on \(B_{.984H}(p)\), vertex offset
below \(.068H\), and exclusion of ties outside \(B_{.136H}(p)\)
through radius \(.96H\). The section, motion and cap conditions
of RSO3 use the same \(E_0\) and larger minimum radii here.
For zero relative cut the splice is the tripod directly.

### The final disk

At termination \(X\le4000g(50000)^{3/2}<.027\).
At any adjusted tie \(p'\) in the final \(.96H\) disk, take
the exact conditional observation \(rp'+hZ\). In the splice
coordinates its center differs from \(p'\) in noise units by
at most \(8e\) and its scale is \(\alpha=h/e=\sqrt{1-e^2/4}\).
The radius-five observation disk is inside the actual part.
The splice probabilities are above .33 by the .331 posterior
bound and the tail. For the actual partition itself apply (1)
on the same disk. Changing variables in its three scalar
integrations and using \(\eta(z/\alpha)\le\eta(z)\) gives
\(D_{ij}\le\alpha^{-3}2f\sqrt{14}J<.015\).
The price-adjusted gradients are the actual first moments
times the positive factor \(r/h\). By MO1 every tie is regular
with the same orientation. The [TRF1 degree test](THREE_CELL_TRANSVERSE_REFITTING.md#a-common-orientation-on-the-last-disk)
has absolute degree one by the sector exclusion. Uniqueness
propagates through the nested disks, and \(.96a>1820000\).
This proves MO3.

## MO4. Transport in two directions at a right contact

For \(e\le2\cdot10^{-13}\) use [RSO4](THREE_CELL_RADIAL_SORTING.md#rso4-the-contact-estimate-with-local-strip-perimeter).
Otherwise consider a balanced planar maximizer with
\(S'_r(A)\le S'_r(T)\) at fixed shapes. Use the same clipping
radius in \((15.40,15.41)\), junction weight \(W=\sum_p\rho(p)\)
through another \(16h\), clipped perimeter \(P\), mass distance
\(m\) and \(P_*=3f/2\), with planar Gaussian density \(\rho\).
The missing ends still cost at most \(3f\exp(256h)\) before
division by \(1-10000h^2-10^{-55}\). The loop and seam estimates
of [STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md#from-separation-to-a-single-junction-at-a-contact)
apply since \(1.99\cdot10^{-13}<h\le g\). Thus
\[
 P-P_*+12m^2\le\epsilon=.005h+1.21hW .
\]
By MO3 the pairs through displacement 32 touching disks of
radius 905000 in noise units are disjoint between centers.
RSO2 (5) with the .99 weight factor gives a contribution
above \(2120000e^2\rho(p)\) per center. Thus \(hW<.48/2120000\).

Write \(D=P_*^2-W_1\) for the clipped first Hermite deficit.
By [CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and the polar bound
used in WT3, \(D\le200\epsilon/11,\ L\le14D\),
\(D=(2P_*-L)L-y^2\). Here \(L\) is the linear regret and
\(y\) the traceless coefficient in the polar frame.
First use the [MR1](THREE_CELL_RATIO_REGRET.md) translated scores
with parameter \(3y\le3\sqrt{2P_*14D}<.031\). Its Hessian is below
.14, so \(L\ge(3-.07(9))y^2-.00001h\), with the same clipping
error as WT3. Hence \(D\ge.77L-.00001h\) and
\(Y=\max(L,\mathcal T)\le25\epsilon\) for tilt
\(\mathcal T=P-P_*+L\). This allows \(4y\le4\sqrt{2P_*25\epsilon}
<.031\). Repeating the test with \(4y\) gives \(Y\le23\epsilon\)
as in RSO4.

Use the [RTR4 deletion estimate](THREE_CELL_RADIAL_TRACE.md#rtr4-charging-actual-ends-at-a-right-contact)
with \(d_0=1820000e\), cap .002 and final radius .00098 as in
RSO4. All winner area estimates hold since \(.42d_0>16000e\).
Thus
\[
 W\le .161+(42000/d_0+7\cdot10^9)Y .
\]
The coefficient returned to \(Y\) is below .76, giving
\(Y<20h\). This estimate alone allows several central junctions.

### From positive area to a long segment

On \(B_{4.55}\) a winner gap above .08 would cost at least
\(.05(.13)(.03)^2\rho((4.58,0))>20g\) by the radius-.03
area calculation in RSO4. The covering argument of STT2 on
the radius-.1 circle therefore produces a genuine junction
and all genuine junctions in \(B_{4.55}\) lie in \(B_{.1}\).

Suppose \(i\) wins at \(p\in B_{.1}\) and
\((c_j-c_i)\cdot p\ge.0000605\). Set \(n=c_i-c_j\) and let
\(v\) be the perpendicular with \(c_i\cdot v=c_j\cdot v>
c_k\cdot v\). The winning set in \(B_t(p)\), \(t=10^{-6}\),
has area at least \(.26t^2\) by RTR1. Its projection in the
\(v\) coordinate, counting only positive-length sections, has
length at least \(.26t/2\).

First move along \(n\). On any interface of \(i\) with another
label \(l\), the ideal inward normal \(d=c_i-c_l\) has
\(d\cdot n\ge1/2\). For the actual inward normal \(\nu\),
\[
                 (-\nu\cdot n)_+\le2(1-\nu\cdot d) .
\]
Indeed \(|d-n/2|\le1\). On \(B_{.101}\) the ordinary negative
variation along \(n\) is therefore at most \(2Y/.14<.26t/2\).
By the [TI1 slicing argument](THREE_CELL_TILT_INVERSION_COMPARISON.md#counting-reversed-pairs-along-lines)
some positive measure of the projected sections have an
\(i\)-point in the disk and no downward jump on the chord.
Consequently on such a section there is an interval of length
\(l_0=.000039\) of label \(i\) up to null sets, with \(j\)-over-\(i\)
gap above .000020 throughout. Start at a density point in the
small disk and go forward. The strict gap follows by subtracting
\(t+l_0\) from .0000605.

Now move this segment along \(v\) through \(S=.34\). Choose the
initial section among the positive measure family so that almost
every starting point is also a Lebesgue point on its \(v\)-line,
by Fubini. The gap stays constant on each such line.
On the swept rectangle the density is at least
\(\rho_0=f\phi(.101+S)\) and ordinary perimeter is at most
\(P_0=S+l_0+Y/\rho_0\) by the flux argument of RSO4 (8),
using opposite normals on both pairs of sides. This argument
uses interior traces, or exhaustion by smaller generic rectangles.
Integrating the line inequality of [STR1](THREE_CELL_STRIP_TRANSPORT.md#str1-strip-estimate)
over the initial segment gives
\[
 l_0\le \sqrt{2P_0Y/\rho_0}+Y/(\rho_0 S(.000020))<.000020 .
\]
Indeed the negative variation in direction \(v\) is bounded by
Cauchy–Schwarz against the tilt, and the term from the mean is
bounded by regret. This contradiction proves the gap test.

### Isolation

Every central junction has norm below \(2(.0000605)/\sqrt3
<.00007\). If two occur, their separation \(s_0\) lies between
\(1820000e\) and .00014. Use the [STT2 reversed pair estimate](THREE_CELL_SEPARATED_TRIPLE_TIES.md#deleting-close-pairs-and-paying-for-the-rim)
on this one pair. Both \(.42s_0\) disks have area above
\(.044s_0^2\) of every label by RTR1. The tilt in the midpoint
disk alone is at least
\(\rho((.30,0))(.044)^2s_0/.921^3>20h\), impossible.

The .08 bound on \(B_{4.55}\) starts [AS4](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
directly at its radius-two balls. For directions within .01 of
an axis and center radii from 2.5 through \(2.5/r\) these balls
lie in \(B_{4.55}\) with gaps at least
\(2.5(\sqrt3/2-.01)-2>.08\). The opposite label is absent
on each initial wedge at radii from 2 to 4.2 by the gap
\(\sqrt3|x|/2\). Thus the propagation and internal cut apply
as in STT2, excluding further junctions through radius 21 by
the price bound. Now [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md)
gives the simplex.

A failure including a tie outside the simplex orbit would
supply such a nonsimplex maximizer by
[AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583).
Since \(g^2/2=1.8\cdot10^{-25}\), this proves MO4.
The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply as in RSO4. There is no uniform neighborhood in the power
claimed up to correlation one.

## Evidence and remaining gap

With assertions enabled and python-flint installed run

    python3 check_three_cell_moment_orientation.py
    python3 check_three_cell_radial_sorting.py

The [directed arithmetic](check_three_cell_moment_orientation.py)
checks the new scalar margins. The [RSO replay list](THREE_CELL_RADIAL_SORTING.md#verification-and-scope)
checks inherited bounds at their original parameters. The changes
of range are proved above. These checks are internal.

The [unrestricted gap](THREE_CELL_COVERAGE.md) remains
\((.9335,1-1.8\cdot10^{-25})\). The orientation test uses only
local inversions. Its application here still bounds them by total
cut. A route past this restriction is to control the six integrals
at the ties directly from the winner equations. The initial
annular loss and the inverse spacing term in deletion also remain.
