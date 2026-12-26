# Crossing strips and angular comparison at Gaussian triple ties

Put \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2}\), let \(\phi,\Phi\)
denote the standard normal density and distribution, and put
\(f=\phi(0),\ \rho(x)=f^2\exp(-|x|^2/2)\). Use ordinary measurable
balanced Gaussian triples and the adjusted winner scores of
[STT1](THREE_CELL_SEPARATED_TRIPLE_TIES.md). Set
\[
 g=1.6\cdot10^{-12},\qquad a=700000,\qquad b=1150000.
\]

* **CSX1.** Two disks of radius \(.12s\) at distance \(s\) between
  centers, with all labels occupying at least a quarter of the
  squared radius in each, force ordinary tilt at least \(.021s\)
  in the midpoint disk of radius \(.68s\). This holds in every
  tripod frame for locally finite perimeter.
* **CSX2.** At an adjusted triple tie in \(B_{15.5}\) of a planar
  maximizer for \(0<e\le g\), the ordered unit cut touching the
  radius-\(H\) disk in noise coordinates satisfies
  \(K(H)\ge6fH-1300\) through \(H=1.8b\).
* **CSX3.** In this range all such ties are regular and distinct
  ties in \(B_{15.5}\) are more than \(665000e\) apart.
* **CSX4.** In every dimension \(d\ge2\), the regular simplex cylinder
  uniquely maximizes balanced Gaussian three-cell noise stability
  up to orthogonal maps, permutations and null sets for
  \[
                          1-1.28\cdot10^{-24}\le r<1 .
  \]
  The balanced low-influence voting bound follows at each fixed rate.

There are two separate uses of positivity. On each circle the
positive Gaussian form pays for comparing two different radial
slices. This saves the accumulated loss of making separate
one-dimensional cuts. At a contact, positive cross sections of
two winners force an actual exit on one of two families of lines.
This reduces the spacing needed to absorb the cost of junctions.

## CSX1. Exits on crossing lines

Use centered scores \(c_i\) of pair distance one, \(d_{il}=c_i-c_l\),
and inward normals \(\nu_{il}\) into cell \(i\). Ordinary tilt
\(T(U)\) integrates \(1-d_{il}\cdot\nu_{il}\) on interfaces in
\(U\), once per interface, with arclength measure.
For a unit direction \(u\) with \(d_{il}\cdot u\ge c>0\) for
both other labels \(l\), one has
\[
                (-\nu_{il}\cdot u)_+
                   \le (1-d_{il}\cdot\nu_{il})/(2c).
\]
Indeed \(|d_{il}-2cu|\le1\). By [TI1, slicing](THREE_CELL_TILT_INVERSION_COMPARISON.md#counting-reversed-pairs-along-lines),
the measure of lines with a downward jump of the indicator of
\(i\) in a disk is at most \(T/(2c)\).

Let the centers be \(p,q\). Choose \(n=d_{ij}\) within \(30^\circ\)
of \(q-p\), and the perpendicular \(v\) with
\(c_i\cdot v=c_j\cdot v>c_k\cdot v\). Use the orthonormal basis
\[
 u_i=(n+v)/\sqrt2,\qquad u_j=(-n+v)/\sqrt2 .
\]
Both directions have \(c=1/\sqrt2\) for their respective labels.
Write \(q-p=A u_i-B u_j\). Both coefficients are at least
\(s\sin(15^\circ)>.24s\).

Put \(t=.12s\). Project the \(i\)-part of the first disk normally
to \(u_i\), keeping only sections of positive length. The resulting
set has length at least \(.25t^2/(2t)=.125t\). Do the same for
the \(j\)-part of the second disk normally to \(u_j\).
If tilt in the midpoint disk were below \(.021s<\sqrt2(.125t)\),
both projections would retain positive measure after removal of all
lines with an exit in that disk and all exceptional slices.

Every two retained lines intersect strictly forward of both
starting sections since \(A,B>2t\). The intersection for the
two center lines is at distance \(s/2\) from the midpoint, and
the intersection moves by at most \(\sqrt2t\). Thus the sections,
intersections and intervening segments lie in the stated disk.
The intersections form a product of positive area. On almost every
row the product belongs almost everywhere to \(i\), and on almost
every column to \(j\), by absence of exits. This contradicts Fubini.
No connectivity or bound on the number of paths is used.

### What the winner equation can certify

There is also a local sufficient test for the six inversions in
[MO1 (1)](THREE_CELL_MOMENT_ORIENTATION.md#mo1-a-local-orientation-test).
On a chord each reversed pair for the indicator of \(i\) encloses
a downward jump. In observation units the integral of
\(\eta(y-x)=\exp(-(y-x)^2)/\sqrt\pi\) over \(x<z<y\) at one
jump \(z\) is \(1/(2\sqrt\pi)\). Take \(u=d_{ij}\), so
\(c=1/2\). Counting jumps with tangential density at most \(f\)
gives at a receiver \(p\)
\[
 D_{ij}\le \frac{2f}{\sqrt\pi}\frac{T(B_{5h}(rp))}{h}.
\]
Thus ordinary tilt at most \(.033h\) suffices for MO1 when the
three probabilities are at least .33.

The adjusted winner equation alone cannot force the inversion
test. Partition the plane into six consecutive equal sectors with
labels \(1,2,3,1,2,3\). On the circle modulo \(\pi\) each cell
is one arc. For \(0<r<1\) and nonzero receiver and source radii
the folded conditional angular kernel is proportional to
\(2\cosh(\kappa\cos\theta)\) with \(\kappa>0\). It decreases
strictly with circular distance through \(\pi/2\). Its integral
over a translated arc of half-length \(\pi/6\) decreases strictly
as the center moves from 0 to \(\pi/2\), by the difference of the
two endpoint values. Thus the nearest center wins, including
after radial integration. This is a balanced solution with zero
prices. At zero all probabilities equal \(1/3\), and antipodal
symmetry makes all first moments zero. By MO1 some test fails
in every frame. This example tests stationarity only.

## CSX2. Keeping the angular kernel at the geometric mean radius

Work at the proposed tie \(p\) in coordinates \(p+ex\), with
\(K(H)\) the unweighted ordered integral of disagreement for
pairs touching \(B_H\) with displacement density \(\phi_2\).
Use the local estimates of [MO3](THREE_CELL_MOMENT_ORIENTATION.md#the-first-comparison-disk)
through \(R=27b+1000\). Here \(gR<.0004,\ 16gR<.001\).
The three-ray bound still gives \(3(1-S_r(T))<1.5e\),
so the [STT replacement proof](THREE_CELL_SEPARATED_TRIPLE_TIES.md#a-replacement-bound-and-winner-disks)
applies. The unconditional [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md)
price span is below \(.30h\), giving the initial score above .331.
The log bounds in the [RTR1 area table](THREE_CELL_RADIAL_TRACE.md#winner-area-and-same-label-flux)
use \(t\ge130e\) and \(16(1+2.5/130)<17\), with the corresponding
coefficient six below norm five. For \(q\ge2900\) through \(R\)
the midpoint variation through displacement 32 is below \(16eq\)
and the global factor is below \(\exp(130)\) as in MO3.
Thus \(K(q)\le3.352q\) and supported improvement costs at most
\(120eq^2+10^{-99}\).

### Label mass on average

For \(500\le q\le1.8b\) sample \(s=q+u,\ t=q+v\) independently,
using density \(\eta\) restricted to \([-20,20]\) and normalized
by its mass \(m_0\). For any label let \(m_s\) be its angular
measure at radius \(s\) multiplied by **\(q\)**. We claim
\(\mathbb E m_s\ge.026q\), also true of the complement.
Above 3000 use [RSO2, radial probabilities](THREE_CELL_RADIAL_SORTING.md#radial-probabilities)
with the conversion \(q/(q+20)\).

For smaller radii RTR1 gives \(V_i(200)\ge.008(200)^2>100\).
Use [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
from 200 with \(l=.993,\ u=1.007,\ M=.411\). Then
\[
 c_0=(1.36l-.6(.0004)u\sqrt\pi)/3,\qquad
 \sqrt{V_i(q)}\ge c_0(q-200)/(2uM)>.54(q-200).
\]
The same-label flux is at least \(c_0\sqrt{V_i(q)}>.144q\).
As in RSO2, displacement beyond 20 costs below \(.001q\),
the local factor is below 1.001, reaching the disk from depth
\(z\ge0\) costs at most \(\Phi(-z)\), bounded by \(3\eta(z)\)
through two, and the remaining integral in depth is below .009.
Thus failure of the mass assertion would bound the flux by
\[
       .001q+1.001(1.04)(3(.026)+2\pi(.009))q<.144q ,
\]
using \((q+20)/q\le1.04\).

### A bound without a logarithmic loss

Put \(w=\sqrt{st}\). On the circle of radius \(w\) let
\(F_s,F_t\) be the binary indicators of our label at the two
radii pulled back by angle. Write
\[
 A(F,G)=\iint |F(x)-G(y)|^2
       f\exp[-w^2(1-\cos((x-y)/w))]\,dx\,dy
\]
with both variables in arclength. The kernel is positive
semidefinite by the exponential series in the inner product of
unit vectors. Hence \(A(F_s,F_t)\) dominates the mean of the
two self costs. The cross cost minus that mean in this
comparison is exactly the kernel form of \(F_s-F_t\).

Call \(s\) bad if \(m_s<9\) or \(2\pi q-m_s<9\), with indicator
\(b_s\). On a good slice both lengths at radius \(w\) exceed
eight since \(w/q\ge.96\). By the fixed-measure rearrangement
[DG0](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md) used in
[Heilman, proof of Lemma 6.1](https://arxiv.org/html/2306.03312v3),
the self cost is minimized by an arc. Only this one-set comparison
for positive exponent is needed. At lag \(z\) through eight in
absolute value the arc mismatch length is \(2|z|\), and the
kernel is at least \(\phi(z)\). The self cost is therefore at least
\(4\int_0^8 z\phi(z)\,dz>B=4f-10^{-12}\).

Independently, integrating the signed difference and using the
row mass through lag eight gives \(A(F_s,F_t)\ge.95|m_s-m_t|\).
Together these bounds give
\[
 A(F_s,F_t)\ge B(1-(b_s+b_t)/2)+(.95|m_s-m_t|-B)_+ .       \tag{1}
\]
For each bad \(s\) the conditional expectation of the last term
is at least \(.95(13-9)-B>B\), using the label or its complement.
This pays the entire averaged loss since the two bad probabilities
are equal. Summing over labels and dividing by two gives mean
ternary cost at least \(3B/2\).

The arclength Jacobian is exactly \(w^2=st\). The remaining
radial density is \(\phi(s-t)=\int\eta(s-q)\eta(t-q)\,dq\).
Restrict \(q\) to \([500,H-20]\) and both offsets to the
truncation window. Positivity gives
\[
         K(H)\ge m_0^2(3B/2)(H-520)\ge6fH-1300              \tag{2}
\]
for \(520\le H\le1.8b\), using \(1-m_0<10^{-170}\).
For smaller \(H\) the last lower bound is negative.

## CSX3. Separation at the larger noise scale

### One interval for the angular excess

Use [RSO2 (4)](THREE_CELL_RADIAL_SORTING.md#radial-probabilities)
only on \(L=[a-20000,b+20000]\), with \(D_q\) as in RSO1 (2).
For \(b+20020\le H\le1.8b\) keep (1) on its complement in the
integration in \(q\). These restrictions are disjoint in the
Gaussian factorization, even when the radii overlap. Hence
\[
 K(H)\ge6fH-1301-450\log\frac{b+20000}{a-20000}
             +\int_L c(q)D_q\,dq,\qquad
 c(q)=\frac{(1-80/q)m_0^2}{1+106/q}.
\]
Indeed \(1-c(q)\le187/q,\ 6f(187)<450\), and the \(10^{-27}\)
allowance in RSO1 costs less than one.

Repeat the [MO3 searches](THREE_CELL_MOMENT_ORIENTATION.md#the-first-comparison-disk)
with the same first two tests. For
\(B(q,T)=80+(2T+1+120gq^2)/(2f)\), the directed checks give
\[
\begin{split}
4.21(27b)-27b+58000 &<4.9(18b-350(27b)/40000),\\
B(q,40000)&<.014q,\qquad 9b\le q\le27b,\\
3.664q-3(1.8b)+58000 &<3.92(q-1.8b-200-350q/30000)
                     \qquad(9b\le q\le27b).
\end{split}
\]
As before, check the endpoints using convexity after division
in the second test. This gives a second radius
\(q_2\ge1.8b\) with filling length at most \(3q_2\).
Use [WT1](THREE_CELL_WINNER_TRACE.md#the-common-excess-budget)
for the integrated variation shortfall \(58000\) and dyadic
integrated peak deficit \(1350\). The third search, on
\([b+20100,1.8b-60]\), uses confidence .90 and exterior
allowance 500. The integral of exterior error is at most
\(45(1.8b)\) by [TRF (3)](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range)
with \(\gamma=.10\). Here
\[
 B(27b,30000)+58120
      <.72(.8b-20200-45(1.8b)/500-1350/.04).
\]
Thus some \(q_3\) has admissible error, variation below 3.72
and peak deficit at most .04. Each label occurs. A repeated
confident run adds at least .80 above the sum of ranges by
[RTR1](THREE_CELL_RADIAL_TRACE.md), which already contributes
at least \(3-2(.04)\). The resulting three radii give
\(K(q_3)\le2f(3q_3+B(1.8b,500))\).

Consequently \(\int_L D_q\,dq<K_0=3450\), since \(1/c<1.001\).
With \(\ell=|L|\), the integrated mismatch is at most
\(3\sqrt{\ell K_0}\) as in MO3, using \(1.5\sqrt{\ell/K_0}>11\).
The derivative cost in the [RSO2 variance change](THREE_CELL_RADIAL_SORTING.md#a-radius-with-small-error-on-both-sides)
is below 999. Including the tail gives a radius \(H\in[a,b]\)
with two-sided mismatch at most
\[
      2(1.001(3\sqrt{\ell K_0})+1000)/(b-a-40-K_0/.24)<.573 .
\]
For the apex test use (2) alone. The length deficit is at most
\((1300+2f(60)+5)/(2fa)+120gb/(2f)<.128^2/6\).
Hence the three jump directions sum to a vector of norm below
.128. The [WT1 correction](THREE_CELL_WINNER_TRACE.md#correcting-the-ray-directions)
starts at .256 and iterates \(z\mapsto.128/1.5+z^2\) eight times,
giving offset below \(.095H\). Thus [ACE1 (3)](THREE_CELL_ANGULAR_CENTROID_EXCESS.md#mixed-pairs)
gives mixed integral
\[
             I\le(.573+9f(.095)/\sqrt{1-.095^2})^2/4<.212.
\]

### Refitting and degree

Use [MO3 (6)](THREE_CELL_MOMENT_ORIENTATION.md#refitting) with
\(X=\sqrt J,\ E=X/\sqrt H,\ N=X/(gH^{3/2})\), where \(J\)
is the ordered relative cut of the splice. Take \(\sigma=.56\),
\(E_0=.0018,\ E_1=.00165\), stop at \(H<40000\) and maintain
\(E\le E_0,\ N\le3200\). The final support estimate of MO2
still gives 20.2 and 1700 by direct substitution for \(Q\ge40000\).
All parent radii satisfy this. The [WT2 (3)](THREE_CELL_WINNER_TRACE.md#directional-weight-and-support-interval)
directional estimate uses \(2gb<.00001\), weight below 1.001
and the same displacement tail. For the initial disk \(E<E_1\)
by \(4.04I<.857\) and
\[
 (.99-27.5(1700)gH)E_1^2>
       27.5(20.2)gH E_1+.857/H
\]
at the endpoints and concavity. Also \(E_1<3200ga\).

The first section fraction still exceeds .215, and
\(R=.99-27.5(1700)(1.01)gb>.90\). Thus the first coefficient
in MO3 fits 327, and subsequent binary cuts keep \(33+35000E\).
For a child of radius \(\sigma H\) we can test upper bounds
above \(10^{-8}\) on \(X'\) against
\[
        (X')^2\le628gH^{3/2}X'+B^2 E^2 ,
\]
using the slack from \(565/R\) to absorb the tail.

* For \(x=E_0\sqrt\sigma\), the first step obeys
  \(x^2>628gHx+(327E_1)^2/H\) by convexity at \(a,b\).
  Also \(628+327E_1/(ga^{3/2})<3200\sigma^{3/2}\).
* For later cuts \(B/\sqrt H<.21\) by testing 40000 and
  \(E_0/(3200g)\) with \(E\le\min(E_0,3200gH)\).
  Below the crossing use convexity in \(\sqrt H\), above
  it monotonicity. Then \(628+.21(3200)<3200\sigma^{3/2}\)
  and \(628g\sigma b+.21E_0<x\).

For the [STR3 sector estimate](THREE_CELL_STRIP_TRANSPORT.md#subsequent-scales)
discard fibers with either sorting error at least one.
By [RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md) these have length
at most \(20J\), and on the rest the integrated sum of squared
errors is at most \(20J\). For the specified outer label a
single error bounds its excess area on each remaining fiber.
Thus for \(22400\le H<187500\) the violating area divided by
\(H^2\) is at most
\[
 .032(500000/22400+20)(3200g(187500))^2
       +\sqrt{20(.032)}(3200g)<.008(.016)^2 .
\]
Above this range use RTR3 with \(E_0\). The height, slope, motion
and section tests of RSO3 apply since every radius exceeds 15500
and the cap is unchanged. This gives the sector error \(.0585H\),
apex offset below \(.068H\) and exclusion outside \(.136H\)
through \(.96H\) on every observation disk.

Finally \(X\le3200g(40000)^{3/2}=.04096\).
At each adjusted tie in the last \(.96H\) disk the actual
observation of deviation \(h\) gives probabilities above .33
and local inversions bounded by
\((1-g^2/4)^{-3/2}2f\sqrt{14}X^2<.015\), exactly as in
[MO3, final disk](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk).
All local degrees therefore agree and are regular. The absolute
degree is one by the [TRF1 test](THREE_CELL_TRANSVERSE_REFITTING.md#a-common-orientation-on-the-last-disk).
Since \(.136<.96\sigma\), uniqueness passes back through all the
disks and \(.96a>665000\).

## CSX4. Paying for junctions at a right contact

Use [MO4](THREE_CELL_MOMENT_ORIENTATION.md#mo4-transport-in-two-directions-at-a-right-contact)
for \(e\le6\cdot10^{-13}\). Otherwise take a balanced planar
maximizer satisfying \(S'_r(A)\le S'_r(T)\) at fixed shapes.
Use the same clipping radius \(a_0\in(15.40,15.41)\), junction
weight \(W=\sum_p\rho(p)\) through \(a_0+16h\), clipped
perimeter \(P\), mass distance \(m\), and \(P_*=3f/2\).
CSX3 gives regular junctions. The [STT2 loop, seam and multiplier bounds](THREE_CELL_SEPARATED_TRIPLE_TIES.md#from-separation-to-a-single-junction-at-a-contact)
apply with \(5.99\cdot10^{-13}<h\le g\). The missing-end
coefficient before division is at most \(3f\exp(256h)\) by
[RTR4](THREE_CELL_RADIAL_TRACE.md#rtr4-charging-actual-ends-at-a-right-contact).
Thus
\[
          P-P_*+12m^2\le\epsilon=.005h+1.21hW .
\]
The radius-329000 disks around the centers in noise units still
have disjoint pair families through displacement 32. By (2) each
contributes above \(.99(6f(329000)-1301)e^2\rho(p)\) after
the tail and midpoint correction. Hence \(hW<.48/775000\) by
the ray bound.

Use the polar frame of the clipping. By [CN1](THREE_CELL_CONDITIONAL_NORMALS.md)
and MO4 the first Hermite deficit \(D\), regret \(L\) and
traceless norm \(y\) satisfy
\(D\le200\epsilon/11,\ L\le14D,\ D=(2P_*-L)L-y^2\).
The [MR1](THREE_CELL_RATIO_REGRET.md) translated scores with
\(1.6y\le1.6\sqrt{2P_*14D}<.031\) give
\(L\ge(1.6-.07(1.6)^2)y^2-.00001h\) by the same Hessian
and clipping estimates as MO4. Hence \(D\ge.49L-.00001h\),
and \(Y=\max(L,P-P_*+L)\le40\epsilon\). Now
\(4\sqrt{2P_*40\epsilon}<.031\), so repeating with \(4y\)
gives \(D\ge.849L-.00001h\) and \(Y\le23\epsilon\).

### Deleting close pairs

Start at \(d_0=665000e\). At each separation \(d\) first
discard the rim beyond \(a_0-4d\). As in [STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md#deleting-close-pairs-and-paying-for-the-rim)
retain a maximal \(\min(2d,.004)\)-separated subset, repeating
to .004 and doing the rim discard there too. Its total weight
is below \(20000\exp(-15.38^2/2)/d_0<.001\) by the same
annular packing.

Each other deletion has a retained partner at distance
\(d\le s<\min(2d,.004)\). The two \(.12s\) disks satisfy
CSX1 by the RTR1 table, since \(16000e\le.12s\le.002\).
The midpoint disk lies within \(1.18s\) of the deleted center,
inside the clip, with density ratio above .92. The overlap at
one scale is below \((1+4(1.18))^2<33\) by disjoint radius-\(d/2\)
disks. Consequently the sum of the deleted weights over scales
is at most
\[
       \frac{2(33)Y}{.92(.021)d_0}<3500Y/d_0 .
\]
The last capped separation has no further pair charge.

At final separation put \(t=.00199\). At most one remaining
center lies in \(B_{2t}\). At the others the lowest linear label
costs at least \((\sqrt3-1)t\) throughout its radius-\(t\) disk.
The disks are disjoint with density ratio above .90 and area of
this label at least \(.25t^2\). Thus
\[
          W\le.161+(3500/d_0+8\cdot10^8)Y.
\]
Substitution returns a coefficient below .19 to \(Y\), giving
\(Y<6h\). The total weight outside the possible single survivor
is below \(.001+6(3500/665000+8\cdot10^8 g)<.041<\rho((1,0))\).
In particular there is at most one junction in \(B_1\).

### Location and conclusion

Since \(6g<1.2\cdot10^{-11}\), the [MO4 central transport](THREE_CELL_MOMENT_ORIENTATION.md#from-positive-area-to-a-long-segment)
applies with its original absolute budget. Indeed the radius-.03
area bound gives cost at least \(.05(.13)(.03)^2\rho((4.58,0))>6g\)
for a gap above .08 on \(B_{4.55}\). Hence a junction exists
in \(B_{.1}\) and all in \(B_{4.55}\) lie there. The starting
disk of radius \(10^{-6}\) still exceeds \(16000e\). Transport
first along the normal and then along the tangent through .34
as in MO4. This excludes gap .0000605 on \(B_{.1}\), locating
the unique junction within .00007. As in [MO4, isolation](THREE_CELL_MOMENT_ORIENTATION.md#isolation),
the .08 bound supplies the starting balls and wedges for the
[AS4 exterior propagation](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
and internal cut through radius 21. Only this exterior argument
is used. No two-step inequality is assumed. The isolated-junction
theorem [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) gives the simplex.

A strict or equality failure outside that orbit would give such
a nonsimplex maximizer by [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)
and [Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583).
Now \(g^2/2=1.28\cdot10^{-24}\). The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply as in MO4, with no power neighborhood asserted uniformly
up to one.

## Checks and limitations

Run with assertions enabled and python-flint installed

    python3 check_three_cell_crossing_strips.py
    python3 check_three_cell_moment_orientation.py

The [directed checks](check_three_cell_crossing_strips.py) cover
the new scalar inequalities. The [RSO list](THREE_CELL_RADIAL_SORTING.md#verification-and-scope)
checks inherited estimates at their original parameters. These are
internal checks. The analytic changes of range are given above.

The [unrestricted gap](THREE_CELL_COVERAGE.md) remains
\((.9335,1-1.28\cdot10^{-24})\). The first refit still requires
a small mixed integral. In (1) only the mass difference and the
sign of the kernel form were used. A quantitative lower bound on
that form for displaced arcs could control the mismatch across
radii used in the splice directly.
