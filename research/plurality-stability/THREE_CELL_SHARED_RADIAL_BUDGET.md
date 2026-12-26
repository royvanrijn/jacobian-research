# A shared radial budget for the Gaussian three-cell comparison

Let \(r\) be the correlation, \(e=\sqrt{2(1-r)}\) and
\(h=\sqrt{1-r^2}\). Write \(\phi,\Phi\) for the standard normal
density and distribution, \(f=\phi(0)\), and \(\rho\) for the
standard planar density. Put
\[
                 g=10^{-11},\quad a=310000,\quad b=510000 .
\]
Use ordinary measurable balanced Gaussian triples and the adjusted
winner scores of [STT1](THREE_CELL_SEPARATED_TRIPLE_TIES.md).

* **SRB1.** On an annulus with the angular mass and excess bounds
  below, a single three-arc trace has two-sided mismatch below .554
  at full radial variance. The same angular energy controls both
  independent half-variance inputs.
* **SRB2.** For a change of a Euclidean tripod supported in a disk of
  radius \(Q\ge22500\), the changed area is at most
  \(15.4Q^{3/2}\sqrt J+960QJ\) in terms of the unit ordered relative
  cut \(J\). For the Gaussian splices below the area penalty in
  the cut comparison is at most \(13.4e\) per unit area.
* **SRB3.** At any adjusted triple tie in \(B_{15.5}\) of a planar
  maximizer for \(0<e\le g\), there is a tripod fit on a disk of
  radius \(H\in[a,b]\) in noise units with mixed integral \(I<.124\).
* **SRB4.** In this range the adjusted triple ties in \(B_{15.5}\)
  are regular and distinct ties there are farther than \(296000e\)
  apart.
* **SRB5.** In every dimension \(d\ge2\), the regular simplex cylinder
  uniquely maximizes balanced three-cell Gaussian noise stability
  up to orthogonal maps, permutations and null sets for
  \[
                          1-5\cdot10^{-23}\le r<1 .
  \]
  The balanced low-influence voting bound follows at each fixed rate.

The central observation is that angular disagreement is a constant
minus a squared norm. Averaging the labels over two independent
radial steps loses at most the sum of the two conditional variances
in that norm. The loss is charged before converting squared error
to mismatch length. For the weighted comparison a separate
cancellation occurs when the two endpoint changes are kept together.
At a contact we use the whole distribution of gaps across a strip
to locate the surviving junction.

## SRB1. Two radial steps in one angular form

For angle-dependent label vectors \(F,G\) in the probability
simplex, set
\[
 J_R(F,G)=R^2\iint f e^{-R^2(1-\cos(\theta-\omega))}
       (1-F(\theta)\cdot G(\omega))\,d\theta\,d\omega ,
 \qquad J_R(F)=J_R(F,F)
\]
on the circle of angles of length \(2\pi\). For a random vector
profile \(F\) this gives
\[
 J_R(\mathbb EF)-\mathbb E J_R(F)
      =\mathbb E\|F-\mathbb EF\|_R^2 ,
\]
where the kernel with the displayed factor \(R^2\) defines the
positive semidefinite form by the exponential series. For
\(F=F(U,V)\) symmetric in two independent identically distributed
variables, orthogonality of its two centered conditional means
gives
\[
 J_R(\mathbb EF)\le
           2\mathbb E J_R(\mathbb E[F\mid U])-\mathbb E J_R(F).
                                                               \tag{1}
\]
Indeed the total variance dominates twice the variance of one
conditional mean. The slack is exactly the squared norm in mean
of \(F-\mathbb E[F\mid U]-\mathbb E[F\mid V]+\mathbb EF\).

Let \(A_s\) be the unit label vector on the circle of radius \(s\)
about the chosen center. Use independent \(U,V\) with density
\(\eta(u)=e^{-u^2}/\sqrt\pi\) restricted to \([-20,20]\) and
renormalized, and \(p_x=\mathbb E A_{x+V}\). Suppose on
\(L=[a-20,b+20]\) each coordinate of \(p_x\) has integral at
least \(.04x\) in length at radius \(x+20\). Assume
\[
 D(x)=(1+106/x)J_{x+20}(p_x)+10^{-27}-6f,\qquad
                  \int_L D(x)\,dx<3070 .                       \tag{2}
\]
The kernel dominates \(\phi\) of shorter arc distance. Thus
\(D\ge0\) by [RSO1 (2)](THREE_CELL_RADIAL_SORTING.md#sorting-on-a-circle).
Choose \(q\in[a,b]\) with \(\mathbb E D(q+U)<3070/(b-a)\)
by Fubini, and put \(R=q+40,\ F=A_{q+U+V}\). Then
\[
 M=\mathbb E J_R(p_{q+U})\le (1+40/a)^2(6f+3070/(b-a)),
\]
since \(R\ge q+U+20\), so only the arclength factors increase.

### Slices missing a label

Fix \(U\), let \(m\) be the length at radius \(R\) of a label
of \(F\), and call this label deficient if \(m<9\) or
\(2\pi R-m<9\). The conditional means of both lengths are at
least \(.04(a-20)\). Write \(b_i\) for the conditional probability
of deficiency for label \(i\). Use [CSX2 (1)](THREE_CELL_CROSSING_STRIPS.md#a-bound-without-a-logarithmic-loss)
with both angular scales equal to \(R\). In detail the binary self
cost on a nondeficient slice is at least \(B=4f-10^{-12}\)
by the fixed-measure rearrangement [DG0](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md)
in [Heilman, proof of Lemma 6.1](https://arxiv.org/html/2306.03312v3)
and the lags through eight. For two independent conditional
copies the binary cross cost is at least the mean of the self
costs, and also at least \(.999|m-m'|\) by the row integral.
One may therefore add \((.999|m-m'|-B)_+\) to the mean of the
**truncated** lower bounds \(B1_{\rm nondeficient}\).
Conditional on a deficient first copy, the expected addition
is at least \(.999(.04(a-20)-9)-B>B+10000\).
Sum the three binary comparisons and divide by two. With
\(B_0=6f-2\cdot10^{-12}\) this proves
\[
 J_R(p_{q+U})\ge B_0+5000\sum b_i,\qquad
 \mathbb E[J_R(F)\mid U]\ge B_0-(B/2)\sum b_i .
\]
This handles arbitrary individual slices, including monochromatic
ones. Thus (1) gives \(J_R(\mathbb EF)\le2.001M-1.001B_0\).

Apply the RSO1 mark and sorting proof to this last profile on
the radius-\(R\) circle. Use \(a-20\) in the lower mass and
mark denominator, since every mean length is at least
\(.04(a-20)\). The mark factor is bounded by
\(2.53/(.04(a-20)-48)<106/(a-20)\). The rest of that proof
uses only the circumference and the row tail. Consequently the
sorting excess is below .034, giving a three-arc trace \(T\)
with expected mismatch length at most \(3\sqrt{.034}\).
The untruncated sum of the two displacements has density \(\phi\).
On \(|t|\le20\) one has \(q+t\le R\), and the omitted probability
of either displacement outside its window costs at most
\(4\pi b e^{-400}\) in mismatch. Hence
\[
 \int_{-20}^{20}\phi(t)
 \int_{\partial B_{q+t}}1_{\{A\ne T\}}\,ds_{\rm arc}\,dt<.554.  \tag{3}
\]
The trace is extended radially. This proof uses neither regularity
nor convexity of the cells.

## SRB2. The weighted cost of a comparison

### The two endpoint changes

Use [WT2 (3)](THREE_CELL_WINNER_TRACE.md#directional-weight-and-support-interval)
in coordinates of unit noise, centered at a proposed tripod vertex
\(o\) within \(2b\) of the tie. Let \(Y\) denote the comparison
tripod, \(U\) the splice retaining the partition on the comparison
domain and \(Y\) elsewhere. The changed set \(\{U\ne Y\}\) has
area \(m\) and lies in \(B_{2b}(o)\). Write \(J\) for its ordered
relative cut against \(Y\), and \(I\) for the [TRF (2)](THREE_CELL_TRANSVERSE_REFITTING.md)
mixed integral on crossing pairs up to displacement 20, both
points differing from \(Y\). We claim
\[
                      .99J\le13.4e m+4.04 I+10^{-49}.          \tag{4}
\]

Normalize the physical midpoint density at the vertex and project
its argument to the disk of radius \(4b\) in noise coordinates as
in WT2. This weight is between .99 and 1.001, with no projection
on relevant pairs of length through 32. For those pairs let \(x\)
have the higher endpoint weight, \(y=x+z\) the lower one and
\(d\) their weight difference. Write \(i,j\) for the splice
labels there, \(k,l\) for the reference labels, and \([i,j]\)
for \(1_{i\ne j}\). As in [EP2](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md#a-relative-estimate-for-reflection-invariant-midpoint-weights)
integrate the unweighted comparison on upper level sets of the
endpoint weight, using the reference outside each set. Every
such relative cut is nonnegative, and levels through .99 give
the full \(J\).

When using the arithmetic mean of the endpoint weights on the
original pair, the difference from the layer integral is
\[
       (d/2)([i,j]+[k,l]-2[i,l])
                \ \ge\ -(d/2)([i,k]+[j,l]).
\]
This follows by comparing each of the first two terms to
\([i,l]\) separately. For \(n\) the physical vertex direction
(arbitrary at zero), the gradient formula in WT2 gives
\(d\le e(15.8|n\cdot z|+.001|z|)\). The midpoint differs
from the mean by at most \(.001e|z|\), by Taylor along the
segment since the weight Hessian has norm below \(300e^2\).
Integration over ordered pairs therefore costs at most
\[
             em(15.8(2f)+.005\sqrt{\pi/2}).
\]
The mixed term and tails are as in WT2. In particular
\(4gb\le.000021\), the full weight is below \(\exp(130)\),
and terms omitted beyond displacements 20 for mixed pairs
and 32 for projection fit the stated tail.

For the volume cost let \(D\) be total variation distance of
the changed mass vector from balance. It is below \(1/3\)
by the physical disk area. A change of masses is a sum of
transfers from losing labels to gaining ones with total size
\(D\). Thus the mass vector is a convex combination of balance
and the vectors obtained by moving \(1/3\) from one label to
another, with total endpoint weight \(3D\).
By [VV8](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md) and
[ILC2–ILC3](THREE_CELL_INTERNAL_CUT.md), the stability gain
is at most \(3D(N_T-F_r(1/3))<.60eD\), by the three-ray
bound and the binary halfspace formula with quantile below
.431 in magnitude. The marginal density ratio is below 1.01,
so this costs at most \(.61em\) after normalization. The
[AG1 expansion](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md) proves (4).

### Integrating the large increments with their lag dependence

Use the notation of [MO2](THREE_CELL_MOMENT_ORIENTATION.md#mo2-retaining-the-width-integral-in-the-area-estimate)
for a compact change of a Euclidean tripod. In a ray frame put
\(u=|c_s-c_t|,\ v=|q_s-q_t|\) for the absolute center and
half-width differences, \(l=s-t>0,\ \lambda=\sqrt3l\),
\(w=|q_s-(q_t-\lambda)_+|\), \(m_0=\max(u,w)\).
For centering and width slacks \(Z=C+W\), throughout \(0<l\le1.35\)
one has
\[
 m_0\le \sqrt{\pi e^{2l^2}Z}+24 e^{2l^2}Z .                    \tag{5}
\]
Here and in exponential factors \(e^x\) denotes the exponential.
Indeed the inversion triangle and the symmetrized centering
estimate of MO2 hold at every lag. For \(m_0\le d=.25\),
using \(v\le\lambda+w\), they give
\(Z\ge\exp(-2l^2-\lambda m_0-m_0^2)m_0^2/\pi\).
The resulting shortfall of the square root is at most
\((\lambda+d)m_0^2/2\), covered by the linear term.
For \(m_0\ge d\) use the MO2 tangent comparison
\[
 Z\ge2\phi(l)\int_0^{m_0}(m_0-z)\phi(\lambda+z)\,dz .
\]
Keeping \(0\le z\le d\) gives
\(Z\ge \exp(-2l^2-\lambda d-d^2/2)d(m_0-d/2)/\pi\).
The square root pays \(d/2\) and the linear term pays the rest.

The positive increment of \(\max(|c_s|,|q_s-q_Y(s)|)\)
is at most \(m_0\) by the clipping in [QJ8](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md).
Use [IL1 (2)](THREE_CELL_INTEGRATED_LAGS.md#il1-from-increments-to-a-pinned-estimate)
with \(k(l)=\exp(-2l^2)/\pi,\ L=1.35,\ M=\int_0^L l^2 k(l)\,dl>.046\).
The product of \(lk(l)/M\) with the linear coefficient in (5)
is just \(24l/(\pi M)\). The total integral of the slacks over
positive lags is bounded by \(J\) as in [RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md).
Use the same estimate there on the two outer sorting errors,
charging the disk diameter if either reaches one. As in MO2,
for support in any radius-\(Q\) disk with \(Q\ge22500\), this gives
\[
 m\le 2\sqrt{(2Q+L)^3J/(3M)}
       +2(2Q+L)\frac{24L}{\pi M}J+40QJ+\sqrt{80QJ}
 \le15.4Q^{3/2}\sqrt J+960QJ .                                \tag{6}
\]

## SRB3. Finding the comparison circle

Work in coordinates \(p+ex\) at the proposed tie \(p\).
Use \(K(q)\) for the ordered unweighted unit Gaussian cut touching
\(B_q\), and the smoothed variation \(P(B_q)\), circular variation
\(V(q)\) and peak deficit of [RTR1](THREE_CELL_RADIAL_TRACE.md).
We detail the changes to [CSX2–CSX3](THREE_CELL_CROSSING_STRIPS.md).

### The outer radii

Through \(R=36b+1000\) the physical radius is below .0004.
The unconditional [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md)
prices, initial posterior above .331 and [STT replacement estimate](THREE_CELL_SEPARATED_TRIPLE_TIES.md#a-replacement-bound-and-winner-disks)
apply by the same three-ray and halfspace bounds as in CSX2.
In the RTR1 table the log bounds use physical radius at least
\(130e\), norm at most 16 and coefficient 17, or six through
norm five. For \(2900\le q\le R\) the midpoint variation
through displacement 32 is below \(16eq<.003\) by the Gaussian
exponent. Thus the [TRF1 disk comparison](THREE_CELL_TRANSVERSE_REFITTING.md)
gives \(K(q)\le3.364q\) and improvement at most
\(120eq^2+10^{-99}\), by the constant fills and then flattening
two cuts of cost at most \(3.364q\). In [WT1](THREE_CELL_WINNER_TRACE.md#the-common-excess-budget)
replace \(8.05,4.27,4.21\) by \(8.08,4.28,4.22\) respectively.
The same inner shell of width three has area above \(.15q\)
of each label by the RTR1 flux. The dyadic integrated peak
deficit is at most \(2(3(8.08)+9(8.56))/.15<1360\).
Thirteen intervals from 3000 suffice, so the integrated variation
shortfall from three is below 58000. By [TRF (3)](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range)
the exterior error integrates to at most 350 or 26 times
the upper radius at confidence .99 or .83 respectively.

Put \(B(q,T)=80+(2T+1+120gq^2)/(2f)\). As in WT1 a straight
filling of length \(kq\) with at most four jumps and exterior
error at most \(T\) gives both \(K(q)/(2f)\) and
\(P(B_{q-40})\) at most \(kq+B(q,T)\).
Write \(w=1.8b\).

1. On \([11b,36b]\) use confidence .99 and \(T=35000\).
   The variation bound \(4.22(36b)-36b+58000\) is below
   \(4.9(25b-350(36b)/T)\). Choose \(q_1\) of variation below
   4.9 with \(k\le3.65\) by the four-jump filling.
   Here \(B(q,T)<.04q\) by convexity after division by \(q\).
2. On \([w,q_1-50]\) keep confidence .99 and take \(T=26000\).
   The variation is at most \(3.69q_1-3w+58000\), below
   \(3.92(q_1-w-200-350q_1/T)\) by the two endpoint tests.
   Thus some \(q_2\) has fewer than four jumps and \(k\le3\).
3. If \(q_2>4b+50\), repeat on \([w,4b]\) at the same confidence
   and allowance. The positive variation excess above three
   integrates to at most \(B(36b,T)+58120\), below
   \(.92(4b-w-200-350(4b)/T)\). This provides a replacement
   \(q_2\), so in either case we have \(q_2\le4b+50\).
4. On \([b+100,w-60]\) use confidence .83 and allowance 230.
   The corresponding upper bound \(B(4b+50,26000)+58120\)
   is below \(.58(w-b-200-26w/230-1360/.04)\).
   Choose \(q_3\) with variation below 3.58 and peak deficit
   at most .04. Every label occurs and a repeated confident
   label would add .66 to a sum of ranges at least \(3-.08\)
   by RTR1. Thus \(K(q_3)\le2f(3q_3+B(w,230))\).

The excess bounds in the last two searches subtract three times
the available disk radius \(q_2-40\) and add the entire shortfall.
They require no lower bound for variation on the rejected radii
other than that integrated shortfall.

### Using the full angular kernel

Through \(w+1000\) we again have \(16g(w+1000)<.001\).
The mass estimate of [RSO2](THREE_CELL_RADIAL_SORTING.md#radial-probabilities)
and the [CSX2](THREE_CELL_CROSSING_STRIPS.md#label-mass-on-average)
extension down to 500 therefore apply. In particular
\(K(H)\ge6fH-1300\) for \(H\le w\). In the Gaussian
factorization for \(K(q_3)\), instead keep the excess (2)
on \(L\). Indeed for radii \(s,t\) within 20 of \(x\) we have
\(st\ge(1-80/x)(x+20)^2\) and
\[
 e^{-st(1-\cos\theta)}\ge e^{-(x+20)^2(1-\cos\theta)} .
\]
Thus RSO2 (4) holds for the full form \(J_{x+20}(p_x)\).
Off \(L\) keep the CSX2 estimate at the geometric mean radius.
The contribution of \(D\) has multiplier
\((1-80/x)(\int_{-20}^{20}\eta)^2/(1+106/x)\ge1-187/x\).
It follows that
\[
 \int_L D<1.002\left(1301+450\log\frac{b+20}{a-20}
                              +2f B(w,230)\right)<3070 .
\]
This proves (2). Take \(H=q\) from SRB1.

For the three jump directions \(y_i\) put \(k(z)=\sum|y_i-z|\).
The exterior error is at most \(1.26(.554)\) by (3) and the
normal tail ratio. As in [RSO2](THREE_CELL_RADIAL_SORTING.md#a-radius-with-small-error-on-both-sides)
comparison from \(Hz\) to the cut lower bound gives
\[
 3-\min k\le(1300+2f(60)+5)/(2fa)+120gb/(2f)<.75(.092)^2 .
\]
Testing \(\sum y_i/3\) gives \(|\sum y_i|<.3\), hence the
minimizer is interior by [WT1](THREE_CELL_WINNER_TRACE.md#correcting-the-ray-directions).
At this minimizer \(z\) the outward directions \(d_i\) form a
regular triple, so the sum of the three lengths equals
\(\sum_i\sqrt{1-(d_i^\perp\cdot z)^2}\le3-3|z|^2/4\).
Thus \(|z|<.092\). Also \(\sum|d_i^\perp\cdot z|\le2|z|\)
by zero sum. In [ACE1 (3)](THREE_CELL_ANGULAR_CENTROID_EXCESS.md#mixed-pairs)
use this sum of line distances and radii between \(H-20\)
and \(H+20\). The integrated swept length is at most
\(4.01 f(.092)/\sqrt{1-.092^2}\), using the angular derivative
there and \(\int |t|\phi(t)\,dt=2f\). The product of the
one-sided errors is at most
\[
                I_{\rm upper}=
  \tfrac14(.554+4.01 f(.092)/\sqrt{1-.092^2})^2<.124 .
\]
This bounds \(I\) for the tripod with vertex \(Hz\).

## SRB4. Recutting the splice

Use [CSX3](THREE_CELL_CROSSING_STRIPS.md#refitting-and-degree)
with \(X=\sqrt J,\ E=X/\sqrt H,\ N=X/(gH^{3/2})\).
Take \(\sigma=.56,\ E_0=.0018\), stop at \(H<22500\),
and maintain \(E\le E_0,\ N\le1300\). Initially apply (4)
and (6) on the radius-\(H\) support disk, using
\[
 (.99-13.4(960)gH)E_0^2>13.4(15.4)gH E_0+.502/H .
\]
Check \(a,b\) and use concavity, with \(4.04(.124)<.502\).
Also \(E_0<1300ga\).

### Large deviations of a full fiber

Use [TRF (9)](THREE_CELL_TRANSVERSE_REFITTING.md#a-smaller-comparison-from-three-independent-cuts)
on the first cut. For two fibers in a half-unit cell write
\(\delta_i\) for the two outer mismatch lengths and \(S_i\)
for their sorting slacks. By [QJ12](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#the-sorting-and-centering-slacks)
before restriction of normal displacements,
\[
 |\delta_i(s)-\delta_i(t)|\le S_i/\phi(l)+2(u+v+2f).
\]
Here \(u,v,l\) are as in (5), ordering the pair so \(l>0\).
Indeed the pointwise sorting slack dominates the difference
of errors minus twice the distance of the shift to its matching
value, of magnitude at most \(u+v\). Integrate over all shifts.
For \(l\le.5\), the MO2 tangent comparison restricted to
\(0\le z\le1\) gives \(m_0\le1+9Z\), since
\[
 2\phi(.5)(\Phi(1+\sqrt3/2)-\Phi(\sqrt3/2))>1/9 .
\]
Use \(u+v\le2m_0+\sqrt3/2\). Thus the difference is at most
\(3S_i+36Z+8\).

As in [MO3](THREE_CELL_MOMENT_ORIENTATION.md#refitting) discard
half-unit cells with some error at least ten on more than half
their length, and exclude their 20-neighborhoods in selecting
the section. The remaining fraction exceeds
\(D=.213<.224-3240E_0^2\). The capped sum at one has squared
integral at most \(40J\) by RSO3 (7a). Excess up to 18 costs
at most \(360J\). Compare points with an error above 18 to
the subset of length at least .25 on their cell where both are
below ten. Each unordered pair is used at most once. Summing
the two bounds just proved costs at most \(4(72)J\) for the
remaining excess.

For the center terms in [IL2](THREE_CELL_INTEGRATED_LAGS.md)
use the bound \(\sqrt{33Z}+150Z\) from MO2 at lags through
one. The same chain factor \(C=2\sum_{j=1}^{20}j^3\phi(j-1)\)
has \(33C<271,\ 150C<1240\). Including the slope, each averaged
mismatch in the first recut is at most
\[
            E\left(\sqrt{40/D}+\sqrt{271/D}+20+1900E_0/D\right).
\]
The following cuts use the unchanged [WT2 binary estimate](THREE_CELL_WINNER_TRACE.md#large-errors-on-good-cells).

### Induction and terminal orientation

The new support radius is \(1.01H\). Thus the square coefficient
in (4) after (6) is at least \(R=.99-13.4(960)(1.01)gb>.92\).
By the TRF mixed product bound (three quarters of the squared
mismatch bound), we can test upper bounds above \(10^{-8}\)
for the next \(X'\) against
\[
 (X')^2\le230gH^{3/2}X'+B^2E^2,\qquad
 B=160\ \text{first},\quad B=33+35000E\ \text{later}.
\]
Indeed \(160\) dominates the bracket times \(\sqrt{3.03/R}\).
The slack between \(210/R\) and 230 absorbs the tail in (4).

* With \(x=E_0\sqrt\sigma\), \(x^2>230gHx+(160E_0)^2/H\)
  by convexity at \(a,b\). Also
  \(230+160E_0/(ga^{3/2})<1300\sigma^{3/2}\).
* For later parents \(B/\sqrt H<.29\) by testing 22500 and
  \(E_0/(1300g)\) with \(E\le\min(E_0,1300gH)\), using
  convexity in \(\sqrt H\) below the crossing. Then
  \(230g\sigma b+.29E_0<x\). For \(n=1300\) use the quadratic
  directly, \(n^2\sigma^3>230n\sigma^{3/2}+(.29n)^2\).

The section and motion tests of [RTR3](THREE_CELL_RADIAL_TRACE.md#rtr3-closing-the-induction)
use parent radii at least 15500 and the same cap \(E_0\).
Every observation radius is at least 12600. The sector height
test there applies. The violating area divided by \(H^2\) is
bounded as in CSX3 by
\[
          .032(500000/H+20)E^2+\sqrt{20(.032)} E/H .
\]
Through \(H=18750\) use \(E\le1300g(18750)\) and \(E/H\le1300g\)
to get less than \(.008(.016)^2\). Above that radius use \(E_0\)
and the same bound on \(E/H\) to get less than \(.03(.016)^2\).
Indeed at a winner and radius \(t\ge300\) in noise units within
the physical range .0004 the CSX2 area argument from 200 gives
area above \(.54^2(t-200)^2\ge.03t^2\).
The sector error \(.0585H\), vertex offset \(.068H\) and annular
exclusion outside \(.136H\) through \(.96H\) follow as in CSX3.

At termination \(X\le1300g(22500)^{3/2}=.043875\).
Use [MO3, final disk](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk).
The true observation at any adjusted tie in the last \(.96H\)
disk has probabilities above .33 and local inversions bounded
by \(2f\sqrt{14}X^2/(1-g^2/4)^{3/2}<.015\).
All local degrees are regular and have one sign by MO1.
The absolute degree is one by [TRF1](THREE_CELL_TRANSVERSE_REFITTING.md#a-common-orientation-on-the-last-disk).
Since \(.136<.96\sigma\), uniqueness passes back through all
disks. Now \(.96a>296000\).

## SRB5. From a contact to the unique junction

Use [CSX4](THREE_CELL_CROSSING_STRIPS.md#csx4-paying-for-junctions-at-a-right-contact)
for \(e\le1.6\cdot10^{-12}\). Otherwise take a balanced planar
maximizer with \(S'_r(A)\le S'_r(T)\) at fixed shapes.
Use the same clipping radius \(a_0\in(15.40,15.41)\), junction
weight \(W=\sum_p\rho(p)\) through \(a_0+16h\), clipped
Gaussian perimeter \(P\), mass distance \(m\), and \(P_*=3f/2\).
SRB4 gives regular junctions. The [STT2 loop and seam estimates](THREE_CELL_SEPARATED_TRIPLE_TIES.md#from-separation-to-a-single-junction-at-a-contact)
and [RTR4 end charges](THREE_CELL_RADIAL_TRACE.md#rtr4-charging-actual-ends-at-a-right-contact)
still apply for \(1.59\cdot10^{-12}<h\le g\). The multiplier is
\(1-10000h^2-10^{-55}\) and the missing-end coefficient before
division is at most \(3f\exp(256h)\). Thus
\[
           P-P_*+12m^2\le\epsilon=.005h+1.21hW .
\]
Use radius 147000 in noise units for the packing estimate.
Pair families through displacement 32 are disjoint by SRB4.
The SRB3 cut lower bound with tail removal and factor .99 gives
at least \(.99(6f(147000)-1301)e^2\rho(p)\) per center.
Consequently \(hW<.48/347000\) by the ray bound.

Write \(L\) for the linear regret in the polar frame, \(Y\) for
the larger of \(L\) and tilt \(P-P_*+L\), \(D\) for first
Hermite deficit and \(y\) for traceless norm. By
[CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and CSX4,
\(D\le200\epsilon/11,\ L\le14D,\ D=(2P_*-L)L-y^2\).
Apply the [MR1 translated scores](THREE_CELL_RATIO_REGRET.md)
as in [MO4](THREE_CELL_MOMENT_ORIENTATION.md#mo4-transport-in-two-directions-at-a-right-contact),
using just the Hessian estimate and the clipped mass error.
For \(ty<.031\) this gives \(L\ge(t-.07t^2)y^2-.00001h\).
The successive tests are
\[
\begin{array}{c|c|c|c}
\text{input bound on }L &t &D+.00001h\text{ at least}&
                    \text{output bound on }Y\\ \hline
14D&1.2&.26L&72\epsilon\\
72\epsilon&2.4&.69L&28\epsilon\\
28\epsilon&4&.849L&23\epsilon
\end{array}
\]
Use \(y^2\le2P_*L\) for the domain and \(L\le14D\) for the
coefficient in each test.

### Weight outside the central survivor

Start the [CSX4 deletion](THREE_CELL_CROSSING_STRIPS.md#deleting-close-pairs)
at \(d_0=296000e\), doubling to the cap .008. The total rim
weight is at most \(20000\exp(-15.36^2/2)/d_0<.001\).
Between centers at distance \(s\) in a deletion pair, the
\(.12s\) disks still satisfy \(16000e\le.12s\le.002\).
Use [CSX1](THREE_CELL_CROSSING_STRIPS.md#csx1-exits-on-crossing-lines)
with tilt \(.021s\) and density ratio at least .85 since the
midpoint disk lies within \(1.18s\) of the deleted center.
The overlap bound 33 and geometric sum give total weight below
\(3700Y/d_0\) for these deletions.

For two larger winner disks use [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
from 200 in noise coordinates, where the winner area is already above
100. In the following table the area in a physical disk of radius
\(t\) is at least \(\alpha t^2\).

| Center norm through | \(t\) | Lower and upper factors | \(\alpha\) |
| ---: | ---: | ---: | ---: |
| 16 | .00399 | .93, 1.071 | .20 |
| 5 | .04 | .78, 1.28 | .10 |

Indeed for factors \(l,u\) use the RTR1 log bounds with coefficients
17 and six, respectively. The square root of the area divided by
\(t\) is at least
\((1-200g/t)(1.36l-.6tu\sqrt\pi)/(6u(.411))\).

At the final separation let \(t=.00399\). There is at most one
survivor inside \(B_{2t}\). At the others the lowest linear label
costs at least \((\sqrt3-1)t\) in their disjoint radius-\(t\)
disks, with density ratio above .90. Thus
\[
 W\le .161+(3700/d_0+1.3\cdot10^8)Y,\qquad Y<7.5h .
\]
Indeed the feedback coefficient is below .385. The weight
outside the possible single survivor is at most
\(.001+7.5(3700/296000+1.3\cdot10^8g)<\rho((.1,0))\).
Thus at most one junction lies in \(B_{.1}\).

On \(B_1\) every winning label has linear gap at most .08 by
the radius-.03 area bound in [RSO4](THREE_CELL_RADIAL_SORTING.md#rso4-the-contact-estimate-with-local-strip-perimeter).
The [STT2 covering argument](THREE_CELL_SEPARATED_TRIPLE_TIES.md)
on the radius-.1 circle gives a genuine junction inside, since
\(.1\sqrt3/2>.08\). On \(B_{4.51}\) a gap above .136 would
cost at least \(.096(.10)(.04)^2\rho((4.55,0))>7.5g\) by
the second row. Since the largest gap at a junction is at least
\(\sqrt3|p|/2\), there are no other junctions through radius 4.51.

### Using the distribution of gaps on a strip

Suppose \(i\) wins at \(p\in B_{.1}\) and
\((c_j-c_i)\cdot p\ge.0000605\), with the centered linear score
vectors \(c_l\) of pair distance one. Put \(n=c_i-c_j\) and
choose \(v\) perpendicular so \(c_i\cdot v=c_j\cdot v>c_k\cdot v\).
As in [MO4](THREE_CELL_MOMENT_ORIENTATION.md#from-positive-area-to-a-long-segment),
the radius-\(10^{-6}\) disk projects the \(i\)-part to a set of
length at least \(.13\cdot10^{-6}\) normally to \(n\), keeping
positive sections. On \(B_{.101}\) the ordinary negative variation
along \(n\) is at most \(2Y/.14\), less than this projection.
Choose a section without a downward jump and take an interval
of length \(d=.000059\) forward from an \(i\)-point in the disk.
The interval belongs to \(i\) up to null sets. By Fubini take
the section so that almost every point on it is a Lebesgue point
on its \(v\)-line. Measured backwards a distance \(x\) from its
forward end, the gap is at least \(x\). It stays so along \(v\).

Sweep the interval through \(0\le z\le1\) in direction \(v\).
Let \(M(z)\) be the length still in label \(i\) and put
\(r_0(z)=\rho((.101+z,0))\), a lower density bound.
On each section the gap integral is at least \(M(z)^2/2\)
by placing all its mass at the smallest gaps. Hence
\[
 \int_0^1 M(z)\,dz\le
        \sqrt{2Y\int_0^1 dz/r_0(z)} .
\]
On a line starting in \(i\), average the indicator inequality
of [STR1](THREE_CELL_STRIP_TRANSPORT.md#str1-strip-estimate)
over the stopping height uniformly on \([0,1]\).
A downward jump at height \(z\) costs \(1-z\). Integrate in
\(x\). Since the ideal inward normal into \(i\) has nonnegative
projection on \(v\), [TI1 slicing](THREE_CELL_TILT_INVERSION_COMPARISON.md#counting-reversed-pairs-along-lines)
and Cauchy–Schwarz against tilt give
\[
 d\le\int_0^1 M(z)\,dz+
       \sqrt{2Y\int \frac{(1-z)^2}{r_0(z)}\,dP_0(z)} ,          \tag{7}
\]
where \(P_0\) is ordinary interface length in the open rectangle
pushed forward to height.

The flux calculation of RSO4 (8) on subrectangles gives
\(P_0((0,z))\le z+d+Y/r_0(1)\). Opposite sides together cost
at most their common length by the unit score diameter.
Use interior traces or exhaustion by generic rectangles.
The function \((1-z)^2/r_0(z)\) decreases, so by layer
integration its integral against \(P_0\) is at most
\[
 \int_0^1\frac{(1-z)^2}{r_0(z)}\,dz+
                  \frac{d+Y/r_0(1)}{r_0(0)}<2.33 .
\]
Also \(\int_0^1 dz/r_0(z)<8.01\). The two integral bounds
use 100 equal intervals, taking numerator and reciprocal
density at their respective maxima. The right side of (7)
is below \(d\), a contradiction. This locates the junction
within \(2(.0000605)/\sqrt3<.00007\).

### Isolation and transfer

For axis directions within .01 radians the radius-two balls
with center radii from 2.5 through \(2.5/r\) lie in \(B_{4.51}\)
with gaps at least \(2.5(\sqrt3/2-.01)-2>.136\).
The opposite label is absent on each initial wedge from radius
2 to 4.2 by its gap at least \(\sqrt3|x|/2\). These are the
starting conditions for [AS4 exterior propagation](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation).
Use its pure-ball and internal cut argument as in CSX4, without
a two-step hypothesis. The missing label on a radius-.70 disk
about the contracted receiver rules out a junction by PRJ2
through radius 21. Thus [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md)
applies and the maximizer is the simplex.

A strict or equality failure outside the simplex orbit would
produce such a nonsimplex maximizer by [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)
and [Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583).
Since \(g^2/2=5\cdot10^{-23}\), this proves SRB5. The
[fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply as in CSX4, without a power width uniform up to one.

## Checks and limitations

Run with assertions enabled and python-flint installed

    python3 check_three_cell_shared_radial_budget.py
    python3 check_three_cell_crossing_strips.py
    python3 check_three_cell_moment_orientation.py

The [directed arithmetic](check_three_cell_shared_radial_budget.py)
checks the new scalar margins. The [RSO replay list](THREE_CELL_RADIAL_SORTING.md#verification-and-scope)
covers inherited estimates at their original parameters. The
changes of range are analytic. These checks are internal.

The [unrestricted gap](THREE_CELL_COVERAGE.md) remains
\((.9335,1-5\cdot10^{-23})\). In (1) a profile with no
two-variable remainder gives equality. The next limitation is
the conversion to a single trace and then an absolute mixed
product. For translated transitions, a fitted slope could
remove coherent motion before that product is taken. Controlling
the cost of this fit for general slices remains open.
