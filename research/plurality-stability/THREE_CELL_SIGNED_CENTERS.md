# Signed area from the centers of tripod sections

Write \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2}\), and \(f=\phi(0)\)
for the standard normal density \(\phi\). Put
\[
           g=4.2\cdot10^{-8},\qquad a=18100,\qquad b=23100.
\]

* **SCT1.** For any compact measurable change of a Euclidean
  regular tripod with \(Q\ge1300,\ J\le .0016Q\), (1)–(5)
  control the signed area vector using a single relative cut
  budget per projection. The coefficient of \(eQJ\) in the
  Gaussian comparison (6) is 105.
* **SCT2.** A four-jump filling can be chosen with simultaneous
  bounds on length and first moment. This gives an initial
  fit at radius in \([a,b]\), offset below .30 of the radius
  and positive mixed integral below .48 in the setting of SCT3.
* **SCT3.** For \(0<e\le g\), all adjusted triple ties in
  \(B_{6.3}\) of every ordinary balanced planar three-cell
  maximizer are regular and separated by more than \(17300e\).
  The accumulated error from changing the physical gradient
  and the tripod axes in the signed drift satisfies (8).
* **SCT4.** For all ordinary measurable balanced Gaussian
  three-cell partitions in every \(d\ge2\) and
  \[
                          1-8.82\cdot10^{-16}\le r<1,
  \]
  the regular simplex cylinder uniquely maximizes noise
  stability up to orthogonal maps, permutations and null sets.

## SCT1. Integrate the center from both ends

Use the notation of [SSP1](THREE_CELL_SIGNED_SPLICE.md).
In unit noise coordinates the change from the tripod is
supported on a disk of radius \(Q\) about its vertex. Write
\(J\) for the ordered relative Gaussian cut, \(X=\sqrt{QJ}\),
\(z=\sqrt{J/Q}\), \(\Delta_i\) for signed areas gained and
\(V=\sum_i c_i\Delta_i\) for their combination with the unit
bisectors divided by \(\sqrt3\). Take \(z\le.04\). At \(J=0\)
use [exact rigidity](EUCLIDEAN_THREE_CELL_JUNCTION.md).

In the ray frame of the two outer labels \(i,j\) the descending
indicators for \(i\) and the complement of \(j\) have thresholds
\(c_s-q_s,c_s+q_s\) matching their masses relative to steps.
The reference center is zero and the reference half-width is
\(q_Y(s)=\sqrt3(-s)_+\). Consequently
\[
 (c_i-c_j)\cdot V=(\Delta_i-\Delta_j)/2=\int c_s\,ds .           \tag{1}
\]
Indeed the two threshold shifts integrate to \(\Delta_i,-\Delta_j\).
Writing \(C QX\) for a common bound on \(\int |c_s|\,ds\),
we obtain \(|V|\le2C QX/\sqrt3\) and
\(M=\max|\Delta_i|\le4C QX/3\), by the three directions spaced
by 60 degrees modulo sign and \(\sum\Delta_i=0\).

### Where to change the averaging kernel

Use the full nonnegative pair slack \(Z(s,t)\) of
[WTP1](THREE_CELL_WIDTH_POTENTIAL.md#wtp1-the-cost-at-the-starting-section),
with integral at most \(J\) on \(s>t\). This dominates the
slacks in [TSA1 (2)–(4)](THREE_CELL_TWO_SIDED_ANCHORS.md#the-averaging-weight).
Use its lag weight \(A(l)\), probability density \(p\),
cutoff \(L=1.6\) and left average denoted by a bar. Write
\(D_s=\int_0^L Z(s,s-l)dl,\ D_t^+=\int_0^3 Z(t+l,t)dl\) and
\(F(x)=\mathbb E|x+N|-2f\) for standard normal \(N\).
Define
\[
 \ell=.508+7z^2,\quad b_*=(145+1500z)/Q,\quad d=.21,\quad
 W=d-L/Q-(b_*+4.68\sqrt{\ell+d}+17.3z)z/\sqrt3,\quad
 \eta=18.65/(QW).
\]
Here \(W>0\). There is a typical section \(0<T<dQ\) with
\[
                     2F(q_T)+2.51D_T^+\le\eta J .              \tag{2}
\]

To prove this, count the lags at which the reference evolution
of the width reaches zero. With \(\lambda=\sqrt3l\), put
\[
 P_s=\int_0^L l A(l)1_{\{q_{s-l}\le\lambda\}}\,dl .
\]
Then \(0\le P_s\le1\). Since the increment of \(q\) is at
most \(|q_s-(q_{s-l}-\lambda)_+|-\lambda+
\lambda 1_{\{q_{s-l}\le\lambda\}}\), we have
\[
          \bar q'(s)\le4.68\sqrt{D_s}+17.3D_s-\sqrt3(1-P_s).
\]
Apply the moving anchor of [FWI1](THREE_CELL_FORWARD_WIDTH.md#the-two-averaged-derivatives)
at \(s_0\in[-\ell Q,-.501Q]\) to
\(B_s=\max(|c_s|,|q_s-q_Y(s)|)\). We have \(\bar B(s_0)\le b_* X\)
and \(\bar q(0)\le\sqrt3 L+\bar B(0)\).
Integrate the TSA1 upper derivative for \(\bar B\) to zero
and the preceding bound from zero to \(dQ\). Cauchy–Schwarz
on the union and \(\bar q(dQ)\ge0\) give
\(\int_0^{dQ}P_s ds\ge QW\).

When \(q_t\le\lambda,\ t=s-l\), the width inversion region
contains \(0<x<q_s,\ \lambda<y<x+\lambda\) on the positive
normal side. Indeed on the centered sections the point at
\(s\) is in the middle label, the point at \(t\) is outside it,
and their scores are reversed as in the proof of WTP1.
Even if \(q_s<q_t\), the same score comparison holds.
Thus, using \(\phi(\lambda-v)\ge e^{-\lambda^2/2}\phi(v)\)
for \(v\ge0\),
\[
 Z(s,t)\ge4\phi(l)\int_0^{q_s}\int_\lambda^{x+\lambda}
                 \phi(y-x)\,dy\,dx
 \ge 2\phi(l)e^{-\lambda^2/2}F(q_s).
\]
Since \(A(l)=d(l)2\phi(l)\phi(\lambda)/M_A\) with
\(M_A>.04,\ l d(l)\le1.4/\sqrt3\) by the Mills bound in TSA1,
we get \(P_s F(q_s)\le8.07 D_s\). Integrate
\(P_s(2F(q_s)+2.51D_s^+)\) and use the lower bound on
\(\int P_s\) to obtain (2). This selection needs no restriction
on the components of the set of occupied sections.

### Three disjoint parts of the pair budget

Split the integral of \(Z\) on \(s>t\) into \(J_-\) on
\(s\le0\), \(J_m\) on \(0\le t<T\), and \(J_r\) on \(t\ge T\),
discarding unused pairs across zero. Put \(K=J_r+\eta J\).
On \([s_0,0]\) integrate the TSA1 left average of \(B\)
starting from \(s_0\). The derivative is charged with weight
\(-s\). The pointwise error is at most \(2.5\sqrt{D_s}+10D_s\).
Hence
\[
 \int_{s_0}^0 |c_s|ds\le
 \ell Qb_*X+4.68\sqrt{(\ell Q)^3 J_-/3}
 +17.3\ell Q J_-+2.5X+10J .
\]
Before the anchor the support chord lies in the middle
sector. On sections with both outer sorting errors below
four use [DPC2](THREE_CELL_DOUBLE_PROJECTION.md#the-comparison-and-sector-tests).
The center costs at most one quarter of their sum, since
each outer gain is at most its half-error. By
[RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md#sorting-all-fibers-with-one-width-correction)
capping at one costs at most \(\sqrt{40}X/4\), and the rest
at most \(15J\). The exceptional length is at most \(7J\)
by [PSC1](THREE_CELL_PAIRED_SECTOR_CHANGES.md#psc1-how-often-a-change-is-counted).
There use the average from \(-Q\) across length at most \(Q/2\)
and integrate the pointwise error only on the exceptional set.
This gives
\[
 \int_{-Q}^{s_0}|c_s|ds\le\sqrt{40}X/4+(25+2.5\sqrt7)J
                              +7J(3.31X+17.3J).                 \tag{3}
\]

On \([0,T]\) use the TSA1 right average of \(|c_s|\).
On \([T,Q]\) use the right average of \(|c_s|\) with the
binary kernel of [DPC2 (4)](THREE_CELL_DOUBLE_PROJECTION.md#pinning-and-choosing-the-sections).
Absolute values work by the reverse triangle inequality.
By WTP1 (2) and (2) above, the integral of the binary excesses
on this last interval costs at most \(K\). At the starting
section their lag integral is at most \(D_T^++F(q_T)\le\eta J/2\).
Consequently the difference of the two averages at \(T\)
has magnitude at most
\[
 D_*=(2.5/\sqrt{2.51}+\sqrt{2.7/2})\sqrt{\eta J}
                         +(10/2.51+.55)\eta J ,
\]
using both pointwise estimates relative to \(|c_T|\).
The binary average vanishes at \(Q\). When integrating from
the right, its derivative has weight \((t-T)+T=t\) on
\([T,Q]\), since the first interval also uses its value at
\(T\). Thus
\[
 \begin{split}
 \int_0^Q|c_s|ds\le{}&
 4.68\sqrt{T^3 J_m/3}+\sqrt{(Q^3-T^3)K/(3(.38))}
       +17.3T J_m+3.2QK\\
 &+T D_*+2.5X+10J+\sqrt{2.7 QK}+1.1K .                         \tag{4}
 \end{split}
\]
Cauchy–Schwarz on the three derivative terms uses
\(J_-+J_m+K\le(1+\eta)J\). With \(T\le dQ\) and
\(17.3\ell>\max(17.3d,3.2)\), a valid constant in (1) is
\[
 \begin{split}
 C={}&\ell b_*+
 \sqrt{(4.68^2(\ell^3+d^3)+1/.38)(1+\eta)/3}
 +(17.3\ell+3.2\eta)z+dD_*/X\\
 &+\frac{5+\sqrt{2.7(1+\eta)}+(20+1.1(1+\eta))z}{Q}
 +\frac{\sqrt{40}/4+(25+2.5\sqrt7)z}{Q}
 +7z^2(3.31+17.3z).                                             \tag{5}
 \end{split}
\]
The two uses of the full \(J\) to find \(T\) affect only
the boundary allowance \(\eta J\). In particular no full
copy of \(J\) is assigned to each derivative.

### Gaussian comparison

In the upper comparison of [SSP2](THREE_CELL_SIGNED_SPLICE.md#ssp2-separate-the-signed-drift-before-comparing-cuts)
assume \(0<e\le g,\ 1300\le Q\le50000,\ e(Q+32)\le.00130\),
physical vertex norm at most 6.31, and the same maximizing
splice with \(I_+\) through displacement 11. Then
\[
 .987J\le eQ(A X+105J)+4.04I_++10^{-14},\qquad
 A=\begin{cases}9.7& Q\ge20000,\\10.5&1300\le Q<20000.\end{cases} \tag{6}
\]
Indeed the midpoint, Hessian and marginal tests of
[BRC3](THREE_CELL_BALANCED_RECUTS.md#simultaneous-checks-and-the-moving-frame-estimate)
hold with the same physical cutoff. Insert (1), (5) and
\(m\le QX(3.2+165z)\) from DPC2 for the unsigned changed area.
The coefficient of \(eQX\) is bounded by
\[
 (5.05(2/\sqrt3)+.8)C+121/Q+.079(3.2+165z)<A+105z.
\]
Use the two minimum radii and successive right endpoints
in \(z\) with mesh .0001 through .04, testing against the left
endpoint on the right. All upper terms increase with \(z\)
and decrease with \(Q\), since \(W\) has the opposite monotonicity
and \(D_*/X\) uses \(\sqrt{\eta/Q},\eta z\).

## SCT2. Choosing a filling by length and moment together

At an adjusted triple tie in \(B_{6.3}\), in coordinates
centered there and rescaled by \(e\), use the three trace
tests of [WTP2](THREE_CELL_WIDTH_POTENTIAL.md#wtp2-the-first-moment-of-a-four-jump-filling).
Take
\[
  w=1.33b,\quad l=4.07b,\quad m=4.2b,\quad u=11.42b,\quad
  R=u+1000,\quad v=1.67b.
\]
The two ranges of [RCS1](THREE_CELL_REPEATED_CIRCLE_SEARCH.md#two-ranges-of-comparison-radii)
use the WTP2 factors. We have \(g(m+1100)<.0062\),
\(6.6g(m+1000)<.041\) and \(6.6gR<.074\).
The outer density, square root area and flux bounds are
\(.931,1.074,.46q,.185q\). The lower cut \(6fq-660\),
upper coefficients 3.45 and 3.545 from 2900 and integrated
exterior bound \(5.3q\) pass.

For the first trace, in radius-one units, write \(k\) for the
length and \(M_1\) for the vector first moment of its filling.
For \(A=6.31eq,\ l\le q\le u\), we can achieve
\[
               k\le3.465,\qquad k+A|M_1|\le3.465+1.5 A .       \tag{7}
\]
Three or fewer radii suffice for fewer jumps. For alternating
labels use chords on the shorter pair of arcs, length at most
\(2\sqrt2\) by concavity. For the cyclic order \(ABAC\), first
try two chords cutting off \(B,C\). If their total length is
at most 3.42 use them. Each chord contributes at most one
to the moment and \(3.42+.5A<3.465\).

Otherwise both chords have length greater than \(1.42>\sqrt2\),
so both arc angles exceed \(\pi/2\). Write \(4z_0\) for the
total angle of the two \(A\) arcs. If \(z_0\ge\pi/6\) keep
the chords, whose total length is at most \(4\cos z_0\).
Neither cut-off arc can reach \(\pi\), since the other would
have angle at most \(\pi/3\). The moment vectors lie on the
two bisectors. Their smaller angular separation is at least
half the sum of the cut-off angles, hence exceeds \(\pi/2\).
Their sum has norm at most \(\sqrt2\).

If \(z_0<\pi/6\) use the two [PSC2 trees](THREE_CELL_PAIRED_SECTOR_CHANGES.md#finding-the-first-trace)
in the \(A\) wedges. Their total length is at most \(2\sqrt3\).
For a half-angle \(x\) the trunk length is
\(t=\cos x-\sin x/\sqrt3\). Project both branches on the
bisector before taking norms. The moment along it equals
\[
 t^2/2+2\sin x(\cos x+t)/\sqrt3=\cos(2x-\pi/3)\le1 .
\]
The perpendicular components cancel. The two bisectors are
separated by more than \(\pi/2\) because each intervening
arc \(B,C\) exceeds this angle. Again the sum costs at most
\(\sqrt2\), proving (7).

The [ACA1](THREE_CELL_ANGULAR_CANCELLATION.md#aca1-moving-the-vertex-absorbs-the-first-angular-moment)
Taylor allowance \(2A^2\) is as in WTP2. Use
\(1.5+2(6.31)gR<1.65\). In the WTP2 quotient replace
2.55 by 1.65 to get
\[
 K(q)\le2f(3.465q+80)+2101+23.5eq^2 .
\]
In its three search inequalities take
\(C(q)=.465q+80+(2101+23.5gq^2)/(2f)+1600+300\log(q/w)\).
The initial test and both endpoint tests on each subinterval
pass, with \(47g/(2f)>300/l^2\) for convexity.
The subsequent tests with \(B(m,500),B(v+50,500)\) pass as
well, using \(2b\) as an upper bound on \(v\) in the exterior
allowance. This gives \(B(w,92)<660\).

### Sorting on the shorter interval

Use the [BRC3 calculation](THREE_CELL_BALANCED_RECUTS.md#the-circle-search)
of \(K_0,M_0,D'_0\), now with \(D'_0<.57\).
In [RSO1](THREE_CELL_RADIAL_SORTING.md#sorting-on-a-circle)
write \(m_i\) for the third mass and \(u_i\) for the smaller
matching half-error on the \(i\)-th mark arc. The increasing
interval bound at .9 exceeds .57 since \(.9-f(.9)^2>.57\).
Thus the third cost is at least \(.64m_i\).
The inversion square of side \(t\), with the factor four,
costs at least \(4ft^2\exp(-7t^2/12)\) by Jensen applied
to the squared sum of the coordinates. At .71 this exceeds
.57, so monotonicity of the integral gives \(u_i<.71\).
The resulting estimate is
\[
               1.16\sum u_i^2+.64B\le .57,\qquad B=\sum m_i.
\]
The total mismatch is at most \(2\sqrt{3(.57-.64B)/1.16}+B\),
maximal at zero. Including \(4\pi b\exp(-400)\) it is below
2.44. The marks therefore yield three arcs by the mass test,
and \(2(1.26)(2.44)+1<8\). Both [POI3 vertex tests](THREE_CELL_PAIRED_ORIENTATION.md#the-vertex-and-the-splice)
pass at .64 and .30. For the second marks the local mismatch
is below \(48(2.44)/21400<.0055\), which fits the original
mark allowance. The shifts sum to at most \(2(2.44)\), keeping
the mark neighborhoods away from jumps.

Use [PSC2 (5)](THREE_CELL_PAIRED_SECTOR_CHANGES.md#the-two-shells)
with \(U=\sqrt{(.57-.64B)/1.16}\) and
\(\delta=1.005f\sqrt{3/2}(.30)/\sqrt{1-.30^2}\).
Then
\[
 I_+\le U^2/2+2\delta U+B(U+\delta)/2+B^2/4+.0055^2+10^{-27}<.48 .
\]
Check on mesh .001 through .891 using left endpoints for \(U\)
and right endpoints for \(B\). The estimate covers crossings
through 11. This proves SCT2.

## SCT3. Separation and the effect of moving the frame

Use exactly the five [BRC3 rows](THREE_CELL_BALANCED_RECUTS.md#selecting-the-three-lines),
including the selection buffers, three recuts, observation
radii and slope bounds. On the 50 consecutive radius intervals
of length 100 starting at \(a\), denote the scaled endpoints
by \(L,U\) and the support ratio by \(q=Q/H\). Start with
\(P=4.04(.48)\) for rows 0 and 1. In each row use the
positive root
\[
 (.987-BgUq)E_*^2-A gUq^{3/2}E_*=(P+2\cdot10^{-14})/L .
\]
Throughout, \(1300<qL\le qU<50000,\ g(qU+32)<.00130\).
First use the unconditional [BRC3](THREE_CELL_BALANCED_RECUTS.md#simultaneous-checks-and-the-moving-frame-estimate)
estimate with \(B=355,\ A=11.6\) for \(qL\ge20000\) and
12.4 otherwise. Its width and disk bounds are Euclidean,
and the physical tests are those of (6). This gives
\(E_*^2<.0016q\). Now use (6) with \(B=105\), giving
\(E_*^2<.000625q\). Update \(P'=1.515c_i^2 E_*^2\)
at each recut with the BRC3 constants \(c_i\).
As there, \(E_*\) covers \((J_i+10^{-25})^{1/2}/\sqrt H\).

The negative projection with .513, winner area, extended
binary sections, slope, nesting, rotation and motion tests
all pass. The last row gives \(\sqrt{J_4}<.118\),
\(.118^2<.026\) and
\(2f\sqrt{14}(.026)/(1-g^2/4)^{3/2}<.0779\).
Thus [POI2](THREE_CELL_PAIRED_ORIENTATION.md#poi2-the-paired-test)
gives regularity with the common orientation, and the degree
and nesting argument of [RCS2](THREE_CELL_REPEATED_CIRCLE_SEARCH.md#simultaneous-checks)
gives separation since \(.96a>17300\). The product and
motion bounds in BRC3 (7)–(8) also pass unchanged.

### A single gradient for the signed terms

For clarity denote the bisector map of tripod \(i\) by \(C_i\),
so \(C_i\Delta=\sum_j c_{ij}\Delta_j\). Write \(p_i\) for
its physical vertex, \(a_0^2=1-e^2/4\) and
\[
 L_i\Delta=2f e\,\Gamma(p_i)\,p_i\cdot C_i\Delta/a_0^2,\qquad
 \Gamma(p)=\exp((|p_1|^2-|p|^2)/(2a_0^2)).
\]
These are the signed terms of SSP2 in the normalization of
the first vertex. Let \(\Delta_i\) now denote the vector
of areas of splice \(i\) relative to its own tripod. Set
\(\delta_i=\Delta_i-\Delta_{i+1}\) for \(i<4\),
\(\delta_4=\Delta_4\). By [BRC2 (5)](THREE_CELL_BALANCED_RECUTS.md#brc2-a-budget-independent-of-the-choices-of-frame)
these are precisely the three shell transfers and final core.
With \(R_1=J_1+3\cdot10^{-14}\),
\[
 \left|\sum_{i=1}^4 L_i\delta_i-L_1\Delta_1\right|
 =\left|\sum_{i=1}^3(L_{i+1}-L_i)\Delta_{i+1}\right|
                     \le52 eH_1 R_1.                            \tag{8}
\]
Indeed (5) and the scalar test after (6) give
\(|C_i\Delta_i|\le2.30Q_i^{3/2}\sqrt{J_i}\) at \(z\le.025\).
All vertices are within \(.22eH_1\) of the original tie by
the offset tests for rows 1–4. Thus along each connecting
segment \(|p|\le6.31,\ |p-p_1|\le.00130\). The vector
\(\Gamma(p)p/a_0^2\) has norm below 6.5 and derivative norm
below 42. For the maximum normalized intercept \(b_i\) of
BRC3, the vertex change costs at most \(1.46eH_i b_i\)
and the rotation angle at most \(b_i/.545\). The same
rotation takes every labelled bisector into its successor.
Thus the difference in the two linear forms on a vector
\(\Delta\) costs at most \(2fe(12.1)b_i|C_{i+1}\Delta|\).
Use Cauchy–Schwarz with \(\sum H_i b_i^2\le7.01R_1\),
\(J_{i+1}\le1.067R_1\), and
\[
 \sum_{i=1}^3 Q_{i+1}^3/H_i
 = H_1^2\big(.831^3+.45^2(.774)^3+(.45\cdot.395)^2(.710)^3\big)
\]
to get (8). This estimates the error in the affine drift.
The proof of separation above uses (6) directly and does
not need to sum the nonlinear remainders over shells.

## SCT4. The two clippings at a contact

For \(3.6\cdot10^{-8}<e\le g\) take a planar maximizer
with fixed-partition derivative of stability no greater
than the tripod's. Use [BRC4](THREE_CELL_BALANCED_RECUTS.md#brc4-the-last-clipping)
and [RCS3](THREE_CELL_REPEATED_CIRCLE_SEARCH.md#packing-and-regret)
with \(d_0=17300e,\ \tau=.389\sqrt{d_0}\). Here
\(8000e<\tau<.0105\). The three area rows pass with 8000
in the last. The paired charge is below 690 by the same
.042 projection test, and the unpaired one is below
\(1/((\sqrt3/20-.0105)(.20)(.93)(.389)^2)<470\).
Thus \(W\le f^2+z/h+1160Y/d_0\) in the packing notation,
with \(z=1.4\cdot10^{-9}\) in the first clipping and zero
in the second. The rim bound still uses \(e>3\cdot10^{-8}\).

Keep the disjoint 8600 disks, loop exclusion and integrated
surface loss \(22h^2+10^{-55}\). For
\(\epsilon=b_0+\kappa h(W-f^2)+C h^2W\) use the BRC4
end and different-tag bounds with these values.

| Start | \(b_0\) | Slack | \(C\) | Upper bound on \(Y\) |
| ---: | ---: | ---: | ---: | ---: |
| 6.2 | \(3.15\cdot10^{-8}\) | \(10^{-9}\) | 570 | \(4\cdot10^{-6}\) |
| 8.9 | \(2.65\cdot10^{-14}\) | \(2\cdot10^{-15}\) | 10 | \(5\cdot10^{-12}\) |

The seam and multiplier bounds fit with the displayed slack.
The four regret steps have feedback
\(24(.49+570g)1160/17300<.79\). With the actual feedback
bound \(F_*\) just displayed, check
\(24(b_0+Cg^2f^2+(.49+570g)z)<(1-F_*)Y_{\max}\)
for each row. After the first row the original regret is
below \(4.1\cdot10^{-6}\). The ten depth tests pass using
\(1.36(5000g+.0000015(.2))<.00030\) for the deleted interval.
The pure directions and wedge deletion of RCS3 exclude all
adjusted triple ties outside \(B_{.14}\). This justifies the
second clipping, including \(16(.14+16g)<3\) and
\(.14^2g+32(.14)<5\) for the localized coefficients.

In the second frame the two gap tests and the total weight
apart from the possible survivor give exactly one tie as in
RCS3. Take radius \(4.2\cdot10^{-6}\ge100e\) for the
[SRB5 strip](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip).
The projection length suffices since
\(2Y/.14<.036\cdot10^{-6}\), and
\[
 \sqrt{2Y}(\sqrt{8.01}+\sqrt{2.33})<.00004,\qquad
                  .00004+.0000042<.0000605 .
\]
Thus the unique regular tie lies within .00007 of zero.
[FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) forces the centered tripod.

Apply [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)
starting at BRC4. This excludes both strict failure and
equality outside the orbit. [Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces every balanced three-cell maximizer to a planar one.
Now \(g^2/2=8.82\cdot10^{-16}\), proving SCT4. The
[balanced low-influence voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
applies at each fixed rate, and [real-power openness](REAL_POWER_TRIPOD_PHASES.md)
holds on compact subsets at power two.

## Checks and limitations

Run with python-flint and assertions enabled.

    python3 check_three_cell_signed_centers.py
    python3 check_three_cell_balanced_recuts.py
    python3 check_three_cell_width_potential.py
    python3 check_three_cell_two_sided_anchors.py
    python3 check_three_cell_double_projection.py

The [directed arithmetic](check_three_cell_signed_centers.py)
checks (5)–(8), the search, sorting, 50 radius intervals,
depth and clipping constants. It uses the cited analytic
estimates, which require mathematical review. The
[open unrestricted interval](THREE_CELL_COVERAGE.md)
is \((.9335,1-8.82\cdot10^{-16})\).
The remaining leading drift in (8) depends on the total
signed transfer. The motion estimate alone cannot bound
that transfer by the sum of squared motions.
