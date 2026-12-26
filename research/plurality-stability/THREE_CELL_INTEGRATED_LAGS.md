# Integrating the separation between Gaussian slices

Write \(e=\sqrt{2(1-r)}\), \(h=\sqrt{1-r^2}\), \(g=4\cdot10^{-19}\).
Use ordinary measurable balanced three-cell partitions, the centered
regular tripod \(T\), and the adjusted winner scores and triple ties of
[STT1–STT3](THREE_CELL_SEPARATED_TRIPLE_TIES.md).

* **IL1.** For a compact change of a Euclidean tripod inside a disk
  of radius \(Q\ge598000\) about its vertex, the changed area \(m\)
  and ordered relative cut \(J\) at unit Gaussian displacement satisfy
  \[
                 m\le28.5Q^{3/2}\sqrt J+11400QJ .             \tag{1}
  \]
  The bound applies to arbitrary measurable changes, including
  changes of all three labels. There is also a binary estimate below.
* **IL2.** For \(0<e\le g\), all adjusted triple ties of any planar
  global maximizer in \(B_{15.5}\) are regular, and distinct ties
  there are farther than \(10^{10}e\) apart.
* **IL3.** In every dimension \(d\ge2\), the regular simplex cylinder
  uniquely maximizes balanced Gaussian three-cell noise stability,
  up to the usual symmetries and null sets, for
  \[
                      1-8\cdot10^{-38}\le r<1 .
  \]
  The balanced low-influence voting bound holds at each fixed rate.

The main estimate controls transverse displacement by summing
differences over **all** tangential separations up to one. Integrating a
difference up to a section leaves a local average there. Its second
moment determines the cost of transporting the exterior data inward.
This gives a common argument for halfspaces and tripods. Two different
truncations of the sorting error keep the cost of cutting a strip small
as the comparison disk shrinks. We use the geometry of
[transverse refitting, TRF1](THREE_CELL_TRANSVERSE_REFITTING.md)
with a single repeated choice of scale ratio.

## IL1. From increments to a pinned estimate

Let \(F\ge0\) vanish off \([-Q,Q]\). Suppose, for \(0<l<1\), that
\[
 F(s)-F(s-l)\le\sqrt{A Z(s,l)/k(l)}+B Z(s,l),\qquad
 Z\ge0,\quad\iint Z\le J.
\]
Let \(M=\int_0^1 l^2 k(l)\,dl>0\), \(a(l)=lk(l)/M\),
\(p(v)=\int_v^1 a(l)\,dl\) on \([0,1]\). This is a probability
density. Write \(\bar F(y)=\int_0^1p(v)F(y-v)\,dv\). Then
\[
 \bar F(y)\le\sqrt{A(y+Q)J/M}+B\|a\|_\infty J\quad(y\ge-Q),
 \qquad
 \int F\le\sqrt{\frac{A(2Q+1)^3}{3M}J}+(2Q+1)B\|a\|_\infty J.       \tag{2}
\]
Indeed integrate the signed difference with weight \(a(l)\) over
\(-Q\le s\le y\) for the first formula. For the second, multiply
by \((Q+1-s)_+\) before integrating over \(s\ge-Q\).
The resulting coefficient on \(F(s)\) throughout its support is
\(\int_0^1 l a(l)\,dl=1\). Cauchy–Schwarz uses
\(\int a^2/k=1/M\). The extra unit at the right avoids needing
a bound on negative increments.

### The tripod increment

Fix any of the three ray frames of [QJ6–QJ12](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#polynomial-coercivity-by-neighboring-fibers).
Use tangential coordinate \(s\), normal coordinate \(x\), thresholds
\(c_s\pm q_s\) after sorting the two outer labels, and reference
half-width \(q_Y(s)=\sqrt3(-s)_+\). Put
\[
 F(s)=|c_s|+|q_s-q_Y(s)|,\quad t=s-l,\quad u=|c_s-c_t|,\quad
 v=|q_s-q_t|,\quad d=|q_s-(q_t-\sqrt3 l)_+|/\sqrt3 .
\]
Then \(F(s)-F(t)\le u+\sqrt3d\) and \(v\le\sqrt3(l+d)\).
These are the clipping estimates QJ8. Denote by \(S_1,S_2,C,W\)
the outer sorting, centering and width slacks with the conventions of
QJ10. In particular with \(Z=C+W\) we have
\(\int_{\mathbb R}\int_0^1(S_1+S_2+Z)\,dl\,ds\le J\).
The decomposition [J10–J13](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement)
is nonnegative at all separations. The ordinary cut factor \(1/2\)
is canceled by taking both orders for sorting and centering.
For \(W\) only one order is needed.

For \(k(l)=.23\exp(-2l^2)\) we claim
\[
                 u+\sqrt3d\le\sqrt{2Z/k(l)}+740 Z .           \tag{3}
\]
Write \(\phi\) for the standard normal density. For \(0<z\le u\)
and \(j>0\), the centering integral of QJ11 and the inversion
triangle of QJ9 give
\[
 C\ge2\phi(l)\phi(\sqrt{v^2+z^2})(2uz-z^2),\qquad
 W\ge6\phi(l)\phi(\sqrt3(l+j))d\min(d,j).
\]
In the first bound integrate the symmetrized triangular weight
on \([-z,z]\). In the second the retained triangle has area
at least \(d\min(d,j)/2\), Jacobian three, slack two and kernel
at least twice the product of densities.

For \(d\le.1\), use \(j=.1\) to get \(W\ge3kd^2\).
If \(u\le.1\) take \(z=u\), giving \(C\ge ku^2\) by
\(\exp(-.32)/\pi>.23\). Zero increments are immediate.
If \(u>.1\) use \(z=.1\) to get \(u\le400 C\).
For \(d>.1\), \(W>.0094d\). When \(u\le.5\) this pays
\(u+\sqrt3d\) with coefficient 740. When \(u>.5,\ v\le2.5\)
use \(z=.5\) to get \(u\le740 C\), and charge \(\sqrt3d\)
to \(W\). Finally if \(v>2.5\), then \(d>2.5/\sqrt3-1\).
Taking \(j=.2\) pays \(v+.25+\sqrt3d\) with coefficient
740 on \(W\). If \(u>v+.25\), integrate the centering triangle
over \(|v+x|\le.125\) in its shift variable \(x\). This gives
\(C\ge\phi(1)\phi(.125)(u-v)/4\), more than needed. This
proves (3), including arbitrarily large jumps. For \(u\) alone the
same proof gives \(u\le\sqrt{Z/k(l)}+740 Z\), since only the
combined small increments required the factor two.

Here \(M>.0265,\ \|a\|_\infty<2.7,\ \|p\|_\infty<2.2,\ 1/k<33\).
Subtract the average from \(F(s)\) using (3) once more. With
\(D_s=\int_0^1 Z(s,l)\,dl\) we obtain for \(s\ge-Q\)
\[
 F(s)\le \sqrt{2(s+Q)J/.0265}+2000J+
                     \sqrt{146D_s}+1700D_s .                 \tag{4}
\]
All statements about individual fibers allow exceptional null sets.

### Two sorting thresholds

Let \(\delta_i(s)\) be the length of the symmetric difference
of outer label \(i\) with its mass-matching halfline. Then
\[
 \int\sum_i\min(\delta_i,1)^2\le1600J,\qquad
 \int\sum_i\min(\delta_i,.04)^2\le104J .                      \tag{5}
\]
First consider a binary fiber of mismatch \(\delta\) from its
matching left halfline. In the notation of the
[absolute sorting estimate](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md#an-absolute-sorting-estimate)
let \(E\) be four times the weighted inversion integral for normal
deviation \(1/\sqrt2\). We have
\[
              \min(\delta,1)^2\le20E,\qquad
              \min(\delta,.04)^2\le3E .
\]
For \(E<1/20\) the half-unit cell argument there gives error
at most \(5E\) outside the two crossing cells and at most
\(\sqrt{5E}\) within them relative to their locally matching step.
The change of threshold to match total mass is at most \(5E\)
because the two cells have zero net error. Thus
\(\delta\le10E+\sqrt{5E}\le\sqrt{20E}\). For larger \(E\) the
first bound is immediate.

If \(\delta\le.25\), put \(b_0=\delta/2\le.125\). Inversions of
separation at most .5 have area at least \(b_0^2\). Pair all holes
within .25 to the left of the step with all excess points within
.25 to the right. Each farther excess point has at least \(b_0\)
holes on its preceding quarter interval, and symmetrically for
each farther hole on the left. The latter two families lie on
opposite sides, and the sum of these areas is at least \(b_0^2\).
The normal density at .5 exceeds \(1/3\), giving the second bound.
For \(\delta>.25\) use the first bound.

Apply the same positive Gaussian quadratic form after aligning the
thresholds as in the absolute sorting estimate. For tangential lag
at most \(L\) and threshold displacement at most \(m_0\), the two
truncated squares of that label sum to at most
\(2C_0\sqrt2\exp(m_0^2) S_i/\phi(L)\), where \(C_0=20,3\)
respectively. Use \((L,m_0)=(.5,1.5),(.3,1)\). If either threshold
displacement exceeds \(m_0\), then \(u+\sqrt3d>m_0-\sqrt3 L\).
For \(u,d\le1\) its square is at most \(123Z\) by QJ9 and QJ11
and Cauchy–Schwarz. Otherwise \(90Z\ge1\). These estimates
pay for all four truncated squares in the exceptional case.
Integrating over \(0<l<L\) counts each fiber with weight \(2L\),
giving (5).

The changed area is at most \(2\int F\) plus the sorting cost.
On fibers with both errors at most one, the latter costs at most
\(\sqrt{6400QJ}\) by (5). On all others charge the full diameter
\(2Q\) per fiber for the entire change. Substitution of (2) gives
(1).

### Halfspace removal

For the one-sided default-label removal in
[MF7](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md#convert-the-gain-bound-into-area-closeness)
in a radius-\(H\) disk, let \(J_b\) be the binary gain after
enlarging the opposite region to the entire other halfspace.
It is no greater than the actual removal gain. For the added
normal length \(F\) on each fiber, both orders in MF7 show that
\[
 Z(s,l)=.1\min(|F(s)-F(s-l)|^2,|F(s)-F(s-l)|)
\]
integrates to at most \(J_b\) on \(0<l<1\), since \(2\phi(1)^2>.1\).
Use \(k=.1,\ A=1,\ B=10\) in (2), with \(Q=H\ge598000\).
In particular the total removed area is bounded by
\[
                    \sqrt{81H^3J_b}+61HJ_b .                  \tag{6}
\]

## IL2. Local fitting at a proposed tie

Fix an adjusted tie \(p\) in \(B_{15.5}\) and use noise units of
length \(e\) about \(p\) as in TRF1. Put \(X=\sqrt J\),
\(a=2.4\cdot10^{10}\), \(b=2.1\cdot10^{11}\).
We spell out the changes to the estimates in that proof. All powers
of \(e\) in the estimates below refer to noise length.

### Starting disk and comparison errors

The volume-value argument of [STT, replacement and winner disks](THREE_CELL_SEPARATED_TRIPLE_TIES.md#a-replacement-bound-and-winner-disks)
still costs at most \(1.5e\) times the total variation mass change.
Its proof uses \(1-S_r(T)<e/2\) by the ray bound, valid here.
The [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md) price span is
below \(.30h\). We will use the stronger disk range
\[
 16000e\le t\le .00025,\quad |x_0|\le16
 \quad\Longrightarrow\quad
 |A_i\cap B_t(x_0)|>.26t^2
\]
for each winner \(i\) at \(x_0\), in physical coordinates. In
[SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
use \(l=.995,\ u=1.005,\ q=.0001\), by the midpoint log ratio
there bounded below by \(-17t\) through displacement five and
above by \(17t+.0001|z|\). The outward coefficient .411 remains
valid. Start at 200 with \(D=.84\) and restart at 300 with
\(D=1.36\). The first quadratic estimate gives area above 100
by 300 and the second gives the claimed coefficient.

Use [TRF (1)–(3)](THREE_CELL_TRANSVERSE_REFITTING.md#normalization-and-comparisons)
with the following domains.
* The unweighted disk error \(120eR^2+10^{-99}\) holds for
  \(a\le R\le4.32\cdot10^{13}+1000\). Through displacement 32
  the ratio differs from one by at most \(16eR\) as before,
  and the full ratio is at most \(\exp(130)\).
* For a splice \(U=A\) on a domain and \(Y\) outside, with
  \(Y\) a regular tripod of vertex \(o\), take the domain in
  \(B_Q(o)\), \(598000\le Q\le2b,\ |o-p|\le2b\).
  The projected midpoint weight has Lipschitz bound \(17e\)
  and local values between .99 and 1.01, since
  \(\exp(15.51\cdot4bg)<1.01\) (the same bound for the
  projected displacement of length \(2Q\) about \(o\)).
  By the same EP2 and AG1 expansion in TRF (2),
  \[
               .99J\le70e m+4.04 I+10^{-49},                  \tag{7}
  \]
  where \(I\) integrates the product of the two mismatch indicators
  against the unit Gaussian kernel from inside to outside through
  displacement 20. Both tail bounds in TRF hold with \(Q=2b\).

In [the first fit](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range)
take the first search interval \([3.6\cdot10^{12},4.32\cdot10^{13}]\).
The same variation bound \(4.21R\) and integrated shell bounds
\(350L,98L\) hold by the disk comparison above. The first interval
has unchanged ratio 12, giving an acceptable \(q_1\) with variation
below 4.9. The increase in the filling coefficient is now below
.005 since, for \(q\ge b\), its upper bound is
\[
  \frac{2f\cdot80+2\cdot10^8+1}{2fb}
            +\frac{120g(4.32\cdot10^{13}+1000)}{2f},
                    \qquad f=\phi(0).
\]
Use 3.655 in place of 3.651 for the second search and 3.005 in
place of 3.001 at the infimum of acceptable radii with variation
below 3.92. The same subtraction gives variation at most \(3.01b\)
in \(B_b\). As \(3.01/3.72+98/1350<1-a/b\), this supplies
\(H\in[a,b]\) with at most three trace jumps and the same mixed
bound \(1430\) after accounting for incidence.

For the default or chord cases of TRF the unweighted removal gain
divided by \(H\) is at most
\(\xi=120gb+5900/a\). By (6) one halfspace costs at most
\((\sqrt{81\xi}+61\xi)H^2\) in removed area. This is below
\(.26(.35H)^2\), and twice it is below \(.26(.9H)^2\).
A default case omits a label on the first disk and a chord omits
one on the second, so the winner disks contradict either fit.
Thus the initial splice is a tripod with \(Q=2H,\ I\le1430\).
With \(E_0=.00062\), (1) and (7) imply \(X\le E_0\sqrt H\):
\[
 (.99-140\cdot11400gH)E_0^2>
       70\cdot28.5\cdot2^{3/2}gH E_0+5800/H .
\]
Check the endpoints since the difference is concave. The
coefficient on the square is positive.

### One choice of cuts at all scales

Maintain the splice on at least \(B_H(p)\) with
\[
 Q\le2.05H,\qquad
 X\le\min(E_0\sqrt H,\ 80000gH^{3/2}).                         \tag{8}
\]
The second bound holds initially by \(E_0<80000ga\).
Stop at the first \(H<1.3\cdot10^6\), so even the last
radius is at least 598000.

The sector estimate of TRF (7) now has error .055 and apex offset
below .064, in units of \(H\). Indeed, away from a set of fibers
of length at most \(2\cdot10^5 J/H\), use \(D_s\le5\cdot10^{-6}H\)
in (4). Since \(s+Q\le2Q\) on the support, the height error is
less than \(.025H\). A winner at distance greater than \(.055H\)
from its assigned sector in \(B_{.97H}(p)\) has a \(.03H\) disk
missed by its sorted halfline on the good fibers. Take that
label as an outer label. By (5) its area is at most
\[
 .06H(2\cdot10^5 J/H+1600J)+\sqrt{1600(.06H)J}<.26(.03H)^2 ,
\]
an impossibility. At the triple tie this gives
\(|o-p|\le2(.055)H/\sqrt3<.064H\).
All triple ties in \(B_{.96H}(p)\) are therefore within \(.128H\)
of \(p\), less than \(.96H'\) for \(H'=.46H\).

Use [TRF (8)–(10)](THREE_CELL_TRANSVERSE_REFITTING.md#a-smaller-comparison-from-three-independent-cuts)
with section interval \([.54H,.805H]\) and cap radius \(.89H\).
Choose \(s_i\) with \(|c_{s_i}|\le17\sqrt{JH}\).
The common slope \(k'=\sum c_{s_i}/\sum s_i\) has magnitude
at most \(32X/\sqrt H\), the apex displacement is below
\(.031H\) by \(2(17+.805\cdot32)E_0/\sqrt3<.031\), and
the next support radius can be \(Q'=.93H<2.05H'\).
Indeed \(.54-.064>.46,\ .89+.031<.93\), and
\(.89+.064+.0001<.97\) keeps the mixed pairs in the old
observation disk. On the circular crossing the distance to
each ray exceeds \(.35H\) by \(.889^2-.805^2>.35^2\).
On the flat cuts the spectator is absent since
\(.54-.0001>.055\) and \(.54-.0001>.031+32E_0\).
Thus the same geometric proof bounds the mismatch length there
by \(\delta_1(t)+\delta_2(t)+|c_t-c_{s_i}|+|k'||t-s_i|\).
This comparison uses only the portion of the fiber near the cut,
with the thresholds estimated on full fibers.

Here are the section choices. Put \(E=X/\sqrt H\). Exclude
\(D_s>1000J/H\), leaving the desired height bound by (4).
Also exclude the 20-neighborhood of each quarter-cell on which
the set with at least one sorting error at least one occupies
more than half. By (5) these cells have total length at most
\(3200J\). The remaining length is at least \(DH\), since
\[
                 .265-.001-161(3200)E^2>D
\]
for both rows below. If \(J=0\) use the zero-defect case of QJ6.

Average the mismatch bound with lag density \(\phi\) through
distance 20 and with uniform section in the remaining set.
On good cells the total integral of the two sorting errors
above the cap two (only the excess) is at most \(28800J\)
by the QJ12 argument of TRF (10). For their capped sum the
squared integral norm is at most \(12800J\) by (5).
Alternatively use cap .04 with squared norm at most \(208J\).
Between .04 and two the extra integral is at most \(40000J\)
because \((\min(x,2)-.04)_+\le25\min(x,1)^2\).
For a lag \(v\) split into \(n=\lceil|v|\rceil\) equal steps.
The center increment costs at most \(\sqrt{33Z}+740Z\) per
step by (3). As in TRF (10), each of the \(n\) step integrals
has substitution factor \(n\). Cauchy–Schwarz on the chain
costs one additional \(n\) inside the square root. Hence with
\(C=2\sum_{n=1}^{20} n^3\phi(n-1)\) the center costs at most
\(\sqrt{33C/D}\,E+740CE^2/D\).
The slope costs at most \(64fE\).
Consequently each section can be chosen with its averaged
mismatch at most \(C_1 E\), where
\[
 C_1=\sqrt{A_0/D}+(A_1+6100)E/D+\sqrt{271/D}+26 .
\]

| Applicable \(E\) | \(D\) | \(A_0\) | \(A_1\) | \(B_0\) |
| --- | ---: | ---: | ---: | ---: |
| \(\le .00062\) | .065 | 12800 | 28800 | 1700 |
| \(\le .000004\) | .26 | 208 | 68800 | 180 |

The thresholds \(c_{s_i}\) and the slope upper bound enter
separately, so the three choices are independent.

### Contraction and orientation

The product estimate of TRF gives \(I'\le3(C_1E)^2/4\).
Inserting (1) into (7) leaves square coefficient at least
\(.99-70\cdot11400\cdot.93gb>.92\). Solving for \(X'\) gives
\[
                X'\le2300gH^{3/2}+B_0 X/\sqrt H ,              \tag{9}
\]
where the first coefficient includes the square root of the tail
and \(B_0>\sqrt{3(4.04)/(4(.92))}\,C_1\) in the table.
For \(H\ge10^8\), the first row yields
\(2300gb+1700E_0/10^4<E_0\sqrt{.46}\).
For smaller parent radii the second bound of (8) gives
\(E\le80000g\cdot10^8<.000004\). In both ranges
\[
       2300+80000 B_0/\sqrt H<80000(.46)^{3/2}
\]
using the respective lower parent radii \(10^8,1.3\cdot10^6\).
This preserves both bounds of (8), using the second one alone
for small radii. The terminal \(X\) is below
\(80000g(1.3\cdot10^6)^{3/2}<.000048\).

Now apply [TRF, common orientation](THREE_CELL_TRANSVERSE_REFITTING.md#a-common-orientation-on-the-last-disk).
The bound \(X<.000057\) used there holds with room, (5) is stronger,
the radius-five windows remain inside the splice and \(1000g<10^{-15}\)
fits the score and gradient allowances (the tail cutoff remains
\(5-10^{-12}\)). Thus all the zeros on the last \(.96H\) disk
are regular with the same sign. The sector bound excludes every
lowest linear label on its boundary, giving absolute degree one.
The nesting proved above shows uniqueness back to the first disk.
Since \(.96a>10^{10}\), this proves IL2.

## IL3. From local separation to the unrestricted comparison

For \(e\le2\cdot10^{-21}\) use TRF2. On the additional band
consider an actual balanced planar maximizer with
\(S'_r(A)\le S'_r(T)\) at fixed shapes. Apply the proof of
[STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md#from-separation-to-a-single-junction-at-a-contact)
with singletons and initial spacing \(d_{\rm in}=10^{10}e\)
by IL2. The following are the changes in that argument.

1. With \(h>1.99\cdot10^{-21}\), the clipping at
   \(a_0\in(15.40,15.41)\), path and window bounds of STT (2)
   still give
   \[
     Y\le257(.005h+11hW),
   \]
   for \(W\) the sum of planar Gaussian densities at the junctions
   through radius \(a_0+16h\), and \(Y\) the larger of linear regret
   and Gaussian tilt of the clipping. In particular the loop test
   keeps the same Bessel interval and endpoints, the kernel
   corrections use \(h\le g\), and the unchanged seam and tails
   cost less relative to \(h\).
2. Cap the doubling of separations at \(4\cdot10^{-4}\).
   For a deletion with partner distance \(s\) the disk of radius
   \(.42s\) is still in the winner range above. Its area of each
   label exceeds \(.045s^2\). The tilt charge in the midpoint disk
   of radius \(.921s\) retains density ratio .98, since
   \(\exp(-16\cdot3\cdot.0004)>.98\). The overlap bound 46
   and the dyadic sum thus give at most \(40000Y/d_{\rm in}\).
   The rim estimate uses \(15.40-4.5(.0004)>15.39\) and remains
   below .001. At the final scale use disjoint disks of radius
   \(t=.0001\) for centers of norm at least \(2t\). On each,
   the least linear label at the center costs at least \(.7t\)
   per assigned point, and has area above \(.26t^2\).
   With the same density ratio their total weight is below
   \(6\cdot10^{12}Y\). At most one other center survives. Hence
   \[
        W\le .161+(40000/d_{\rm in}+6\cdot10^{12})Y .
   \]
   The coefficient returned to \(Y\) is below .02. Thus \(Y<500h\)
   and the weight outside the possible single central survivor is
   below .03. At most one genuine junction lies in \(B_1\).
3. For the winner gap tests of STT2 use
   \((R,d,t)=(1,.00005,.00002),(5,.04,.00025)\).
   In both cases \((d-t).26t^2\phi(R+t)\phi(0)>500g\).
   A violating winner would exceed the regret budget.
   The same covering argument on the radius-.1 circle therefore
   gives a genuine junction, and every genuine junction in \(B_5\)
   lies first in \(B_1\), then within .00007 of zero.
   [AS4](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
   uses only the unchanged .04 test here with PRJ2 and the
   internal cut, excluding further junctions through radius 21.
   [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) applies without a
   second-angle hypothesis and forces the tripod.

Finally a failure anywhere on the enlarged interval, including
an equality-only failure, gives a nonsimplex maximizer with this
derivative sign by [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md).
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
allows the planar reduction. This contradiction proves IL3
since \(g^2/2=8\cdot10^{-38}\). The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [real-power openness on compact subsets at power two](REAL_POWER_TRIPOD_PHASES.md)
apply as in TRF2. There is no uniform neighborhood in the power
parameter asserted as \(r\to1\).

## Verification and scope

With assertions enabled and python-flint installed, run in this directory

    python3 check_three_cell_integrated_lags.py
    python3 check_three_cell_transverse_refitting.py
    python3 check_three_cell_separated_triple_ties.py

The [new checker](check_three_cell_integrated_lags.py) encloses the
scalar margins of the estimates above. The other two check the
inherited constants at their original parameters. The analytic
comparisons and the applicability of the inherited arguments at the
new parameters require the proofs. These are internal checks.

The [remaining interval](THREE_CELL_COVERAGE.md) is
\((.9335,1-8\cdot10^{-38})\). The initial disk still has to be
large enough for the trace error and small enough for the midpoint
variation. The absolute terminal estimate (9) is a separate
restriction even if one can start with a good fit.
