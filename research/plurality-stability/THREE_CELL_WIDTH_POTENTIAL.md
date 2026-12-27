# A telescoping width cost for the two outer labels

Use \(e=\sqrt{2(1-r)}\), \(h=\sqrt{1-r^2}\), \(f=\phi(0)\) for
the standard normal density \(\phi\), and set
\(g=3\cdot10^{-8},\ a=18100,\ b=32800\).

* **WTP1.** On a forward half-strip of any compact measurable
  change of a Euclidean tripod, the two outer binary excesses
  together cost at most the relative cut plus a boundary integral
  of the third width. The boundary cost is quadratic at zero.
* **WTP2.** At every adjusted triple tie in \(B_{6.3}\) of
  an ordinary balanced planar three-cell maximizer, for
  \(0<e\le g\), there is a tripod fit with \(a\le H\le b\),
  vertex offset below \(.30H\) and positive mixed integral below .215.
* **WTP3.** All such ties are regular and separated by more than
  \(17300e\), without a contact or topology hypothesis.
* **WTP4.** For all ordinary measurable balanced Gaussian
  three-cell partitions in every dimension \(d\ge2\) and
  \[
                          1-4.5\cdot10^{-16}\le r<1
  \]
  the regular simplex cylinder is uniquely optimal up to
  orthogonal transformations, label permutations and null sets.

## WTP1. The cost at the starting section

Let \(J\) be the ordered relative Gaussian cut at unit displacement
against the tripod. In one ray frame use the descending indicators
\(P_1=A,\ P_2=1-B\) of [RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md#sorting-all-fibers-with-one-width-correction).
Their mass-matching thresholds are \(c_s-q_s,c_s+q_s\) at
tangential position \(s\), where \(2q_s\) is the third label's
length. Put \(G(x)=\mathbb E|x+N|\) for standard normal \(N\).
For \(s=t+l,\ l>0,\ \lambda=\sqrt3l\), set
\[
  H_l(x)=\int_0^x G'(\min(y,\lambda))\,dy\quad(x\ge0),\qquad
  D_i(s,t)=\iint |P_i(s,x)-P_i(t,y)|\phi(y-x)\,dx\,dy .
\]
Thus \(H_l\) follows \(G-G(0)\) up to \(\lambda\), then its
tangent. Write \(Z(s,t)\) for the nonnegative sum of sorting,
centering and width slacks in [QJ10](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#the-sorting-and-centering-slacks),
using the full inversion region in one order of the width
calibration as in RSO3. Its integral on \(s>t\) is at most \(J\).
We claim
\[
 Z(s,t)\ \ge\ \phi(l)\left[\sum_{i=1}^2(D_i(s,t)-G(0))
                     +2H_l(q_s)-2H_l(q_t)\right].               \tag{1}
\]
Each binary excess is nonnegative by the absolute signed difference
bound used in RSO3. In particular with any \(T\ge0\), on
\(t\ge T,\ 0<l<L\), the integrated sum of the two excesses
with density \(\phi(l)\) is at most
\[
 J+2\int_0^L\phi(l)\int_T^{T+l}H_l(q_x)\,dx\,dl .              \tag{2}
\]
The right boundary vanishes since \(q\) is eventually zero.
For an interval of starts \(T\le t<S\) subtract the corresponding
boundary at \(S\) and use only the integral of \(Z\) on those
starts. Thus adjacent intervals in the same frame cancel their
common boundary exactly, for any number of cuts.

### Proof of the pair inequality

Write \(v=|q_s-q_t|\). Sorting and centering give
\(\phi(l)(D_1+D_2-2G(v))\). If \(q_t\ge q_s\), the width
triangle in RSO3 supplies at least
\(2\phi(l)(G(v)-G(0)-H_l(v))\). Since \(H_l'\) is nonnegative
and increasing, \(H_l(q_t)-H_l(q_s)\ge H_l(v)\). This proves
(1) even when the decreasing width incurs zero inversion cost.

For \(q_s>q_t\), in the positive normal half-plane take
\[
                 q_t<x<q_s,\qquad q_t<y<x+\lambda .
\]
The point on section \(s\) has the third label after centering,
the one on \(t\) does not, and \(-s-x/\sqrt3<-t-y/\sqrt3\).
In [J10](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement)
the inversion costs two and the kernel contains twice the
direct Gaussian. Thus this region alone contributes at least
\[
 4\phi(l)\int_{q_t}^{q_s}\int_{q_t}^{x+\lambda}\phi(y-x)\,dy\,dx
 =2\phi(l)\left[G(v)-G(0)+G'(\lambda)v\right].
\]
This covers the required increase of \(H_l\). The extra strip
\(x<y<x+\lambda\) pays for subsequent decreases.

### From one nearly binary section to a pin

Fix a typical \(T\ge0\) with
\(D_T^+=\int_0^3 Z(T+l,T)dl\), and write
\(F(x)=G(x)-G(0)\). In (2) with \(L=3\), the extra term
is at most \(2F(q_T)+2.51D_T^+\). Indeed \(F(x)\le f x^2\)
and \(F(x+y)\le2F(x)+2F(y)\) for nonnegative arguments
by convexity and \(F(2x)\le4F(x)\) from decreasing \(G''\).
For \(x>0\),
\[
 H_l(q_{T+x})\le2F(q_T)+2F((q_{T+x}-q_T)_+).
\]
Exchange the two integrals and use \(\int_x^3\phi\le
\sqrt{\pi/2}\phi(x)\). More precisely the first term costs
\(4F(q_T)\int_0^3 l\phi(l)dl\le 2F(q_T)\).
The growth bound above pays \(2\phi(x)F((q_{T+x}-q_T)_+)\)
from \(Z(T+x,T)\), so the second term costs at most
\(2\sqrt{\pi/2}D_T^+<2.51D_T^+\) when \(D_T^+>0\).

Suppose the support disk radius is \(Q=qH\) and for some
\(E>0\) we have
\[
 J\le E^2H,\quad T\ge l_0 H,\quad
 q_T\le21E,\quad D_T^+\le800E^2 .
\]
Then the integral in (2) is bounded by \(E^2(H+2500)\).
On the starting section itself (1) gives a binary excess
integral over lags through three at most \(D_T^++F(q_T)\).
The integrated excesses in both cases dominate the corresponding
integrals of \(2\phi(l)F(c_{t+l}-c_t)\) by Jensen's inequality
on the two threshold shifts. Apply the right average from
[DPC2 (4)](THREE_CELL_DOUBLE_PROJECTION.md#pinning-and-choosing-the-sections)
to the full center. Its derivative and pointwise bounds use
only this last integrand. In detail the weight for the derivative
is \(l k_0(l)/M_0\) on \([0,3]\), \(k_0=2f\phi\),
\(M_0=\int_0^3 l^2 k_0(l)dl>.38\). The right average vanishes
at \(Q\). Integrating its derivative from \(T\) to \(Q\)
uses square-root coefficient \(1/\sqrt{.38}\) and linear
coefficient 3.2. The pointwise correction at \(T\) uses
\(\sqrt{2.7}\) and 1.1 on the starting integral. Thus
\[
 \frac{|c_T|}{EH}\le
 \sqrt{(q-l_0)(1+2500/H)/.38}
 +3.2E(1+2500/H)+(\sqrt{6250}+10000E)/H.                       \tag{3}
\]
The leading coefficient of \(\sqrt{q-l_0}\) tends to
\(1/\sqrt{.38}\), compared with 4.68 in the first pin of
[RCS2](THREE_CELL_REPEATED_CIRCLE_SEARCH.md#the-pin-and-the-cost-of-choosing-a-section).
The sections between the anchor and the exterior can contain
all three labels.

## WTP2. The first moment of a four-jump filling

Use [POI3](THREE_CELL_PAIRED_ORIENTATION.md#poi3-reusing-the-cost-of-a-failed-search)
with \(w=1.26b,\ l=4.05b,\ m=5.6b,\ u=11.2b,\ R=u+1000\).
The inner calculation through \(m+1000\) uses
\(g(m+1100)<.0062,\ 6.6g(m+1000)<.041\).
The outer density factors .931 and 1.074 follow by
\(6.4g(R+40)+.0001\), and \(6.6gR<.074\).
The same lower cut \(6fq-660\), upper coefficients 3.45
and 3.545 from 2900, and exterior integral bound \(5.3q\)
pass with these radii. Use the following trace tests.

| Jumps at most | Confidence loss | Limit on \(N\) | Exterior limit | Require \(\delta\) below |
| ---: | ---: | ---: | ---: | ---: |
| 4 | .004 | 550 | 1050 | 1.959 |
| 3 | .017 | 380 | 500 | .966 |
| 3 | .12 | 75 | 92 | .76 |

For the first row the interior length in the unit disk is
at most \(3.465\) by [PSC2](THREE_CELL_PAIRED_SECTOR_CHANGES.md#finding-the-first-trace).
Its vector first moment has norm at most 2.4. Each chord
of length \(s\) contributes norm \(s\sqrt{1-s^2/4}\le1\),
and a centered radius contributes \(1/2\). For the two trees,
each has a trunk of length \(t=\cos x-\sin x/\sqrt3\)
and two branches of length \(2\sin x/\sqrt3\), where \(x\)
is the corresponding half-angle in \([0,\pi/3]\).
Its contribution has norm at most
\[
                   t^2/2+2\sin x(1+t)/\sqrt3<1.2 .
\]
Use 100 equal intervals with \(t\) at the left endpoint and
sine at the right. This covers all fillings used there.

For a first-row circle of radius \(q\) use the segment
calculation [ACA1](THREE_CELL_ANGULAR_CANCELLATION.md#aca1-moving-the-vertex-absorbs-the-first-angular-moment)
on every edge. With \(A=6.31eq\) the upper Taylor error in
length units is at most \(2A^2\), since
\(3.465(\exp(.074)/2+22/(6.31l)^2)<2\).
The interior correction is therefore at most \(2.55A\).
The exterior still costs at most
\((1+6.6eq)(2f(80)+2100)+10^{-40}\).
Using ACA2 (3) with mass coefficient .65 gives
\[
 K(q)\le 2f(3.465q+80)+2101+29eq^2 .
\]
Indeed the unweighted base is below \(2.85q\), and
\[
 \frac{6.4(1+16/l)2.85+.65\pi-6.4(3f-660/l)
       +2f(6.31)2.55+6.6(160f+2101)/l}{1-6.4g(R+16)}<29 .
\]

If no second-row circle occurs in \([w,m]\), put
\(A_0=.966(l-w-5.3l/380)\), a lower bound for
\(\int_w^l\delta\). With
\(C(q)=.465q+80+(2101+29gq^2)/(2f)+1600+300\log(q/w)\),
the tests are
\[
 \begin{split}
 1.46u+2000-A_0 &<1.959(u-l-5.3u/550),\\
 C(q)-A_0 &<1.959(q-l-200-5.3q/550) &&(m\le q\le u),\\
 C(q)&<.966(q-w-200-5.3q/380) &&(l\le q\le m).
 \end{split}
\]
Check the last two at both endpoints by convexity. As in POI3
these produce a first-row circle, allow repeated reductions
by at least 50 while above \(m\), and contradict the assumed
absence. For the resulting second-row circle use the POI3
function \(B\) from [SCM2 (8)](THREE_CELL_SIGNED_CUT_MOMENT.md#integrate-before-bounding-the-jump-angles)
minus 830 at the present \(g\). With \(v=1.95b\),
\[
 \begin{split}
 B(m,500)+1600+300\log(m/w)&<.96(v-w-200-5.3(2b)/380),\\
 B(v+50,500)+1600+300\log((v+50)/b)&<.76(w-b-200-5.3w/75).
 \end{split}
\]
These give a second-row circle below \(v+50\) and a last-row
one below \(w\), with \(B(w,92)<660\). The two choices of marks,
sorting excess below .239 and vertex tests at .64 and .30 in
POI3 pass unchanged at \(g\). This proves WTP2.

## WTP3. A short binary window and the full center

Use [RCS2](THREE_CELL_REPEATED_CIRCLE_SEARCH.md#simultaneous-checks)
with these rows. The observation radii in units of \(H\) are
.96 through row 3, then .95 and .91. The offset bound is \(v\),
the sector error \(w\) and the winner disk radius \(t\).

| Row | \(Q/H\) | \(w\) | \(v\) | \(t\) | \(l_0\) | \(u\) | Cap | Scale | Motion | Next binary cutoff |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1.30 | .177 | .205 | .040 | | | | | | |
| 1 | 1.205 | .145 | .168 | .033 | .62 | .757 | .779 | .45 | .052 | .56 |
| 2 | .831/.45 | .15 | .174 | .034 | .625 | .757 | .78 | .45 | .055 | .53 |
| 3 | .835/.45 | .10 | .116 | .032 | .55 | .79 | .826 | .42 | .03 | .53 |
| 4 | .856/.42 | .10 | .116 | .049 | .55 | .79 | .826 | .42 | .02 | .53 |
| 5 | .846/.42 | .19 | .22 | .09 | | | | | | |

On each interval of length 100 in \([a,b]\), write \([L,U]\)
for its current scaled interval. With \(q=Q/H\) use the positive
root \(E\) of
\[
 (.987-BgUq)E^2-CgUq^{3/2}E=(P+10^{-14})/L .
\]
This bounds \(\sqrt{J/H}\) by [POI3 (4)](THREE_CELL_PAIRED_ORIENTATION.md#the-vertex-and-the-splice),
with \(C=11.6\) for \(qL\ge20000\) and 12.4 otherwise.
Indeed \(1300<qL\le qU<50000,\ g(qU+32)<.00130\).
The midpoint, mass, Hessian and tail checks persist at \(g\).
On the same [FWI2](THREE_CELL_FORWARD_WIDTH.md#fwi2-an-unconditional-relative-cut-comparison)
mesh with .079, \(B=355\) works always, 210 through
\(J/Q=.0009\), and 205 through .000625. The successive roots
meet these cutoffs, starting at \(P=4.04(.215)\) and keeping
the same splice in rows 0 and 1. In the first negative
projection test replace .511 by .513 since
\(.508+7(.000625)<.513\). The moving anchor of FWI1 is valid
there. Keep the second test and the improved winner fraction
of POI3 for \(tL>72\).

### The first selection

For row 1 use [BCW1](THREE_CELL_BINARY_WINDOWS.md#bcw1-localizing-the-two-section-excess)
on \([l_0H-11,uH+11]\) with central half-width \(W=wH\).
Here the observed window extends only through \(1.25W\), since
\(\sqrt{(u+11/L)^2+(1.25w)^2}+v<.96\). All observed forward
sections are binary there and agree with the step for \(|x|>W\)
by sector exclusion. In the proof of BCW1 keep \(|h'|\le W/4\)
for normal displacements \(h'\). If an endpoint is outside
the observed window, the extended difference at such lags is
zero. The same symmetric subtraction gives the restricted
integral of \(2(D_{h'}-|h'|)\) for the binary extensions.
On the omitted lags \(D_{h'}-|h'|\le4W\) by comparison
with the reference step. Since \(W/4>600\) the extra
integral is below \(10^{-50}\) by the Gaussian tail. Thus
BCW1 (1) costs at most \((1+10^{-20})E^2H\), as \(E>10^{-8}\)
in this row.

Use [TSA3](THREE_CELL_TWO_SIDED_ANCHORS.md#selection-costs)
on these extensions, so the integral of the squared error
capped at one is at most \(3E^2H\), including the tail by
\((1-2\phi(3)/3)f(1-7/48)>(1+10^{-20})/3\).
Require the extension error at most \(\min(.15,24E)\),
both full errors at most \(42E<1\) and \(D_T^+\le800E^2\).
By RSO3 (7a), WTP1 and the preceding estimate the retained
length is at least \(DH\), where
\[
 D=u-l_0-.018-134E^2,\qquad
 20/42^2+3/24^2+1/800<.018 .
\]
The two full thresholds lie in the observed window since
its step margins exceed one. The signed mismatch on the
window is at most half the full error, so both thresholds
are within \(21E\) of the extended mass-matching center.
This gives \(q_T\le21E\) and the same error for \(c_T\).
The smoothed half threshold adds at most \(12.1E\)
by [DPC2 (2)](THREE_CELL_DOUBLE_PROJECTION.md#a-threshold-from-a-single-section).
Thus (3) plus \(45/H\) bounds its absolute height divided by
\(EH\). Call this upper bound \(C_0\), using \(L\) for \(H\).
Then \(C_0/l_0<2.6\). Use RCS2 (3) with
\[
                 c=\sqrt{6.67/D}+2.1+3.34E/D.
\]
Indeed \(2f(2.6)<2.1\), and the coefficients 6.67 and 3.34
cover the enlarged binary budget in both lag directions.
On all actual flat crossings through displacement 11 the
extended labels agree with the actual ones by sector exclusion,
including the observed portion beyond the window.

### Finishing the local comparison

In rows 2 through 4 use the unchanged full binary selection
of RCS2, with slope at most \(3.75E\). In all four rows take
\(P'=3.03c^2 E^2\). The RCS2 joint rotation and translation
test, forward projections, containment, section lengths and
inherited binary margins pass on all 147 intervals. The
terminal estimate is \(\sqrt J<.100\). In each actual
observation disk at a remaining tie use POI2 as in POI3,
since \(.100^2<.026\) and the conditional scale correction
still gives \(2f\sqrt{14}(.026)/(1-g^2/4)^{3/2}<.0779\).
This gives regularity and a common orientation. Degree and
nesting give one tie through the first observation radius
as in RCS2, and \(.96a>17300\) proves WTP3.

## WTP4. Unrestricted optimality

Take \(2.7\cdot10^{-8}<e\le g\). At a planar maximizing
partition with fixed-partition derivative at most that of
the tripod apply [POI4](THREE_CELL_PAIRED_ORIENTATION.md#poi4-charging-both-directions-of-the-exit-test)
with \(d_0=17300e,\ \tau=.46\sqrt{d_0}\). Now
\(10900e<\tau<.0105\). The area tests pass with 10900 in
the third row. Keep the paired coefficient 690 using the
same .042 projection bound. The unpaired coefficient is below
\(1/((\sqrt3/20-.0105)(.20)(.93)(.46)^2)<335\).
Thus the junction density sum obeys
\[
                   W\le f^2+z_{\rm rim}/h+1025Y/d_0 .
\]
Keep the two clippings, preliminary packing, surface factor
and coefficient 570 of POI4. The seam tests still fit both
bases with the prescribed slacks. The four regret steps give
feedback \(24(.49+570g)1025/17300<.70\) and bounds
\(4\cdot10^{-6}\) and \(9\cdot10^{-12}\) on \(Y\) respectively
when each clipping is available. The ten depth tests at
regret \(4.1\cdot10^{-6}\) pass with initial loss .00022 by
\(1.36(5000g+.0000015(.2))<.00022\). The pure directions
and wedge argument exclude all ties outside \(B_{.14}\),
giving the second clipping. The two gap tests and the weight
apart from a possible survivor again give exactly one tie.
Use the [SRB5 strip](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip)
with radius \(3\cdot10^{-6}\ge100e\). Its projection length
suffices and \(.000057+.000003<.0000605\). The unique
regular tie is within .00007 of zero, so
[FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) forces the centered tripod.

Apply [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) starting
at POI4 to exclude both strict and equality failures outside
the orbit. [Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces every three-cell maximizer to a planar one. Since
\(g^2/2=4.5\cdot10^{-16}\), WTP4 follows. The
[balanced low-influence voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
holds at each fixed rate, and [real-power openness](REAL_POWER_TRIPOD_PHASES.md)
holds on compact subsets at power two.

## Checks and limitations

Run with python-flint and assertions enabled.

    python3 check_three_cell_width_potential.py
    python3 check_three_cell_paired_orientation.py
    python3 check_three_cell_repeated_circle_search.py
    python3 check_three_cell_binary_windows.py
    python3 check_three_cell_double_projection.py

The [directed arithmetic](check_three_cell_width_potential.py)
checks the boundary constants, four-jump moment and search,
signed envelopes, 147 radius intervals, depth and both
clippings. The analytic arguments require mathematical review.
The [remaining unrestricted interval](THREE_CELL_COVERAGE.md)
is \((.9335,1-4.5\cdot10^{-16})\).
Equation (2) telescopes in a fixed frame. When the tripod
moves the widths are measured on different lines. This proof
retains a separate transfer estimate on each moved splice.
