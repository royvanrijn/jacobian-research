# Refitting a tripod across three transverse cuts

Write \(e=\sqrt{2(1-r)}\) and \(h=\sqrt{1-r^2}\). Use the
centered winner prices and the adjusted triple ties of
[STT1–STT3](THREE_CELL_SEPARATED_TRIPLE_TIES.md).

* **TRF1.** At \(0<e\le2\cdot10^{-21}\) every adjusted triple tie
  in \(B_{15.5}\) of an ordinary balanced planar maximizer is
  regular. Distinct such ties have distance greater than \(6\cdot10^{10}e\).
* **TRF2.** For every \(d\ge2\) and
  \(1-2\cdot10^{-42}\le r<1\), the regular simplex cylinder
  uniquely maximizes balanced three-cell Gaussian noise stability
  over ordinary measurable partitions, up to orthogonal maps,
  permutations and null sets. The balanced low-influence voting
  bound follows at each fixed rate.

The issue in STT2 is the possibility of two genuine junctions
separated by between \(.001h\) and \(10^9 e\). We separate two jobs.
At each scale, sector inclusion
confines every other zero to the next disk, even when the error
is too large to control the derivative at a zero. Only on the
last disk do we prove a common orientation. A small relative
cut at the outer scale gives long strips in which only two labels
win. Each strip can be cut at its own best transverse section.
Three such sections determine a new regular tripod. The error
across a section is quadratic because it enters on **both** sides
of the cut. This gives a factor proportional to the reciprocal
radius in the energy estimate. No interface graph is required.

[Cinti–Serra–Valdinoci, Theorem 1.19](https://arxiv.org/abs/1602.00540)
gives a flatness result for stable sets in dimensions two and three
under the kernel hypotheses there. Our three labels, volume
constraint and varying midpoint weight require a different local
argument. The inputs here are the Euclidean sorting slacks,
one-rate replacements and winner area bounds.

## Normalization and comparisons

Fix any proposed tie \(p\) of the maximizer \(A\) in \(B_{15.5}\).
Use noise coordinates of length \(e\) about \(p\) until the last
section. The planar displacement kernel is \(G\), the unit Gaussian.
Write \(\phi,\Phi\) for the corresponding one-dimensional density
and distribution, \(f=\phi(0)\). Cuts count ordered pairs, with
cost one for different labels. A disk cut counts all pairs with at
least one endpoint in the disk. Divide the physical cost by \(e^2\)
times the midpoint density at the local center. The remaining
weight is the ratio of midpoint densities of coordinate variance
\(1-e^2/4\). We use [the replacement and winner disk estimates](THREE_CELL_SEPARATED_TRIPLE_TIES.md#a-replacement-bound-and-winner-disks)
throughout. In particular every winner has area above \(.26t^2\)
on its radius-\(t\) disk for \(16000\le t\le2\cdot10^{-5}/e\)
at the centers in use.

For \(6.5\cdot10^{10}\le R\le2.4\cdot10^{14}+1000\) the unweighted
disk cut at \(p\) is at most \(3.35R\), and every unweighted
improvement supported there is at most
\[
                        120eR^2+10^{-99}.                    \tag{1}
\]
Indeed for displacements through 32 the ratio differs from one
by at most \(16eR\), by the Gaussian exponent. The global ratio
is below \(\exp(130)\). Each tail costs below \(10^{-100}\).
Averaging constant fills gives unweighted cost at most
\(2f(4\pi/3)R\), by directional slicing of the circle. The
mass cost is at most \(1.6\pi eR^2\) since the marginal ratio
is below 1.01. This gives the disk bound and then (1) by
flattening both cuts of cost at most \(3.35R\).

For much smaller errors use a domain \(\Omega\), with a regular
tripod \(Y\) of apex \(o\). Let \(U=A\) on the domain and \(Y\)
outside. Suppose \(\Omega\subset B_Q(o)\), \(6\cdot10^6\le Q\le
1.11\cdot10^{12}\), with \(o\) within \(1.11\cdot10^{12}\) of \(p\).
Write \(m=|\{U\ne Y\}|\), \(J\ge0\) for the unweighted ordered
relative cut of \(U\) against \(Y\), \(X=\sqrt J\). Normalize at
\(o\). By [AG1](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md) and
[STT1, Pinning with a truncated weight](THREE_CELL_SEPARATED_TRIPLE_TIES.md#pinning-with-a-truncated-weight),
\[
 .99J\le70e m+4.04 I+10^{-49},\quad
 I=\int_{\Omega\times\Omega^c,\ |x-y|\le20}
 G(x-y)1_{\{A\ne Y\}}(x)1_{\{A\ne Y\}}(y)\,dx\,dy .           \tag{2}
\]
Indeed the expansion in AG1 works for any domain. The local
weight is below 1.01. For the omitted mixed tail use this bound
through 32, then the global bound, costing at most
\(8\pi Q^2\exp(-200)+8\pi Q^2\exp(130-512)\).
Projecting the weight argument onto \(B_{2Q}(o)\) costs less
than \(10^{-100}\). Its Lipschitz bound \(17e\) costs \(68e m\)
by [EP2](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md)
applied after subtracting .99. The mass cost is below \(2e m\).

## A first fit in a prescribed range

We construct a pinned tripod on a disk of radius
\[
             a=6.5\cdot10^{10}\le H\le b=5.55\cdot10^{11}
\]
at \(p\), with \(Q=2H\) and \(I\le1430\).
Here and below the additive budgets include the tails.

Use [sharp ternary smoothing](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md)
with noise length one and cutoff 20. Write \(v\) for the three
smoothed clock scores, \(P\) for half their summed total variation,
\(d\) for half the label \(\ell^1\) distance and \(K(R)\) for
the unweighted disk cut of \(A\). On the radii in use
\[
 2fP(B_R)\le K(R+40)+10^{-40},\quad
 \int_{B_R}d(A,v)\le2.4K(R),\quad
 P(B_R)\le4.21R .
\]
On a circle of radius \(q\) let \(V(q)\) be the tangential
variation integral with the same factor one half. Form the
step trace of [MF4](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md#find-a-good-boundary-trace)
with confidence \(1-\gamma\), extended radially as \(T_q\).
Its jumps cost at least \(1-2\gamma\) each. Put
\[
 E_\gamma(q)=\int_{0}^{20} \Phi(-u)
  \int_{\partial B_{q+u}}1_{\{A\ne T_q\}}\,ds\,du .
\]
An exterior point at depth \(u\) can enter the disk only by
crossing its supporting line normal to the radius. Thus this
bounds the mixed integral with just exterior mismatch and
displacement at most 20. The two moments of \(\Phi(-u)\) on
the positive half-line are \(f,1/4\) by Fubini. For
\(a\le l<L\le2.4\cdot10^{14}\),
\[
 \int_l^L E_\gamma(q)dq\le C_\gamma L,\qquad
 C_{.01}=350,\quad C_{.035}=98.                                \tag{3}
\]
Here one can select using the measurable upper bound below.
At the trace use
\[
 d(v,T_q)\le (1-v_{A})/\gamma .
\]
Indeed if the labels match then \(d(v,A)\le1-v_A\) since
\(\sum v_i\le1\). Otherwise \(v_A<1-\gamma\) and the distance
is at most one. For the smoothed probabilities \(u_i\) before
the clock transformation, \(1-v_A\le1.2(1-u_A)\) pointwise.
By domination of the smoothing kernel by twice \(G\),
the integral of \(1-v_A\) is at most \(2.4K(R)\) on \(B_R\).
This avoids paying twice for the lost sum of the clock scores.
Integrate radial variation out to \(q+u\) and add \(d(A,v)\)
there. The arc-length ratio is below 1.001, and after integration
in \(q\) the variation term costs at most \(1.001u P(B_{L+20})\).
The resulting bound is
\(1.001[f(1/\gamma+1)8.05+4.21/4](L+20)\).

First use \(\gamma=.01\) and call a radius acceptable when
\(E_\gamma\le10^8\). On \([2\cdot10^{13},2.4\cdot10^{14}]\)
there is an acceptable \(q_1\) with \(V<4.9\) by (3) and
the disk variation bound. This gives at most four jumps. Use
[JL1, Two circles](THREE_CELL_JUNCTION_LOCALIZATION.md#two-circles)
for the straight filling of length at most \(3.65q_1\). In
particular in the repeated-label case use the smaller of
\(4\cos z\) and \(2+4\sin z\) in units of the radius, splitting
at \(z=.424\). For three or fewer jumps use at most three radii.

For an acceptable filling of length \(kq\), \(q\ge b\), directional
slicing of the filling with radial exterior gives
\[
  2fP(B_{q-40})\le2f(kq+80)+2\cdot10^8+120e q^2+1,
  \qquad P(B_{q-40})\le(k+.001)q .
\]
The continuation adds at most 80 in the width-20 shell. Crossing
pairs changed by the exterior cost at most \(2E_\gamma\) plus
the tail. This uses (1) at \(q\). Thus on \([b+100,q_1-50]\)
there is an acceptable circle with \(V<3.92\) and at most
three jumps, by \(3.651q_1\) and (3).

To move this last estimate to the **fixed** radius \(b\), take
the infimum \(q_*\) of such acceptable circles with \(V<3.92\)
on that interval. Taking limits gives \(P(B_{q_*-40})\le
3.001q_*\). Between \(b+100\) and \(q_*-40\) the variation
is at least 3.92 except on length at most \(350q_1/10^8\).
Subtracting this lower bound, or just using monotonicity when
the interval is empty, gives
\[
 P(B_b)\le3.001(b+140)+3.92(350)q_1/10^8<3.01b .
\]
Finally on \([a,b]\) use \(\gamma=.035\). Since
\(3.01/3.72+98/1350<1-a/b\), we can take \(H\) with
\(V<3.72,\ E_\gamma\le1350\). There are at most three jumps.

Use the chord or Fermat construction of
[MF6–MF7](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md#pin-the-configuration-outside-a-favorable-radius).
At incidence at least .01 the arc swept per endpoint at radius
\(H+u\) is at most \(101u\) for \(0\le u\le20\). Indeed the
radial derivative along the line is increasing, and the
arc-length ratio is at most 1.001. This adds at most \(303/4\) in
the weighted shell integral. For constant, degenerate or grazing
cases use the radial exterior with a default label on a halfspace
containing \(B_{.35H}\), by the arc bound 2.25 in
[JL1, Pinning and grazing exits](THREE_CELL_JUNCTION_LOCALIZATION.md#pinning-and-grazing-exits)
or the \(120^\circ\) bound in MF6.

For these default cases and the chord, every unweighted gain
inside the pinned disk is at most \(120eH^2+5900\) by (1)
and the ordered crossing error of at most \(4(1430)\) plus
tails. Apply [MQ3](THREE_CELL_NEAR_ONE_LOCAL_MESOSCOPIC_DEFECT.md)
as in MF7, on the default side or on both sides of the chord.
For the label absent from the model this bounds its area on
the radius-\(tH\) disk by
\[
 N tH^2\sqrt{30800(120eH+5900/H)}< .26(tH)^2
\]
with \((N,t)=(1,.35)\) or \((2,.9)\), respectively. This is
impossible at \(p\). For the remaining tripod the apex lies
in the disk, and (2) with \(I\le1430\) proves the asserted
initial inequality.

## Estimates on full fibers

Use any of the three outgoing rays of \(Y\) as positive
tangential axis \(s\), with normal coordinate \(x\) and origin
\(o\). On a full fiber write \(c_s\pm q_s\) for the two sorted
thresholds of \(U\), \(\delta_i(s)\) for the \(L^1\) errors of
the two outer indicators against their mass-matching halflines,
and \(q_Y(s)=\sqrt3(-s)_+\). Write \(\Psi(v)=\min(v^2,|v|)\).
We use [QJ6–QJ12](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#polynomial-coercivity-by-neighboring-fibers).
On the whole band \(0<s-t\le1/2\), the nonnegative slacks
\(S_1+S_2+C+W\) integrate to at most \(J\), by restricting
the same decomposition as QJ10 to this band. Put
\(d=|q_s-(q_t-\sqrt3(s-t))_+|/\sqrt3\). Then
\[
 \Psi(c_s-c_t)\le90(C+W),\quad \Psi(d)\le11W,\quad
 \sum_i\Psi(\delta_i(s)-\delta_i(t))
       \le400(S_1+S_2)+1800(C+W).                              \tag{4}
\]
The positive increment of \(|q-q_Y|/\sqrt3\) is at most \(d\).

We need the following version of the
[absolute sorting estimate](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md#an-absolute-sorting-estimate)
\[
                     \int\sum_i\min(\delta_i^2,1)\le3500J .      \tag{5}
\]
For threshold displacement at most 1.5 the coefficient for
the sum of truncated squares at both ends is at least
\(\phi(1/2)e^{-2.25}/(90\sqrt2)>1/3500\) in \(S_i\).
If either displacement exceeds 1.5, then
\(|c_s-c_t|+\sqrt3d>1.5-\sqrt3/2\) by QJ8. If both terms
before multiplication by their factors are at most one, (4)
gives \(3500(C+W)>4\) by
\(4(\sqrt{90}+\sqrt{33})^2<3500(1.5-\sqrt3/2)^2\).
A term above one gives this directly. Now integrate over the
whole band, counting both ends with total weight one.

Keep the quadratic term in the integrated chain bound in the following form.
\[
                  m\le515 Q^{3/2} X+14920 QJ .                \tag{6}
\]
Indeed QJ7 applied to the two threshold shifts gives at most
\(2\sqrt{285}(\sqrt{90}+\sqrt{33})Q^{3/2}X+
36(220)QJ\). For sorting charge the whole possible mismatch
\(2Q\) on fibers where either error reaches one, and use
Cauchy–Schwarz on the others. This adds at most
\(7000QJ+\sqrt{14000Q}X\). Throughout, \(Q\ge6\cdot10^6\)
and \(.99-70(14920)eQ>.987\). Thus (2) implies
\[
 X\le36600 e Q^{3/2}+\sqrt{(4.04I+10^{-49})/.987}.
\]
Initially \(X/\sqrt H\le\sqrt{5900/H}+36600e\,2^{3/2}H
<.00032\) by convexity and the tests at \(a,b\).

## A smaller comparison from three independent cuts

Maintain the splice \(U=A\) on \(B_H(p)\), \(U=Y\) off
\(B_Q(o)\), \(H\le Q\le qH,\ X\le E\sqrt H\). The first
step uses the outer row. Thereafter use the inner row, stopping
at the first \(H<1.2\cdot10^7\). The sector estimate applies
also at this last scale, where \(H\ge6\cdot10^6\).

| Step | \(q\) | \(E\) | sector error \(w\) | apex offset \(d_0\) | cut range \([l,u]\) | cap \(v\) | next \((H',Q')/H\) |
|---|---:|---:|---:|---:|---|---:|---|
| Outer | 2 | .00032 | .12 | .139 | [.47,.67] | .80 | (.33,.97) |
| Inner | 3 | .000073 | .06 | .07 | [.58,.815] | .89 | (.50,.95) |

If \(J=0\) the estimates involving choices with zero integral
hold almost everywhere, or directly use \(U=Y\) by QJ6.

On quarter-length cells starting at \(-Q\) use the
[last endpoint estimate of BNE](THREE_CELL_BINARY_NORMAL_ENERGY.md#the-last-step-of-the-fiber-chain).
Let \(D_s\) be the integral of \(C+W\) against the preceding
cell at fixed \(s\), zero outside the support interval. Then
\(\int D_s ds\le J\), and
\[
 |c_s|+|q_s-q_Y(s)|\le
 12(\sqrt{90}+\sqrt{33})\sqrt Q X+1760J+
 2\sqrt{246D_s}+440D_s .                                      \tag{7}
\]
For the center alone use \(12\sqrt{90Q}X+1440J+
2\sqrt{90D_s}+360D_s\). These follow by averaging chains
of independent uniform points from the exterior cell using
\(v\le\sqrt{\Psi(v)}+\Psi(v)\) for positive increments.

Except on length \(2\cdot10^5J/H\), (7) is below
\((w-.03)H\) by taking \(D_s\le5\cdot10^{-6}H\).
Thus every winner in \(B_{.97H}(p)\) has distance at most
\(wH\) from its own model sector. Make it an outer label.
On the radius-\(.03H\) disk at a proposed violation its sorted
halfline misses the disk except on the exceptional fibers.
By (5) its area is at most
\[
 .06H(2\cdot10^5J/H+3500J)+\sqrt{3500(.06H)J}<.26(.03H)^2 ,
\]
contradicting the winner estimate. The farthest sector from
a point is at distance at least \(\sqrt3/2\) times its distance
from \(o\). In particular \(|o-p|<d_0 H\), and every adjusted
triple tie in the closed disk of radius \(.96H\) about \(p\)
has distance from \(p\) below
\[
                         2d_0 H < .96 H'.                     \tag{7a}
\]
This uses the next radius only before stopping. It is the annular exclusion. It compares distances from the
same \(p\) at successive steps and requires no coherence between
the orientations chosen at different scales.

Before stopping choose one section \(s_i\in[lH,uH]\) per
frame, with \(|c_i|=|c_{s_i}|\le M\sqrt{JH}\). Use these
bounds, including the cut costs proved below.

| Step | height \(M\) | slope \(K_0\) | apex motion \(d_1\) | available fraction \(D\) | mixed coefficient \(B_0\) |
|---|---:|---:|---:|---:|---:|
| Outer | 170 | 362 | .16 | .08 | 2300 |
| Inner | 205 | 354 | .05 | .22 | 1600 |

Write \(\tau_i\) for the old rays and \(n_i\) for their common
quarter turns. There is a new labeled regular tripod \(Y'\)
with its lines in the respective old frames given by
\[
 x=c_i+k(t-s_i),\qquad
 k=\frac{\sum_i c_i}{\sum_i s_i},\qquad
                    |k|\le K_0\sqrt{J/H}.                     \tag{8}
\]
Indeed \(M/l<K_0\), the three intercepts sum to zero and
the normals \(n_i-k\tau_i\) form a regular triple. Their
projections give
\[
 |o'-o|\le (2/\sqrt3)(M+u K_0)\sqrt{JH}<d_1H .
\]
Rotate by \(\arctan k\) and preserve the labels. Use
\[
 \Omega'=B_{vH}(o)\cap\bigcap_i
               \{z:(z-o)\cdot\tau_i<s_i\}.
\]
It contains \(B_{H'}(p)\) and lies in \(B_{Q'}(o')\), since
\(l-d_0>H'/H,\ v+d_1<Q'/H\). The new apex is within
\((d_0+d_1)H\) of \(p\). For a mixed pair of length at
most 20 both endpoints lie in \(B_{(v+.0001)H}(o)\)
inside \(B_{.97H}(p)\).

For a crossing of the circular boundary, the interior point
has norm at least \((v-.001)H\) relative to \(o\), with
projections at most \(uH\) on the rays. Its distance to each
ray exceeds \(.35H\). Hence its label agrees in \(A,Y,Y'\)
by winner inclusion and continuous change of pose. The motion
of a ray at these distances costs at most \((d_1+K_0E)H<.35H\)
by translating after rotating. Such pairs pay nothing in (2).

On a flat cut both endpoints have tangential coordinate
\(|t-s_i|\le20\). Here the spectator cannot win anywhere
in the observation disk on these fibers, since its old sector
lies in \(t\le0\) and \(l-.0001>w\). The new tripod is binary
there too, since \(l-.0001>d_1+K_0 E\) keeps the forward
coordinate positive. The cut heights themselves also lie on
the forward rays. Consequently the length of the mismatch on
this portion of each fiber is at most
\[
  \delta_1(t)+\delta_2(t)+|c_t-c_{s_i}|+|k||t-s_i| .            \tag{9}
\]
To see this, compare first with a binary step at \(c_t\).
Outside the sorted middle interval every wrong label pays
in the outer errors. Inside, **every** actual label there
pays in those errors, since both sorted outer indicators
vanish. Thus (9) holds for any width and any order of the
actual labels. This also handles discrepancies elsewhere on
the full fiber entering the sorted thresholds.

### Selecting the cuts

Let \(L_s\) be the integral of the right side of (9) at
\(t=s+u\), \(-20\le u\le20\), with density \(\phi(u)\),
using the upper bound for \(|k|\) in (8). We show that
each frame allows a choice with
\[
             |c_s|\le M\sqrt{JH},\qquad L_s\le C_1\sqrt{J/H}.
                                                                    \tag{10}
\]
Call a quarter-cell bad if more than half of it has some
\(\delta_i\ge1\). Their total length is at most \(7000J\)
by (5). Remove the 20-neighborhood of all bad cells and
the points with \(D_s>1000J/H\). The remaining set \(S\)
has length at least \(DH\) since
\(u-l-161(7000)E^2-.001>D\). The center-only
version of (7) gives the height bound there.

On good cells the integral of \(\sum_i(\delta_i-2)_+\)
is at most \(28800J\) in total. For each point compare
with the at least \(1/8\) length where both errors are
below one. Each excess is bounded by the corresponding
\(\Psi\) of the difference. Integrate both orders within
each cell and use (4), for a factor \(8(2)(1800)\).
The sum of errors capped individually at two has squared
integral norm at most \(28000J\) by (5). Convolution with
the truncated normal density therefore costs on average
over \(S\) at most
\(\sqrt{28000J/|S|}+28800J/|S|\).

For the center term split a lag \(u\) into
\(n=\lceil 2|u|\rceil\) equal steps. Integrate the sum
of their costs over \(s\in S\) and the Gaussian lags.
For either sign and each step the substitution to the
smaller endpoint and positive step length has Jacobian
factor \(n\) in the original measure. The total integral
of the sum of \(\Psi\) costs is at most
\(2\sum_{n=1}^{40}n^2\phi((n-1)/2)90J\). For the sum
of square roots use Cauchy–Schwarz on each chain first,
which adds one factor \(n\) under the square root.
Thus with \(C_0=2\sum_{n=1}^{40}n^3\phi((n-1)/2)<62\)
the average center cost is at most
\(\sqrt{90C_0J/|S|}+90C_0J/|S|\).
Including the tilt, (10) holds with
\[
 C_1=\sqrt{28000/D}+28800E/D+\sqrt{5580/D}
                       +5580E/D+2f K_0 .
\]

### Contraction

For each flat cut the crossing kernel is at most
\(\phi(u)\phi(v)\) for tangential offsets \(u,v\) of opposite
signs, since \((u-v)^2\ge u^2+v^2\). We can integrate all
normal positions separately on the two fibers. Thus the
mixed cost per cut is bounded by the product of the two
one-sided integrals in (10), at most \(L_s^2/4\).
Overcounting pairs crossing two cuts is harmless.
Apply (2) to \(U'=A\) inside \(\Omega'\), \(Y'\) outside.
Using (6) and \(\sqrt{3(4.04)/(4(.987))}\,C_1<B_0\)
gives, with \(g=2\cdot10^{-21}\),
\[
             X'\le35000g H^{3/2}+B_0 X/\sqrt H .             \tag{11}
\]
The first term includes \(10^{-24}\) for the tail since
\(Q'/H\le.97\) and \(H\ge1.2\cdot10^7\).
For \(X'/\sqrt{H'}\) use the largest \(H\) in the first
term and the smallest in the second. The ranges are \([a,b]\)
and \([1.2\cdot10^7,.33b]\). Both rows give less than
.000073 and \(Q'/H'<3\), proving the induction.

For absolute error set \(N=X/(g H^{3/2})\). The first step
gives \(N'<400000\) by (11) at \(H\ge a\). Thereafter
\[
             N'\le\sqrt8(35000+1600 N/\sqrt H).
\]
This preserves 400000 while \(H\ge16H_*\), with
\(H_*=1.2\cdot10^7\). On the last five steps the parent
radii are at least \(16,8,4,2,1\) times \(H_*\) respectively,
since the radius halves and \(.33a>32H_*\). Direct substitution
gives successive upper bounds
\(240000,220000,250000,340000,550000\).
Thus the final \(X<550000g H_*^{3/2}<.000057\).

## A common orientation on the last disk

At each proposed adjusted triple tie in \(B_{.96H}(p)\)
use the radius-five observation disk there, inside the actual
part of the last splice. As in the
[off-center pose comparison](THREE_CELL_NEAR_ONE_ORIENTED_LOCAL_CHART.md)
use the same axes and labels at every observation center.
We estimate the score integrals directly.

Divide the projected interval of length ten into 40 quarter-cells.
Choose a seed in the preceding cell for which the integral of
\(C+W\) against the first cell is at most its average over seeds.
Use its center and width to define a translated tripod, exactly
as in [the local pose proof](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md#one-local-seed-accounts-for-the-two-translations).
In particular with seed coordinate \(t_0\) the reference width
is \(\sqrt3(-s+t_0+q_{t_0}/\sqrt3)_+\), so the positive
increment bound of (4) still holds for the absolute width
error divided by \(\sqrt3\). On **each** cell the mean
length cost for the center and width together is at most
\[
  2\sqrt{40(16)}(\sqrt{90}+\sqrt{33})X+3520J\le772X .
\]
This is the independent chain of (7) with at most 40 edges,
counting each shift twice. The seed choice bounds the first
edge in this same joint budget.

For either tangential normal density of deviation \(1\) or
\(\sqrt2\) centered at the observation point, the upper cell
sum times cell length is at most \(1+f/2\), by total variation.
The sorting errors where both are below one cost at most
\(\sqrt{7000}X\) by (5) and Cauchy–Schwarz. On the other
fibers charge the disk diameter. Thus for either density the
weighted integral of the normal mismatch lengths is at most
\[
              B=772(1+f/2)X+\sqrt{7000}X+35000J .
\]
The adjusted score error per label is at most
\(fB+.00001<.024\). The error in each gradient contrast
row is at most \(4\exp(-1/2)fB+.0001<.057\). Indeed
\(|z|G(z)\le2\sqrt2\exp(-1/2)G_{\sqrt2}(z)\), with a factor
two for the contrast and normal density maximum \(f/\sqrt2\).
Outside radius five the Gaussian mass is \(\exp(-12.5)\)
and twice its first absolute radial moment there is bounded
by \(2(5+1/5)\exp(-12.5)\). These allowances also cover
the prices and replacing the conditional Gaussian by the
unit kernel. Its center shift has size at most \(8e\), its
deviation is \(\sqrt{1-e^2/4}\) and gradient factor \(r\).
For instance on the radius-five disk the exponent and
prefactor errors and the absolute gradient multiplier error
are each below \(1000e\) by substitution, and for the tails
one can use cutoff \(5-10^{-12}\).

By [FR2, reflection](THREE_CELL_FINITE_ARM_RIGIDITY.md#from-the-finite-estimate-to-exact-rigidity)
the fitted apex lies within .16 of the tie. Otherwise the
score spread is at least
\((\Phi(.16\sqrt3)-1/2)/2>.048\).
The contrast Hessian norm bound one and the vertex singular
value \(3/(4\sqrt\pi)\) in the
[QJ rank test](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#a-quantitative-rank-two-check-for-a-fitted-tripod)
give operator error at most \(\sqrt2(.16+.057)<3/(4\sqrt\pi)\).
Hence all zeros are regular and have the same sign.

On the boundary of this disk of radius \(.96H\) no lowest
linear label of the last exterior tripod wins, by (7) and
the sector inclusion. Indeed the largest to smallest linear
gap for pair distance one is at least
\((\sqrt3/2)(.96-.07)H\). A zero of the straight
homotopy between the centered adjusted scores and the centered
linear scores would require **every** lowest linear label to win.
This is impossible. The absolute
degree is one as in STT1, so the disk contains exactly one
zero, necessarily \(p\). By (7a) every tie in the original
closed disk of radius \(.96H_{\rm initial}\) belongs to this
last disk. Since \(.96a>6\cdot10^{10}\), this proves TRF1.

## Consequence for the correlation interval

Use [STT3](THREE_CELL_SEPARATED_TRIPLE_TIES.md) for
\(e\le2\cdot10^{-41}\). At any remaining failure through
\(e=2\cdot10^{-21}\) the
[rightmost contact argument AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)
gives a nonsimplex maximizer with fixed-partition derivative
no greater than the tripod derivative, including in the case
of a failure only of uniqueness.
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces this to a planar maximizer. Every genuine junction is
an adjusted triple tie, so TRF1 excludes the pair required
by [STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md#from-separation-to-a-single-junction-at-a-contact).
This proves TRF2 since \(1-r=e^2/2\). Use the same fixed-rate
[Isaksson–Mossel transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
as in STT3 for voting. By
[compact openness, Section 4](REAL_POWER_TRIPOD_PHASES.md)
each compact subset of this interval at power two also admits
an open neighborhood of unique tripod optimality for real
powers. This gives no uniform power neighborhood at one.

The intermediate interval \((.9325,1-2\cdot10^{-42})\) remains
open. At larger noise both the starting comparison and (11)
require improvement, as does the global conversion of
separation into rigidity in STT2.

## Replay

Run the [directed arithmetic checker](check_three_cell_transverse_refitting.py)
with Python, python-flint and assertions enabled.

    python3 research/plurality-stability/check_three_cell_transverse_refitting.py

The checker tests numerical margins in the proof. The
rearrangements, selection arguments, degree and inherited
theorems remain analytic inputs.
