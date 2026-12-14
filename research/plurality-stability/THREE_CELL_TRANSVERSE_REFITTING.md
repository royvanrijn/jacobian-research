# Refitting a tripod across three transverse cuts

Write \(e=\sqrt{2(1-r)}\) and \(h=\sqrt{1-r^2}\). Use the
centered winner prices and the adjusted triple ties of
[STT1–STT3](THREE_CELL_SEPARATED_TRIPLE_TIES.md).

* **TRF1.** At \(0<e\le2\cdot10^{-24}\) every adjusted triple tie
  in \(B_{15.5}\) of an ordinary balanced planar maximizer is
  regular. Distinct such ties have distance greater than \(10^9 e\).
* **TRF2.** For every \(d\ge2\) and
  \(1-2\cdot10^{-48}\le r<1\), the regular simplex cylinder
  uniquely maximizes balanced three-cell Gaussian noise stability
  over ordinary measurable partitions, up to orthogonal maps,
  permutations and null sets. The balanced low-influence voting
  bound follows at each fixed rate.

The issue in STT2 is the possibility of two genuine junctions
separated by between \(.001h\) and \(10^9 e\). We obtain a
common orientation at **all** the zeros in a disk by reducing
the relative cut on successively smaller disks. A small relative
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

For \(10^{12}\le R\le1.2\cdot10^{17}+1000\) the unweighted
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
outside. Suppose \(\Omega\subset B_Q(o)\), \(10^9\le Q\le
3.6\cdot10^{14}\), with \(o\) within \(4\cdot10^{14}\) of \(p\).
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
             a=1.2\cdot10^{13}\le H\le b=1.8\cdot10^{14}
\]
at \(p\), with \(Q=2H\) and \(.99J\le70e m+30000\).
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
 E_\gamma(q)=\int_{0}^{20} e^{-u^2/2}
  \int_{\partial B_{q+u}}1_{\{A\ne T_q\}}\,ds\,du .
\]
This bounds the mixed crossing integral with only exterior
mismatch and displacement through 20, by the planar Gaussian tail.
For \(a\le l<L\le1.2\cdot10^{17}\) we have
\[
 \int_l^L E_\gamma(q)dq\le C_\gamma L,\qquad
 C_{.01}=2100,\quad C_{.055}=400.                              \tag{3}
\]
One may take the explicit measurable upper bound from the
following calculation in place of \(E_\gamma\) in all selections.
At the trace use \(d(v,T_q)\le(2/\gamma)d(A,v)\). Integrate
the radial variation to \(q+u\), then add \(d(A,v)\) there.
The arc-length ratio is below 1.001. After integrating in \(q\)
the radial term costs at most \(1.001u P(B_{L+20})\).
Thus the bound is
\(1.001[\sqrt{\pi/2}(2/\gamma+1)8.05+4.21](L+20)\).

First use \(\gamma=.01\) and call a radius acceptable when
\(E_\gamma\le10^{10}\). On \([10^{16},1.2\cdot10^{17}]\)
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
  2fP(B_{q-40})\le2f(kq+80)+2\cdot10^{10}+120e q^2+1,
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
is at least 3.92 except on length at most \(2100q_1/10^{10}\).
Subtracting this lower bound, or just using monotonicity when
the interval is empty, gives
\[
 P(B_b)\le3.001(b+140)+3.92(2100)q_1/10^{10}<3.01b .
\]
Finally on \([a,b]\) use \(\gamma=.055\). Since
\(3.01/3.56+400/5000<1-a/b\), we can take \(H\) with
\(V<3.56,\ E_\gamma\le5000\). There are at most three jumps.

Use the chord or Fermat construction of
[MF6–MF7](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md#pin-the-configuration-outside-a-favorable-radius).
At incidence at least .01 the arc swept per endpoint at radius
\(H+u\) is at most \(101u\) for \(0\le u\le20\). Indeed the
radial derivative along the line is increasing, and the
arc-length ratio is at most 1.001. This adds at most 303 in
the weighted shell integral. For constant, degenerate or grazing
cases use the radial exterior with a default label on a halfspace
containing \(B_{.35H}\), by the arc bound 2.25 in
[JL1, Pinning and grazing exits](THREE_CELL_JUNCTION_LOCALIZATION.md#pinning-and-grazing-exits)
or the \(120^\circ\) bound in MF6.

For these default cases and the chord, every unweighted gain
inside the pinned disk is at most \(120eH^2+30000\) by (1)
and the ordered crossing error of at most \(4(5400)\) plus
tails. Apply [MQ3](THREE_CELL_NEAR_ONE_LOCAL_MESOSCOPIC_DEFECT.md)
as in MF7, on the default side or on both sides of the chord.
For the label absent from the model this bounds its area on
the radius-\(tH\) disk by
\[
 N tH^2\sqrt{30800(120eH+30000/H)}< .26(tH)^2
\]
with \((N,t)=(1,.35)\) or \((2,.9)\), respectively. This is
impossible at \(p\). For the remaining tripod the apex lies
in the disk, and (2) with \(I\le5400\) proves the asserted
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

For \(Q\ge10^9,\ X/\sqrt Q\le.0003\) we have
\[
                       m\le520 Q^{3/2} X .                     \tag{6}
\]
Indeed QJ7 applied to the two threshold shifts gives at most
\(2\sqrt{285}(\sqrt{90}+\sqrt{33})Q^{3/2}X+
36(220)QJ\). For the sorting cost charge \(2Q\) on fibers
where either error reaches one, and use Cauchy–Schwarz on the
others. This adds at most \(7000QJ+\sqrt{14000Q}X\).
The initial inequality first with QJ6 (\(3000\) in place of
\(520\)), then with (6), gives
\[
 X/\sqrt H\le\sqrt{30001/H}+520(70/.99)e\,2^{3/2}H
                <\epsilon=.00007 .
\]
The first pass gives less than .0003. The displayed convex
bound can be tested at \(a,b\).

## A smaller comparison from three independent cuts

Maintain the following data. The splice \(U\) equals \(A\)
on \(B_H(p)\), equals \(Y\) off \(B_Q(o)\), \(Q\in[H,2.6H]\),
and \(X\le\epsilon\sqrt H\). Work with \(H\ge1.053\cdot10^9\).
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

Except on length \(10^5J/H\), (7) is below \(.03H\) by taking
\(D_s\le10^{-5}H\). Thus every winner in \(B_{.97H}(p)\)
has distance at most \(.06H\) from its own model sector.
Indeed make that winner an outer label. On the radius-\(.03H\)
disk at a proposed violation its sorted halfline misses the
disk except on the exceptional fibers. By (5) its area is at most
\[
 .06H(10^5J/H+3500J)+\sqrt{3500(.06H)J}<.26(.03H)^2 ,
\]
contradicting the winner estimate. In particular
\(|o-p|<.07H\), since the farthest sector is at distance
at least \(\sqrt3|o-p|/2\).

Assume now \(H\ge2.7\cdot10^9\). In each of the three frames
choose a cut \(s\in[.46H,.80H]\). We will select its height
\(c_s\) with \(|c_s|\le200\sqrt{JH}\). For the three choices
write \(\tau_i\) for the old rays, \(n_i\) for their common
quarter turns, \(s_i,c_i\) for the sections and heights.
There is a new labeled regular tripod \(Y'\) with its lines
given in the respective old frames by
\[
 x=c_i+k(t-s_i),\qquad
 k=\frac{\sum_i c_i}{\sum_i s_i},\qquad
                    |k|\le435\sqrt{J/H}.                      \tag{8}
\]
Indeed the three intercepts sum to zero and the normals
\(n_i-k\tau_i\) form a regular triple. The apex \(o'\)
satisfies
\[
 |o'-o|\le (2/\sqrt3)(200+.80(435))\sqrt{JH}<.05H
\]
by projecting on these normals. All sections lie on the
forward rays. Rotate by \(\arctan k\) and preserve the labels.

Use the domain
\[
 \Omega'=B_{.90H}(o)\cap\bigcap_i
               \{z:(z-o)\cdot\tau_i<s_i\}.
\]
It contains \(B_{.39H}(p)\) and lies in \(B_{.96H}(o')\).
For a mixed pair of length at most 20, both endpoints lie in
\(B_{.9001H}(o)\subset B_{.97H}(p)\), using
the sharper \(|o-p|\le.12H/\sqrt3\) from the sector inclusion.

If the pair crosses the circular boundary, its interior point
has norm at least \(.899H\) relative to \(o\) and projections
at most \(.80H\) along the old rays. Its distance to each ray
exceeds \(.40H\). It has the same label in \(A,Y,Y'\), by
winner inclusion and the continuous change of pose in (8).
Indeed the vertex moves less than \(.05H\) and the turn less
than .031 radians. Such pairs pay nothing in (2).

On a flat cut both endpoints have tangential coordinate
\(|t-s_i|\le20\). Here the spectator cannot win anywhere
in the observation disk \(B_{.9001H}(o)\), since its old
sector lies in \(t\le0\). The new tripod is binary there on
these sections too, since its forward coordinate is positive.
Consequently the length of the mismatch on this portion of
each fiber is at most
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
             |c_s|\le200\sqrt{JH},\qquad L_s\le900\sqrt{J/H}.
                                                                    \tag{10}
\]
Call a quarter-cell bad if more than half of it has some
\(\delta_i\ge1\). Their total length is at most \(7000J\)
by (5). Remove the 20-neighborhood of all bad cells and
the points with \(D_s>1000J/H\). The remaining set \(S\)
has length at least \(.32H\) since
\(.34-161(7000)\epsilon^2-.001>.32\). The center-only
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
Add \(435(2f)\sqrt{J/H}\) for the tilt. The total is
below \(900\sqrt{J/H}\) for \(J>0\). This proves (10).

### Contraction

For each flat cut the crossing kernel is at most
\(\phi(u)\phi(v)\) for tangential offsets \(u,v\) of opposite
signs, since \((u-v)^2\ge u^2+v^2\). We can integrate all
normal positions separately on the two fibers. Thus the
mixed cost per cut is bounded by the product of the two
one-sided integrals in (10), at most \(L_s^2/4\).
Overcounting pairs crossing two cuts is harmless.
Apply (2) to \(U'=A\) inside \(\Omega'\), \(Y'\) outside.
Use \(H'=.39H,\ Q'=.96H\). With \(X'=\sqrt{J'}\), QJ6
first gives
\[
 X'\le 3000(70/.99)e(.96H)^{3/2}
                   +2300X/\sqrt H+10^{-24}.
\]
We have even used 8 for the mixed coefficient in (2).
This gives \(X'/\sqrt{H'}<.0003\). Using (6) now yields
\[
       X'\le7\cdot10^{-20}H^{3/2}
                   +2300X/\sqrt H+10^{-24}.                    \tag{11}
\]
In particular \(X'\le\epsilon\sqrt{H'}\), and
\(Q'/H'<2.6\), as needed to repeat the argument.
After the first step and thereafter
\[
                        X'\le4\cdot10^{-19}(H')^{3/2}.
\]
For the first step insert \(H\ge a\), \(X\le\epsilon\sqrt H\)
in (11). Subsequently insert \(X\le4\cdot10^{-19}H^{3/2}\)
and \(H\ge2.7\cdot10^9\). At the first radius below
\(2.7\cdot10^9\) we obtain \(H\ge1.053\cdot10^9\) and
\(X<.000057\).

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
zero, necessarily \(p\). Its radius exceeds \(10^9\).
This proves TRF1 at every proposed tie.

## Consequence for the correlation interval

Use [STT3](THREE_CELL_SEPARATED_TRIPLE_TIES.md) for
\(e\le2\cdot10^{-41}\). At any remaining failure through
\(e=2\cdot10^{-24}\) the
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

The intermediate interval \((.92,1-2\cdot10^{-48})\) remains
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
