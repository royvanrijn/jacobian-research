# Isolation of the Gaussian tripod by total label distance

Let \(A\) be an ordinary balanced planar **global maximizer** of
three-cell Gaussian noise stability at \(.93\le r<1\). Put
\(h=\sqrt{1-r^2}\), and minimize Gaussian label distance over regular
centered tripods \(T\), including relabelings. Write \(d\) for this
minimum and \(W_1(A)=\sum_i|\int_{A_i}x\,d\gamma_2|^2\).

**GD1–GD6.** Unless \(A\) is the regular tripod up to symmetries
and null sets, both inequalities hold:
\[
 d>.0004(1-r^2),\qquad
 W_1(A)<\frac9{8\pi}-5.5\cdot10^{-8}(1-r^2)^2.                     \tag{1}
\]
At .98 the distance exceeds .00001584 and the first-weight loss
exceeds \(8.62\cdot10^{-11}\). The same two numerical cutoffs apply
on the entire interval \([.93,.98]\). The distance hypothesis in the
contrapositive is one integrated condition. It allows arbitrary
topology, including arbitrarily remote defects.

The proof uses the winner equations to obtain six disks of pure
labels. Iterating the equations increases the radii of the disks as
their centers move out. Their angular coverage remains large enough
to separate the three possible exterior interfaces after a balanced
recoloring. This supplies the geometric input for the
[cyclic slope comparison](THREE_CELL_CYCLIC_SLOPE_BARRIER.md).
The fixed-radius [rolling-ball estimate (CF5)](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md#a-compact-seed-gives-confinement-at-all-exterior-radii)
and [exterior recoloring (EG0)](THREE_CELL_EXTERIOR_BINARY_GRAPH_PROPAGATION.md)
motivate the argument. We give bounds here for the full range in (1).

Assume \(d\le D h^2,\ D=.0004\), and choose a minimizing \(T\)
by compactness. Use the adjusted-score rule
\(U_i-\beta_i=T_r1_{A_i}-\beta_i\), the conditional Gaussian
\(N(rx,h^2I)\), and the regular interfaces of
[(G1)–(G4)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds).
Until explicitly rescaled, coordinates are physical. Let \(E=\{A\ne T\}\)
and \(G=T_r1_E\). Write \(\phi,\Phi\) for the standard normal density
and distribution.

## GD1. Price and repair from the same strip

For any reference ray use orthogonal coordinates \(s\) along the
outward tangent and \(u\) normal into incident label \(i\), with
\(j\) on the other side. Put \(F(s)=\sup_{0\le u\le .015h^2}G(s,u)\).
The one-dimensional conditional density relative to the standard
Gaussian at source coordinate \(v\) is
\[
 h^{-1}\exp\{u^2/2-(rv-u)^2/(2h^2)\}.
\]
Thus
\[
 \int F(s)\phi(s)\,ds\le 1.001 d/h,\qquad
 G(x)\le D e^{|x|^2/2}.                                            \tag{2}
\]
For the first inequality take the supremum of the transverse kernel
inside the integral and integrate the tangential kernel exactly by
invariance. For the second use the pointwise bound in both coordinates.

Among \(s>0\) the set \(F(s)\le.002h\) has Gaussian mass at least
\(.5-1.001D/.002\). Over these \(s\), the strip \(0<u<.009h^2\)
has mass greater than \(2Dh^2\) by \(\phi(u)>.398\).
It lies in \(T_i\). Hence more than \(Dh^2\) of it has actual
label \(i\). There
\[
 |U_i-U_j|\le .8 u/h+2F(s)<.012h                                  \tag{3}
\]
since the ideal contrast vanishes on the whole axial line and has
Lipschitz bound \(2\phi(0)r/h\) by Gaussian differentiation. This
gives both a strip for returning any mass up to \(d\) from \(i\) to
\(j\), and the preliminary price bound \(\beta_i-\beta_j\le.012h\).

For every \(s>0\) the initial interval
\(0<u<h(\beta_i-\beta_j-2F(s))_+/.8\) is therefore inside
\(0<u\le .015h^2\). It must be mislabeled almost everywhere by the
winner rule. Integrating gives
\[
 (\beta_i-\beta_j)/2
 \le .8 d/(.398h)+2.002 d/h .
\]
In either orientation, \(|\beta_i-\beta_j|\le p=.0033h\).
Averaging along the entire ray supplies the extra factor \(h\) needed
for iteration as \(r\) tends to one.

## GD2. Central normal bounds

Use \(X=x/h,\ Y=rX\). On \(|X|\le5\) every actual posterior
contrast differs from the ideal contrast evaluated at \(Y\) with
unit source variance by at most \(v=2D e^{25h^2/2}\). The gradient
error in \(Y\) is at most
\[
 v(5h^2/r+e^{-1/2}/r)<.0061,\qquad v+p<.0056 .                    \tag{4}
\]
Indeed differentiation inserts the vector \(Z=(y-rx)/h\) into the
source integral. Completing the square as in (2) leaves the factor
\(|Z|\exp(-r^2|Z-hx/r|^2/2)\). Split \(|Z|\) by the triangle
inequality about \(hx/r\).

For clarity, the ideal upper-minus-lower contrast in coordinates
\((a,b)\) of \(Y\) along and across its ray satisfies
\[
 \partial_b\Delta\ge2\phi(b)\Phi(a),\qquad
 |\partial_a\Delta|\le2\phi(0)^2|b|.
\]
Use the integral and monotonicity in
[CSB4](THREE_CELL_CYCLIC_SLOPE_BARRIER.md#csb4-a-central-area-test).
Every adjusted winner is within .0056 of the ideal top probability.
If two labels are ideal top and adjusted winner respectively and
distinct, their common ray has \(|b|<.016,\ a\ge-.016/\sqrt3\).
Indeed the smallest gap at fixed \(|b|\) with one ideal top is on
the opposite bisector \(a=-|b|/\sqrt3\), where the gap increases
with \(|b|\). At .016 it already exceeds .0056.

At a winning pair tie with ideal spectator top, apply this to both
other rays. Then \(|Y|\le.032\) by the two projections, and again
\(|b|<.016\) for the tied pair by the derivative lower bound.
Thus at every regular interface in this disk, in its own ray frame
\((e_i,n_i)\) and with the cyclic orientation of CSB1,
\[
 X\cdot e_i>-.04,\qquad |X\cdot n_i|<.018,\qquad
 |N_i\cdot e_i|<.03\,N_i\cdot n_i .                                \tag{5}
\]
The slope bound uses
\((2\phi(0)^2(.016)+.0061)/(2\phi(.016)\Phi(-.032)-.0061)<.03\).
For any tag the points of its spectator label inside the disk have
\(X\cdot e_i\le.06\). This is automatic on the reference spectator
sector. Otherwise apply the preceding top-versus-winner estimate
on a different ray, whose direction has negative projection on \(e_i\).

For \(3.3\le s\le4.7\) the segments \(se_i+[-.05,.05]n_i\) in
noise units cross a regular interface of tag \(i\). The endpoints
are strict winners of the opposite incident labels by (4) and the
ideal gap bound, and the spectator is absent by the preceding
projection test.

## GD3. Six initial disks

In each reference sector, take a disk adjacent to each of its two
rays, of radius \(B=1.43\) and center \(c=(1.8,1.442)\) in the
corresponding outward and inward coordinates. Both disks consist
entirely of strict winners of the sector label. To see this, write
\(u,u'\) for signed inward distances to the two lines, with \(u\)
on the chosen side. The probability of a different label is at most
\[
       \Phi(-ru/h)+\Phi(-ru'/h)+D e^{|x|^2/2}.                    \tag{6}
\]
The ideal term is a union bound, and the last term is (2).
Here \(u\ge.012,\ u'>.849,\ |x|<3.737\). The following bounds make
(6) less than \((1-p)/2\) even at \(r=.93,\ h=.368\) used as
separate enclosures.

| Range of \(u\) | Lower bound on \(u'\) | Upper bound on \(|x|\) |
| --- | ---: | ---: |
| \([.012,.05]\) | 1.25 | 2.14 |
| \([.05,.25]\) | .849 | 2.61 |
| \([.25,.75]\) | .849 | 3.16 |
| \([.75,\infty)\) | .849 | 3.737 |

For the first three rows the horizontal offset from 1.8 is at
most \(\sqrt{B^2-(1.442-u_{\max})^2}\). The other inward coordinate
is \(\sqrt3\,s/2+u/2\).
Also for \(5h\le|x|\le2.4\), all points at least 15 degrees inside
their reference sector are strict winners of that label. In (6)
both distances are then at least \(5h\sin(\pi/12)\).

## GD4. Expanding the disks with a summable angular loss

If \(B_b(c_0)\) is pure almost everywhere for one label and \(b\ge B\),
then the same label strictly wins throughout the closed disk of
center \(c_0/r\) and radius
\[
             b'=\frac{\sqrt{b^2-1.14h^2}-1.5ph}{r}.              \tag{7}
\]
For the least favorable conditional center put \(k=b/h>3.88\),
\(v_0=\sqrt{k^2-1.14}\). It suffices to show
\[
 \Pr\{|Z+(v_0-1.5p)e_1|\le k\}>(1+p)/2
\]
for standard planar \(Z\). This probability decreases with the
center distance by conditioning on the second coordinate \(w\).

For \(|w|\le k\) the upper endpoint of the allowed first coordinate
is \(T=\sqrt{k^2-w^2}-v_0+1.5p\). Use
\[
 \begin{split}
 T&\ge (1.14-w^2)/(2k)-(w^4+3w^6/k^2)/(8k^3)+1.5p,\\
 T_+&\le .59/k+1.5p,\qquad
 \Phi(T)\ge\tfrac12+\phi(0)(T-T_+^3/6).
 \end{split}
\]
For the first line the exact square-root remainder uses
\((1+\sqrt{1-t})^{-2}\le(1+3t)/4\) on \([0,1]\) by convexity.
The polynomial lower bound for \(T\) is negative outside the
truncation, so its full expectation is a lower bound. Use
\((a+b)^3\le4(a^3+b^3)\) for the two positive terms. The lost
constant and the lower endpoint cost at most
\(\Phi(-k)+\Phi(-.95k)\), since \(v_0-1.5p>.95k\).
By the normal moments and Mills' inequality the probability exceeds
\(1/2\) by at least
\[
 \begin{split}
 &\frac{\phi(0)}k\left[
 .07-\frac{3+45/k^2}{8k^2}-\frac{4(.59)^3}{6k^2}
                   -e^{-k^2/2}-e^{-(.95k)^2/2}/.95\right]\\
 &\quad+\phi(0)\left[1.5p-4(1.5p)^3/6\right].
 \end{split}
\]
The bracket on the first line is positive already at 3.88, and the
second line exceeds \(p/2\). This proves (7).

Iterate from \(b_0=B\). The radii increase because
\(b^2>1.14+3b(.0033)\) for \(b\ge B\). On the original scale
\(r^j b_j\le B\), so squaring (7) and summing yields
\[
 (r^j b_j)^2\ \ge\
 B^2-\sum_{i<j}(1.14h^2r^{2i}+3Bph r^i)
 \ \ge\ B^2-1.14-6B(.0033)> B^2-1.169 .                          \tag{8}
\]

Let \(\alpha=\pi/12,\ L=|c|,\ \omega=\arctan(1.442/1.8)\).
For a direction inside the sector at angle between \(\alpha\)
and \(\pi/3\) from the chosen ray, the angular distance to the
center is at most \(\omega-\alpha\) since
\(2\omega>\pi/3+\alpha\). Its perpendicular distance to the center
is at most \(1.442\cos\alpha-1.8\sin\alpha\). The square of this
bound plus \((L(.07)/1.93)^2\) is below \(B^2-1.169\).
Consequently on this direction the \(j\)-th disk covers at least
\[
 r^{-j}[t-L(.07)/1.93,\ t+L(.07)/1.93],
\]
where \(t\le L\) is the center projection. These intervals overlap
since \((1-r)/(1+r)\le .07/1.93\), and \(L<2.4\).
The second disk covers the other half of the same sector.
Together with GD3 this proves strict agreement outside the open
15 degree tubes at every radius at least \(5h\).

## GD5. Remove the spectator and apply the flux test

In one of these tubes outside radius \(5h\), let \(C\) be **all**
points assigned to the spectator \(k\). Write \(i,j\) for the two
incident labels and \(s\) for axial position in noise units.
Up to null sets \(C\subset E\), so \(m=\gamma_2(C)\le d\). All
its points have \(s\ge5\cos\alpha>4.82\), whereas all other points
of label \(k\) satisfy \(s\le.06\). For the latter use GD2 in the
central disk, GD4 off the tubes and the obtuse separation of the
other two tubes.

Put \(P=\langle1_C,T_r1_{C^c}\rangle\), with Gaussian inner product.
For \(x\in C\), translate the source half-plane \(s\le.06\) by four
noise units in the positive axial direction. The image is disjoint
from \(C\), and the conditional density increases by at least
\(\exp(4(.93\cdot4.82-.06)-8)>10^4\).
Thus the joint mass from \(C\) to **any** subset of that half-plane
is at most \(10^{-4}P\). This estimate scales with the escape
probability even at arbitrarily small noise.

Also \(P\ge .5hm\). Indeed split an independent quarter rotation
of a pair of standard Gaussian vectors into
\(n=\lceil\pi/(2\arccos r)\rceil\) equal angular steps. The endpoint
disagreement of \(1_C\) is at most the sum at the steps, each at most
\(2P\) by nonnegative Hermite weights. Hence
\(P\ge m(1-m)/n\ge hm(1-Dh^2)/(\pi/2+h)\).

Recoloring \(C\) entirely to \(i\) gains
\(2\langle1_C,T_r(1_{A_i}-1_{A_k\setminus C})\rangle\)
in stability, with the analogous formula for \(j\). Their average
is at least \((1-3\cdot10^{-4})P\). Choose the better label, say
\(i\), and simultaneously return mass \(m\) from \(i\) to \(k\)
on the GD1 strip for this other pair. This is possible by nonatomicity.
Its points project onto the original axis by at most \(.009h<.06\)
in noise units, since its own axis points backward. By (3) and
positivity of the self-interaction the isolated return costs at
most \(.024hm\). The interaction of the two opposite transfers costs
at most \(4\cdot10^{-4}P\). The exactly balanced gain is positive
for \(m>0\). Thus every tube is binary.

For completeness we record the margin for the wider angular test
in [CSB5](THREE_CELL_CYCLIC_SLOPE_BARRIER.md#csb5-signed-flux-in-the-exterior).
Use the same negative cut of the normal projection on
\(v=(.04n_i\pm e_i)/\sqrt{1+.04^2}\) in tag \(i\). By (5) any cut
point lies in the exterior tube. Its conditional center \(Y=rX\)
has length \(a\ge4.648\) and angle at most 15 degrees to \(e_i\).
Use the unnormalized density in noise units divided by \(e^{-a^2/2}\).
The same-tag term has coefficient 2. On the GD2 crossings of projected
length 1.4 we have \(v\cdot N_i>.0099\). The same-tag term outside
the negative cut is therefore at least
\[
 .027\min_{s=3.3,4.7}\exp\{(.96s-.05)a-(s^2+.0025)/2\}.            \tag{9}
\]
The two other tags in the central disk contribute at most
\(19e^{.1a}\) in absolute value by (5) and the CSB1 length bound.
For each exterior tag integrate its signed flux on the corresponding
15 degree wedge past radius 5. There are no other tags in this wedge,
and the edges are strict winners by GD4. The angle to \(Y\) is at
least \(120-15-15=90\) degrees. Thus the divergence estimate in
CSB5 costs at most \(2\pi(a+1)+2\sqrt{2\pi}+3\) per wedge.
The central bound plus both costs is smaller than (9) at 4.648
and thereafter by logarithmic differentiation. By (G4) the cut
is null. Applying both signs on each tag gives the normal criterion
of CSB1–CSB3, proving the distance assertion in (1).

## GD6. An explicit first-weight test in the remaining gap

Write \(F_*=9/(8\pi)\), \(\delta=F_*-W_1(A)\). The
[polar estimate in MR1](THREE_CELL_RATIO_REGRET.md#a-balanced-estimate-for-the-polar-factor)
gives \(L(A)\le1.2\delta\) when \(\delta\le3.45\cdot10^{-6}\),
using [RR7](THREE_CELL_RANK_ROUNDING.md#linear-regret-at-the-original-maximizer)
for nonnegativity and initial alignment. Here \(L(A)\) is linear
regret in a best linear frame. Its pointwise value at a change is
the normal distance to the line of the pair involved. A change of
cost at most \(u\) must also have axial coordinate at least
\(-u/\sqrt3\) by the source sector. For \(0\le u\le.001\) the
Gaussian mass of such changes is at most
\(6\phi(0)u\Phi(u/\sqrt3)\le1.2u\), summing over three tags.
The mismatch mass in this frame is at least \(d\). For a nonsimplex
maximizer put \(d_0=Dh^2\). Integration up to \(d_0/1.2\) now gives
\[
 L(A)\ge\int_0^{d_0/1.2}(d-1.2u)\,du>d_0^2/2.4 .
\]
This proves the second assertion of (1), with larger \(\delta\)
immediate.

On any compact \(K\subset[.93,b]\) with \(b<1\), one can therefore
use \(\eta=5.5\cdot10^{-8}(1-b^2)^2\) in the
[finite cross-rotation criterion CR6](THREE_CELL_CROSS_ROTATION.md#a-finite-criterion-for-equality-as-well-as-value).
Although its stated input covers all competitive partitions, the
necessity proof uses only a nonsimplex **maximizer** if uniqueness
or value fails, reduced to the plane. Its law on the net then has
\(p_1\le F_*-\eta\) by (1). The converse under uniqueness uses only
\(\eta>0\), by the same compactness argument and (CR7).
No successful level at .98 is asserted. The remaining task is to
exclude maximizers **below** this weight ceiling. These bounds do
not impose (1) on an arbitrary suboptimal partition.

## Verification

Run the [scalar checker](check_three_cell_gaussian_distance.py) with
Python and python-flint, assertions enabled, from this directory.

    python3 check_three_cell_gaussian_distance.py

The checker uses 120-bit balls for the scalar inequalities in GD1–GD6.
The normal criterion also uses the integral and scalar checks
[specified in CSB1–CSB5](THREE_CELL_CYCLIC_SLOPE_BARRIER.md#verification).
These are internal checks of the estimates. The graph and flux arguments
and the application of the winner rule are analytic.
