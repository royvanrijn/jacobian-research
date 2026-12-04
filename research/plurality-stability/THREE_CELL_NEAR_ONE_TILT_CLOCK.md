# Gaussian tilt in the near-one chart entrance

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-488}\le r<1 .
\]
This covers \(10^{-368}<e\le10^{-244}\), where
\(e=\sqrt{2(1-r)}\). The previous composed interval covers the
rest. Equality is characterized up to orthogonal maps, relabeling,
and null sets. The sharp asymptotic voting bound follows in this range
by the established dimension reduction and voting transfer.

The weighted reversed-pair estimate (TI2) separates two costs in the
near-one comparison. The first is a cost for a disk where the three
labels compete far from the reference vertex. The second is the
orientation or phase error of a fitted binary interface. Both
costs can be charged to the Gaussian perimeter deficit of a
rounded, balanced partition.
[Reversed pairs and tilt calibration](THREE_CELL_TILT_INVERSION_COMPARISON.md)

Write \(e=\sqrt{2(1-r)}\) and
\(\ell=8\cdot10^{-50}\). Use the first unpriced entrance, second
integrated-seam fits, blend packing, and local-gradient clock
at their existing scales. The geometric statements and
normalizations in the next sections are those of
[the integrated-seam entrance](THREE_CELL_NEAR_ONE_WIDE_PHASE_262.md)
and [the local-gradient clock](THREE_CELL_NEAR_ONE_GRADIENT_CLOCK_264.md).

## Charge distant blend centers to reversed pairs

The first packing gives orbit distance \(d<10^{-8}\).
Use first the original second-packing count, with area
coefficient \(1.25\cdot10^{101}\). Its balanced rounding
consequences before the final orbit-distance estimate are
\[
  \Delta_1=d(A,B_1)\le5\cdot10^{13}e,\qquad
  E_1=P_\gamma(B_1)-P_\gamma(T)
    \le1.25\cdot10^{50}e(1+1.25\cdot10^{101}d).
 \tag{TC1}
\]
The orbit estimate gives
\(d\le5\cdot10^{13}e+\sqrt{10^7 E_1}\).
For \(e\le10^{-244}\) the ratio of this upper bound to \(d>0\)
decreases with \(d\), and at \(d=2\cdot10^{-86}\) the ratio
is less than one. Thus \(d<2\cdot10^{-86}\), and
\(E_1<3.2\cdot10^{65}e\). Take the reference frame in this
paragraph from the centroid calibration of \(B_1\) in (TI4).

For each selected blend center \(c_j\) with \(|c_j|\ge\ell/4\),
put \(t=\ell/16\). The fitted-sector proof gives at least
\(.65t^2\) ordinary area of every label in \(B_t(c_j)\).
Choose \(k\) to minimize the reference scores \(c_k^{\rm ref}\cdot c_j\)
and \(i\) to maximize them, where \(c_i^{\rm ref}\) are the
centered triangle vertices of side one. For any location \(x\)
the maximum score difference is at least \(|x|/\sqrt2\),
by \(\sum_{i<k}[(c_i^{\rm ref}-c_k^{\rm ref})\cdot x]^2=3|x|^2/2\).
Consequently throughout \(B_t(c_j)\),
\[
                 (c_i^{\rm ref}-c_k^{\rm ref})\cdot x
                         \ge |c_j|/2-t\ge\ell/16 .
\]
Find companion points \(y\) of label \(i\) in \(B_1\) using
the prism of reference phase \(i\) with outgoing coordinate
in \([1/4,1/2]\) on the \(ik\) ray and normal coordinate in
\([0,\ell/32]\) into phase \(i\). This prism has Gaussian
mass at least \(.13\ell/128\).
The aligned centroid mismatch bound
\(d(B_1,T)\le100\sqrt{600 E_1}\) leaves at least \(\ell/2000\)
of label \(i\) there. Therefore every point of \(B_1\)'s label
\(k\) inside \(B_t(c_j)\) forms a reversed ordered pair
with all these companion points. The companion can be
chosen separately for each pair of labels. The test disks are
disjoint, so the first coordinates count at most once.

The disk density is at least half the center density. After
subtracting the rounding errors over the disjoint disks, (TI2)
implies
\[
 \sum_{|c_j|\ge\ell/4}\phi_2(c_j)
 \le \frac{800}{\ell^2}
       \left[\frac{2000}{\ell}\mathcal T_\gamma(B_1)+\Delta_1\right].
 \tag{TC2}
\]
The factor 800 follows from \(.65/(2\cdot16^2)>1/800\).
By (TI4) and (TC1), the right side is below \(10^{-20}\).
At most one selected center has radius below \(\ell/4\).
Its density is less than \(.16\). This gives a second bound
on the *same* geometric packing, with total weight less than
one and no feedback from \(d\).
Apply the clock again with this count to obtain a balanced \(B\)
such that
\[
 \Delta=d(A,B)\le5\cdot10^{13}e,\qquad
 E_B=P_\gamma(B)-P_\gamma(T)\le1.25\cdot10^{50}e.
 \tag{TC3}
\]
The orbit-distance estimate holds in the centroid orientation
of this new \(B\). For \(e\le10^{-244}\) one can use
\(d(A,T)<4\cdot10^{-94}\) and \(\sqrt{d(A,T)}<2\cdot10^{-47}\).
The proof uses the global cutoff and weight comparisons of the
clock at their specified noise-decade ranges.

## Local weighted-to-ordinary clock transfer

The rounded comparison can be chosen for any one observation disk
with a local label error proportional to its radius.
Let \(B_R(x_0)\) be that disk, with \(R>5000e\), and suppose
\((2R)(|x_0|+2R+2)<10^{-14}\), \(e(|x_0|+2R)<1/100\).
For \(x\) in a prescribed disk of radius \(u\le2R\), write
\(y=sx+(e/\sqrt2)z,\ s=\sqrt r\), as in the clock.
The ratio of the source Gaussian density to \(G_e(y-x)\) is
\[
  2\exp(-|z|^2/4-z\cdot a/\sqrt2+|a|^2/2),
  \qquad a=(1-s)x/e .
\]
It is at most \(3\), and at most \(4\) after multiplication by
\(|z|\). For example \(|z\cdot a|/\sqrt2\le |z|^2/8+|a|^2\),
\(|a|\le1/100\), and
\(\sup_{z}|z|e^{-|z|^2/8}=2e^{-1/2}\).

At each point \(1-q_{A(x)}\le5(1-u_{A(x)})\), since the
clock transformation has Lipschitz bound \(6/5\) and its
normalizing sum is at least \(1/4\). Differentiate the
source using the zero-mean subtraction of the actual label
at \(x\). The derivative bound from the local-gradient clock,
with the factor \(4\) above in place of \(2\), gives
\(\sum_i|\nabla q_i|\le(153.6/e)\int G_e(y-x)1_{A(y)\ne A(x)}\,dy\).
The expected local clock perimeter is bounded by the integral
of this gradient sum, by the local coarea formula (CSP5).
The one-endpoint cut bound \(\Xi_{u/e}\le40u/e\) is applicable
with the same coarse price and one-label fill as in the
local-gradient proof. These estimates give
\[
 \mathbb E\,\gamma_2((A\ne B_0)\cap B_u(x_0))
                       \le600\phi_{\max}e u,\qquad
 \mathbb E\,P_\gamma(B_0;B_u(x_0))\le6144\phi_{\max}u,
\]
where \(\phi_{\max}\) is the disk density supremum and \(B_0\)
is the clock before the balancing translation.

Add two Markov allocations of 32 for the local estimates on
\(B_{2R}\). Their failure probabilities fit with the ordinary
clock shares \(1/100,1/100,10/11\).
The density ratio on this larger disk is less than two.
The balancing translation has length at most \(5000 e\).
The ordinary local mismatch created by it is at most the length
times the perimeter on \(B_{2R}\), by the translation estimate
for indicator functions of bounded variation. Thus the balanced
choice satisfies (TC3) and
\[
          |\{A\ne B\}\cap B_R(x_0)|\le 4\cdot10^9 eR .
 \tag{TC4}
\]
The constant dominates \(2\cdot32\cdot2\cdot600+
5000(2\cdot32\cdot2\cdot6144)\). A different clock choice can
be made for each observation ball.

Apply (TI1) to this \(B\). On a disk of radius \(3R\), with
density floor \(\phi_{\min}\),
\(\mathcal T(B_{3R})/R\le b=8401 E_B/(\phi_{\min}R)\).
Since \(\operatorname{div}F\) equals perimeter minus tilt,
the flux bound \(|F|=1/\sqrt3\) gives
\(P(B_{3R})/R\le b+6\pi/\sqrt3\). If the sphere carries
interface measure, exhaust it from radii inside with the
Stokes formula, which holds at almost every radius.
For \(b\le1\), the mismatch with some translated tripod on
\(B_R(x_0)\), divided by \(R^2\), is at most
\[
                          64\sqrt b+4\cdot10^9 e/R.
 \tag{TC5}
\]
This estimate concerns an ordinary partition and allows the
fitted vertex to move.

## Far phase depth and chart orientation

Choose the fixed balanced \(B\) of (TC3) for the phase and
orientation tests, and orient the reference by its centroids.
The loose phase-depth test uses \(D=10^{-20}\) as before.
At a far actual tie \(x\) outside unsigned depth \(d_f=1.2\cdot10^{-30}\),
use the binary observation radius \(b_f=d_f/2\).
The established model line offset is at most \(.129b_f/4\)
and the model error is at most \(10^{-6} b_f^2/16\).
Thus the opposite phase occupies more than \((7/5)b_f^2\)
there. The whole observation disk is at normal depth at
least \(d_f/2\) inside the reference phase \(i\).
On \(B_{14.028}\) the Gaussian density is at least
\(\phi_f=2.9\cdot10^{-44}\), so even after subtracting \(\Delta\),
the corresponding opposite phase \(k\) in \(B\) has mass at
least \(\phi_f d_f^2/4\).
Use the companion prism in reference phase \(i\) along the
\(ik\) ray, now of normal coordinates in \([0,d_f/4]\).
After subtracting the centroid-aligned mismatch, its \(B_i\)
mass is at least \(d_f/300\).
They form reversed pairs, which would require
\(\mathcal T_\gamma(B)\ge\phi_f d_f^3/1200\) by (TI2).
This is incompatible with (TI4) and (TC3) in the indicated
noise range. So the tighter far depth follows. The
normal-segment continuation of the two strict labels
then gives the same two-sided phase transfer on the far
collar as in the wider binary observation proof.

For orientation at a binary square about an actual tie,
the local force argument gives mismatch at most
\(4\eta L^2\) with the centered halfplane in its fitted normal
on the inscribed disk \(B_L\). Apply just (TI3) on \(B_L\) to
the two labels of the actual binary window, with the fixed
rounded \(B\). Equalizing their reversed projected tail masses
gives a halfplane of the reference normal. Its ordinary mismatch
with \(A\), divided by \(L^2\), is at most
\[
                 2\sqrt{\frac{\mathcal T_\gamma(B)}{\phi_{\min} L}}
                     +\frac{\Delta}{\phi_{\min}L^2}.
 \tag{TC6}
\]
Any third label of the rounding inside the disk is already
charged to \(\Delta\), since \(A\) is binary there. By (AA2)
the difference between the two halfplanes is at least
\(L^2\) times the smaller of their angle and \(\pi/2\).
Thus the right side of (TC6) takes the place of the ordinary
reference mismatch divided by the disk's weighted area in
the orientation test. This holds for the central comparison
as well as for the far comparison.

## The composed interval

Retain the integrated-seam first packing at \(e\le10^{-244}\).
In the second packing use \(244\le n\le367\) with
\(10^{-(n+1)}<e\le10^{-n}\), and use the same local-gradient
coefficient as before. The weight
\(W(R)=(R+1/16)e^{R/16}\) still satisfies
\(W(4\sqrt{n+1})\le10^{n/64}<10^6\).
At \(n=244\) one may use \(4\sqrt{245}<64\) and
\(W(64)<3600\). The logarithmic derivative with respect to \(n\)
is bounded by \(1/(2(n+1))+1/(8\sqrt{n+1})<1/64\)
throughout the range, which maintains the inequality in
subsequent decades. The two clock rounds give (TC1) and (TC3),
with the original exact volume repair.

Use the central physical patch \(\ell_c=5\cdot10^{-39}\)
and the far patch \(\ell_f=3.1\cdot10^{-26}\).
The coarse central depth \(4\cdot10^{-6}\ell_c\)
and the loose far depth \(10^{-20}\) meet the ordinary
phase-density tests. The tighter far binary depth follows
from the inverted companion test above. The central and far
orientation comparisons use (TC6) on their respective radii
\(\ell_c/20000\) and \(5\cdot10^{-24}\).
In each, the new normal-fit error is less than
\(5\cdot10^{-13}\), leaving the strict angle margin of (AA2).
The centered price bound uses \(\sqrt d<2.01\cdot10^{-47}\).
It gives \(\|\beta\|_2/e<4\cdot10^{-43}\) and pivot
less than \(5\cdot10^{-44}\).

For the centered ternary models use onset \(S_c=10^{137}\).
For the launch use \(R_{\rm launch}=9\cdot10^{152}\).
In each required observation of radius \(w=16e\,s\),
where \(s\) is the corresponding model scale, apply (TC5)
with the Gaussian floor \(.13\) on the enlarged disk.
From (TC3) the relative tilt input is at most
\(8401(1.25\cdot10^{50})/(.13\cdot16s)\), and the
relative rounding term is at most \(4\cdot10^9/(16s)\).
At \(s=S_c\) their sum in (TC5) is less than
\((3.2\cdot10^{-14})/256\), and at
\(s=R_{\rm launch}\) it is less than
\((6\cdot10^{-45})/256\).
These are the existing tolerances for the model windows.
The necessary phase witnesses and core density conditions retain
their margins. The fits may be chosen separately about the centers
of the required balls. The model comparison and force arguments
then synchronize their poses as before.

Use arm radius \(2\cdot10^{151}\), observation radius
\(2\cdot10^{152}\), and binary chart support \(2.1\cdot10^{149}\),
in noise coordinates. Keep the binary fit tolerance and the
joins to the centered and launch tripod models at
their existing relative scales. In particular the bounded-chart
observation disk fits inside \(R_{\rm launch}/4\), and every
terminal centered join uses a scale above \(S_c\).
The pinned support radius is \(Q=21R_{\rm launch}/80\).
The coefficient \(\sqrt{8\cdot10^6Q^3}\) is below
\(1.03\cdot10^{232}\). With the shorter launch the price and
midpoint terms, multiplied by this coefficient, spend less than
half the pinned fit budget. The remaining annular term is below
\(10^{-75}\) times the squared budget, and the shell height is
less than \(10^{-97}\).
The retained weighted exterior and final relative comparisons
thus apply, with both relative coefficients exceeding \(0.0019\).
This gives strict simplex comparison for all nonsimplex
maximizers throughout the added range.

    .venv/bin/python -B research/plurality-stability/check_three_cell_near_one_relative_tilt_244.py

[Primary centroid-perimeter inequality](https://link.springer.com/article/10.1007/s00526-026-03408-z)
· [Wider binary observation and previous composition](THREE_CELL_NEAR_ONE_WIDE_PHASE_262.md)
· [Short launch and pinned support](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_317.md)
· [Weighted exterior and final relative comparison](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
