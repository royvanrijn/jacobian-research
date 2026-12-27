# Move the projection center to handle broad annuli

Let \(A\) be an ordinary measurable balanced Gaussian three-cell
partition of the plane and \(P\) the regular tripod. As in
[HAP1](THREE_CELL_RADIAL_ANCHOR_CHAIN.md), write
\[
 .93\le r<1,\quad h=\sqrt{1-r^2},\quad d=h^2,\quad
 x=|X_{\rm plane}|/\sqrt2,\quad X=x/h,\quad d\nu=2xe^{-x^2}dx,
\]
and let \(z(x)\) be the vector of circular fractions minus
\(\mathbf1/3\), in the two-dimensional label plane. Put
\[
 \delta=.014h,\qquad R=\delta/3,\qquad
 L=\sqrt{\log(10^9/d^2)/.43}.
\]
Project onto a disk of radius \(R\) centered at \(c\) in the
label plane, with \(|c|\le.9R\). Write \(Z=\Pi_{c,R}z\).
Suppose that

* \(z(x)\) belongs to this disk for almost all \(x\le Lh\),
* \(\int Z\,d\nu=0\), or more generally (2) below holds,
* either \(|z|\le.25\) everywhere almost surely, or
  \(|z|\le.04\) almost everywhere on \(x\le5\) with arbitrary
  widths outside.

Then \(S_r(A)<S_r(P)\) unless \(A\) is a regular tripod up to
symmetries and null sets. In particular there is **no run length
condition**. The second and third hypotheses are the price for
dispensing with the repeated strips of [HAP4](THREE_CELL_RADIAL_ANCHOR_CHAIN.md#hap4-average-over-paths-of-different-step-lengths).
At fixed positive radii the allowed outer deviations need not
tend to zero as \(r\to1\).

## BPC1. Finding the center

A sufficient condition for the first two hypotheses is
\[
 |z|\le R/10\text{ on }[0,Lh],\qquad
 \nu\{x:e\cdot z(x)\ge R\}\ge1/10
       \quad\text{for every unit label direction }e.         \tag{1}
\]
Indeed \(F(c)=\int\Pi_{c,R}z\,d\nu\) is continuous.
For \(c=.9Re\) each projection has \(e\)-component at least
\(-.1R\), and at least \(.9R\) on the indicated set since it
lies on the segment from \(c\) to \(z\). Thus \(e\cdot F(c)\ge0\).
If \(F\) had no zero, \(c\mapsto-.9R F(c)/|F(c)|\) would map
the closed disk into itself without a fixed point, contradicting
Brouwer. The central widths are unchanged for every such center.
Another sufficient case uses \(c=0\) when the law of \(z\)
is centrally symmetric or invariant under cyclic label shifts.
There the full central tolerance \(R\) is available.

Equivalently one can minimize the convex function
\(\frac12\int (|z-c|-R)_+^2d\nu\) on the center disk.
Its gradient is \(F(c)\) by balance. Test the residual even at a
boundary minimizer. No convexity assumption on any cell is used.

## BPC2. The projection preserves enough of the angular comparison

Use \(q=r(1-79\delta^2),\ s=(1-q^2)/d\), \(n=\sqrt\pi/2\),
\(c_h=3h/(8\sqrt\pi)\), and put
\[
 N=\int_0^\infty x^2|Z|^2 e^{-sx^2}dx,\qquad
 N_e=\frac{|\int Z\,d\nu|^2}{4n\sqrt s}\le .004N .            \tag{2}
\]
Use \(G,G_0,\omega,a,\rho_a,p=z-Z,D_z,D_Z,D_p\) from HAP1
with this new projection. In particular \(G_0\) is
[RWF3 (6)](THREE_CELL_RELATIVE_WIDTH_FLOW.md#rwf3-change-the-gaussian-scale-before-estimating-the-loss)
at \(Z\), with parameter \(\delta\) and divided by \(I_0(a)\).
The changed-scale estimate [CWF3 (8)–(9)](THREE_CELL_CLIPPED_WIDTH_FLOW.md#cwf3-a-test-retaining-the-actual-cost-of-interior-exceptions)
for the surrogate with \(\xi=.3,\ \Lambda=.593\) gives
\[
 c_h\int G_0\,d\omega \le
 -(1-1.3\Lambda)(.23d/2)(N-2N_e)+(1+1/.3)dN_e
                 <-.008dN                                    \tag{3}
\]
when \(N>0\). Here \(|Z|\le1.9R<\delta\), so the same trace
check applies.

The angular negative term pays for the entire surrogate
negative term at **any** \(a\). Indeed if
\(H=\max(|z(x)|,|z(y)|)\le\delta\), use RWF3 (6) on the true
slices and \(D_z^2-D_Z^2\ge D_p^2\). For \(H>\delta\), a
largest endpoint has distance at least \(2.1R\) from \(c\).
By the HAP1 ratio calculation about this center,
\(D_Z\le\min(2D_z/3,2R)\). Hence the reserve uses at most
\(16/27\) of the centered-arc negative term, by the same Jensen
and monotonicity bounds, which require no lower bound on \(a\).
Moreover for \(a\ge200\) in either case the payment leaves
the full HAP1 (2) cost. For \(H\le\delta,\ a\delta^2>.01\)
use the centered-arc proof there instead of the RWF3 bound.

When \(p\) vanishes at both ends, \(G\le G_0\) directly. On
the remaining pairs with \(H\le.25\), discard the positive term
of \(G_0\). The positive term for \(G\) costs at most
\(H^2 e^{-.3a}/\rho_a\) as in HAP1. Count both endpoint
orders and charge an endpoint with \(p(x)\ne0\), using
\[
 X\ge L,\quad |Z(x)|\ge .1R,\quad
 H^2\le(.25\cdot30/\delta)^2|Z(x)|^2 .
\]
The entire row of \(e^{-.3a}/\rho_a\) in \(K_x\) is bounded
by \((1+2\sqrt\pi X)e^{-.51r^2X^2}\) as in HAP1.
Here \(L>7,\ Lh<5\), and \(.51r^2-(s-1)d>.43\). Consequently
the normalized cost as a multiple of \(dN\) is at most
\[
  \frac{4c_h}{h}(1/7+2\sqrt\pi)(.25\cdot30/.014)^2
                  e^{-.43L^2}/d^2 < .001 .                  \tag{4}
\]
This proves the first outer alternative. Indeed \(N=0\)
implies \(z=0\) almost everywhere because the projection disk
contains zero in its interior. Apply
[equal-width rigidity](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions).

## BPC3. Arbitrary widths outside a fixed disk

Under the second outer alternative set
\[
       w=(|p|-.04)_+,\qquad E=\int w^2\,d\nu/X .
\]
Then \(w=0\) for \(x\le5\) since zero belongs to the projection
disk. Define comparable pairs by \(\min(x,y)\ge.65\max(x,y)\).
Whenever \(w\ne0\) at either endpoint on such a pair, \(a>200\)
and \(\sqrt a\ge1.09\max(x,y)/h\). Thus the retained cost in
BPC2 is available for \(D_w\le D_p\), including on pairs
already charged in (4). The signed test in
[CWF2](THREE_CELL_CLIPPED_WIDTH_FLOW.md#cwf2-inward-drift-pays-the-exterior-charge)
with multiplier .38 now pays at least
\[
                (.38\cdot.46\cdot5/.368-.34)E .
\]
Indeed the proof uses only the difference estimates, the
bound \(w\le\sqrt{2/3}\), and support beyond 5. All pairs
participate in the drift on the comparable region.

For \(H>.25\) let \(b=.04+.014\cdot.368\). The largest endpoint
has \(w>.25-b\). Thus
\[
 (|z(x)|^2+|z(y)|^2)^{1/2}\le
 \left(1+\frac{\sqrt2 b}{.25-b}\right)(w(x)^2+w(y)^2)^{1/2}.
\]
Use the CWF1 positive coefficient \(.31/\sqrt a\) on squared
sums on comparable pairs. The integrated charge from both orders
is at most \(2(.62)(1+\sqrt2 b/(.25-b))^2 E/1.09<1.96 E\).
On noncomparable pairs use \(2.34H^2/\rho_a\) and charge
\(H\le .25w(x)/(.25-b)\) to the largest endpoint. As in
CWF2 this costs at most
\[
 2(2.34)4(.25/(.25-b))^2\sup_{X\ge5/.368}Xe^{-.28^2X^2} E
                  <.001E .
\]
The drift covers both with more than \(.06E\) left when
\(E>0\). Combining with (3) and (4) proves the second case.

## BPC4. A balanced law that evades all these centers

Take \(h=10^{-5}\), set \(z=0\) up to \(Lh\), and on the
remainder put
\[
 z=\begin{cases}
 999(.00003)e&\text{on a fraction .001 of the remaining mass},\\
 -.00003e&\text{elsewhere},
 \end{cases}
\]
for a fixed unit vector \(e\) in the label plane. Place the
positive part immediately after the inner disk, ending before
\(x=.1\), possible since \(L<13\). This is balanced, with norm
below .04, and realizable by consecutive arcs of the specified
fractions.

For every allowed center let \(v\) be the projection of the
negative value. It is on the boundary, so \(|v|\ge.1R\).
The positive value projects to norm at most \(19|v|\).
The outer mass exceeds .9999, hence
\[
 \left|\int Z\,d\nu\right|>.97|v|,\qquad
 N\le(n+.1\cdot.001\cdot19^2)|v|^2/2<.47|v|^2.
\]
Use \(s\ge1\) and \(x<.1\) on the exceptional part.
Since \(s<1.032\), \(N_e>.25|v|^2\), violating (2).
This example concerns the projection criterion only. It gives
no evidence of an actual stability tie. The direction of a
rare large deviation relative to the bulk matters even when
the unprojected mean vanishes.

Run [the directed checks](check_three_cell_balanced_projection.py)
with python-flint and assertions enabled. These include the
[RWF trace calculation](check_three_cell_relative_width_flow.py).
The result remains conditional on central control, the outer
alternative and the mean of a single common projection.
