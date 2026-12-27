# Paying for a displaced three-cell junction by radial mass transport

Use **physical** radii \(R=|X|,\ S=|Y|\), where \(X,Y\) are
standard planar Gaussians of correlation \(0<r<1\). Put
\(h=\sqrt{1-r^2}\), \(d\nu=R e^{-R^2/2}dR\). Let \(A\) be an
ordinary balanced measurable three-cell partition and \(T\) a
regular tripod. Denote the vector of circular fractions minus
\(\mathbf1/3\) by \(z\). Write \(G(R,S)\) for the conditional
agreement of \(A\) minus that of \(T\), given the two radii.
The total gain is \(\mathbb E G=S_r(A)-S_r(T)\).

A displaced tripod can have pure centered circles out to many noise
lengths, even after an exactly balanced repair. This is the
[DJ1 obstruction](THREE_CELL_BALANCED_DISPLACEMENT_ENTRY_OBSTRUCTION.md)
to the entry hypothesis of comparisons such as
[SCP (1)](THREE_CELL_SKEW_PATH.md). We use the actual agreement
inside the disk, including the savings from the displaced junction.
Balance forces the exterior to undo a vector measured on the disk
and its boundary. The angular difference term pays for this change.
The proof of the exterior estimate needs no arm or graph assumption.

## Statement

DAC1 gives a test at every positive correlation and cut radius.
Here is a quantitative application. Fix
\[
 10^{-8}\le h\le .01,\qquad h^3\le p\le .003,\qquad
 b=.46,\qquad B=b+h\sqrt{20\log(1/h)} .
\]
Let \(P_i(R)=1/3+z_i(R)\), \(v(R)=2h\sqrt{\log(1/h)}/R\).
Assume
\[
 \Pr\{R\ge b,\ S\ge.75R,\ \exists i:
   P_i(R)+P_i(S)\notin[v(R),2-v(R)]\}\le .005p^2 .           \tag{1}
\]
It suffices that each fraction at \(R\ge b\) be at least \(v(R)\)
almost everywhere. Condition (1) also allows missing labels.

If the Gaussian mass of disagreement between \(A\) and a regular
tripod translated by a vector of length \(p\), restricted to
\(|X|\le B\), is at most \(.002hp^2\), then
\[
                       S_r(T)-S_r(A)\ge .01hp^2.             \tag{2}
\]
In fact the whole shape condition can be replaced by the two
scalar inequalities (5) below. There is no bound on the number
of changes of the widths or of angular order outside the disk.
For example \(B\le1/2\) for \(h\le.004\), so a translated core
of physical radius \(1/2\) suffices in this range. The displacement
need not be small compared with the noise length.

## DAC1. The exterior flux at an arbitrary cut

For \(b>0\) put
\[
 w(R)=\mathbb E[z(S)\mid R],\quad
 F_b=e^{-b^2/2}w(b)+\int_0^b w\,d\nu,\qquad
 J_b=\mathbb E[1_{R<b}G(R,S)].
\]
Use the smooth Gaussian convolution version of \(w\).
Write \(Y=rX+hZ\), where \(Z\) is independent standard planar
Gaussian, and \(U=Z\cdot X/R\). Then
\[
 \mathbb E\left[1_{R\ge b}\frac U R(z(S)-z(R))\right]
                      =-\frac h r F_b .                     \tag{3}
\]
Indeed the conditional mean of \(U z(S)\) at \(R\) is
\((h/r)w'(R)\) by differentiating the shifted Gaussian density.
Integrate the derivative against \(e^{-R^2/2}\) and use
\(\int w\,d\nu=\int z\,d\nu=0\). The boundary term is essential.

For a general test put \(a=rRS/h^2,\ \rho_a=e^{-a}I_0(a)\).
Using the notation for the [centered-arc self-pairing](THREE_CELL_SHARP_ALIGNED_PAIR.md#separate-the-midpoint-and-the-difference),
define
\[
 H(R,S)=S_a((P(R)+P(S))/2)-S_a(\mathbf1/3),\quad
 j_a(t)=\frac{1}{2\rho_a}\int_0^t(t-u)e^{-a\pi^2 u^2/2}du
 \quad(0\le t\le\sqrt2).
\]
Write \(j_a^*(s)=\sup_{0\le t\le\sqrt2}(st-j_a(t))\).
Then for any vector \(l\) in the centered label plane,
\[
 S_r(A)-S_r(T)\le J_b-\frac h r l\cdot F_b+
       \mathbb E\left[1_{R\ge b}
              \left(H+j_a^*(|lU|/R)\right)\right].           \tag{4}
\]
In fact the centered-arc bound gives \(G\le H-j_a(D)\) for
\(D=|z(S)-z(R)|\). Use \(\cos(\pi u)\ge1-\pi^2u^2/2\)
in the exact negative term. Summing over coordinates gives the
bound since \(j_a(t)/t^2\) decreases. Now use the price
\(-lU/R\) on \(z(S)-z(R)\) and (3). Although \(U\) contains
angular information, the inequality for the conditional gain
holds for **every** price at fixed radii. It is applied after
averaging the actual angular agreement. The term \(j_a^*\) is
bounded by \(\sqrt2 |lU|/R\) at this price.

The same argument permits one field for many cuts. For a finite
list \(b_i\ge b\), replace \(lU/R\) in (4) by
\((U/R)\sum_{b_i\le R}l_i\) and \(l\cdot F_b\) by
\(\sum_i l_i\cdot F_{b_i}\). There is still just one conjugate
cost at each pair. The vector price can also be averaged given
\(R,S\) before taking the conjugate, by conditional Jensen.
These statements use only one endpoint to choose the cut, so
pairs crossing it have the correct multiplicity.

## DAC2. A numerical criterion using the central gain and flux

In the quantitative range above, (1) and
\[
           J_b\le .28hp^2,\qquad |F_b|\ge .775p              \tag{5}
\]
imply (2). Take \(l=.75p F_b/|F_b|\). Use the price in (4)
only on \(R\ge b,\ S\ge.75R,\ |U|\le20\).
For \(S\ge.75R,\ R\ge b\) we have \(a>200\) and
\(\rho_a\le.41/\sqrt a\) by [CWF1](THREE_CELL_CLIPPED_WIDTH_FLOW.md#positive-charge).
For \(0\le t\le .21/\sqrt a\), Jensen with the triangular
density gives \(j_a(t)\ge .96 t^2/(4\rho_a)\).
At the upper endpoint this exceeds \(.1t\). Convexity
therefore gives \(j_a^*(s)\le\rho_a s^2/.96\) for
\(0\le s\le.1\), covering all retained prices.

For the quadratic price use \(S/R\ge r+hU/R\).
On \(S\ge.75R\),
\[
 \sqrt{R/S}\le r^{-1/2}-\frac{hU}{2r^{3/2}R}
                            +.8(hU/R)^2 .
\]
This is Taylor's bound for the inverse square root on
\([.75,\infty)\), also valid when \(r+hU/R<.75\) by
monotonicity of the polynomial to the left of \(r\).
The polynomial is positive everywhere. Multiply by \(U^2\),
drop the restriction on the right, and use the normal moments.
After another factor \(r^{-1/2}\) the bound is at most 1.003.
Thus the expected cost is at most
\[
 \frac{.75^2\cdot .41\cdot1.003}{.96}hp^2
       \int_b^\infty \frac{e^{-R^2/2}}{R^2}\,dR
                      <.277hp^2.                            \tag{6}
\]
The integral is \(e^{-b^2/2}/b-\int_b^\infty e^{-R^2/2}dR\).
The omitted linear price costs less than \(.0001hp^2\).
Indeed \(S<.75R\) implies \(U<-(r-.75)b/h\). Use
\(D\le\sqrt2\) and
\(\mathbb E[|U|1_{|U|>t}]=2\phi(t)\), with \(\phi\) the
standard normal density. On \(S<.75R\) the entire gain costs
at most the probability of this event with \(R\ge b\),
less than \(.0001h^7\). On \(|U|>20,\ S\ge.75R\) use \(G\le H\).

For (1)'s exceptional pairs, the
[CWF1 positive Taylor coefficient](THREE_CELL_CLIPPED_WIDTH_FLOW.md#positive-charge)
gives \(H\le.31(8/3)/\sqrt a\le 2.1h\).
On all remaining pairs with \(S\ge.75R,\ R\ge b\) the sums
of widths stay at distance at least \(v(R)\) from 0 and 2
throughout interpolation from \(2/3\). Therefore
\[
 H\le \rho_a^{-1}e^{-a(1-\cos\pi v(R))}
   \le \rho_a^{-1}h^{11},
\]
using \(v(R)<.1\) and \(1-\cos\pi v\ge4v^2\).
The conditional density of \(S\) is
\((S/h^2)\rho_a e^{-(S-rR)^2/(2h^2)}\).
Integrating after canceling \(\rho_a\) gives at most \(6/h\)
for the expectation of \(1/\rho_a\), by the first moment
of \(R\). Hence this part costs less than \(.0001h^7\).
Since \(h^7\le hp^2\), the net exterior loss in units of
\(hp^2\) is at least
\[
      .75\cdot .775-.277-2.1\cdot .005-.0003>.293 .
\]
This proves the criterion.

## DAC3. Cost of a translated tripod on the inner disk

For a globally translated tripod \(T+pe\), \(|e|=1\), we claim
\[
                        J_b(T+pe)<.275hp^2 .                 \tag{7}
\]
This reference need not be balanced. Write \(u\) for a unit vector
with normalized uniform angular average denoted by brackets.
Set
\[
 D(t,u)=\Pr\{T(tu)\ne T(rtu+hZ)\},\qquad f(t,u)=t e^{-t^2/2}D(t,u),
 \quad m=.457,\quad M=.463 .
\]
Let \(D_1(t,u)\) denote the expectation of \(|Z|\) times the
same disagreement indicator. We will use the estimates
\[
 \begin{split}
 \int_0^M\langle f(t,u)\rangle dt &\le .386hM+1.8h^2,\\
 .380 h/t\le\langle D(t,u)\rangle &\le .387h/t \quad(m\le t\le M),\\
 \langle D_1(m,u)\rangle &\le 1.75h/m,\qquad
 0\le-\partial_tD(t,u)\le W(u),\qquad
 \langle W\rangle\le .387h/m^2\quad(m\le t\le M).
 \end{split}                                                \tag{8}
\]

To prove these, for a direction at angle \(\alpha\in(0,2\pi/3)\)
inside its sector the event is the union of the two violations
of the bounding half-planes. The two thresholds in standard normal
units are \(rt\sin\alpha/h\) and \(rt\sin(2\pi/3-\alpha)/h\).
The events decrease with \(t\). Bound the rate of decrease by
the sum of the two individual rates at \(m\), giving \(W\).
Both \(W,D\) are invariant under rotation by \(2\pi/3\).
For \(D\) the upper bound is the average of the union bound,
\[
 \frac3\pi\int_0^{2\pi/3}\overline\Phi(rt\sin\alpha/h)d\alpha .
\]
For a lower bound integrate only the nearer violation, giving
the same expression up to \(\pi/3\). Integrate at least to 1
with \(\sin\alpha\le\alpha\) and use
\(\int_0^v\overline\Phi(s)ds\ge\phi(0)-\phi(v)\).

For upper bounds split at \(s=.15\). On the first part substitute
\(\sin\alpha\) with Jacobian at most \(1/\cos s\). For \(D,W\)
use \(\int_0^\infty\overline\Phi(v)dv=
\int_0^\infty v\phi(v)dv=\phi(0)\).
On the second part use \(\sin\alpha\ge\sin s\) in the normal
density or tail, with \(\overline\Phi(v)\le e^{-v^2/2}/2\)
for \(v\ge0\). For \(D_1\) use
\(\sqrt{2\overline\Phi(v)}\le e^{-v^2/4}\) per violation.
For the integral through \(M\), on the first part the upper
bound for \(\langle D\rangle\) is \(.386h/t\). On the second
part integrate first in \(t\) with
\(\int_0^\infty v\overline\Phi(v)dv=1/4\). The extra cost is
at most \(3h^2(\cot s+1/\sqrt3)/(4\pi r^2)\).
These give (8).

### Moving the cut along with the density

In the translated disagreement integral substitute
\(X=tu+pe\) and \(Y=rtu+hZ+pe\).
Relative to centered independent coordinates \(tu,Z\), the
density multiplier is
\[
 \exp[-p(tq+k e\cdot Z)-(1+k^2)p^2/2],\qquad
 q=e\cdot u,\quad k=(1-r)/h=h/(1+r).
\]
The inner cutoff becomes \(t<b+\Delta\), with
\[
 \Delta=-pq-\frac{p^2(1-q^2)}{b+\sqrt{b^2-p^2(1-q^2)}} ,
 \qquad |\Delta|\le p.
\]
Use \(\exp(v)\ge1+v\) to lower bound translated disagreement.
The two linear terms integrate to zero on the fixed disk by
threefold symmetry. The constant quadratic cost in units of
\(hp^2\) is at most \(.501(.386M+1.8h)\) by (8).
It remains to estimate the signed integrals from \(b\) to
\(b+\Delta\).

First, on \([m,M]\),
\[
 \partial_t f(t,u)\ge K(u):=
  (1-M^2)e^{-M^2/2}D(M,u)-M e^{-m^2/2}W(u).
\]
In particular \(\int_b^{b+\Delta} f\ge\Delta f(b,u)+
\Delta^2 K(u)/2\) for either sign of \(\Delta\).
For any threefold invariant \(g(u)\),
\(\langle qg\rangle=0,\ \langle q^2g\rangle=\langle g\rangle/2\).
Consequently the first term costs at most
\(.387e^{-b^2/2}/(4m)\) in our units. For the second put
\[
 A_0=(1-M^2)e^{-M^2/2}\frac{.380}{M},\quad
 A_1=M e^{-m^2/2}\frac{.387}{m^2},\quad
 A_2=(1-M^2)e^{-M^2/2}\frac{.387}{M}+A_1 .
\]
Then \(\langle K\rangle\ge h(A_0-A_1)\) and
\(\langle |K|\rangle\le h A_2\). The second term costs at most
\[
 \frac{A_1-A_0}{4}+
       \frac{A_2}{2}\left(\frac{p}{m}+\frac{p^2}{4m^2}\right)
\]
by expanding the squared displacement.

Next, the term \(-ptq\) in the density **improves** the bound
to leading order. For fixed \(u\), put \(V(u)\) equal to the
average of \(t f(t,u)\) on the interval between the two cutoffs,
with its point value for a degenerate interval. The contribution
to the gain is \(p\langle q\Delta V\rangle\).
Pointwise,
\[
 m^2e^{-M^2/2}D(M,u)\le V(u)\le M^2e^{-m^2/2}D(m,u).
\]
Use the lower bound against \(-p^2q^2\) and the upper one on
the remainder. In units of \(hp^2\) the contribution is at most
\[
 -\frac{m^2e^{-M^2/2}}2\frac{.380}{M}
 +\frac{p}{2m}M^2e^{-m^2/2}\frac{.387}{m}.
\]
Finally the \(Z\) term costs at most
\(.0051(1+p/(2m))M\cdot1.75/m\) by (8) and monotonicity of
\(D_1\). Adding the five bounds gives less than .275.
This proves (7) without expanding in \(p/h\).

## DAC4. The mass forced by the displaced junction

Let the sector bisectors of \(T\) be \(c_i\), and set
\(d_i=-\sqrt{2/3}\,c_i\cdot e\). Then \(d\) is a centered
unit label vector. Denote by \(z_p\) the widths of \(T+pe\)
minus equal thirds. For every positive radius \(s\),
\(d\cdot z_p(s)\ge0\). Indeed the label maximizing
\(c_i\cdot(su-pe)\) has nonincreasing \(c_i\cdot e\) as
\(p\) increases. For \(s>p\), if \(n_j\) are the three ray
normals toward the next sector in cyclic order, the boundary
angles shift by \(\arcsin(p\, n_j\cdot e/s)\). These shifts
are on the outgoing branches since the vertex is inside the
circle. The next bisector minus the preceding one is
\(\sqrt3\,n_j\). Hence
\[
 d\cdot z_p(s)=\frac{\sqrt2}{2\pi}\sum_j(n_j\cdot e)
                \arcsin(p\,n_j\cdot e/s)
             \ge \frac{3\sqrt2}{4\pi}\frac p s .             \tag{9}
\]
For \(.044\le R\le b\), \(|Z|\le4\) ensures \(S>p\)
and has probability above .999. By Cauchy–Schwarz,
\[
 \mathbb E[1_{S>p}/S\mid R]\ge
 \frac{.999^2}{\sqrt{R^2+2h^2}} .
\]
The definition of \(F_b\) applies also to the unbalanced reference,
independently of (3). Use (9) in the boundary term and the integral
from .044 to \(b\), bounding the Gaussian weight below by its
value at \(b\). This gives
\[
 \frac{d\cdot F_b(T+pe)}p\ge
 \frac{3\sqrt2}{4\pi} .999^2 e^{-b^2/2}
 \left(\frac1{\sqrt{b^2+2h^2}}+
       \sqrt{b^2+2h^2}-\sqrt{.044^2+2h^2}\right)>.783 .
\]
For the last bound, the sum of the first two terms decreases as
\(h\) increases in this range.

## DAC5. Transfer to a measurable partition

For \(R\le b\), the conditional probability of \(S>B\) is at
most \(h^{10}\) by the planar normal tail. If the disagreement
mass on the disk of radius \(B\) is \(\mu\le .002hp^2\), the
actual \(J_b\) differs from its translated value by at most
\(2\mu+h^{10}\), by the two Gaussian marginals. Thus (7) implies
the first part of (5).

For the smoothed mass, the conditional radial law at \(R=b\)
has density relative to \(\nu\) at most \(3/h\) on \(S\le B\).
Indeed this density is
\[
 h^{-2}e^{S^2/2-(S-rb)^2/(2h^2)}\rho_{rbS/h^2}.
\]
Use \(B<.56\) and \(\rho_a\le\sqrt{\pi/(8a)}\) for \(S\ge b/2\),
and the Gaussian factor alone below \(b/2\).
For the integral part of \(F_b\) use the ordinary marginal.
Since the two weights in \(F_b\) have total mass one, the
error in \(F_b\) is at most
\[
 \sqrt2\big((1+3/h)\mu+h^{10}\big)<.001p .
\]
This proves (5), hence (2).

## Scope and replay

Run [the directed scalar checks](check_three_cell_displaced_core.py)
with python-flint and assertions enabled. The Gaussian tails divided
by powers of \(h\) used in DAC2 and DAC5 increase up to \(h=.01\)
by differentiation. The fixed cutoff at 20 uses \(h\ge10^{-8}\).
The shell bounds in DAC3 use decreasing Gaussian tails times powers
of \(t/h\) for \(t/h\ge45.7\).

The comparison allows arbitrary measurable exterior repairs under
(1). It does not show that an actual competitor has a displaced
tripod on the central disk or that it satisfies (5). In particular
the sign of the central gain relative to the flux for more general
central geometries and the treatment of extensive missing labels
are open. The unrestricted correlation intervals are unchanged.
