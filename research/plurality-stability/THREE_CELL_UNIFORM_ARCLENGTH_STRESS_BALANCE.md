# Uniform relative arclength control for three displaced arms

Let \(9/10\le r<1\), \(h=\sqrt{1-r^2}\), and let \(A\)
be a balanced planar maximizer with \(S'_r(A)\le S'_r(T)\).
Assume its interface consists, up to arclength-null sets, of
three proper injective rectifiable arcs of distinct fixed
tags, disjoint except for a common initial point \(p\).
Write the physical arclength parametrizations as \(p+u_i(s)\),
\(s\ge0\), \(i=1,2,3\). There exist absolute constants
\(p_*>0,C<\infty\), independent of \(r\), such that for
\(|p|\le p_*\),
\[
 \sum_i\int_0^\infty \phi(s)(s^2-|u_i(s)|^2)\,ds
                    \le C |p|^2,\qquad
                   d(A,\operatorname{Orb}T)\le C |p| .      \tag{UAO1}
\]
The condition does not require radial graph charts or a
bound on their slopes. It quantifies macroscopic shape
from the actual interface derivative and balance.
[Label-plane surface comparison (LO5)](THREE_CELL_LOCALIZED_INTERFACE_ORDER_TEST.md#the-label-plane-surface-interaction)
[Arclength kernel and quadratic displacement (OA3–OA11)](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#quadratic-loss-at-a-common-displaced-junction)

## UAO1. Positive volume and kernel reserves

Use the Euclidean-arclength joint Gaussian kernel
\[
 K_r(x,y)=\frac{1}{(2\pi)^2h^2}
       \exp\left(-\frac{|x|^2+|y|^2}{2(1+r)}
                 -\frac{r|x-y|^2}{2h^2}\right).
\]
For \(s,t\ge0\), write \(J_{ii}(s,t)=J_d(s,t)\) for
the reference centered same-ray kernel and
\(J_{ij}(s,t)=J_o(s,t)\) for the reference different-ray
kernel. Use coefficients \(c_{ii}=2,c_{ij}=1/2\) otherwise.
Write \(K_r(p+u_i(s),p+u_j(t))=J_{ij}(s,t)e^{\zeta_{ij}(s,t)}\).
Define
\[
 \begin{split}
 D_i(s)&=s^2-|u_i(s)|^2,\qquad S(s)=\sum_i u_i(s),\\
 E_{\exp}&=\sum_{i,j}c_{ij}
     \int_{[0,\infty)^2}J_{ij}(s,t)
                     (e^{\zeta_{ij}}-1-\zeta_{ij})\,ds\,dt,\\
 G&=\sum_i\int_0^\infty\phi(s)D_i(s)\,ds+hE_{\exp}.
 \end{split}
\]
All summands defining \(G\) are nonnegative. They are
finite for a maximizing partition by (LO5) and the
integrability of the reference logarithmic terms.
Let \(w(s)=\int_0^\infty[2J_d(s,t)+J_o(s,t)]dt\).
The self marginal and the pointwise bound \(J_o\le J_d\)
give \(c\phi(s)\le h w(s)\le C\phi(s)\) for absolute
\(0<c<C\). Indeed
\(J_d=(2\pi h)^{-1}k_r(s,t)\) for the standard bivariate
normal density \(k_r\), whose positive half-line
marginal at \(s\) is \(\phi(s)\Phi(rs/h)\).

The unshifted exponent gains on the three same-ray terms
sum to at least \(\sum_i(D_i(s)+D_i(t))/(2(1+r))\).
The sum on the six cross terms is at least
\(\sum_i(D_i(s)+D_i(t))/(1+r)\). For the second bound
use (OA5) and \(S(s)\cdot S(t)\ge-\sum_iD_i(t)\) for
\(s\le t\), given by (OA10). Dropping the nonnegative
cross squares avoids using a cross kernel on any fixed
physical annulus when \(h\) is small. The common shift \(p\)
adds exactly
\[
     -\frac{3|p|^2}{1+r}\int_0^\infty w(s)\,ds
     -\frac{2}{1+r}p\cdot\int_0^\infty w(s)S(s)\,ds
\]
to the linear term in the integrated energy difference.
Retain the exact nonnegative exponential remainder.
By (LO5) the true label-plane energy is at most that of
the centered tripod. Multiplying the comparison by \(h\)
gives
\[
                G\le C\left(|p|^2+
                         |p|\int_0^\infty\phi(s)|S(s)|\,ds\right).
                                                               \tag{UAO2}
\]
Until stated otherwise \(C\) may increase by an absolute
factor. The bound \(|S(s)|\le3s\) shows \(G=O(|p|)\).
Thus \(G\) is uniformly small as soon as \(|p|\) is small.

## UAO2. The remainder controls late visits to the core

Assume \(0<G<1\) and define
\(L^2=(3/2)\log(1/G)\). The arclength loss
\(\delta_i(s)=s-|u_i(s)|\) is nonnegative and
nondecreasing by the unit-speed arclength bound.
Therefore
\[
     \delta_i(L)\le \frac{G}{L\phi(L+1)}=o(1)
                         \quad(G\downarrow0).
\]
For this estimate integrate \(D_i(s)\ge L\delta_i(L)\)
on \([L,L+1]\). The same argument gives \(\delta_i(1)=O(G)\).

No arm enters \(B_{.85L}(0)\) relative to \(p\) after
arclength \(L\), for \(G\) sufficiently small independently
of \(r\). Otherwise it traverses a connected subarc \(I\)
from physical radius \(.9L\) to \(.85L\) after \(L\),
staying between those two radii. Its arclength is at least
\(.05L\). For \(s\in I\) and \(s\le t\le s+h/2\), the
physical positions \(p+u_i(s),p+u_i(t)\) have norms
at most \(.9L+2\), using \(|p|\le1\), and their separation
is at most \(h/2\). The own-arm exponent gain satisfies
\[
            \zeta_{ii}(s,t)\ge
                            \frac{L^2-(.9L+2)^2}{1+r}>2
\]
for sufficiently large \(L\). The arclength chord
\(|u_i(s)-u_i(t)|\le |s-t|\) accounts for the nonnegative
difference term. For \(z\ge2\) one has
\(e^z-1-z\ge c e^z\). It follows by restricting the
same-arm remainder to these pairs that
\[
       G\ge h E_{\exp}
         \ge c L\exp\left(-\frac{(.9L+2)^2}{1+r}\right).
\]
The right side divided by \(G\) tends uniformly to infinity,
since \(.9^2(3/2)/(1+.9)<1\).
This contradiction proves the assertion. This step is
needed because radial loss weighted at the original
arclength alone need not control a long return to a
physically central window.

## UAO3. Gaussian label proximity and balance

At arclength one, choose \(v_i=u_i(1)/|u_i(1)|\).
These are unit vectors, since \(\delta_i(1)=O(G)\).
The arclength estimate (OA4) gives
\[
 \begin{array}{ll}
 |u_i(s)-s v_i|\le \sqrt{sD_i(1)}+sD_i(1),&0<s\le1,\\[1mm]
 |u_i(s)-s v_i|\le \sqrt{(s-1)D_i(s)}+sD_i(1),&s\ge1 .
 \end{array}                                                 \tag{UAO3}
\]
Here \(|u_i(1)-v_i|=\delta_i(1)\le D_i(1)\).
These inequalities do not require monotone radial
projection.

First the three \(v_i\) have a fixed positive angular
separation. On the fixed physical annulus
\(.1\le t=|x-p|\le3\), all the crossings of arm \(i\)
lie in an angular strip about \(v_i\) of width tending
to zero with \(G\). To see this, (UAO2) restricts them to
\(s\le L\), with \(t\le s\le t+\delta_i(L)\); use (UAO3)
and \(D_i(s)\le2s\delta_i(L)\). If two directions
are within \(.1\) radians, cover their angular strips
by one interval of length at most \(.1+o(1)\). Cover the
third with one further interval of length \(o(1)\).
The at most two complementary pieces of the annulus
are connected and have no interfaces. Thus they use at
most two labels. The Gaussian mass in the angular
strips and outside the annulus is less than \(1/3\)
for sufficiently small \(G,|p|\), by polar integration
and the Gaussian ball and tail bounds. This contradicts
balance.

For \(CG\le t\le.85L\), with the constant in \(CG\)
chosen large, each arm's intersections with the circle
lie in disjoint fixed-width neighborhoods of its
direction \(v_i\). For small \(t\), use
\(s\le t+O(G)\) and the first line of (UAO3), giving
angular error \(O(\sqrt{G/t})\). For \(t\ge1/2\), use
\(\delta_i(L)=o(1)\) to place every crossing close to
its direction. At almost every \(t\), each arm has an
odd number of crossings: the proper curve starts inside
and ends outside the circle, and crossings have finite
multiplicity by the one-dimensional coarea formula.
Across its strip, every crossing switches the same
two labels. Hence the labels on the two adjacent gaps
differ and are those of its declared tag. The three
gaps carry three different labels. They remain the
same as \(t\) varies across the stated interval,
since the gaps between fixed-width strips are ordinary
connected interface-free open regions.
Let \(Y_p\) be the straight-ray cluster from \(p\) with
directions \(v_i\) and these labels. At each generic
radius any difference from \(A\) lies in its three
actual thinner error strips.

For \(t\ge1/2\) the thinner angular widths are bounded
by
\[
 C\,\frac{\sqrt{(t+1)D_i(t+1)}+(t+1)D_i(1)}{t}.
\]
This follows from \(s\le t+\delta_i(L)\le t+1\),
monotonicity of \(D_i\), and (UAO3); the case \(s\le1\)
uses \(D_i(1)\le D_i(t+1)\).
The planar Gaussian density in coordinates about \(p\)
is bounded by \(C e^{-.45t^2}\) for \(|p|\le1\).
Integrate the widths with the radial Jacobian \(t\).
Cauchy–Schwarz against \(D_i(t+1)\phi(t+1)\), using
\(\int_0^\infty(t+1)e^{-.9t^2+(t+1)^2/2}\,dt<\infty\),
gives an \(O(\sqrt G)\) bound. The widths at \(t<1/2\)
give the same order. The disk \(t<CG\) costs \(O(G^2)\)
and the remaining exterior costs at most
\(\exp[-(.85L-|p|)^2/2]=O(\sqrt G)\),
since \(.85^2(3/2)/2>1/2\).
Consequently \(d(A,Y_p)\le C\sqrt G\).

Translating the underlying Gaussian by \(p\) costs
\(O(|p|)\) in total variation. Balance and the last
distance bound therefore give every centered ray sector
of \(Y_0=Y_p-p\) width \(2\pi/3+O(|p|+\sqrt G)\).
Thus \(|\sum_i v_i|\le C(|p|+\sqrt G)\).
Integrate (UAO3) against \(\phi\) and use
Cauchy–Schwarz to obtain
\(\int\phi|S|\le C(|p|+\sqrt G)\).
Now (UAO2) and completion of the square give
\(G\le C|p|^2\), proving the first bound of (UAO1).
The sector-width bound and the strip estimate for
translating three rays show
\(d(Y_p,\operatorname{Orb}T)\le C(|p|+\sqrt G)\),
which gives the second bound. If \(G=0\),
all three branches are already rays and the same balance
and translation argument applies directly.

The proof also controls a weighted arclength slope:
\[
      \sum_i\int_0^\infty \phi(s)|u'_i(s)-v_i|^2\,ds
             \le C G(1+\sqrt{\log(1/G)})
\]
for \(0<G\) small. Indeed
\(2s(s-u_i(s)\cdot v_i)=D_i(s)+|u_i(s)-s v_i|^2\).
Integrate the derivative of \(s-u_i(s)\cdot v_i\) by
parts against \(\phi(s)\) and use (UAO3).
The only extra weighted integral is \(\int s\phi D_i\),
bounded by \(C G(1+\sqrt{\log(1/G)})\) by splitting at
\(\sqrt{4\log(1/G)}\) and using \(D_i(s)\le s^2\) on
the outside.

The estimates need the stated global three-arm topology
and a small common apex. They supply no effective entry
into that topology for arbitrary maximizers and do not
force a nonzero apex to vanish. In particular at the noise
scale (UAO3) only gives displacement \(O(|p|\sqrt h)\)
relative to the tripod about \(p\). If \(|p|\gg\sqrt h\),
this does not give a uniformly small noise-scale graph
error. The unconditional near-one interval is unchanged.
