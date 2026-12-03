# Effective density and bounded triple-junction isolation

A phase-density bound for actual maximizers gives a quantitative
separation test for two triple ties. A single fitted microscopic
tripod at one of the ties supplies the short-distance comparison.
The fit can be requested on a window whose size is determined
by an earlier, coarser mesoscopic test.

Use the [priced local minimality inequality (SL4)](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md#priced-local-minimality-and-a-widened-cut-bound),
the [direct mesoscopic fit and its Gaussian transfer (MF1 and MF8)](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md),
and the [Euclidean tripod score margin (P5)](THREE_CELL_NEAR_ONE.md#a-compact-euclidean-junction-test).
The microscopic fit is an input to the uniqueness statement.
The [binary arm construction](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md)
describes how to obtain this input.

## Effective phase density and bounded triple uniqueness

Let \(A\) be a balanced planar Gaussian maximizer, with label
distance at most \(10^{-8}\) from a centered simplex \(T\).
Write \(\rho=1-e^2/2\) and assume \(e(M+2)\le10^{-33}\).
For every \(x_0\in B_M\) where label \(i\) is a score winner,
\[
 |A_i\cap B_s(x_0)|\ge c_{\rm den}s^2,\qquad
 c_{\rm den}=9\cdot10^{-13},\qquad
 4e\le s\le \frac{10^{-14}}{M+2}.
 \tag{JD1}
\]
The bound applies to each label at a multiple tie. Here and below
areas are planar Lebesgue areas.

In noise coordinates about \(x_0\), use the normalized pair kernel
\(K(x,y)=G(y-x)W((x+y)/2)\) and marginal ratio \(\Gamma\)
from (SL4). For \(r e(M+2)\le10^{-14}\), one has \(\Gamma\le2\)
on \(B_r\), and for \(x\in B_r\),
\[
 W(x+z/2)\le2e^{|z|/10},\qquad
 W(x+z/2)\ge1/2\quad(|z|\le1).
\]
These follow by expanding the exponent of the density ratio.
Put \(E=A_i^{(e)}\cap B_r\), \(V(r)=|E|\) and
\(L(r)=\int_{E\times(A_i^{(e)}\setminus B_r)}K\). For each \(j\ne i\),
recoloring \(E\) into \(j\) changes the ordered cut by
\(2L(r)-2\int_{E\times A_j^{(e)}}K\). Its price term has absolute
value at most \(4\sqrt2\|\beta\|_2 V(r)\), since \(\Gamma\le2\).
Use (SL4), \(\|\beta\|_2\le2.56\cdot10^9e\), and
\(e^2V(r)\le\pi(er)^2\). Summing the two resulting bounds and
adding \(L(r)\) gives
\[
 P_K(E):=\int_{E\times E^c}K
 \le 3L(r)+2\cdot10^{10}e V(r).
\]
Indeed, the two additional terms together are bounded by
\((4\sqrt2\,2.56\cdot10^9+1.5\cdot10^{23}\pi(er)^2)e V(r)\).

Write \(P_0(E)=\int_{E\times E^c}G(y-x)1_{\{|y-x|\le1\}}\).
With \(\zeta(x)=(5/\pi)(1-|x|^2)^4_+\) and \(v=\zeta*1_E\),
the pointwise bounds \(\zeta\le17G,\ |\nabla\zeta|\le150G\)
on \(B_1\) give
\(\|v-1_E\|_1\le34P_0(E)\) and
\(\|\nabla v\|_1\le300P_0(E)\).
Both follow from the integrals of the translated differences
in the two orders, and the second uses \(\int\nabla\zeta=0\).
If the first norm is at least \(V(r)/4\), then
\(P_0(E)\ge V(r)/136\). Otherwise \(v\ge1/2\) on a subset
of \(E\) of area at least \(V(r)/2\).
For a compactly supported smooth \(v\), bounding \(|v|\) by
the integral of the respective derivative on each horizontal and
vertical line, multiplying, and integrating gives
\(\|v\|_2^2\le\|\partial_1v\|_1\|\partial_2v\|_1\).
Thus \(P_0(E)\ge \sqrt{V(r)}/(300\sqrt8)\) in the second case.
It follows that \(P_K(E)\ge\min(V(r),\sqrt{V(r)})/1800\).
The \(2\cdot10^{10}eV(r)\) term costs at most half of
this bound since \(e\le10^{-33}\) and
\(e\sqrt{V(r)}\le\sqrt\pi\,10^{-14}/(M+2)\).
Hence \(L(r)\ge\min(V(r),\sqrt{V(r)})/10800\).

For \(R\le10^{-14}/[e(M+2)]\), integrate over \(r\in[R/2,R]\).
Each crossing pair is counted for a set of radii of length at
most \(|x-y|\), and its inside endpoint belongs to
\(A_i^{(e)}\cap B_R\). The upper bound for \(W\) gives
\(\int_{R/2}^R L(r)\,dr\le4V(R)\), using
\(\mathbb E[|Z|e^{|Z|/10}]<2\) for standard planar Gaussian \(Z\).
Therefore
\[
 V(R)\ge \frac{R}{86400}\min(V(R/2),\sqrt{V(R/2)}).
\]
At the center a winner's unadjusted score is at least
\(1/3-2\|\beta\|_\infty>1/4\). The actual conditional Gaussian,
with mean \(-e x_0/2\) and standard deviation \(a\le1\) in
noise coordinates, has mass below \(1/8\) outside \(B_4\),
and density bounded by 1. Thus \(V(4)\ge1/8\).
For \(R\ge8\), \(\min(V(R/2),\sqrt{V(R/2)})\ge\sqrt{V(R/2)}/3\).
Writing \(q(R)=V(R)/R^2\), the recurrence at dyadic radii reads
\(q(R)\ge \sqrt{q(R/2)}/518400\).
Its beginning value \(q(4)\ge1/128\) exceeds the square fixed
point. Monotonicity of \(V\) interpolates between the dyadic
radii with loss at most 4. In physical coordinates this proves
(JD1).

### Separation of bounded triple ties

Use \(\xi=10^{-16}\), \(\epsilon=\xi/256\),
\(\lambda=\epsilon^2/(2\cdot10^{20})\), and take
\[
 S_0=\max\{40,10^{22}/(16\lambda^{5/2})\},\qquad
 \ell_0=\min\left\{
   \frac{10^{-14}}{M+2},\frac{10^{-12}}{16K(M+2)},
   \frac{\lambda}{16(4.56\cdot10^{10}+67(M+1))K^2}
 \right\},\quad K=2053.
\]
At a triple center \(x\in B_M\), every scale \(s\) in physical
units with \(eS_0\le s\le\ell_0\) gives a reference partition
in \(B_{16s}(x)\) with area mismatch at most \(\xi s^2\), by
(MF1) and (MF8) at physical length \(16s\).
For any other triple \(y\in B_{2s}(x)\), and also for \(x\),
each of the three reference phases must meet \(B_{s/10}\)
about the triple. Indeed, the absence of one would cost
\(c_{\rm den}s^2/100>\xi s^2\) by (JD1). This forces a tripod.
At any point a distance \(r\) from a regular tripod apex,
one reference cell has distance at least \(r/2\) from the point.
To see this, one bisector has angle at least \(120^\circ\) to
the point's direction from the apex, so the closest direction
of its sector has angle at least \(60^\circ\). Therefore the
two triples must both lie within \(s/5\) of the reference apex.
Taking their separation as the scale \(s\) is impossible:
\(s\le2s/5\).

For an explicit bounded confinement of triples, assume \(M\ge1\),
and put \(b_M=(2\pi)^{-1}\exp(-(M+1)^2/2)\).
If \(4e\le\ell_0/32\) and the coarse label mismatch satisfies
\[
 \gamma(A\ne T)< b_M c_{\rm den} (\ell_0/32)^2 ,
 \tag{JD2}
\]
all triples in \(B_M\) are in \(B_{\ell_0/8}\).
Indeed, at any other point one original simplex cell is at
distance at least \(\ell_0/16\). The actual winner of that label
would occupy at least \(c_{\rm den}(\ell_0/32)^2\) area in
\(B_{\ell_0/32}\), where the Gaussian density is at least \(b_M\).
This violates (JD2). The same proof bounds any actual winner
point's distance to its aligned simplex cell by \(\ell_0/16\).
Taking a smaller test radius gives any fixed smaller distance,
with the corresponding stronger coarse threshold.

### The short-distance overlap and its quantitative score test

Suppose \(p\) is a triple center and its fine microscopic fit
agrees up to area \(10^{-12}\) on \(B_{S_0+32}(p)\) in noise
coordinates with a freely translated and rotated regular
tripod. The fit is needed at just this one triple, and its
tolerance and ball can be fixed *after* \(S_0\) above is fixed.
The finer mesoscopic tolerance used in constructing the
microscopic fit can have a much larger return radius.

If
\[
 100\big(e(1+M)+e^2(S_0+1)\big)+2.56\cdot10^9e
    \le10^{-11},
 \tag{JD3}
\]
the actual adjusted scores and individual gradients on
\(B_{S_0}(p)\) differ by less than \(10^{-10}\) from the
exact unit Gaussian scores of the fitted tripod.
Indeed, for input \(y\) in that noise ball the actual
conditional kernel has center \(\rho y-e p/2\) and standard
deviation \(a=\sqrt{1-e^2/4}\). In comparing this with
center \(y\) and standard deviation 1, all intermediate
standard deviations are at least \(1/2\).
For a two-dimensional Gaussian density \(G_{m,a}\), the
\(L^1\) norms of its center derivative in any unit direction
and its standard deviation derivative are at most \(2,8\)
on that parameter interval. The corresponding bounds for
derivatives of the center gradient in Euclidean vector
norm are \(12,40\). For example these follow respectively
from \(\mathbb E|Z\cdot v|/a\),
\(\mathbb E(|Z|^2+2)/a\),
\(\mathbb E(|Z|^2+1)/a^2\), and
\(\mathbb E(|Z|^3+4|Z|)/a^2\).
For the differentiated kernel account also for the factor
\(\rho\). These estimates and the price bound give the
left side of (JD3) as a common upper bound for the
parameter and price errors. For the fixed Euclidean
comparison, the local profile error times the supremum of
the corresponding density or gradient is at most \(10^{-12}\).
The outer tail begins at distance 32, so its score and
gradient contributions are less than \(10^{-12}\) as well.
More generally, on the observation ball of radius \(L\),
a fit of area error \(m\) up to radius \(L+b\), \(b\ge2\),
gives the common score and gradient error
\[
 100\big(e(1+M)+e^2(L+1)\big)+2.56\cdot10^9e
     +m+5(b+1)e^{-b^2/2}.
 \tag{JD3a}
\]
The bound on the gradient tail follows by integrating the
Gaussian radial first moment on \(r\ge b\). In fact
\(\int_b^\infty r^2e^{-r^2/2}\,dr\le(b+1/b)e^{-b^2/2}\).

At every reference point \(y\), (P5) gives score spread
at least \(\min(1,|y-v|)/400\), where \(v\) is the
fitted apex. Indeed \(y\) is in a sector, and one of its
two inward supporting-line angles to \(y-v\) has sine
at least \(1/2\). A zero of the actual two-score
contrast map in \(B_{S_0}(p)\) therefore lies within
\(8\cdot10^{-8}\) of \(v\). The exact tripod contrast
Jacobian at \(v\) has least singular value
\(3/(4\sqrt\pi)>.4\). Each reference pair-contrast Hessian
is bounded by \(4\), by differentiating the Gaussian along
a line and using \(\mathbb E|Z_1^2-1|\le2\) for each label.
Throughout the small ball around \(v\) containing any
two zeros, the actual contrast Jacobian differs from the
fixed reference apex Jacobian by at most
\(4\sqrt2(8\cdot10^{-8})+2\sqrt2\cdot10^{-10}<.01\).
This estimate is needed only on the intersection with
\(B_{S_0}(p)\), which is convex. Integrate along the line
segment between the two supposed zeros and use the least
singular value to contradict their distinctness.

Consequently, under (JD2), a microscopic fit on this one
explicit window at any existing triple excludes all other
triples in \(B_M\). The coarse fixed-circle winding supplies
existence, and the annular arm argument supplies the
microscopic fit at the designated tie once its hypotheses
are effective. This uniqueness step does not require the
finer arm fit to have a scale onset smaller than its target
window. A global chart slope and exterior confinement are additional
requirements for the near-one comparison.

### An effective existence test at the same coarse threshold

Under (JD2) every actual winner on the physical circle
\(\partial B_{\ell_0/2}\) has distance less than \(\ell_0/16\)
from its corresponding reference sector. Use three
disjoint closed transition intervals of angular half-width
\(\pi/12\) around the positive reference rays. At a point
of the circle outside these intervals the non-reference
labels are at distance at least
\((\ell_0/2)\sin(\pi/12)>\ell_0/16\) from their cells.
There is exactly one actual winner there. On a
transition interval the spectator cell is at angular
distance at least \(2\pi/3-\pi/12>\pi/2\), so its distance
to the point is \(\ell_0/2\). The spectator cannot win.

If there were no triple in the disk, define
\[
 V_i(x)=\frac{\tilde U_i(x)-\min_j\tilde U_j(x)}
              {\sum_j(\tilde U_j(x)-\min_k\tilde U_k(x))},
\]
using all three actual adjusted scores \(\tilde U_i\).
This gives a continuous map from the disk to the boundary
of the simplex in \(\mathbb R^3\). On a strict-label
interval, the image of the circle lies in the open
boundary arc \(V_i>V_j\) for all \(j\ne i\).
On a transition interval it avoids the spectator vertex.
To compute the winding, deform each strict-label interval
within its strict-label arc to the corresponding vertex.
This can be done relative to moving endpoints because the
arc is an interval. Within the complement of the spectator
vertex, move the endpoints of each adjoining transition
to these vertices, and deform its image path there to the
edge connecting them. The complement is also an interval,
so this extension of the homotopy exists. The resulting
circle goes around each edge once in cyclic order, of
degree \(1\) or \(-1\) depending on the order of the labels.
It therefore cannot extend to the disk, a contradiction.
This proves an actual triple \(p\). Equation (JD2) places it
in \(B_{\ell_0/8}\).

### Uniform normal control inside a fitted microscopic window

Let the reference pose in the microscopic window have apex \(v\).
Assume common error \(\tau\le10^{-10}\) in each adjusted score
and its gradient, as in the short-distance comparison.
Let \(y\in B_{S_0}(p)\) be an active \(i,j\) tie.
If the reference central cell of \(y\) has label \(i\) or \(j\),
(P5) bounds its distance to the pair's supporting line by
\(400\tau\). If its projection onto that line lies behind
the apex, the angle between \(y-v\) and the positive ray
belongs to \([\pi/2,2\pi/3]\), so
\(|y-v|\le800\tau\).
If the reference cell has the spectator label \(k\), both
reference contrasts against \(k\) are at most \(2\tau\)
in absolute value. At least one of the corresponding
supporting-line distances is \(\ge|y-v|/2\), so again
\(|y-v|\le800\tau\). Thus every such tie is within
\(800\tau\) of the positive reference \(i,j\) ray.

The reference pair gradient on the positive ray is an inward
normal of magnitude at least \(c_*>1/200\).
It is a normal by reflection, and its length bound follows
from the P5 difference quotient from inside the sector.
The bound at the apex follows either by continuity or the
exact gradient formula. The gradient perturbation in norm
at an actual tie is at most \(4\cdot800\tau+2\tau\) relative
to the closest point of the reference ray. The gradient
remains nonzero and the distance between the unit oriented
normals is therefore at most \(1{,}300{,}000\tau\), using
\(|a/|a|-b/|b||\le2|a-b|/|b|\).
This bound is uniform on the large fitted window and
does not depend on its radius. Its pose is free.

## Explicit stress comparison between two cuts

Use the physical midpoint density \(W(y)=\phi_a^{(2)}(x_0+ey)\)
and the symmetric pressure-corrected stress of
[(WS1)](THREE_CELL_NEAR_ONE.md#stress-and-its-force-density),
in noise coordinates centered at \(|x_0|\le M\).
Mollify with \(\zeta\) from the phase-density proof.
Set \(|\beta|=\|\beta\|_2\). For \(R\ge1\) such that
\(e(8R+1)(M+2)\le10^{-14}\), consider two straight cuts
pointing from the same label to the same other label.
Suppose the polygon formed by the cuts and the two
joining segments lies in \(B_{8R}\).
If the joins have total length at most \(32R\) and phase
depth at least \(d\ge2\), their oriented force fluxes satisfy
\[
 |F(\Gamma)-F(\Gamma')|
 \le 2000\left(eR+e|\beta|R^2+|\beta|R+R e^{-d^2/16}\right).
 \tag{JD4}
\]
Phase depth at least \(d\) means that the entire \(d\)-ball
about every point there carries that one label.

For the force source use the unweighted cut with one endpoint
in \(B_r\), denoted by \(\Xi_r\) in
[binary sliding](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md#priced-local-minimality-and-a-widened-cut-bound).
The estimate \(\Xi_r\le40r\) for \(r\ge1\) uses only (SL4)
and holds for the three-label configuration. In fact the
one-label fill has ordered weighted cut below \(16r\).
The price and quadratic-repair terms have sum below \(r\)
when \(er(M+2)\le10^{-14}\), as follows from the same bounds
as in the proof of (JD1). For pairs with first endpoint
in \(B_r\) and \(|z|\le r\), the midpoint ratio is at least
\(1/2\). The unweighted remaining tail is at most \(2r\).
This gives the claimed one-endpoint bound. The supremum
norms of the physical gradients of \(\phi_a^{(2)}\) and
\(\phi_1^{(2)}\) are less than 1. Thus (WS1) gives
\[
 \int_{B_r}|f_{\rm force}|
 \le40er+2\pi e|\beta|r^2
\]
before mollification, and \(r+1\) can be used after it.
At a point of phase depth \(d\), after mollification the
unpriced stress is bounded by the Gaussian integral of
\(2+|z|^2\) on \(|z|\ge d-1\).
This integral is \((4+(d-1)^2)\exp(-(d-1)^2/2)\),
which is at most \(4\exp(-d^2/16)\) for \(d\ge2\).
The pressure tensor adds at most \(2|\beta|\).
Apply Stokes to the polygon, with winding multiplicity
bounded by two if it is crossed. The source over \(B_{8R+1}\)
and the join integrals give (JD4).

There is also a local halfplane force calibration with
explicit constants. Suppose \(H\ge2\) and the labels
in \(B_{3H}\) differ by area \(m\) from a halfplane
whose interface goes through \(0\), with normal \(n\)
into label \(i\). For the cut from \(-Hn\) to \(Hn\),
\[
 \left|F([-Hn,Hn])-
       \phi_a^{(2)}(x_0)\sqrt{2/\pi}\,J^{\mathsf T}n\right|
 \le 40m+20eH^2+4H|\beta|+50H e^{-H^2/16}.
 \tag{JD5}
\]
To prove it, compare the kernel stresses with the same
midpoint weight for \(|z|\le H\). Their disagreement
indicators differ by at most the sum of the two label
mismatch indicators at the endpoints. Integrating the
mollifier along the cut gives a density on the plane
of supremum at most 4, since its supremum is below 2
and its support has diameter two. For every fixed \(z\)
and interpolation parameter all relevant points
are in \(B_{3H}\), so integration bounds these errors
by \(8m\) times the Gaussian stress multiplier
\(2+|z|^2\). Its expectation is 4.
For the model weight change from \(W\) to \(W(0)\),
the bound \(|W(y)-W(0)|\le e|y|\) makes the integrated
error at most
\[
 2He\int(2+|z|^2)(H+1+|z|/2)G(z)\,dz\le 16eH^2 .
\]
The two model comparisons can be combined by first
using the profile replacement only up to \(|z|\le H\),
with discarded difference at most
\(8H\exp(-H^2/4)\). The last inequality for the weight
change holds on that truncated range, and also with
the whole Gaussian as displayed.
The pressure integral is at most \(4H|\beta|\).
Finally, the infinite straight calibration is (WS5),
with constant weight \(\phi_a^{(2)}(x_0)\) by linearity.
Mollification preserves the infinite normal flux.
Its tail past \(\pm Hn\) is at most
\(64H^{-1}\exp(-H^2/16)\) by the same phase-depth estimate
outside the flat interface.
The last two Gaussian tails sum to no more than the
stated \(50H\exp(-H^2/16)\).


## Relative force comparison at bounded physical centers

The absolute flux constants in (JD4) and (JD5) can be divided
by the local midpoint density, even when that density is very
small. Use the same binary or triple geometry hypotheses and
ordinary stationary maximizer as in those estimates. Refer
all terms to a physical center \(x_0\in B_M\) and to its
weight \(w_0=\phi_a^{(2)}(x_0)>0\).
For (JD4) suppose \(e(M+2)(8R+1)\le10^{-14}\), \(R\ge1\),
and for (JD5) suppose \(e(M+2)(4H+2)\le10^{-14}\), \(H\ge2\).
Use the same SL4 coarse distance and \(e(M+2)\le10^{-33}\)
assumptions as in the original estimates.

For the force comparison of two straight cuts in (JD4) with
joining depth \(d\ge2\), one has
\[
  \frac{|F(\Gamma)-F(\Gamma')|}{w_0}
  \le 10^6\left[
        (M+1)(eR+e|\beta|R^2)+|\beta|R+
                          R e^{-d^2/16}\right] .           \tag{RF1}
\]
For the force calibration of a centered halfplane in (JD5)
with mismatch \(m\) in \(B_{3H}\), one has
\[
 \left| \frac{F([-Hn,Hn])}{w_0}
               -\sqrt{2/\pi}\,J^{\mathsf T}n \right|
 \le100m+100e(M+1)H^2+8H|\beta|+
                               1000H e^{-H^2/16}.           \tag{RF2}
\]
Here \(|\beta|\) is the Euclidean norm of the score prices,
and forces use the mollified stress in (JD4) and (JD5).

### Normalized kernel and cut estimates

Use the noise coordinates and notation of (WS1). On
\(B_{8R+1}\) in (RF1), or on \(B_{3H}\) in (RF2), let
\(r=|z|\). The explicit radial midpoint density gives
\[
 \frac{W(x+z/2)}{w_0}\le2e^{r/10},\qquad
 \frac{|\nabla W(x+z/2)|}{w_0}
              \le4e(M+1)(1+r)e^{r/10}.
\]
The same bounds hold for any midpoint \(x+c z\) with
\(|c|\le1/2\) in the stress. Indeed the log weight ratio is
\(-[2e\,x_0\cdot u+e^2|u|^2]/(2a^2)\) at \(u=x+cz\),
and the gradient introduces \(e|x_0+eu|/a^2\).
For the volume density in this spatial ball, explicitly
\(\gamma(x)/w_0\le2\) and \(|\nabla\gamma(x)|/w_0\le3e(M+1)\).
For the first bound the additional exponent at \(x=0\) is
\((a^{-2}-1)|x_0|^2/2\), which is at most \(e^2 M^2\)
and is negligible under the same smallness assumptions.

The Gaussian of standard deviation two, \(G_2\), bounds
\((1+r)e^{r/10}G(z)\) up to the factor 16. For this, use
\(r/10\le r^2/8+1/50\) and
\(\sup_{r\ge0}(1+r)e^{-r^2/4}<2\).
Apply (SL5) with the radius \(t\) of each source ball inside
\(B_{8R+1}\). Its proof uses (SL4), the one-label fill,
and a rotation chain and does not require the binary
hypothesis that is used only later in the collar theorem.
Together with the above derivative bounds this gives
\[
 \int_{B_t}\frac{|f^0+2b\nabla\gamma|}{w_0}
 \le 21760 e(M+1)t+6\pi e(M+1)|\beta|t^2 ,
 \qquad 1\le t\le8R+1 .
\]
The widening radius in (SL5) is available because
\(e(M+2)(8R+1)\le10^{-14}\) gives the needed SL4 conditions
even at \(2t\).

At a point of phase depth \(d\ge2\), the mollified pressure-free
stress involves only \(|z|\ge d-1\).
For any lower cutoff \(u\ge1\), direct polar integration gives
\[
 \int_{|z|\ge u} 2(2+|z|^2)e^{|z|/10}G(z)\,dz
       \le 16(1+u^2)e^{-3u^2/8}
       \le 128e^{-u^2/4}.
\]
In fact use \(r/10\le r^2/8+1/50\), then integrate
the \(2+r^2\) moments. The last inequality uses
\(\sup_{v\ge0}(1+v)e^{-v/8}<8\).
Since \(d-1\ge d/2\), the normalized mollified stress
norm is bounded by \(128e^{-d^2/16}+4|\beta|\),
including the pressure term. Apply Stokes on the joining
polygon, allowing multiplicity two, use \(t=8R+1\)
for the source of the mollified stress, and use total join
length \(32R\). This proves (RF1).

### Halfplane calibration in the normalized stress

For \(|z|\le H\), the integration points in the mollified cut
calibration lie in \(B_{3H}\). The Gaussian midpoint ratio is
then at most two and differs from one by at most
\(4e(M+1)(H+1+|z|)\). The profile change from the actual
configuration to the exact halfplane, with the same weights,
has contribution at most \(64m\) in normalized units.
As in (JD5), integration of the mollifier along the cut is
a density bounded by 4, and the two changed endpoints give
\(8m\) before the stress multiplier. Its weighted Gaussian
moment is at most \(2\mathbb E(2+|Z|^2)=8\).
For the replacement of the actual midpoint ratio by one
on the halfplane, integrate its bound against the cut length
\(2H\) and the multiplier \(2+|z|^2\). Since
\[
 \mathbb E(2+|Z|^2)=4,\qquad
 \mathbb E\big[|Z|(2+|Z|^2)\big]<8 ,
\]
this is at most \(80e(M+1)H^2\) when \(H\ge2\).
The discarded \(|z|>H\) tails of both cut profiles cost
at most \(512H e^{-H^2/4}\), by the polar integral above.
The pressure costs at most \(8H|\beta|\).
The halfplane infinite-cut calibration is (WS5), with
unit weight after normalization.
The remaining truncation error from this infinite cut
is at most \(2048H^{-1}e^{-H^2/16}\): integrate the same
pure-depth bound beyond the two endpoints, since their
phase depth in the straight halfplane is their distance
from its line. Since \(H\ge2\), the last two tail costs
sum to less than \(1000H e^{-H^2/16}\). This proves (RF2).

Both inequalities concern the physical fluxes before division,
with a common local density singled out on their right sides.
When two short bounded physical chains are joined, their
reference weights can be compared explicitly rather than
losing a fixed lower bound for all densities in \(B_M\).
For example, centers at physical distance \(r_*\) have
\(W\)-ratio bounded by
\(\exp((2M+r_*)r_*/(2a^2))\).

### Deep joins without comparing model angles

Let \(0<\alpha\le1/100\), and use noise coordinates at a bounded
center. Suppose the area mismatch from a constant, affine binary
or tripod model \(Y\) on \(B_{16s}\) is at most \(\xi s^2\), with
\(\xi<c_{\rm den}\alpha^2\), \(\alpha s\ge4\), and
\(e\alpha s(M+2)\le10^{-14}\), with \(M\) covering all test centers.
Then within \(B_{8s}\) the actual and model label sets are within
distance \(\alpha s\) in each direction, label by label.
For an actual winner too far from its model cell, (JD1) at radius
\(\alpha s\) contradicts the mismatch bound. For a model cell point
too far from its actual winner set, intersect its \(\alpha s\)-ball
with the model cell. The ball contains a translate of that cell's
tangent sector at the center, of area at least
\(\pi(\alpha s)^2/3\), because the model cell is a translate of a
convex sector, halfplane or full plane. This again contradicts
the mismatch bound.

Two such fits allow explicit pure joins between cuts. Let the
cut endpoints be in their own modeled phases of depth at least
\(d\). Write \(\epsilon_i=\alpha_i s_i\) for the local
winner-set errors of the two models.
Assume the endpoints, joins and their \(d\)-neighborhoods lie
in the first \(B_{8s_1}\) window, and the second cut's endpoint
neighborhoods also lie in its own \(B_{8s_2}\) window.
An endpoint of the second cut is of actual phase depth at least
\(d-\epsilon_2\), since every point of another actual phase is
within \(\epsilon_2\) of its own model. It therefore has phase
depth at least \(d-\epsilon_1-\epsilon_2\) in the first
model by the reverse inclusion for that model. Both corresponding
endpoints thus lie at that depth in one convex reference cell.
The cells are intersections of at most two halfplanes,
and a lower bound on their signed linear forms is preserved along
a segment. This proves that the joining segment lies at actual
phase depth at least \(d-2\epsilon_1-\epsilon_2\).
A positive lower bound can now be inserted directly into (JD4).

For example, at a triple center the three modeled phases
must come within \(\alpha s\) of the center. Thus the model
is a tripod with apex within \(2\alpha s\).
A canonical cut across one of its rays at distance \(s\)
from that apex and half-length \(s/10\) has depth \(s/10\)
at both endpoints. For neighboring centered scales
\(s\le s'\le2s\) and a common \(\alpha\le1/100\), the
corresponding endpoints and joins with their \(s/10\)
neighborhoods lie in the two comparison balls.
The joins have actual depth at least
\(s/10-(2s+s')\alpha\ge s/20\).
Their total length is at most \(12s\), and (JD4) applies
with \(R=s\) under its physical smallness condition.
This estimate uses phase depth alone.

For a second illustration, suppose \(x\) is an actual pair tie
at distance \(s\) from a triple \(p\) and use a tripod fit centered
at \(p\) at scale \(s\), with \(\alpha\le10^{-5}\).
Relative to its apex \(q\), the tie \(x\) is within \(\alpha s\)
of both model sectors for its pair. The two sector inequalities
give \(|n\cdot(x-q)|\le\alpha s\) and
\(\tau\cdot(x-q)\ge-2\alpha s/\sqrt3\).
Since \(|x-q|\ge(1-2\alpha)s\), it follows that
\(\tau\cdot(x-q)>.9s\).
The model spectator is across \(\tau\cdot(y-q)=0\), so the true
spectator is absent on \(B_{s/16}(x)\) by the winner-set error.

When a fit at scale \(t=s/1024\) about \(x\) is available under
the preceding error bound, its model has exactly the two incident
labels in \(B_{4t}(x)\). Both occur because \(x\) is a tie.
A spectator point there would give an actual spectator within
distance \(\alpha t\), contrary to the larger binary window.
Hence the model is binary halfplane geometry there.
The normal cut through its wall foot from \(x\), of half-length
\(t/10\), has endpoint depths \(t/10\) in its own model.
Join it to the canonical \(p\)-tripod cut at radius \(s\),
with corresponding endpoint labels.
The join lemma applies with the \(p\)-tripod as first model.
It gives actual depth at least
\(s/10240-(2s+t)\alpha>s/20000\).
The joins have total length below \(12s\).
This gives a direct comparison (JD4) from the last local binary
cut to the central canonical cut.

## Exact bounded graphs from an oriented normal bound

The following continuation step uses only the score equations and the
orientation of the active pair gradients.
Let \(R\ge1\), suppose \(p\) is the unique triple tie in \(B_{8R}\),
and let \(0<d\le1/100\), \(|p|\le1/100\).
Assume every winner point in \(B_{8R}\) is within distance \(d\)
of its own closed reference sector. Assume also every active pair
contrast has a nonzero gradient whose unit direction is within
\(\theta\le1/100\) of the oriented reference pair normal.
For each reference ray \(\tau\), use coordinates
\(x=p+s\tau+tn\) with \(n\) the corresponding normal into the
first incident label. Then the active interface in \(B_{13R/2}\)
is exactly the restriction of one outgoing graph for each pair.
Each graph extends through \(0\le s\le7R\), has \(g(0)=0\), and
\[
  \operatorname{Lip}(g)\le2\theta,\qquad
  |g(s)|\le \min(2\theta s,d+|p|).
  \tag{JD6}
\]

In the original reference coordinates the two incident sectors
are the intersections of the halfspaces with inward linear forms
\(n\), \(\sqrt3\,\tau/2+n/2\) and
\(-n\), \(\sqrt3\,\tau/2-n/2\), respectively.
At an actual active pair tie all four forms are at least \(-d\).
In particular \(|n\cdot x|\le d\) and
\(\tau\cdot x\ge-2d/\sqrt3\).
Hence every such tie in \(B_{8R}\) has translated normal coordinate
in \([-d-|p|,d+|p|]\).

At \(p\), the implicit function theorem supplies a local graph of the
pair equality. The derivative in the outward tangent direction
of the gap between the first label and the spectator is positive
along this graph at \(p\). Indeed, its reference direction has
dot product \(\sqrt3/2\) with \(\tau\), its actual unit direction
is within \(\theta\), and the graph's normal derivative has
magnitude at most \(2\theta\). Thus precisely the positive branch
is active near the triple. At any regular active tie, implicit
differentiation bounds \(|g'|\) by
\(\theta/(1-\theta^2/2)\le2\theta\).
Continue the outgoing branch in increasing \(s\) while it is active.
A finite endpoint with \(s<7R\) remains inside \(B_{8R}\), by the
normal-coordinate bound. The Lipschitz bound supplies a limit there.
This point is still active by continuity. It has a strict spectator
gap since there is no second triple, and its normal derivative is
strictly positive. The implicit graph therefore continues.
This proves outgoing existence all the way to \(s=7R\).

On the single far normal segment \(s=7R\),
\(|t|\le4(d+|p|)\), the spectator cannot win.
Its entire reference sector lies in \(\{\tau\cdot x\le0\}\).
At the two endpoints, exactly the two appropriate incident labels
win, respectively, since the other incident sector is at distance
greater than \(d\). Every zero of the pair contrast on the segment
is active and has strictly positive derivative in direction \(n\).
The contrast has exactly one such zero, since two upward crossings
would require a zero between them without a positive crossing.

Now start at any other active tie of this pair in \(B_{13R/2}\)
and continue its graph forward in \(s\).
The only possible endpoint before \(s=7R\) is the triple at \(s=0\).
An approaching branch there from negative \(s\) is ruled out by the
local sign of the spectator gap just proved.
The positive continuation therefore reaches the unique far zero.
Uniqueness for the implicit graph near every point of the two branches
then identifies them back to the original point.
The derivative and coordinate bounds give (JD6).

In the translated frame, each of the three graphs stays inside the
cone \(|t|\le2\theta s\) about its respective outward ray.
These cones are disjoint for positive \(s\).
On normal segments inside a cone of aperture \(1/16\), away from \(p\)
and intersecting its one graph, no other pair tie occurs.
The labels on the two sides are exactly the incident labels,
by the crossing derivative and continuity.
In a connecting open phase region the winner remains constant, since a
change of winner would require an active tie.
On each radial segment from \(p\) outside these tubes, the labels
also agree with the corresponding translated reference sector.
Indeed, that segment avoids all active ties. At radius \(3R\) from
\(p\), the normal depth in the reference sector translated by \(p\)
is at least \(3R/\sqrt{257}>d+|p|\).
Thus only the desired label can win there by the one-sided
coarse inclusion for the original reference sectors.
The normal segments for \(0<s\le6R\) in the aperture-\(1/16\)
tubes stay within \(B_{13R/2}\).
This gives the signed-strip description in these bounded charts. Quantifying the simultaneous oriented normal
hypothesis for actual maximizers is a separate step.
