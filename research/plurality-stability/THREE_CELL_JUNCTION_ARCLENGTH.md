# Junctions forced by the length of the incident interfaces

Let \(A\) be any balanced planar three-cell Gaussian noise stability
maximizer at \(.899\le r<1\). Work with the actual jump graph.
Each open edge separates a fixed pair of labels, its **tag**.
A genuine junction belongs to the closures of all three strict
winner sets. Write
\[
 h=\sqrt{1-r^2},\qquad b=h/\sqrt r,\qquad
 a_* = 2r\phi(0)/h,\qquad U_i=T_r1_{A_i}.
\]
Here \(\phi,\Phi\) are the standard normal density and distribution
function. Distances are physical unless we explicitly divide by \(b\).

**Junction alternative.** Let \(Z\) be any nonempty collection of
genuine junctions in the closed disk \(\overline B_{.1}(0)\),
of diameter at most \(b/1000\). Suppose every edge from \(Z\)
to a junction outside \(Z\) has length at least \(25b\). Then
\(Z\) consists of one trivalent junction \(p\), and
\[
 \min_{|v|=1}\max_{i,j}
       |\partial_v(U_i-U_j)(p)|>.068\,a_* .                  \tag{JA1}
\]
In particular the least singular value of the three-row score
Jacobian is greater than \(.068\,a_*/\sqrt2\). There is no
restriction on edges internal to \(Z\), or on the locations,
directions or turning of the long arms. No value tie, correlation
derivative or incoming chart is assumed.

For example, a two-junction lens with both vertices in this
disk and with end separation at most \(b/1000\) forces a
further junction along an outgoing edge of length less than
\(25b\). The conclusion includes a lens whose sides wind far
from its endpoints. A lone central rank-one junction also
forces a further junction within that arclength. The result
leaves open networks with successive short connections.

The argument measures how much the normal score derivative
falls short of its largest Gaussian value. At a junction
the third label forces a shortfall even on a single tag.
Differentiation along an arc bounds how fast the shortfall
can disappear. A test of stability on two arms bounds how
much shortfall they can afford. Closing the arclength
coordinate into a circle gives a separate test for arms
that return to the same cluster.

## How fast the gradient can recover

On a regular tag \(ij\) let
\[
 g=U_i-U_j,\qquad A_{ij}=|\nabla g|/a_*,\qquad
 Q(x)=\Phi^{-1}((1+x)/2)\quad(0\le x<1).
\]
In the sequel \(\alpha\) denotes \(A_{ij}\) along an edge,
parametrized by arclength divided by \(b\). At every point
\(A_{ij}<1\) since the third label has positive conditional
mass. On the regular pieces the gradient is nonzero and the
pair score is constant by stationarity. Then
\[
       |(Q(\alpha))'|\le\sqrt r,\qquad
       1-\alpha(s)\ \ge\ 2\bar\Phi(Q(\alpha(0))+s)
                  \quad (s\ge0),\qquad \bar\Phi=1-\Phi .       \tag{JA2}
\]
This holds up to each finite endpoint by continuity.

Indeed take \(n=\nabla g/|\nabla g|\) and the unit tangent
\(\tau\) at the point. In the conditional Gaussian source
\(rx+hX\) put \(F=(1_{A_i}-1_{A_j})(rx+hX)\) and
\(Y=\operatorname{sign}(X_n)F\). Tilt the law of \(X\) by
\(|X_n|/(2\phi(0))\) and denote expectation by \(E_*\).
Then \(|Y|\le1\), \(E_*Y=\alpha\) and
\[
 \alpha'=\frac{b}{a_*}D^2g[\tau,n]=\sqrt r\,E_*[X_\tau Y].
\]
The tangent coordinate stays standard normal under this tilt.
At fixed \(E_*Y\) the upper extreme is attained by taking
\(Y=1\) above the appropriate threshold of \(X_\tau\) and
\(-1\) below. Subtract the threshold times the fixed mean
to see this pointwise. Reflection gives the lower extreme.
Thus \(|\alpha'|\le2\sqrt r\,\phi(Q(\alpha))\), proving (JA2).
Also \(x\mapsto 2\bar\Phi(Q(x)+s)\) is decreasing and convex
for \(s\ge0\), since its derivative is
\(-\exp(-sQ(x)-s^2/2)\).

### The initial cost at a junction

At a point in the closure of the strict winners of label \(i\),
\[
 U_i\ge \tfrac13-(N(T)-F_r(1/3))+2(1-r)/9
     > \tfrac13-.19\arccos r+2(1-r)/9 .                      \tag{JA3}
\]
Here \(N(T)\) is simplex disagreement and \(F_r\) is the
two-label halfspace disagreement as in
[ILC2–ILC3](THREE_CELL_INTERNAL_CUT.md#use-the-two-binary-endpoints-to-price-finite-changes).
Apply ILC2 to shrinking balls in the strict winning set,
drop the absolute imbalance, divide by mass and use continuity.
The probability of a transition within a shrinking ball is
little-oh of its mass by local boundedness of the joint density
at fixed \(r\). Maximality gives \(N(A)\le N(T)\). The second
bound follows by \(N(T)\le3\arccos(r)/(2\pi)\) and the halfspace
integrand lower bound \(\exp(-.431^2/(1+r))/\pi\).
The last expression in (JA3) increases in \(r\) on this range.

For the third label \(k\),
\[
 A_{ij}\le 1-\pi U_k^2/4 .                                    \tag{JA4}
\]
Indeed the missing contribution to \(E[X_nF]\) is at least
\(E[|X_n|1_{\{rx+hX\in A_k\}}]\). At mass \(p=U_k\) this is
at least \(\int_0^p Q(t)dt\), by taking the smallest absolute
normal coordinates. Now \(Q(t)\ge t/(2\phi(0))\). Divide
by \(2\phi(0)\). At a genuine junction (JA3) holds for each
label, so every normalized pair gradient is below \(.944\).

## Two arms from the same small region

Take two disjoint open regular arc pieces of lengths \(25b\)
starting at genuine junctions \(p_-,p_+\) in \(\overline B_{.1}\)
with \(|p_--p_+|\le b/1000\). The starts may coincide. We prove
\[
 \boxed{\quad\text{The tags differ and }\quad
              \alpha_-(0)+\alpha_+(0)>1.08 .\quad}            \tag{JA5}
\]
The key normalization keeps the radial weight even when an
arm leaves the central disk.

Use scaled arclength \(s\) and positions \(x(s)\) in physical
coordinates. Put
\[
 \beta=\frac{1-r}{2(1+r)},\qquad w(x)=\sqrt r\,e^{\beta|x|^2}.
\]
By [extra-coordinate stability FM2](THREE_CELL_PROJECTED_INTERFACE_MULTIPLICITY.md#projected-speed-and-the-extra-coordinate-quadratic-form),
for any test \(v\) on the selected arcs,
\[
 \int w(x(s))\alpha(s)v(s)^2ds\ \ge\
 \iint \tfrac12(d_s\cdot d_t)\,
       \phi(|x(s)-x(t)|/b)v(s)v(t)\,dsdt .                    \tag{JA6}
\]
Here \(d_s\) is the oriented label difference. Use physical
speed \(e^{|x|^2/[2(1+r)]}v(s)\) and \(d\mathcal H^1=b\,ds\)
in FM2. The bounded tests used below are supported on finite
arcs and can be approximated away from their endpoints. Orient
the tags with positive dot product.

Use opposite half-intervals on \([-L,L]\), \(L=25\), with
their origins at the two starts. Take \(0\le v\le1\).
Every same-side chord is at most \(b|s-t|\), and an opposite-side
chord is at most \(b(|s-t|+\epsilon)\), \(\epsilon=.001\).
The loss from the latter displacement relative to the line
kernel \(\phi(s-t)\) is at most
\[
 2\int_0^\infty z(\phi(z)-\phi(z+\epsilon))\,dz\le\epsilon ,
\]
by integrating the derivative in the shift. Different tags
cost in addition at most \(\int_0^\infty z\phi(z)\,dz=\phi(0)\).

### Matching the radial weight

Let \(K\) be convolution with \(\phi\) on the line. Define
\[
 c=(1-r)/r,\qquad f(s)=e^{-cs^2/2},\qquad
 w_0(s)=\sqrt r\,e^{\beta b^2s^2}.
\]
Completing the square gives the exact equation \(Kf=w_0f\).
For \(v=fg\) the line cost is
\[
 \int w_0v^2-\langle v,Kv\rangle
  =\tfrac12\iint \phi(s-t)f(s)f(t)(g(s)-g(t))^2dsdt .         \tag{JA7}
\]
Use \(g=1_{[-L,L]}\) for \(r\le.985\). The right side
is at most \(\int_{|s|>L} w_0 f^2 ds\), bounded by
\(e^{-dL^2}/(dL)\) with \(d=c-\beta b^2=b^2/2\).
Use \(g=(1-|s|/L)_+\) for \(r\ge.985\). Dropping both
\(f\) factors gives the bound \(\|g'\|_2^2/2=1/L\) by the
fundamental theorem of calculus and the unit second moment.

For either test, \(|x(s)|\le m+b|s|\), \(m=.1\), so the
upward correction from \(w_0\) to \(w\) is bounded by
\[
 \int_{\mathbb R}
    (\sqrt r\,e^{\beta(m+b|s|)^2}-w_0(s)) f(s)^2 ds
 =\frac{\sqrt{2\pi r}}b
   [2e^{\beta B}\Phi(2\beta m)-1],\qquad B=m^2(1+2\beta).
\]
Use \(e^{\beta B}-1\le\beta B e^{\beta B}\) and
\(\Phi(x)\le1/2+x\phi(0)\) for \(x\ge0\).
An upper bound, decreasing in \(r\), is
\[
 \frac{\sqrt{2\pi(1-r)}}{2(1+r)^{3/2}}
           e^{\beta B}(B+4m\phi(0)).
\]

### The signs in the comparison

If the average starting gradient is at most \(x\), then by
(JA2), convexity and \(w\ge\sqrt r\) the left-side saving
\(\int w(1-\alpha)v^2\) is at least
\[
 4\sqrt r\int_0^3 \bar\Phi(q+s)e^{-cs^2}(1-s/L)^2ds ,
                  \qquad q\ge Q(x).
\]
For equal tags use the mass floor and (JA4) to obtain the
column \(q\). For different tags assume \(x\le.54\) and use
\(q=.74\) instead. The last two columns are lower bounds.

| \(r\) | Mass floor | \(q\) | Shift cost at most | Line cost at most | Same tag | Different tags |
|---|---:|---:|---:|---:|---:|---:|
| \([.899,.985]\) | .269 | 1.91 | .026 | .0003 | .038 | .46 |
| \([.985,1)\) | .303 | 1.80 | .0095 | .04 | .053 | .46 |

In both rows the saving exceeds the sum of the two costs,
\(\epsilon\), and for different tags \(\phi(0)\). This
contradicts (JA6), proving (JA5). The integrand in the saving
decreases in \(s\) and increases in \(r\) at fixed \(q\).
The directed checks use right rectangles at the lower rate.

## Edges that return to the cluster

Let a regular edge have both endpoints in \(\overline B_{.1}\)
at distance at most \(\epsilon b\), including the possibility of
a return to its starting junction. Write \(\ell\) for its length
divided by \(b\). We claim
\[
                        \ell\le40\,|p_+-p_-|/b .               \tag{JA8}
\]
In particular self-loops based at such a junction are impossible.

**Long edge, \(\ell\ge7\).** Parametrize by
\([-\ell/2,\ell/2]\) with the two origins at the two endpoints
and with the outer ends of the interval identified at the
midpoint of the edge. On this circle take \(v(s)=f(s)\)
on the indicated interval, extended periodically. For the
periodized Gaussian, the convolution with \(v\) at \(s\)
is at least \(Kf(s)\), because the periodic extension
dominates \(f\) on the line. Keeping only the nearest
representative of each difference costs at most
\(2\ell\bar\Phi(\ell/2)<.0033\) in the quadratic form, since
\(v\le1\). This bound decreases for \(\ell\ge7\) by the
normal tail inequality. The shorter route around the circle
bounds the chord in units of \(b\), except for the jump of
size at most \(\epsilon\) when the route passes through
zero. This costs at most \(\epsilon\) by the same opposite-side
integral as in (JA6). Thus the right side of (JA6) is at
least \(\int w_0 v^2-.0033-\epsilon\) on this interval.
The shift correction is at most \(.026\), and the gradient
saving on the first three units at each endpoint is greater
than \(.038\) by the same-tag comparison. This is impossible.

**Intermediate edge, \(3.21\le\ell<7\).** Close the edge
by the straight chord to make a periodic unit-speed curve
in scaled coordinates of length \(P\in[\ell,\ell+\epsilon]\).
The [mean chord comparison in KC6–KC7](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md#binary-loops-at-arbitrary-length-inside-a-fixed-physical-disk)
gives
\[
 \iint\phi(|X(s)-X(t)|)\,dsdt
   \ \ge\ P\sqrt{2\pi z}e^{-z}I_0(z)>P,\qquad
                  z=P^2/(4\pi^2)>.26 ,
\]
where \(X\) is the scaled closed curve. The periodic Fourier
proof applies to Lipschitz curves of unit speed almost everywhere,
even with corners and intersections. It uses the squared
chord inequality of [Exner, Harrell and Loss, Section 2](https://arxiv.org/pdf/math-ph/0508060).
Deleting the closing segment costs at most \(2\epsilon P\phi(0)\).

The average of \(w\) on the edge is at most one. Indeed
measure \(s\) from the nearer endpoint. On \(0\le s\le\ell/2\)
the average of \((.1+bs)^2\) is below \(1.22\), using
\(b<.463\) and \(\ell/2\le3.5\). On this range
\(e^{\beta(.1+bs)^2}<1.09\), so the average of this
exponential is at most \(1+1.09\cdot1.22\beta<e^{2\beta}\).
Use \(\sqrt r\,e^{2\beta}\le1\), by
\(-\log r\ge2(1-r)/(1+r)\).
With \(v=1\), even just the first unit at each end saves
more than \(.03>2\epsilon P\phi(0)\) by the first row
of the table with the integral stopped at one. This again
contradicts (JA6).

**Short edge, \(0<\ell<3.21\).** Its points have norm less
than \(.1+3.21b/2<\sqrt2\). The closed curve formed by the
edge and its chord lies in a disk of radius at most
\((\ell+\epsilon)b/4\) by the enclosing-disk argument in KC6.
The [one-tag total curvature bound KC1](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md#exact-stability-bound-and-curvature-lower-bound)
on the edge, with \(r e^{2\beta}\le1\), gives
\[
 \mathcal K\le4\pi\phi(1)e^{(\ell+\epsilon)^2/16}<5.80 .
\]
If \(\ell\ge.5\), on the first \(.1\) at either end (JA6)
gives
\[
   \int_0^{.1}\frac{ds}{\alpha(s)}
                       \le e^{.005}/\phi(0).
\]
Use \(v=1/\alpha\) on that piece, \(w\le1\) and the chord
bound. Truncation is also valid. By (JA2) we have
\(\alpha(s)\le\alpha(0)+.8s\). Thus each endpoint has
\(\alpha(0)>.01\), since \((\log 9)/.8>e^{.005}/\phi(0)\).

The Hessian bound \(4r^2\phi(1)/h^2\) in KC1 gives a
Lipschitz constant below \(1.214\) for the normalized
gradient \(\nabla g/a_*\) in units of \(b\). Hence the
angle between endpoint normals is less than \(.13\), by
\(2\sin(.13/2)>.001214/.01\). The continuous oriented
tangent is the same quarter turn of the normalized gradient
direction all along the edge. A tangent-angle lift therefore
has endpoint difference below \(.13\) in absolute value,
since \(\mathcal K<5.80<2\pi-.13\). Its range is bounded
by \((\mathcal K+.13)/2<3\), by traversing both extreme
values. Projecting on the middle direction now gives
\(|p_+-p_-|/b\ge\ell\cos(1.5)>\epsilon\), a contradiction.

For \(\ell<.5\) the same total curvature bound gives
\(\mathcal K<3.09\). The tangent-angle range is at most
this large. Projection gives
\(|p_+-p_-|/b\ge\ell\cos(1.545)>\ell/40\), proving (JA8).

## Counting the outgoing arms

By [regularity and the classification of genuine junctions after G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions),
the vertices are locally finite. A trivalent vertex contributes
one incidence of each tag. A four-valent vertex contributes
two incidences of each of two tags. There are no interior
dead ends, and an edge going to infinity has infinite length.
These facts concern the actual jump graph even with disconnected
winners. See [the local graph argument](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#the-local-graph-and-its-three-faces).

Count only the outgoing edges with one end in \(Z\), including
infinite edges. Each has an initial \(25b\) by assumption.
Distinct ones have disjoint interiors. By (JA5) there is
at most one per tag. Since every internal edge removes
two incidences of the same tag, all three outgoing counts
have the same parity. Hence they are either all zero or
all one.

**No exits.** By (JA8) an entire nontrivial compact graph
component then lies in \(B_{.041b}(p)\) for some \(p\in Z\).
Indeed each point is within \(.02b\) along an internal edge
of one endpoint, and the endpoints are within \(.001b\)
of \(p\). Enclose this component by the outer boundary of
a small regular neighborhood in \(B_{.05b}(p)\), disjoint
from the rest of the jump graph. The compact graph is finite
and has positive separation from the other components by
local finiteness. The contour has a single label \(j\) in
a neighborhood up to null sets, as in the
[compact component fill](THREE_CELL_COMPACT_EXTRA_INTERFACE_DELETION.md).
In particular it lies in the closure of the strict \(j\)
winners. A strict win of another label near a jump inside
the contour therefore belongs to a bounded component \(S\)
of the complement of that closure inside the contour.

Here is the quantitative obstruction for this small component.
The [divergence argument IC6](THREE_CELL_ISOLATED_SUBCLUSTERS.md#minimum-diameter-in-a-central-disk)
with Lebesgue measure gives
\(\int_{\partial^*S} a\,d\mathcal H^1\le4r^2|S|/(\exp(1)h^2)\).
Indeed sum the Laplacians of \(U_i-U_j\) on the portions of
\(S\) of label \(i\ne j\). The exterior flux is minus the
gradient magnitude \(a\), and the internal fluxes also sum
to nonpositive terms. There is no density derivative.
In (JA6) take \(v=1\) on the exterior boundary, orienting
towards \(j\). In physical units this gives
\[
 e^{2\beta}\int_{\partial^*S}a\,d\mathcal H^1
 \ \ge\ \frac{3e^{-.1^2/2}}{4\pi b^2}\operatorname{Per}(S)^2 .
                                                               \tag{JA9}
\]
Here \(|x|<\sqrt2\), the boundary diameter is at most \(.1b\),
and the mean unnormalized incidence dot product is at least
\(3/2\), as in IC7. The planar isoperimetric inequality
would give \(3e^{-.1^2/2}\le4r e^{2\beta}/\exp(1)\le4/\exp(1)\),
which is false.

**Three exits.** Suppose \(p,q\in Z\) are distinct. Along
the unit direction joining them each normalized pair derivative
at \(p\) has absolute value below \(.001214/2\), by the
Hessian bound and equality of the adjusted scores at both
points. Order the three normalized label gradients at \(p\)
by their projections on the perpendicular direction. The
norms of the two consecutive differences sum to at most
\[
                  1+.001214.                                 \tag{JA10}
\]
Indeed the perpendicular gaps telescope to at most one,
and the two other projections cost at most \(.001214\).
Moving these gradients to the starts of the two corresponding
outgoing arms costs at most another \(2\cdot.001214\)
in their sum. This contradicts (JA5).

Thus \(Z\) is a singleton. Its vertex is trivalent by parity.
If any unit direction had all normalized pair derivatives
at most \(.068\) in magnitude, the same ordering would bound
the sum by \(.944+2\cdot.068=1.08\), using (JA4).
This too contradicts (JA5) and proves (JA1).

## Scope and replay

The alternative costs only a condition on outgoing edge lengths.
It gives no automatic lower bound on those lengths for arbitrary
maximizers. A hypothetical close pair must send an edge to
a third vertex within the length budget, even if its own
connecting edges are unrestricted. For a finite connected
component of the graph obtained by keeping only edges shorter
than \(25b\), if it has several vertices in total and lies
in \(\overline B_{.1}\), its vertex diameter must exceed
\(b/1000\). Components of greater diameter, components extending
outside the disk and short chains with many vertices still
require an argument. Neither global connectedness nor optimality
on a new correlation interval follows from this test alone.

Run the [scalar checker](check_three_cell_junction_arclength.py)
from the repository root with
`.venv/bin/python -B research/plurality-stability/check_three_cell_junction_arclength.py`.
It checks the Gaussian tail bounds, the table and the numerical
margins in the analytic proof using Arb. It does not check the
interface calculus or graph arguments.
