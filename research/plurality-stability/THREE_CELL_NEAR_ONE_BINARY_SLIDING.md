# Quantitative binary collars by localized translations

A large two-label window of an actual Gaussian maximizer
gives a microscopic graph near each interior pair tie.
The proof bounds the interaction of opposite changes
under the same localized translation. At a tie, the
existing lower bound on the pair gradient converts that
interaction into a bound on the variation of the oriented
interface normals. No graph on the larger window is needed.

## A binary collar theorem

Let \(A\) be an actual balanced planar Gaussian maximizer
at \(\rho=1-e^2/2\), with Gaussian label mismatch at most
\(10^{-8}\) from a centered simplex. Use noise coordinates at
\(x_0\in B_M\), put \(\delta=e(2+M)\), and let \(g=9\cdot10^{-10}\).
Assume
\[
 R\ge2,\ L\ge2,\qquad
 \delta\le10^{-33},\qquad 2\delta R\le10^{-12},
 \qquad L+1\le R/2 .
 \tag{SL1}
\]
Suppose at most two labels \(i,j\) occur almost everywhere
in \(B_{2R}\) in these coordinates. For any zero \(y\) of
the actual adjusted pair score there, let \(n_y\) be its
unit gradient with sign into label \(i\). For all such zeros
\(y,z\in B_{L-1}\),
\[
 \begin{split}
 \mathcal P_L
 &=\pi\exp(2L^2)\left[\frac{4\cdot10^7}{R}
                       +\frac{2\cdot10^{23}e^3}{g^2}\min(10^{10}R^4,10^{24}R^2)\right],\\
 |n_y-n_z|&\le \theta_L=
                         \left(\frac{65536\mathcal P_L}{g^2}\right)^{1/4}.
 \end{split}
 \tag{SL2}
\]
Suppose in addition that zero is a pair tie and choose an
observation scale \(b\ge1\) with \(2b\le L-1\).
If \(\theta_L\le1/4\), in the \(n_0\) frame the square
\([-b,b]\times[-b,b]\) contains exactly one binary graph.
Its height vanishes at zero and
\[
                         \operatorname{Lip}(f)\le 2\theta_L.
 \tag{SL3}
\]
The graph sign agrees with the actual winner labels.
These conclusions require no component, junction, or prior
tangent assumptions in the two-label window.

For example, with \(M\le1,\ b=1,\ L=3,\ R=10^{50}\)
and \(e\le10^{-70}\), (SL2) gives \(\theta_L<0.002\).
This example is a conditional binary-window bound. The
large required radius reflects the kernel minimum and
the conservative general pair-gradient constant. For
fixed \(L,M\), if a binary window is available with
\(R=10^{-20}/\delta\) as \(e\) tends to zero,
the angle in (SL2) is \(O_{L,M}(e^{1/4})\).

[Explicit pair-gradient lower bound](THREE_CELL_NEAR_ONE_QUANTITATIVE_TRANSVERSALITY.md#explicit-transfer-to-bounded-gaussian-noise-windows)
[Directed scalar checks](check_three_cell_binary_sliding.py)

## Polynomial support for the binary collar

The fixed-window estimate controls the normal along a single
interface by chaining local graphs. To exclude a second interface,
compare the cut of two extended, separated graphs with the cost
of a constant fill of a disk. This uses actual maximality and the
binary labels in the larger window.

Let \(A\) be an actual balanced planar Gaussian maximizer with
coarse mismatch at most \(10^{-8}\) from a centered simplex,
and work at a pair tie with physical center \(|x_0|\le M\).
Given \(b\ge1\) and \(0<\varepsilon\le1/100\), put
\[
 T_b=100(b+1),\qquad U_b=10^{650} T_b^4\varepsilon^{-4}.
 \tag{BP1}
\]
Suppose the ball \(B_{4U_b}\) in noise coordinates has only the
two incident labels, and
\[
                    e\le [10^{15}(M+3)U_b]^{-1}.
 \tag{BP2}
\]
Then the square \([-b,b]^2\) in the frame of the actual pair
normal at the tie contains exactly one active interface graph.
It passes through the center, has slope at most \(\varepsilon\)
in absolute value and separates the indicated two winner labels.
The support radius in (BP1) is polynomial in \(b\) and
\(\varepsilon^{-1}\).

### Follow each candidate interface with fixed-window estimates

In the rest of the proof write \(T=T_b\), \(U=U_b\), and
\(\theta=\varepsilon/(10^4 T)\).
At every pair tie in \(B_{2T}\) the binary theorem
(SL1)–(SL3) applies after recentering, with support radius
\(U\), \(L=21\), and observation square of half-width 10.
The physical center then has norm at most \(M+1\), and the
recentered \(B_{2U}\) lies inside the original \(B_{4U}\).
For these fixed parameters, (SL2) gives
\[
          \theta_{21}^4\le 10^{600}(U^{-1}+e^3 U^2)
                          <\theta^4.                       \tag{BP3}
\]
Use \(\exp(2\cdot21^2)<10^{441}\), \(g=9\cdot10^{-10}\)
and the second member of the minimum in (SL2).
Equation (BP2) gives \(e\le U^{-1}\). In particular all zeros on
these local squares form the unique local graph with slope at most
\(2\theta\) in the frame at the square center, and two ties in
its distance-20 test have oriented-normal difference at most
\(\theta\).

From any tie \(y\in B_{2b}\), track its graph in its initial
tangent and normal coordinates as far as \(s=\pm T\).
Here is an explicit continuation argument. As long as the
normal error from that at the seed is at most \(2T\theta\), the
local graph through the last tie projects with positive tangent
derivative onto the initial tangent and extends the graph by at
least one unit in \(s\) in either direction. On this step all
normals differ from the last normal by at most \(\theta\).
The induction over at most \(\lceil T\rceil+1\) such steps
keeps the normal error at most \(2T\theta\). Thus the graph has
slope at most \(4T\theta<\varepsilon\), and its height relative
to its seed is at most \(4T^2\theta\). The tracked region stays
in \(B_{2T}\), since \(|y|\le2b\) and \(4T^2\theta\le 4\cdot10^{-6}T\).
Orient all graph normals into the same first label. Each normal
segment of half-length 4 in the initial frame based on a tracked
point is on the corresponding graph sides. Indeed the segment
lies in the square given by (SL3) at that point. On this segment
the local graph has a single intersection and the sign of the
normal projection agrees with that in the initial frame.

Compare the tracked graph through zero to a tracked graph
through any tie \(y\in B_{2b}\) off the first graph. Their
subarcs \(|s|\le .92T\) in their respective coordinates must
be at distance greater than 8. Otherwise a point on the second
arc belongs to the unique local graph through the approaching
point on the first arc, by the square of half-width 10. The
local connecting subarc has length less than 9 and its
projection is within the domain of the first graph, since
\(T\ge200\). Uniqueness of the local graph then puts the approaching
point of the second arc on the first track. Moreover (BP3)
and the normal-drift estimates show that the two initial
oriented normals differ by at most \((4T+1)\theta\).
Thus the second graph can also be expressed as a graph over the
first tangent, and its projected interval contains
\([-.97T,.97T]\), using \(|y|\le.02T\) and the height bound \(4\cdot10^{-6}T\) in its own frame. The two projected
intervals have connected overlap containing the approaching
point and the projection of \(y\). Equality of the two graph
heights is closed on that overlap and open in its interior
by local implicit uniqueness at active ties. It would therefore
put \(y\) on the first track. This contradiction proves the
separation.

### Bound the number of tracked interfaces by the cut

Use the Euclidean ordered cut on pairs with at least one endpoint
in \(B_T\). For any one track, integrate displacements \(|z|\le3\)
and first-endpoint tangent coordinates \(|s|\le .9T\) in its
initial frame. Let \(g\) be the graph height in that frame.
The normal coordinates of first endpoints crossing the graph form
an interval of length
\[
          |z_n-g(s+z_t)+g(s)|\ge|z_n|-\varepsilon |z_t|.
\]
Both endpoints are within normal distance 4 of their graph
points. Their tangent coordinates are in \([-.92T,.92T]\),
and their norm relative to the original center is below \(T\),
using the maximal seed displacement \(2b\). Thus both labels
on these pairs are determined by the tracked graph. The
one-track contribution is at least
\[
 1.8T\left(\sqrt{2/\pi}(1-\varepsilon)
              -\mathbb E[|Z|1_{\{|Z|>3\}}]\right)>1.8T\cdot .73 ,
       \qquad Z\sim N(0,I_2).
\]
Here \(\mathbb E[|Z|1_{\{|Z|>3\}}]\le (3+1/3)\exp(-9/2)<.05\).
For two distinct tracks these integrations have disjoint
first-endpoint regions by the distance-8 separation.
They would therefore force cut greater than \(2.628T\).

For the upper bound fill \(B_T\) alternately with each of the
two labels. The average Euclidean cut of the fills is at most
\[
              \pi T\sqrt{2/\pi}+\pi T^2\exp(-T^2/2).
\]
Indeed a pair crossing the disk with binary exterior endpoint
disagrees with probability \(1/2\). The disk translation bound
in (MF2) gives the first term. Any exterior spectator is off
\(B_{2T}\), so the remaining probability \(1/2\) on those
ordered crossing pairs is bounded by the second term.
One fill is no worse than this average.

By (UR1), the potential gain of that fill in the normalized
Gaussian cut is at most \(2\cdot10^{19}e\pi T^2\).
The normalization divides by \(e^2\phi_a^{(2)}(x_0)\),
\(a^2=1-e^2/4\). The marginal ratio on the ball is at most two,
as in (AG17). For either partition the Gaussian midpoint
weight changes its touched Euclidean cut by at most
\(16\pi T^2 e(M+1)(T+1)\), by the same weight comparison argument
with all of \(B_T\) as endpoint support. Consequently the
original Euclidean cut is at most
\[
 \pi T\sqrt{2/\pi}
 +\pi T^2\exp(-T^2/2)
 +\bigl(2\cdot10^{19}+32(M+1)(T+1)\bigr)\pi T^2 e < 2.52T.
\]
Use \(e\le [10^{25}(M+1)(T+1)^2]^{-1}\), which follows
from (BP1)–(BP2). The UR1 smallness conditions, in particular
\(eT\le10^{-17}\), follow as well. This contradicts the
two-track lower bound.

There is therefore no active tie off the first graph in
\(B_{2b}\). Restrict that graph to the square in the statement.
It stays inside the square because it passes through zero and
has slope at most \(\varepsilon\). Each of the two sides in
the square is connected and cannot change its strictly winning
label without an additional zero. The local sign at the central
tie labels the two sides. This proves (BP1)–(BP2).

[Uniform volume repair (UR1)](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md#repair-after-a-compact-replacement)
· [Midpoint weight comparison (AG17)](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md#central-fitting-using-the-uniform-volume-directions)
· [Disk translation bound (MF2)](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md#smoothing-and-sharp-upper-bounds-on-variation)

## Priced local minimality and a widened cut bound

Write \(a^2=1-e^2/4\), and use the normalized pair kernel
and marginal
\[
 K(x,y)=G(y-x)\frac{\phi_a^{(2)}(x_0+e(x+y)/2)}{\phi_a^{(2)}(x_0)},
 \qquad
 \Gamma(x)=\frac{\phi_1^{(2)}(x_0+ex)}{\phi_a^{(2)}(x_0)} .
\]
The superscript refers to planar densities and \(G\) is the
unit planar kernel. If \(u\) is the rescaled profile, write
\(\mathcal Q(w)-\mathcal Q(u)\) for the normalized change in
ordered disagreement plus \(2\beta\) times the label mass
change in this marginal. At \(u\) the first derivative
of \(\mathcal Q\) under compact flows vanishes by stationarity.
Before the midpoint flattening in (VN7), the repair argument
gives, for an ordinary replacement \(w\) in \(B_s\) with
\(\delta s\le10^{-12}\),
\[
             \mathcal Q(w)-\mathcal Q(u)
                       \ge-1.5\cdot10^{23}e^3 m(w)^2 .
 \tag{SL4}
\]
Here \(m(w)\) is its changed area and the factor
\(\phi_a^{(2)}(x_0)<1\) has been dropped.
The price bounds in that proof give
\(\|\beta\|_2\le2.56\cdot10^9e\).
The original repair proof gives its weighted part on the
larger range \(\delta s\le10^{-12}\) used here. The physical
change radius is \(es\le10^{-12}\).
The normalized marginal ratio on \(B_s\) is at most two,
so the same mass and inverse bounds give correcting
parameter norm at most
\(1.2\cdot10^6 e^2\phi_a^{(2)}(x_0)m(w)<10^{-12}\).
For this inequality use \(m(w)\le\pi s^2\) and \(es\le10^{-12}\).
The fixed remote supports are still at physical distance
greater than \(0.8\) from the changed ball. The widened
conditional drift for a changed endpoint is at most
\(2 e\delta\), since the endpoint lies in \(B_{M+1}\) in
physical coordinates. All repair derivatives and their
volume and interaction errors are those of (VN7), which
charge the remote parameter and the changed mass. These
are the needed smallness conditions for the weighted
comparison. There is no density flattening in (SL4).

The estimate is applied to the weighted pair kernel itself.
Using the flattened Euclidean (VN7) instead would introduce
a linear changed-area error that cannot be divided by the
square of a small translation.

For the unweighted cut with one endpoint in \(B_s\), put
\[
 \Xi_s=\int_{B_s}\int G(z)q(x,x+z)\,dz\,dx ,
\]
where \(q\) is actual disagreement. If \(1\le s\le2R\), then
\(\Xi_s\le40s\). Fill \(B_s\) with one label and use (SL4).
On a crossing pair with an endpoint in \(B_s\), the midpoint
density ratio is at most \(2\exp(|z|/10)\), by
\(\delta s\le10^{-12}\).
For displacement \(z\), the area of
\(B_s\setminus(B_s-z)\) is at most \(2s|z|\), by slicing
parallel to \(z\). The ordered cut of the filled ball
on pairs touching \(B_s\) is at most
\(8s\,\mathbb E[|Z|\exp(|Z|/10)]<16s\), for \(Z\sim N(0,I_2)\).
The changed-area price term is at most \(6\|\beta\|_2\pi s^2\).
The quadratic repair cost is at most
\(1.5\cdot10^{23}e^3\pi^2s^4\).
The sum of these errors is less than \(s\) under (SL1).
On the original pairs with \(x\in B_s\), \(|z|\le s\), the
midpoint ratio is at least \(1/2\). The remaining unweighted
tail is at most \(\pi s^2\exp(-s^2/2)\le2s\). These bounds
give the claimed local cut estimate.

With \(G_2\) of standard deviation two, one also has
\[
              \int_{B_R}\int G_2(z)q(x,x+z)\,dz\,dx\le340R .
 \tag{SL5}
\]
Write the longer displacement as four independent unit
Gaussian steps and bound disagreement by the sum of step
disagreements. If the preceding partial path lies in
\(B_{2R}\), the step costs at most \(\Xi_{2R}\) after
translation of \(x\) and integration. Otherwise the partial
displacement has length larger than \(R\). Its unconditional
probability is bounded by \(\exp(-R^2/6)\) for each of the
three nonempty partial paths. The bound is
\(4\Xi_{2R}+3\pi R^2\exp(-R^2/6)\le340R\).

[Quadratic normalized repair before flattening (VN7)](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#price-adjusted-second-order-repair-of-a-microscopic-replacement)

## Localized translations and opposite changes

Take a radial \(C^1\) cutoff \(\eta\) equal to one on \(B_{R/2}\)
and zero outside \(B_R\), with \(0\le\eta\le1\) and
\(|\nabla\eta|\le3/R\). One choice is the cubic interpolant
\(1-3v^2+2v^3\) at \(v=2|x|/R-1\) between the two circles.
For a unit direction \(v_0\), use
\(\Phi_\tau(x)=x+\tau\eta(x)v_0\) and
\(u_\tau=u\circ\Phi_\tau^{-1}\), with \(|\tau|\le R/12\).
These maps are invertible, preserve \(B_R\) as a set,
and fix the exterior. Stationarity applies to this
compact \(C^1\) velocity by smooth approximation.
Differentiating the pullback pair density and using
(SL5) gives
\[
                    \mathcal Q(u_\tau)-\mathcal Q(u)
                                   \le 4\cdot10^7\tau^2/R .
 \tag{SL6}
\]

Here are bounds for the differentiated density. Put
\(z=y-x,\ r=|z|\), and let \(\ell(\tau)\) be the logarithm
of the pulled-back pair density before the Jacobians.
Only pairs with an endpoint in \(B_R\) contribute.
The shifted difference has norm between \(3r/4\) and
\(5r/4\), and its \(\tau\)-derivative has norm at most
\(3r/R\). The shifted midpoint enters the scalar
Gaussian weight and has \(\tau\)-derivative of norm at
most one. The two log derivatives are thus bounded by
\[
              |\ell'|\le 6(1+r^2)/R,\qquad
              |\ell''|\le 10(1+r^2)/R^2 .
\]
The midpoint part of the first bound, for example,
is at most \(2e(M+e(13R/12+r/2))\le(1+r)/R\), and
the midpoint second derivative is at most \(2e^2\).
The product of the two rank-one Jacobians has the
form \((1+\tau d_x)(1+\tau d_y)\), with
\(|d_x|,|d_y|\le3/R\). Its value and first and second
derivative magnitudes are bounded by \(2,8/R,18/R^2\).
The density before Jacobians, relative to \(G_2(z)\),
is bounded by \(8\exp(-5r^2/32+r/100)\), using
the \(2\exp(r/100)\) bound for its midpoint ratio.
It follows that the absolute second derivative of the
full density is bounded by \(8\cdot10^4 G_2(z)/R^2\):
use \(r/100\le r^2/32+.001\) and
\(\sup_{x\ge0}(1+x)^2e^{-x/8}<40\).
Integrating in both endpoint orders costs at most
\(8\cdot10^4\cdot680/R\).
For the linear price part of \(\mathcal Q\) the
single-endpoint density ratio is below two,
and its log derivatives are bounded by \(1/R,1/R^2\).
The second derivative after the single Jacobian is
at most \(17/R^2\) on \(B_R\), so this part costs at
most \(120\|\beta\|_2\). The bounds in (SL1) make the
sum less than \(7\cdot10^7/R\). The first derivative
is zero by stationarity, proving (SL6).

In the binary window take the pointwise union and
intersection of the two label-\(i\) sets of \(u\) and
\(u_\tau\), preserving the original profile outside
\(B_R\). Define the disjoint opposite changes
\(E=\{u_i=1,\ (u_\tau)_i=0\}\) and
\(F=\{u_i=0,\ (u_\tau)_i=1\}\).
The exact ordered-cut identity is
\[
 \mathcal Q(u)+\mathcal Q(u_\tau)
       -\mathcal Q(u\vee u_\tau)-\mathcal Q(u\wedge u_\tau)
                         =4\iint_{E\times F}K(x,y)\,dx\,dy .
 \tag{SL7}
\]
The pressure terms cancel because the two competitors
preserve the total label indicators of the two profiles
pointwise. A pair with one endpoint in each opposite change
has original total disagreement two and reordered
disagreement zero. All other pairs contribute zero to
the identity. The same calculation works on pairs with
a third label outside the binary window, since the two
profiles coincide there. Equations (SL4), (SL6) give the
upper bound
\[
       4\iint_{E\times F}K
        \le 4\cdot10^7\tau^2/R+
                          1.5\cdot10^{23}e^3(|E|^2+|F|^2).
 \tag{SL8}
\]

For the unweighted binary nonlocal perimeter, the use
of localized symmetric translations and this lattice
identity goes back to the flatness argument of
Cinti–Serra–Valdinoci. Here the local competitor
satisfies a prescribed Gaussian volume constraint,
and (SL4) supplies the necessary quadratic priced
remainder.
[Cinti–Serra–Valdinoci, Lemmas 2.1, 2.2, 2.4 and Theorem 1.19](https://arxiv.org/abs/1602.00540)

## From the opposite changes to the oriented normals

Let \(q_0\) be the actual adjusted pair score in these
coordinates. All its zeros in \(B_{2R}\) are winning ties.
A strict spectator win at such a point would, by
continuity, give a nonempty open set of spectator winners
in the binary window. The pair-gradient theorem in that
window gives \(|\nabla q_0|\ge g\) at its zeros. The Hessian
operator norm is at most two, by differentiating the
conditional Gaussian and using
\(\mathbb E|Z_1^2-1|\le\sqrt{2}\).
Away from zeros the actual labels are determined by the
sign of \(q_0\). The nonvanishing gradient makes the zero
set have area zero.

First bound the changed area in (SL8).
Let \(h_0=g/128\) and consider \(0<|\tau|\le h_0\).
Every changed point is within \(|\tau|\) of a zero in \(B_R\),
by the intermediate value theorem on the segment from
that point to its inverse image. Take a maximal
\(h_0\)-separated set of zeros in \(B_R\).
The disks of radius \(h_0/2\) about these centers are
disjoint. The elementary area bound gives at most
\(36R^2/h_0^2\) centers. Each center covers the changes
whose zero is within \(h_0\) of it. In its normal coordinates,
on the square of half-width \(2h_0\) the score gradient
differs from its central vector by at most \(g/16\).
The zero is a graph there with slope at most \(1/8\):
the normal derivative is strictly positive,
the two horizontal edges have opposite signs by
integrating this derivative from the middle row,
and implicit differentiation gives the slope bound.
Such a graph's \(|\tau|\)-neighborhood in this square
has area at most \(16h_0|\tau|\). Indeed it is contained
in the vertical strips of half-width \(2|\tau|\)
along the graph, and its horizontal length is
at most \(4h_0\). Summing gives
\[
                        |E|+|F|\le 10^5 R^2|\tau|/g .
\]

A packing argument improves the factor \(R^2\) at large
scales. Each zero in \(B_R\) is a winning tie, so each
of its two raw label scores is at least \(1/4\), using
centered prices, \(\sum_i U_i=1\), and the price bound
above. The conditional Gaussian mean drifts by at most
\(1/100\) from the zero and its standard deviation is
at most one. Conditional mass outside the radius-two
ball at that zero is less than \(0.14\). The conditional
density is at most \(1/5\). Both phases therefore have
area at least \(1/2\) in the radius-two ball.
Take a maximal four-separated set of zeros in \(B_R\).
Its radius-two balls are disjoint, and the cut on pairs
inside each of them is at least \(\exp(-8)/(4\pi)\).
They lie inside \(B_{2R}\), so \(\Xi_{2R}\le80R\) gives
at most \(4\cdot10^6 R\) of these balls. Their radius-four
enlargements cover the zeros. Within each enlargement
the preceding fine-scale packing has at most
\(100/h_0^2\) centers. This gives
\[
                   |E|+|F|\le 10^{12}R|\tau|/g .
 \tag{SL9}
\]
Small ties and disconnected pieces are included in these
bounds. They use neither an outer interface regularity
hypothesis nor a perimeter bound supplied by hand.

For pairs in \(B_L\) the normalized weight in \(K\)
is at least \(1/2\), so
\(4K(x,y)\ge\pi^{-1}\exp(-2L^2)\).
Combining (SL8), both changed-area bounds, and this
kernel minimum gives
\[
       |E\cap B_L|\,|F\cap B_L|\ \le\ \tau^2\mathcal P_L .
 \tag{SL10}
\]
On \(B_L\) the moved profile is exactly the translate
by \(\tau v_0\) for the small \(\tau\) considered here.

To obtain (SL2) take two distinct normals in \(B_{L-1}\),
put \(d=|n_y-n_z|\), and choose
\(v_0=(n_y-n_z)/d\). At the two centers their projections
are \(d/2\) and \(-d/2\). On a radius \(r=gd/64\)
around each center, the Hessian bound keeps the unit
normals within \(d/16\) of their central values.
There is an arc of length at least \(r\) inside each
ball, by the local implicit graph over a tangent
interval of length \(r\). Thus the signed projections
on the two arcs have magnitude at least \(d/4\) and
opposite signs. The one-sided translation areas
divided by \(\tau>0\) have lower limits at least the
respective integrals of these projections.
For a local graph this follows by integrating the
positive and negative parts of the difference
between its height and the translated height and
passing to the limit by continuity of its slope.
Both arcs lie in the interior of \(B_L\). Each
resulting volume lower limit is at least \(gd^2/256\).
Apply (SL10) and take \(\tau\downarrow0\) to obtain
\(g^2d^4/65536\le\mathcal P_L\).

Finally all zeros in the observation square have
\(n_y\cdot n_0\ge1-\theta_L^2/2\). Thus any vertical
segment can have at most one zero, since all zeros
cross in the same strict direction. Starting at the
center, continue the implicit graph over the full
tangent interval \([-b,b]\). Its slope is at most
\(2\theta_L\le1/2\), so it cannot leave through either
horizontal edge. Compactness and the nonvanishing
normal derivative extend it wherever needed in the
interval. This proves (SL3) and determines the binary
profile above and below it.

## Availability and scope of the collars

At a fixed physical open-ray patch, the binary hypothesis
can be obtained from the uniform phase-density estimate
(P6). Suppose the entire physical \(B_{2eR}(x_0)\) is
farther than \(s_0\) from the spectator reference sector,
with \(R_0 e\le s_0\le r_0\) in the range of (P6).
A spectator winner there would contribute at least
\(c s_0^2\) of Lebesgue area in a ball contained outside
its reference sector. Multiplying by the lower
Gaussian density on the bounded patch gives a positive
coarse mismatch threshold that excludes this.
The same reasoning applies to a fitted mesoscopic
binary window with the corresponding local label-mismatch
bound. A pair tie in the resulting window can therefore
be given an explicit local graph input for the microscopic
stress comparison.

The graph and oriented normal produced here refer to a
fixed observation window within the larger binary window.
Obtaining synchronized long annular collars requires
comparing the directions of these local graphs with
common mesoscopic cuts and controlling the long
phase-side paths. In particular a ball containing an
actual triple tie does not satisfy the binary hypothesis.
The tripod fitting and global chart obligations remain.

[Phase density (P6)](THREE_CELL_NEAR_ONE.md#uniform-phase-density-and-two-label-blow-ups-on-open-rays)
[Affine and torque comparison from collars](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md#annular-synchronization-under-uniform-collar-fits)
