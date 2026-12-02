# A limiting slope forces reflection in an affine-separated maximizer

Let \(A\) be an actual balanced planar three-cell Gaussian
noise-stability maximizer at \(0<r<1\), with an affine line
separating two labels. In the centered separating-line
coordinates write \(h_+(x)=h(x)\) and \(h_-(x)=h(-x)\) for
the two outward height profiles, \(x>0\). If either finite limit
\(h_\pm(x)/x\to m\) exists, the partition has the central
reflection exchanging the two separated labels. Moreover,
either \(A\) is the regular simplex, or
\[
                 m>\frac{1+\sqrt{1+r^2}}{r}.
                                                               \tag{AP1}
\]
Thus the presence of a limiting direction already excludes
an asymmetric candidate. At a nonsimplex tie in this class
approached from above by simplex-optimal correlations, a
zero first derivative of the fixed-partition deficit requires
a strictly positive second derivative.
[Finite height and centered separation for every positive correlation](THREE_CELL_AFFINE_SEPARATION_ALL_CORRELATIONS.md)

## The slope bound from a limiting direction

Assume the limit exists for the right arm. Write \(h=h_+\)
on this arm. The right half-plane is filled by label \(1\)
below \(h\) and label \(3\) above \(h\). Put
\(\sigma^2=1-r^2\), let \(p_\sigma\) be the centered normal
density of standard deviation \(\sigma\), and define
\(\psi(u)=2\Phi(u/\sigma)-1\). The unadjusted contrast
\(F=T_r(1_{A_3}-1_{A_1})\) at observation \((x,y)\) is
\[
 F(x,y)=\int_0^\infty \psi(ry-h(s))p_\sigma(s-rx)\,ds
                                                 +E(x,y).
                                                               \tag{AP2}
\]
The error comes from \(s\le0\). It and its first partial
derivatives are \(O(e^{-c x^2})\) as \(x\to+\infty\),
uniformly in real \(y\), by the horizontal Gaussian tail
and the integrability of the vertical kernel derivative.
Also the left source contrast is nondecreasing in its
vertical coordinate, so \(E_y\ge0\).
The graph equation is \(F(x,h(x))=\beta\) for the
constant pressure \(\beta\in(-1,1)\).

Since \(h(x)=mx+o(x)\), the differences \(rh(x)-h(s)\)
are \(o(x)\) uniformly on \(|s-rx|\le1\). The part of the
vertical derivative integral on this interval therefore
gives \(F_y(x,h(x))\ge e^{-o(x^2)}\). In the horizontal
derivative of (AP2), keep \(\ell x\le s\le u x\) for
fixed \(0<\ell<r<u<1\) and integrate by parts there.
The omitted horizontal tails and the endpoint terms
are Gaussian-small. Dividing the graph equation
derivative by \(F_y\), the positive kernel in the numerator
has mass at most that of the denominator. Thus
\[
 |h'(x)|\le \sup_{\ell x\le s\le u x}|h'(s)|+Ce^{-c' x^2}
                              \qquad(x\ \text{large}).
                                                               \tag{AP3}
\]
The derivative is bounded by iterating on intervals
\([Xu^{-j},Xu^{-j-1}]\). All their comparison intervals
are contained in \([\ell X,Xu^{-j}]\), and the added
errors have summable Gaussian bounds.
[The sublinear graph version of this derivative recursion (IE6)](THREE_CELL_ISOLATED_END_RIGIDITY.md#every-sublinear-isolated-graph-is-bounded)

Choose a fixed conditional rectangle centered at
\((rx,rh(x))\) with probability greater than
\((1+|\beta|)/2\). Its horizontal coordinate is positive
for \(x\) large. It must meet both labels, since otherwise
the pair contrast would have absolute value greater than
\(|\beta|\). With the slope bound on the horizontal
projection of the rectangle this gives
\(|h(rx)-rh(x)|\le C\). By applying this inequality to
\(h-mx\) at \(r^{-j}x\) and summing with weights \(r^{j-1}\),
the asymptotic assumption gives
\[
                            h(x)=mx+O(1).
                                                               \tag{AP4}
\]
The derivative \(F_y(x,h(x))\) is now bounded below by
a positive constant, by again integrating on
\(|s-rx|\le1\). All partial derivatives of \(F\) of
each fixed order are bounded by Gaussian smoothing of
a bounded indicator contrast. The implicit equation
therefore bounds every fixed-order derivative of \(h\)
on the tail.

## Affine local limits and reflection

Take \(x_j\to+\infty\). By diagonal extraction the
translated profiles and pressure shifts have limits
\[
 H_n(t)=\lim_j[h(r^n x_j+t)-h(r^n x_j)],\qquad
 d_n=\lim_j[rh(r^n x_j)-h(r^{n+1}x_j)]
 \qquad(n\ge0),
\]
locally in \(C^1\) for the profiles. The uniform
derivative bounds permit this extraction. Differentiating
(AP2), integrating the horizontal derivative by parts,
and dividing by the positive vertical derivative gives
the local equations
\[
 H_n'(t)=\int H_{n+1}'(s)\,P_{n,t}(ds),\qquad
 P_{n,t}(ds)\ \propto\
 p_\sigma(s-rt)\,
 p_\sigma(H_{n+1}(s)-rH_n(t)-d_n)\,ds .
                                                               \tag{AP5}
\]
Indeed the omitted left contribution and the boundary
term at zero vanish at each translated limit. The
remaining integral passes to the limit by Gaussian
domination and the bounded slopes. This is the same
one-branch limit equation as (RS4). Its derivation here
uses the affine-separation geometry at the right end.
[Local affine limits and the coupling for (RS4)](THREE_CELL_REFLECTED_SHAPE_RIGIDITY.md#local-affine-limits-at-infinity)

The displacement \(H_{n+1}(rt)-rH_n(t)-d_n\) is
uniformly bounded by the dilation residual of \(h\).
Restricting the normalizing integral in (AP5) to
\(|s-rt|\le1\) therefore gives a uniform positive
lower bound. In particular the conditional first
absolute moment obeys \(\mathbb E|s|\le r|t|+C\).
From a fixed compact set of starting positions the
kernels also dominate a fixed positive multiple
of the uniform law on \([-1,1]\), since the shifted
graph arguments in the second density remain bounded.

For two transition chains, the sum of their absolute
positions has drift at most \(r\) times its current
value plus a constant. Outside a large compact set
the expected decrease is at least one, so the two
chains return to that set almost surely. At each
return the common kernel lower bound gives a uniform
positive chance to couple them. After they meet use
the same transitions for both. Iterating (AP5), the
difference of two values of \(H_0'\) is bounded by
twice the common derivative bound times the
probability of failure to couple by step \(N\).
Letting \(N\) grow shows \(H_0'\) is constant.
By (AP4), \(H_0(t)-mt\) is bounded on the whole
real line, so this constant is \(m\).
Because the initial sequence \(x_j\) was arbitrary,
\(h'(x)\to m\).

If \(m=0\), the right end is already a sublinear
isolated graph in the original coordinates. Exact
straightening gives an open straight pair arc
there. The separating tag is globally flat, so
the two-pair rigidity criterion gives the simplex.
Otherwise the right half-profile is eventually
strictly monotone. The two half-profiles have the
same Gaussian height law at the centered separating
line. The regular monotone-tail criterion makes
them equal, yielding reflection. The reflected
maximizer has increasing height, so \(m>0\).
[Exact straightening of sublinear isolated graphs](THREE_CELL_TAIL_FLATNESS.md)
[One flat tag and one straight arc](THREE_CELL_TWO_PARALLEL_TAG_RIGIDITY.md#one-fixed-pair-and-one-straight-arc)
[One regular monotone tail gives reflection](THREE_CELL_EXCLUSIVE_STRAIGHT_ARC_RIGIDITY.md#one-regular-monotone-tail-forces-reflection)
[Increasing height at a reflected maximizer](THREE_CELL_REFLECTION_REDUCTION.md#the-translation-equation-fixes-the-sign-of-the-slope)

## The remaining slope range

After reflection, both tilted arms have asymptotic
directions \((1,m)\) and \((-1,m)\), with bounded
deviation from their direction lines by (AP4).
If \(0<m\le1\), use longitudinal coordinate
\(t=(x+my)/\sqrt{1+m^2}\). The opposite lower cell
lies where \(x<0\) and \(y\le m(-x)+O(1)\). Hence
its longitudinal coordinate is bounded above
because \(x+my\le(1-m^2)x+O(1)\). At large \(t\)
the forward half-plane contains only the two
right-arm labels. The right arm is a single bounded
graph in these rotated coordinates, since
\(dt/dx=(1+m h')/\sqrt{1+m^2}\) is eventually
positive. Exact isolated-end straightening and the
flat separating tag again give the simplex.

If \(m>1\), the downward separating ray and the two
tilted arms give exactly three bounded wedge ends.
Each tilted arm has the other as its unique acute
neighbor. On the right arm the neighbor is above
in the rotated transverse coordinate, with
\(\tan\theta=2m/(m^2-1)>0\). Each tilted tail is a
graph there by \(h'\to m\); the wedges separating
the three directions exist because the directions
are distinct and their graph displacements are
bounded. The acute-end expansion (AU1) gives a
negative Gaussian CDF tail as the leading normal
displacement of the right arm, with a strict
Gaussian error gap through two derivatives.
For large \(t\) that leading term has strictly
negative second derivative. The determinant of the
rotation is one, so the rotated height has second
derivative \(h''(x)/(dt/dx)^3\), with \(dt/dx>0\).
Thus \(h''\) has the same sign on the original graph.
The eventually concave steep-tail restriction
therefore applies and forces \(\tan\theta<r\).
Solving this for \(m>1\) gives (AP1).
[Acute-end projection and differentiated asymptotics (AU1)](THREE_CELL_ACUTE_END_PROJECTION.md)
[Exclusion at the critical opposite slope](THREE_CELL_CONCAVE_STEEP_TAIL_ASYMPTOTICS.md#exclusion-at-and-above-the-critical-opposite-slope)

For the remaining steep range, (AU5) makes the
fixed-partition correlation derivative of a pair
score nonconstant on an inclined arm. At a
right contact with zero scalar deficit slope,
the mixed contact inequality would make it constant
if the deficit had zero second derivative. The
second derivative is nonnegative by the accumulating
simplex-optimal correlations, so it is strictly
positive for a nonsimplex. The steep reflected
case with a transverse or ordinary quadratic
contact remains open.
[Nonconstant acute-end score derivative (AU5)](THREE_CELL_ACUTE_END_PROJECTION.md#correlation-contact)
[Mixed contact inequality (G10)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#a-first-crossing-obstruction-at-the-level-of-hermite-weights)
