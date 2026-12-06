# Local curvature and graph bounds from Gaussian second variation

Let \(A\) be an actual balanced planar three-cell Gaussian
noise-stability maximizer at \(0<r<1\), and put
\(\sigma=\sqrt{1-r^2}\). For every \(q\) with
\(\sigma|q|\le1/25\), the following conclusions hold.

* For each fixed pair tag, the total absolute curvature of all
  its regular interfaces in \(B_{\sigma/10}(q)\) is less than
  \(\pi\). Each connected regular arc in that ball is a graph
  in some direction. In \(B_{3\sigma/10}(q)\) the total is less
  than four, excluding any closed regular binary loop there.
* If \(q\) is a regular \(i,j\) tie and
  \(B_{3\sigma/10}(q)\) has no genuine triple junction,
  then its contrast gradient satisfies
  \[
               |\nabla(V_i-V_j)(q)|>\frac{r^2}{25\sigma} .
                                                               \tag{LC1}
  \]
  In the square of half-width \(\sigma/1000\) about \(q\),
  with axes tangent and normal to the tie, the interface
  through \(q\) is a graph of slope at most \(1/20\).
  The conclusion describes this pair interface. A pure
  two-phase chart requires the absence of the third label.
* Under the same no-junction hypothesis, this pair interface
  traverses every smaller annulus about \(q\). With
  \(R=\sigma/4\), for each of the two incident labels the
  other labels occupy more than \(R^2/25000\) of
  \(B_{4R/3}(q)\) in Euclidean area.

These are local consequences of actual maximality, with no
coarse-distance, value-contact, or incoming graph assumption.
The graph direction can vary between components and windows.
The estimates do not couple the exterior arms to a common
simplex.

## Curvature from reciprocal-gradient control

Write \(g=V_i-V_j\) for the adjusted contrast of one tag and
\(a=|\nabla g|\) on its regular interface. Twice differentiating
the conditional Gaussian gives
\[
                \|D^2g\|_{\rm op}\le H
                         :=4r^2\phi(1)/\sigma^2 .
\]
Indeed the source contrast takes values in \([-1,1]\);
the multiplier for a unit direction is \(r^2(Z^2-1)/\sigma^2\).
A standard normal satisfies
\(\mathbb E|Z^2-1|=4\phi(1)\). The prices are constant.
On a regular level curve \(g=0\),
\(|\kappa_{\rm geom}|\le H/a\) follows by differentiating
the level equation twice in arclength.

Let \(\underline M\) be the minimum Gaussian-relative Mehler
density on \(B_R(q)^2\), and \(\underline\phi\) the minimum
planar Gaussian density on \(B_R(q)\).
The one-tag reciprocal-gradient estimate (G20) gives
\[
 \int_{\Sigma_{ij}\cap B_R(q)}\!a^{-1}d\mathcal H^1
         \le(2r\,\underline M\,\underline\phi)^{-1}.
\]
Using the Gaussian factors as in (OG5),
\(\underline M\,\underline\phi\ge
(2\pi\sigma^2)^{-1}\exp(-A)\) with
\[
 A\le \tfrac12(\sigma|q|)^2
                  +2(R/\sigma)(\sigma|q|)+2(R/\sigma)^2 .
\]
Consequently
\[
     \int_{\Sigma_{ij}\cap B_R(q)}|\kappa_{\rm geom}|\,
             d\mathcal H^1\le 4\pi r\phi(1)\exp(A).          \tag{LC2}
\]
For \(R=\sigma/10\) the exponent is below \(3/100\), so
the last expression is less than \(\pi\).
For \(R=3\sigma/10\) it is below \(41/200\), giving
an upper bound less than four. For the first comparison
one can square and use \(8/\pi<\exp(47/50)\), which
follows by the fourth-order lower exponential sum.
For the second use \(\phi(1)<1/4\), \(\pi<22/7\),
and \(\exp(41/200)<1.23\).

A connected regular arc with total absolute curvature below
\(\pi\) has a continuous tangent-angle lift with range of
length below \(\pi\). Projection onto the midpoint direction
of that range has strictly positive derivative after orienting
the arc. This proves the claimed graph property. A closed
regular planar loop has total absolute turning at least
\(2\pi\), so the second bound excludes closed loops.

## An outward arc gives a quantitative gradient

In the absence of genuine triple junctions in the larger ball,
the regular pair interface through a tie cannot terminate
inside it. A termination in the interior would require either
a third strict winning cell accumulating there, giving a
genuine triple, or a zero pair gradient at an accumulation
point of an active pair arc, which (G20) excludes. In the
remaining case only the two strict winner sets accumulate
and their noncritical pair level line continues the interface.
Local analytic stratification supplies locally finite
regular arcs and the implicit continuation. An entire
component trapped inside the ball would therefore be a
closed regular loop, excluded by (LC2). Each of the two
branches from \(q\) has length at least \(R=3\sigma/10\)
before its first exit.

Put \(a_0=|\nabla g(q)|\). On either branch within its first
\(R\) units of arclength \(s\), the Hessian bound gives
\(a(s)\le a_0+Hs\). Consequently
\[
    2\log(1+HR/a_0)
       \le H\int_{\Sigma_{ij}\cap B_R(q)}a^{-1}\,d\mathcal H^1
       <4 .
\]
The right inequality follows from the same calculation
in (LC2) before multiplying by the curvature factor.
Thus \(a_0>HR/(\exp(2)-1)>r^2/(25\sigma)\), using
\(\phi(1)>.23\) and \(\exp(2)<7.5\).

Take the tangent-normal coordinates at \(q\), with normal
axis \(\nabla g(q)/a_0\), and let \(b=\sigma/1000\).
On the square of half-width \(b\), the gradient differs
from \(\nabla g(q)\) by at most \(\sqrt2 Hb<a_0/25\).
The top and bottom have opposite signs of \(g\) by Taylor's
formula, since \(Hb<a_0\). There is therefore one smooth
pair-score zero on each vertical section, and implicit
differentiation bounds its slope by \(1/24\).
The graph through the actual tie remains an active pair
graph throughout the square. In fact the subset of that
graph belonging to the closures of both strict winner sets
is relatively closed and nonempty. It is relatively open
since, at such a point, the third strict winner cannot
accumulate without a genuine triple, while the two-label
score difference is transverse. Hence it is the entire
connected graph.

## Occupancy along the outgoing arc

Set \(R=\sigma/4\). The two outgoing branches just proved
ensure that almost every circle of radius \(0<t<R\)
intersects an active \(i,j\) arc transversely, by coarea
and Sard's theorem. For either incident label \(i\), its
circular fraction then lies strictly between zero and one.
The (OG5) upper bound for
\(\int_{\mathcal E_i(q,R)}dt/t\) is less than four
under the present guards, since it is the right side of
(LC2) and its exponent estimate is smaller at \(R=\sigma/4\).
It follows that the set of radii \(R/64<t<R\)
where the majority condition at the companion radius
\(u=4t/3\) fails has logarithmic measure at least
\(\log64-4\). Since \(u\ge R/48\), integration in polar
coordinates bounds the other-label area below by
\[
       \frac{\pi}{5}(R/48)^2(\log64-4)
                          > \frac{R^2}{25000}.
\]
For example \(\log64>4.15\) by the positive series for
\(\log 2\). If the entire observation disk \(B_{4R/3}(q)\)
is binary in these labels, applying the bound for each of
them gives the stated amount for each individual phase.

## Nearby oriented normals in a binary collar at a right contact

Let \(A\) be an actual balanced planar maximizer with
\(S'_r(A)\le S'_r(T)\). Suppose that \(\sigma\le1/25\),
\(L\ge4\sigma\), and \(B_{L+\sigma}(p)\subset B_1\) contains
only two labels almost everywhere. Orient their regular
interface consistently from the first label into the second.
For any two regular points \(x,y\) in
\(B_{L/2-\sigma}(p)\) at distance at most \(\sigma\), one has
\[
           |N(x)-N(y)|^4\le 2\cdot10^{15}\frac{\sigma}{L^2}.
                                                               \tag{LC3}
\]
The two points can belong to distinct arcs. In particular,
on a binary collar of width \(L\) much larger than
\(\sqrt{\sigma}\), nearby distinct sheets cannot carry
opposite normals. The hypothesis gives one binary ball
at a time and does not impose a global frame.

### A localized absolute translation test

Write \(\Sigma\) for the disjoint union of the regular
interfaces and use the orientation, surface measure
\(\nu\), and symmetric kernel \(K\) of (G1)–(G2).
For a unit direction \(v\), put \(s(x)=v\cdot N(x)\)
on all the oriented interfaces. Let \(\chi\) be a
nonnegative spatial cutoff supported in the binary ball.
The translation identity \(a s=rKs\) gives the exact
localization formula
\[
 Q^{(1)}(\chi s)=\frac r2\iint
        K(x,y)s(x)s(y)(\chi(x)-\chi(y))^2\,d\nu(x)d\nu(y).
\]
Indeed use the translation identity in the local term and
symmetrize. Approximation by smooth speeds gives the same
quadratic-form formulas for \(\chi|s|\), which is supported
on the same tag. Since \(K=2M_r>0\) on this support,
\(Q^{(1)}(\chi|s|)\ge0\) implies
\[
  2r\!\iint_{\{s(x)s(y)<0\}}
       K(x,y)\chi(x)\chi(y)|s(x)s(y)|\,d\nu(x)d\nu(y)
       \le Q^{(1)}(\chi s).                                  \tag{LC4}
\]
Only the pairs retained by the two cutoffs appear on the
left. The right side still includes the signed interactions
with other tags.

There is also a direction-free version. Average over
uniform \(v\) on the unit circle. If \(\theta\in[0,\pi]\)
is the angle between the normals at \(x,y\), then
\[
 \mathbb E_v\bigl[|s(x)s(y)|-s(x)s(y)\bigr]
       =\frac{\sin\theta-\theta\cos\theta}{\pi}
       \ge\frac{|N(x)-N(y)|^3}{3\pi}.
\]
The equality follows by integrating the two sign-opposed
arcs; their product has magnitude
\(\sin u\sin(\theta-u)\) for \(0<u<\theta\).
For the inequality write \(\delta=2\sin(\theta/2)\).
The derivative of \(\sin\theta-\theta\cos\theta\) with
respect to \(\delta\) is \(\theta\delta\ge\delta^2\).
Averaging the localization formula and using
\(|\mathbb E_v s(x)s(y)|\le1/2\) now gives
\[
 \iint M_r(x,y)\chi(x)\chi(y)|N(x)-N(y)|^3\,d\nu(x)d\nu(y)
 \le \frac{3\pi}{4}\iint
           M_r(x,y)(\chi(x)-\chi(y))^2\,d\nu(x)d\nu(y).
                                                               \tag{LC5}
\]
On the left the normals only matter on the one-tag
support. The right side includes all tags.
Neither (LC4) nor (LC5) needs the slope hypothesis.

### The cost of the cutoff and a pointwise consequence

For each \(q\), apply (G20) in \(B_\sigma(q)\) and use
\(a_e\le r/\sigma\). The minimum of \(M_r\) on that ball
squared is bounded below by
\[
  \sigma^{-2}\exp\left[
      \frac{r}{1+r}|q|^2-\frac{2r\sigma}{1+r}|q|-r(1+r)
     \right].
\]
Completing the square in \(|q|\) shows that the total
tagged measure of this ball is at most \(33\sigma\).
For \(|x|\le1\) the Mehler formula also gives
\[
     M_r(x,y)\le {\mathrm e}^{\,2}\sigma^{-2}
                         e^{-|x-y|^2/(8\sigma^2)} .
\]
For example use
\(|y-rx|^2\ge |y-x|^2/2-(1-r)^2|x|^2\) and
\(|y|^2/2\le |x-y|^2+|x|^2\).
The bound \(\sigma^2\le1/625\) pays the resulting positive
\(|x-y|^2\) exponent.

These estimates give the uniform row bound
\[
       \int |x-y|^2 M_r(x,y)\,d\nu(y)\le6\cdot10^5\sigma
                          \quad(|x|\le1).                    \tag{LC6}
\]
Indeed use \(u^2e^{-u^2/8}\le16e^{-u^2/16}\) for
\(u=|x-y|/\sigma\), and cover by squares of side \(\sigma\)
centered at \(x+\sigma k\), \(k\in\mathbb Z^2\).
On each square \(u^2\ge|k|^2/2-1\).
The resulting sum is bounded by
\(16{\mathrm e}^{2+1/16}\cdot33\sigma
 (1+\sqrt{32\pi})^2<6\cdot10^5\sigma\).
The same estimates without the displacement factor give
finite integrals in the localization formulas.

Take \(\chi=1\) on \(B_{L/2}(p)\), zero outside \(B_L(p)\),
and linear in the intervening radius, of Lipschitz
constant \(2/L\). On its support every active interface
point obeys (LC1), since \(B_{L+\sigma}(p)\) is binary.
The score gradient identity (G3) gives
\(\sum_e\int a_e\,d\nu_e=r S'_r(A)\). The simplex derivative
formula has \(\sigma S'_r(T)\le1\).
Therefore the interface measure on the support of \(\chi\)
is at most \(25/r<28\).
In the localization formula, at least one endpoint of
a nonzero cutoff difference lies on that support. Use (LC6),
\(|K|\le2M_r\), and \(|s|\le1\) to conclude
\(Q^{(1)}(\chi s)\le1.5\cdot10^8\sigma/L^2\).

Now put \(\delta=|N(x)-N(y)|>0\) and take
\(v=(N(x)-N(y))/\delta\), so the two projections are
\(\delta/2\) and \(-\delta/2\).
From each point follow a regular branch for arclength
\(b=\sigma\delta/200\). Such branches exist inside
\(B_{L/2}(p)\) by the binary continuation used in (LC1).
Their curvature is bounded by \(25/\sigma\) by the
Hessian and gradient bounds there. Thus the respective
projections have opposite signs throughout the two
segments and magnitudes at least \(3\delta/8\).
The segments are disjoint by their opposite signs and
each has Gaussian measure greater than \(.09b\).
For any paired points on the two segments the separation
is at most \(1.02\sigma\) and
\(|y-rx|\le1.05\sigma\), so \(M_r(x,y)\ge1/(2\sigma^2)\).
Counting both endpoint orders, the left side in (LC4)
is greater than \(8\cdot10^{-8}\delta^4\).
The upper bound just proved implies (LC3).

As a local chart consequence, put
\(\epsilon_N=(2\cdot10^{15}\sigma/L^2)^{1/4}\).
If \(L\ge8\sigma\) and \(\epsilon_N\le1/100\), each
regular tie in \(B_{L/8}(p)\) has a branch in each
direction of arclength
\[
             b_*=\min\{L/8,\ \sigma/(40\epsilon_N)\}.
                                                               \tag{LC7}
\]
Both branches lie in a single graph over the original
tangent direction and its slope has absolute value at
most \(1/20\). Indeed divide any initial piece of length
at most \(b_*\) into steps of arclength at most \(\sigma\).
All step points lie in \(B_{L/2-\sigma}(p)\), and
(LC3) keeps the change of normal from the starting point
at most \((b_*/\sigma+1)\epsilon_N\le.035\).
Projection onto the starting tangent then has derivative
at least \(\sqrt{1-.035^2}\) in the forward orientation.
This prohibits a return before \(b_*\) and bounds the
slope as stated. No genuine triple can terminate either
branch in the binary ball, and it cannot leave that ball
before this length. Other arcs in the observation
ball are permitted. At the mesoscopic scale
\(L\) proportional to \(\sigma^{1/3}\), (LC7) yields a
chart of length proportional to \(\sigma^{11/12}\)
for all sufficiently small \(\sigma\).

### Simultaneous charts at the common cuts

For an actual maximizer satisfying the contact slope
bound, use the linear score regret \(L_1\) and put
\[
  \ell=\max\{L_1^{1/3}+
               \sigma\sqrt{24\log(1/\sigma)},\ \sigma^{1/3}\}.
\]
Suppose \(\sigma\le10^{-42}\) and \(\ell\le10^{-14}\).
The proof of (LR1)–(LR2) allows this enlarged scale:
it only needs \(L_1\le\ell^3\) and
\(\ell\ge\sigma\sqrt{24\log(1/\sigma)}\).
At either common section supplied by (LR2), the
binary phases at each of its three ties remain the only
phases in a ball of radius \(5\cdot10^6\ell+\sigma\)
about the tie. Indeed in this ball the longitudinal
distance to the spectator sector exceeds
\(2\cdot10^{12}\ell-5\cdot10^6\ell-\sigma\).
Even after the \(3R\) margin in (LR1), for
\(R=5\cdot10^6\ell\), this distance is greater than
\(\ell\). The ball with that margin lies within \(B_{1/2}\).

Now use \(L=R\) in (LC7). One has
\(\epsilon_N^4=80\sigma/\ell^2\le80\sigma^{1/3}\)
and hence \(\epsilon_N<3\sigma^{1/12}\le1/100\).
Since \(L/8\ge(5\cdot10^6/8)\sigma^{1/3}\), the
chart length on each side of each tie is at least
\[
                           \sigma^{11/12}/120 .              \tag{LC8}
\]
Thus both common sections carry all three long local
graphs without an incoming collar graph. Their tangent
directions are the actual tie normals' perpendiculars.
This local comparison leaves the alignment or continuation
between distant pieces as a separate condition.

## Dependencies

[Reciprocal gradients, arc regularity and junctions (G20)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
· [Gaussian majority-wall occupancy and its density factors (OG5)](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md#a-circular-occupancy-test-without-angular-moments)
· [Cylinder second variation, translations, and the score gradient integral (G1), (G2), (G3)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)
· [Exact simplex correlation derivative](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)
· [Common phase-cleared cuts (LR1)–(LR2)](THREE_CELL_REGRET_PHASE_CLEARING_AND_CUTS.md)
