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

## Dependencies

[Reciprocal gradients, arc regularity and junctions (G20)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
· [Gaussian majority-wall occupancy and its density factors (OG5)](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md#a-circular-occupancy-test-without-angular-moments)
