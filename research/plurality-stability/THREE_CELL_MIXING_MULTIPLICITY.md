# Counting junctions by the defect at geometric midpoints

Let \(A\) be an ordinary three-label partition of the plane, \(h>0\),
\(v=(1,1,1)/3\), \(P_s(y)=\Pr(A(y+sZ)=\cdot)\) for standard planar
Gaussian \(Z\), and \(d\) the discrete metric on labels. Define
\[
 \begin{split}
 w_h(y)&=\mathbb E[d(A(y-hZ),A(y))+d(A(y),A(y+hZ))
                         -d(A(y-hZ),A(y+hZ))],\\
 \mu_h(E)&=\frac1{2\pi h^2}\int_E w_h(y)\,dy,\qquad
 G=\{y:\min_i P_{h,i}(y)>1/3000\}.
 \end{split}
\]
Thus \(0\le w_h\le2\). The cost is one if the three labels are
distinct and two if only the middle label differs. The middle
sample is the **physical midpoint** of the other two. All centers
below are physical source centers. For Gaussian correlation \(r\)
put \(h=\sqrt{1-r^2}\), so receiver \(x\) uses center \(y=rx\).
In particular \(G\) is the source-coordinate version of the
[JL1 mixing set](THREE_CELL_JUNCTION_LOCALIZATION.md).

## The test and what it leaves open

Take the closed box in the probability triangle
\[
 C=\{p:\min p_i\ge1/3-.05,\quad\max p_i-\min p_i\le.086\}.
\]
It suffices to test centers in \(G\). In fact one may use just
\(D=\{y:\min_i P_{h,i}(y)\ge.17\}\subset G\). Write \(B_y=B_{4h}(y)\).
The test is
\[
               \mu_h(B_y\cup B_z)\le .0602
                       \qquad(y,z\in D,\text{ including }y=z).       \tag{M}
\]
All these disks lie in the \(2h\)-neighborhood of \(G\), up to
boundaries. Indeed shifting a Gaussian by two standard deviations
lowers probability at least \(.17>\Phi(-1)\) to at least
\(\Phi(-3)>1/3000\), by sorting the density ratio. Thus a single
integral over the thickened mixing set suffices as well.

* **MM1.** Under the single-disk part of (M), at every
  \(P_h(y)\in C\) the least directional norm of \(hDP_h(y)\)
  in the output sup norm exceeds \(1/3000\).
* **MM2.** Under (M), **each** \(p\in C\) has at most one preimage
  in the entire plane under \(P_h\). The count is the same for
  all these targets and for the balanced target at every width
  from \(h\) to \(\sqrt{8/5}\,h\). These statements require neither
  stationarity nor ordinary balance.
* **MM3.** For a balanced planar Gaussian maximizer at
  \(.899\le r<1\), if
  \[
                 \liminf_{R\to\infty}\mu_h(B_R(0))/R=0,              \tag{E}
  \]
  the adjusted score has a degree-one exhaustion, oriented by
  the centroid map. This assertion alone needs no (M).
* **MM4.** For such a maximizer, (M) and either (E) or
  \(h\le1/2500\) give exactly one adjusted triple tie in the
  plane. It is regular with positive orientation. The jump graph
  has three proper arms of distinct pair types at this junction,
  with only disjoint binary curves allowed in addition. In
  particular the one scalar inequality
  \(\mu_h(\mathbb R^2)\le.0602\) suffices throughout the gap.

This replaces the topological hypothesis in the
[three-arm argument UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md)
by estimates of one nonnegative measure. It gives no bound on
the position of the junction. Neither (M) nor (E) is assumed in
the unrestricted theorem. They are new sufficient conditions,
currently unproved for general gap maximizers.

## The centered charge and the rank test

Throughout the proof rescale to \(h=1\), leaving the measure
unchanged in rescaled coordinates. For \(a>0\) set
\[
 Q_a(y)=\int e^{-|u-y|^2/(2a^2)}d\mu_1(u)=a^2\mathbb E w_1(y+aZ).
\]
Its tail outside \(B_y\) is at most \(2a^2e^{-8/a^2}\).
Take \(a^2=1/2\) and abbreviate \(Q=Q_a(y)\). For \(y\in D\)
the single disk test and \(w_1\le2\) give
\[
                    Q\le1-e^{-.0602}+e^{-16}<.0588.             \tag{1}
\]
Place the allowed inner mass at density \(2/(2\pi)\) in the disk
of squared radius .0602 to maximize its contribution.

Suppose \(P_1(y)\in C\) and take a direction \(e\) in which
all three derivatives have absolute value at most \(1/3000\).
Let \(n\perp e\) be unit and set
\(Y_i=\mathbb E[(n\cdot Z)1_{\{A(y+\sqrt{3/2}Z)=i\}}]\).
The two directed covers below give
\[
 \begin{array}{ll}
 Q\le.0588 &\Longrightarrow\quad\max_i|Y_i|>.33,\\
 Q\le.0575 &\Longrightarrow\quad\text{contradiction}.
 \end{array}                                                     \tag{2}
\]
We bridge these bounds using the fact that a large transverse
moment prevents concentration of the midpoint defect.

For the label selected by the first row orient \(n\) to make
\(Y_i>.33\). With \(\phi,\Phi\) the standard scalar Gaussian
density and distribution function,
\[
 m=\partial_n P_{1,i}(y)
 \ge \phi(0)-(3/2)^{3/2}(\phi(0)-Y_i)>.272.
\]
Indeed the loss from the maximizing halfspace through \(y\)
is an integral of the absolute normal coordinate over the
symmetric difference. In physical coordinates the ratio of
the two weights, including the normalization of that coordinate,
is at most \((3/2)^{3/2}\).

Let \(b(u)=\Pr(A(u+Z)\ne A(u-Z))\). Subtracting the two
indicators for label \(i\) gives
\[
 2\partial_nP_{1,i}(u)\le b(u)+\mathbb E(|n\cdot Z|-1)_+
                     =b(u)+2(\phi(1)-\Phi(-1)).
\]
Denote circular averaging about \(y\) at radius \(t\) by a bar.
Each mixed third derivative along three unit directions is
bounded by \(\sqrt6/2\), by pairing the indicator minus \(1/2\)
with the third Gaussian Hermite tensor. The squared norm of the
contracted polynomial is the sum of the six products of inner
products from Wick pairing, at most six. Averaging the Taylor
expansion of the normal derivative kills its linear term. Hence
\[
 \bar b(t)\ge 2m-2(\phi(1)-\Phi(-1))-(\sqrt6/2)t^2
                         >.377-(\sqrt6/2)t^2 .
\]
Every coordinate has directional second derivative at most
\(2\phi(1)\) in absolute value. Use the small derivative along
\(e\), the bound \(\phi(0)\) along \(n\) and the circle mean
\(2/\pi\) of the absolute normal projection. Since
\(w_1(u)=2-2P_{1,A(u)}(u)-b(u)\), this gives
\[
 \bar w_1(t)\le 2-2(1/3-.05)
       +2(1/3000+2\phi(0)/\pi)t+2\phi(1)t^2-\bar b(t)
       <1.06+.51t+1.72t^2 .
\]
For \(L=.30\), subtract a constant from the weight on \(B_y\)
and keep the positive part. This gives
\[
 Q\le .0602 e^{-L^2}+e^{-16}
      +\int_0^L (e^{-t^2}-e^{-L^2})(1.06+.51t+1.72t^2)t\,dt
      <.05730.
\]
Now the second row of (2) proves MM1.

### The two covers in (2)

Use the [PRJ4–PRJ7 moment relaxation](THREE_CELL_PRICED_JUNCTION_RANK.md)
with the following substitutions. The two outside labels use
\(y+U/\sqrt2\pm Z\) with independent standard planar \(U,Z\),
and the predictor uses \(y+U/\sqrt2\). Thus the outside width
is \(\sqrt{3/2}\), the two outside inputs have correlation
\(-1/3\), and the ratio of outside to predictor variances is
exactly \(J=3\). There is **zero** shift of the predictor law.
The posterior density used for the missing direction still has
\(\nu=3/2\). These are direct Gaussian identities, with no
limiting maximization at correlation one.

In PRJ4 the lower bound on \(\sum q_i\) is \(1-2Q\), hence
.8824 and .8850 respectively. Use exactly the floor loss .05
and span .086 for \(p^0\) without any padding. Order the absolute
transverse moments as in PRJ6. In the first cover impose also
\(y_1\le.33\), where \(y_1=\max_i|Y_i|\). The second cover
omits that row. All PRJ chord, angular support and closure
bounds apply with both radial rate endpoints set to one
(\(J=3\)). The first tree has 160 terminal contradictions
and the second 228. Each verifies strict separation on its
closed box by the PRJ nonnegative integer multipliers.

## Transport on the whole plane

Take \(1\le s\le S=\sqrt{8/5}\). If \(P_s(y)=v\), then
\(P_{1,i}(y)\ge(1/3)^{s^2}>.17\) by placing the fixed wider
mass outside a centered disk. Thus every such \(y\) belongs
to \(D\). The [PM8–PM12 rank proof](THREE_CELL_PREDICTOR_MASSES.md)
uses \(Q_{1/\sqrt2}(y)<.0605\), predictor shift at most .0066,
\(2.42\le J\le3\), and \(15/16\le\nu=3/(2s^2)\le3/2\).
Here (1) suffices and the shift vanishes. It gives
\[
             \min_{|u|=1}\|sDP_s(y)u\|_\infty>.01.              \tag{3}
\]

Starting at any target in \(C\), first move along the segment
to \(v\) at width one and then increase the width at target \(v\)
to \(S\). MM1 and (3) give locally unique lifts. In the first
step the speed is at most 3000 times the target speed in sup
norm. In the second step the speed is bounded by \(200/\mathrm e\),
since \(s|\partial_s P_{s,i}|\le\mathbb E||Z|^2-2|/2=2/\mathrm e\).
Thus no lift escapes to infinity at finite time. At each endpoint
of a maximal lift the speed bound gives a limit, where local
inversion applies again. Reversing the path gives a bijection of
the solution sets, including when empty.

It remains to exclude a pair of centers \(y,z\) at width \(S\).
Use \(a^2=3/5\) and \(d_0=|y-z|/S\). By (M),
\[
 Q_a(y)+Q_a(z)
 \le .0602\,M(d_0)+2.4e^{-40/3}<.0605\,M(d_0),
\quad
 M(d)=\max_{0\le t\le d/2}
       \big(e^{-4t^2/3}+e^{-4(d-t)^2/3}\big).
\]
On the union of disks use the nearer center and the triangle
inequality, as in [BC7](THREE_CELL_BALANCED_CENTERS.md).
Outside it use the two tail estimates. Here \(M(d)\ge1\)
and \(M\) is nonincreasing by scaling \(t\) with \(d\).
For \(0<d_0\le1.55\) this is exactly the upper bound contradicted
by the two-center calculation BC2–BC7. Its lower bound uses
only the common outside partition, the two equal masses for
each label at the two centers, and an arbitrary predictor at
each center. Indeed the standardized outside inputs here are
\((aU\pm Z)/S\), of mutual correlation \(-1/4\). For larger
\(d_0\) the [UC3–UC4 comparison](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md)
gives \(Q_a>.0327\) at each center, while
\(.0605 M(1.55)<.06339\). This proves MM2. There is no
restriction on the distance or the relative orientation of
the original ties.

## A growth test for existence

Restore \(h>0\). For every \(\delta>0\) there are \(L,c>0\),
depending only on \(h,\delta\), such that
\[
        \min_i P_{1,i}(y)\ge\delta
              \quad\Longrightarrow\quad \mu_h(B_L(y))\ge c.     \tag{4}
\]
Here the width on the left is one in physical coordinates.
To prove this, if (4) fails, translate centers to zero and
take partitions with cost below \(1/j\) in \(B_j\). Pass to
a weak-star subsequence of their indicators in \(L^\infty\),
obtaining probability vectors \(f\) with all three unit
Gaussian masses at least \(\delta\). For every compactly
supported smooth test in the midpoint variable the defect
integrals converge to those for three **independent** label
draws with probabilities \(f(y-hZ),f(y),f(y+hZ)\).
Indeed expand the three distances as one minus a dot product.
Each pair of spatial arguments is an invertible linear change
of \((y,Z)\), so the resulting pair kernel is integrable.
Approximate it in \(L^1\) by finite sums of product functions
and use weak-star convergence in each factor.

The limiting defect is nonnegative and zero for almost every
pair of endpoints. At a Lebesgue point \(y\) of \(f\) for which
this holds for almost all displacements, average over small
displacements tending to zero. The result is \(1-|f(y)|^2=0\).
Thus \(f\) is ordinary. Both each cell and its complement are
closed under midpoints for almost every pair of their points,
since otherwise the defect is positive.

For clarity, the density-one set of any such measurable set
is open and convex. At two density-one points, take small equal
balls each occupied in proportion greater than .99. The
convolution of the two restricted indicators is positive in
a neighborhood of their sum, by reflection at the midpoint
and continuity. Almost-everywhere midpoint closure makes the
corresponding neighborhood of their midpoint full up to a
null set. This works also for two identical points. The resulting
open midpoint-convex set is convex by dyadic subdivision, using
equal small open balls at the endpoints. Separating the two
open convex density-one sets for a cell and its complement
therefore makes that cell a halfspace modulo null sets.
Three nonempty halfspaces cannot be pairwise disjoint modulo
null sets. This proves (4).

If every sufficiently large circle contained such a center,
taking radii spaced by \(3L\) would give linear lower growth
of \(\mu_h(B_R)\). Under (E), choose
\(\delta<\min_i\{1/3,h^2(1/3+\beta_i)\}\), where \(\beta\)
are the centered winner prices. This is possible by
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md), which also puts
\(v+\beta\) in \(C\) by the rate bounds checked below. On
arbitrarily large centered circles some coordinate at every
point has unit-width mass below \(\delta\). The
[SD1 homotopy](THREE_CELL_SCORE_DEGREE_AND_JUNCTION_ORIENTATION.md)
from unit width to \(h\) now gives degree one on the corresponding
receiver disks, proving MM3. In particular a finite total cost
suffices. In that case (4) even excludes any escaping sequence
of uniformly three-label mixed unit windows.

For \(h\le1/2500\) the
[scalar exclusion SX7–SX9](THREE_CELL_SCALAR_EXTERIOR_GAP.md#consequences-for-actual-maximizers)
and SD1 already give a degree-one exhaustion independently of
(E). With either route MM2 gives one tie, MM1 gives regularity,
and degree fixes the orientation. The two independent score
differences are local coordinates and give three distinct germs.
By [G20 and local stratification](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
an actual binary jump cannot terminate at a singularity of its
pair contrast. Elsewhere away from the triple it continues as
a regular curve of constant tag. Local finiteness and this
continuation leave only proper ends or closed curves. A return
to the triple would require two germs of the same tag. This
proves MM4.

## Calibration and the missing comparison

For the regular simplex \(T\), the total cost is independent
of \(h\) by scaling. With \(\lambda=h/r\) the usual Gaussian
triangle slack satisfies
\[
  W_T/\lambda^2=\int e^{-\lambda^2|z|^2/2}\,d\mu_1^T(z).
\]
Indeed the label of the middle receiver \(\lambda z\) equals
the label of its source midpoint \(hz\) by conicity. Monotone
convergence as \(r\uparrow1\) and [RR12](THREE_CELL_RANK_ROUNDING.md)
give \(\mu_h^T(\mathbb R^2)=2\beta_3<.0601\), where \(2\beta_3\)
is the limiting coefficient in RR12. All translates of the
tripod have the same total cost. In particular the test cannot
bound displacement.

For an arbitrary partition the exact relation is
\[
 \mu_h(E)=
 \frac1{2\pi h^2}\int_E w^{\rm rec}(y)\,dy+
 \frac1{\pi h^2}\int_E
      (P_{h,A(y/r)}(y)-P_{h,A(y)}(y))\,dy,
\]
where \(w^{\rm rec}\) uses middle label \(A(y/r)\) instead.
RR12 at a worst ratio bounds only the first integral with
weight \(e^{-|y|^2/(2r^2)}\) over the plane. The second
integrand, writing \(i=A(y/r),j=A(y)\), satisfies for a maximizer
\[
 0\le P_{h,i}(y)-P_{h,j}(y)-\beta_i+\beta_j\le
 2\max_k|P_{h,k}(y)-P_{h,k}(ry)|
\]
by the winner rules at \(y/r\) and \(y\). Thus bounding the
location of \(G\) alone supplies
neither the unweighted budget nor cancellation of this price
term. JL1 is confined to its stated range and disk.

There is an obstruction even among balanced stationary partitions.
Give each label two opposite sectors of opening \(\pi/3\), cycling
through labels \(1,2,3,1,2,3\) around the origin. For each pair,
reflection across either of the two perpendicular bisectors of
the corresponding unoriented axes interchanges the labels.
In the quadrant containing a sector of the first label, the
difference of its indicator and the second is nonnegative and
positive on that sector. Gaussian convolution there has strict
positive sign, since folding across the two perpendicular lines
gives the product of two positive one-dimensional kernel
differences. This proves the winner equations with zero prices.
At every point one of the three axes is at angular distance at
least \(\pi/3\) modulo \(\pi\), so that sector pair has distance
at least half the radius. Consequently in receiver coordinates
the whole mixing set lies in \(B_{10e}(0)\) for
\(e=\sqrt{2(1-r)}\) and \(r\ge.899\), since
\(\exp(-(5re/h)^2/2)<1/3000\). Yet the central tie has zero
Jacobian by evenness and six germs. MM1 forces
\(\mu_h(B_{4h}(0))>.0602\). This is an example about stationarity
and localization only. Full centroid rank already excludes it
as a maximizer.

Run the [checker](check_three_cell_mixing_multiplicity.py)
with the repository Python environment and assertions enabled.
It reuses the [PRJ verifier](check_three_cell_priced_junction_rank.py),
checks the price box on its 17 slabs, uses 1000 upper rectangles
with exact radial masses for the last integral in MM1, and
replays the [integer covers](three_cell_mixing_multiplicity.json).
The BC, PM and UC inequalities are cited inputs.
