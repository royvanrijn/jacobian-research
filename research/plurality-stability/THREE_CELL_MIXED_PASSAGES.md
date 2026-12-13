# Closed interfaces and mixed passages in a Gaussian maximizer

Let \(A\) be an actual balanced planar Gaussian three-cell maximizer
at \(0<r<1\). Write \(h=\sqrt{1-r^2}\), \(b=h/\sqrt r\),
\(U_k=T_r1_{A_k}\), and \(f=\phi(0)\) for the standard scalar
Gaussian density at zero. We use two different length units below.

## A forbidden range for closed boundaries (MP1)

Let a Jordan curve of finitely many regular interface arcs in
\(B_R\) have the same label \(k\) on the **interior side**
of each open arc. Vertices are allowed. Nothing is assumed
about components inside the curve or about the number of
other junctions nearby. Suppose
\[
            \sqrt r\,\exp\left(\frac{1-r}{2(1+r)}R^2\right)
                \le 1.004 .
\]
Then its perimeter divided by \(b\) cannot be in \([3,5]\).
If the curve consists of two constant-tag arcs, the forbidden
interval is **\([2.899,6.1]\)**. In particular with \(h\le .008\)
in \(B_{22}\), every two-edge lens with a common inside label
has physical perimeter **below \(2.9h\) or above \(6.1h\)**.
This uses neither a distinguished junction nor a comparison of
correlation derivatives.

### The upper bound from the interior label

Write \(D\) for the bounded domain, \(L=|\partial D|/b\),
\(a_*=2rf/h\), and \(\alpha=|\nabla(U_i-U_k)|/a_*\)
on an arc with exterior label \(i\). Bars denote arclength
averages. With \(n\) the outward normal the adjusted winner
rule gives \(a_*\alpha=\partial_n(U_i-U_k)\), since the
adjustments are constant. On the one hand
\(\partial_n U_i\le rf/h\) by integrating the positive
part of a standard normal. On the other hand
\[
 -\Delta U_k\le (r/h)^2\,{\mathbb E}(2-|Z|^2)_+
               =2(r/h)^2/e,\qquad Z\sim N(0,I_2).
\]
Here we differentiated the Gaussian density twice and used
that \(|Z|^2/2\) is exponential of mean one. Integrate the
normal derivative of the **same** \(U_k\) around the curve.
The divergence theorem and planar isoperimetry give
\[
 \bar\alpha\le\frac12+\frac{r |D|}{e f h|\partial D|}
       \le\frac12+\frac{\sqrt r\,L}{4\pi e f}
       <\frac12+\frac{.923 L}{4\pi}.                           \tag{1}
\]
Corners do not contribute to the flux. Equivalently one can
use the finite-perimeter divergence theorem on the rectifiable
Jordan domain.

### The lower bound from stability

Use arclength \(s\) on the rescaled curve \(X=x/b\).
[FM2](THREE_CELL_PROJECTED_INTERFACE_MULTIPLICITY.md#projected-speed-and-the-extra-coordinate-quadratic-form)
in the [JA6 normalization](THREE_CELL_JUNCTION_ARCLENGTH.md#two-arms-from-the-same-small-region)
applies at all positive correlations. Use amplitude one,
approximating away from endpoints, and orient both possible
tags toward \(k\). Then
\[
 1.004\bar\alpha\ \ge\ \frac1L\iint
    \frac{1+1_{\rm same\ tag}}{2}\,\phi(|X(s)-X(t)|)\,ds\,dt.
\]
The two-tag matrix dominates the constant matrix of entries
\(3/4\) as quadratic forms. This comparison survives integration
since the Gaussian kernel is positive semidefinite. The untagged
double integral divided by \(L\) is at least
\[
 F(L)=f L e^{-q}I_0(q),\qquad q=L^2/(4\pi^2).
\]
Indeed the [periodic chord estimate in KC6–KC7](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md#binary-loops-at-arbitrary-length-inside-a-fixed-physical-disk)
only uses \(X\) periodic with square integrable derivative of
unit norm almost everywhere. For shift \(t\), the mean squared
chord is at most \((L/\pi)^2\sin^2(\pi t/L)\). Apply Jensen
and integrate in \(t\). This gives \(1.004\bar\alpha\ge .75F(L)\).

For two arcs keep half of the full integral and half of the two
individual squares. On an arc of length \(u\) the latter integral
before division is at least
\[
 D_0(u)=2\int_0^u(u-t)\phi(t)\,dt
       =u(2\Phi(u)-1)-2(f-\phi(u))
\]
by the chord bound along that arc. Convexity of \(D_0\) gives
\[
 1.004\bar\alpha\ge \tfrac12\big[F(L)+D_0(L/2)/(L/2)\big].
\]
The respective lower bounds contradict (1) on the two stated
intervals. The [directed check](check_three_cell_mixed_passages.py)
uses intervals of length .001, the terms of \(I_0(q)\) through
\((q/2)^{10}/(5!)^2\) and positivity of the remaining terms.
It uses \(D_0(u)/u\) increasing by convexity. Finally
\(2.9\sqrt r>2.899\) when \(h\le .008\). This proves MP1.

## Rigidity with no spacing between short and long passages (MP2)

Now assume \(h\le .008\), \(S'_r(A)\le S'_r(T)\) for the
fixed-partition derivative, \(W_A\le W_T\), and an adjusted
triple tie \(p\) with \(|p|\le .00002\). Here \(T\) is the
simplex, \(N_A(t)=1-S_{\cos t}(A)\) and
\(W_A=2N_A(\arccos r)-N_A(2\arccos r)\). The two comparisons
are supplied at a [minimum-ratio witness by RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests).
Use the [RA3 bridge tree](THREE_CELL_REJOINING_ARMS.md#reading-the-test-from-the-graph-ra3)
of the component of \(p\) cut at a generic radius in \((21.1,22)\).
Assume no cycle there passes through \(p\). On each initial
branch test only pieces with two distinct bridge attachments
before the first further branching. Call these passages.

The simplex is forced, up to symmetries and null sets, if
each branch satisfies [CP1 or CP2](THREE_CELL_CLUSTER_PERIMETER.md)
or the following test. On that branch choose one short-passage
condition for the entire branch. Require every passage to be
either short under that condition or long as specified here.

* Short passages are all two-edge lenses of perimeter at most
  \(.6h\), or all have outer boundary length at most \(.2h\).
* A long passage admits two edge-disjoint simple routes between
  the attachments. If their tags are individually constant it
  suffices that the two lengths sum to at least \(6h\).
  Alternatively require each route separately to have length
  at least \(2.5h,5h,7h\) when it uses one, two, three tags,
  respectively.

There is no spacing, count or order condition in this new test.
In particular, if all tested passages are two-edge lenses,
a nonsimplex witness under these assumptions requires a lens
of perimeter **strictly between \(.6h\) and \(2.9h\)**.
Indeed the two exterior bridges lead out of the Jordan domain
and the interior trace has the common third label by RA3, so
MP1 applies. Larger lenses pass the unequal length test.
[LCH1–LCH2](THREE_CELL_LENS_CHAINS.md) cover the remaining
lens interval under the same assumptions, using a collective
flux estimate. More complex passages, cycles through the tie
and the existence of the central tie remain open.

### One removal and several intervals

Use the [LP2 surface comparison and recovery](THREE_CELL_LENS_PERIMETER.md#the-surface-amount-needed-for-rigidity).
Keep its reserve \(H+.04E\), with the full exponential remainder
on same-arm marked pairs and .04 of the actual positive energy
of all pairs not both marked, including absent points. All
allocations below refer to the remaining comparison in expectation.
Use the previous CP construction on branches passing its test.

On a new branch mark the ordinary stretches and take the shorter
outer route at each short passage as in CP1. At each long passage
choose the two routes fairly and independently. At first branching
choose fairly between two edge-disjoint terminal continuations as
in RA3. Stop at length 20 except that a long passage entered before
20 is finished up to a cap of 21 and a terminal continuation entered
before 20 is taken to 21. A truncated long route retains at least
\(1\ge125h\). Treat the terminal interval as a long route of at
most three tags. These choices give the required embedded triples.

Remove the fills of **all short passages** on this branch together
from the missing label \(k\) of the ordinary stretches, leaving
\(F\). The ordered sides of the stretches agree even across a
long passage by RA3. Thus [CP (1)–(3)](THREE_CELL_CLUSTER_PERIMETER.md#removing-many-interiors-at-once)
apply unchanged to this union. Take both short routes and ordinary
points within \(2h\) along an adjacent ordinary stretch of a short
passage as the physical patch. Stop the patch at any intervening
long passage or branching. Take .92 of the actual interaction from
the patch to \(\partial^*F\). These sets can be fixed before
sampling, including beyond a stop.

Split the selected parameter interval at the long routes, leaving
intervals of ordinary stretches and short passages. Apply CP (4)–(8)
**separately on each such interval**. The first-point sets in (6)
are disjoint up to endpoints for each realization and contained in
the physical patch. No ordinary or short route here lies on
\(\partial^*F\) in positive length. The two-side maps in CP use
only pairs belonging to that interval, including the square used
in its general-case positive semidefinite estimate. The convolution
proof works at both interval ends by its initial-integral bound,
even if the path ends inside a short passage. Thus no ordinary
buffer is needed at an end. The cross-arm charges of CP, item 1
after (6), are unchanged. In particular deterministic short points
still have the .96 allowance and another arm using LP2 keeps its
own first-point discount. The same-arm charges involving long
routes are accounted for next in place of CP items 2–4 on this arm.

### Pairs touching or straddling a long route

As in RA1 write \(c(x,y)=2\) for equal physical tags and \(1/2\)
otherwise. The straight same-ray coefficient is 2. With available
coefficient \(v\) the logarithmic tangent adds \(2\log(v/2)\)
times the untagged straight density to its linear comparison.
For each chosen long interval the following bounds suffice.

1. On its square the available coefficient is \(2(.96)c\) per
   unit selection probability. Neither point starts a patch charge.
   The straight density on the square is positive semidefinite,
   so at least \(1/n\) of its mass has equal tags for \(n\) tags,
   as in [RA (4)](THREE_CELL_REJOINING_ARMS.md). The integrated
   gain per unit mass is at least
   \(2\log(.96)+2\log(4)/n\ge g_n\), where
   \((g_1,g_2,g_3)=(2.68,1.30,.84)\).
2. On pairs between the interval and the rest of the same arm
   split any .92 patch charge equally between the two orders.
   This preserves its value by symmetry of the actual density.
   Only the partner outside the long interval can start such a
   charge, and the long route is never on a patch. Thus after
   the reserve each order has at least \(.50c\) available before
   selection. A specified point on the long route requires its fair
   choice, so \(v\ge 2(.50)c\ge .5\). Both orders together lose at
   most \(4\log4<5.55\) per unit of one-way straight mass.
3. For pairs in different remaining intervals, both endpoints
   off long routes, no patch payment on this arm is needed between
   them. Marked pairs retain their usual remainder. Otherwise use
   just the selected points with \(v\ge .96c\ge .48\). The loss
   in both orders is below \(4\log(2/.48)<5.72\). Charge it to
   each intervening long interval.

These are disjoint uses of the actual pairs. The order of the
physical pieces along the branch fixes whether two non-long
points are separated by a long passage, even if a stop depends
on earlier choices. Splitting the charge in item 2 uses only
physical pairs on this arm with a long-route partner, leaving
every cross-arm allocation intact. Charging losses more than
once gives a lower bound.

### Crossing the two ends together

For a selected long interval \([a,d]\) let \((S,T')\) be a
standard scalar normal pair of correlation \(r\). Divide the
following probabilities by \(h\phi(a)\). Let \(M\) be the mass
of \(S\in[a,d]\), \(C\) the mass of \(S\in[a,d],T'\notin[a,d]\),
and \(J\) the mass of \(S<a,T'>d\), all after this division.
The sum \(P\) of the two one-way threshold crossing masses,
one at \(a\) and one at \(d\), satisfies
\[
              P=C+2J,\qquad
              P\le .4(1+\phi(d)/\phi(a)).                     \tag{2}
\]
The identity follows by exchangeability. For the bound realize
the pair by rotating a standard planar normal through angle
\(\theta=\arcsin h\). At threshold \(w\ge0\), conditional on
radius greater than \(w\), the starting angles giving a crossing
from below to above have length at most \(\theta\). Thus the
probability is at most \(\theta e^{-w^2/2}/(2\pi)
=\theta f\phi(w)<.4h\phi(w)\).

In units \(h\phi(a)/(2\pi)\) of the scaled LP2 comparison,
the three items give at least
\[
 g_n(M-C)-5.55 C-5.72J
 \ \ge\ g_n M-(g_n+5.55)P .
\]
They also give at least \(-5.55P\ge-4.44\), since \(M\ge C\).
Here \(J\) covers all straddling pairs even when the path on
one side stops early. This is the reason no gap estimate needs
to be summed over the intervening passages.

For any lower length \(uh\le d-a\) put \(c=h(a+uh/2)\le .17\).
Log concavity gives \(M\ge\int_0^u e^{-ct}dt\) and (2) gives
\(P\le .4(1+e^{-cu})\). Consequently with \(g=g_n\) a lower
bound is
\[
 B_g(u)=\min_{c\in\{0,.17\}}
 \left[g\int_0^u e^{-ct}\,dt-.4(g+5.55)(1+e^{-cu})\right].
\]
Indeed for \(u>0\) the derivative of the bracket in \(c\)
divided by \(u e^{-cu}\) is
\(.4(g+5.55)-gu\int_0^1 t e^{cu(1-t)}dt\), decreasing.
Any interior turn is a maximum. The minimum of the two
increasing concave functions of \(u\) is increasing and concave.
The directed check gives positive bounds at the three individual
lengths in MP2, including for a terminal interval.

For the constant-tag sum condition, condition on arrival at
\(a\) before the fair choice. Use the smaller retained length
in units of \(h\) capped at 3 as \(x\), so the larger is at
least \(6-x\). Write \(B=B_{2.68}\). For \(x\le .8\) use
\(-4.44+B(5.2)>0\). For \(.8\le x\le3\) the sum
\(B(x)+B(6-x)\) is concave and positive at both ends.
The alternatives have the same unit \(h\phi(a)/(2\pi)\),
so the expected contribution is positive. Summing and taking
expectations now provides the linear comparison and reserve
of LP2. Its balance and diagonal argument proves MP2.

## Evidence

Run [check_three_cell_mixed_passages.py](check_three_cell_mixed_passages.py)
with the repository Python environment and assertions enabled.
It checks the two closed-curve intervals, the conversion to
physical lengths, the crossing and tangent constants and the
concavity endpoint values using Arb balls. The geometric,
allocation and expectation arguments are analytic. The checks
for [CP](check_three_cell_cluster_perimeter.py) and
[LP](check_three_cell_lens_perimeter.py) cover their own inputs.
