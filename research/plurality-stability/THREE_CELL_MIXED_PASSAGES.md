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
* A long passage admits the two routes of [NP3](THREE_CELL_NESTED_PASSAGES.md#path-comparison-and-corrected-normalization-np3)
  with patches. Require either length at least \(10h\) on
  each route with at most two tags per route, or total length
  at least \(5h\) with at most two tags in union and one
  route constant-tag.

The two short types may also be used in groups separated as
in CP2. The lens type extends to **all** two-edge lenses by
NP2 and NP3. There is no spacing requirement relative to long
passages.

### Pairs touching or straddling a long route

Apply NP (3) and (4) and the long and terminal estimates
there. The earlier logarithmic test used the equal-tag
coefficient without dividing by the reference coefficient
2. Its length table is withdrawn. The replacement uses both
squares together on bounded returning walks, and the actual
weighted end costs on longer routes. A terminal branch keeps
one adjacent label on each continuation by RA3. This gives
the stated MP2 using NP3 and the within-group proof in CP.
The [boundary checker](check_three_cell_mixed_passages.py)
covers MP1. Run [the NP checker](check_three_cell_nested_passages.py)
for the route margins, with assertions enabled in both cases.
