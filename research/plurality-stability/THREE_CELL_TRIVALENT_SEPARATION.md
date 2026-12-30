# Separating trivalent vertices through four-valent contacts

Let \(A\) be a balanced planar Gaussian three-cell global maximizer.
Write \(U_i=T_r1_{A_i}\), \(h=\sqrt{1-r^2}\),
\(b=h/\sqrt r\), \(\beta=(1-r)/(2(1+r))\) and \(f=\phi(0)\).
Continue each jump strand of a given pair type through four-valent
vertices along its own regular score curve. This is the continuation
in [MCL1](THREE_CELL_MIDPOINT_CYCLES.md), with consistent side labels
by [the local description following G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions).
A strand stops at a trivalent vertex, including a one-sided cusp.

**TVS1.** Suppose \(0<1-r\le5\cdot10^{-6}\). Take a nonempty
collection \(Z\) of trivalent vertices in \(\overline B_{19}\)
of diameter at most \(.001b\). Suppose every strand joining \(Z\)
to another trivalent vertex outside \(Z\) has length at least \(25b\).
Then \(Z\) consists of one vertex \(p\), and
\[
       \min_{|v|=1}\max_{i,j}
       |\partial_v(U_i-U_j)(p)|>.068\,(2rf/h).
\]
There are no restrictions on four-valent contacts. The estimate
extends the [junction alternative JA1](THREE_CELL_JUNCTION_ARCLENGTH.md)
on this smaller correlation band. We use its two-arm argument
with a local bound on the Gaussian factor and replace the final
compact-component test by an integer-valued one.

**TVS2.** On \(8.82\cdot10^{-16}\le1-r\le5\cdot10^{-6}\),
a nonsimplex maximizer with \(S'_r(A)\le S'_r(T)\) must have
two trivalent vertices in \(B_{19}\) at distance **greater than**
\(.001b\). Indeed [MCL3](THREE_CELL_MIDPOINT_CYCLES.md#a-finite-disk-suffices)
gives at least two in \(B_{18.6}\), since \(U<18.4\) there in its
notation and \(U\sqrt{1-r}<.03\). If the trivalent vertices in
\(B_{19}\) had diameter at most \(.001b\), all would lie in
\(B_{18.61}\). A strand reaching another trivalent vertex outside
\(B_{19}\) would have length greater than \(.39>25b\), contradicting
TVS1. This applies in particular at a right contact.

## A compact selection of strands

Here is the estimate that allows arbitrary contacts with other
strands. Take any \(0<r<1\). Select a nonempty finite union of
compact whole strands, including all three incidences at each
trivalent vertex met. Closed strands without trivalent vertices
are allowed. At a four-valent vertex we need only include both
halves of each selected tag. Suppose the selected set lies in
\(\overline B_R\) and has diameter at most \(Db\). Then
\[
                    3e^{-D^2/2-\beta R^2}\le4r/\exp(1).
                                                            \tag{TVS3}
\]
In particular this test does not require the selected graph to be
a connected component of the original graph.

Orient each selected tag \(ij\) by its unit normal \(N\) from
\(i\) to \(j\), with incidence \(d=e_i-e_j\). Write \(dl\) for
physical length. There is a compactly supported integer vector
field \(F\) with distributional gradient
\[
                    DF=-d\otimes N\,dl
\]
on the selection and zero derivative elsewhere. To see this,
start with zero in the exterior and add the actual label changes
when crossing selected strands along generic paths. Around each
trivalent vertex the changes sum to zero. At a four-valent
contact each selected pair cancels separately. Thus a generic
closed polygon has total change zero, by summing these balances
inside a simple polygon and splitting a self-intersecting polygon
into simple ones. This constructs \(F\) on the faces, with the
stated derivative by integration by parts. The graph is finite on
compact sets by [local finiteness](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#the-local-graph-and-its-three-faces).
For a selection touching omitted strands one cannot simply assume
that the coordinates of \(F\) are indicators.

Let \(P_i\) be the length selected on tags involving \(i\), so
\(|DF_i|(\mathbb R^2)=P_i\). The positive and negative integer
level sets of \(F_i\) have total perimeter \(P_i\), counting
\(\{F_i\ge k\}\) and \(\{F_i\le-k\}\) for \(k\ge1\).
Indeed each jump of size one appears exactly once. Applying
planar isoperimetry separately and summing squares yields
\(\int |F_i|\,dx\le P_i^2/(4\pi)\).
For \(a=|\nabla(U_i-U_j)|\) on each strand, stationarity gives
\(N\cdot\nabla(U_i-U_j)=-a\). Consequently
\[
 \int a\,dl=-\sum_i\int F_i\Delta U_i\,dx
            \le \frac{2r^2}{\exp(1)h^2}\sum_i\frac{P_i^2}{4\pi}.
\]
The bound on each Laplacian uses the Gaussian derivative formula
and \(\mathbb E[(|X|^2-2)_+]=2/\exp(1)\) for standard planar \(X\).

For each \(i\) take the constant test in
[JA6](THREE_CELL_JUNCTION_ARCLENGTH.md#two-arms-from-the-same-small-region)
on the selected strands involving \(i\), orienting towards \(i\).
The incidence dot product averaged over two length samples is
at least \(3/2\), since it equals two on equal tags and one
otherwise. Converting back to physical arclength gives
\[
 e^{\beta R^2}\int_{\text{selected tags involving }i}a\,dl
              \ge \frac{3e^{-D^2/2}}{4\pi b^2}P_i^2 .
\]
This test is supported on compact arcs and the finitely many
vertices are length null. Summing counts the left integral
twice. Combining the inequalities proves TVS3.

## Two long departures and a returning strand

Return to the hypotheses of TVS1. Use lengths divided by \(b\)
in this section, and \(\alpha=a/(2rf/h)\). Along a continued
strand [JA2–JA7](THREE_CELL_JUNCTION_ARCLENGTH.md) apply without
change since the score equality curve continues regularly through
the tangencies. At starts in \(Z\) the third-label mass and
gradient bounds JA3–JA4 hold. We spell out the changes to the
arclength estimates for the larger physical disk.

For points within 25 scaled units of \(Z\),
\[
 b<.00317,\qquad
       \exp\big(\beta(19+25b)^2\big)<1.00047 .
\]
In JA6 the weight is \(w=\sqrt r\,e^{\beta|x|^2}\) and the
reference \(w_0\ge\sqrt r\). Use the tent test of JA7 on the
two length-25 arms. Replacing \(w_0\) by \(w\) costs at most
\(.00047\cdot50/3<.008\), by the integral of the squared tent.
The upper-correlation row of the [JA5 table](THREE_CELL_JUNCTION_ARCLENGTH.md#the-signs-in-the-comparison)
now applies. The saving is above \(.053\) on equal tags or
above \(.46\) if the sum of starting gradients on different tags
is at most \(1.08\) in normalized units. The costs are bounded
by \(.04+.008+.001\), plus \(f\) for different tags. Thus two
such disjoint arms must have distinct tags and starting gradient
sum above \(1.08\). Disjoint here means disjoint in arclength
measure, which suffices for JA6.

Every strand with both ends in \(Z\) has scaled length
\(\ell<.5\). For \(\ell\ge50\) use the preceding two arms of
that same strand. For the other cases use the
[return comparison JA8](THREE_CELL_JUNCTION_ARCLENGTH.md#edges-that-return-to-the-cluster)
as follows.

* For \(7\le\ell<50\), the periodized Gaussian test of JA8
  costs at most \(.0033+.001\) plus the weight correction
  \(.00047\ell<.024\). The gradient saving on the first three
  units at both ends is above \(.053\), since the test dominates
  the tent there.
* For \(3.21\le\ell<7\), closing by the chord costs at most
  \(2(.001)(7.001)f\) in the mean chord estimate of JA8.
  The weight excess is below \(.00047\cdot7\). The first unit
  at each end already gives a combined saving above \(.03\).
* For \(.5\le\ell<3.21\), the [curvature bound KC1](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md)
  and the enclosing disk used in JA8 give
  \[
     \mathcal K\le 1.00047\cdot4\pi\phi(1)e^{3.211^2/16}<5.80 .
  \]
  The test \(1/\alpha\) on the first \(.1\) at either end now
  gives \(\int_0^{.1}1/\alpha\le 1.00047 e^{.005}/f\).
  This is below \((\log 9)/.8\), so each endpoint has
  \(\alpha>.01\) by JA2. The normalized gradient Lipschitz
  bound \(1.214\) gives endpoint normal angle below \(.13\).
  A tangent lift therefore has endpoint difference below
  \(.13\) since \(5.80<2\pi-.13\). Its range is below
  \((5.80+.13)/2<3\). Projection onto the middle direction
  forces endpoint distance at least \(\ell\cos(1.5)>.001\).

The Gaussian integrals and chord inputs in these estimates are
exactly those of JA5 and JA8. The [JA scalar checker](check_three_cell_junction_arclength.py)
bounds the inherited integrals by directed rectangles. The new
weight estimates above use just the finite lengths of the tests.

## Counting the remaining incidences

At most one strand of each tag leaves \(Z\), by the two-arm
test. Each trivalent vertex contributes one incidence of each
tag and an internal strand uses two of one tag. Thus either
zero or three strands leave. With zero departures take all
the internal strands in TVS3. Every point is within \(.25b\)
of some endpoint. We may take \(D=.501\) and \(R=19+25b\),
contradicting TVS3. This includes the case of tangencies with
strands that do not meet \(Z\).

With three departures, the [JA10 projection argument](THREE_CELL_JUNCTION_ARCLENGTH.md#counting-the-outgoing-arms)
applies. For two distinct vertices of \(Z\), all normalized pair
gradients at the first have projection along their chord bounded
by \(.001214/2\) by equality at the ends. Ordering the three
label gradients in the perpendicular direction gives two
consecutive differences with norms summing to at most
\(1+.001214\). Moving to the two corresponding departure
points costs at most \(2\cdot.001214\), contradicting the
\(1.08\) bound. At the single remaining vertex the same argument
using JA4 gives the asserted directional bound, since
\(.944+2\cdot.068=1.08\). This proves TVS1.

The argument leaves clusters with extended chains of short
connections and multiple separated stars open.
