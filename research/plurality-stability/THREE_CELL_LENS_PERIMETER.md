# Excluding isolated short lenses by conditional Gaussian perimeter

Let \(A\) be a balanced planar Gaussian three-cell maximizer at
\(0<r<1,\ h=\sqrt{1-r^2}\le .008\). Assume
\[
 S'_r(A)\le S'_r(T),\qquad W_A\le W_T,\qquad
 p\text{ an adjusted triple tie},\quad |p|\le .00002 .
\]
Here \(T\) is the regular simplex, the derivative holds the
partition fixed, and \(W_A=2N_A(\theta)-N_A(2\theta)\) with
\(N_A(t)=1-S_{\cos t}(A),\ \theta=\arccos r\).
These are the [RA1–RA3](THREE_CELL_REJOINING_ARMS.md) hypotheses.
The two comparisons hold at the [minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests).
Lengths below are physical arclengths.

**LP1.** If the component of \(p\) cut at a generic radius in
\((21.1,22)\) about zero contains at most one simple cycle and
no cycle through \(p\), then \(A\) is the simplex, up to the
usual symmetries and null sets. Other components are unrestricted.

**LP2.** More generally suppose no cycle in that cut component
contains \(p\). Delete the bridges, contract each remaining
connected piece, and put back the bridges, as in RA3.
On each branch of this rooted tree consider only the pieces
before its first further branching. Ignore pieces where the
incoming and outgoing bridges meet at one vertex. Require
each remaining piece to pass one of the following tests.

* It satisfies the two-route test RA2, including its unequal
  length option.
* It is a two-edge lens of perimeter below \(5h\), with at
  least \(5.5h\) of ordinary bridge path on either side before
  another such piece or any other nontrivial passage. On the
  outgoing side this length is waived if the next event is
  the first branching or the boundary leaf.

An ordinary path keeps the initial pair of labels on the
original ordered sides. It can pass directly through a piece
with coincident attachments. The separation between successive
lenses need only be \(5.5h\) in total. Under these conditions
\(A\) is the simplex.

In particular a nonsimplex witness with this central tie and
no cycle through it has **at least two cycles** in the cut
component. In the initial branches there must be a short
two-attachment piece failing RA2 of more complicated shape,
or a short lens too close along its branch to another passage.
Neither the existence of the central tie nor exclusion of
these remaining configurations follows here.

## How exterior sources pay for a lens

A short lens is too small to supply its interior label under the
conditional Gaussian at either junction. This observation in RA3
also works **along both sides**. Removing the interior from that
label creates no perimeter on the lens sides, since the incident
exterior labels are different from it. Gaussian isoperimetry
therefore forces a large weighted length of other interfaces.
Interactions with this length can pay for the changes of tag on
the lens. Separation along the path bounds what it costs to use
these interactions even when the other interfaces belong to the
three paths themselves. No spatial separation is assumed.

We use the paths constructed in
[RA3](THREE_CELL_REJOINING_ARMS.md#reading-the-test-from-the-graph-ra3).
The root is trivalent by [RT1](THREE_CELL_RECEIVER_TRANSFER.md).
Each branch follows ordinary stretches, choosing independently
and fairly between two edge-disjoint routes in each passage.
At its first branching it has a final choice between two
edge-disjoint continuations to boundary leaves. Different
branches use disjoint parts of the graph. Every full choice
reaches length 21. In particular these paths need no global
connectivity assumption on the cells. On a two-edge lens the
two routes are its two sides, each of one tag. Its incident
bridges lead out of the Jordan domain toward the cut on both
sides, so the common label of the two sides is on the inside.

Mark only the ordinary stretches. Use the stopping convention
of RA2, stopping at 20 on ordinary stretches, finishing a
passage entered before 20 up to a cap of 21, and continuing
a final split entered before 20 to 21. A short lens entered
at length \(a<20\) is called active. Use one exception to
stopping. If a final split follows that lens in less than
\(5.5h\) of ordinary length, continue through the split to
21 even if 20 has already been reached. The split is then
at length below \(20+10.5h<20.1\). Call this the terminal
case. The estimates for other short lenses use ordinary
length \(5.5h\) on each side. If the branch ends at a leaf
there is more than enough length after an active lens.

By [UC1](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md) the start of
each lens, being a distinct triple tie, lies outside radius
\(.1-5.2h/r\). Hence \(a>7h\), also for a full path choice
that would have stopped before this lens. This proves the
required incoming length automatically for a first passage.
Thus LP2 implies LP1. Indeed a single cycle off the root
either occurs at or beyond branching, or it is a two-bridge
piece with distinct attachments. In the latter case its
only vertices are the attachments, since every other cycle
vertex would have an extra incident edge and hence an
additional bridge. Its two sides either pass RA2 or form
one of the short lenses just described.

## The surface amount needed for rigidity

Use the positive functional of [OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md).
For actual ordered points \(x,y\) its scaled density is
\(hc(x,y)K(x,y)\) against arclength, with \(K\) the planar
joint Gaussian density and \(c=2\) for equal tags, \(1/2\)
otherwise. For each realized triple the reference densities
are \(hc_{ij}J_{ij}(s,t)\) on straight regular rays, with
\(c_{ii}=2,\ c_{ij}=1/2\) for \(i\ne j\). Write \(J_d=J_{ii}\).
Let \(\zeta=\log(K/J_{ij})\). We will pay in expectation for
the linear comparison \(hc_{ij}J_{ij}(1+\zeta)\) on all
selected pairs, retaining
\[
 Q=H+.04E .
\]
Here \(H\) is the exponential remainder on marked pairs
**on the same arm** and \(E\) the full actual scaled interaction
on all pairs not both marked, including absent points.

We first verify that this smaller reserve suffices. By the
[RA1 allocation argument](THREE_CELL_REJOINING_ARMS.md#allocating-the-actual-interaction)
and OA2 the expected comparison gives one triple satisfying
RA (2), where \(G\) is the integrated radial defect of the
three paths. Thus \(G<.00007,\ Q<.0000083\).
In the recovery proof only same-arm remainders are used.
Tripling the coefficients of RA (3) gives \(13800,42000,72000\)
at \(2.35,7,12\). At the first radius the strip half-width
can be taken to be .12 by [FR (2)](THREE_CELL_FINITE_ARM_RIGIDITY.md#truncating-the-surface-comparison):
use \(2\sqrt{G/\phi(2.37)}+6G\) and \(\sqrt{6G/.1}\)
as sine bounds on the two parameter ranges. This still
gives direction separation above .67 by the same mass test.

In the notation of [FR (5)–(9)](THREE_CELL_FINITE_ARM_RIGIDITY.md#cancellation-and-the-diagonal-reserve)
take \(X=\max(|p|,10^{-27})\), \(x=\sqrt G/X,\ y=Q/X^2\).
The normalized width error now satisfies
\(d_0\le .016x^2+.84y+.001\), using \(X\le.00002\)
and retaining the FR1 allowance \(2000000\) at radius 12.
Substitution in FR (6) gives
\[
 .108x^2+.426y\le1+2.24x,\qquad x<22,\quad y<30,\quad d_0<54.
\]
Thus FR (8) and the centered error \(.18\sqrt G\) hold unchanged.
The marginal means in [UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md#exact-marginal-and-its-two-moments)
satisfy \(z-m\le2\phi(0)(h/r)(.158)<.0011\), so the constant
.016 in FR (9) is replaced by .0003. This yields
\[
 .107x^2+.66y\le .0024+.064x,\qquad
 x<1,\quad y<.019,\quad A_0<9 .
\]
The omitted diagonal cost of RA1 is at most
\(3(80000)Q|p|^2<10^{-5}|p|^2\) when \(|p|=X\).
The same strict diagonal contradiction and FR3 now give
rigidity. This establishes the sufficiency of the stated
expected payment.

## Cost of a short passage

On marked pairs keep the actual coefficient. On a pair with
an unmarked selected point we can use \(2(.96)c\) per unit
probability of selection, since that probability is at most
\(1/2\) and \(.04E\) is reserved. The marked status of each
edge when selected is fixed. With available coefficient
\(b\), use the tangent
\[
 bK\ge c_{ij}J_{ij}\big[1+\zeta+\log(b/c_{ij})\big].
\]
This covers RA2 unchanged on its qualifying passages.
Across arms the logarithm is nonnegative. On an individual
constant-tag route the self-square gain, including \(c_{ii}\),
is at least \(2\log(3.84)>2.68\). The loss against the
rest of its arm in either order is at most
\(2\log(2/.96)<1.47\). As in RA (4), losses between distinct
passages can safely be charged to both.

Condition on reaching a lens at \(a<20\), before choosing a
side. Write its lengths as \(lh,mh\) with \(l\le m\),
\(L=l+m<5\). Measure gains in units \(h\phi(a)/(2\pi)\).
For \(c_0=.17\) set
\[
 M(u)=\frac{1-e^{-c_0u}}{c_0},\quad
 C(u)=2[u\bar\Phi(u)+\phi(0)-\phi(u)]+.0019u,\quad
 D(u)=2.68M(u)-5.62C(u).
\]
Here \(\phi,\Phi\) are the standard normal density and cdf.
On the interval \([a,a+uh]\) the marginal mass relative
to \(h\phi(a)\) is at least \(M(u)\) since \(21h<.17\).
The one-way exit mass relative to this same unit is at most
\(C(u)\). Indeed condition on \(s=a+ht\) and bound its
density by \(\phi(a)\). The two tails are
\[
 \bar\Phi(t-\delta)+\bar\Phi(u-t+\delta),\qquad
 \delta=(1-r)s/h\le .085 .
\]
Replace \(\delta\) by \((1-r)a/h\), at cost at most
\(5(1-r)\phi(0)\) per unit \(t\), since only the first
tail can increase with the shift. After reversing the
second integral the linear shift terms cancel. The second
derivative bound \(\phi(1)\) costs at most \(.085^2\phi(1)\)
per unit. The sum of both errors is below .0019.
This proves the bound, since \(2\pi hJ_d\) is the correlated
scalar density. Subtract the exits from the marginal to
obtain the self-square and charge both orders of the
remaining loss. The resulting lower bound is \(D(u)\).

We can also use the actual pairs **between** the two sides,
which are never selected together. After the reserve their
two orders supply at least
\[
 B(l,m)=.38\,lm\exp[-c_0l-(L/2+.085)^2/2].
\]
Indeed orient the first point on the shorter side and use
symmetry. The two points are at distance at most \(Lh/2\)
by the shorter path around the curve. For the first point
\(\phi_2(x)\ge .999\phi(0)\phi(a)e^{-c_0l}\), by the path
length and \(|p|\le .00002\). The conditional argument
has norm at most \(L/2+.085\), since \((1-r)|x|/h<.085\).
The coefficient is at least \(.96(.999)\phi(0)>.38\)
including the two orders and the tag coefficient \(1/2\).
Use this payment only with the probability of activity.
The balance so far is at least
\[
                  V(l,m)=\tfrac12[D(l)+D(m)]+B(l,m).           \tag{1}
\]

### If the next branching is very close

At a terminal split at \(d\le20.1\), the final interval
\([d,21]\) can have all three tags. Its self gain is at least
\(2\log(.96)+2\log(4)/3>.84\) by the positive semidefinite
tag estimate in RA2. Its marginal in units \(h\phi(d)\)
is above \(5.88\), by
\(\bar\Phi(d)\ge\phi(d)/(d+1)\) and
\(\bar\Phi(21)\le\phi(21)/21\).
Its one-way exits in the same units are below .446 by
the RA2 boundary bound \(.445h(\phi(d)+\phi(21))\).
Thus the gain exceeds \(3.25\) in units \(h\phi(d)/(2\pi)\).
For a route of length \(uh\) the ratio \(\phi(d)/\phi(a)\)
is at least \(e^{-c_0(u+5.5)}\).
The terminal comparison needed is
\[
 V(l,m)+\tfrac{3.25}2
        [e^{-c_0(l+5.5)}+e^{-c_0(m+5.5)}]>0 .                \tag{2}
\]
Only the last lens on that branch can use this payment.

## The perimeter payment in the remaining case

Use a patch consisting of both lens sides and the \(2h\)
of ordinary path immediately before and after the lens.
These are physical pieces, including points beyond a
comparison stop if necessary. Patches for different lenses
are disjoint up to endpoints by the assumed spacing.
Let \(k\) be the interior label and \(F\) the part of \(A_k\)
outside the closed Jordan domain of this lens. Its reduced
boundary consists, up to length zero, of actual \(k\)-interfaces
off the lens. In particular removing anything inside the
curve contributes no new boundary along either open side,
since the exterior trace there is another label.

Put \(q=.331-L^2/(8\pi^2)>0,\ z=-\Phi^{-1}(q)\).
For a receiver \(x\) on either side or endpoint the conditional
probability of \(F\) under \(N(rx,h^2I)\) lies in \([q,1-q]\).
Indeed both incident labels have probability above .331 by
[JA3](THREE_CELL_JUNCTION_ARCLENGTH.md#the-initial-cost-at-a-junction).
The entire removed area is at most \(L^2h^2/(4\pi)\)
by planar isoperimetry, and the maximum conditional density is
\(1/(2\pi h^2)\). At a point of the ordinary patch at
arclength \(th\) from its adjacent endpoint the interval
widens to \([\Phi(-z-t),\Phi(z+t)]\). This follows by sorting
the Gaussian density ratio along the shift, whose size in
standard deviations is at most \(t\), and applying the same
bound to the complement.

Let \(g_x\) be this conditional planar density. Gaussian
isoperimetry gives
\[
 h\int_{\partial^*F}g_x(y)\,d\mathcal H^1(y)
       \ge \phi(0)e^{-(z+t)^2/2},                             \tag{3}
\]
with \(t=0\) on both sides. For the input see
[Borell, The Brunn–Minkowski inequality in Gauss space, Theorem 3.1](https://dornsife.usc.edu/sergey-lototsky/wp-content/uploads/sites/211/2023/06/Borell-Subspace-original.pdf).
After centering and rescaling, apply the enlargement inequality
to the closed union of the relevant face closures truncated by
a generic large circle. Its outer derivative at zero is the
Gaussian perimeter, by the one-sided strips along the finitely
many smooth arcs. One can first remove tiny disks around the
vertices, whose circular costs tend to zero. The truncating
circle cost tends to zero as its radius tends to infinity.
This gives the perimeter form for the locally finite graph,
with the assertion immediate if the integral diverges.

Take .94 of the actual interaction with **first point on this
patch** and second point on \(\partial^* F\), weighted by the
probability that the lens is active. Only this order is used.
The tag coefficient is at least \(1/2\). For each active
history the first density on the incoming stretch is at least
\(.999\phi(0)\phi(a)\). On either side at distance \(th\)
from the start the additional factor \(e^{-c_0t}\) suffices,
and on the outgoing stretch use \(e^{-c_0(l+t)}\) by using
the shorter side to reach it. Apply (3) and
\(K(x,y)=\phi_2(x)g_x(y)\). So in the units of (1)
the expected payment per active history is at least
\[
 \begin{split}
 R(l,m)&=.469\big[(M(l)+M(m))e^{-z^2/2}
                      +I(z,0)+e^{-c_0l}I(z,c_0)\big],\\
 I(z,b)&=\int_0^2 e^{-(z+t)^2/2-bt}\,dt .                    \tag{4}
 \end{split}
\]
The bound is integrated against the active histories with
their own factors \(h\phi(a)/(2\pi)\). It need not hold in
the units of an arbitrarily selected inactive history.

### Accounting for interactions already used on paths

For a fixed patch let \(P_*\) be its activation probability.
A charged ordered pair belongs to just one such charge,
even when the second point lies in another patch.
It is never a pair between the two sides of one lens.
A selected charged pair cannot be marked on the same arm,
since that arm's ordinary tag omits \(k\). Hence the full
same-arm marked remainder is preserved.

To justify the payment reduce the previously allocated
comparison coefficient on these ordered pairs by the factor
\(1-(.94/.96)P_*\), leaving the \(.04E\) reserve intact.
Indeed on a pair with an unmarked point when selected the
expected comparison cost before reduction is at most .96
times the actual one. The reduction and any unused cost
therefore leave at least \(.94P_*\) after the reserve.
For a pair marked whenever selected with probability \(b\)
of joint selection, the total used after the reduction is at
most
\[
 .04(1-b)+b(1-(.94/.96)P_*)\le 1-.94P_* .
\]
This covers absent points as well. On each selected charged
pair the additional tangent loss relative to \(hJ_{ij}\)
is at most \(2P_*\log(48)<8P_*\) by concavity of the log
between activation probabilities zero and one.

We bound the reference mass affected. For a full choice of
routes let \(a\) denote the arclength to the lens before
stopping, also defined if the comparison stopped earlier.
Any selected patch parameter \(s\) lies in \([a-2h,a+7h]\)
and \(s\ge5h\). If its charged partner belongs to the same
arm, the partner must lie on another passage or on a final
continuation. It is at least \(3.5h\) away in parameter.
Thus after integrating the second parameter, \(2\pi hJ_d\)
contributes at most
\(2\bar\Phi(3.5-.085)\phi(s)\). Each other arm contributes
at most \(\tfrac12 e^{-(5r)^2/2}\phi(s)\), since the
cross-ray kernel is bounded by the kernel for orthogonal
rays, whose positive half-line marginal in these units is
\(\tfrac12 e^{-(rs/h)^2/2}\phi(s)\).

If any patch point is selected, \(a\le21+2h\) and
\(\phi(s)\le e^{2c_0}\phi(a)\), using
\(h(21+2h)<.17\). Otherwise the charge to the selected
comparison is zero. Activity is exactly \(a<20\), so
\(P_*\mathbb E\phi(a)\le\mathbb E[1_{\{a<20\}}\phi(a)]\)
by monotonicity. Consequently the additional loss in our
units per active history, after averaging, is at most
\[
 8\cdot9\,e^{2c_0}\big[2\bar\Phi(3.5-.085)+e^{-(5r)^2/2}\big]
 <.08 .                                                       \tag{5}
\]
The comparison needed in this case is
\[
                         V(l,m)+R(l,m)>.08 .                  \tag{6}
\]

## Checking the two length inequalities

Run the [directed scalar checker](check_three_cell_lens_perimeter.py)
in the repository Python environment with assertions enabled.
It verifies (2) and (6) on \(0\le l\le m,\ l+m\le5\),
including the limiting zero lengths. It covers the triangle
by 251001 ordered boxes of side \(1/200\), retaining every
box whose lower corner has sum at most five and intersecting
with the triangle. In \(D\) take the lower endpoint for
the increasing \(M\) and the upper for the increasing \(C\).
In \(B\) take lower endpoints in the product and upper
endpoints for the lengths in the negative exponent. In \(R\)
take the upper sum capped at five for \(z\), since the
perimeter bounds decrease with \(z\), and complete the square
in \(I\). Take upper endpoints in the terminal exponentials.
These bounds use directed ball arithmetic throughout.

The two strictly positive comparisons pay for every active
short lens in expectation. All other passages retain the RA2
estimates, with the terminal contribution used just once.
The smaller-reserve argument therefore proves LP2 and LP1.
This is an internal analytic proof with checked scalar margins.
It leaves open the simultaneous treatment of closely spaced
passages and cycles through the central tie.
