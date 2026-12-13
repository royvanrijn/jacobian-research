# Two internal triple junctions on a Gaussian branch

Let \(A\) be a balanced planar Gaussian three-cell maximizer,
\(0<r<1\), \(h=\sqrt{1-r^2}\le .008\). Suppose
\[
 S'_r(A)\le S'_r(T),\qquad W_A\le W_T,\qquad
 p\text{ an adjusted triple tie},\quad |p|\le .00002 .
\]
Here \(T\) is the simplex, the derivative holds the partition
fixed and \(W_A=2N_A(\arccos r)-N_A(2\arccos r)\), where
\(N_A(t)=1-S_{\cos t}(A)\). The comparisons hold at the
[minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests).
Use the component of \(p\) cut transversely at a generic radius in
\((21.1,22)\). Assume no cycle of this component passes through
\(p\). In the [RA3 bridge tree](THREE_CELL_REJOINING_ARMS.md#reading-the-test-from-the-graph-ra3)
test only the pieces with two bridges at distinct attachments
on each initial branch before first further branching. Call
them passages.

**NP1.** If each passage either has no trivalent vertex away
from its attachments or consists of exactly four vertices,
all trivalent, then \(A\) is the simplex up to the usual
symmetries and null sets. The four-vertex passages may have
arbitrary lengths and occur in arbitrary number and order
alongside the [lens chains of LCH1](THREE_CELL_LENS_CHAINS.md).
In particular, if all vertices in the tested passages are
trivalent, a nonsimplex witness requires at least **four**
trivalent vertices besides the attachments in one passage.
This follows by parity of the sum of degrees in each piece.

The argument also allows the long passages below. It does
not settle pieces combining extra trivalent and four-valent
vertices in general, more complicated trivalent pieces,
cycles through the distinguished tie, or entry of a tie into
the required central disk. It gives no new unrestricted
correlation interval.

## Enumeration with labels

Let \(P,Q\) be the attachments, \(R,S\) the two other
vertices and \(ij\) the incoming and outgoing tag. A tag is
the unordered pair of labels on the sides of an edge. At
each trivalent vertex all three tags occur by [G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions).
Close the stubs by an exterior \(ij\) edge from \(Q\) to \(P\).
Such an arc exists since the two outside subtrees reach the
cut. Each tag is now a perfect matching. In the notation
\[
       0=PQ|RS,\quad 1=PR|QS,\quad 2=PS|QR,
\]
the \(ij\) matching is 0. Here are all possibilities for the
ordered pair of matchings \(ik,jk\).

| Matchings | Outcome |
| --- | --- |
| \(0,0\) | Disconnected |
| \(1,1\) or \(2,2\) | Removing the closing edge leaves \(RS\) a bridge |
| \(1,2\) or \(2,1\) | The completed graph is \(K_4\). Its four triangular faces are pairwise adjacent, impossible with three labels |
| \(0,1\), \(0,2\), \(1,0\), \(2,0\) | One configuration up to label exchange, swapping \(R,S\) and reflection |

Indeed the faces here refer to local traces along the embedded
graph. Any other components can be avoided in a sufficiently
thin neighborhood. At each corner the label is the unique
intersection of its two tags. The added edge records the two
exterior sectors of RA3. Equivalently enumerate the two cyclic
orders at each vertex and require four facial walks with
constant corner labels. The [checker](check_three_cell_nested_passages.py)
finds precisely two reflected rotations for each surviving
pair of matchings.

In case \(0,1\) there is a direct edge \(PQ\) of tag \(ik\),
a path \(P,R,S,Q\) with tags \(jk,ik,jk\), and another edge
\(RS\) of tag \(ij\). The first two routes enclose a
quadrilateral with trace \(k\) inside. The two \(RS\) edges
enclose a digon with trace \(i\) inside. This is forced by
the exterior labels \(i,j\) and the corners. The digon lies
outside the quadrilateral. Its length is unrestricted.

**The comparison uses just the quadrilateral.** Removing its
interior from label \(k\) leaves neither route on the new
boundary. All its edges have one of two tags. This permits a
single positive quadratic form on the whole boundary even
though the indirect route changes tags twice. The unused
\(ij\) edge remains available for the general surface reserve.

## A stronger forbidden interval from the exterior (NP2)

Write \(b=h/\sqrt r\), \(\phi,\Phi\) for the scalar normal
density and cdf, \(f=\phi(0)\), and \(Q_0=1-\Phi\).
Consider any piecewise regular Jordan interface \(\Gamma\)
in \(B_{22}\) with common interior trace \(k\). Write \(L\)
for its length divided by \(b\). For any balanced planar
maximizer at \(h\le .008\), even without the two comparisons
or central tie, we have
\[
                     L\notin[2.299,5].                       \tag{1}
\]
In particular its physical length is below \(2.30h\) or above
\(5h\). Only the part up to 3 needs proof by [MP1](THREE_CELL_MIXED_PASSAGES.md#a-forbidden-range-for-closed-boundaries-mp1).

Use \(d\sigma=d\mathcal H^1/b\), \(m\) the arclength centroid
and \(V=(L/(2\pi))^2\). Periodic Wirtinger gives mean squared
distance from \(m\) at most \(b^2 V\). Put \(F=A_k\) off the
closed Jordan domain, empty inside. At each boundary point
\(U_k=T_r1_{A_k}\) and \(1-U_k\) are above .331 by
[JA3](THREE_CELL_JUNCTION_ARCLENGTH.md#the-initial-cost-at-a-junction).
At \(m\) their loss relative to their boundary averages is
at most \(\phi(1)r V\) by Taylor expansion and the directional
second derivative bound \(2\phi(1)r^2/h^2\). The removed area
is at most \(b^2L^2/(4\pi)\), so a centered disk of equal area
bounds its conditional mass by \(1-e^{-V/(2r)}\). Thus \(F,F^c\)
each have mass at least
\[
 q=.331-.243V-1+e^{-.501 V}
\]
under \(N(rm,h^2I)\). Moving the center to \(m\) costs at
most .09 standard deviations. Narrowing to standard deviation
\(b/\sqrt{2.002}\) then gives mass at least
\[
 q_*=\Phi(\Phi^{-1}(q)-.09)^{2.002}
\]
for both sets. For the shift sort the likelihood ratio along
the shift, and for narrowing take the exterior of a centered
disk, using the planar radial tail and \(2.002r\le2.002\).

Test [JA6](THREE_CELL_JUNCTION_ARCLENGTH.md#two-arms-from-the-same-small-region)
on \(\Gamma\) and the exterior \(k\)-interfaces \(\partial^*F\)
with amplitude 1 on \(\Gamma\). The tag matrix oriented toward
\(k\) dominates the constant matrix \(3/4\) on the **combined**
test, as in [LCH2](THREE_CELL_LENS_CHAINS.md#collective-flux-and-weighted-area-lch2).
At an exterior point \(y\), \(z=|y-m|/b\), the cross term
before doubling and multiplying by its amplitude is at least
\[
       A(y)=\tfrac34 f L e^{-(V+z^2)/2}
\]
by Jensen. The local coefficient there is at most
\(W(y)=1.01 e^{.001z^2}\), since the normalized gradient is
at most one and \(|y|^2\le2|m|^2+2b^2z^2\).
Use amplitude \(A/W\) on compact truncations of \(\partial^*F\),
drop the nonnegative exterior square and exhaust the plane.
The net extra lower bound is \(\int A^2/W\,d\sigma\).
This use of the exterior does not require the surface
allocation below.

By the [Gaussian perimeter inequality LP (3)](THREE_CELL_LENS_PERIMETER.md#the-perimeter-payment-in-the-remaining-case)
at the narrower width, and MP (1) and the periodic mean
chord estimate on \(\Gamma\), we obtain
\[
 1.004(.5+.923L/(4\pi))\ \ge\
 .75 f L e^{-V}I_0(V)
 +\frac{(.75)^2 f L}{1.01\sqrt{2.002}}\,
                     e^{-V-\Phi^{-1}(q_*)^2/2}.              \tag{2}
\]
Here \(I_0\) is the modified Bessel function. The checker
contradicts (2) on \([2.299,3]\), proving (1).

## Path comparison and corrected normalization (NP3)

We give the common route estimate used by RA2, MP2 and NP1.
It replaces a faulty logarithmic gain. With fair choice and
.04 reserve the available coefficient on an equal-tag square
is 3.84, **relative to a same-ray coefficient of 2**.
Its logarithmic gain would be \(2\log(3.84/2)\). Omitting
the division by 2 overstated that gain by \(2\log 2\).
The three-tag length test based on that calculation is
withdrawn. We work directly with the weighted arclength
kernel, preserving the correlations between the two routes.

Use [RA1](THREE_CELL_REJOINING_ARMS.md#allocating-the-actual-interaction)
and the [smaller reserve and recovery of LP](THREE_CELL_LENS_PERIMETER.md#the-surface-amount-needed-for-rigidity).
Keep \(H+.04E\) with the full same-arm marked remainder and
.04 of all actual interactions not both marked. The scaled
actual density against physical arclength is
\[
 c(x,y)w(x)w(y)G_b(|x-y|),\qquad
 w(x)=e^{-|x|^2/(2(1+r))},\quad G_b(t)=\phi(t/b)/b,
\]
with \(c=2\) for equal tags and \(1/2\) otherwise. Mark only
ordinary stretches with the original ordered sides. Retain
the marked comparison on same-arm marked pairs. On other
same-arm pairs it suffices to cover
\(2w_s w_t G_b(s-t)\), where \(w_s=w(x(s))\) on the chosen
path parametrized by arclength from \(p\). Indeed divide by
the straight untagged density and use \(e^M\ge1+M\) with
the chord gain dropped, exactly as in [BA1](THREE_CELL_BRANCHING_ARMS.md#recovering-the-frame-before-the-first-split).
Use the full linear comparison on different arms.

Lengths used in the next estimates are in units of \(b\).
The common factor \(b\) in surface integrals is suppressed.
The log weight is \(\kappa=.085\) Lipschitz on the selected
paths in these units. Each initial branch may use ordinary
stretches and any sequence of the following passages.

* A short passage has two routes bounding a Jordan domain
  with common interior trace \(k\), the missing label of the
  ordinary stretches, and perimeter at most \(2.30h\) in
  physical units. The short comparison is proved below.
* A long passage has two edge-disjoint simple routes.
  One may use a pair of combined physical length at least
  \(5h\) using at most two tags in union, with one route
  constant-tag. Alternatively each route may use at most two
  tags and have physical length at least \(10h\).
  In the absence of patch charges on this arm the latter
  lengths may be \(6h\).
* At a terminal split use two edge-disjoint continuations to
  length 21, each with at most two tags.

As in RA3 all choices must give embedded triples and different
pieces use disjoint edges. At a branching piece the terminal
routes can be chosen by following the exterior walk from the
incoming stub in the two directions to the first outgoing
stubs. Both walks keep their respective adjacent labels.
They are edge-disjoint since each edge of the piece is on
a cycle and the outgoing stubs are distinct. Erase loops.
In the two disjoint outgoing subtrees continue to a cut leaf
keeping that label. Indeed in the subgraph of edges containing
that label all interior degrees are even. The incoming bridge
has to be paired with a cut leaf by parity. The same exterior
walk argument gives two routes of at most two tags each
between distinct attachments in a returning piece.

Take the shorter short route. Choose long routes independently,
fairly except for the bias specified below. Stop at physical
length 20 outside passages. Finish any passage entered before
20 unless that route would end after 21, in which case stop
on it at 20.5. A terminal continuation entered before 20
goes to 21. These choices lie within the RA1 recovery range.

### Costs at the ends

Use at most .958 of the interaction from each short patch
point to the remaining \(k\)-interfaces as specified below.
For a pair between the patch and a long or terminal route on
this arm divide this charge equally between the two orders
using symmetry. Only the patch point can start it. After
the .04 reserve at least \(.48c\ge.24\) per order remains.
For a route chosen with probability \(p_i\) of at least .2
we can thus allocate \(.24/p_i\) per unit probability to each
order. For two distinct long intervals use the larger of the
two allocations, since both choices are required. The total
loss in both orders after multiplying by \(p_i\) is bounded
by \(4p_i-.48\) times one-way weighted mass. Counting a loss
at both intervals is safe. Without patches use \(4p_i-.96\)
for fair choice.

Between two non-long points separated by a long interval
use coefficient at least \(.96/2=.48\) if either is unmarked.
Thus both orders lose at most 3.04 per unit one-way mass.
Charge each intervening interval. This uses that ordinary
points and short routes of the same family never lie on
the remaining \(k\)-boundary. The separate group allowance
below handles the exception between different families.

For an interval of length \(u\) define
\[
 P=\int_0^\infty t e^{\kappa t}\phi(t)\,dt<.445,\qquad
 R(u)=\int_u^\infty(t-u)e^{\kappa t}\phi(t)\,dt .
\]
At either end with weight \(w_*\), the mass from inside
across that end is at most \(w_*^2(P-R(u))\), by integrating
over distances \(x\in[0,u]\), \(y\ge0\) with argument \(x+y\).
The straddling mass is at most \(w_*^2 R(u)\) at either end,
so take the average of these bounds. Thus the charge at
each end, divided by \(w_*^2\), is at most
\[
 (4p_i-.48)(P-R(u))+1.52p_i R(u)
 \le (4p_i-.48)P .                                            \tag{3}
\]
For fair choice it is \(1.52P-.76R(u)\) or, without patches,
at most \(1.04P\). The bounds are conditional on reaching
the piece. The chosen lengths and endpoint positions are
fixed before the choice and the estimates dominate any
possible subsequent path.

### Two routes of total length between 4.99 and 9

Use fair choice. When the union uses at most two tags its
quadratic form dominates the constant coefficient \(5/4\)
by [BA (3)](THREE_CELL_BRANCHING_ARMS.md#a-surface-surplus-independent-of-later-switches).
Apply this on both routes together, including products of
alternatives never selected together. After the reserve this
leaves coefficient 1.2 on their union. Parametrize the closed
walk of total length \(l\) by traversing one route and returning
along the other. The periodic chord bound only needs unit speed,
so shared vertices are harmless. With \(w_g\) the geometric
mean of \(w\) on this walk, Jensen at each shift gives at least
\[
        1.2 w_g^2 l F(l),\qquad
 F(l)= f l e^{-(l/(2\pi))^2} I_0((l/(2\pi))^2).
\]
Indeed the mean log product is \(2\log w_g\) at every shift.

For a route of length \(u\), the expected target for its
square has coefficient 1. By \(2w_s w_t\le w_s^2+w_t^2\)
it is at most the integral of \(w^2\) along it minus, at
each end,
\[
 w_*^2 H(u),\qquad H(u)=\int_0^u e^{-2\kappa t}Q_0(t)\,dt .
\]
We have \(H(u)+.76R(u)\ge .33\). Indeed the sign of its
derivative is the sign of
\(e^{-2\kappa u}Q_0(u)/\int_u^\infty e^{\kappa t}\phi(t)dt-.76\),
a decreasing expression by conditional averaging. At zero
use \(.76P\), and at infinity use
\((1/2-e^{2\kappa^2}Q_0(2\kappa))/(2\kappa)\).

The range of \(\log w\) on the walk is at most \(\kappa l/2\).
Thus the integral of \(w^2\) is at most
\(l w_g^2 e^{\kappa^2 l^2/8}\) by the bounded-variable
exponential moment bound. For clarity, the second derivative
of the log moment generating function is a tilted variance,
at most a quarter of the squared range. Integrate twice.
Each endpoint weight squared is at most \(w_g^2 e^{\kappa l/2}\)
by averaging the shorter distance around the walk. Combining
both alternatives at each end in (3) leaves at most
\(3.04P-.66<.695\) times the squared endpoint weight.
The directed inequality
\[
 l[1.2F(l)-e^{\kappa^2 l^2/8}]>1.39 e^{\kappa l/2}
                  \quad(4.99\le l\le9)                      \tag{4}
\]
therefore suffices. Physical length \(5h\) exceeds \(4.99b\).

### Longer routes and final continuations

A route using one or two tags has available self coefficient
\(1.92\) or \(1.2\), respectively, before choosing. Apply
BA (3) on the individual square. Subtract \(2p_i\) to get
its surplus coefficient. The untagged square on a route of
length at least \(u\) supplies at each end at least \(w_*^2 X(u)\),
where
\[
 X(u)=\int_0^{u/2}e^{-2\kappa t}
       [\Phi(t)+\Phi(u-t)-1-\kappa^2/2]\,dt .
\]
Indeed \(w_s w_t\ge(w_s^2+w_t^2)(1-\kappa^2(s-t)^2/2)/2\)
by the log slope and \(\operatorname{sech} x\ge1-x^2/2\).
The latter follows by bounding the second derivative below
by \(-1\). Bound the subtracted second moment by one on
the full line. Use the first and last half intervals of
length \(u/2\) in the remaining row integral. Its bracket is
positive for all lengths used here.

For combined length above 9 with a constant route, use these
choices conditional on arrival.

* If a constant route has length at least 4.5 choose fairly.
  Its surplus alone suffices since \(.92X(4.5)>3.04P\).
* Otherwise choose the shorter constant route with probability
  .8. The surplus coefficients are at least .32 and .80.
  If the shorter length is below 3 use \(.80 X(6)>3.04P\).
  Otherwise use \(.32 X(3)+.80 X(4.5)>3.04P\).

If each route has physical length at least \(10h\) and at
most two tags, choose fairly. At each end the two surpluses
give at least \(.4X(9.99)\) times its squared weight.
Between the two routes the two orders add at least .96 times
the integral on \(s,t\ge0,\ s+t\le2\) of
\(e^{-\kappa(s+t)}\phi(s+t)\) in the same units. This integral
exceeds .24. The sum exceeds \(3.04P\). Without patches
\(.4X(5.99)+.96(.24)>2.08P\) suffices for \(6h\).

For terminal intervals, fair choice and \(.2X(50)>1.52P\)
work separately at each end, even with no shared exit.
If a returning route is truncated, its retained length exceeds
50, and each truncated end pays its own cost by this same
estimate for fair choice or by \(.80 X(50)>3.04P\) for a
biased long alternative. At a common start use the preceding
two-route estimates as usual. If only one route is truncated,
the other route's exit can use the unused last \(5b\) of the
full truncated alternative at their common physical exit.
It is disjoint from the retained part by the 20.5 cutoff.
After the reserve its square has coefficient at least 1.2.
Here the slope bound is .089 on \(B_{22}\). Use the same
one-end estimate \(1.2 X_{.089}(5)>3.04P\), replacing
\(\kappa\) by .089 in \(X\). These extra pairs are never
on a short patch. All comparisons use conditional expectations,
so a route that is never reached needs no payment.

## Short boundaries with changes of tag

On a branch of NP1 use the two routes of the quadrilateral
or of each lens in the LCH1 decomposition. Their bounded
interiors are pairwise disjoint. Both routes consist of
\(k\)-interfaces, where \(k\) is the same missing label
along that branch. By (1) each boundary either passes the
long test with combined length at least \(5h\), or has
physical perimeter at most \(2.30h\). We now prove the short
estimate without any constancy assumption on the two tags.

Remove all short interiors on this branch together from
\(A_k\), leaving \(F\). Use [LCH2](THREE_CELL_LENS_CHAINS.md#collective-flux-and-weighted-area-lch2)
with \(L=2.30\) in its proof. The total removed probability
under any \(N(y,h^2I)\) is at most
\[
 \frac{e^{L^2/32}}{8\pi^2 r}
 \frac{1.004 L(.5+.923L/(4\pi))}{(3/4)^2 f}
       <.331-Q_0(z),\qquad z=.746 .
\]
This estimate concerns only the short \(k\) domains. In the
four-vertex case there is no need to remove the digon.
By JA3 and the halfspace shift argument in LP (3), a receiver
on either route or at an ordinary point within \(th\) of
an adjacent endpoint has conditional perimeter of \(F\)
at least \(f e^{-(z+t)^2/2}/h\), using \(t=0\) on the routes.

Use the [CP patch](THREE_CELL_CLUSTER_PERIMETER.md#where-to-take-the-exterior-interaction)
of both short routes and ordinary stretches within \(2h\) of
an adjacent short passage, stopping at long intervals. Charge
.958 from such first points toward \(\partial^* F\). The
latter uses no ordinary or short route of this branch. On
different arms apply the CP tangent with discount \(1/500\)
when the first point makes this charge. This fits since
\(.96/500<.002\), and for marked-pair probability \(b_0\)
we have \(.04(1-b_0)+b_0/500\le1-.958\).
Before discount, unmarked coefficients need only .96 of
the actual coefficient per unit probability on different
arms, regardless of biased choices. A base loss can occur only
when neither endpoint requires a random choice, since every
specified random route has probability at most .8. Charge
this loss to an unmarked deterministic endpoint as in CP.
In the units of CP (6) the cross-arm cost per selected patch
point is bounded by
\[
 3.16 e^{-(5r)^2/2} w_s^2/.995
       <(.479\sqrt r-\eta)e^{-(z+2)^2/2}w_s^2,\quad \eta=.478 .
\]
Indeed \(\log(500)/2+.042<3.16\), and [UC1](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md)
puts each endpoint beyond \(7h\) from \(p\). Ordinary patch
points start beyond \(5h\). The chosen short route starts
beyond \(7h\). As in CP the payment is made on physical
patches and any selected subset can be used in expectation.
Only the charges in (3) are needed on the same arm at long
intervals.

### Keeping the whole short square

Take a remaining interval \(I\) between long routes.
Use physical parameters here. Let \(U\) be the union of
the chosen short sides \(J\), \(V_D=w1_D\) along the path,
and \(K_b\) convolution with \(G_b\), extending by zero.
Each \(J\) has length \(uh\), \(0<u\le1.15\).
Any two points of its closed boundary have weight ratio
at least \(a=.906\) by the diameter bound \(1.15h\).
Use the entrance and exit maps of [CP](THREE_CELL_CLUSTER_PERIMETER.md#using-both-sides-without-matching-their-lengths).
Against ordinary points the two routes give at least
\(.48(1+a)\), hence a loss at most \(\mu=1.086\) per order.

Apply BA (3) to **all the short boundaries in this interval
together**. After the reserve this gives coefficient 1.2
against the actual untagged kernel. Now restrict that positive
kernel to the maps. Between distinct passages this gives
at least \(C=4.359<1.2(1+a)^2\) relative to \(w_s w_t G_b(s-t)\).
On a single passage of perimeter \(lh\) the two individual
squares give \(1.2(1+a^2)\). Use the entire product across
sides of lengths \(uh,(l-u)h\). Each chord is at most \(lh/2\),
and the weight on the other side is at least \(a\) times
any selected weight. Averaging over the second parameter
of \(J\), the two orders give at least
\(2.4a(l/u-1)e^{-l^2/8}\) in the integrated comparison.
This is at least \(2.4a e^{-u^2/2}\). Indeed its log is
concave in \(l\in[2u,2.30]\), and at the right endpoint
\((2.30/u-1)e^{-2.30^2/8+u^2/2}\) decreases to one
since \(u^2(2.30-u)\le1.15^3<2.30\).
Write \(c(u)=1.2(1+a^2+2a e^{-u^2/2})\).

For the exterior payment match the other route from the
nearer end, as in LCH (4). Here we use only coefficient
\(1/2\) on both sides. The matched distance is at most \(uh\),
so beyond the selected point payment the other side contributes
at least \(\eta e^{-z^2/2-2\kappa u}w_s^2\).
Set
\[
 \psi=V_I 1_{\{d(s,U)\le2h\}}e^{-(z+d(s,U)/h)^2/4},
 \qquad B=C-2+2\mu .
\]
Exactly as in [LCH (5)–(6)](THREE_CELL_LENS_CHAINS.md#the-part-of-the-convolution-square-inside-a-lens),
the net bound is
\[
 B\langle V_U,K_bV_U\rangle-2\mu\langle V_U,K_bV_I\rangle
 +\eta\|\psi\|^2
 +\sum_J\left[\eta e^{-z^2/2-2\kappa u}\|V_J\|^2
 -(C-c(u))_+\langle V_J,K_b V_J\rangle\right].               \tag{5}
\]
Complete the square using \(K=K_{b/\sqrt2}\). The square
\(B\|KV_U-\sqrt{\eta/B}\psi\|^2\) gives on \(J\) at least
\(B(S(u)-\sqrt{\eta/B}e^{-z^2/4})_+^2\|V_J\|^2\),
where \(S(u)\) is the lower row bound in LCH (7). Use its
upper row bound \(R_{\rm row}(u)\) for the debit in (5).

### Distance to the end of the selected side

The remaining two inner products are
\(2\sqrt{B\eta}\langle V_U,K\psi\rangle-2\mu\langle V_U,K_bV_I\rangle\).
Fix a point of \(J\) and a direction, and let \(vh\) be the
distance to the end of \(J\) in that direction. At displacement
\(bx\) the distance to \(U\) in units of \(h\) is at most
\((1.001x-v)_+\). In particular all of the first \(vh\)
has the maximum profile. Define
\[
 D_v(x)=2\sqrt{2B\eta}\,1_{x\le1.99}
  e^{-x^2-(z+(1.001x-v)_+)^2/4}-2\mu e^{-x^2/2},\qquad
 N(v)=\min\left(0,f\int_0^\infty
         \min\{D_v(x)e^{-\kappa x},D_v(x)e^{\kappa x}\}\,dx\right).
\]
The ratio of the positive and negative magnitudes decreases,
so every initial integral is bounded below by \(N(v)\)
including its factor \(f\). The function \(N\) is nonpositive
and increasing. Since the density proportional to \(w_s^2\)
on \(J\) is at most \(e^{2\kappa u}\) times uniform, the
two directions give at least \(2e^{2\kappa u}u^{-1}\int_0^u
N(v)\,dv\) in units of \(\|V_J\|^2\). The checker gives
\[
 \frac{2e^{2\kappa u}}{u}\int_0^u N(v)\,dv+
 \eta e^{-z^2/2-2\kappa u}
 +B(S(u)-\sqrt{\eta/B}e^{-z^2/4})_+^2
 -(C-c(u))_+ R_{\rm row}(u)>.003                            \tag{6}
\]
for the full range \(0<u\le1.15\). This proves the short
comparison including endpoints with arbitrarily little
ordinary stretch. An empty \(U\) has no short cost.

### Other short groups

The [general CP test](THREE_CELL_CLUSTER_PERIMETER.md) for
outer lengths up to \(.2h\) can instead be used on an arm,
including among long routes. Use its own .92 patch and its
within-interval estimates CP (1)–(8), with (3) here covering
the terminal and long routes. For the two short types on
one arm, separate groups of different types by at least
\(8h\) of ordinary stretch and divide that stretch in half.
Use separate removals and stop patches at group boundaries.
For pairs in different groups with neither point long and
at least one short, charge the full missing target in both
orders to a short point. In units \(w_s^2\) the cost is at most
\(8e^{\kappa^2/2}Q_0(4\sqrt r-\kappa)<.001\) by the distance
to the other group. This works even if a long route intervenes.
Two ordinary points require no patch interaction with each
other. All pairs involving long routes still obey (3).
The .001 fits both (6) and CP (8). This proves the group
option without a spacing condition between groups of the
same type, which can be treated together.

Taking expectations now provides the linear comparison and
the smaller reserve for LP recovery. This proves NP3. The
enumeration, (1), and the bridge and lens-chain constructions
give NP1.

## Evidence and scope

Run [check_three_cell_nested_passages.py](check_three_cell_nested_passages.py)
in the repository Python environment with assertions enabled.
For (2) and (4) it uses intervals of length .001 and keeps
the first ten positive Bessel series terms, taking increasing
factors on the left and decreasing ones on the right. It
bounds \(X\) and the two-route triangle integral by lower
sums. For (6) it uses 230 intervals of width .005. For the increasing
mean of \(N\) up to \(u\in[j/200,(j+1)/200]\), bound the
mean at the left endpoint from below by the first \(j\)
left samples for \(j>0\), and \(N(0)\) for \(j=0\).
For each \(N\) it takes 2500 lower panels to 1.99 as in LCH
and integrates the remaining shifted negative tail exactly.
Use the right endpoint for the exponential multiplying the
negative mean and for all other adverse factors, and the left
for the increasing lower row terms. The checker uses Arb
balls. Its rotation-system enumeration is independent of
the scalar bounds. The graph and surface arguments remain
analytic.
