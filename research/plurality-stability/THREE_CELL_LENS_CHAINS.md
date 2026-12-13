# Rigidity through arbitrary chains of Gaussian lenses

Let \(A\) be a balanced planar Gaussian three-cell maximizer at
\(0<r<1\), \(h=\sqrt{1-r^2}\le .008\). Assume
\[
 S'_r(A)\le S'_r(T),\qquad W_A\le W_T,\qquad
 p\text{ an adjusted triple tie},\quad |p|\le .00002 .
\]
Here \(T\) is the simplex, the derivative holds the partition
fixed and \(W_A=2N_A(\arccos r)-N_A(2\arccos r)\) with
\(N_A(t)=1-S_{\cos t}(A)\). The two comparisons are available
at the [minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests).

Cut the jump graph at a generic radius in \((21.1,22)\) about
zero. Assume no cycle of the cut component of \(p\) passes
through \(p\). Use the [RA3 bridge tree](THREE_CELL_REJOINING_ARMS.md#reading-the-test-from-the-graph-ra3).
A passage is a piece with two incident bridges at distinct
attachments on an initial branch before its first further
branching. Ignore pieces with coincident attachments.

**LCH1.** If no passage has a trivalent vertex away from
its two attachments, \(A\) is the simplex up to the usual
symmetries and null sets. In particular all two-edge lens
passages are allowed together with arbitrary ordinary stretches.
There are no length, spacing or count conditions. Four-valent
vertices are allowed. There is no test after first branching,
on other components or outside the cut.

More generally, on each initial branch separately one can
use [MP2](THREE_CELL_MIXED_PASSAGES.md) or require each passage
on the branch to have one of the following properties.

* There is a simple route of the ordinary tag maintaining the
  ordered sides of the incoming and outgoing bridges.
* There are two simple routes from entry to exit with respective
  constant tags \(ik,jk\), where \(ij\) is the ordinary bridge
  tag. Vertices on these routes are permitted.
* It passes the long two-route test of MP2.

Thus under the stated assumptions a nonsimplex maximizer
requires a passage failing the long test with a **trivalent
vertex away from the attachments**. If both attachments are
trivalent, there must be at least two such additional vertices.
[NP1](THREE_CELL_NESTED_PASSAGES.md) handles the smallest
such trivalent passage as well.

The key estimate bounds the total Gaussian mass in the short
lenses by testing stability with a different constant on each
closed boundary. Pairing both sides against the remaining
perimeter then takes advantage of the fact that exactly one of
their tags matches an exterior interface. Finally the part of
a convolution square supported on a single passage improves
the comparison for the longer sides. All three estimates are
uniform in the number of lenses.

## From the graph to a sequence of lenses

Suppose no vertex of the passage away from its attachments
is trivalent. The number of trivalent vertices in the piece is
even, by summing degrees and subtracting the two bridge stubs.
If both attachments are four-valent, follow the ordinary tag
\(ij\) through the piece. It occurs once internally at each
attachment and zero or twice elsewhere. Thus it gives a simple
path, and the ordered sides are preserved by the local description
below. Treat this route as an ordinary stretch.

If both attachments are trivalent, the two non-bridge tags
at each are \(ik,jk\) by RA3. Each four-valent vertex has two
edges of each of two tags. For either \(ik\) or \(jk\), the graph
of that tag therefore has degree one at each attachment and zero
or two elsewhere. It joins them by a simple path. Conversely the
existence of both constant-tag routes forces trivalent attachments
since all three tags occur there.

Here and below use the [local structure at G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions).
At an internal vertex of a constant-tag route the valence
is four. The two tags continue along two tangent graphs with
the same ordering on either side of the vertex. In particular
the ordered sides of a route are preserved and the two routes
can touch but cannot cross.

Join the attachments by an auxiliary simple arc outside the
piece, starting and ending along the bridge stubs. This is
possible by following the two disjoint outside subtrees to
the cut and joining on the circle as in RA3. Together with
the first route this arc gives a Jordan curve. The second
route lies in the closure of one side since there are only
finitely many contacts, all without crossing. View this
closed side on the sphere as a disk. The contacts come in
the same order on both routes. Indeed a subarc of the second
route between successive contacts cuts the disk in two. If
it skips a still unvisited contact between its ends on the
first route, the continuation cannot both visit that contact
and reach the exit without recrossing the subarc or revisiting
an end. The same argument applies from the entry, counting
entry and exit as contacts, and inductively after each
successive contact.

The corresponding subarcs between contacts thus form Jordan
lenses with disjoint interiors. More explicitly, each bounds
the part cut off from the auxiliary arc, with disjoint
boundary intervals on the first route. This is the bounded
side in the plane since the auxiliary arc reaches the cut.
The first lens has \(k\) on the inside by the bridge sectors.
At a shared contact the two cusps of \(k\) lie between the
graphs, so the trace stays \(k\) on the inside throughout.
Interiors from different passages are also disjoint since
the rest of the branch reaches the cut without crossing
either route. Additional interfaces inside a lens do not
affect this trace argument. Any choice of one side per lens
is simple and compatible with the original branches.

Write \(b=h/\sqrt r\), \(f=\phi(0)\), with \(\phi,\Phi\)
the standard scalar Gaussian density and cdf. By
[MP1](THREE_CELL_MIXED_PASSAGES.md#a-forbidden-range-for-closed-boundaries-mp1)
each lens has perimeter less than \(2.9h\) or above \(6.1h\).
In the latter case its two sides pass the long test. Use the
choices of MP2, independently at each long passage or long lens.
In the remaining lenses choose the shorter side, breaking ties
once. If length 20 is reached inside a short lens, finish that
side and stop. This stays below 21. Other stops and terminal
choices are those of MP2. This convention ensures that every
short side used below is complete. Pieces with a through route
of the ordinary tag can always be marked along that route.

## Collective flux and weighted area (LCH2)

The following estimate is independent of the distinguished
junction and of the two comparison assumptions. For any balanced
planar maximizer with \(h\le .008\), consider a finite family
of piecewise regular Jordan interfaces in \(B_{22}\), pairwise
disjoint up to finitely many points, all having the same
interior trace label \(k\) and each of length at most \(Lh\),
\(L=2.9\). The sum of the probabilities of their bounded
interiors under **any** \(N(y,h^2I_2)\) is below .153.

### Testing each boundary with a constant

Use \(d\sigma=d\mathcal H^1/b\), \(\xi=x/b\),
\(V(x)=e^{-|x-y|^2/(4h^2)}\). On boundary \(\Gamma_j\) put
\(m_j=\int_{\Gamma_j}V\,d\sigma\). In the normalization
\(\alpha=|\nabla(U_i-U_k)|/(2rf/h)\) of MP1, with
\(U_i=T_r1_{A_i}\) and exterior label \(i\) varying by arc,
MP (1) gives
\[
  \int_{\Gamma_j}\alpha\,d\sigma\le
           D=L\left(\tfrac12+.923 L/(4\pi)\right).
\]
Test [JA6](THREE_CELL_JUNCTION_ARCLENGTH.md#two-arms-from-the-same-small-region)
on the union with amplitude \(m_j\) on each boundary. Orient
the two possible tags toward \(k\). Their half-dot matrix
dominates the constant matrix of entries \(3/4\) in quadratic
form, also after multiplication by the positive semidefinite
kernel \(K(\xi,\xi')=e^{-|\xi-\xi'|^2/2}\).

In the same sense \(K\) dominates \((3/4)V\otimes V\).
Indeed set \(a=1/(2r)\) and let \(\nu\) be the probability
law \(N(y/b,(1/a-1)I_2)\). Integrating \(K\) in one variable
against \(\nu\) gives \(aV\). The double integral against
\(\nu\) equals \(a/(2-a)\). Cauchy–Schwarz for the Gaussian
kernel therefore gives the coefficient \(a(2-a)\ge3/4\).
This applies to finite measures by approximation, or by
factoring the Gaussian as a convolution square. Consequently
\[
 1.004D\sum_j m_j^2\ \ge\
          f(3/4)^2\left(\sum_j m_j^2\right)^2 .              \tag{1}
\]

### From a boundary integral to area

Here is a direct weighted isoperimetric argument in the spirit
of [Huber, Theorem 1 and its harmonic construction](https://www.math.purdue.edu/~eremenko/Pdf/huber4.pdf).
We give the argument for the actual Jordan domains so that no
regularity of a conformal parametrization at cusps is required.

A curve of length at most \(Lh\) fits in a disk of radius
\(R\le Lh/4\). Indeed the center of the smallest enclosing
disk lies in the convex hull of its contact points, since
otherwise the disk can be shrunk after a small displacement.
Take two antipodal contacts or three surrounding the center.
In the latter case the cyclic angle gaps are at most \(\pi\)
and sum to \(2\pi\), so the sum of the chords is at least
\(4R\) by concavity of sine. The curve has at least this length
in either case. The disk contains the bounded domain as well.

At its center take the affine tangent \(\ell\) to \(\log V\).
Throughout the disk \(0\le \ell-\log V\le R^2/(4h^2)\).
There is an entire function with derivative of modulus
\(e^\ell\), by taking a primitive of the exponential of a
complex affine function. The signed area of the image boundary
with positive source orientation equals \(\int_{\mathrm{int}\,\Gamma_j}
e^{2\ell}\,dx\) by Green's formula. This signed area is at most
the squared image length divided by \(4\pi\), even with overlaps.
Indeed subtract the arclength mean from the image curve and
apply Cauchy–Schwarz and the periodic Wirtinger inequality
in the signed area integral. Hence
\[
 \Pr_{N(y,h^2I_2)}(\mathrm{int}\,\Gamma_j)
 \le \frac{e^{L^2/32}}{8\pi^2 r}\,m_j^2 .
\]
Summing by (1) gives an upper bound below .153. This proves
LCH2, including when there are interfaces inside the curves.

## Paying for both sides of each short lens

Work on one branch using the new test. As in MP2, remove
the closed interiors of **all its short lenses** from \(A_k\)
to get \(F\). The reduced boundary of \(F\) consists up to
length zero of actual \(k\)-interfaces off the removed lenses,
since neither exterior trace is \(k\). Take a patch of both
short sides and ordinary points within \(2h\) along an adjacent
ordinary stretch. Stop the patch at long passages or branching.
Reserve .92 of the actual interaction with first point on the
patch and second point on \(\partial^*F\), as in MP2.

At each point \(x\) on either short side the probabilities
of \(F,F^c\) under \(g_x=N(rx,h^2 I_2)\) exceed
\(q=\bar\Phi(z)\), \(z=.925\), \(\bar\Phi=1-\Phi\).
Indeed each incident label has probability above .331 by
[JA3](THREE_CELL_JUNCTION_ARCLENGTH.md#the-initial-cost-at-a-junction)
and \(.331-.153>q\) by LCH2. This also applies at endpoints.
For an ordinary point at distance \(th\le2h\) along the
stretch from such an endpoint, the normal shift bound and
[conditional Gaussian isoperimetry LP (3)](THREE_CELL_LENS_PERIMETER.md#the-perimeter-payment-in-the-remaining-case)
give
\[
               h\int_{\partial^* F}g_x\,d\mathcal H^1
                   \ge f e^{-(z+t)^2/2},                      \tag{2}
\]
using \(g_x\) also for the density.

Use [CP's scaled units](THREE_CELL_CLUSTER_PERIMETER.md#the-selected-path-and-its-surface-comparison)
with \(w(x)=e^{-|x|^2/(2(1+r))}\),
\(G_b(t)=b^{-1}\phi(t/b)\). The actual density against
arclength has the form
\(c(x,y)w(x)w(y)G_b(|x-y|)\), with coefficient 2 for equal
tags and \(1/2\) otherwise. Equivalently before the tag
coefficient it is \((h\sqrt r/f)e^{-|x|^2/2}g_x(y)\).
Use \(e^{-|x|^2/2}\ge w(x)^2\) and
\[
 |\log w(x)-\log w(x')|\le .085 |x-x'|/b                     \tag{3}
\]
on the ball of radius \(21+.00002\), which contains the
selected paths and the short lenses used in the comparison.
Write \(w_s=w(x(s))\) along a selected path.

### The two different tags

For a selected side of length \(uh\), \(0<u\le1.45\), pair
its points to the other side at equal arclength from the
nearer endpoint of the selected side. The two half-intervals
map disjointly up to endpoints because the other side is
at least as long. At distance \(vh\) from the start put
\(d=2\min(v,u-v)\). Paired points \(x,x'\) have distance
at most \(dh\). At any \(y\in\partial^* F\) one tag matches
and the other does not. The product of the two coefficients
is therefore 1. In addition to using the lower coefficient
\(1/2\) on each separately, we can use the arithmetic-geometric
mean bound on their sum. The density factor in the latter is
\[
          \sqrt{g_x g_{x'}}\ge e^{-d^2/8} g_{(x+x')/2}.
\]
At the midpoint both probabilities are at least
\(q-.061d^2>0\). Indeed any unit directional second derivative
of the probability is bounded in absolute value by
\(2\phi(1)r^2/h^2\), from the positive part of \(Z_1^2-1\).
The midpoint error from the average of the endpoints is at
most \(\phi(1)d^2/4\).

Consequently with \(\eta=.459\), the payment per selected
arclength is at least \(w_s^2 E(d)\) where
\[
 \begin{split}
 t_d&=-\Phi^{-1}(q-.061d^2),\\
 E(d)&=\eta\max\left\{
 (1+e^{-.17d})e^{-z^2/2},\
 4e^{-.085d-d^2/8-t_d^2/2}\right\}.                          \tag{4}
 \end{split}
\]
For ordinary points use \(\eta w_s^2 e^{-(z+t)^2/2}\)
from (2). In both estimates the original factor before
allowing for cross-arm costs is \(.46\sqrt r\) in place of
\(\eta\). In (4) the factor 4 comes from twice the geometric
mean measured relative to \(1/2\).

### Allocation and the comparison on the chosen path

Retain \(H+.04E_{\rm actual}\) of [LP2](THREE_CELL_LENS_PERIMETER.md#the-surface-amount-needed-for-rigidity).
Use the ordered allocations of [MP2](THREE_CELL_MIXED_PASSAGES.md#pairs-touching-or-straddling-a-long-route)
on and across long intervals, including terminal continuations.
In particular the .92 payment toward a long route on the same
arm is divided equally between orders. For different arms
use item 1 after [CP (6)](THREE_CELL_CLUSTER_PERIMETER.md#other-uses-of-the-same-ordered-interactions).
The loss at a selected patch point in units \(w_s^2\) is at most
\[
  1.642 e^{-(5r)^2/2}/.995
        <(.46\sqrt r-\eta)e^{-(z+2)^2/2}.
\]
Indeed [UC1](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md)
puts each lens endpoint, an adjusted triple tie, more than
\(7h\) from \(p\). Thus ordinary patch points have \(s\ge5h\)
and selected lens points have \(s\ge7h\) by their entrance.
As in CP, patches can include points beyond a stop and the
first points used in each realization are a subset of the
fixed physical patch. No allocation uses the same first point
twice for the exterior payment. Touching vertices are null
for arclength. The long-route accounting uses the
selection probabilities and weighted endpoint estimates of
NP3, with the .92 patch within the .958 allowance. The
cross-arm argument also works for biased routes, since each
specified route has probability at most .8.

Split the chosen path at its long intervals. In a remaining
interval \(I\) let \(U\) be the union of selected lens sides
\(J\), \(O=I\setminus U\). Use CP (4) as the target density
\(2 w_s w_t G_b(s-t)\) for pairs involving \(U\), retaining
the usual marked comparison on \(O^2\). Use CP's arclength
maps on the other side from the entrance against earlier
points and from the exit against later points. This use is
separate from (4) above since \(\partial^*F\) contains no
ordinary or short points of this branch. Any two points
of one short lens have distance at most \(1.45h\), so the
weight ratio in these maps is at least \(a=.884\) by (3).
The following coefficients are in units \(w_s w_t G_b(s-t)\).

* On \(U\times O\) and its reverse the loss per order is at most
  \(\mu=1.096\) since \(2-.48(1+a)<\mu\).
* Between different sides \(J\) of **distinct** lenses the
  available coefficient is at least \(C=4.235\). Indeed the
  four products of the two maps give at least the smaller of
  \(1.92(1+a^2)+.96a\) and
  \(.96[4a+(1+a^2)/2]\), according to which tags match.
* On \(J^2\) it is at least \(c=3.716\) by
  \(1.92(1+a^2)+.96a e^{-1.45^2/2}>c\).
  Use the entrance map on both copies of the other side
  for its square. Across sides use the diameter bound.

These are precisely the two-side estimates of CP with the
within-lens coefficient kept separate. The chord bounds
between pieces use the selected intervening path and allow
zero ordinary length between pieces.

## The part of the convolution square inside a lens

Extend functions by zero off \(I\) and let \(K_b\) denote
convolution with \(G_b\). Write \(V_U=w1_U\), \(V_I=w1_I\),
\(V_J=w1_J\) on the path. Set
\[
 P(s)=1_{\{d(s,U)\le2h\}}\exp[-(z+d(s,U)/h)^2/2],\qquad
 \psi=V_I\sqrt P,\qquad B=C-2+2\mu .
\]
An empty \(U\) needs no estimate. On \(O\) the patch contains
the indicated points, with an endpoint at least as near as
the distance used in \(P\). On \(U\) subtract the part of (4)
already included in \(\eta P\). The lower bound for the net
comparison is therefore
\[
\begin{split}
 &B\langle V_U,K_bV_U\rangle
   -2\mu\langle V_U,K_bV_I\rangle+\eta\|\psi\|_2^2\\
 &+\sum_J\left[
   \int_J w_s^2(E(d)-\eta e^{-z^2/2})\,ds
      -(C-c)\langle V_J,K_b V_J\rangle\right].                \tag{5}
\end{split}
\]
Put \(K=K_{b/\sqrt2}\). Since \(K_b=K^2\), the first line is
\[
 2\sqrt{B\eta}\langle V_U,K\psi\rangle
 -2\mu\langle V_U,K_b V_I\rangle
 +B\|KV_U-\sqrt{\eta/B}\,\psi\|_2^2 .                          \tag{6}
\]
The two inner products together, with their multipliers,
are at least \(-.642\|V_U\|_2^2\). For completeness, at each
\(s\in U\) integrate in each direction up to the end of \(I\)
using \(x=|t-s|/b\). After extracting \(w_s^2\) the integrand
is bounded below by \(fD(x)w_t/w_s\), where
\[
 D(x)=2\sqrt{2B\eta}\,1_{\{x\le1.99\}}
      e^{-x^2-(z+1.001x)^2/4}-2\mu e^{-x^2/2}.
\]
Here \(d(t,U)/h\le1.001x\). By (3) use \(D_*=D e^{-.085x}\)
where \(D\ge0\), \(D_*=D e^{.085x}\) elsewhere. The ratio
of the positive term to the magnitude of the negative one
decreases from above one to zero, so every initial integral
is bounded below by the smaller of zero and the full integral.
The directed check gives \(2f\int_0^\infty D_*>-.642\).

Keep the square in (6) on each whole \(J\). Put
\(e_0=\sqrt{\eta/B}\,e^{-z^2/4}\). By projection onto \(V_J\)
and positivity of \(K\), the square including its factor
contributes at least
\[
 B\|V_J\|_2^2
   \left(\frac{\langle V_J,K V_J\rangle}{\|V_J\|_2^2}
                      -e_0\right)_+^2 .
\]
These projections are orthogonal. This estimate uses all of
the chosen side, which explains the stopping convention.

### Scalar inequalities for every side length

For \(J\) of length \(uh\) put \(r_0=\sqrt{1-.008^2}\),
\(\lambda=e^{-.17u}\), \(v=\sqrt{2r_0}\,u\), and
\[
 H(t)=2\Phi(t)-1-2(f-\phi(t))/t,\qquad H(0)=0.
\]
Use the following three bounds in units of \(\|V_J\|_2^2\):
\[
\begin{aligned}
 \int_J w_s^2 E(d)\,ds/\|V_J\|_2^2
 &\ge A(u)=\lambda u^{-1}\int_0^u E(d)\,dd+(1-\lambda)E(u),\\
 \langle V_J,K_b V_J\rangle/\|V_J\|_2^2
 &\le R(u)=\lambda H(u)+(1-\lambda)(2\Phi(u/2)-1),\\
 \langle V_J,K V_J\rangle/\|V_J\|_2^2
 &\ge S(u)=\frac{\lambda H(v)+(1-\lambda)(\Phi(v)-1/2)}
                  {\cosh(.085u)} .
\end{aligned}
\]
Indeed the probability measure proportional to \(w_s^2\) on
\(J\) contains \(\lambda\) times uniform measure by (3).
Under uniform measure \(d\) is uniform on \([0,u]\), and
\(E\) decreases. For Gaussian convolution on an interval of
length \(t\) in its own kernel units the row integral has
mean \(H(t)\), maximum \(2\Phi(t/2)-1\) at the middle and
minimum \(\Phi(t)-1/2\) at the ends. These increase with \(t\)
by scaling the interval. Use \(w_s w_t\le(w_s^2+w_t^2)/2\)
for the upper bound and the reverse divided by
\(\cosh(.085u)\) for the lower bound. The two interval lengths
are \(\sqrt r\,u\le u\) and \(\sqrt{2r}\,u\ge v\).

For every \(0<u\le1.45\) the directed check gives
\[
 A(u)-.642-B e_0^2-(C-c)R(u)+B(S(u)-e_0)_+^2>.03 .           \tag{7}
\]
Thus (5) is nonnegative on every remaining interval.
Together with MP2 this supplies the expected linear comparison
and reserve for the LP2 balance and diagonal argument. This
proves LCH1.

## Evidence

Run [check_three_cell_lens_chains.py](check_three_cell_lens_chains.py)
with the repository Python environment and assertions enabled.
It uses Arb balls for (1)–(7). For \(D_*\) it takes 4000
intervals on \([0,1.99]\), evaluating the positive term on
the right and the subtracted magnitude on the left. It uses
the lower difference to choose the exponential multiplier at
the right endpoint, then integrates the shifted negative tail
exactly. For (7) it covers \([0,1.45]\) by 1450 intervals.
On each, use the right endpoint for \(\lambda\), the cost
\(R\), the denominator of \(S\) and the decreasing payment,
bounding its mean by a right sum up to that endpoint. Use
the left endpoint for the two increasing row bounds in the
numerator of \(S\). Decreasing \(\lambda\) shifts weight
from the average toward the adverse extremum in every case.
These are bounds throughout each interval. The graph,
stability and surface arguments are separate analytic inputs.
