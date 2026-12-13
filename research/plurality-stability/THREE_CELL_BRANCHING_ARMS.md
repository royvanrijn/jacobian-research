# Paying for a change of interface type at a fork

Write \(r\in(0,1)\), \(h=\sqrt{1-r^2}\), and let \(A\) be a
balanced planar three-cell Gaussian maximizer. Let \(T\) be the
regular simplex. Assume the fixed-partition derivative sign
\[
             S'_r(A)\le S'_r(T),\qquad 0<h\le .008.            \tag{B}
\]
Use the actual jump graph. A genuine junction is in the closures
of the three open strict winners. Edges are measured in physical
arclength. We prove the following two results.

**BA1 (two continuations).** Suppose \(W_A\le W_T\) as in
[FR1](THREE_CELL_FINITE_ARM_RIGIDITY.md) and there is a genuine
junction \(p\) with \(P=|p|\le .00002\). Follow the three germs
to arclength 20 or the first subsequent junction, whichever
comes first. At a junction reached before 20, continue on
**two** paths to total length 22 from \(p\), each path
keeping one of the two incoming labels incident throughout
its continuation. If these choices form an embedded tree,
then \(A\) is the simplex. Arbitrarily many subsequent
changes of pair type are permitted. At a nonsimplex
[minimum-ratio witness](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
every adjusted triple tie in this central disk therefore
forces a cycle in its own component within intrinsic distance
22 of the tie, containing a simple cycle of length at most 44.

**BA2 (local forest).** Without any two-step assumption, if
there is a genuine junction \(p\) with \(P\le .00002\) and
the jump graph in \(B_{23}(0)\) has no cycle, then \(A\)
is the simplex. No condition is imposed outside this disk.
In particular the test applies at a rightmost failure with
the derivative sign, even when the central junction has
not been shown regular.

Both results leave two cases open, the absence of a central
junction and the possibility of cycles. They do not prove an unrestricted
interval. The two continuations are important. A single path
through a change of pair type loses part of the Gaussian
interaction with its incoming edge. On two paths, positivity
of the Gaussian kernel as a quadratic form yields a surplus
on the portions after the split. We use this surplus to pay
for the loss and keep part of the surface integral to count
late returns. No angle at the split is prescribed.

## Choosing the paths

By [G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
the jump graph is locally finite. The genuine vertices have
valence three or four, and the three types differ at a
trivalent vertex. In BA1 every adjusted triple tie in the
specified disk is regular by [RT1](THREE_CELL_RECEIVER_TRANSFER.md).
In BA2 start with all germs, possibly four. At a new junction,
the neighboring edges in the two cyclic directions keep the
two labels of the incoming edge respectively. Continue on
each side, always taking the adjacent edge across the chosen
label. Local finiteness and absence of cycles allow this to
length 22, since all the paths remain in \(B_{23}\).
See also the [local graph and continuation argument](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#the-local-graph-and-its-three-faces).
No connectivity of the winners is used here. If this
construction encounters a first repetition, the two routes
in the traced graph, or a single returning route, give a
simple cycle of length at most 44. One can grow all traces
simultaneously by distance from the root, stopping at their
first unintended intersection. This proves the claimed
cycle implication once BA1 is proved.

Call the portion up to the first split a prefix, ending at
\(d\le20\). Unsplit prefixes end at 20. On a split germ
use only the continuations through length 21 in the comparison.
The last unit is available for a length estimate. For scalar
arclength integrals take one continuation with equal probabilities,
independently for each split. Continue the resulting unit-speed
path \(p+u_i(s)\) artificially by a straight segment to infinity
after its comparison length. Expectations below are finite averages
over these choices. They do not change the partition.

## The cost of crossing the split

Let \(J_d(s,t)\) denote the straight same-ray joint density as
in [UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md#a-geometric-bound-with-no-small-noise-condition)
(the subscript here denotes the diagonal). Thus \(hJ_d\) is
\(1/(2\pi)\) times the correlated standard normal density.
At a split of length \(d<20\), write \(I=[0,d]\), \(L=[d,21]\),
\[
 B_d=h\int_{L^2}J_d,\qquad C_d=h\int_{I\times L}J_d .
\]
Then
\[
 B_d\ge\frac{.92\,\phi(d)}{2\pi(d+1)},\qquad
 C_d\le .082 B_d .                                            \tag{1}
\]
Indeed, with \(a=(1-r)d/h<.081\), condition on \(t\ge d\)
and use \(\phi(t)\le\phi(d)\) to obtain
\[
 2\pi C_d\le\frac{h\phi(d)}r
           \int_0^\infty\Phi(a-u)\,du < .444 h\phi(d).
\]
Use \(\phi(a)+a\Phi(a)\) for the integral. The same bound
includes \(s<0\). For the square subtract this larger loss
and at most \(2\bar\Phi(21)\) from \(\bar\Phi(d)\).
The lower bound \(\bar\Phi(d)\ge\phi(d)/(d+1)\) follows by
differentiating the difference and using its zero limit.
The upper tail at 21 is at most \(\phi(21)/21\).

Crucially for every nonnegative nondecreasing function \(D\)
on \(L\),
\[
          \int_{I\times L}J_d D(t)
                 \le .082 \int_{L^2}J_d D(t).                 \tag{2}
\]
The ratio of the two marginal weights in \(t\) is decreasing.
For \(t'>t\) the density ratio \(J_d(s,t')/J_d(s,t)\)
increases in \(s\), so its average on \(I\) is at most that
on \(L\). Apply the nonpositive covariance of oppositely
ordered functions under the second marginal and use (1).

## A surface surplus independent of later switches

Use the [OA2 functional](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md),
with coefficient 2 for equal tags and \(1/2\) otherwise.
Every actual interaction is nonnegative. On either single
continuation only two tags occur. For the arclength measures
\(m,n\) of those tags on that continuation, the self term is
\[
  \tfrac54\langle m+n,m+n\rangle_K+
  \tfrac34\langle m-n,m-n\rangle_K
              \ \ge\ \tfrac54\langle m+n,m+n\rangle_K .       \tag{3}
\]
Here \(K=K_r\) is the planar joint density. Positivity on
finite compactly supported signed measures follows by writing
the density as positive one-point factors times
\(\exp(r x\cdot y/h^2)\) and expanding in tensor powers,
uniformly on the compact set. Thus the two self terms
together supply \(5/2\) times the expected untagged self
interaction of one chosen continuation. Between the prefix
and the two continuations we have at least one times the
expected untagged interaction, in either order.

Let \(E\) be \(h\) times **all** interactions in the actual
functional with at least one endpoint off the union of the
prefixes. Reserve \(E/10\). The coefficients available after
the split in (3) and across the split become \(2.25\) and
\(.9\), respectively. Between two different germs the
available coefficient is at least \(1/2\) times the expected
interaction, since whenever any endpoint is on a continuation
there are at least two choices in the actual sum. The unsplit
prefix coefficients are unchanged.

For one choice of path suppress the index and write
\[
 D(s)=s^2-|u(s)|^2,\quad
 M(s,t)=\frac{D(s)+D(t)-2P^2-2p\cdot(u(s)+u(t))}{2(1+r)}.
\]
Unit speed gives \(\log(K/J_d)\ge M\) on this path by the
chord inequality. In particular \(K\ge J_d(1+M)\).
The quantity \(D\) is nondecreasing. Up to length 21,
\(1+M\) lies between
\[
           1\pm .001+\frac{D(s)+D(t)}{2(1+r)} .
\]
Replacing both coefficients by two in this **linear lower
bound** leaves a surplus of at least \(.06 B_d\) in the
\(h\)-scaled functional. In fact the surplus on \(L^2\)
is at least
\[
 .25\left[.999 B_d+\frac h{1+r}\int_{L^2}J_d D(t)\right].
\]
The two ordered losses together are at most
\[
 2.2\left[1.001 C_d+\frac h{1+r}\int_{I\times L}J_d D(t)\right].
\]
Apply (1)–(2). This works for each continuation separately
after (3) has reduced the sum to an average. It needs no
pointwise lower bound of \(5/4\) on a mixed-tag pair.

### A possible fourth germ

If there are four germs, use only their own interactions.
The comparison just proved, also valid on an unsplit germ,
gives at least \(2(.999)h\int_{[0,20]^2}J_d\) per germ.
The quadrant probability of the correlated normals is
\(1/2-\arccos(r)/(2\pi)\), by planar rotation. Subtract
at most \(2\bar\Phi(20)\) for the truncation.
On the other hand
\[
 h\mathcal J_r(T)=hS'_r(T)=\frac3\pi\int_0^\infty\phi f
                                      \le\frac3{2\pi}
\]
by the UA1 marginal. The four lower bounds exceed this,
contradicting (B) and OA2.

## Recovering the frame before the first split

The root is now trivalent. We give the changes to the
[finite-arm proof FR1](THREE_CELL_FINITE_ARM_RIGIDITY.md).
In its notation let \(H\) retain only the exponential
remainders on ordered pairs of prefix points. Let \(E_0\)
denote the part of \(E\) whose first point belongs neither
to a prefix nor to any of the traced continuations through
length 21. Nothing from these ordered pairs was used above.
Reserve their full cost, setting
\[
 Q=H+E/10+.9E_0+.06\sum_{\rm splits} B_d,\qquad
 G=\sum_i\int\phi D_i,\quad S=\sum_i u_i,\quad
 X=\max(P,10^{-27}).
\]
Only \(G,S\) here depend on the representative paths.
The preceding comparison gives the first line of FR (1)
with its linear integral averaged over paths. For clarity,
on equal germs use \(M\), dropping the nonnegative chord gain.
On different germs keep the full linear log ratio. On the
prefix squares keep the remainders as well. The truncation
error from the linear terms is at most \(10^{-79}\) by FR (1)
because every comparison length is at least 20 and \(M\)
is no greater than the full log ratio. After extension,
the UA1 sum of cross terms is valid for each choice of
three unit-speed paths. Choose a realization with its
linear integral at most the average. Both inequalities
of FR (1) then hold for this same realization.

From the crude bound \(|S(s)|\le3s\) and \(P\le.00002\)
we have \(G<.00007,\ Q<.0000083\). Thus every split has
\(d>3\) by (1). All estimates in FR (2) apply. We will
use stopped disks only where each first hit occurs on a
prefix, so all signs and face labels there are unchanged.

### Returns and extra components

Use \(R=2.35,7,12\) as in FR (3). For returns on a prefix
the low-defect estimate \(\pi R\exp(2)G\) is unchanged.
For \(D_i\ge4,\ t_i=|u_i|\le R\) use the backward
\(h\) of arclength only. Its log ratio is at least
\([4-2P(2R+h)-2P^2]/4\), the bracket in FR exceeds .25,
and the kernel bound there holds with .0041 replacing
.23 since \(h/(1+r)<.0041\). This gives the normalized
mass cost at most
\[
 \frac{2\pi R (2\pi)^{3/2}\exp((1+.0041(R+.0001))^2/2)}
      {2\cdot .999\cdot .25}\ H .
\]

All other interfaces include the two continuations, regardless
of which was chosen. For a first point on either continuation up to 21, the path
offers \(h/2\) on each side inside the trace to 22, passing
through the incoming prefix if necessary. Thus the \(E/10\)
reservation there, with tag coefficient at least \(1/2\),
gives normalized mismatch cost coefficient at most
\[
       \sqrt{2\pi}\,\pi R\cdot1.002\cdot40\pi/k(R),
       \qquad k(R)=\exp(-(.5+.0041(R+.0001))^2/2).
\]
For other long components the FR coefficient with \(8\pi\)
in place of \(40\pi\) suffices. For short fills use the FR
area estimate with this new \(k\). The first endpoints for
these charges are disjoint, and the short fills cannot
contain the stopped arms. Thus FR (3) holds with
\(C=2700,8100,15000\), respectively.

### Stopping radii and the balance error

The first hits at 2.35 are on the prefixes, since they occur
by arclength 2.37. The same separation argument as in FR
works with the new \(C\) and the improved crude bounds on
\(G,Q,P\). In the second choice of disk cap \(S_0\) also
at the shortest split length \(d_*\), taking it infinite
if there is no split. All first hits of \(T_0=S_0-.02\)
are again on the prefixes. In the case of this new cap
FR (4) is replaced by
\[
 e^{-T_0^2/2}
 \le \frac{\sqrt{2\pi}\exp(.02(R+.02))\,2\pi(R+1.02)}
                {.92\cdot .06}\ (.06 B_{d_*}) .              \tag{4}
\]
This follows from (1) and \(d_*\le R+.02\).
In the signed width error this is multiplied by at most
\(\sqrt{2\pi}+2\phi(0)\). The resulting coefficient is
below 9000 for \(R=7\) and 16000 for \(R=12\).
It multiplies a separate summand of \(Q\) from the returns
and interface charges. Consequently FR (5) holds with the
original FR1 coefficients \(14000,2000000\) for the two
radii. In the other cap cases the old tail estimate holds
directly. The centroid error later uses the full mismatch
from (5) up to \(R\), so its own exterior first-moment
bound starts at \(R\), independently of the new cap.

This proves all inputs to FR (6)–(9). In particular
\[
 \sqrt G<X,\qquad Q<.035X^2,\qquad
 \max_i|\angle(\tau_i,v_i)|<9X .
\]
By (1) every split now has \(d>5.75\). In the lower bound for
\(H\) after FR (9), restrict the three diagonal squares
to side \(b=5.75\) instead of 20. The omitted quadratic moment
costs at most
\[
 \frac6\pi\left[2(b+1/b)+1/b\right]\phi(b)P^2
                      <10^{-6}P^2 .
\]
This follows by conditioning on each variable as in the
FR truncation, bounding the other conditional second moment
by \(1+s^2\) at \(s\). The mixed error bound is unchanged.
Thus \(P=X\) would still imply \(H>.038P^2\), impossible.
We conclude
\[
          P<10^{-27},\qquad d(A,T_\tau)<10^{-25} .            \tag{5}
\]
The final score argument of FR now gives AS4's fixed-disk
source test. Under the two-step assumption this proves BA1
by AS4–AS5, or directly by FR3.

## Excluding other vertices without a two-step estimate

In BA2 use the last step of FR2 only up to the exterior
conclusion. It uses no two-step bound. Thus every genuine
junction lies in \(B_3(0)\). We show that only \(p\) remains.

Suppose \(q\ne p\) is such a junction. Start three paths at
\(q\) on different germs and continue each without backtracking
for unit length, staying in \(B_4(0)\). They are disjoint
off \(q\) by the forest hypothesis. No prefix has a genuine
junction in its interior, and each prefix endpoint other
than \(p\) is reached at length above 5.75. If a prefix ends
at \(q\), it has parameter \(s>5.75\) and \(t_i(s)<3.01\).
On its preceding .1 of arclength \(D_i>4,\ t_i<4\);
the backward kernel bound above gives \(H>10^{-9}\),
contradicting \(Q<.035\cdot10^{-54}\).

There can still be artificial endpoints at length 20.
At most one of the three unit paths from \(q\) can reach
\(p\), by the absence of cycles. On either of the other
paths any first contact with a prefix must be at its far
endpoint, since a regular interior point has just two
germs and neither can be entered from off the prefix.
Such a contact in \(B_4(0)\) gives the same backward
contradiction, using \(t_i<4.2\) instead of 4 and \(s=20\)
at contact. Therefore at least one full unit path is off
the prefixes. At every first endpoint on its initial half
take the next \(h/2\) on the path. Using \(k(4)\), the
coefficient \(1/2\), and the minimum planar density in
\(B_4(0)\), gives \(E>10^{-9}\), also impossible.

This proves that \(p\) is the only genuine junction in the
plane. The isolated-junction result FR2 proves BA2.

Run the [directed scalar checks](check_three_cell_branching_arms.py)
with the repository Python environment and assertions enabled.
They cover the new constants. The analytic surface and
balance comparisons cited above are separate inputs.
