# Closed interfaces in the midpoint comparison

**MCL1.** Let \(A\) be a balanced planar Gaussian three-cell global
maximizer at \(.999\le r<1\). If its actual jump graph has **at most
one trivalent vertex**, then
\[
                        S'_r(A)>S'_r(T)
\]
unless \(A\) is the centered regular tripod up to symmetries and
null sets. Here \(T\) denotes that tripod and derivatives hold the
cells fixed. A one-sided cusp counts as trivalent. There is no
restriction on the number of four-valent vertices or on how many
components a strict winner may have.

Consequently any nonsimplex maximizer at a right contact in this
band has at least two trivalent vertices. The proof extends
[MJ1–MJ2](THREE_CELL_MIDPOINT_JUNCTION_COMPARISON.md) by paying for
the disappearance of closed curves with their own midpoint speed
defect. We use its notation and numbered inequalities. In particular
\(\delta=1-r,\ b=1+r,\ h=\sqrt{\delta b},\ \sigma=\sqrt{b/2}\),
\(f=(2\pi)^{-1/2}\) and \(P_*=3f/2\).

## The motion and its interaction

Suppose \(S'_r(A)\le S'_r(T)\). The original total Gaussian
interface length \(P\) satisfies \(P\le1.6\). Indeed
[AW4 and its row bound](THREE_CELL_AFFINE_WITNESS_COST.md#removing-the-score-gradient-weight)
give \(.30 P\le h\mathcal E_r(A)\le h S'_r(T)\le3 f^2<.48\),
the last bound by the simplex perimeter and the conditional
one-dimensional normal moment bound \(2f\).

Use [the local graph description](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#the-local-graph-and-its-three-faces)
before the face count. At a four-valent vertex continue each pair
through the vertex along its own analytic equality curve. Indeed
the [two-sided cusp description after G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
has the same two pair types on both sides, with nonzero pair gradients
and consistent side labels. Separate the two curves abstractly at
this point. Each continued piece is simple since a given pair has
only one local strand through any such point. The resulting curves
are locally finite by the finite local graph description. Every
noncompact end away from the trivalent vertex is proper, since it
either runs along a proper edge or successively traverses distinct
edges, only finitely many of which meet a given compact set. The
three tags at a trivalent vertex are distinct, so a strand cannot
return there. Thus we have either three arms or none, together with
proper lines and simple closed curves. Tangencies of distinct
strands at isolated points have zero arclength.

Use the arms and lines of MJ2, and for each loop of length \(\ell\)
put \(T_0=\ell/4\). With periodic arclength parameter \(s\) take
\[
 m(s,t)=\tfrac12(x(s+t)+x(s-t)),\qquad 0\le t<T_0 .
\]
Include this curve in \(P_t,G_t\), integrating over a full period.
At \(t\ge T_0\) omit it altogether. On a loop the pair parameters
\(s+t,s-t\), together with their reverse, cover almost every ordered
pair once, by using the shorter arc. The same Jacobian and chord
bound as in MJ2 apply. All omitted cross terms are nonnegative.
Thus (1) of MJ2 holds, using the same \(J\) when there are arms.
With no arms there are no links and we may use
\(J=.25\delta/(\pi^2hf)\), since the entire reference difference
\(M_0-X_0>.575\) is available.

Orient all strands with crossing increment one modulo three as in
MJ1. For each fixed \(t\) use the swept strips of the retained
curves. For each omitted loop cancel its **original** jump by adding
the appropriate signed unit to the original label throughout its
Jordan interior. This uses one filling per erased loop and no swept
strip for that loop at this \(t\). Even for nested loops the rule
works by addition modulo three. On each disk it is a finite
calculation, since erased loops have diameter at most \(2t\),
and retained curves move by at most \(2t\). As in MJ1 this yields
a partition \(B_t\) of scaled perimeter at most \(P_t\). The winding
rule is measurable in the point and time, for instance by truncation
on compact space-time boxes and continuity of winding off the
bounding curves between erasure times. The area formula gives
(5) for the non-link sweep of retained curves, since including all
curves still present at intermediate times only enlarges its bound.
The link estimate (6) is unchanged, with zero swept link mass when
there are no arms.

## Paying for a loop by its own turning

Use the cutoff \(R=\sqrt{2\log(10^7/\delta^{3/2})}\) from (6).
Let \(D_t^0\) be the standard Gaussian mass in the disk \(B_R(0)\)
of the union of interiors of loops omitted at time \(t\), and set
\(D_t^0=0\) for \(t>R\sqrt\delta\). We show
\[
                       \mathbb E[(D_t^0)^2]\le .0014\,\overline G ,
                       \qquad \overline G=\mathbb E G_t .         \tag{MCL2}
\]
Consider a loop with \(T_0\le R\sqrt\delta<.231\). Write \(E\)
for its interior, \(A_0=\gamma_1(E\cap B_R(0))\),
\(P_0\) for its original Gaussian perimeter, and \(G_t^0\) for
its contribution to \(G_t\).

First \(A_0\le1.06T_0 P_0\). Choose a unit direction in which
the largest and smallest projections of the loop sum to zero.
Such a direction exists by continuity and oddness. The projection
\(y\) then has \(|y|\le T_0\) throughout the interior by the
diameter bound. Gaussian divergence of the field \(y\) times
that unit direction gives
\((1-T_0^2)\gamma_1(E)\le T_0P_0\).

Next let \(g(v)=\int_0^\ell|\partial_v m(s,v)|^2\,ds\). Then
\[
      0\le g(v)\le\ell,\qquad
                  \int_0^{T_0}g(v)\,dv=\ell T_0/2 .
\]
Indeed \(g(v)\) is half of \(\ell\) minus half the integral of the
tangent scalar product at separation \(2v\). The latter correlation
is even, periodic, and has zero integral over a period by closure.
Under the probability density proportional to \(g\) on this interval
the second moment of \(v/T_0\) is at most \(7/12\), by filling
the upper half at twice uniform density. Write
\(u=T_0/\sqrt\delta\) and \(w(v)=2e^{-v^2/\delta}/\sqrt{\pi\delta}\).
Let \(m_0\) be the minimum of the planar density \(\phi_\sigma\)
on the convex hull of the loop. As
\(1-|\partial_s m|\ge|\partial_v m|^2/2\), Jensen gives
\[
 \overline{G^0}\ \ge\
     \sigma m_0 w(0)\,\frac{\ell^2}{16}\,e^{-7u^2/12}.
\]
The ordinary area of \(E\) is at most \(\ell^2/(4\pi)\), by
the planar isoperimetric inequality. Equivalently apply
Cauchy–Schwarz in the signed area formula and the periodic
mean-zero Wirtinger inequality to \(x\) minus its mean.

If \(A_0>0\), let \(m_1\) be the supremum of the planar standard
density on \(E\cap B_R(0)\). Since the convex hull also has diameter
at most \(2T_0\),
\[
 \frac{m_1}{\sigma m_0}
 \le \sigma\exp\!\left[\frac{\delta R^2}{2b}
                   +\frac{4RT_0+4T_0^2}{b}\right]
 \le 1.028\exp(.47u+.003u^2).
\]
Here \(R\sqrt\delta\) is increasing up to \(\delta=.001\) and
\(\delta R^2/b<.027\). The half-normal tail at \(T_0\) is
at most \(w(0)e^{-u^2}\delta/(2T_0)\), by integrating \(v/T_0\)
times the density. Combining the bounds gives
\[
 T_0 A_0\Pr(t\ge T_0)
 \le \frac{2\delta}{\pi}\,1.028\,
                 e^{.47u-.41u^2}\,\overline{G^0}
 \le .76\delta\,\overline{G^0}.
\]
This holds also for \(A_0=0\). By Cauchy–Schwarz with weights
\(P_0\), the square of the sum of the erased masses is bounded
by \(1.6\) times the sum of \(A_0^2/P_0\le1.06T_0 A_0\)
over those loops. Taking expectations gives (MCL2), since
\(1.6\cdot1.06\cdot.76<1.4\).

## The quotas and strictness

In the final quota estimate of MJ1, add \(\sqrt2\|D^0\|_2\)
to the bound on \(.937\|q_t\|_2\). This mass is already in
the original Gaussian measure. The spatial and time tails
are counted once each. The clipping of \(D^2\) in that argument
still applies by the universal bound on the mass distance.
After division by \(.937\) we obtain
\[
 \|q_t\|_2\le
 \left(.245+\frac{\sqrt{2\cdot.0014}}{.937}\right)
              \sqrt{\overline H+\overline G}
   +.078\sqrt J+3.1\cdot10^{-7}\delta^{3/2}.
\]
The sum of squares of the first two coefficients is below \(.098\).
Cauchy–Schwarz and \((x+y)^2\le1.1x^2+11y^2\) give
\[
 9\overline{q_t^2}
   \le .971(\overline H+\overline G+J)+10^{-11}\delta^3 .
\]
Thus (8) of MJ1 holds here too. At a nonsimplex maximizer the
strict residual [AW2](THREE_CELL_AFFINE_WITNESS_COST.md)
exceeds this tail debit, contradicting the assumed slope. This
proves MCL1. For the centered tripod all sweeps have zero area
and no loop is erased.

With two or more trivalent vertices a finite edge can connect
different stars. Its endpoints then compete for the same arclength
in the midpoint and cross integrals. The single-vertex comparison
does not account for that interaction.

## A finite disk suffices

**MCL3.** Suppose \(0<\delta\le.001\). In MCL1 it
suffices to count the trivalent vertices in the open disk of radius
\[
           (1+5\sqrt\delta)U,\qquad
           U=\sqrt{2\log(10^{12}/\delta^4)} .
\]
Thus no behavior at infinity needs to be prescribed. For example
at \(r=.999\) the disk has radius less than \(12.2\).

Let \(T_1=U\sqrt\delta\). Here \(U>10,\ \delta U<.011\), and \(U\) exceeds the
cutoff \(R\) of (6). The product \(\delta U\) increases up to \(\delta=.001\). If there is a trivalent vertex in
\(B_{U+2T_1}\), cut the network on a generic circle of radius
between \(U+4T_1\) and \(U+5T_1\). Otherwise use a generic radius
between \(U+1.5T_1\) and \(U+2T_1\). We can avoid all vertices
and cut transversely by local finiteness and the one-dimensional
regular value theorem. The compact disk thus has finitely many
cut ends. The same continuation through tangencies gives loops,
strands with both ends cut, and either no arms or three arms of
length at least \(2T_1\).

Retain only \(0\le t\le T_1\) in the diagonal lower bound. On a
strand of length \(l\) with cut ends use the midpoint formula on
\(t\le s\le l-t\), allowing this interval to be empty. This also
applies on the arms with the usual initial link. There is no link
at a cut end. Keep the loop rule of MCL1. For the cross term of
the arms retain just the square \(0\le u,v\le U\) in \(X\).
Let \(P_t,G_t\) count just these diagonal curves and links,
with both quantities zero after \(T_1\).

The comparison (1) holds with this choice up to a debit
\(1000(1+U)e^{-U^2}\). For details, extend each \(w_i\) constantly
after \(U\) in the estimates of MJ2. The link cost through \(U\)
is bounded by the full \(M\), and \(J\) uses the extended \(L\).
For \(a>1.5\) no cross term is needed. When \(a\le1.5\) the
linearized cross integrand in the proof of (3) is
\[
 \tfrac14 K(u,v)\sum_{i\ne j}(1+z_{ij}),\qquad
 z_{ij}=c(u^2+v^2)+duv-|\epsilon(w_i+w_j)|^2
       -|w_i-w_j|^2-2\epsilon\alpha\cdot(w_i+w_j),
\]
where the two arguments are \(u,v\) respectively. Since
\(|w_i(u)|\le u\), the absolute value of this integrand is at
most \(30(1+u^2+v^2)e^{-u^2-v^2}\). Integrating outside the
square costs at most \(1000(1+U)e^{-U^2}\), by one integration
by parts. On the square the exponential still dominates this
linearization. Hence we may use the full integral of the
linearization in (3) with the stated debit, since \(e^{-a^2}\le1\)
and \(\delta/(\pi^2hf)<1\). This estimate does not require the
actual cross integrand of an artificial extension to be small.

For \(t\le T_1\) perform the mod-three construction **inside**
\(B_U\). At each cut end of a strand the boundary of the swept
strip runs along the moving endpoint
\((x(0)+x(2v))/2\) in inward arclength coordinates. It remains
within \(v\le T_1\) of the cut point and outside \(B_U\).
Thus the strip has the required boundary locally in \(B_U\).
If a strand disappears at half its length the two moving
ends meet outside this disk. Its initial jump inside the disk
is then canceled by the full sweep up to that time. In fact
such a short strand never reached the disk, by the distance to
the nearer end. The strips use exactly the moving parameter
domains above, so (5) holds on this disk. Extend \(B_t\) by a
single label outside \(B_U\), and use a constant label everywhere
for \(t>T_1\). The extra scaled perimeter is at most
\[
              C_U=(U/\sigma)e^{-U^2/(2\sigma^2)}
                       \le 12\cdot10^{-15}\delta^3 .
\]
This follows by bounding the entire cutting circle, regardless of
the trace from inside. Its inclusion gives
\(H_t=P_t+C_U-P_*+9q_t^2\ge0\) in (7), also after \(T_1\).
We still have \(P_t\le P_*+H_t\). The bounds on the mass change
only use the motion on \(B_R\) through \(R\sqrt\delta\), so the
same tail allowances suffice, as do (6) and (MCL2).

Thus the final estimate for \(9\overline{q_t^2}\) holds unchanged.
The right side of (8) now loses an additional
\(C_U+1000(1+U)e^{-U^2}<10^{-12}\delta^3\). This is still within the
AW2 margin and proves MCL3.
