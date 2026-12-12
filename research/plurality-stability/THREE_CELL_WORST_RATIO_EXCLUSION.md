# Excluding a minimum disagreement ratio at small angles

If balanced three-cell PIS or uniqueness fails, there is a
nonsimplex planar maximizer minimizing the ratio of disagreement
to simplex disagreement over **all** balanced partitions and
angles. Every such witness satisfies
\[
           10^{-90}<\theta=\arccos r<\arccos(.899).
                                                               \tag{WR1}
\]
In particular a proof of optimality and uniqueness for
\(0<r\le\cos(10^{-90})\) would suffice for the entire conjecture.
This is a restriction on where to look for the **minimum**.
A strict failure closer to one could have a still smaller ratio
at a larger angle. Thus (WR1) on its own does not change the
unrestricted intervals in the [coverage ledger](THREE_CELL_COVERAGE.md).

We use [RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests),
[uniform posterior rank](THREE_CELL_PREDICTOR_MASSES.md#uniform-rank-of-the-winner-scores)
and [automatic finite arms FA1–FA7](THREE_CELL_WORST_RATIO_ARMS.md).
The new steps continue the three tags to infinity, allow separate
two-ended interfaces as well as closed loops, and quantify the
[signed apex cancellation](THREE_CELL_UNIFORM_ARCLENGTH_APEX_CANCELLATION.md).
The argument uses no global graph or slope assumption.

Suppose to the contrary that \(\theta\le10^{-90}\) at an RR8
witness \(A\). Put \(h=\sin\theta,\ e=2\sin(\theta/2)\),
\(a=4000\theta^{1/3}\le4\cdot10^{-27}\), and use the orientation
of RR7. Then \(M>17\) in (FA4), there is exactly one triple
tie in \(B_M\), and its position \(p\) has norm \(P<2a\).
Write \(\phi\) and \(\phi_2\) for the standard scalar and planar
Gaussian densities.

## Continue the tags

First \(d=\gamma_2(A\ne T)\le4\sqrt{L_1(A)}<3\cdot10^{-42}\).
Indeed a mismatch of linear regret below \(t\) is in one of
three width-\(t\) neighborhoods of supporting lines. Use
\(6\phi(0)t+L_1/t\) with \(t=\sqrt{L_1}\), taking a limit at
zero. We need a price estimate proportional to \(h\).

Apply [CF3–CF4](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md#price-control-from-coarse-distance-alone)
with \(\lambda=\sqrt d+e<2\cdot10^{-21}\). These two signed and
unsigned measure estimates precede the numerical substitution
used for CF2. For each of the two repair fields use the same
cut at normalized displacement 80, with multiplier bound
\(3\cdot10^6\) and midpoint Lipschitz bound \(3\cdot10^7\).
The bounds on the fields and their volume columns need only
\(d<10^{-8}\), as in [the quantitative repair](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#gaussian-compact-replacements-with-polynomial-radius-cost).
The estimate for the difference of the two **normalized**
cut derivatives is at most
\[
 4(3\cdot10^7)\sqrt d\,\lambda+
 1100(3\cdot10^6)\lambda+819200\exp(-800)<7\cdot10^{-12}.
\]
The bound uses the wider-kernel tail from that proof. The
simplex derivatives vanish. The two volume columns have inverse
norm at most \(2\cdot10^5\) by the same repair construction.
The derivative at \(A\) is minus twice
the price applied to the volume column. In particular
\(\operatorname{osc}\beta<10^{-4}h\).

For each ray use its open tube \(s>0,\ |t|\le s/5\). For any
unit direction outside the three tubes the distance at radius
\(s\) to the reference cell's complement is at least
\(s/\sqrt{26}\). On radii \([6,6.1]\) the closed balls of
radius 1.01 about these points are entirely pure by FA4:
the reference depth exceeds .16 there, whereas the allowable
gap is below .015. By [CF5](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md#a-compact-seed-gives-confinement-at-all-exterior-radii)
each such pure ball gives a pure ball of the same radius with
center divided by \(r\). The raw score margin \(h/150\)
exceeds the price oscillation. The propagated radial intervals
overlap. Thus outside \(B_6\) every change is confined to the
three tubes.

Each tube contains only its two incident labels from radius
6 through radius 13, by (FA4). Indeed the spectator's linear
gap is at least \(\sqrt3 s/2\) in the ray coordinates. This
binary restriction continues to infinity. Here are the changes
to the guards of [the foreign-label removal EG0](THREE_CELL_EXTERIOR_BINARY_GRAPH_PROPAGATION.md#removing-a-foreign-label-by-a-remote-balance-repair-eg0).
For one tube let \(C\) be its spectator material at radii
above 13, of mass \(m\le\exp(-169/2)\). For \(x\in C\)
its conditional center \(rx\) is at distance greater than
6 from the inner disk \(B_6\) and from the support \(B_4\)
of the correcting fields. Outside the disk and that tube all
remaining spectator directions are separated by an angle
greater than \(\pi/2\), since \(2\arctan(1/5)<\pi/6\).
The central correction of EG0 works unchanged:
\(6\cdot10^5 m<10^{-14}\), and the quadratic cost bound
is \(10^{27}hm^2\). The wider-kernel Hessian estimate is on
the fixed central support, independent of the tube aperture.
The better of the two recolorings after the exact repair
therefore gains at least
\[
 m\left[h/100-7\exp(-18/h^2)-2\operatorname{osc}\beta
                          -10^{27}hm\right].
\]
This is positive if \(m>0\). Thus every exterior neighborhood
is missing a label up to null sets locally, including at the
sides of a tube, so there is no further **genuine** triple.
The argument needs no claim about isolated dormant score ties.

By [regular continuation G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
the three distinct single germs at \(p\) extend as disjoint
simple proper arcs of their fixed tags. An arc can only stop
at a genuine triple and cannot return to its only germ.
Local finiteness excludes accumulation of an escaping parameter
on a compact set. Every other component is a regular closed
binary loop or a proper two-ended binary arc.

## A uniform surface budget

Use unit-speed positions \(x_i(s)=p+u_i(s)\) on the three arms,
now for \(0\le s<\infty\), and the notation \(D_i,D,S,G\)
of (FA5) integrated on the whole half-line.
Set \(E=hE_{\rm rest}\). Use \(J_{ii}=J_d,\ J_{ij}=J_o\)
for \(i\ne j\), \(c_{ii}=2,\ c_{ij}=1/2\) and
\[
 \zeta_{ij}(s,t)=\log\frac{K_r(x_i(s),x_j(t))}{J_{ij}(s,t)},
 \quad
 H=h\sum_{i,j}c_{ij}\iint J_{ij}
           (\exp(\zeta_{ij})-1-\zeta_{ij})\,ds\,dt ,
\]
where \(K_r\) is the Euclidean arclength density in (FA5).
Write \(w(s)=\int_0^\infty(2J_d+J_o)(s,t)\,dt\). All
quantities are finite by [OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#an-unoriented-surface-bound-from-stability) and integrability of the
reference logarithmic terms. Keeping the exponential remainder
in (FA6) gives
\[
 .05G+H+E
  \le -\frac{3P^2}{1+r}\int hw
       -\frac{2}{1+r}p\cdot\int hw S .                          \tag{WR2}
\]
Only \(S'_r(A)\le S'_r(T)\) is needed here. There is no
truncation error. The proof of (FA5) uses angular positions
only at a length between .5 and .9. It applies with the same
constants, giving
\[
 .025G+H+E\le6000a^2,\qquad
             U=P^2+G+H+E\le10^{-47}.                           \tag{WR3}
\]
If \(U=0\) the arms are straight centered rays since \(D=0\),
there are no extra edges, and balance makes the sectors regular.
Suppose \(U>0\). Put \(R=\sqrt{1.6\log(1/U)}>13\), which may
be arbitrarily large, even compared with \(1/h\).

## Extra components including two-ended arcs

The three proper arms alone form the boundary of a three-region
partition \(B\). Indeed any two give a Jordan curve on the
one-point compactification, and the third joins its vertices
in one of the two complementary disks. Label the faces by the
incident tags. The positive orientation of the trivalent junction follows
from degree one in the simplex frame. The two adjacent labels
and their sides agree
with those of \(A\) along the full open arms by continuity
from the regular junction. In coordinates centered at \(p\)
we claim
\[
             \gamma_2((A-p)\ne(B-p))\le10^{-11}\sqrt U.         \tag{WR4}
\]
Here \(A-p\) denotes the translated partition, and the inequality
concerns label distance. We give details of the extension of
[CE3–CE4](THREE_CELL_COMPACT_EXTRA_INTERFACE_DELETION.md#a-uniform-variant-without-a-fixed-location-bound)
to possible unbounded components.

Call an extra edge long if it is two-ended or is a loop of
length at least \(h\). For \(|x-p|\le R+1,\ |x-y|\le h\),
\[
 K_r(x,y)\ge\frac{\phi_2(x)}{30h^2}\exp(-.001 R^2).
\]
Use \(|y-rx|/h\le 1+h(R+2)\) and
\((1+b)^2/2\le1+b^2\). From each long-edge point in
\(B_R(p)\), integrate the next \(h/2\) of its own edge,
periodically on a loop. The coefficient is two. Thus
\(\nu(\text{long edges in }B_R(p))\le30\exp(.001R^2)E\)
with \(d\nu=\phi_2\,d\mathcal H^1\).

Fill the loops of length below \(h\) by their adjacent exterior
labels, keeping only outermost such fills. The fills cannot
contain any part of a proper arm or two-ended curve. Their
diameters are at most \(h\), so local finiteness also holds
for their fills. A short loop of length \(l\) with fill meeting
\(B_R(p)\) lies in \(B_{R+1}(p)\). The density \(\phi_2(x-p)\)
on its fill is bounded by the minimum of \(\phi_2\) on the loop
times \(\exp(.001R^2)\), since \((h+P)(R+3)<.001R^2\).
Use the preceding kernel bound on all pairs on this loop and
area at most \(l^2/(4\pi)\). Its filled mass under the translated
law is at most \(2\exp(.002R^2)\) times its contribution to \(E\).

For the resulting assignment every circle about \(p\) meets
the proper skeleton. On almost every circle the label difference
from \(B\) vanishes on an open interval about a skeleton crossing.
Its jumps can occur only at remaining extra edges. Thus its
angular width is at most \(2\pi\) times the number of long-edge
crossings. Integrate in radius, using the radial projection
Jacobian at most one. Since
\(\phi_2(x-p)/\phi_2(x)\le\exp(P R+P^2/2)<2\)
there, the total difference including the fills and tail is
at most
\[
       500R\exp(.002R^2)U+\exp(-R^2/2)<10^{-11}\sqrt U .
\]
This proves (WR4). All polynomial factors in \(R\) here
are charged against explicit powers of \(U\).

## Explicit signed balance on the three arms

Write \(t_i(s)=|u_i(s)|,\ \delta_i(s)=s-t_i(s)\).
The delay \(\delta_i\) is nonnegative and nondecreasing. Hence
\[
  \phi(s)\delta_i(s)\le \int_s^\infty \phi(t)t\delta_i(t)\,dt
                  \le G,\qquad
       \delta_i(R)<3 U^{.2},\qquad \delta_i(.5)<3G .             \tag{WR5}
\]
The last strict signs may be read as non-strict when \(G=0\).
No arm at parameter \(s\ge R\) visits \(B_{.95R}(p)\).
Otherwise, starting at that visit take .01 of arclength and
for each of its points the next \(h\) on the same arm.
Both positions have physical norm below \(.96R\).
On these pairs
\[
 \zeta_{ii}\ge(1-.96^2)R^2/(1+r)-1/2>5
\]
by the expression of the joint density using the squared
chord and the two squared radii. Thus the remainder is at
least \(\exp(\zeta_{ii})/2\). Use \(r>.999\) and the chord bound \(h\) to obtain
\(K_r\ge\exp(-.47R^2-1/2)/(4\pi^2h^2)\).
Integration over these pairs with coefficient two forces \(H>10^{-4}\exp(-.47 R^2)>U\), impossible.
This estimate bounds visits even when the arm eventually
extends arbitrarily far outside the original disk \(B_M\).

Choose \(v_i=u_i(.5)/t_i(.5)\). At that arclength both labels
win, hence \(|v_i-\omega_i|\le40a\) by (FA4) and
\(|p|\le2a\), where \(\omega_i\) is the corresponding reference
ray. Rotate the reference so its first ray equals \(v_1\).
Write \(\tau_i\) for the rotated rays in positive order, \(J\)
for a positive quarter turn and \(b_i\) for the signed small
angle from \(\tau_i\) to \(v_i\). Then \(b_1=0,\ |b_i|\le200a\).
Number the labels so that label \(i\) lies between \(\tau_i\)
and \(\tau_{i+1}\) in the reference. We will need the sharper
bound \(30\sqrt U\) for these angles even if \(U\ll a^2\).

For each arm suppress the index and put \(B(s)=|u(s)-sv|\).
The arclength bounds give
\[
 B(s)\le
 \begin{cases}
    \sqrt{6sG},&s\le.5,\\
    \sqrt{(2s-1)D_i(s)}+6sG,&s\ge.5 .
 \end{cases}                                                    \tag{WR6}
\]
For the first line integrate \(|u'-v|^2\) up to .5,
obtaining \(2\delta(.5)\). The second is the chord
inequality of OA4 with anchor .5, followed by (WR5).
Consequently
\[
 \int_0^\infty\phi B\le4\sqrt G,\qquad
 0\le \int_0^\infty \phi(s)(s-v\cdot u(s))\,ds\le 10G.
\]
Use Cauchy–Schwarz and, for the second bound, divide
\(D_i+B^2\) by \(2s\). Below .5 the quotient is bounded by
\(6G\). Above .5 bound it by \(3D_i+36sG^2\).

Take \(t_0=U^{.37},\ t_1=.95R\).
For \(t_i(s)\in[t_0,t_1]\), we have \(s\le R\) and the
angle \(\eta_i(s)\) from \(v_i\) to \(u_i(s)\) obeys
\[
                        |\eta_i(s)|\le 8U^{.1}.
\]
Indeed below .5 divide (WR6) by \(s\ge t_0\).
Above .5 use \(D_i(s)\le 6sU^{.2}\), so
\(B(s)/s\le \sqrt{12}U^{.1}+6G\le4U^{.1}\).
The angle is at most twice this relative distance.
Each arm's crossings therefore lie in its own disjoint
angular strip. In the annular gaps the skeleton \(B\)
has the corresponding reference labels: each arm has
net crossing number one, and each incident tag is fixed.
In what follows \(B(s)\) denotes only the displacement
bound above, and \(B\) without argument the partition.

Set \(L_i^v=\int_0^\infty\phi(s)Jv_i\cdot u_i(s)\,ds\).
The finite accuracy form of signed coarea is
\[
 \left|
 \sqrt{2\pi}\big(\gamma_2(B_i-p)-1/3\big)
 -\phi(0)(b_{i+1}-b_i)-(L^v_{i+1}-L^v_i)
 \right|\le 10^{-6}\sqrt U.                                     \tag{WR7}
\]
Here \(B_i-p\) translates the cell by \(-p\).
For clarity, on a generic circle the angular shift from
\(v_i\) is the sum of \(\eta_i(s)\) with signs
\(\operatorname{sgn}t_i'(s)\) over the crossings. This follows
by integrating the angular step function: moving outward along
the arm, the determinant of its tangent and the positive circle
tangent has the sign of \(t_i'\). The incident labels have
a fixed order along the oriented arm. This is the signed
formula [SA1](THREE_CELL_UNIFORM_ARCLENGTH_APEX_CANCELLATION.md#balance-as-a-signed-integral-of-crossings).
The shift enters negatively at the lower endpoint and positively
at the upper. After multiplication by \(\sqrt{2\pi}\), the
integrated shift equals
\(\int \phi(t)t t'\eta\,ds\) on \(t=t_i(s)\in[t_0,t_1]\).
The reference with rays \(v_i\) has exact normalized mass
shift \(\phi(0)(b_{i+1}-b_i)\).

Here are bounds for every replacement in that formula.

* The missing inner and outer Gaussian areas total at most
  \(U^{.74}/2+U^{.722}\). For the omitted part of each
  \(L_i^v\), either \(s\le t_0+3G\le2t_0\) or
  \(s\ge .95R\), giving a cost at most \(2U^{.74}+U^{.722}\).
  Indeed \(t<t_0\) is impossible for \(.5\le s\le R\)
  by (WR5), and for \(s>R\) by the no-visit estimate.
* On the retained interval
  \(1\le\phi(t)/\phi(s)\le1+6R U^{.2}\).
  Also \(t|\eta|\le2B(s)\) and
  \(|\eta-\sin\eta|\le (64/6)U^{.2}|\eta|\).
  Restoring \(\phi(s)\) and then replacing the angle by
  its sine costs at most \(8(6R+11)U^{.2}\sqrt U\) per arm,
  since \(|t'|\le1\).
* Replacing \(t'\) by one costs at most
  \(\int_0^R s\phi(s)\delta'(s)\,ds\le(2R+3)G\).
  Integrate by parts and use (WR5) at the endpoint.
  In the integral, \(\int_0^R\phi\delta\le RG\)
  and \(\int_0^R s^2\phi\delta\le RG\) would give \(3RG\)
  including the endpoint. For the stated bound use instead
  \(\int_0^R\phi\delta\le3G\) by splitting at .5 and
  \(\int s\phi\delta\le G\).
  Now \(t\sin\eta=Jv_i\cdot u_i(s)\).

Summing gives (WR7). For estimates involving \(R U^\gamma\)
below, use monotonicity on \(U\le10^{-47}\) whenever
\(\gamma\ge.1\), by \(R^2=1.6\log(1/U)\).

For the actual cells,
\[
 \gamma_2(A_i-p)=1/3+
   \frac{\sqrt3}{2\sqrt{2\pi}}(\tau_i+\tau_{i+1})\cdot p
                           +\varepsilon_i,\qquad
             |\varepsilon_i|\le10^{-15}\sqrt U .
\]
Taylor expansion of the translated density has integrated
remainder at most \(P^2\), using the absolute second Gaussian
derivative. The first moment differs from that of the rotated
reference by at most \(\sqrt d+100a\), using Cauchy–Schwarz
before the rotation and then the known reference centroid.
Apply (WR4) and (WR7). With \(L_i^\tau\) defined as \(L_i^v\)
using \(\tau_i\) in place of \(v_i\), this gives
\[
 \begin{split}
 |b_i|&\le30\sqrt U,\qquad
 |L_i^\tau-L_i^v-\phi(0)b_i|\le 2000U,\\
 \left| L_{i+1}^\tau-L_i^\tau
          -\tfrac{\sqrt3}{2}(\tau_i+\tau_{i+1})\cdot p\right|
       &\le2\cdot10^{-6}\sqrt U .
 \end{split}
\]
Indeed each \(b_i\) is adjacent to \(b_1=0\) and
\(|L_i^v|\le4\sqrt G\), giving the first estimate from (WR7)
after solving for the angle. Rotate the longitudinal
and transverse integrals, using the \(10G\) longitudinal
bound following (WR6) and \(\int s\phi(s)\,ds=\phi(0)\)
on the half-line. The longitudinal error relative to
\(\tau_i\) is at most \(1000U\).

Since \(J\tau_{i+1}-J\tau_i=-\sqrt3(\tau_i+\tau_{i+1})\),
the three numbers \(L_i^\tau+J\tau_i\cdot p/2\) differ
by at most \(2\cdot10^{-6}\sqrt U\).
Use \(\sum_i\tau_i=0\) and
\(\sum_i(J\tau_i)(J\tau_i)^\top=3I/2\). We conclude
\[
             \left|\int_0^\infty\phi S+\tfrac34p\right|
                        \le10^{-5}\sqrt U .                   \tag{WR8}
\]

## Absorb the whole displacement

The two same-ray marginals in \(hw\) contribute
\(\phi(s)\Phi(rs/h)/\pi\). For the cross marginal the kernel
is bounded above by
\(\exp(-(s^2+t^2)/(2h^2))/(4\pi^2h^2)\).
Consequently
\[
       |hw(s)-\phi(s)/\pi|\le\phi(s)\exp(-s^2/(4h^2)).
\]
Its integral is at most \(2h\). On \(s\le.5\), (WR6) and
the improved angles give \(|S(s)|\le100\sqrt{sU}\).
On the whole line \(\int_0^\infty\phi|S|\le100\sqrt U\).
Thus the error of using \(\phi/\pi\) in the vector integral
in (WR2) is at most
\((200h+100\exp(-1/(16h^2)))\sqrt U\).
By (WR8) the leading displacement terms in (WR2) cancel
exactly. In particular
\[
                  .05G+H+E\le 3\cdot10^{-5}U .                \tag{WR9}
\]

If \(P>0\), some \(\tau_i\) has \(p\cdot\tau_i\le-P/2\).
On \([1,3]\), (WR5)–(WR6) and \(|b_i|\le30\sqrt U\)
give \(|u_i(s)-s\tau_i|\le300\sqrt U<.01\).
On the same arm take \(1\le s\le2\) and
\(s\le t\le s+h/2\). The unshifted exponent gain is
nonnegative by arclength, and the shift contributes
\[
       -\frac{P^2+p\cdot(u_i(s)+u_i(t))}{1+r}\ge .4P .
\]
The exponential remainder is at least \(.08P^2\).
On this strip \(2hJ_d=\phi(s)\phi((t-rs)/h)/(\pi h)\),
where \(\phi(s)>.05\) and the other density is above .32.
Thus
\[
                  H\ge .08P^2\frac{.05\cdot.32}{2\pi}
                       >10^{-4}P^2 .
\]
For \(P=0\) keep \(H\ge0\). In either case
\(.05G+H+E\ge U/10001\), contradicting (WR9).
This proves (WR1).

## A failure must propagate to the next angular band

In fact let \(A\) be **any** nonsimplex maximizer at
\(0<\theta\le10^{-90}\) with \(S'_r(A)\le S'_r(T)\).
For a fixed competitor put
\(g_A(u)=S_{\cos u}(A)-S_{\cos u}(T)\).
Then
\[
                        g_A(2\theta)>2g_A(\theta).               \tag{WR10}
\]
Indeed \(g_A(\theta)\ge0\). A failure of (WR10) would imply
\(W_A\le W_T\), hence (R) of RR1. Check the dependencies
of the proof above. The known upper interval excludes
\(\theta\le10^{-165}\), so the bound \(M<26\) still holds.
RR7 and RR17 use only maximality and (R). The posterior
bounds use \(W_A/\tan^2\theta<.0601\), supplied by (R) and
RR12. FA1–FA4 and the degree argument therefore apply.
For (WR2)–(WR9) we used the derivative inequality in place
of the exact proportionality from RR8. This yields the same
contradiction. Dimension reduction applies throughout to
the maximizing partition, preserving its entire stability curve.

For \(0<t\le10^{-90}\), a value or uniqueness failure anywhere
in \(0<u\le t\) now forces a **strict** value failure somewhere
in \(t<u\le2t\). To see this, maximize \(g_A(u)\) over balanced
partitions and angles \(0<u\le t\). If positive, the maximum
is attained by compactness away from zero as in RR8, using
the known upper interval near zero. For an equality-only failure
choose a nonsimplex attaining zero at its angle. At the attaining
pair \((A,\theta)\), the left derivative in angle is nonnegative,
even at the upper boundary \(t\). Thus
\(\sin\theta(S'_r(T)-S'_r(A))\ge0\). By (WR10),
\(g_A(2\theta)>2g_A(\theta)\ge0\), so \(2\theta>t\)
by the choice of maximum. This proves the assertion.

In particular a **value** comparison on just \(t<u\le2t\)
suffices for both value and uniqueness down to angle zero.
This conclusion needs no optimality input at the doubled angle
when testing a particular maximizer. The comparison on that
band is itself open for \(t=10^{-90}\).

## Scope and verification

The argument uses the two-step slack and the derivative sign
simultaneously. The former follows from comparison at twice
the angle in RR8. A minimizer over a truncated angle interval
can lose that comparison at its endpoint. The proof does not
apply to an arbitrary right contact without that extra input.

The [scalar checker](check_three_cell_worst_ratio_exclusion.py)
bounds the displayed numerical margins at the indicated endpoints.
The [posterior rank](check_three_cell_posterior_rank.py) and
[finite-arm](check_three_cell_worst_ratio_arms.py) checks remain
separate prerequisites.

```sh
.venv/bin/python -B research/plurality-stability/check_three_cell_worst_ratio_exclusion.py
```
