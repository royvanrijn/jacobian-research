# A finite three-arm test for Gaussian rigidity

Consider a balanced planar Gaussian three-cell maximizer \(A\)
at \(.902\le r<1\). Let \(T\) be the regular simplex,
\(h=\sqrt{1-r^2}\), and suppose
\[
                        S'_r(A)\le S'_r(T).                    \tag{F}
\]
Differentiate with the partition fixed. All lengths are physical.
Use the actual jump graph, and call a point in the closures of
all three strict winners a genuine junction.

**FR1 (finite arms).** Suppose the two-step disagreement
\(W_A=2N_A(\theta)-N_A(2\theta)\) is at most \(W_T\), where
\(\theta=\arccos r,\ N_A(t)=1-S_{\cos t}(A)\).
If a genuine junction \(p\) with \(|p|\le .00002\) has three
outgoing edges of distinct pair types each of length at least
20 before the next junction, then \(A\) is the simplex.
There is no restriction on other junctions, the radii reached
by the edges, or the topology past these three segments.
Thus at a nonsimplex [minimum ratio RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
any adjusted triple tie in this central disk must have an
incident edge reaching another junction in length less than
20. Indeed [RT1](THREE_CELL_RECEIVER_TRANSFER.md) makes such
a tie regular.

**FR2 (isolated junction).** Even without the two-step bound,
if there is a genuine junction within .00007 of the origin
and no other genuine junction in \(B_{21}(0)\), then \(A\)
is the simplex. More generally the junction may be a nonempty
cluster within .00007 of diameter at most \(h/(1000\sqrt r)\),
with no other genuine junction in \(B_{21}(0)\). Apply
[JA1](THREE_CELL_JUNCTION_ARCLENGTH.md) to collapse the cluster
and obtain trivalence. Every edge leaving it for another
junction has length at least \(21-.00007>25h/\sqrt r\).
The three germs have different tags. A return to the same
vertex would require the same tag on two germs. Hence the
three initial segments in FR1 are available.

In FR1 trivalence also follows from RT1. The local structure
and continuation used here are those of
[G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md). In both results
the usual label, orthogonal and null-set symmetries apply.
Neither hypothesis on the junctions has been established
for general failure witnesses.

The main point is to stop the arms at their **first** crossings
of a common circle. This gives a partition of the disk whose
volume errors can be integrated with signs. A later visit can
only affect a radius the arm crosses inward. Short delays pay
for such crossings directly. For long delays the diagonal
surface remainder pays, even on an arm of finite length. This
recovers a simplex frame without an initial alignment.

## Truncating the surface comparison

Write \(P=|p|,\ X=\max(P,10^{-27})\).
Follow each of the three tagged edges for length 20. Write
its position \(p+u_i(s)\) with unit speed from \(p\).
For scalar integrals only, extend each \(u_i\) by a straight
unit-speed path after 20. Put
\[
 t_i=|u_i|,\quad \delta_i=s-t_i,\quad D_i=s^2-t_i^2,\quad
 G_i=\int_0^\infty\phi D_i,\quad G=\sum_iG_i,\quad S=\sum_i u_i,
\]
with \(\phi\) the standard scalar Gaussian density. Unmarked
integrals below are over the positive half-line.
Use \(J_{ij},c_{ij},K_r,\zeta_{ij},\mathcal J_r\) from
[UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md#a-geometric-bound-with-no-small-noise-condition).
Keep the nonnegative exponential remainder \(H\) there only
on the three segments, i.e. both parameters at most 20.
Let \(E\) be \(h\) times all other actual surface interactions,
including ordered cross terms with the segments. Set \(Q=H+E\).

By (F) and [OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md)
we have \(\Delta=h(\mathcal J_r(A)-\mathcal J_r(T))\le0\).
The arclength comparison in UA1 (1)–(2) gives
\[
\begin{split}
 \Delta&\ge Q+\frac{\int\phi f(\sum_i D_i-3P^2-2p\cdot S)}
                              {\pi(1+r)}-\epsilon,\\
 .119G+Q&\le .252P^2+.34P\int\phi|S|+\epsilon,
 \qquad \epsilon=10^{-79},                                   \tag{1}
\end{split}
\]
where \(f\) is the UA1 marginal. The linear part of the proof
uses only unit speed and common initial point. To justify the
truncation, the extra linear terms have upper bound \(hJ_{ij}\)
times \(1\) plus the reference negative log exponential factor,
since the actual Gaussian exponent is nonpositive. This bound
decreases with the reference squared Mahalanobis distance \(q\)
as \((1+q/2)e^{-q/2}\), hence is largest on the same ray.
There \(hJ_d\) is \(1/(2\pi)\) times the correlated normal law,
and \(q=s^2+Z^2\) conditional on \(s\), with \(Z\) standard
normal. Sum the coefficients (nine), bound either parameter
above 20 by symmetry and integrate
\((3+s^2)\phi(s)/2\) there to obtain the stated error.
No cost for continuing a surface in the actual partition is
assumed.

The bound \(|S|\le3s\) gives \(G<.00024,\ Q<.000029\).
Use \(v_i=u_i(.5)/t_i(.5)\) and \(B_i=|u_i-sv_i|\). By
[WR5–WR6](THREE_CELL_WORST_RATIO_EXCLUSION.md#explicit-signed-balance-on-the-three-arms)
and [AS2 (4)](THREE_CELL_AXIS_SEPARATION.md#estimates-on-the-three-arms),
\[
\begin{gathered}
 \delta_i\ \text{nondecreasing},\quad
 \phi(s)\delta_i(s)\le G_i,\quad\delta_i(.5)\le3G_i,\quad
 \int\phi\delta_i'=\int s\phi\delta_i\le G_i,\\
 B_i\le\sqrt{6sG_i}\ (s\le.5),\qquad
 B_i\le\sqrt{(2s-1)D_i}+6sG_i\ (s\ge.5),\\
 \int\phi B_i\le1.4\sqrt{G_i},\qquad
 \int\phi(s)(s-v_i\cdot u_i(s))\,ds\le10G_i .                \tag{2}
\end{gathered}
\]
These estimates use no initial directions of the germs.
For \(s\ge.5\) we also use \(B_i/s\le2\sqrt{\delta_i}+6G_i\).

## The charge for replacing the inside of a disk

For a radius \(2.35\le T_0\le R\) reached by all three segments,
stop each at its first hit of that radius about \(p\).
These three simple arcs partition the disk into three faces.
Label them by the traces at the vertex. The traces along each
open stopped arc agree with the original ones because the
pair and its sides stay fixed. Write \(B\) for this assignment
inside the disk. Use translated normalized measure
\(d\mu(x)=\sqrt{2\pi}\,d\gamma_2(x-p)\), so in polar coordinates
about \(p\) its density is \(t\phi(t)\,dt\,d\alpha\).
We claim
\[
 \mu\{x\in B_{T_0}(p):A(x)\ne B(x)\}
          \le \pi R e^2 G+C Q,                               \tag{3}
\]
where \(e^2=\exp(2)\) and the permitted rows are
\[
\begin{array}{c|rr}
 R & C\text{ in FR1}& C\text{ in FR2}\\\hline
 2.35&1000&1000\\
 7&14000&4100\\
 12&2000000&2000000
\end{array}
\]

### Returns of the segments

A circle below the stopping radius met by a later portion of
a segment has an inward crossing on that portion, for almost
every such radius. Charge the whole circle by radial coarea.
For \(D_i<4\) the resulting cost is bounded in sum by
\(\pi R e^2G\), since \(\phi(t_i)\le e^2\phi(s)\) and
\((-t_i')_+\le\delta_i'/2\).

At \(D_i(s)\ge4,\ t_i(s)\le R\), use both neighbors
\(s'=s\pm uh,\ 0\le u\le1\), when available. Write
\(x=p+u_i(s),\ y=p+u_i(s')\). As in
[AS2 (6)–(7)](THREE_CELL_AXIS_SEPARATION.md#charge-late-returns-to-the-exponential-remainder),
\[
 \zeta_{ii}\ge
 \frac{D_i(s)+D_i(s')-2P(2R+h)-2P^2}{2(1+r)},\qquad
 h^2K_r(x,y)\ge
 \frac{.999\,\phi(t_i(s))}{(2\pi)^{3/2}}
            e^{-(u+.23(R+.0001))^2/2}.
\]
The bound .999 follows from \(RP+P^2/2<.001\).
The diagonal remainder is the actual kernel times
\(1-(1+\zeta_{ii})e^{-\zeta_{ii}}\), with coefficient \(2h\).
Since \(D_i\) is nondecreasing, the bracket is above .58
forward and .25 backward. If the forward neighbor would
exceed 20, \(s>19\) and \(D_i(s)>19^2-12^2\), so the backward
bracket alone exceeds .81. Thus the cost from these radii
is at most \(CH\), by multiplying the bound for
\(\int\phi(t_i)\,ds\) by \(2\pi R\). Explicitly it suffices that
\[
 \frac{2\pi R(2\pi)^{3/2}}
 {2\cdot.999\cdot.81\int_0^1\exp(-(u+.23(R+.0001))^2/2)\,du}
 <C .
\]

### Other interfaces, with arbitrary junctions

For FR1 use connected components of the full locally finite
jump graph. A short component has total length \(l<h/2\).
It is compact by local finiteness and connectedness. Fill its
bounded faces by the exterior label, retaining only outermost
fills. No such fill can contain any part of the stopped arms.
It would then contain their entire connected component,
of diameter at least 2.35. A short fill has diameter at
most \(h/2\).
The fills are locally finite. The unbounded face has a
consistent adjacent label along its boundary by planar
separation and local finiteness of the jump graph.

For any point \(x\) on a remaining component within the disk
and off the three length-20 segments, at least \(h/2\) of
the graph lies in its \(h/2\)-ball. Either the whole component
is there or use a path to the sphere. All its interactions
with that point count in \(E\) with coefficient at least
\(1/2\). Put \(k(a)=\exp(-(.5+.23(a+.0001))^2/2)\).
The kernel on this ball is at least
\(k(R)\phi_2(x)/(2\pi h^2)\), with \(\phi_2\) the planar
Gaussian density. Thus the original Gaussian length of these
extra pieces is at most \(8\pi E/k(R)\).
On almost every circle not charged for a segment return the
mismatch vanishes near each stopped crossing. A nonzero
mismatch requires at least two extra crossings. By coarea
the normalized mismatch therefore costs at most
\(\sqrt{2\pi}\,\pi R\cdot1.002\cdot8\pi E/k(R)\).

For a short fill meeting the disk use all ordered pairs
on its component with \(k(R+.22)\). Its area is at most
\(\pi l^2\) and its translated density is at most
\(\exp(.219(R+.3))\) times the minimum original density on
the component. Hence the normalized charge is at most
\[
 \sqrt{2\pi}\,4\pi^2 h\exp(.219(R+.3))/k(R+.22)
\]
times that component's contribution to \(E\).
These two charges use disjoint first endpoints, so their
maximum suffices.

In FR2 all interfaces encountered inside radius \(R+1\)
apart from the three germs are binary away from the vertex.
Use the [WR4 loop filling](THREE_CELL_WORST_RATIO_EXCLUSION.md#extra-components-including-two-ended-arcs)
with short loops of length below \(h\), diameter at most
\(h/2\) and area at most \(l^2/(4\pi)\). A long extra point
supplies \(h/2\) in each direction along its same tag with
coefficient two, since it is at arclength at least 20 from
the vertex along any incident edge, or on another curve.
This improves \(8\pi\) to \(\pi\) in the length bound. The
short-loop coefficient also improves. This proves (3).

## Finding the directions and integrating the widths

First stop at \(T_0=2.35\). All arms reach it by parameter
2.37, since \(\delta_i(2.37)\le G_i/\phi(2.37)<.02\).
At radii from .1 to 2.35 all stopped crossings lie within
.21 radians of their own \(v_i\), by (2) and
\(\sin|\angle(v_i,u_i)|\le B_i/s\) when \(B_i<s\).
If two directions are within .67, the three strips are
covered by at most two arcs of total width \(.67+4(.21)\).
On the complementary annular gaps \(B\) uses at most two
labels, by connectedness. The third label of \(A\) then
has original mass at most
\[
 \frac{.67+4(.21)}{2\pi}+1-e^{-.005}+e^{-2.35^2/2}
       +\frac{\pi(2.35)e^2G+1000Q}{\sqrt{2\pi}}+P<1/3 .
\]
This uses (3) and translation in total variation. Hence
the three directions have pairwise separations above .67.

Now take \(R=7\) for \(X\ge10^{-7}\), and \(R=12\) otherwise.
Use \(S_0\) solving \(\phi(S_0)=50G\), capped at \(R+.02\),
taking the cap when \(G=0\). Put \(T_0=S_0-.02>2.35\).
Since \(\delta_i(S_0)\le .02\), every first hit occurs by
\(S_0\). The discarded tail is
\[
           e^{-T_0^2/2}\le160G+.00025X.                      \tag{4}
\]
Indeed use \(\exp(.02 S_0)\) in the uncapped case.
On \(100G\le t\le T_0\) the stopped crossings lie in
disjoint angular strips of half-width .30 about \(v_i\),
by (2). At zero radius ignore the vertex. Each arm has
net outward crossing number one on almost every circle
in this range. Thus across each strip the two adjacent
labels change and are those of its tag. This identifies
the faces on the gaps by the shared labels.

Order \(v_i\) cyclically and label face \(i\) between
\(v_i,v_{i+1}\) in this order. Let \(T_v\) be that fan,
\(J\) a positive quarter turn, and \(\tau_i\) the regular
rays with \(\tau_1=v_1\) in the same order. Take the lifted
angles \(b_i\) from \(\tau_i\) to \(v_i\) using the common
cut at the first ray, with \(b_1=0\). Define
\[
 M_i=\int\phi Jv_i\cdot u_i,\quad K_i=M_i+\phi(0)b_i,\quad
 D=cG+CQ+.001X,\qquad
 c=\begin{cases}800&R=7,\\900&R=12.\end{cases}
\]
With \(C\) from (3), we obtain
\[
\begin{split}
 \big|\sqrt{2\pi}(\gamma_2(A_i-p)-1/3)-(K_{i+1}-K_i)\big|&\le D,\\
 \sqrt{2\pi}\,d(A-p,T_v)&\le D+3\sqrt G .                    \tag{5}
\end{split}
\]
Here \(d\) is Gaussian label distance. For detail, apply the
[signed crossing identity SA1](THREE_CELL_UNIFORM_ARCLENGTH_APEX_CANCELLATION.md#balance-as-a-signed-integral-of-crossings)
inside the stopped disk. It uses only the labels on the
gaps and the sides of each arc. The integral per arm is
\(\int\phi(t_i)t_i t_i'\eta_i\) over the retained part,
where \(\eta_i\) is the signed angle from \(v_i\).
The straight widths contribute \(\phi(0)(b_{i+1}-b_i)\).
We have \(D_i\le2S_0(.02)<.49\), so changing the density
to \(\phi(s)\) costs at most \(.65R(.30)G_i\).
Replacing the angle by its sine costs \(10G_i\), since
\(|\eta-\sin\eta|\le1-\cos\eta\). Restoring \(t_i'=1\)
costs at most \(R G_i\) by (2). The retained integrand is now
the one in \(M_i\). For the mismatch use absolute angular
shifts, bounding \(t_i|\eta_i|\le1.02 B_i\), and
\(|t_i'|\le1\). This gives \(3\sqrt G\) for all three
arms after the density replacement.

Omitted inner parameters have \(s\le103G\) by (2) and
\(\delta_i(S_0)\le.02\). Missing linear integrals for a
pair of arms cost at most \(.4(103G)^2+2\phi(T_0)\).
The omitted normalized mass costs at most
\(\sqrt{2\pi}(5000G^2+e^{-T_0^2/2})\).
Together with (3) and (4) these prove (5).
In particular no direction constraint was needed on a
return after a first hit.

## Cancellation and the diagonal reserve

Put \(a=\max|b_i|,\ I=\int\phi S\). Translation by \(p\)
changes each probability by at most \(\phi(0)P\). Comparing
each \(K_i\) to \(K_1\) and using (2) gives
\[
 a\le5.1\sqrt G+2.51D+2.6X,\qquad
 \int\phi |S|\le2.5\sqrt G+.8a .                             \tag{6}
\]
For the first inequality use
\(|M_i|+|M_1|\le1.4\sqrt{2G}\).
Write
\[
 x=\sqrt G/X,\quad y=Q/X^2,\quad d_0=D/X,\quad A_0=a/X .
\]
By construction \(d_0\le.056x^2+.287y+.001\),
\(A_0\le5.1x+2.51d_0+2.6\). Substituting (6) into (1)
gives
\[
 .080x^2+.80y\le 1+2.24x,\qquad
 x<29,\quad y<21,\quad d_0<54 .                              \tag{7}
\]

Let \(T_\tau\) denote the regular fan at the rotated rays.
The normalized mismatch with \(A-p\) is at most
\(D+3\sqrt G+.8a\), including the two angular changes.
Expand the density on \(A-p\) to recover balance.
The normalized quadratic translation error is at most
\(\sqrt{2\pi}P^2\) by integrating the absolute second
derivative. The normalized centroid error of each face
relative to \(T_\tau\) is at most
\[
 R(D+3\sqrt G+.8a)+\sqrt{2\pi}(R+1/R)e^{-R^2/2}.
\]
This uses the mismatch up to radius \(R\) and the radial
first moment beyond. Since the regular normalized centroid is
\(\sqrt3(\tau_i+\tau_{i+1})/2\), (5) now bounds the range
of \(K_i+J\tau_i\cdot p/2\) by
\[
              D+P R(D+3\sqrt G+.8a)+3X^2 .
\]
As in [AS2 (10)](THREE_CELL_AXIS_SEPARATION.md#cancellation-and-the-strict-remainder),
summing three numbers against \(J\tau_i\) costs at most
their range. The moment matrix of these vectors is \(3I_2/2\).
To pass from \(\sum J\tau_i K_i\) to \(I\) allow \(10G\)
for longitudinal components, \(2a\sqrt G\) for rotating
\(M_2,M_3\) and \(.4a^2\) by Taylor for the ray rotations.
Consequently
\[
\begin{split}
 |I+3p/4|/X
 &\le d_0+X[10x^2+2A_0x+.4 A_0^2+
             R(d_0+3x+.8A_0)+3]\\
 &\le 1.18d_0+.014x^2+.0021x+.0048 .                         \tag{8}
\end{split}
\]
Indeed \(RX\le7(.00007)\), so one may use \(R=7\)
after replacing \(X\) by .00007, or even 10.
Use \(2A_0x\le A_0^2+x^2,\ 8A_0\le A_0^2+16\) and
\(A_0^2\le3(5.1^2x^2+2.51^2\cdot54d_0+2.6^2)\).

Center \(f\) at \(z=\int s\phi f/\phi(0)\) as in
[UA1 (8)–(9)](THREE_CELL_UNIFORM_ARM_COMPARISON.md#paying-for-displacement-at-every-correlation-in-the-band).
The bound \(|\int\phi(f-z)S|\le.18\sqrt G\) follows from
the same three terms, taking \(6\phi(0)\cdot29(.00007)\)
for the last coefficient per \(\sqrt{G_i}\).
The constant displacement term costs at most \(.016P^2\)
after cancellation since \(z-2\int\phi f<.062\).
Hence (1) and (8) give
\[
 .119x^2+y\le .016+.34(|I+3p/4|/X+.18x)+\epsilon/X^2,
 \qquad
 .091x^2+.88y\le .019+.064x .                                \tag{9}
\]
In particular \(x<1,\ y<.035,\ A_0<9\).

If \(P=X\), use [UA1 (10)](THREE_CELL_UNIFORM_ARM_COMPARISON.md#paying-for-displacement-at-every-correlation-in-the-band)
on the three diagonal squares of side 20. The same proof gives
\(H>.038P^2\). Explicitly, with \(a_i=(-p\cdot\tau_i)_+\),
\(B_i^*=|u_i-s\tau_i|\), the exponential remainder dominates
\(Y^2/2-YZ\) for
\[
 Y=a_i(s+t)/(1+r),\qquad
 Z=(P^2+P(B_i^*(s)+B_i^*(t)))/(1+r).
\]
The full quadrant \(Y^2/2\) integral summed over the three
arms gives at least \(P^2/(8\pi)\) by the UA1 conditional
second moment and \(\sum a_i^2\ge P^2/2\). Truncation costs
less than \(10^{-79}P^2\) by the same normal tail as in (1),
using \((s+t)^2\le2(s^2+t^2)\).
By (2) and Cauchy–Schwarz as in AS2,
\[
 \int\phi(1+s)B_i^*
 \le (.4+\sqrt{10})\sqrt G+(6G+a)(\phi(0)+.5)<.00085 .
\]
The \(YZ\) term costs at most
\(P^2(2P+4\cdot.00085)/(\pi(1+r)^2)\) per arm.
This contradicts (9). Thus
\[
 P<10^{-27},\qquad d(A,T_\tau)<10^{-25} .                    \tag{10}
\]
The distance follows by (5), rotation, (9) and translation.
This conclusion alone is approximate, because the arm
comparison was truncated.

## From the finite estimate to exact rigidity

We verify the source test [AS4 (13)](THREE_CELL_AXIS_SEPARATION.md#a-fixed-disk-for-the-entire-gap)
in the frame \(T_\tau\). If \(h\le10^{-7}\), a winner at
\(|x|\le5\) with linear gap above .00005 forces mismatch
throughout its own label on the radius-\(10^{-6}\) disk
there. By [FA2](THREE_CELL_WORST_RATIO_ARMS.md#a-density-estimate-with-physical-radius)
this gives mismatch mass at least
\(10^{-12}\exp(-12.5)/2800>10^{-25}\).
For FR2, FA2 is stated with a two-step hypothesis but its
proof uses only FA1, the disk and kernel estimates there,
and a winning score above \(1/4\). FA1 applies to arbitrary
maximizers at these angles and the score follows from
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region)
since a winner has raw score at least \(1/3+\beta_i\)
and prices are centered. Thus the same proof applies.

If \(h>10^{-7}\), the conditional likelihood relative to
standard Gaussian measure has supremum
\(h^{-2}\exp(|x|^2/2)\). By (10) the individual score errors
from \(T_\tau\) on this disk are below \(3\cdot10^{-6}\).
The simplex scores at \(p\) differ from \(1/3\) by at most
\(P/h\), by Gaussian translation. Since \(p\) is an adjusted
tie, the price span is below \(7\cdot10^{-6}\).
For a reference winner \(i\) and label \(j\) at depth
\(d>.00005\), the simplex score difference is at least
\[
              \tfrac12\big[\Phi(2rd/h)-1/2\big]>.00003 .
\]
Indeed reflect label \(j\) into \(i\) across their line.
In unit normal and forward tangent coordinates \(n,w\),
sector \(i\) has \(n\ge0,\ w\ge-n/\sqrt3\).
For \(n\ge rd\) the independent tangent passes its threshold
with probability at least \(1/2\) because the mean lies in
that sector. Integrate the positive normal density difference
there. This excludes \(j\) as an adjusted winner.

Under FR1 the test just proved and \(P<10^{-27}\) give the
simplex by AS4–AS5. In FR2 use only the uniform propagation
part of AS4, which uses PRJ2 and the internal cut, independent
of the two-step bound. It gives a missing label beyond radius
three with raw score below .283, excluding any genuine junction
there by the price bound in RT2. Thus the only junction on
the plane is \(p\). G20 and local finiteness continue the
three arms to infinity with only binary components in addition.
Now \(P<2\cdot10^{-13}\) and UA1 gives exact rigidity.

## A uniform first-moment test

**FR3.** For a nonsimplex maximizer under (F) and
\(W_A\le W_T\), at every \(.902\le r<1\) one has
\[
  \inf_{T'}d(A,T')>10^{-21},\qquad
  W_1(A)<\frac9{8\pi}-10^{-45},\qquad
  W_1(A)=\sum_i\left|\int_{A_i}x\,d\gamma_2\right|^2 ,
\]
where \(T'\) runs over regular simplex frames. Thus the same
cutoff applies to every nonsimplex RR8 witness, including an
equality-only failure. The first-moment bound by itself makes
no comparison for the candidates below the cutoff.

Indeed suppose \(d(A,T')\le10^{-21}\) in some frame.
We obtain (13) of AS4 without knowing a junction position.

* If \(h\le10^{-7}\), use the same FA2 test at physical
  radius \(10^{-5}\). The mismatch lower bound would be
  \(10^{-10}e^{-12.5}/2800>10^{-21}\).
* For \(10^{-7}<h\le10^{-4}\), raw scores on \(B_5\)
  differ from their reference values by at most
  \(10^{-21}h^{-2}e^{12.5}<.027\). At depth above .00005
  the reflection lower bound above exceeds .10, since
  \(2rd/h>.9\). The price span is below \(.34h\) by PRJ2
  and the estimate in AS4.
* For \(h>10^{-4}\), the raw score error on \(B_5\) is
  below \(3\cdot10^{-8}\). Each label has a winner within
  distance \(2\cdot10^{-6}h\) of zero. Indeed each reference
  sector there has mass at least
  \((1-\exp(-2\cdot10^{-20}))/3>10^{-21}\).
  At that winner each raw score differs from \(1/3\) by
  less than \(3\cdot10^{-6}\), by translation of the reference
  window. The winner comparisons bound every price difference
  by \(6\cdot10^{-6}\). The .00003 reflection bound suffices.

Thus AS4 gives a unique regular junction with \(P<.00006\),
and FR2 gives exact rigidity. Compactness of the set of frames
gives the strict distance assertion. For the moment bound,
the polar alignment calculation in [RR7](THREE_CELL_RANK_ROUNDING.md#linear-regret-at-the-original-maximizer)
gives linear regret in some frame at most
\(14(9/(8\pi)-W_1(A))\). This part uses only the centroid
matrix and the planar support formula, before invoking any
perimeter bound. The three-line estimate gives distance at
most four times the square root of the regret, as required.

The [scalar checker](check_three_cell_finite_arm_rigidity.py)
uses directed bounds for the charges, angular estimates,
cancellation and tails. Run it with the repository Python
environment and assertions enabled. It does not check the
analytic implications or reprove the cited inputs.
