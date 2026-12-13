# Slack packing and propagation of the three Gaussian sectors

Let \(A\) be a balanced planar maximizer at \(r=\cos\theta\), \(T\)
the regular simplex, \(h=\sin\theta,\ e=2\sin(\theta/2),\ \lambda=h/r\).
Write \(N_A(t)=1-S_{\cos t}(A)\), \(W_A=2N_A(\theta)-N_A(2\theta)\).
Use the simultaneous hypotheses
\[
             W_A\le W_T,\qquad S'_r(A)\le S'_r(T)                 \tag{C}
\]
with each partition fixed in the derivative. Put \(u=1.44\cdot10^{-5}\).
The new band is \(1.8\cdot10^{-6}\le\theta\le u\), so
\(1.79\cdot10^{-6}<h\le e\le u\).

* **SPK1.** On this band under (C), the first Hermite deficit is
  below \(72.3h\), the polar linear regret below \(91h\), and the
  price span below \(.045h\). The estimate allows any number of
  trivalent vertices, including arbitrarily short paths between them.
* **SPK2.** On the same band there is exactly one adjusted triple
  tie. It is regular in \(B_{.33}\), with three proper arms of
  distinct tags and only possible additional binary components.
* **SPK3.** Under (C) throughout \(0<\theta\le u\), the partition
  is the regular simplex up to symmetries and null sets. In particular
  every nonsimplex [minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
  satisfies
  \[
                   1.44\cdot10^{-5}<\theta<\arccos(.90264).
  \]
  For \(0<t\le u\) a failure of optimality or uniqueness anywhere in
  \((0,t]\) forces a strict value failure in \((t,2t]\).

## Charging the two ends of the same path

Use \(f=\phi(0)\), \(P_*=3f/2\), \(\rho(x)=e^{-|x|^2/2}/(2\pi)\).
Keep the graph, truncations, normalized interaction \(J\), length
\(P_0\) and rows \(R(x)\) of [NI1](THREE_CELL_NETWORK_INTERACTIONS.md).
As in [CPV2](THREE_CELL_CENTROID_PENALTY.md#keeping-the-short-loops-in-the-perimeter-account)
exclude the same-short-loop interactions \(J_s\) before symmetrizing.
Write \(F_i=T_r1_{A_i}\), let \(w\) be the conditional triangle
slack and use \(W_A=\int w\,d\gamma_2\le.0601\lambda^2\) by RR12.
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md) gives centered price
span below \(.30h\), so at a triple each \(F_i\) is within \(.20h\)
of \(1/3\).

We retain the density factor in [MR5 (6)](THREE_CELL_RATIO_REGRET.md#bounding-the-junction-sum-without-separation).
On a regular tag \(ij\) put \(a_x=|\nabla(F_i-F_j)|\),
\(b_x=2rf/(ha_x)\ge1\). Before replacing the gradient by its
maximum, the very same bound on \(M\) gives
\[
 \int_{\Sigma} b_x e^{-|x-y|^2/h^2}\,ds_x\le4\pi fh e^{36h^2}
\]
for the jump set in \(B_{12}\). Multiply by \(w(y)\) and integrate
in \(d\gamma_2(y)\). At arclength \(hs,\ 0\le s\le1\) from a
trivalent end \(p\) of radius at most 11.1, the inner integral
including \(b_x\) is at least \(h^2 e^{-|p|^2/2}K(s)\), where
\[
 \begin{split}
 K(s)&=.9999 e^{-s^2+\Phi^{-1}(v)^2/2}(I-Hs),\quad
 v=\min(.5,.33334+.2s),\\
 I-Hs&=\int_0^{.417}t(1-t^2)
 [.33332-.572t-.484t^2-2st(.79789-.572-.484t)t]\,dt .
 \end{split}                                                     \tag{1}
\]
Indeed \(F_i+F_j\le2/3+.20h+fs\) by the third coordinate,
and \(|F_i-F_j|\le.30h\). Thus each tied score is at most \(.33334+.2s\).
Each score gradient is bounded by
\(r\phi(\Phi^{-1}(F_i))/h\), by sorting a projected normal at
fixed mass. Thus \(b_x\ge e^{\Phi^{-1}(v)^2/2}\).
For the rest apply MR5 (7) about \(p\) with constant .33332.
On the excess of the angular mean over the uniform lower bound
use \(e^{-2st}\ge1-2st\), positive here. The angular kernel on
the uniform part has mean at least one. The receiver density
change costs at most the factor .9999 in (1).

The NI1 proof with \(z=.431,c=.045\) yields
\(1-R(x)\le10^{-20}+g_c(T_x)\),
\(g_c(t)=\min(t,t/2+c)\). Write \(q\) for half the path length
in noise units. If \(q\le.7\) and the path meets \(B_{11}\),
both ends are genuine. Integrate \(T_x/2+c\) on the **whole**
path, counting the constant only once. By symmetry of the two
tails the cost on each half, in units \(hf^2 e^{-|p|^2/2}\)
at its own end, is at most
\[
 1.002q\left(c+\frac1{2q}\int_0^{2q}\bar\Phi(t)\,dt\right)
                    \le46.2\int_0^q K(s)\,ds .                  \tag{2}
\]
For \(q>.7\) use subadditivity as in NI1. For each end that can
contribute use the integral bound
\[
 1.002[f-(a\bar\Phi(a)+f-\phi(a))/2+ac]
         \le46.2\int_0^{\min(1,q)} K(s)\,ds,\qquad a=1.35 .
\]
Here \(1.002\) bounds the density tilt through ten noise units.
Cycles retained in \(P_0\) have no debit. The checker uses
right sums for decreasing \(K\) in steps .001. In (2) compare
averages, using the left endpoint for the decreasing mean tail
and the right endpoint for the mean of \(K\). For the longer
paths it suffices to check the integral at .700.

The segments paid for in (1) are disjoint up to length zero.
Summing gives a total debit at most
\(46.2 f^2(4\pi f)e^{36h^2}W_A/h\). By [MR (2)](THREE_CELL_RATIO_REGRET.md#a-second-perimeter-comparison-using-the-derivative)
and NI1,
\[
 P_*-.075h\ge J\ge J_s+e^{-1900h^2}
     [(1-10^{-20})P_0-46.2(2f)e^{36h^2}W_A/h].
\]
Thus \(P_0+J_s<P_*+2.16h\). For the filled partition \(B\)
of CPV2 we obtain
\[
 P(B)\le P_*+2.161h-J_s,\quad
 D\le5hJ_s+e^{-60.5},\quad D_1\le60hJ_s+12e^{-60.5}.             \tag{3}
\]
Here \(D=\gamma_2(A\ne B)\) and \(D_1=\int_{A\ne B}|x|\,d\gamma_2\). First use \(D<4h\) and \(P(B)\ge P_*-6D^2\) from CPV1.
Then \(J_s<2.17h,\ D<11h^2,\ D_1<131h^2\). CPV (13) gives
\(\delta_A=P_*^2-W_1(A)<72.3h\).

## Directional second moments and prices

Use the [polar notation of MR1](THREE_CELL_RATIO_REGRET.md#a-balanced-estimate-for-the-polar-factor).
Initially \(L\le14\delta_A\), and in [RR7](THREE_CELL_RANK_ROUNDING.md#linear-regret-at-the-original-maximizer)
\(x^2\le4(1+\sqrt2)^2(1-\sqrt{1-\delta_A/P_*^2})\).
Thus \(y^2=(P_*^2-\delta_A)(1-\sqrt{1-x^2})/2<.08^2\).
The MR1 Hessian bound through .11 and .09 is respectively
.195 and .172, using vertex radius \(2ft/(1-t)\) at the upper
limit \(t\). Since \(\delta_A\ge1.18L-y^2\), testing at .11
excludes \(.024\le y\le.08\), and testing at .09 excludes
\(.0225\le y\le.024\), by concavity in \(y\).
Testing at \(4y\) gives \(L\ge2.624y^2\).
In \(\delta_A\ge(2P_*-L-1/2.624)L\) substitute first
\(14\delta_A\), then \(1.27\delta_A\) for the subtracted \(L\).
Thus \(L<91h\) for positive deficit and \(L=0\) otherwise.
The least centroid singular value exceeds .39, and
\[
 L(B),\quad {\cal E}(B)=P(B)-P_*+L(B)<\epsilon=.00133
\]
by \(L(B)\le L+D_1\), using \(L\le1.245\delta_A\).

Let \(X=v\cdot x\) for any unit vector. Gaussian divergence
against the three constant calibrating vectors of length
\(1/\sqrt3\), now multiplied by \(g=X^2\) or \(g=|x|^2\), gives
\[
 \int g\,dP(B)\le121\epsilon+
      \sqrt{\mathbb E|xg-\nabla g|^2/3}.
\]
The squared moments are 10 and 24. Consequently the directional
integral is below 2. Also \(\int |x|^2 dP_0<3.01\), since the
erased retained curves cost at most \(121(P_0-P(B)+11e^{-60.5})\)
in this moment, by (3) and the translated tripod lower bound.

In the notation of [DF1](THREE_CELL_DIRECTIONAL_FLUX.md#a-first-moment-bound-from-translated-rounding),
\(k_0=1/(2f)\), we claim
\[
     \frac{k_0r}{h}\int_{|x|\le9}X^2 d(x)\,d\gamma_2<2.04.       \tag{4}
\]
Replacing endpoint labels by \(B\) costs at most \(162D\) before
normalization. For \(B\) count crossings of
\(x_t=x\cos t+Z\sin t\), \(0\le t\le\theta\), weighted by
\(X^2\), on the whole plane. At a crossing \(x_t=z\) integrate
over the independent standard velocity \(V\) with weight
\(|V\cdot n|\). The initial projection is
\(v\cdot(z\cos t-V\sin t)\), so the mixed term integrates to
zero. The weighted second moment of \(v\cdot V\) divided by
\(2f\) is at most 2 by resolving along \(n\).
The resulting upper bound is
\(2f\theta\int(X^2+2u^2)dP(B)\). This crossing formula follows
by ordinary change of variables from arclength, \(t,V\) to
\(x,Z\) by inverse rotation, with Jacobian \(|V\cdot n|\)
and multiplicity. Tangencies and the finitely many singular
points have null image in this formula. Use \(\theta r/h\le1\)
to get (4).

Take \(\tau=.0065\) in DF1. With the retained levels and the
averaged square in CPV2 use
\[
 \eta=6[(1101u+.8\tau)(.64u)+.16\tau^2]+10^{-24}.
\]
Indeed \(1101u+.4\tau<.02\), so CPV1 applies to the translated
masses. In DF (2) use \(1+\tau X+.54\tau^2 X^2\) on the disk
for the tilt of \(d\), (4) for its quadratic term and the
DF1 exterior tail \(T_9\) with denominator \(1.79\cdot10^{-6}\).
Thus \(|M|\le(\eta+.54\tau^2(2.04)+5.51u e^{9\tau}+T_9)/\tau
<.0266\). The stationary translation identity in DF1 gives
price span below \(.045h\). This proves SPK1.

## Enlarging the disk for counting centers

For \(H_s(x)_i=\Pr(A(rx+sZ)=i)\), use the width path
\(h\le s\le Sh,\ S=\sqrt{8/5}\), and the targets of
[RT1–RT2](THREE_CELL_RECEIVER_TRANSFER.md). We establish full
rank on \(B_{.33}\) for the balanced target along the width
path and the segment to the price-adjusted target at width
\(h\). We also exclude three balanced centers at width \(Sh\).

For \(v=.5,.6\) let \(Q_v=v\mathbb E w(x+\sqrt v\lambda Z)\),
\(d=1-v\lambda^2\), \(C=.063465\). The weighted integral of
RT (2) is bounded by \(.0601\exp(.33^2/(2d))<C\).
Explicitly in \(y=x+\lambda z\), with measure
\(w(y)\,dz/(2\pi)\), its weight is
\(\exp((-|z|^2+d|z-\lambda v x/d|^2)/(2v))\).
Here \(w\le M=1.33335\) by the winning score bound.
Subtract \(e^{-a}\) times that weight from \(e^{-|z|^2/(2v)}\).
The positive part of the difference is at most
\((1-\exp(d|z-\lambda v x/d|^2/(2v)-a))_+\).
Integrating exactly with \(a=Cd/(Mv)\) gives
\[
           Q_v\le (Mv/d)(1-e^{-a}).
\]
Thus \(Q_{.5}<.061,\ Q_{.6}<.06104\).
The [PM12 second tree](THREE_CELL_PREDICTOR_MASSES.md#the-mass-constraints-survive-integration)
applies throughout, since the targets are within \(10^{-4}\)
of balance and the predictor shift costs at most
\(.18 f(.33)u/r\) in \(Q_{.5}\). This sum is below .062.
The scaled least derivative in sup norm exceeds .01. The radius
in PM8 enters through the charge and the predictor shift alone.

At width \(Sh\) measure separations in units \(Sh/r\).
For a closest pair separated by at most .40,
[BC4–BC6](THREE_CELL_BALANCED_CENTERS.md) give each
\(Q_{.6}>.06104\), using the .40 endpoint in the small-distance
bound. For the next intervals use consecutive endpoints
\[
 .40,.50,.60,.65,.75,.85,1,1.15,1.25,1.35,1.40,1.45 .
\]
Twice the BC lower charge at each right endpoint exceeds
\(C\) times the two-center packing factor BC7 at the left.
If all three separations exceed 1.45, use instead
[UC3](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md#charging-the-same-nearby-labels-twice)
for each center. Their sum exceeds \(3(.0327)\), above \(C\)
times the three-center packing factor at 1.45. This proves
the count of at most two. We will use the degree to distinguish
one from two.

## Following an omitted label in a strip

Use the [SE1 radial cuts](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
with the last two rows of its density table. Start the improved
coefficient 1.36 at 260 in noise units. Indeed SE (2) starting
at 200 with .84 has \(60k>20\), hence area above 100 at 260.
At physical radii .055 and .01 the resulting area coefficients
are at least .075 and .10 respectively. For the
[DF2 seed](THREE_CELL_DIRECTIONAL_FLUX.md#directional-flux-along-an-interface-ray)
use \(R<3,\ b\le.2,\ (R+b/2)b<.68,\ b>260u\). Initialize in
the .055 row at radius \(260e\). In the conditional Gaussian
comparison of MR2 both exponent allowances can be .00018,
keeping .411. In DF2 replace .00069 by .00516, covering
\(1.36(260u+.00018(.2))\). Replace the removed mass by
\(11u^2\) in \(V_b\). Denote this lower area bound by \(V_b\).

In the wedge between successive bisectors enlarged by .001
radians each side, take the opposite label \(k\) and its better
competitor as in DF2. Assume \(k\) wins at \(x_0\) in a shell
\([R_0,R]\). Then \(z_0\ge d=.865R_0,\ |t_0|\le.502R\).
The strip test uses two seed radii \(b<B'\). The table gives
\(R_0,R,b,B'\) in thousandths and the last column \(y\)
in ordinary units.
\[
\begin{array}{rrrrr}
329&335&48&80&.31\\335&350&48&81&.31\\350&380&54&84&.32\\
380&430&65&90&.35\\430&500&78&100&.40\\500&600&92&115&.46
\end{array}
\]

First seek a regular slice of positive seed length at radius
\(b\), filled by \(B_k\) up to height \(d-b\) from zero,
as in DF2. Use such a slice if available on a set of positive
measure, taking the appropriate trace. Otherwise the bad
downward crossings in \(B_{R+b}\) already have
\(\int |m_z|\,dP(B)\ge V_b\rho(R+b)/(2b)=:E_b\)
by coarea. Here \(m\) points out of \(B_k\). Use radius
\(B'\) to get a filled slice up to \(d-B'\), possible since
\(V_{B'}\rho(R+B')>2B'\epsilon\).

In either case denote the chosen radius by \(l\), the strip
height by \(D_0=d-l\). In [DF (4)](THREE_CELL_DIRECTIONAL_FLUX.md#an-integrated-lower-bound)
use 250 panels of width .01, and on panel \(j\) use
\[
 Q=\rho(.502R+l+j/100)e^{-D_0^2/2},\qquad
 Y=y e^{-j/75},\qquad a(s)=\int_s^{2.5}YQ,\quad
 g=Q-\sqrt{Q^2-a^2}.
\]
The same field \((a,-g)\) has divergence \(-YQ\).
In the second case retain an additional \(.90E_b\) in the
orientation lower bound. Indeed outside the strip each bad
crossing costs at least \(|m_z|\) in unweighted error.
Inside, after subtracting the field divided by actual density,
the modified reference normal still has vertical coordinate
at least \(.5-g/Q\) and horizontal magnitude at most
\(\sqrt3/2\), since \(a/Q<.4\). For \(m_z<0\), Cauchy–Schwarz
on \((|m_t|,|m_z|)\) gives residual at least
\((1-g/Q)|m_z|>.90|m_z|\). Thus the debit is available even
if the same crossings occur in the flux calculation.
Writing \(E=0\) or \(.90E_b\) accordingly, the DF2 divergence
and slice argument now gives
\[
 L(B)\ge\frac{(a(0)D_0-\epsilon+E-\int g)_+^2}{2\int Y^2Q}.
\]
In each case this exceeds \(\epsilon\), bounding \(g\) at
each panel's left end.

Continue to radius 1.2 by the one-label
[NI (3) disk test](THREE_CELL_NETWORK_INTERACTIONS.md#local-growth-from-the-flux-through-a-circle)
on shells of width .02, with \(d=.865R_0\).
Here and below the checker tries seed radii
\(.04,.06,.08,.10,.12,.15,.18,.20,.025\) until one proves
the strict contradiction. It starts at \(\sqrt{V_b}\), takes
200 equal panels up to \(\min(d,1.3)\), and uses exactly the
nested-ball sum in NI3.

## A moving boundary for the axial directions

Use coordinates \((x,y)\) along and perpendicular to one of
the three bisectors. We construct a convex region \(K\)
extending indefinitely to the left. From the horizontal side
\(y=.72,\ x\le1.05\), continue along 60 circular arcs through
outward normal angles \(t_i=i\pi/120\), measured from the
vertical toward the right. From the current point \(p=(x,y)\)
let \(n(t)=(\sin t,\cos t)\), \(k=p\cdot n(t_i)-.132\), and use
\[
             p(t)=p+(n(t)-n(t_i))/k,\quad t_i\le t\le t_{i+1}.
\]
Reflect below the axis and join the two tips by a vertical
segment. The final upper point is within .001 of
\((1.9875,.0498)\). The curvature on the arcs is between .5
and 2. Everywhere on the smooth pieces, including straight ones,
\[
                     \kappa\le p\cdot n-.13 .                    \tag{5}
\]
On each arc the minimum support occurs at an endpoint, since
the horizontal coordinate of the circle center is positive
and \(p(t)\cdot n(t)\) is a constant plus the dot product of
the center with \(n(t)\). The endpoints are checked directly.

Initially \(K\cap\{x\ge1.04\}\) has only the strict axial
winner. For an upper arc from \((x,y)\) to \((a,b)\) use the
two-label disk test for the rivals in its rectangle
\([x,a]\times[-y,y]\), taking \(R=\sqrt{a^2+y^2}\),
\(d=.866x-y/2\). Use also the rectangle starting at 1.04
and ending at 1.05 of half-width .72. These cover the portion
claimed, including the vertical tip.

Here are details justifying propagation at the joins.
For \(z\in K,\ x_z\ge1.049\) and a vector \(|v|\le.001h^2\),
\[
 \Pr(rz+v+hZ\in K,\ (rz+v+hZ)_1\ge1.04)
                        >1/2+.045h/2.                           \tag{6}
\]
The estimate without the cutoff is immediate at distance
\(>11h\) from the boundary by the radial Gaussian tail, and
the cutoff is harmless there too. Otherwise use a nearest
boundary point \(p\) and tangent and outward normal coordinates
there, so \(z=p-dn,\ 0\le d\le11h\). On either side for
arclength .002 the normal turns by at most .004. In this
neighborhood the support changes by at most
\(.002+2.2(.004)\) by the triangle inequality, or more sharply
by \(2.2(.004)\) by differentiating \(p\cdot n\).
The boundary is therefore a graph over the tangent through
tangential distance .001, lying above
\(-K_p t^2/2\) with \(K_p=p\cdot n-.12>0\). Indeed the absolute
second derivative is at most
\((p\cdot n-.13+.0088)/\cos^3(.004)<K_p\).
The slope is continuous at the joins. Within distance .0005
of \(p\) the side below this graph belongs to \(K\).
To see that no other piece intervenes, for either direction
along the convex boundary the first .002 gives tangent
projection of magnitude at least \(.002\cos(.004)\). This
projection increases in magnitude until the turn reaches
\(\pi/2\). If a turn reaches \(\pi/2\), the inward displacement
by then is at least \(1/2\), integrating the sine of the turn
with curvature at most two. For this region the entire turn
along its boundary is \(\pi\), so this displacement cannot
decrease.

For \(|Z|\le10\) we are within .0005 of \(p\) and above the
cutoff. The normal condition is ensured by
\[
 Z_n\le h\left[p\cdot n/2-.001-
            K_p(Z_t+\xi)^2/2\right],\qquad |\xi|\le 3h ,
\]
using \((1-r)/h=h/(1+r)\) and dropping \(rd\) in our favor.
Integrate in the two independent normal variables and subtract
\(e^{-50}\). The mean bracket is at least \(.059-10h^2\).
The cubic Taylor error for \(\Phi\) is bounded by \(4000h^3\)
using bracket magnitude \(\le 3+3Z_t^2\) and the sixth moment
15. Thus twice the surplus over \(1/2\) exceeds
\(.117fh-10000h^3-2e^{-50}>.045h\).

Translate the cap along the axis. Suppose the region is pure
for every translate by \(s\in[0,L]\), with the moving cutoff
\(x\ge1.04+s\). For a translate up to \(L+.001h^2\) apply
(6) to its front \(x\ge1.049+s\), using the known translate
at \(\min(rs,L)\). The remaining shift has size at most
\(.001h^2\). Strict preference follows from the price bound.
The trailing rectangle for a new translate is already in the
previous region at \(L\), since \(1.049+.001h^2<1.05\).
Induction gives pure strips of half-width .72 from axial
coordinate 1.05 to infinity.

## From the sectors to three proper arms

Take all material of the opposite label in the original wedge
beyond radius 1.1. Its mass is below \(1/6\) by the regret
bound divided by \(.865(1.1)\). Almost every such point has
radius above 1.2. Its contracted point is at distance at least
.09 from the rest of that label, using the pure strips if
the projection onto a bounding ray exceeds 1.05, and the
radial bound otherwise. As in [NI3](THREE_CELL_NETWORK_INTERACTIONS.md#excluding-all-extra-junctions),
[ILC1](THREE_CELL_INTERNAL_CUT.md) now gives zero mass.

For a receiver of radius at least .33 the \(3h\) disk about
its contracted point lies above .329 with angular error
below .001. The opposite coordinate for the receiver's wedge
is absent there up to null sets, using the enlarged wedge
through 1.2 and the pure strips at crossings farther out.
It therefore misses both targets throughout the width path,
by the same tails as RT2. This excludes exterior ties and
gives the common boundary omission.

Compute degree directly on the .33 circle. For the balanced
target at width \(Sh\) interpolate the scores linearly to
\(\operatorname{softmax}(100(c_i\cdot x)_i)\). The same omitted
coordinate has linear depth above \(.865(.33)\), so it stays
below \(1/3\) in the interpolation. The reference map hits
balance only at zero, with invertible derivative into the
centered plane. The absolute degree is one. Since all centers
are regular and there are at most two, there is exactly one.
Local inversion and compactness preserve the count when moving
back through the widths and along the target segment, by the
rank and boundary bounds. As in [RT2](THREE_CELL_RECEIVER_TRANSFER.md#from-a-compact-annulus-to-infinity),
the three distinct germs cannot return and continue to proper
arms. This proves SPK2.

## The second perimeter estimate

With these arms restart [MR4](THREE_CELL_RATIO_REGRET.md#cancellation-at-a-single-junction).
For same-curve pairs at arclength displacement \(hz,\ |z|\le10\),
write \(R_x=|x|+10h\). In the symmetric density comparison of
CPV3 the two losses in the exponent are at most
\[
  h^2R_x^2/[2(1+r)^2],\qquad h^2R_x^2 z^2/8 .
\]
Indeed use the exact \(1-r=h^2/(1+r)\) and the hyperbolic
cosine bound with argument at most \(R_x h|z|/2\).
Use the same bound at either point on its own arithmetic-mean
term. After symmetry and integration against \(\phi(z)\), the
loss is below \(.76h^2\), since \(R_x^2\le |x|^2+.004\)
in the disk, \(P_0<.6\), and the radial moment is below 3.01.
Pay the remaining Gaussian tail \(2\phi(10)/10\) separately.

The missing starts now use \(1+3.31h\), since the vertex
has radius below .33. The cross terms use \(1-1.66h\)
relative to the vertex density by MR4. Thus the same first-order
cancellation gives
\[
 P_0+J_s-P_*\le
 [.76+3.31(3f^3)+1.66(.116)]h^2+2\phi(10)/10+10^{-21}h
 <1.6h^2 .
\]
Use \(P(B)-P_*\le1.601h^2-J_s\) in CPV (13), with
\(D<11h^2\) and the full \(D_1\) bound in (3).
Absorb \(102hJ_s\) in the negative term. Thus
\(\delta_A<54h^2\), and MR1 yields \(L(A)<65h^2\).
The retained orientation error of [AA (1)](THREE_CELL_ARM_ALIGNMENT.md)
is below \(67h^2+10^{-19}<5.2\cdot10^{-8}\) by the same
short-loop flux estimate as DF3.

The radius .01 density estimate gives the .024 depth exclusion
in \(B_{.6}\), since \(.10\rho(.61)(.014)(.01)^2>65u^2\).
The .075 coefficient at .055 gives [SE (3)](THREE_CELL_SECTOR_ESCAPE.md#forcing-the-three-directions)
in the polar frame, so all the pure directions needed for
the signed comparison follow anew. Now AA (2)–(3) give vertex
displacement below .00162 and directions within .0015 radians.
Use [UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md) through
displacement \(2\cdot10^{-13}\). Otherwise apply the
[centered marginal calculation of CPV3](THREE_CELL_CENTROID_PENALTY.md#integrating-the-row-error-and-centering-the-marginal).
The checker re-evaluates the SE3 returns and the width correction
at \(u\). The coefficients \(56,135,685,.025,.085\) there still
apply, giving the same SE (6) diagonal contradiction.
Together with CPV3 at smaller angles this proves SPK3.

Finally RR8 supplies (C) at a minimum-ratio witness. As in DF3,
maximize the gain over all angles through \(t\), choosing a
nonsimplex maximizer at an equality-only failure. The left
derivative gives the derivative comparison. Hence the two-step
comparison fails, forcing strictly more than twice the gain at
the doubled angle, necessarily in \((t,2t]\). The value comparison
on \((1.44\cdot10^{-5},2.88\cdot10^{-5}]\) is open. The
[unrestricted intervals](THREE_CELL_COVERAGE.md#unrestricted-intervals)
are unchanged.

## Scalar replay

Use the repository environment with assertions enabled.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_slack_packing.py
~~~

The [checker](check_three_cell_slack_packing.py) uses Arb and
the integer BC cost test. It imports the BC, NI and SE routines.
The original PM12 tree and UC3 comparison are used as proved
inputs. The checks cover scalar bounds and finite subdivisions.
The analytic arguments, including the moving boundary and degree,
require mathematical review.
