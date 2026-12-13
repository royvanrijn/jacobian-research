# Three separating directions and the cost of a displaced junction

Let \(T\) be the regular three-sector partition of the Gaussian
plane. Write \(S_r\) for agreement, \(N_A(t)=1-S_{\cos t}(A)\),
\(g_A(t)=N_T(t)-N_A(t)\) and \(W_A=2N_A(\theta)-N_A(2\theta)\).
We use \(r=\cos\theta,\ h=\sin\theta,\ e=\sqrt{2(1-r)}\).

**AS1.** Suppose \(0<\theta\le10^{-23}\), and \(A\) is a balanced
planar maximizer at \(r\) satisfying \(W_A\le W_T\). Then all
three [compact mixing tests RT2](THREE_CELL_RECEIVER_TRANSFER.md)
hold. There is exactly one adjusted triple tie \(p\) on the
plane, with \(P=|p|<7\cdot10^{-5}\), and three proper arms of
distinct tags issuing from it. Additional binary components
are allowed. No bound on \(F(0)-v-\beta\) is needed.

**AS2.** Under these hypotheses, \(S'_r(A)\le S'_r(T)\) implies
that \(A\) is a simplex. Derivatives keep the partition fixed.
The proof estimates the signed effect of late returns using
the exponential remainder on the same arm. This allows a fixed
integration radius and pays for extra binary components.

**AS3.** Consequently every nonsimplex maximizer with this
derivative inequality at \(0<\theta\le10^{-23}\) satisfies
\[
                        g_A(2\theta)>2g_A(\theta).
\]
In particular a nonsimplex minimum-ratio witness to any failure
of balanced three-cell PIS must have
\(10^{-23}<\theta<\arccos(.90264)\). For \(0<t\le10^{-23}\),
any failure of value or uniqueness at \(0<u\le t\) forces
a strict value failure somewhere in \(t<u\le2t\).
This does not prove the missing comparison on that band.

**AS4–AS5.** Throughout \(.902\le r<1\), a [fixed-disk test](#a-fixed-disk-for-the-entire-gap)
on the source labels suffices for the one-junction conclusion
and, with the derivative sign, simplex rigidity. The test
requires no information on labels outside radius five.

## Pure balls on three directions

Use the frame from [RR7](THREE_CELL_RANK_ROUNDING.md#linear-regret-at-the-original-maximizer)
and the linear scores \(c_j\cdot x\), whose vectors have pairwise
distance one. Let \(\Delta_j(x)\) be the maximum linear score
minus label \(j\)'s score. It is 1-Lipschitz. By maximality
and the two-step bound,
\[
 L_1(A)=\int\Delta_{A(x)}(x)\,d\gamma_2(x)
                <421000\theta\le4.21\cdot10^{-18}.
\]
In particular \(d(A,T)=\gamma_2(A\ne T)<10^{-8}\) by the
three-line estimate \(d\le4\sqrt{L_1}\) in
[WR1–WR2](THREE_CELL_WORST_RATIO_EXCLUSION.md#continue-the-tags).
For every adjusted winner \(j\), including ties,
\[
 \Delta_j(x)<.00006\quad (|x|\le1),\qquad
 \Delta_j(x)<.1\quad (|x|\le3.61).                            \tag{1}
\]
Indeed [FA2](THREE_CELL_WORST_RATIO_ARMS.md#a-density-estimate-with-physical-radius)
at a winner with \(\Delta_j(x)\ge d_0\) gives
\(L_1(A)\ge d_0 b^2 e^{-|x|^2/2}/5600\) when
\(4e\le b\le\min(d_0/2,10^{-4}/(1+|x|))\).
Use \(b=.000029,.000021\) respectively. The density estimate
uses the two bounds on \(N_A,W_A\) and \(e(1+|x|)\le10^{-6}\).
No growing-disk conclusion of FA4 is used.

The three unit sector bisectors will be called axes, each
oriented into its own sector. For any unit \(v\) within .01
radians of an axis of label \(i\), the ball of radius 1.6
about \(sv\) has only strict winner \(i\) for \(2\le s\le2/r\).
Its distance from the sides of the sector exceeds .1 and it
lies in \(B_{3.61}\), so (1) applies.

These balls propagate for every \(s\ge2\). In fact
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region)
gives \(\operatorname{osc}\beta<.30h\), using
\(N_T\le3\theta/(2\pi)\) and \(\theta/h<1.001\).
The conditional probability of hitting a pure radius-\(b\)
ball about \(c\), seen from anywhere in the radius-\(b\)
ball about \(c/r\), is at least
\[
 \Pr(|rb e_1+hZ|\le b)\ge
 \tfrac12+\tfrac{\phi(0)}2(b-1/b)h-3h^3-80h^4
                         >\tfrac12+.18h,\qquad b=1.6.          \tag{2}
\]
Here \(\phi,\Phi\) are the scalar normal density and distribution
function. For detail, apply the
[CF5 slice argument](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md#a-compact-seed-gives-confinement-at-all-exterior-radii).
Radial monotonicity follows by slicing a ball into symmetric
intervals. On \(|Z_2|=|w|\le b/(2h)\) the upper endpoint for
the first coordinate is at least
\(h(b/2-w^2/(2b)-h^2w^4/(2b^3))\) and has magnitude at most
\(h(b+w^2/b)\). The lower endpoint is at most \(-b/(2h)\).
Both tail probabilities are bounded individually by
\(48h^4/b^4\). Integrate
\(|\Phi(X)-1/2-\phi(0)X|\le\phi(0)|X|^3/6\) using
\(\mathbb E(b+Z_2^2/b)^3<28\), discarding the positive
constant term on the omitted tail at its probability cost.
The resulting margin beats every price difference.
Iteration covers the consecutive intervals
\([2r^{-n},2r^{-n-1}]\).

## Removing a third label between the directions

Let \(D\) be the wedge between two consecutive axes, and \(k\)
the third label. Within \(D\), label \(k\) has linear gap at
least \(\sqrt3|x|/2\). Thus (1) already excludes it for
\(.13\le |x|\le3.61\). Put \(C=A_k\cap D\cap\{|x|\ge2\}\)
and \(m=\gamma_2(C)\le e^{-2}<1/6\).
For almost every \(x\in C\), all points of \(A_k\setminus C\)
up to a null set have distance at least .1 from \(rx\).
For points inside \(B_2\) use \(|x|>3.61\). For points outside
the wedge the distance to either boundary ray from \(x\)
is at least 1.6, by the pure balls if the projection is at
least 2, and by \(|x|>3.61\) otherwise. Distances to the
rays scale by \(r\).

If \(m>0\), [ILC1](THREE_CELL_INTERNAL_CUT.md) gives
\[
 m e^{-.005/h^2}
 \ \ge\ \langle1_C,T_r1_{A_k\setminus C}\rangle
 \ >\ \frac{m-\langle1_C,T_r1_C\rangle}{54}
 \ \ge\ \frac{(1-r)m(1-m)}{54}.
\]
The final step uses the Hermite bound on the mean-zero part.
This is impossible by \(1-r\ge h^2/2\), for example using
\(e^{-t}\le2/t^2\). Hence \(m=0\). This removes the entire
third label in the wedge beyond radius .13 even if there are
arbitrarily many candidate islands. In the adjoining angular
bands of width .01 beyond either axis the same omission holds,
by (2) above radius 2.

We give the details connecting this to RT2. At every
\(|x|\ge.14\) choose a wedge containing the direction of \(x\).
On \(B_{.0001|x|}(rx)\) its missing label is absent up to
null sets. The radius stays above .13 and the angle changes
by less than .001. Below radius 2 use (1) with the gap
decreased by at most .001 times the radius. The Gaussian tail
at either width \(h,\sqrt{8/5}\,h\) is therefore below .283.
For the outer test use \(L=1.6h/(1-r)\) and \(B=1000L\).
For \(|x|\ge B\), moving to any \(z\in B_L(x)\) changes the
direction by less than .002, leaving the same missing label
on \(B_{.0001|z|}(rz)\). This proves the three tests.
The unique triple from RT2 is in \(B_{.14}\), so (1)
gives \(\sqrt3 P/2<.00006\). This proves AS1.

## Estimates on the three arms

Suppose now that \(S'_r(A)\le S'_r(T)\) and \(A\) is not
a simplex. Use the notation of
[UA1, equations (1)–(2)](THREE_CELL_UNIFORM_ARM_COMPARISON.md#a-geometric-bound-with-no-small-noise-condition).
In particular \(x_i(s)=p+u_i(s)\) are the three unit-speed
arms, \(S(s)=\sum u_i(s)\), \(D_i(s)=s^2-|u_i(s)|^2\),
\(G_i=\int_0^\infty\phi D_i,\ G=\sum G_i\).
Write \(H\) for the nonnegative exponential remainder on
the arms and \(E\) for the remaining surface interactions,
both multiplied by \(h\) as in UA1.
By [OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md)
the difference \(\Delta=h(\mathcal J_r(A)-\mathcal J_r(T))\)
is nonpositive, and all the surface integrals are finite.
UA1 already rules out \(P\le2\cdot10^{-13}\). Thus we have
\[
 2\cdot10^{-13}<P<.00007,\qquad
 .119G+H+E\le .252P^2+.34P\int_0^\infty\phi |S| .             \tag{3}
\]
Here angles on the arms are measured about \(p\).

Let \(t_i(s)=|u_i(s)|,\ \delta_i=s-t_i\). The delays are
nondecreasing. By
[WR5–WR6](THREE_CELL_WORST_RATIO_EXCLUSION.md#explicit-signed-balance-on-the-three-arms),
\(\phi(s)\delta_i(s)\le G_i,\ \delta_i(.5)\le3G_i\).
The crude bound \(|S|\le3s\) in (3) gives \(G<.00025\).
With \(v_i=u_i(.5)/t_i(.5)\) and \(\omega_i\) the reference
ray with the same tag, (1) gives
\(\angle(v_i,\omega_i)<.00028\). Indeed the physical point
is within .00006 of its pair line, on the positive ray side
since both labels win, and translation costs at most \(P\).

Put \(B_i(s)=|u_i(s)-sv_i|\). The WR6 bounds give
\[
 B_i(s)\le
 \begin{cases}
  \sqrt{6sG_i},&s\le.5,\\
  \sqrt{(2s-1)D_i(s)}+6sG_i,&s\ge.5,
 \end{cases}
\quad
 \int\phi B_i\le1.4\sqrt{G_i},\quad
 \int\phi(s)(s-v_i\cdot u_i)\,ds\le10G_i .                  \tag{4}
\]
For the middle bound use \(\phi(0)\) below .5 and
Cauchy–Schwarz with \(\int_0^\infty2s\phi=2\phi(0)\) above it.
Unmarked arclength integrals are over the positive half-line.
Thus \(\int\phi|S|\le2.5\sqrt G+.00034\) by summing the
three ray errors. Substitution in (3), a quadratic inequality
in \(\sqrt G\), gives
\[
                       G<10^{-6},\qquad H+E<10^{-7}.         \tag{5}
\]

### Charge late returns to the exponential remainder

Write \(H_i\) for the diagonal part of \(H\) on arm \(i\),
including the coefficient two. For two positions \(x,y\)
on this arm at parameters \(s,s'\), with \(|s'-s|\le h\),
the logarithmic kernel ratio to the straight reference is at least
\[
 \zeta_{ii}\ge
 \frac{s^2-|x|^2+(s')^2-|y|^2}{2(1+r)}.
\]
The omitted chord term is nonnegative. At such pairs the
remainder density is \(2hK_r(x,y)[1-(1+\zeta_{ii})e^{-\zeta_{ii}}]\),
with \(K_r\) the planar joint Gaussian density. For \(t_i(s)\le10\),
\[
 K_r(x,y)\ge .59\,\phi(t_i(s))/((2\pi)^{3/2}h^2).            \tag{6}
\]
Use the marginal at \(x\), \(|x|\le t_i(s)+P\) and
\(|y-rx|/h\le1+h|x|\).

No \(s\ge.5\) has \(t_i(s)\le.2\). Otherwise on the next .01
of arclength and the following \(h\) at each parameter we have
\(\zeta_{ii}>.099\), with bracket above .004. Equation (6)
would give \(H_i>10^{-7}\). Also, when \(D_i(s)\ge4\)
and \(t_i(s)\le10\), every \(|s'-s|\le h\) has
\(\zeta_{ii}>1.99\), with bracket above .58. Indeed
\(s'\ge\sqrt{4+t_i(s)^2}-h\) and
\(|y|\le t_i(s)+P+h\). Using both directions in (6) yields
\[
 \int_{\{t_i\le10,\ D_i\ge4\}}\phi(t_i(s))\,ds\le12 H_i .   \tag{7}
\]
Thus a late return at an arbitrary parameter costs its
actual density. There is no cutoff in arclength.

### Extra interfaces and signed widths

Let \(B\) denote the partition by the three arms alone, with
labels inherited from the germs. The adjacent labels and sides
agree with the original traces along each open arm because
there is no further junction. As in
[WR4](THREE_CELL_WORST_RATIO_EXCLUSION.md#extra-components-including-two-ended-arcs),
\[
                  d(A-p,B-p)\le260E+e^{-50}.                \tag{8}
\]
Here are the constants for the fixed radius 10. A long
extra curve is a two-ended curve or a loop of length at
least \(h\). Integrate at every point \(x\) of such a curve
in \(B_{10}(p)\) over the next and preceding \(h/2\).
The density is at least \(.8\,\phi_2(x)/(2\pi h^2)\),
with \(\phi_2\) the standard planar Gaussian density.
The coefficient two gives Gaussian length at most \(4E\).
For a shorter loop with fill meeting the disk, apply this
density bound to all ordered pairs on the loop, which lies
in \(B_{11}(p)\). The translated density on the fill is
at most 1.01 times the minimum original density on the loop.
The area bound \(l^2/(4\pi)\) for length \(l<h\) therefore
charges the filled mass to at most the loop contribution to
\(E\). Retain only outermost short fills. After filling, the
difference from the arm partition vanishes on an interval
at an arm crossing on almost every circle about \(p\). It
can change only at long extra crossings. By radial coarea
the translated mass of the difference in the disk is at most
\(2\pi\cdot10\cdot1.001\cdot4E\), since the ratio of translated
to original density is below 1.001. Add short fills and the
translated tail to obtain (8).

Take \(t_0=100G\). For \(t_0\le t_i(s)\le10\), apart from
the vertex itself, all crossings of arm \(i\) are in the
angular strip about \(\omega_i\) of half-width \(\pi/3-.004\).
For \(t_i(s)\ge.2\), the omission in the wedges and their
extensions by .01 proves this in physical coordinates, with
a loss below .001 when centering at \(p\). Indeed in a wedge
the only possible jump has the tag of its two axes, and
in its .01 margins at the axes only the axial label occurs
by the pure balls or (1). For smaller \(t_i\), (6) and
the no-return result give \(s<.5\), and (4) gives
\(B_i(s)/s\le\sqrt{.06}\). The angular strips are disjoint.
The order and face labels of the arm partition there agree
with the reference. To see the labels, each arm has net
outward crossing count one, and the gap between two strips
has the unique label shared by their tags.

Let \(J\) be positive quarter turn. Rotate the reference
rays together to \(\tau_i\) with \(\tau_1=v_1\) and put
\(b_i=\angle(\tau_i,v_i)\) with sign. Then
\(|b_i|<.0006\). Index cyclically, with face \(i\) between
rays \(i,i+1\), and set
\[
 M_i=\int\phi Jv_i\cdot u_i,\qquad K_i=\phi(0)b_i+M_i .
\]
We claim
\[
 |K_{i+1}-K_i-\tfrac{\sqrt3}{2}(\tau_i+\tau_{i+1})\cdot p|
 \le D,\qquad D=42G+132H+660E+.001P .                     \tag{9}
\]

In fact the signed angular shift relative to \(v_i\) in
the normalized mass \(\sqrt{2\pi}\,\gamma_2\) is the
integral of \(\phi(t_i)t_i t_i'\eta_i\) over the retained
radii, with \(\eta_i=\angle(v_i,u_i)\) signed and
\(|\eta_i|\le1.1\). This is
[SA1](THREE_CELL_UNIFORM_ARCLENGTH_APEX_CANCELLATION.md#balance-as-a-signed-integral-of-crossings),
including negative signs on backward crossings. Compare
this integral with \(M_i\).

* Where \(D_i<4\), \(\phi(t_i)-\phi(s)\le1.6D_i\phi(s)\).
  Elsewhere use (7). Replacing the density costs at most
  \(17.6G_i+132H_i\).
* Replacing \(\eta_i\) by \(\sin\eta_i\) costs at most
  \(10G_i\), using \(|\eta-\sin\eta|\le1-\cos\eta\)
  on this interval and (4). Restoring \(t_i'=1\) costs at
  most \(10G_i\) since
  \(\int\phi\delta_i'=\int s\phi\delta_i\le G_i\).
  Now \(t_i\sin\eta_i=Jv_i\cdot u_i\).
* The omitted inner parameters have \(s\le103G\), by the
  no-return estimate and \(\delta_i(.5)\le3G_i\).
  The omitted linear terms per arm cost at most
  \(.2(103G)^2+e^{-50}\). The omitted normalized mass error
  per face is at most
  \(\sqrt{2\pi}(t_0^2/2+e^{-50})\).

The widths of the straight sectors at \(v_i\) contribute
\(\phi(0)(b_{i+1}-b_i)\) above the balanced normalized
mass. Combining the preceding estimates for two consecutive
arms with (8) thus gives
\[
 |\sqrt{2\pi}(\gamma_2(A_i-p)-1/3)-(K_{i+1}-K_i)|
 \le 42G+132H+660E+8e^{-50}.
\]
For the translation expand the Gaussian density on the
original \(A_i\). The unnormalized probability change is
\(p\cdot\int_{A_i}x\,d\gamma_2+O(P^2)\), with constant one
by the integrated absolute second derivative. In any unit
direction the centroid differs from the original reference
centroid by at most \(10^{-4}\), by the mismatch bound and
Cauchy–Schwarz. Rotating that reference by at most .00028
costs at most \(.00028\sqrt3/(2\sqrt{2\pi})\) in the
centroid. Its rotated value is
\(\sqrt3(\tau_i+\tau_{i+1})/(2\sqrt{2\pi})\).
Since \(P>2\cdot10^{-13}\), these errors including the
tails give (9).

### Cancellation and the strict remainder

Put \(I=\int\phi S\). From (9),
\[
 \left|I+\tfrac34p\right|\le
  55G+135H+670E+.002P+.0034\sqrt G .                        \tag{10}
\]
Indeed the three \(K_i+J\tau_i\cdot p/2\) have range at most
\(D\). The sum of three numbers of range \(D\) against the
three unit vectors \(J\tau_i\) has norm at most \(D\), by
subtracting the median. Use
\(\sum(J\tau_i)(J\tau_i)^\top=3I_2/2\).
To compare \(I\) with \(\sum J\tau_i K_i\), the longitudinal
errors in the \(v_i\) frame cost \(10G\) by (4). Rotating
the \(M_i\) terms costs at most \(.0006\cdot2.5\sqrt G\).
Since \(b_1=0\), (9) implies
\(\phi(0)|b_i|\le2.8\sqrt G+.87P+D\). The two nonzero
second-order rotation errors together cost at most .0006
times this last bound, by Taylor on the unit circle. This
proves (10).

Use the exact UA1 marginal \(f(s)=1-q(rs/h)\), with
\(0\le q(x)\le e^{-x^2/2}/4\). Dropping the favorable
correction on the constant displacement term and using
\(\int_0^\infty q(rs/h)\phi(s)|S(s)|\,ds\le h^2\),
UA1 equation (1) gives
\[
  \Delta\ge .119G+H+E-
             .32P\big(|I+3p/4|+h^2\big).                    \tag{11}
\]
The term \(-3P^2/2\) in the marginal cancels exactly against
\(-2p\cdot(-3p/4)\). In particular (10), (11), and
\(.32\cdot.0034P\sqrt G\le.01G+.00003P^2\) imply
\[
               \Delta\ge .10G+.99H+.98E-.001P^2 .           \tag{12}
\]

For completeness \(H>.03P^2\) in this range. Use
[UA1, proof of (10)](THREE_CELL_UNIFORM_ARM_COMPARISON.md#paying-for-displacement-at-every-correlation-in-the-band)
with \(a_i=(-p\cdot\tau_i)_+\), so \(\sum a_i^2\ge P^2/2\).
On contributing arms let \(B_i^*(s)=|u_i(s)-s\tau_i|\).
The diagonal logarithmic ratio is at least \(y-d\), where
\[
 y=a_i(s+t)/(1+r),\qquad
 d=[P^2+P(B_i^*(s)+B_i^*(t))]/(1+r).
\]
The exponential remainder dominates \(y^2/2-yd\).
The \(y^2/2\) term integrates to at least \(a_i^2/(4\pi)\)
by the conditional second moment in UA1. By (4)–(5),
\(\int\phi(s)(1+s)B_i^*(s)\,ds<.006\): below .5 use the
first bound, above .5 Cauchy–Schwarz with
\(\int_0^\infty(1+s)^2(1+2s)\phi(s)\,ds<10\), and add
\(.0006s\) for the rotation. Under \(2hJ_d\) the measure
is \(1/\pi\) times the correlated normal law restricted to
the positive quadrant. Using \(\mathbb E[t_+\mid s]\le s+1\)
therefore bounds the integral of \(yd\) per arm by
\[
      \frac{P^2}{\pi(1+r)^2}\,[2P+4\cdot .006]<.0021P^2 .
\]
Thus \(H\ge(1/(8\pi)-3\cdot .0021)P^2\). This contradicts
\(\Delta\le0\) in (12), proving AS2.

## The two-angle consequence

Since \(W_A-W_T=g_A(2\theta)-2g_A(\theta)\), AS2 proves
the strict assertion in AS3. A nonsimplex
[minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
satisfies \(W_A\le W_T\) and \(S'_r(A)=\alpha S'_r(T)\)
with \(\alpha\le1\), hence cannot occur here.

For the band assertion use the [UA4 minimum argument](THREE_CELL_UNIFORM_ARM_COMPARISON.md#the-worst-disagreement-ratio-and-a-two-angle-test).
Minimize the ratio on \((0,t]\), taking a nonsimplex minimizer
if there is any failure. The known unrestricted near-one
interval gives compactness away from zero in case of strict
failure. At an equality-only failure use the tie itself.
The left derivative of the ratio is nonpositive at the
minimum, so \(S'_r(A)\le\alpha S'_r(T)\). The planar reduction
for maximizers applies. Now
\(g_A(2\theta)>2(1-\alpha)N_T(\theta)\ge
(1-\alpha)N_T(2\theta)\) by the triangle inequality.
This forces \(2\theta>t\) and a strict failure there.

## A fixed disk for the entire gap

**AS4.** Let \(.902\le r<1\). Suppose a balanced planar maximizer
satisfies \(W_A\le W_T\). In some regular simplex frame require
only the following pointwise test on the source labels, almost
everywhere:
\[
                 \Delta_{A(x)}(x)\le .00005
                         \qquad (|x|\le5).                    \tag{13}
\]
Then all the RT2 tests hold, with one regular adjusted junction
on the entire plane. Moreover \(P<.00006\).

**AS5.** If additionally \(S'_r(A)\le S'_r(T)\), a nonsimplex
satisfying (13) must have \(P>10^{-6}\). In particular the
following two bounds in a common frame exclude a nonsimplex
minimum-ratio witness at **any** remaining rate:
\[
 \Delta_{A(x)}(x)\le
 \begin{cases}
  8\cdot10^{-7}& |x|\le .14,\\
  .00005& .14<|x|\le5 .
 \end{cases}                                                  \tag{14}
\]
It suffices to check points off the interfaces. A regular tie
has each of its incident labels on open sets approaching it.
The test (14) remains to be established for arbitrary witnesses.
There is no assumption outside this fixed disk.

### Uniform propagation

We first show how to use much less information for the exterior.
Use the three wedges from AS1. Suppose that for each wedge the
opposite label is absent on its part of \(2\le |x|\le4.2\)
and that the three radius-2.2 balls centered at radius 2.65
on the respective axes are pure with their axial labels.
Both follow from (13) by the linear gaps, since
\(2.65\sqrt3/2-2.2>.00005\). The purity is up to null sets.

For every direction within .01 of an axis we have pure balls
of radius \(b=2\) at all center radii from \(2.5\) to \(2.5/r\)
by containment. For propagation use the following uniform
version of (2). Write \(a=bh/(1+r)\) and \(h\le .432\).
Slicing for \(|Z_2|\le b/h\) gives
\[
 \Pr(|rb e_1+hZ|\le b)
 \ge \Phi(a)-\phi(0)\Big(\frac h{2b}+\frac{3h^3}{2b^3}\Big)
          -15(h/b)^6-15(h/(rb))^6
 >\tfrac12+.18h .
\]
Indeed \(\sqrt{1-v}\ge1-v/2-v^2/2\) for \(0\le v\le1\).
Bound the cost from the upper endpoint by the maximum density
times the loss of length. Use the sixth moment for the omitted
slices and the lower endpoint, and
\(\Phi(a)\ge1/2+\phi(0)(a-a^3/6)\). By PRJ2 and
\(\theta/h\le1/r\), the price span is below \(.34h\).
This propagates purity to all larger center radii.

Apply ILC1 to the same set \(C\) as in AS1. Now \(|x|>4.2\)
almost everywhere on \(C\). Hence \(rx\) is at distance
at least 1.78 from both \(B_2\) and the complement of the
wedge, by the propagated balls and the projection argument.
The required contradiction follows from
\[
 \exp(-1.78^2/(2h^2))<5h^2/648
      \le (1-r)(1-m)/54 .
\]
The ratio of the exponential to \(h^2\) increases up to .432.
Thus the opposite label is absent on the whole wedge beyond
radius 2. It stays absent for the adjoining .01 radians by
the pure balls, also at radii from 2 to 2.5.

At any receiver with \(|x|\ge3\), the disk of radius .70
about \(rx\) therefore lacks that same label. Its radii are
above 2. If the disk crosses a boundary ray, the projection
of \(rx\) on the ray is beyond radius 2.5, and the disk is
contained in the radius-2 ball about that projection.
The tail is below .283. For the common-label shell take
\(B=1000L\) as in AS1. At \(|x|\ge B\), moving by \(L\)
changes the angle by less than .002, and the additional
.70 disk after contraction changes it by less than .002
more, since \(L>6\). This proves all required exterior tests.

### The two widths on the inner disk

At \(.14\le |x|\le3\), choose the opposite sector as in the
[RT2 calibration](THREE_CELL_RECEIVER_TRANSFER.md#calibration-and-the-origin-test).
If \(h\le.05\), then \(r>.998\) and the ball of radius .12 at \(rx\) misses that
label by (13) and the linear gap. Its tail is below .283
even at the enlarged width. For \(h>.05\), on \(B_5\) the
label belongs to its regular sector with each of the two
defining half-planes enlarged by .00005. The two strips
increase the probability at either width by at most
\(2\phi(0)\cdot .00005/.05\). Outside \(B_5\) the additional
cost is at most \(\exp(-2^2/(2h^2))\) for width \(h\), and
\(\exp(-(5-.14)^2/(3.2h^2))\) for the enlarged width on the
circle. The sum of strip and tail costs is below .00083.
The RT2 calibration at displacements .292 and .20 has
more than .001 slack in each case. This proves AS4 by RT2
and the gap at the junction, \(\sqrt3 P/2\le .00005\).

### Signed balance uniformly in the width

Suppose \(2\cdot10^{-13}<P\le10^{-6}\) in AS5, since UA1
covers smaller displacements. Use (3)–(4) unchanged. The
directions at arclength .5 still meet the angle bound by (13).
The quadratic estimate now gives \(G<10^{-8},\ H+E<10^{-8}\).
We detail the changes needed for the late returns and the
marginal at general \(h\).

* If a parameter \(s\ge.5\) visits \(t_i\le.2\), take the
  next .01 and then \(.05h\) forward from each of these
  points. The log ratio exceeds .09, the bracket exceeds
  .003 and (6) holds with .8 since
  \(|y-rx|/h\le.05+.22h/(1+r)\). This costs more than
  \(10^{-8}\) in \(H_i\). For (7) take the next \(h/4\)
  only. At \(D_i\ge4,\ t_i\le10\) the log ratio exceeds
  1.4 since \(s'\ge s\), the bracket exceeds .4 and
  (6) holds with .035 using \(.25+10.01h/(1+r)\).
  Thus (7) holds with 2500 in place of 12.
* For (8) use .006 in place of .8 for long curves and
  short loops. Indeed \(|x|\le11.1\) and the conditional
  displacement in noise units is at most
  \(.5+11.1h/(1+r)\), since a short loop has diameter
  at most \(h/2\). The long length costs at most \(530E\).
  On a short fill the translated density is at most 16
  times the original minimum on the loop by the diameter
  bound. The filled mass therefore costs at most
  \(16h/(4\cdot .006)\) times its interaction. Thus (8)
  holds with 34000 in place of 260.
* The same angular strips work. For physical radii below 2
  and translated radii at least .2 use (13) directly. Above
  2 use the wedges with their pure margins. For the centroid
  error in the original frame, discrepancies in \(B_5\)
  are confined to three strips of half-width .00005.
  Their total first absolute moment is bounded by
  \(6\phi(0)\cdot.00005(2\phi(0)+.00005)\) by orthogonal
  coordinates. Add at most \((5+1/5)e^{-25/2}\) outside
  by radial integration. The sum is below .00013.

Consequently (9) holds with \(132,660\) replaced by
\(27500,86000\) respectively, keeping \(.001P\).
Equation (10) holds with \(28000,87000\) in place of
\(135,670\). The \(G,P,\sqrt G\) coefficients stay unchanged.

Use UA1's \(m=2\int\phi f,\ z=\int s\phi f/\phi(0)\),
so \(0\le z\le1,\ z-m<.062\). Center \(f\) at \(z\) in
the vector integral. By [UA1, (8)](THREE_CELL_UNIFORM_ARM_COMPARISON.md#paying-for-displacement-at-every-correlation-in-the-band)
we still have \(|\int\phi(f-z)S|\le .1\sqrt{3G}\).
Indeed its three coefficients per \(\sqrt{G_i}\) sum to
less than .1 even with the last one increased to
\(6\phi(0)\cdot10^{-4}\). Thus instead of (11) use
\[
 \Delta\ge .119G+H+E-.016P^2
       -.34P\big(|I+3p/4|+.1\sqrt{3G}\big).
\]
Here \(1.5(z-m)/(\pi(1+r))<.016\).
The diagonal estimate following (12) still gives \(H>.03P^2\)
since \(1+r\ge1.902\) and the weighted integral bound .006
there can now be replaced by .001. Substitution gives
\[
 \Delta\ge .118G+.99H+.97E-.017P^2-.061P\sqrt G>0
\]
by completing the square. This contradiction proves AS5.
In (14) the inner bound forces \(P<10^{-6}\) by trivalence.

Run the [scalar checker](check_three_cell_axis_separation.py)
with the repository Python environment and assertions enabled.
It checks the constants in the proof. The cited rounding,
density, receiver and surface results are inputs.
