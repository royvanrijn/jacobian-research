# Right-contact rigidity for backtracking tagged arms

Fix \(M\ge2\). Let \(A\) be a balanced planar maximizer at \(r\)
with \(S_r(A)=S_r(T)\) and \(S'_r(A)\le S'_r(T)\). Suppose that
it contains three proper, simple, rectifiable arms from one point
\(p\), one of each pair tag, disjoint except at \(p\). The three
arms define a labeled partition \(B\). Assume their two traces
in \(A,B\) agree almost everywhere and \(A=B\) almost everywhere
outside \(B_{M+1}(0)\). Put \(m=\gamma_2(A\ne B)\).

For each arm, suppose its initial portion lies in \(\overline B_M(p)\)
and the remainder is a graph in the physical radius \(s\) about \(p\):
\[
 X_e=p+sR_{\theta_e(s)}u_e^0,\qquad
    |\theta_e(s)|\le 59/1000,\qquad |s\theta'_e(s)|\le8/25,
                    \qquad s\ge M.
\]
The three \(u_e^0\) are the correctly tagged directions of a regular
tripod. The arms inside \(\overline B_M(p)\) may backtrack and have
arbitrary slopes. For \(|p|,m,1-r\) sufficiently small depending
only on \(M\), the partition \(A\) is the centered regular simplex
up to rotation, relabeling and null sets.

The proof retains the positive exponential remainder in the
arclength surface comparison. It pays for all interactions of
the short arm pieces changed in making an auxiliary radial graph.

## Arclength and exponential remainder

Set \(h=\sqrt{1-r^2}\), \(c_h=(2\pi h)^{-1}\), and let
\(\pi_r(x,y)\) be the joint planar Gaussian pair density.
Parametrize each arm by arclength from \(p\), so
\(X_e(t)=p+Y_e(t)\) with \(|Y'_e|=1\) almost everywhere.
Put
\[
 d_e(t)=t^2-|Y_e(t)|^2,\qquad
 D=\sum_e\int_0^\infty \phi(t)d_e(t)\,dt .
\]
Each \(d_e\) is nonnegative and nondecreasing. Write \(K_r\) for the
one-dimensional joint Gaussian density of correlation \(r\).
The corresponding centered tripod kernel is
\(P_{ee}=c_hK_r(t,s)\) on the same pair and
\(P_{ef}=c_hK_r(t,s)e^{-3rts/(2h^2)}\) on different pairs.
Define \(u_{ef}=\log[\pi_r(X_e(t),X_f(s))/P_{ef}]\).
For the same pair,
\[
 u_{ee}
 =\frac{d_e(t)+d_e(s)}{2(1+r)}
  +\frac{r}{2h^2}\big[(t-s)^2-|Y_e(t)-Y_e(s)|^2\big]
  -\frac{|p|^2+p\cdot(Y_e(t)+Y_e(s))}{1+r}.
\]
The chord difference in brackets is nonnegative. For different
pairs the analogous chord difference is
\(t^2+s^2+ts-|Y_e(t)-Y_f(s)|^2\).
Its sum over the six ordered different pairs is nonnegative by
[(LO7)](THREE_CELL_LOCALIZED_INTERFACE_ORDER_TEST.md#comparison-for-three-centered-interface-arms).
This is an arclength bound and uses only the unit-speed paths
from the same point.

Let \(a_{ee}=2\) and \(a_{ef}=1/2\) for distinct tags. Retain
\[
 {\cal R}=\sum_{e,f}a_{ef}\iint_{(0,\infty)^2}
                   P_{ef}(e^{u_{ef}}-1-u_{ef})\,dt\,ds .
\]
Let \(\mu_E\) be arclength on the additional interfaces,
and use \(R_{EE},R_{EB}\) for its Gaussian self and mixed
interactions with the selected arms, as in
[the compact-extra-interface comparison](THREE_CELL_RIGHT_CONTACT_EXTRA_INTERFACES.md).
Each is present in \(\mathcal L_r(A)\) with coefficient
at least one. Expand \(e^{u}=1+u+(e^u-1-u)\) in
\(\mathcal L_r(A)\le\mathcal L_r(T)\).
The self-arm \(d_e\)-terms, integrated using
\(\int_0^\infty K_r(t,s)ds=\phi(t)\Phi(rt/h)\), supply
at least \(cD/h\). The total linear translation terms are bounded
in absolute value by \(C h^{-1}\big[|p|^2+
 |p|\int_0^\infty\phi(t)|\sum_eY_e(t)|dt\big]\). Use
\(P_{ef}\le c_h K_r\) and sum over each class of pairs before
estimating. Thus
\[
 D+h({\cal R}+R_{EE}+R_{EB})
 \le C\left[|p|^2+
                  |p|\int_0^\infty\phi(t)\left|\sum_eY_e(t)\right|dt
       \right].                                               \tag{ARL1}
\]
In particular \(D\le C|p|\) for \(|p|\le1\), since \(|Y_e(t)|\le t\).

## Phase alignment from mass and arclength

The arclength \(t_e\) of each initial portion in \(\overline B_M(p)\)
is bounded by \(C_M\), uniformly in high correlation. Indeed
its self integral on \(|s-t|\le h\) is at least
\(c_M h^{-2}\) times the area of that strip in \([0,t_e]^2\).
This follows from \(|X_e(s)-X_e(t)|\le h\) there and the Gaussian
midpoint and chord formula. For \(t_e\ge h\) it gives at least
\(c_M t_e/h\), whereas \(\mathcal L_r(T)\le C/h\).
The exterior slope bound gives \(d|Y_e|/dt\ge19/20\)
subsequently. Therefore \(|Y_e(t)|\ge .95t-C_M\).

Set \(v_e=Y_e(1)/|Y_e(1)|\) when \(D\) is small. This is
well-defined since \(d_e(1)\le C D\) by monotonicity.
The unit-speed chord identity used in (OA4) gives, for \(s\ge t>0\),
\[
 \left|Y_e(s)-\frac{s}{t}Y_e(t)\right|^2
                      \le (s/t-1)d_e(s).
\]
It follows that \(|Y_e(t)-tv_e|\le C\sqrt D\) for \(0\le t\le1\),
and for \(t\ge1\) it is at most \(\sqrt{(t-1)d_e(t)}+CtD\).
Evaluate this at a fixed \(t>C_M+2\) on the tail of each arm.
Using \(d_e(t)\le C_tD\) shows that the direction \(v_e\) differs
from \(u_e^0\) in angle by at most \(.059+C_M\sqrt D\).
In particular these three directions have the prescribed order.

Let \(B^0\) be the partition into the rays \(p+tv_e\).
The Gaussian label distance from \(B\) to \(B^0\) is bounded
by the Gaussian area swept by the three homotopies
\[
                  p+(1-\lambda)Y_e(t)+\lambda t v_e,
                     \qquad 0\le\lambda\le1.
\]
To see this, orient each arm with its labels. The signed swept
areas give the difference of the two vector indicators, since
their distributional boundary is exactly the difference of
the oriented jumps. This is Stokes' formula on the parameter
strips, tested with compactly supported smooth one-forms.
The homotopies are proper because both endpoints are in the
same tail cone and \(|Y_e(t)|\ge .95t-C_M\). Thus there is no
boundary of a parameter strip at infinity when testing such
forms. The difference of the indicators and the signed swept
areas can differ only by a constant vector, which is zero in
an open sector outside the swept tail cones. The area formula
bounds the absolute Gaussian area by the integral of the
unsigned two-dimensional Jacobian. This Jacobian is at most
\(|Y_e(t)-tv_e|\), because the \(t\)-derivative has norm at
most one. In the tail the swept points have projection along
\(v_e\) at least \(.94t-C_M\) for \(D\) small. Their Gaussian
density is bounded above by \(C_M e^{-.4t^2}\) throughout.
Cauchy–Schwarz against \(\phi(t)\), using the arclength
displacement bounds, proves
\(\gamma_2(B\ne B^0)\le C_M\sqrt D\).

By balance each mass of \(B^0\) is within \(m+C_M\sqrt D\) of
\(1/3\). Translation by \(-p\) changes each mass by at most
\(C|p|\). The centered ray masses are the angular widths divided
by \(2\pi\), so \(|\sum_e v_e|\le C_M(m+|p|+\sqrt D)\).
Using the displacement bounds again in (ARL1), and absorbing
a small multiple of \(D\), gives
\[
 D+h({\cal R}+R_{EE}+R_{EB})\le C_M(|p|^2+m^2).
\]
The mismatch indicator has variation dominated by \(C\mu_E\)
by the matching trace assumption. Hence the conditional Gaussian
isoperimetric estimate (RI2) applies with this \(R_{EE}\).
It absorbs the mass term for small \(h,m\), and gives
\[
 D+h({\cal R}+R_{EE}+R_{EB})\le C_M|p|^2,\qquad
                   m\le C_M(\sqrt h\,|p|+|p|^2).            \tag{ARL2}
\]

## Make a radial graph by changing only short pieces

Choose a fixed \(L>2+\max_e t_e\) from the uniform length bound
above. The arclength displacement bound at \(L\) gives
\[
  \int_0^L|Y'_e(t)-v_e|^2\,dt=2(L-Y_e(L)\cdot v_e)\le C_M D .
\]
Indeed \(L-|Y_e(L)|\le d_e(L)/L\), and the angle contribution is
bounded by the square of the difference of the unit directions
at \(L\) and at \(1\), which is at most \(C_M D\).
Let \(g_e=|Y'_e-v_e|^2\) on \([0,L]\) and zero elsewhere.
Declare \(t\) good when the average of \(g_e\) over every interval
containing \(t\) is at most \(\tau^2\), with \(\tau=10^{-4}\).
The complement has measure at most \(C\tau^{-2}\int g_e\)
by the uncentered maximal inequality on the line. For this
inequality, cover a compact subset of the superlevel set by
finitely many triggering intervals, select a disjoint family
whose threefold dilates cover it, and sum their lengths.
The superlevel set is open, as a triggering interval can be
enlarged slightly to make the specified point interior.

Choose any good \(t_*\) in \([t_e+1,t_e+2]\), which exists by
(ARL2) for small \(|p|\). Keep \(Y_e\) unchanged for \(t\ge t_*\).
On \([0,t_*]\) keep it on the good set and at zero, and replace
each intervening open interval by the straight segment matching
its endpoints. For an interval \((a,b)\) so replaced, at least
one endpoint is good, and \(\int_a^b g_e\le\tau^2(b-a)\).
The derivative of the straight interpolant differs from \(v_e\)
by at most \(\tau\), by Cauchy–Schwarz. On the good set the
original derivative differs by at most \(\tau\) almost everywhere
by differentiation of the interval averages. The piecewise
replacement is globally Lipschitz, including at accumulation
points of intervals: the successive chords have speed at most
one, and the original curve is one-Lipschitz. Its derivative
on the good set equals the original derivative almost everywhere,
by locality of the weak derivative. Thus on \([0,t_*]\) the
modified \(\widetilde Y_e\) satisfies
\(|\widetilde Y'_e-v_e|\le \tau\) almost everywhere, and consequently
\(|\widetilde Y_e(t)/t-v_e|\le\tau\) for \(0<t\le t_*\).

In particular the modified inner curves are radial graphs, since
the dot product of their tangents with their radial unit vectors
is positive. The ratio of their angular to radial tangent
components has absolute value at most \(4\tau\).
For small \(p\), the angles of \(v_e\) relative to \(u_e^0\)
are at most \(.05925\). Adding the deviation from \(v_e\)
keeps the phases within \(.06\). The unmodified tails meet
both the angle and slope bounds. The modified three arms are
disjoint except at \(p\) because they are radial graphs in
disjoint cones. Denote the resulting partition by \(\widetilde B\).

Let \(\mu_-\) be the arclength on removed arm portions and
\(\mu_+\) the arclength on inserted segments. Their total lengths
are at most \(C_M |p|^2\) by (ARL2) and the good-set estimate.
The Gaussian label discrepancy between \(B,\widetilde B\) is
at most \(C_M|p|^4\). Indeed the parameter-strip homotopy on a
changed interval of length \(b-a\) sweeps area at most
\(2(b-a)^2\) by the speed and displacement bounds. Sum these
areas and apply the same distributional argument as for \(B^0\).
The portions of the original and new arms that agree also have
matching oriented traces, since they are traversed in the
same direction from the apex. It follows that
\[
 |D(f_A-f_{\widetilde B})|\le C\mu_*,\qquad
                   \mu_*=\mu_E+\mu_-+\mu_+ ,               \tag{ARL3}
\]
and the derivative measure and mismatch are supported in a
fixed disk depending only on \(M\).

## The removed pieces have a small interaction budget

Write \(\mu_B,\mu_{\widetilde B}\) for the arclength along
the two three-arm partitions. The removed arclength pairs satisfy
\[
                h\iint \pi_r\,d\mu_-d\mu_B\le C_M |p|^2 .    \tag{ARL4}
\]
In fact the total contribution of \(P_{ef}(e^{u_{ef}}-1-u_{ef})\)
to the integral is bounded by \(C{\cal R}\).
For the linear part use \(P_{ef}(1+|u_{ef}|)\).
On the same arm, for \(t\le L\),
\[
 |u_{ee}(t,s)|\le C\big[1+t^2+s^2+(t-s)^2/h^2\big].
\]
The right side has bounded conditional mean under the
one-dimensional kernel in \(s\) at mean \(rt\) and variance
\(h^2\), uniformly for \(t\le L\). Hence its row integral
against \(P_{ee}\) is at most \(C_M/h\).
On different arms,
\(|u_{ef}(t,s)|\le C[1+(t^2+s^2)/h^2]\) and
\[
 P_{ef}= (2\pi h)^{-2}
                 \exp\big[-(t^2+s^2+rts)/(2h^2)\big].
\]
This again gives a row bound \(C/h\). Multiply by the removed
length and use (ARL2) to prove (ARL4).

The radial graph arclength \(\mu_{\widetilde B}\) is at most
\(C b\) in any disk of radius \(b>0\). Its radii about \(p\)
are restricted to an interval of length \(2b\), and each
radial arclength density is bounded. The same bound holds
for its restriction \(\mu_+\). With \(\epsilon=\sqrt{2(1-r)}\),
summing distance shells gives
\(\int G_\epsilon(x-y)d\mu_{\widetilde B}(y)\le C/h\).
The Gaussian midpoint factor in \(\pi_r\) is uniformly bounded,
so
\[
 h\iint\pi_r\,d\mu_+d\mu_{\widetilde B}\le C|\mu_+|
                                                 \le C_M |p|^2 .
\]
Cauchy–Schwarz for the positive Gaussian pair kernel controls
the other mixed terms involving \(\mu_+\) by the self
pairings already bounded in (ARL2), (ARL4) and this estimate.
For the remaining terms use \(\mu_-\le\mu_B\) and
\(\mu_{\widetilde B}\le\mu_B+\mu_+\). Thus
\[
 h\iint \pi_r\,d\mu_*d\mu_*+
 h\iint \pi_r\,d\mu_*d\mu_{\widetilde B}\le C_M|p|^2.         \tag{ARL5}
\]
Every measure entering (ARL5) has finite Gaussian weighted length.
The Cauchy–Schwarz identity follows by smoothing each measure
with the conditional Gaussian of mean \(\sqrt r\,x\) and
variance \(1-r\), and pairing in \(L^2(\gamma_2)\).

## The apex vanishes

The kept portions of the new arms contribute at most
\(\mathcal L_r(A)\) to \(\mathcal L_r(\widetilde B)\), by
positivity of the label-plane coefficients. The inserted
pieces contribute at most \(C_M|p|^2/h\) by the graph row bound.
Consequently
\(\mathcal L_r(\widetilde B)\le\mathcal L_r(T)+C_M|p|^2/h\).
The geometric estimate underlying (RI1) now bounds the slope
energy of \(\widetilde B\) by \(C_M|p|^2\). The additional
\(C_M|p|^2/h\) in the upper bound simply adds \(C_M|p|^2\)
to the right side after multiplying by \(h\). The mass error
is at most \(m+C_M|p|^4\), which is \(O_M(|p|)\) by (ARL2).
The slope proof uses angular functions and their derivatives
almost everywhere, so it applies to the Lipschitz radial graphs
constructed here. The phase estimate after a common rotation
then gives the same \(O_M(|p|^2)\) bound for weighted phase
energy.

For the two adjoint fields from (AJ3), the proof of (RI4)–(RI6)
applies with \(\widetilde B\) in place of \(B\) and \(\mu_*\)
in place of \(\mu_E\). Its inputs are precisely the compact
support and derivative domination in (ARL3), the baseline
surface budgets (ARL5), and the disk arclength bound for
\(\mu_{\widetilde B}\). It gives
\[
 |F_r(A)-F_r(\widetilde B)|
 \le C_M\left[|p|^2+|p|^{1+\alpha}
                          +h^{-3/2}e^{-c_M/h^2}|p|\right]
\]
for a fixed \(\alpha>0\). The angular interpolation from
\(T\) to \(\widetilde B\) has nonlinear adjoint error
\(O_M(|p|^2+|p|^{4/3})\) by the radius-preserving midpoint
estimate following (RI6).
For the Lipschitz angular functions the interpolation may be
approximated by smooth functions on compact logarithmic
radial intervals. The uniform angle and slope bounds, and
the integrable crossing-strip estimates in (SL5), pass the
adjoint expansion to the limit. The linear volume term now
costs \(O_M(|p|^2+m)\) since the endpoint mass error includes
only the additional \(O_M(|p|^4)\).

The microscopic adjoint bump tests both coordinates of \(p\)
with errors \(O_M(\sqrt h |p|)\). The stresses at \(A,T\)
vanish. Using (ARL2) to estimate the mass error and summing
the two adjoint bounds gives
\[
 |p|\le C_M\left[
  |p|^2+|p|^{1+\alpha}+|p|^{4/3}
                +(\sqrt h+h^{-3/2}e^{-c_M/h^2})|p|\right].
\]
For small \(|p|,h\) this forces \(p=0\). Equation (ARL2) now
forces \(D=m=0\). Each original unit-speed path has radius
equal to arclength, so is a straight ray. The centered ray
partition equals \(A\), and its sector widths equal \(2\pi/3\)
by balance.

The common tagged apex is essential in the arclength estimate
for the different-pair chord average. Establishing these
three tagged paths for an arbitrary middle-correlation contact
remains open.

## Combining bounded topology and the exterior graph

The initial arms in this comparison may be supplied by the
[bounded common-apex theorem](THREE_CELL_NEAR_ONE_COMMON_APEX.md#matching-the-three-arms-on-any-fixed-physical-scale).
For a fixed \(R\ge20\), it supplies one tagged tripod on a
triangle enclosing \(B_{10R}\) for all sufficiently high \(r\).
The same fixed-region clearing gives binary purity in the
annulus \([R/2,R]\). Coarse convergence eventually supplies
the price and conical support hypotheses of the
[effective exterior result](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md#price-control-from-coarse-distance-alone).
In the annulus \(2R\le |x|\le8R\) use the
[annular normal alignment by flux](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md#ties-on-the-remaining-bounded-open-rays).
Only the fixed annulus is needed for this input.
The [exterior graph comparison (EG2)](THREE_CELL_EXTERIOR_BINARY_GRAPH_PROPAGATION.md#the-existing-confinement-aperture-eg2)
extends to three radial tails. On \(s\ge8R\), its aperture
bound and \(|p|\le1/100\) give
\((|g(s)|+|p|)/(s-|p|)<.059\), hence angle at most \(.059\).
The radial slope is at most \(.32\) by (EG2). Choosing
\(M=9R\) attaches the required tails to the common tagged apex.
There is just one exterior crossing of each pair along the
matching triangle, so the labels agree with the resulting
three-arm partition outside it. Here the cutoff for compact
discrepancies in the theorem can also be taken to be any fixed
radius, by the same proof with constants depending on that
radius. In this application the three arms account for the
entire interface, so \(m=0\).

This gives a qualitative right-contact comparison that requires
no normal estimates on the compact core. Its bounded-topology
and annular thresholds have not been composed numerically.

### Explicit overlap at the exterior aperture

The exterior step (EG2) in this composition can use \(h\le10^{-3}\)
with no further smallness condition. Here are bounds for its
Gaussian currents at aperture \(1/17\), slope \(1/4\) and fixed
\(R\ge20\). Keep the binary tubes, the annular normal bound,
and the small prices in (EG0)–(EG2).

On a line \(y=a v^\perp+t v\) used in (EG2), take a real test
point at \(|t|=4000(1+R+|a|)\). For the two other tags use the
end near the negative reference tangent. This is inside the
spectator sector of the tested ray, at angular distance more
than \(1/3\) from its boundary. For the tested tag use the end
near the positive tangent. Its direction is tilted by
\(\arctan(1/4)\) up to an error \(1/3000\), so it is in a
pure adjacent sector at distance more than \(1/8\) in angle
from the cone tube. These distances use the angular perturbation
at most \(\arctan(|a|/|t|)\). A conditional Gaussian ball of radius
one twentieth of its center's norm stays in the corresponding
pure region outside \(B_{R/2}\). The Gaussian tail and
\(\operatorname{osc}\beta\le10^{-4}h\) give magnitude at least
\(1/4\) for the adjusted test contrast.

To count zeros in the real segment \([-L,L]\), use Jensen's
inequality about the test point, at radii \(B_0=|t|+L+1\) and
\(2B_0\). The entire score growth bound from (EG1) gives at most
\[
  \frac{\log 8+2B_0^2/h^2}{\log 2}
                  \le \frac{10^8(1+R+|a|+L)^2}{h^2}
\]
zeros on the segment. By coarea the projected arclength of
any tag in \(B_b(0)\) is at most \(8\cdot10^8(1+R+b)^3/h^2\).
For a point at longitudinal coordinate \(s>7.9R\) on the
outer tube, the adverse contributions in (EG2) have
distance at least \(.7s\) from the conditional center.
Sum distance shells \([.7s+j,.7s+j+1]\), \(j\ge0\),
around that center. Each is contained in the ball of radius
\(3s+j+1\) about the origin. The preceding projected bound
and \(\sum_{j\ge0}(1+j)^3e^{-4j}<2\) yield
\[
 U_{\rm other}+2U_{\rm core}\le
       10^{13}h^{-4}(1+s)^3e^{-(.7s)^2/(2h^2)}.
\]
Use that bound against \(2U_+\ge(2/\pi h)e^{-(.66s)^2/(2h^2)}\).
Their ratio is at most
\(2\cdot10^{14}(s/h)^3 e^{-.0272(s/h)^2}<1\) for
\(s/h>158000\). Thus (EG2) continues the orientation through
the exterior whenever its explicit inputs hold.

In the resulting core-to-tail comparison, the angular and slope
allowances are \(.059\) and \(.32\) on the tails and there is no
slope bound on the incoming compact core. What remains to
make the overlap a numerical correlation interval is a
quantitative version of the bounded common-apex statement and
the annular flux entry at a usable \(r\), together with effective
constants in (ARL1)–(ARL5) and the adjoint absorption.
The [balanced lens test](THREE_CELL_BALANCED_LENS_REMOVAL.md)
identifies a competing route to bounded topology and the term
still needed to rule out short lenses.

## Right-contact bound with a missing tagged length

The derivative comparison also gives an estimate when a candidate
has only truncated arms. Fix \(M\), let \(A\) be an actual right
contact, and consider an auxiliary radial graph partition \(B\)
about \(p\) with angles at most \(.06\) and slopes at most \(.32\)
as in [the compact-extra-interface comparison](THREE_CELL_RIGHT_CONTACT_EXTRA_INTERFACES.md).
Allow the pair traces of \(A\) and \(B\) to disagree along a
set of the auxiliary arms of total arclength \(\ell\). Assume the
two partitions agree outside \(B_M(0)\), and let
\(m=\gamma_2(A\ne B)\). For sufficiently small \(\ell,|p|,m,h\),
there are constants \(C_M\) and \(\alpha>0\) such that
\[
 \begin{split}
 |p|&\le C_M\big(\ell^{(1+\alpha)/2}
                     +\ell^{2/3}+\sqrt{h\ell}\big),\\
 E(B)&\le C_M\ell,\qquad
 m\le C_M(\sqrt{h\ell}+\ell),\qquad
 \inf_{\widehat T}\gamma_2(A\ne\widehat T)\le C_M\sqrt\ell .
 \end{split}                                                \tag{ARL6}
\]
Here \(E(B)\) is the Gaussian-weighted slope energy and
\(\widehat T\) ranges over centered labeled regular tripods.
Thus any quantitative local simplex basin of Gaussian label
radius \(d_0\) excludes a nonsimplex right contact with
\(\ell<(d_0/C_M)^2\) in the regime of this estimate.

For the proof, let \(\mu_K\) be the kept arclength with matching
oriented traces, \(\mu_L\) the remaining arclength of \(B\),
and \(\mu_E\) the remaining actual arclength of \(A\).
Since the radial chart has linear disk arclength growth,
\[
           h\iint \pi_r\,d\mu_Ld\mu_B\le C\ell .
\]
This is the charge for the missing tags, independent of \(m\).
Comparing the positive surface sums for \(A\) and \(B\) leaves
the self interactions of \(\mu_E\) and its mixed interactions
with \(\mu_K\) as positive reserves. The geometric comparison
in (RI1), with the same unbalanced mass error, gives
\[
 E(B)+h\iint\pi_r\,d\mu_Ed\mu_E+
       h\iint\pi_r\,d\mu_Ed\mu_K
                         \le C_M(p^2+m^2+\ell),
\]
where \(p^2=|p|^2\). Cauchy–Schwarz bounds the remaining
\(\mu_E,\mu_L\) interaction by the geometric mean of their
self interactions. Thus for \(\mu_*=\mu_E+\mu_L\),
\[
 h\iint\pi_r\,d\mu_*d\mu_*+
 h\iint\pi_r\,d\mu_*d\mu_B\le C_M(p^2+m^2+\ell).
\]
Matching oriented traces imply
\(|D(f_A-f_B)|\le C\mu_*\). The Gaussian isoperimetric bound
(RI2) for the mismatch set absorbs \(C_Mm^2\), giving
\(m\le C_M(\sqrt h\,b+b^2)\) with \(b=(p^2+\ell)^{1/2}\).
The preceding surface and slope budgets are now \(O_M(b^2)\)
in their normalized units.

The signed stress estimate (RI4)–(RI6) applied to these
budgets costs
\(O_M(b^2+b^{1+\alpha}+h^{-3/2}e^{-c/h^2}b)\).
The proof uses the disk arclength bound of \(B\) for the mixed
interaction and the compact support of \(\mu_*\). The same
angular interpolation yields a nonlinear error
\(O_M(p^2+b^{4/3})\). Its linear mass error is
\(O_M(m+p^2+|p|b)\), from the translated angular Jacobian
formula in (SL5). The two microscopic adjoint responses
test \(p\) with error \(O_M(\sqrt h\,b)\).
Since both actual endpoint \(A\) and reference \(T\) are
stationary, the combined inequality is
\[
          |p|\le C_M(b^2+b^{1+\alpha}+b^{4/3}+\sqrt h\,b).
\]
The exponentially decaying term has been absorbed into
\(\sqrt h\,b\). Use \(b\le |p|+\sqrt\ell\) and absorb the
\(|p|\)-terms for small parameters to obtain the first bound
of (ARL6). This gives \(b\le C_M\sqrt\ell\).
The remaining bounds follow from the slope and mismatch
estimates and the Gaussian phase alignment after balance.
The estimate thus pays a small total missing length using
a local basin. A geometric bound placing the aggregate trace
loss of arbitrary short lenses below that basin threshold
is still needed.
