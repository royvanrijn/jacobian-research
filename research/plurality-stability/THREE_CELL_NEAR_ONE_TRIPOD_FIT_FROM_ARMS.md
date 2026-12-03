# Tripod fitting from binary arm collars

The price-free affine estimate and the corrected torque yield a
parameter-ordered route to a microscopic tripod fit. It uses the
existing uniform mesoscopic test and a binary microscopic seed.
It removes the separate three-phase microscopic classification test.
The geometry follows after making the test tolerance small,
selecting a finite large launch radius, and then decreasing the
noise length.

### Mesoscopic input and orientation on the arms

Fix a bounded physical ball containing the junction and the compact
windows below. Use (P6), the coarse distance result, and the
small-noise price estimate (EL6). For each tolerance \(\xi>0\),
the mesoscopic test and its transfer to actual Gaussian maximizers
give numbers \(S_0,\ell_0>0\) such that at every center in that
bounded ball and every noise radius \(s\) with
\[
                  S_0\le s,\qquad es\le\ell_0
\]
there is a constant, binary halfplane, or regular tripod template
with label area error at most \(\xi s^2\) in \(B_{16s}\).
For centers in a physical \(B_M\) and coarse mismatch at most
\(10^{-8}\), (MF1) and (MF8) give explicit choices. Take
\(\epsilon=\min(1,\xi/256)\) and its \(\lambda=\epsilon^2/(2\cdot10^{20})\).
Use the physical mesoscopic scale \(\ell=16es\). It suffices to set
\[
 S_0=\frac{10^{22}}{16\lambda^{5/2}},\qquad
 \ell_0=\min\left\{\frac{10^{-12}}{16K(2+M)},
       \frac{\lambda}{16(4.56\cdot10^{10}+67(1+M))K^2}\right\},
 \qquad K=2053 ,
\]
and impose \(e(2+M)\le10^{-33}\).
Area in noise coordinates is multiplied by \((16s)^2\) when the fitted
unit disk is returned to \(B_{16s}\).
[Direct mesoscopic fit and Gaussian transfer](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)

Enlarging \(S_0\) using the onset radius in (P6), the closed winner sets
in \(B_{8s}\) differ in local distance from the template sets
by at most \(C\sqrt{\xi}s\). This estimate follows on the
actual-winner side from the density at any active winner. On
the reference side, a disk centered close to a template sector
contains a fixed area fraction of that sector, so the absence
of the corresponding winner would contradict the same area
error. The constants for these two implications are uniform
on the bounded region. They are the geometric estimates in
the effective preparation for (WS4).
[Mesoscopic test, transfer and winner-set estimates](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md#the-mesoscopic-test)

Use the coarse fixed-circle winding argument to obtain
an actual triple tie \(p\).
[Coarse winding](THREE_CELL_NEAR_ONE.md#intermediate-scales-and-localization-of-triple-ties) This existence step needs the three strict
winner arcs and the binary phase-transition bands on the
fixed comparison circle. The coarse winner-set estimates
place \(p\) as close to the physical Gaussian center as
desired once the coarse tolerance is small. Work in noise
coordinates at \(p\).
For \(R\ge S_0\), \(eR\le\ell_0\), a mesoscopic model in
\(B_{16R}(p)\) is a tripod. Indeed all three labels have
density near \(p\) by (P6), and their reference sectors
must all come within \(C\sqrt{\xi}R\) of \(p\). This puts
the model apex \(q\) within \(C'\sqrt{\xi}R\) of \(p\).

Every active pair tie in the annular region
\(R/8\le |x-p|\le5R\) lies near one of the model's positive
rays, within \(C''\sqrt{\xi}R\) of it. Choose \(\xi\) small
in comparison with the fixed geometric constants. At such
a tie \(x\) the spectator is absent in \(B_{cR}(x)\), for a
fixed \(c>0\) independent of \(\xi\). The binary-model
hierarchy at this tie consists of the following windows.

* For \(S_0\le s\le cR/32\), use the mesoscopic test centered
  at \(x\), with \(B_{16s}(x)\subset B_{cR}(x)\).
  If its model were to have any spectator point in
  \(B_{4s}(x)\), uniform sector density would give
  spectator area bounded below by a fixed positive
  multiple of \(s^2\) in \(B_{8s}(x)\), contradicting the
  chosen \(\xi\). Both incident labels survive near \(x\),
  so the model in the smaller ball is a binary halfplane.
  Its offset at \(x\) is at most \(C\sqrt{\xi}s\).
  Consecutive radii within a factor two have close oriented
  halfplanes by their overlap and (P6). In a final smaller
  comparison ball with \(s\asymp cR\), its orientation and
  offset are within \(C'\sqrt{\xi}\) and \(C'\sqrt{\xi}R\),
  respectively, of the incident ray of the launch tripod.
* Fix a seed cut scale \(H\) large enough for the
  (WS3)–(WS5) tails. Once \(S_0\) is selected, fix a binary
  seed comparison radius \(M_b\) much larger than
  \(H+S_0+R_0\), where \(R_0\) is the phase density onset
  in noise coordinates. A binary microscopic fit in
  \(B_{M_b}(x)\) with sufficiently small absolute label
  error gives the binary models on all the remaining
  dyadic scales between \(H\) and \(S_0\), the starting
  stress flux, and the score gradient at the actual tie.
  Supply this seed by the quantitative binary graph
  theorem (SL1)–(SL3), taking its observation square to
  contain \(B_{M_b}(x)\). Its slope bound gives the
  desired label error, as well as a graph that passes
  through the actual tie. Local comparison using the
  Gaussian kernel gives the corresponding score and
  cut-force errors. The spectator exclusion on
  \(B_{cR}(x)\) supplies the whole support needed for
  the binary theorem. The required support radius and
  \(M_b\) are chosen before the launch radius \(R\).
  [The binary graph theorem](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md#a-binary-collar-theorem)

Join the pair-side endpoints of successive cuts as in
(WS4), in pure-label regions of depth at least a fixed
multiple of their radius. Their tangent sides are fixed
by the pair labels. The summed flux errors along a dyadic
chain are bounded by
\[
       C\bigl(eR+e\|\beta\|R^2+\|\beta\|R+e^{-c' H^2}\bigr)
\]
plus the binary seed error. At the final scale the two
cut endpoints lie deep in their respective sectors of
the launch tripod. For every tie on the same arm, join
these endpoints to the endpoints of a single canonical
cut across that arm at launch radius \(R\).
The segments remain deep because the two corresponding
endpoints are deep in the same convex reference sector.
Hence all true oriented score-gradient normals on this
arm are close to one common oriented normal. This
conclusion does not assign an orientation to the
large-scale force from a label mismatch bound alone.

The common direction is close to the launch tripod
normal by a crossing test. If its distance from the
reference inward normal \(n_0\) is at least \(b>0\), the
unit vector in their difference has inward component
at least \(b/2\) for the common normal and at most
\(-b/2\) for \(n_0\). A segment of length a fixed fraction
of \(R\), oriented in this direction and centered on the
model ray, then has strict opposite labels at its
endpoints in the order positive to negative. Choose
\(\sqrt\xi\ll b\) so the label margins survive, and
the flux errors smaller than a fixed multiple of \(b\).
The spectator is absent throughout the segment.
Every actual zero crosses with strictly positive
directional derivative, giving a contradiction.
This test uses only binary seeds and the launch model,
without orienting a central microscopic tripod first.
[Dyadic force comparison and the oriented crossing test](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md#dyadic-flux-comparison)

It follows that on the measured annular region every
actual pair tie in its binary neighborhood has positive
normal derivative in the reference arm normal and
an arbitrarily prescribed small slope \(\Lambda\) in
the reference arm coordinates. Each normal segment
of width \(c_1R\) over that arm has opposite endpoint
labels and omits the spectator. Every zero is an
active tie with positive crossing. The intermediate
value theorem, this crossing sign, and the implicit
function theorem give precisely one graph on the
full tangential interval needed to cover the
annulus \([R/4,4R]\) and its fixed-fraction enlargements.
Their slopes are at most \(\Lambda\). The initial
graphs have coarse height \(O(\sqrt{\xi}R)\) relative
to the launch model. This relative height and the
small slope ensure \(|x-p|\) increases strictly
along each outgoing graph on the stated annulus.
In particular each circular slice has just the three
indicated label transitions.

### Explicit annular graph collars

Here are uniform constants for the launch step, using
[the deep-join and flux estimates in JD4–JD5](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md#explicit-stress-comparison-between-two-cuts).
Let \(p\) be an actual triple with physical \(|p|\le1/4\).
The coordinates and radii in this subsection are in noise units
centered at \(p\), with physical lengths specified where needed. Let \(0<\Lambda\le10^{-4}\), and put
\[
 \alpha=10^{-8}\Lambda,\quad \xi=10^{-14}\alpha^2,\quad
 S=10^{90}\xi^{-5},\quad \ell_*=10^{-55}\xi^2,\quad
 \theta=10^{-30}\Lambda^3 .
\]
For the intermediate binary fits use
\[
 \alpha_b=10^{-6},\qquad \xi_b=10^{-26},\qquad
 S_b=10^{90}\xi_b^{-5}=10^{220},\qquad H=10^8/\Lambda .
\]
The support of the initial binary graph is controlled by
\[
 B=\max\{H,S_b\},\qquad
 U=10^{650}\bigl(100(4B+1)\bigr)^4(2\theta)^{-4}.
\]
The graph supplies the force at \(H\), the intermediate models
preserve pure joins between cuts, and the finer fit enters at
launch radius \(R\). This gives support growth \(\Lambda^{-16}\)
when \(H\ge S_b\).
Suppose the coarse Gaussian label mismatch is at most \(10^{-119}\)
and the noise length and launch radius satisfy
\[
 R\ge \max\{S,10^6U\},\qquad
 e\le \min\{(10^{16}U)^{-1},\,\ell_*/(2R),\,10^{-35}\Lambda/R^2\}.
                                                               \tag{CB3}
\]
Obtain the launch tripod \(Y\) on \(B_{16R}(p)\) from (MF1) and
(MF8). Its apex \(q\) is at distance at most \(2\alpha R\) from \(p\),
and inside \(B_{8R}(p)\) the actual winner sets and their
corresponding model sectors have two-sided error at most
\(\alpha R\). For each pair, in tangent and normal coordinates of
the corresponding arm from \(q\), there is exactly one active
interface graph in
\[
 [R/5,21R/5]\times[-R/32,R/32].
\]
Its height is at most \(\alpha R\) in absolute value and its slope
has absolute value at most \(\Lambda\). The three graphs agree
with the cyclic incident labels and exhaust the corresponding
interfaces in the rectangle interiors. On each circle centered at
\(p\) of radius in \([R/4,4R]\), the three graphs give exactly one
transition per arm.

Here and below the smallness conditions of (SL4), (JD1), and
(JD4) hold at each physical center in this construction.
Indeed those centers are in \(B_2\), and the strongest relevant
radius constraint \(e(8R+1)(2+2)\le10^{-14}\) follows from (CB3).
The price bound \(\|\beta\|_2\le e\) follows from the
[coarse price estimate](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md#price-control-from-coarse-distance-alone).
For the mesoscopic model at launch scale \(R\), use
\(\epsilon=\xi/256\), \(K=2053\), and physical scale \(16eR\).
Then \(\lambda=\epsilon^2/(2\cdot10^{20})\ge\xi^2/10^{26}\).
The kernel and almost-minimality inequalities of (MF1) and (MF8)
hold by \(R\ge S\) and \(eR\le\ell_*\).
The deep-join winner-set bound applies since
\(\xi<(9\cdot10^{-13})\alpha^2\) and \(\alpha S\ge4\).
At \(p\) all three labels are active, so the launch model is a
tripod and the apex bound follows from its sector distances.

For a pair tie \(x\) in \(R/8\le |x-p|\le 5R\), the launch
winner-set bounds give normal distance at most \(\alpha R\)
to its model pair line and tangential coordinate at least
\(-2\alpha R/\sqrt3\) from \(q\). Since \(|x-q|\ge R/8-2\alpha R\),
that tangential coordinate is in fact larger than \(R/10\).
The model spectator lies in the opposite axial halfspace, so
the actual spectator is absent in \(B_{R/100}(x)\).
This supplies the polynomial binary graph theorem (BP1)–(BP2)
with \(b=4B\), slope target \(2\theta\), and support \(U\).
In fact \(B_{4U}(x)\subset B_{R/100}(x)\), and the physical
center satisfies \(|x_{\rm physical}|<2\).
Thus the graph is anchored at the tie in the square with
normal \(n_x\) into the first incident label, with
\[
                   \operatorname{Lip}(g_x)\le2\theta .
                                                               \tag{CB4}
\]
[Polynomial binary collar (BP1)–(BP2)](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md#polynomial-support-for-the-binary-collar)

Set \(T=R/10^4\), which is at least \(100B\). Start with the
centered halfplane cut of half-length \(H\) and use scales beginning
with \(10H\). Join this cut to cuts at successive doubled scales,
taking the last step slightly shorter if needed to end at \(T\).

For a scale \(t<S_b\), use the halfplane through \(x\) from the
small graph. Its two-sided winner-set error on \(B_{2t}(x)\)
is at most \(4\theta t\), by projection at fixed tangential
coordinate. For \(S_b\le t\le T\), apply (MF1) and (MF8) with
\(\epsilon_b=\xi_b/256\) and physical scale \(16et\).
Here \(t\ge S_b\) and
\[
 et\le eR\le\ell_*
 \le10^{-55}\xi_b^2 ,
\]
so the two mesoscopic conditions hold with \(\xi_b\).
The deep-join winner-set bound gives error at most
\(\alpha_b t\), since \(\xi_b<9\cdot10^{-13}\alpha_b^2\)
and \(\alpha_b t\ge4\).
The actual spectator is absent in \(B_{R/100}(x)\), which
contains the fit and the winner-set comparison neighborhoods
at \(16t\le16T\). The model spectator is therefore absent in
\(B_{4t}(x)\), where the tie ensures both incident model labels occur.
The model is binary halfplane geometry there. The foot of its
pair line is at distance at most \(\alpha_b t\) from \(x\).
Use the normal cut through the foot of half-length \(t/10\).

At the first join, both cuts have half-length \(H\).
Its endpoints and their depth-\(H\) neighborhoods lie in
\(B_{3H}(x)\), where the anchored graph has two-sided error
at most \(6\theta H\). The first scale \(10H\) has error at
most \(10\alpha_bH\), including the case that it uses the
anchored graph, since \(4\theta<\alpha_b\).
The deep-join bound gives actual depth at least
\(H-12\theta H-10\alpha_bH>H/2\).
At successive scales \(t\le t'\le2t\), the endpoint depths are
at least \(t/10\) in their own models, and the endpoints and
joins with these depth neighborhoods fit in the needed
comparison balls. Their actual depth is at least
\(t/10-(2t+t')\alpha_b\ge t/20\).
Thus changing the intermediate tolerance leaves every depth
used in the force estimates unchanged.

The last cut is joined to the launch tripod cut through
\(q+R\tau\) of half-length \(R/10\), with \(\tau\) the
outgoing ray for the pair. All corresponding endpoints
and joins are in \(B_{8R}(p)\). The last local cut has
intrinsic endpoint depth \(T/10\). The deep-join estimate
gives actual depth at least \(R/(2\cdot10^5)\) on these
last joins, since \(T/10-2\alpha R-\alpha_b T\) is larger
than this quantity. The combined length of the two joins
is at most \(14R\). In (JD4) the last comparison can use
the noise-coordinate ball about \(p\) with radius \(8R\).

Let \(F^*\) be the force on the canonical launch cut, and orient
all cuts consistently by the pair. From (JD4) the sum of force
errors along the chain and the last comparison is bounded by
\[
 10^5eR+2\cdot10^{11}/(10H)^3+2\cdot10^{27}/R^3 .
\]
For this estimate sum \(et+e\|\beta\|_2t^2+\|\beta\|_2t\)
geometrically and use \(eR<1\). Bound the exponential terms
by \(2/x^2\) for the exponent \(x\) in (JD4), first with
depth \(t/20\) and on the last comparison with depth
\(R/(2\cdot10^5)\).
For the initial force use (JD5). The area difference from the
anchored halfplane in \(B_{3H}\) is at most \(18\theta H^2\)
by graph integration. The leading calibration error
\(40\cdot18\theta H^2\) is at most \(7.2\cdot10^{-12}\Lambda\),
since \(H=10^8/\Lambda\).
The remaining (JD5) terms are \(20eH^2+4He+50H\exp(-H^2/16)\).
By (CB3) and \(H\le B\le U\le R\), the total with the chain error is at most
\(10^{-8}\Lambda\). Thus each \(n_x\) has unit direction within
\(2\cdot10^{-6}\Lambda\) of the orientation determined by \(F^*\),
since the multiplier
\(\sqrt{2/\pi}\phi_a^{(2)}(x_{\rm physical})\) in (JD5)
is greater than \(1/100\) on \(B_2\).

Let \(n_*\) denote this common oriented normal and \(n_0\)
the oriented normal of the launch ray. If \(|n_*-n_0|\ge\Lambda/4\),
use the unit vector \(v=(n_*-n_0)/|n_*-n_0|\).
Along the segment of half-length \(R/50\) in direction \(v\)
centered at \(q+R\tau\), the endpoint model pair labels are first
and then second, and each endpoint has depth at least
\(\Lambda R/400>\alpha R\) in its own sector. The actual
endpoints thus have those labels. The spectator is absent
throughout this segment by the launch winner-set bound.
Every zero has positive directional derivative, since each
actual normal there is close to \(n_*\) and
\(v\cdot n_*\ge\Lambda/8\). The prescribed descending sign change
is impossible. Hence \(|n_x-n_0|<\Lambda/3\) on the whole
measured arm. On each normal segment of the graph rectangle
the spectator is absent and the two endpoints have opposite
strict labels, by the same model depth bound. All zeros are
upward, so there is exactly one. The implicit differentiation
formula for its slope gives absolute value at most \(\Lambda\).
The normal distance bound gives the height.
Within this collar the radial coordinate from \(p\) is strictly
increasing on the graph: its squared derivative in the ray
parameter is \(2(s+O(\alpha R))+2(g(s)+O(\alpha R))g'(s)>0\).
The two endpoint radii bracket \([R/4,4R]\).
Every active tie in that annulus was already confined to its
corresponding narrow outgoing tube, which proves the assertion
about circular slices.

### Affine fits, flux apex and annular error

For a circle in the measured annulus, take a fixed
small angular aperture around each launch ray for
its interface arc. The aperture endpoints and the
connecting segments between circles lie in the two
adjacent pure phases at depth at least \(c_2R\).
The actual graph meets its arc in one point \(x_i\).
Take the local graph there with its height zero,
comparison radius \(R_g=c_3R\), and agreement depth
\(d\) a fixed positive fraction of \(R_g\).
Choose the constants \(c_1,c_2,c_3\) and the apertures
in that order small enough that the \(d\)-neighborhood
of each arc and of its normal straight cut lies in
the binary graph collar. The straight cut's endpoint
depth \(D\) may be a fixed fraction of \(R_g\).
The slope estimates ensure a uniform transverse
arc coordinate derivative of magnitude at least
\(1/2\). All depth constants are independent of \(R\)
and the final noise length.

Use (AF5), with \(H\le2R_g\Lambda\), and (AF2) in
each such graph. Their common bound is of the form
\[
 E_{R_g}\le C\Lambda^2/R+
 C\Lambda\bigl(eR+e^2 R^2+R^2 e^{-c_4R^2}\bigr),
                                                            \tag{CB1}
\]
where the centers remain physically bounded.
The fitted affine line in (BW1) passes through the
actual cut point \(x_i\). Equations (BW2), (AF14)
and (AF15) give the magnitude error of each
\(F_i\) relative to \(a_0 W(x_i)\), with \(a_0=\sqrt{2/\pi}\).
It is bounded by \(C E_{R_g}+O_R(e+\|\beta\|_\infty)\)
and a polynomial times an exponential in \(R^2\).
Use the bounded-region force estimate (WS2) for
the straight-to-arc transfer. The density variation
across the whole comparison circle is \(O(eR)\).
Equation (BW3) gives the intrinsic moment error
\(O(\sqrt{E_{R_g}})\) with the same additional small
terms. No fixed-depth Taylor remainder is multiplied
by the large annulus radius here.

The first two force vectors on a reference circle
in \([R,2R]\) are independent with a lower singular
value bounded below on the physical compact set.
Indeed the calibrated force vectors are close
to positive multiples of the corresponding
outgoing directions of the launch tripod, and the
angle of those directions is \(120^\circ\).
For the apex offset, let \(\tau_i^0\) be its template
direction. Since \(x_i\) lies within
\(C\sqrt{\xi}R\) of the model line and the template
apex \(q\) is within the same order of \(p\),
\(|(J(x_i-p))\cdot\tau_i^0|\le C\sqrt{\xi}R\).
The actual \(F_i\) differs from its calibrated
reference multiple of \(\tau_i^0\) by
\(O(\Lambda+\sqrt{E_{R_g}})+O_R(e+\|\beta\|_\infty)\)
and the Gaussian tails. Using the centered moment
estimate and the first inequality in (AF11) bounds
the flux vertex \(v\) by
\[
 |v-p|\le C(\sqrt{\xi}+\Lambda+\sqrt{E_{R_g}})R
             +O_R(e+\|\beta\|_\infty)+\operatorname{poly}(R)e^{-c_5R^2}.
\]
Thus \(|v-p|\le R/8\) once the prescribed tolerance
is small, \(R\) is large and \(e\) is small.
Absolute microscopic control of this *exterior*
fitted apex is not needed.

Apply corrected torque and force transport (AF7)–(AF11)
to the deep connecting paths, and (AF16) to all the
measured radii. The angular comparison term there
has a prefactor \(R\), but in its magnitude component
that multiplies \(E_{R_g}\), not \(\sqrt{E_{R_g}}\).
The actual anchor error \(\eta_{\rm loc}\) is zero.
The source and pressure terms are \(O_R(e+\|\beta\|_\infty)\)
at fixed \(R\), using (WS2) and (AF8); all their
coefficients can be computed on the bounded region.
Hence there are constants independent of \(R,e\)
and the final choice of \(\Lambda\le1/100\) such that
the resulting regular tripod \(Y_v\) has centered
annular mismatch at most strip half-width
\[
 h_R\le C\bigl(\Lambda^2+\Lambda/\sqrt R\bigr)
                 +\operatorname{poly}(R)e^{-c_6R^2}
                 +O_R(\sqrt e+\sqrt{\|\beta\|_\infty}).    \tag{CB2}
\]
The annulus may be taken to be
\(B_{3R}(v)\setminus B_{R/2}(v)\). Its circles fit the
measured radius range about \(p\), and the ordered labels
and the outgoing monotone graph intersections ensure
agreement away from the three strips as in (AF16).

### A numerical annular tripod estimate

Work in noise coordinates about a physical point \(x_0\in B_1\) and
write \(p=0\) for the pivot in those coordinates. Assume
\(R\ge10^7,\ eR\le10^{-20},\ |\beta|\le e\), and the hypotheses of
(SL4). Suppose the following collar conditions hold.

* A launch tripod has apex \(q_0\) with \(|q_0|\le2\cdot10^{-6}R\).
  In \(B_{5R+1}\) each actual winner is within \(10^{-6}R\)
  of its own corresponding closed model sector.
* About each launch ray, in coordinates relative to \(q_0\), on
  \(R/5\le s\le21R/5,\ |t|\le R/32\), the two incident labels
  occupy the two sides of one stationary graph, with Lipschitz
  constant at most \(\Lambda\le1/100\) in these frame coordinates.
  Its labels agree with the corresponding model sides. There is
  no spectator in this rectangle.

Set
\[
 d=R/10^6,\quad q_R=\exp(-d^2/2),\quad
 E=\frac{200\Lambda^2}{R}+\Lambda(eR+R^2q_R),\qquad
 B_R^{\mathrm{err}}=\sqrt E+RE+eR^2+R^4q_R .
\]
If \(\Lambda+B_R^{\mathrm{err}}\le10^{-10}\), there is a regular
tripod of apex \(v\), \(|v|\le R/8\), such that all actual
labels agree with it on \(B_{3R}(v)\setminus B_{R/2}(v)\)
outside the reference-line strips of half-width
\[
 H_R\le10^{10} B_R^{\mathrm{err}}.
 \tag{NC1}
\]
In particular, for target \(0<h\le1\), the scalar assumptions imply
\(H_R\le h\) if
\[
 \Lambda\le\sqrt h/10^{11},\quad R\ge10^{17}/h,\quad
 0<e\le h^2/(10^{30}R^2).
 \tag{NC2}
\]
The graph and winner hypotheses remain as specified above.

### Choice of the cuts

On each measured circle centered at \(p\) of radius \(r\in[R/4,4R]\)
take the arc of angle \(|\theta|\le10^{-3}\) about its outgoing parallel
to the corresponding launch ray. These angles refer to \(p\), whereas
the model graph is expressed relative to \(q_0\). A graph point
has normal displacement at most \(10^{-6}R\) from its supporting
launch line, by the winner inclusions for its two incident labels.
Thus its absolute normal coordinate in the pivot frame is at most
\(3\cdot10^{-6}R\). All points of an arc and its \(d\)-neighborhood
lie in their collar rectangle. For the tangential coordinate this
uses
\(r\cos(10^{-3})-2\cdot10^{-6}R\ge0.249 R\) and
\(r+2\cdot10^{-6}R\le4.001R\) on the arc.
For the normal coordinate the bound is
\(4R\sin(10^{-3})+2\cdot10^{-6}R<0.005R\).
The margins to the ends and sides of the rectangle exceed \(d\).

The arc endpoints are in the corresponding two strict phases,
since their margins to their model sectors' complements are greater
than \(2\cdot10^{-4}R\) even after subtracting \(|q_0|\).
Every point outside the three arcs on such a circle is also this
deep in its own model sector, since both boundary-angle margins
lie in \([10^{-3},2\pi/3-10^{-3}]\).
Within the corridor the radial distance from \(p\) of the
graph point is strictly increasing with its tangential coordinate:
the derivative of half its squared distance is
\(s+q_0\cdot\tau+(f(s)+q_0\cdot n)f'(s)>0\).
There is therefore one active crossing \(x_i(r)\) on each arc.
The three arc transitions follow the model's cyclic label order.

Recenter the local binary graph at \(x_i(r)\), retaining the
launch axes, and extend its height by constants outside the
given tangential interval. Take \(R_g=R/200\) for (AF2) and
straight-cut normal half-length \(D=R/10^5\) for (AF14).
The graph through the anchor is available on \([-2R_g,2R_g]\)
and in \(d\)-balls about these evaluated points.
The whole \(d\)-neighborhood of the fitted normal cut through
\(x_i(r)\) also lies in the same graph rectangle.
The fitted slope of (BW1) has magnitude at most \(\Lambda\).
On the circular arc, its signed normal coordinate has
arclength derivative of magnitude at least \(1/2\), from
\(|\theta|\le10^{-3}\) and \(|a|\le\Lambda\).
Each arc endpoint has fitted normal depth at least \(D\).
For this, the absolute tangential difference from \(x_i(r)\)
is at most \(2\cdot10^{-6}R\), while the absolute normal
difference is at least \(r\sin(10^{-3})-3\cdot10^{-6}R\).
Also \(d\le R_g/20\), as required in (BW3), and arc length
is below \(R\).

Join corresponding endpoints of the straight and circular cuts
by straight segments. The straight-cut endpoints are in the
respective model sectors at depth at least \(8\cdot10^{-6}R\):
their displacement across the launch normal is at least
\(D/\sqrt{1+\Lambda^2}\) and the anchor is within \(10^{-6}R\)
of that launch line. The other boundary of the sector is
farther because all cuts stay near its outward ray.
Both sets of endpoints therefore lie in one corresponding
convex sector at depth exceeding \(2d\). So does each joining
segment, by convexity using the two signed supporting distances.
The actual single-phase depth is at least \(d\) by the
one-sided winner estimate. The lengths and region are bounded
by \(16R\) and \(B_{5R}\). Corresponding arc endpoints for
different radii are on the same rays from \(p\), so use their
radial joins, also in \(B_{5R}\) with depth \(d\) and total
length at most \(16R\). These join regions are simple.
In the straight-to-arc transfer, a signed boundary suffices.
Its winding multiplicity is at most five, as a generic
auxiliary ray intersects the three segments and one circular
arc in at most five points. This factor need be charged
only in the source integral of (AF15).

The flux identities here use the signed oriented stress on the
arcs and segments. To justify raw traces, one may mollify the
distributional identities and pass to the limit at the cuts.
The terms integrating \(q(x-tz,x+(1-t)z)\) are continuous in
\(x\), by restricting \(t\) away from zero and one and \(|z|\)
to bounded ranges, using local \(L^1\) continuity of translates
of the labels and then charging the discarded tails. The first
stress term uses \(q(x,x+z)\) and is continuous on each open
strict phase by the same translation estimate. The cuts meet
the local interface in a set of arclength zero. Gaussian moment
bounds then permit dominated convergence on the cuts and joins.
For torque use mollification of the vector field in (AF7);
its raw limit on the arcs is (AF9).

### Error budget

Write \(\epsilon_1\) for the tangent slope forcing.
By (AF5), the physical center used at a recentered anchor has
norm at most \(2\), and the recentered height bound
\(H\le2R_g\Lambda\) gives \(\epsilon_1\le 3e+4R q_R\).
Inserting it in (AF2) gives the energy upper bound \(E\) above.

On \(B_{5R}\) use \(\min W\ge1/100\), \(W_{\max},\gamma_{\max}\le1\),
and \(\sup|\nabla W|\le e\).
For the force source use
\[
 \int_{B_{5R}}|f^0+2b\nabla\gamma|\le300eR ,
\]
by \(\Xi_s\le40s\) from (JD4) and \(|\beta|\le e\).
For the torque source use
\[
 \int_{B_{5R}} |g_0|\le3000eR^2 .
\]
In fact (AF8) at radius \(5R\), with \(W_{\max}/a^2\le2\),
gives at most \(2e(40+3)(5R)^2+2\pi e^2(5R)^3\).
Put \(A=\sqrt{2/\pi}\,W(0)\ge1/200\).
Write \(\tau_i^0\) for the oriented tangent of the launch ray.
The uniform bounds are
\[
\begin{array}{ll}
 \delta_F,\eta_F &\le10^3(eR+R^3q_R),\\
 \delta_M,\eta_M &\le10^4(eR^2+R^4q_R),\\
 a_M &\le10^6\sqrt E+5000e+100R^4q_R,\\
 \Delta=\max_i\big|\,|F_i|-A\,\big|
     &\le26000E+10^4(eR+R^3q_R),\\
 V_*=\max_i |F_i-A\tau_i^0|
     &\le10^5\sqrt E+2000eR+100R^3q_R+\Lambda .
\end{array}                                                       \tag{NC3}
\]
The first two lines use (AF10) and the transport bounds preceding
(AF16), \(R_*\le2R\), and \(L\le16R\).
For example the transport pressure cost is at most
\(2e(16\pi R+16R)\) for force and \(160eR^2\) for torque.
The \(Q_d\) term is at most \((R^2+4)q_R\).
The third and fifth lines use (BW3) with \(\nu\ge1/2\) and
\(\ell\le R\). The fitted direction changes by at most
\(\Lambda\) from its launch direction and \(|W(x_i)-W(0)|\le4eR\).

For the fourth line apply (BW2), whose full-line contribution
is at most \(26000E+100R^3q_R\), since \(R_g/4=R/800>d\).
For the weighted finite straight cut the remaining terms of
(AF14) are at most \(66e+100R^3q_R\), using
\(D/\sqrt{1+9\Lambda^2}>d\).
The transfer (AF15) adds no more than
\(5(300eR)+64eR+100R^3q_R\) by the source and length bounds,
where five handles the possible signed region.
Differences of \(W(x_i)\) from \(W(0)\) cost at most \(4eR\).
Thus the fourth line holds with the stated slack. This line
uses the quadratic-in-slope-excess rather than the vector
error in the subsequent regular-angle estimate.

At a reference circle \(R_*\in[R,2R]\), the hypothesis
\(\Lambda+B_R^{\mathrm{err}}\le10^{-10}\) gives
\(V_*\le A/100\) and \(a_M\le AR/100\).
The two rows of launch directions scaled by \(A\) have smallest
singular value \(A/\sqrt2\). Perturbing them by \(V_*\) in each
row yields a smallest singular value above \(A/2\). Similarly
\(\min_i |F_i^*|\ge A/2\).
The moment of each cut satisfies
\[
 |M_i^*|
 \le a_M+3\cdot10^{-6}AR+2RV_* .
\]
Here the first geometric term is the bound on the anchor's
signed distance to the line parallel to the launch ray
through \(p\). Hence (AF11) gives \(|v|\le R/8\).
Also \(\omega=(3\Delta+\delta_F)/A\le1/8\), by (NC3).
Use \(F_*\ge1/400\), \(|v|\le R/8\), \(\eta_{\mathrm{loc}}=0\)
in (AF16) to obtain
\[
 H_R\le400(a_M+4R\eta_F+\eta_M+\delta_M+R\delta_F/8)
                     +13R(3\Delta+\delta_F)/A
      \le10^{10} B_R^{\mathrm{err}} .
\]
In particular \(H_R\le1<R/32\).
The same numerical bounds give
\(\omega<1/300\). Each synchronized regular ray direction
is within \(2V_*/A+3\omega\le 3/100\) of its launch direction.
Every measured crossing therefore lies on the outgoing side
of its fitted line: its projection on the fitted direction
from \(v\) is at least
\(r\cos(10^{-3})-R/8-(3/100)(r+R/8)>R/12\).
Thus the cyclic outgoing label condition of (AF16) holds,
and its conclusion gives agreement outside the indicated
strips on the shifted annulus.

Lastly \(R^4q_R\le 5!(2\cdot10^{12})^5/R^6\) by
\(\exp(-x)\le 5!/x^5\). Under (NC2) it is at most \(h^2/10^{30}\).
Then
\(\sqrt E\le 15\Lambda/\sqrt R+\sqrt{eR^2}+\sqrt{R^4q_R}\)
and \(RE\le200\Lambda^2+\Lambda(eR^2+R^4q_R)\).
Using \(\Lambda\le\sqrt h/10^{11}\) and \(R\ge10^{17}/h\)
gives \(B_R^{\mathrm{err}}<4h/10^{15}\) and
\(\Lambda+B_R^{\mathrm{err}}<10^{-10}\).
This proves (NC1) at half-width at most \(h\) and verifies all its
scalar hypotheses.

## Parameter order and the actual central fit

Fix a microscopic observation radius \(M_0\) and target
absolute mismatch \(\epsilon_0>0\). Choose the target
annular half-width \(h\) so that
\(1460M_0^2\sqrt{(40/9)\cdot4h^2}<\epsilon_0/3\).
Choose \(\Lambda\) first so that the \(C\Lambda^2\)
term in (CB2) is below the allotted fraction of \(h\).
The geometry constants can be fixed uniformly for
\(\Lambda\le1/100\), so this choice is independent of
the return radii of the tests. Select the mesoscopic
tolerance, the model thresholds and the binary seed
parameters as above. With those fixed, select \(R\)
larger than the binary seed window condition, the
mesoscopic entry radius, and \(8M_0\). Enlarge \(R\)
so that all inverse-radius and Gaussian-tail errors
in (CB2) and (AG4) are sufficiently small. Only then
decrease \(e\) for all finite-window conditions and
the remaining \((e,\beta)\) terms.
This order does not require the binary or mesoscopic
test's return radius to grow at any prescribed rate.

Now apply (AG4), (AG7) and (AG6) at the exterior
vertex \(v\). Its physical coordinate is close enough
to the Gaussian center by the initial coarse estimate
on \(p\) and \(e|v-p|\le eR/8\). The broad score-level
repair patches follow from coarse phase density, as
in (AG7). At fixed \(R\) make \(e\) small enough to
absorb the quadratic repair and its explicit linear
energy error. The pinned \(Y_v\) comparison then has
small \(\sqrt{\mathcal J}\).
Use the off-center pose-relative lemma on
\(B_{M_0}(p)\subset B_R(v)\), obtaining actual
absolute mismatch at most \(\epsilon_0\) from a
translated microscopic tripod. Equation (AG12)
localizes the new fitted apex relative to the actual
tie \(p\) if the radius and score error are chosen
for its stated tail budget.

The microscopic tripod seed at a coarse actual
triple follows from the uniform effective mesoscopic
test, explicit binary window estimates, and the
Gaussian comparison. The input of a separately
enumerated three-label microscopic fit can be
replaced by this ordered construction with the explicit
mesoscopic area-fit choices above.
The remaining chart steps are the uniqueness and
orientation propagation on bounded physical regions,
exterior confinement and the R17 tolerances. The
construction supplies the previously separate
microscopic triple fitting input to those steps.
