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

### Parameter order and the actual central fit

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
