# Localizing the entire three-label mixing set near a junction

Let \(e=\sqrt{2(1-r)}\) and \(F_i=T_r1_{A_i}\), with centered prices
\(\beta\) so that labels maximize \(F_i-\beta_i\). Put
\(G=\{\min_i F_i>1/3000\}\). For every balanced planar three-cell
Gaussian noise-stability maximizer, if \(0<e\le10^{-65}\), then

* **JL1.** There is exactly one adjusted triple tie \(p\) in \(B_5\).
  It has the reference orientation, with smallest singular value
  greater than \(1/(3e)\) for the two successive score contrasts.
  Moreover \(G\cap B_5\subset B_{10e}(p)\).
* **JL2.** In a centered simplex frame, linear regret satisfies
  \(L(A)\le10^8e\). No doubled-angle or derivative test is required.
* **JL3.** In every dimension at least two the balanced three-cell
  simplex uniquely maximizes Gaussian noise stability for
  \[
                          1-10^{-130}/2\le r<1 .
  \]
  The usual orthogonal, label and null-set symmetries are understood.

The first two statements are proved before applying the derivative
comparison. The main changes to [RJ1](THREE_CELL_ONE_REGULAR_JUNCTION.md)
are to test the fit on **each disputed disk**, recover a short
binary graph by comparison to a monotone slice, and feed the
resulting control of all three-label mixing points back into the
rounding estimate. Only one central region needs microscopic
analysis. All other regions are paid for by the same expected
tilt that they cost in the rounding.

We use the notation and estimates of
[MT1–MT2](THREE_CELL_NEAR_ONE_MULTISCALE_TILT.md), including the
linear gap for equilateral scores \(c_i\cdot x\) of side one.
It suffices to work on \(10^{-85}<e\le10^{-65}\) by
[UA3](THREE_CELL_UNIFORM_ARM_COMPARISON.md). For the simplex the
only adjusted triple is at zero, with the Jacobian in RJ1.
The farthest sector from \(x\) has distance at least
\(\sqrt3|x|/2\), so the Gaussian tail gives the stated inclusion
there too.

## A fit tested on winner disks

We give the constants since a global area error at the same
scale would be too expensive. Use coordinates \(x=x_0+\ell z\)
and the normalized ordered cut of
[MF1–MF8](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md) with
kernel length \(\delta=e/\ell\). In both rows assume \(|x_0|\le100\)
and \(x_0\in G\). Write \(m\) for the test radius in these
coordinates.
\[
\begin{array}{c|c|c|c|c}
 &\ell&\delta_0\ge\delta&\lambda&m\\\hline
 \text{separation}&2s,\quad 10^{21}e\le s\le1.5\cdot10^{-26}
       &5\cdot10^{-22}&3\cdot10^{-17}&.2\\
 \text{junction}&2\cdot10^{25}e&5\cdot10^{-26}&3\cdot10^{-21}&.02
\end{array}
\]
There is one regular Euclidean tripod such that **every** winner
at every point of \(B_{.95}\) is within \(m\) of its own sector.
Thus in physical units no two points of \(G\cap B_{100}\)
have separation in the first row. Indeed each has a winner of
each label within \(6e\), by the conditional Gaussian tail.
Each must be within \(2(.4s+6e)/\sqrt3\) of the same model apex,
which is impossible.

### Two circles

Use \(K=305\), \(w=t=20\delta_0\). As in MT1, relative repair
[FA1](THREE_CELL_WORST_RATIO_ARMS.md) and MF8 give ordinary
minimality error at most
\[
  (101\pi+67\cdot101)K^2\ell<\lambda .
\]
This only uses the flattening part of MF8. The changed mass is
at most \(1.01\pi K^2\ell^2\) times the central midpoint density,
and the cut unit is \(e\ell\) times that density. A constant fill
gives the unweighted cut bound \(4K\) needed for flattening as
in MF8. No prior label distance is used. Throughout, the MT1
local density and cut estimates hold with their original proofs:
\(e\le10^{-65}\) suffices for the price, radius and midpoint
bounds there. In particular every disputed winner has area at
least \(m^2/20\) of its label on its test disk.

Use the [sharp ternary smoothing](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md)
with variation \(P_v\). For \(2\le b\le301\)
\[
 \sqrt{2/\pi}\,P_v(B_b)\le J_\delta(f;B_{b+2t})+\lambda,\qquad
 \int_{B_b}d(f,v)\le(12/5)\delta J_\delta(f;B_b)\le10b\delta .
\]
Here \(d\) is half the one-hot \(\ell^1\) difference. The first
estimate uses the independent Gaussian factorization, the
second the kernel ratio and MF2. The actual tail needed in
both smoothing and gluing is
\(4\pi K^2\delta^{-1}\exp(-w^2/(2\delta^2))<\lambda\),
maximal at \(\delta_0\).

Apply MF4 with confidence threshold \(1-\gamma=.99\), using
the modified criterion
\[
 V(q)+\{2U(q)/\gamma+H(q)+W(q)/(4w)\}/\lambda .
\]
Here \(V,U\) are the tangential variation and integrated
mismatch on the circle, \(H,W\) the radial variation and
mismatch on the next shell of width \(2w\). On either interval
\([a,b]\) below, \(b/(b-a)<1.16\). The extra terms have
average below .045. Indeed their integrated numerator is at most
\[
 (200+.5)10(b+2w)\delta+2w\cdot 5(b+2w)
\]
by Fubini, MF2 and the preceding estimates. Each change of
confident label costs at least .98 in \(V\). For a selected
circle of criterion below five, MF5 gives radial step trace
error at most \(20w\lambda\) on the shell.

On \([40,300]\) the average is below 4.9 by MF2, giving at
most four jumps. Four jumps admit a filling of length at most
\(3.65q\). In the alternating case use the shorter total pair
of arcs. In the pattern \(ABAC\), let \(4z\) be the total
angle of the two \(A\)-arcs. Cutting off \(B,C\) costs at most
\(4q\cos z\) by concavity of sine. If \(z\le.43\), one may
instead cut off the two \(A\)-arcs and insert the separating
diagonal of MF4, at cost at most \(q(2+4\sin z)\).
Use the latter up to \(z=.424\) and the former above .424.
Zero, two or three jumps need at most three radii in length.

As in MF5, average the replacement radius over \([q,q+w]\).
The exterior error is at most \(2\mathbb E|Z|\cdot21\lambda\)
for a standard planar Gaussian \(Z\), and the continuation adds
at most \(8w\) in length. Thus
\(P_v(B_{q-2t})\le3.65q+100\lambda\).
On \([2,q-2t]\) the average criterion is therefore below 3.92,
giving at most three jumps. Call this new radius \(q\).

### Pinning and grazing exits

Use the chord or Fermat construction of MF6. For incidence
at least .01 the [integrated angular drift](THREE_CELL_NEAR_ONE_CLOCK_REBUDGET.md)
is at most \(6(1+w)w^2/.01<w\lambda\). For a constant or
a degenerate Fermat triangle use the radial continuation of
MF6, with a default label outside the disk on a halfspace
containing \(B_{.3}\).

The same default-label alternative works for a grazing exit.
For a chord of incidence below .01 the shorter arc has angle
below .041. For a tripod let \(y_1\) be the grazing endpoint,
\(v\) the apex, and \(y_2,y_3\) the other endpoints, ordered
as in the [grazing tripod construction](THREE_CELL_NEAR_ONE_TRANSVERSE_MESOSCOPIC_SEAM.md).
In units of \(q\) the distance to \(y_1\) from \(v\) is at
most .02, the next ray length at most .0001, and the third
has length between 1.6 and 1.77. Indeed
\(|v\cdot\tau_1|\le.01\) and \(1-|v|^2\le.0001\), so
\(|v\cdot\tau_3|\le\sqrt3/2+.005\) in the ray formula.
Thus the short arc between \(y_1,y_2\) has angle below .03,
and each chord from these points to \(y_3\) has length below
1.8. Each other arc has angle either below 2.25 or above
\(2\pi-2.25\), so one is long. All nondefault radial directions
then lie in an arc of width at most 2.25. Beyond \(q\ge2\)
their projection on its bisector exceeds .8. This proves the
claimed halfspace property also in the grazing cases.

The shell and tail bounds now give a pinned profile with gain
at most \(200\lambda\) for any interior replacement, by the
averaging in MF6. For the default halfspace or the two sides
of a chord, apply MF7 and [MQ3](THREE_CELL_NEAR_ONE_LOCAL_MESOSCOPIC_DEFECT.md)
on the test disks at the three witnesses within \(6\delta\)
of zero. Each wrong-label area on its tested halfspace is at
most \(m\sqrt{30800\cdot305\cdot200\lambda}\).
Even twice this is below \(m^2/20\), impossible for the absent
label. In the tripod case MQ2 bounds the mismatch on **any**
radius-\(m\) disk inside the trace circle by
\[
               m\sqrt{14\,000\,000\cdot610\cdot200\lambda}
                         <m^2/20 .
\]
The support radius here is about the apex. These estimates
scale exactly as in MF7. They give the asserted winner fit.

## Find one region before resolving its contents

Put \(a=10^{21}e,\ b=1.5\cdot10^{-26}\). Apply the rounding,
tilt and packing proof in MT1 with this new separation
interval. Write \(Y=P(B)-P_*+300D+D_1\) for the nonnegative
rounding cost there, \(y=\mathbb E Y\). For any maximal
\(a\)-separated set in \(G\cap B_{100}\), write \(W\) for
its sum of planar Gaussian densities. Then
\[
 y\le700e+400aW,\qquad
 W_{\rm bad}\le(4\cdot10^{37}+10^{15}/b)y
                     \le1.01\cdot10^{15}y/b .                 \tag{1}
\]
Here all centers except at most one survivor within
\(4\cdot10^{-10}\) of zero count as bad. For clarity, the first
bound charges the exceptional rounding term only on \(G\),
using the MT1 cut bound \(4ea\phi(x)\) per disk and the
tail \(91\exp(-5000)/e<e\). Start the doubling at separation
\(b\), justified by the first row. The MT1 deletion argument
with six radius-\(d/8\) witness disks at spacing \(d\) has
coefficient \(4\cdot49\cdot8401\cdot27\cdot3000^2<5\cdot10^{14}\)
per scale after factoring out \(y/d\). Indeed the expected
mismatch on the enclosing radius-\(3d\) disk is at most \(18ed\),
below half the area allowance \(d^2(1/1280-1/3000)\).
Sum the geometric series and apply the final survivor estimate
of MT1 at spacing \(10^{-9}\). This proves (1).

As \(W\le.16+W_{\rm bad}\), we have \(y<90a\) and
\(W_{\rm bad}<.061\). Choose an outcome with \(Y\le100a\).
In its frame \(L(A)\le840000a\) and
\(d(A,T)\le4\sqrt{L(A)}<10^{-8}\), using the label distance
bound of [WR](THREE_CELL_WORST_RATIO_EXCLUSION.md).
Every winner through radius 6.2 has depth less than .001.
A larger gap would cost at least
\(.0009\cdot10^{-10}\cdot10^{-14}/20\) by the MT1 radius
\(10^{-7}\) area test. Thus \(G\cap B_5\subset B_{.01}\)
using the least reference label and its witness within \(6e\).
The degree argument of MT2 on the .01 circle gives an adjusted
triple \(p\); all adjusted triples are in \(G\) by
\(|\beta|\le195N<100e\). Starting the separated set at \(p\)
and any other proposed central point at distance at least \(a\)
is impossible since both densities exceed .15. Hence
\[
                         G\cap B_5\subset B_a(p).             \tag{2}
\]
No restriction on the number, ranks or connections of the ties
inside this disk has been used.

## A shorter binary estimate

Use noise coordinates at \(p\), set \(R=10^{25},\ U=8\cdot10^{23}\).
The second row gives exactly the entrance geometry of RJ1:
in \(B_{1.9R}\) every winner is within \(.04R\) of its sector,
and the model center \(o\) is within \(.047R\) of \(p\).
In the annulus \(.35R\le |x-o|\le1.60R\) all ties are in
the three strips of half-width \(.04R\); the \(3U\)-ball
at each is binary, since the outgoing coordinate exceeds
\(.34R\), the spectator sector lies behind the apex and
\(.34R-3U>.04R\). These balls remain in the fit region.

### Opposite normal projections

Recenter within \(10^5\) of a strip tie in noise units.
In the binary \(2U\)-ball use [SL4–SL10](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md)
and [QS2–QS4](THREE_CELL_NEAR_ONE_QUADRATIC_BINARY_SUPPORT.md).
All physical centers have norm below one, the initial
[pair-gradient bound](THREE_CELL_NEAR_ONE_QUANTITATIVE_TRANSVERSALITY.md)
is \(g_0=9\cdot10^{-10}\), and SL1 holds. We claim for
any direction \(v\), with oriented normal \(N\) into the first
label and both points on the interface in \(B_{U/2}\),
\[
 \iint K(x,y)(v\cdot N(x))_+(-v\cdot N(y))_+\,dl_xdl_y
                \le B_0=1.2\cdot10^{-19}.                    \tag{3}
\]
Here \(K\) is the relative midpoint kernel of SL4.

Only the second derivative **at zero** is needed in SL6.
For \(z=y-x,\ t=|z|^2\), the log density derivatives before
Jacobians satisfy
\[
 U|\ell'|\le3t+.01(1+t),\qquad U^2|\ell''|\le9t+1 .
\]
Use the cutoff Lipschitz constant \(3/U\) and midpoint
derivative at most one, with \(eU\le8\cdot10^{-42}\).
The Jacobian product derivatives cost \(6/U,18/U^2\).
The original kernel is at most \(1.01\exp(.01|z|)G_1(z)\).
Consequently the absolute second derivative of the transformed
kernel is at most \(950G_2(z)/U^2\), where \(G_j\) has
deviation \(j\). Indeed the density ratio times the derivative
polynomial is at most
\[
 4.05 e^{-t/4}(9.1t^2+52t+68)<950 .
\]
Use the maxima of \(t^j e^{-t/4}\) separately. Differentiation
under the integral is justified by the original SL6 majorant.
By SL5, both orders cost \(950\cdot680/U\); the price second
derivative costs at most \(120|\beta|\). Take half this
bound, add \(1.5\cdot10^{47}e^3 U^2/g_0^2\) by SL9, and
divide by four as in SL8. This is below \(B_0\).
The QS2 limits on disjoint arcs and exhaustion give (3).

### A monotone slice supplies a large gradient

At any recentered zero the product of the positive and
negative projection integrals in \(B_{3.25}\) in each direction
is below \((.00005)^2\) by (3), since
\(K\ge\exp(-2\cdot3.25^2)/(4\pi)\). Take \(n\) along the
integrated normal (arbitrary if zero). The negative variation
along \(n\) is below .00005 and total transverse variation
below .0001. Use the square \([-2.25,2.25]^2\) in this frame.
Except for transverse parameters of length at most .00005
the vertical slices are nondecreasing binary steps, allowing
constants. This follows by slicing the negative variation.
The integral over pairs of vertical slices of their \(L^1\)
distance is at most \(4.5^2\cdot .0001\), by horizontal
slicing. Thus one nondecreasing slice extended across the
square has mismatch below .0005.

Extend it to a halfplane or constant in the plane. Its
mismatch under the conditional Gaussian at the zero is below
.051 by the four normal tails at 2.249 and the density bound
.17. Each incident score exceeds .49, so the step is
nonconstant and the standardized offset has modulus below .2.
Its contrast derivative in the normal direction is at least
\(2r\phi(.2)\) in noise units. The derivative error is at most
\(2\sqrt{.051}\) by Cauchy–Schwarz, since the derivative factor
\(r/\sqrt{1-e^2/4}\le1\). This proves the new lower bound
\(g=.3\) for the pair gradient.

### Continuation on short tracks

At two zeros at distance at most five use the two
\(gd^2/256\) projection bounds of SL10 for their normal
difference \(d\). The short arcs are within 5.02, where
\(K>1/(2\cdot10^6)\) by the midpoint ratio above .99, so \(d<.04\) by (3). A closer
comparison uses an interval of arclength **one** within
distance one from a zero. The mean normal has length at
least .99. Comparing the point to the normalized mean
in the direction of their difference gives
\[
        (gd^2/256)(.99d/2)/12\le B_0,\qquad d<.000015 .
\]
Indeed the projection on the interval integrates with its
sign to \(.99d/2\) or more in modulus and the kernel on
the measured product exceeds \(1/12\).

On successive full unit intervals of an injective track,
the kernel exceeds \(1/50\) on adjacent pairs since the
midpoint ratio exceeds .99. By QS3 and Jensen the sum of
cubes of mean differences is below
\(50\cdot12\pi B_0<2.4\cdot10^{-16}\). Normalization costs
a factor at most \(1/.99\) on distances. Thus through length
\(l\), the change of oriented normal is at most
\[
 .00003+\frac1{.99}\big((l+1)^2\,2.4\cdot10^{-16}\big)^{1/3}.
\]
Here the bound is for full intervals, with the following
correction for a final partial interval. When \(l\ge1\), use the consecutive full intervals
and append the interval \([l-1,l]\) if needed. Its product
with the preceding interval can overlap other products.
The extra difference alone costs at most
\((50\cdot12\pi B_0)^{1/3}/.99\), to be added to the
display above. For an initial piece shorter than one use
the first full interval, possible since a return that short
contradicts the .04 bound.

The resulting bound is below .008 through length 41000 and
below .000076 through length 14. Positive tangent projection
prevents a first return. The [SC1 crossing argument](THREE_CELL_NEAR_ONE_SHORT_COLLAR.md)
now gives a single binary graph in the square of half-width
400, as in RJ1. Here \(T=40100\), the seeds are within 800
of the center, and the graph slope on \([-T,T]\) is below
.009. Distinct tracks must stay more than 4.2 apart on the
measured pieces \(|s|\le.97T\) by positive normal crossing
through distance five. At a meeting the two initial normals
differ by at most .016, so the projected domains still overlap
through the second seed. The two strips of radius 2.1 would
otherwise be disjoint, each contributing at least
\(1.9T[.99\cdot2(\phi(0)-\phi(2))-.01]>1.27T\) to the
ordered cut, exceeding the binary fill bound \(2.52T\) together.
The strips stay inside the disk since
\(.02+\sqrt{.97^2+(.009+2.1/T)^2}<1\). The fill bound
uses FA1 and flattening exactly as in RJ1 with
\(40100\le T\le R\) and \(eT\le10^{-40}\).

## Transport, fit and a second use of rounding

We spell out the altered error bounds in the force argument
of RJ1. Keep \(H=128\). For the normal cut through a tie,
use the slope below .000077 on \([-13,13]\) from the short
estimate. In the mollified stress integral of RJ1 first
restrict to \(|Z|\le12\), so the entire tangent projection
is in this interval. The error in the force divided by the
local midpoint density, relative to the tangent halfplane,
is below .00161. Indeed the two endpoint discrepancies cost
at most
\[
 1.01\cdot2\cdot.000077\,\mathbb E[(2+|Z|^2)(1+|Z|)]<.00160 .
\]
The remaining terms cost below \(10^{-6}\): for example the
tail along the cut is bounded by
\(10H\mathbb E[(2+|Z|^2)\exp(|Z|/10)1_{\{|Z|>12\}}]\)
by the relative weight estimate of
[RF1–RF2](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md).
Use \(|Z|/10\le |Z|^2/20+1/20\); the weight, pressure
and halfplane end errors satisfy the same bounds as in RJ1.

Use the translated side paths of RJ1 and stop at the first
normal change .0043 or length \(.36R\) from a seed of launch
coordinate in \([.8R,1.2R]\). The same depth \(H/2\) holds
on both translates and the length-\(.0043H\) end corrections.
The normalized change of force is bounded by
\[
 10^6[2(eR+100(eR)^2)+100eR+R\exp(-256)]<2\cdot10^{-32}
\]
by RF1. The endpoint densities differ relatively by less than
\(10^{-38}\). Since \(.0043\sqrt{2/\pi}>.00323\), no stop
by normal change occurs. The launch-normal projection of
the initial tangent is at most \(.08/.36+.0043<.23\).
The projected graphs have slope below .26 in the launch
frame and below .0044 in their own initial frames.
The three-track argument of RJ1 applies without further
change: if a transverse section has more than one crossing
it has at least three, and in the binary disk of radius
\(T=.3R\) the separated strips each contribute above \(.9T\)
on \(|s|\le.8T\). The normal projection bound makes the
positive-crossing argument applicable back to the common
section. This contradicts the \(2.52T\) fill. Thus there
is a single graph over each indicated launch interval.

Use three nested applications of [AF5, AF17, AF23–AF24](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md).
The table gives launch-coordinate ranges divided by \(R\),
collar length \(L\) in the actual tangent frame, slope bound
on \([-2L,2L]\), and upper bound on the AF23 coefficient
for \(|s|\le3H\).
\[
\begin{array}{c|c|c|c}
 [.9,1.1]&.02R&.009&5\cdot10^{-26}\\
 [.97,1.03]&.005R&2\cdot10^{-14}&5\cdot10^{-37}\\
 [.99,1.01]&.002R&2\cdot10^{-25}&2\cdot10^{-47}
\end{array}
\]
The collars have binary depth at least \(.001R\) by the
preceding larger range and uniqueness. Extend by constants.
For each row the forcing errors are below \(10^{-60}\) by
AF5 and AF24. The coefficient is bounded by
\(\Lambda/(1+L-3H)+3\cdot10^{-60}/.39\) for the stated
slope \(\Lambda\). In the first row the initial track
estimate suffices. For each of the first two rows, with
coefficient \(A\), the slope on the short window is at most
\(46A(1+|s|/2)\) since it vanishes at zero. Thus RF2 costs
at most \(100\cdot230AH^3+10^{-40}\) by integrating the
height error, including the RF2 pressure and tail.
Transport between any two points in that row costs less
than \(2\cdot10^{-32}\) as above, since the intervening
track has length below \(.36R\). This gives normal changes
below \(10^{-14}\) and \(10^{-25}\) respectively, proving
the next slope bounds. In the last row the tangent strip
half-width is below \(10^{-40}\) by
\(46A(3H+(3H)^2/4)\).

Take the common circle centered at \(o\) of radius
\(\rho\in[R,1.001R]\) in RJ1. All three crossings have
launch coordinate in the last row. For clarity write \(X_i\)
relative to \(o\), \(\tau_i\) for the outgoing tangents and
\(A_0=\sqrt{2/\pi}W(o)>.1\) for the unnormalized weight.
With the same three length-400 arcs and depth 100 on
the complement, AF8–AF12 give
\[
 |F_i-A_0\tau_i|<10^{-37},\quad
 |M_i-JX_i\cdot F_i|<10^{-36},\quad
 |\textstyle\sum_i F_i|+|\textstyle\sum_i M_i|/R<2\cdot10^{-36}.
\]
Here \(J\) denotes quarter turn and \(F_i,M_i\) in this display
are fluxes, not label scores. Indeed the radial derivative
is above .9 as in RJ1, and AF12 uses
\(d=128,D=150,\nu=.8\), strip \(10^{-40}\),
\(\sup|\nabla W|\le e,\ |W(X_i)-W(o)|\le2eR\).
The summed source and boundary bounds of RJ1 use
\(10^4 eR+10^8 R\exp(-5000)\).
Consequently both the norm of the tangent sum and the
absolute sum of tangent moments divided by \(R\) are
below \(10^{-34}\). The unit-vector and interpolation
argument of RJ1 yields a tripod \(Y_0\) through those same
crossings with direction errors below \(10^{-32}\): first
regularize within \(10^{-33}\), then rotate to zero total
moment using derivative above \(2R\). Its vertex \(v\)
is within \(.56R\) of \(o\). In the shell of width 100 on
each side of the circle the mismatch length on each circle
is below \(10^{-28}\), since the intersections are within
120 of the matching crossing and the normal-coordinate
derivative is above .8 there. Hence the mixed integral
of [AG1](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md) satisfies
\(I\le(2\cdot10^{-26})^2+\pi\rho^2\exp(-5000)<10^{-50}\).

For the profile equal to the partition inside and \(Y_0\)
outside, put \(Q=2R\). The physical vertex has norm below
.02. The [WP2](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)
guard \((.03e+e^2Q)Q^2<10^{-13}\) holds. Thus the same
FA1, WP2 and [QJ6](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)
calculation as in RJ1 bounds the unweighted relative cut by
\(\sqrt{\mathcal J}\le420\cdot3000 eQ^{3/2}+\sqrt{32I}\).
By MQ2 the mismatch on **every** radius-five noise disk
inside the circle is at most
\[
   20000(420\cdot3000 eQ^2+\sqrt{32IQ})<1/2000 .             \tag{4}
\]
In particular this covers the disks about all points in (2).
The two-row test of RJ1 gives the claimed singular value
and a common orientation at every adjusted triple: per-label
score errors including prices are below \(10^{-4}\), contrast
gradient errors below .01 and the ties lie within .05 of
the same apex. The Gaussian transfer errors there are below
\(100e\) as in RJ1. The degree on the .01 circle has absolute
value one. The zeros are isolated and contained in its
interior, so the common orientation gives just one zero,
with the degree sign.

The same estimate applies at every point of (2) even without
a tie. The three model scores there exceed
\(1/3000-10^{-4}\). A sector at distance five would have
probability at most \(\exp(-25/2)\), so each point is within
\(10/\sqrt3\) of the model apex, hence within ten of the
actual tie in noise units. This proves JL1.

Now restart the covering in (1) at \(p\). It must be the
exceptional survivor by its density. Replace **only its**
covering disk for the integral on \(G\) by \(B_{10e}(p)\),
valid by JL1 since \(B_a(p)\subset B_5\). All other disks
keep their original radii. The law of the rounding and its
expectation \(y\) have not changed. Consequently
\[
 y\le700e+400(10e\cdot.16+aW_{\rm bad})
   \le1340e+400a(1.01\cdot10^{15}/b)y<1340e+.27y .
\]
Reading the last comparison non-strictly if \(y=0\) gives
\(y\le2000e\). Some outcome has \(Y\le3000e\); hence
\(L(A)\le8400\cdot3000e<10^8e\) in its frame. This proves JL2.
The second frame can differ from the first.

## Unrestricted interval

In the second frame \(L(A)\le10^{-57}\). For every winner in
\(B_{12}\) the radius-\(10^{-7}\) test with density above
\(8\cdot10^{-33}\) excludes depth .01. In particular at the
triple \(|p|<.02\). If its least reference label had depth
\(d\ge10^{-13}\), the test at radius \(d/10\) would give
\(L(A)\ge .9d\cdot.1(d/10)^2/20\), impossible.
Here first exclude \(d\ge10^{-7}\) by the same test at
radius \(10^{-8}\), then \(16000e<d/10<10^{-7}\).
Thus \(|p|<2\cdot10^{-13}\).

All continuation hypotheses of [UA2–UA3](THREE_CELL_UNIFORM_ARM_COMPARISON.md)
now hold. Indeed \(d(A,T)\le4\sqrt{10^{-57}}\),
\(\sqrt{d(A,T)}+e<1.5\cdot10^{-12}\), and the clipped
translation estimate uses only this bound and \(e>10^{-115}\)
for its tail. Thus \(\operatorname{osc}\beta<10^{-6}\sqrt{1-r^2}\).
The pure radius-1.01 seeds and the binary tubes through
radius 12 follow from the .01 test. The same rolling and
remote repair exclude any other genuine junction. The three
regular germs continue as proper arms with only extra binary
components. At a rightmost failure in the added interval,
[AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and UA3
give a nonsimplex maximizer with \(S'_r(A)\le S'_r(T)\).
[Heilman and Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces the maximizing partition to the plane. UA1 contradicts
the derivative inequality, proving JL3.

The [scalar checker](check_three_cell_junction_localization.py)
uses Python with python-flint and assertions. It checks numerical
margins in the proof. The geometric and variational arguments
are analytic inputs. The intermediate correlation interval
remains open.
