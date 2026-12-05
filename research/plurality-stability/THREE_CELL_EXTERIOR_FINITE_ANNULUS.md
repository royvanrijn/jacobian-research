# Finite-annulus exterior propagation

Let \(A\) be an actual balanced planar three-cell Gaussian noise-stability
maximizer at \(22/25\le r<1\), and set \(h=\sqrt{1-r^2}\). Align the
centered reference tripod \(T\), and in each reference interface tube
use its outward and normal coordinates \((s,t)\). The tube of aperture
\(\alpha\) is \(\{s>0,\ |t|\le\alpha s\}\). A tube is binary if it
contains only the two labels incident to its ray. Two criteria below
propagate phase confinement and purity. The graph continuation then
uses the oriented normals on a finite annulus.

## First longitudinal occurrence in a confined exterior

Suppose \(A=T\) outside the three tubes on \(|x|\ge R/2\), with
\(\alpha\le1/10\). Suppose the tubes are binary on
\(R/2\le |x|\le R\). If
\[
                        R\ \ge\ \frac{2h}{3(1-r)},               \tag{SX0}
\]
the tubes are binary for every \(|x|\ge R/2\).

Use centered winner prices. The quota-endpoint pressure bound (PE2)
and the simplex angular bound (PE6) in
[the outward-limit result](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#price-bounds-from-the-quota-endpoints)
give
\[
 \beta_k\ge-\frac{\arccos r}{2\pi}+\frac{1-r}{6},
 \qquad T_r1_{A_k}(x)\ge\theta_*:=\frac{41}{150}
\]
at every winning point of label \(k\). The first lower bound increases
with \(r\) on this range. At \(22/25\) use
\(\arccos(22/25)<4\pi/25\), which follows by the fourth-order
upper Taylor bound for cosine at \(4\cdot3.14/25\).
The second bound uses \(\sum_i(T_r1_{A_i}-\beta_i)=1\).

If the foreign label \(k\) occurred in the tube beyond \(R\), take
a limit \(x\) of its strict winning points there whose \(s\)-coordinate
decreases to the infimum \(s_0\). The tube condition bounds their
normal coordinates, so a finite limit exists. Necessarily
\(s_0\ge R/\sqrt{1+\alpha^2}\). All exterior \(k\)-sources in that
tube have longitudinal coordinate at least \(s_0\), by binary purity on
the launch annulus and the choice of \(s_0\). Every other \(k\)-source has
longitudinal coordinate at most \(R/2\). For the noncompact part this
uses the obtuse angular separation of the other tubes and the
reference \(k\)-sector from the positive longitudinal direction.
Statements about source sets are up to null sets. The closed winner rule
holds at \(x\) by continuity. The one-dimensional conditional Gaussian
marginal now gives the contradiction
\[
 T_r1_{A_k}(x)
 \le\overline\Phi((1-r)s_0/h)+\overline\Phi((rs_0-R/2)/h)
 < .254+.019<\theta_* .
\]
The two arguments are at least \(.663\) and \(2.086\), respectively.
Indeed \(\sqrt{1+\alpha^2}\le201/200\), and the second bound is
weakest at \(r=22/25\). Both tail bounds follow from the rational
upper enclosure
\[
 \overline\Phi(x)\le\frac12-\frac{997}{2500}
       \sum_{j=0}^{13}\frac{(-1)^j x^{2j+1}}{2^j j!(2j+1)}
\]
at the stated arguments. This uses the order-13 lower Taylor
polynomial for \(e^{-t^2/2}\) and \(\phi(0)>997/2500\).
The same reasoning applies to each tube.

## Outward confinement from a narrower finite annulus

A separate criterion also starts without the exterior cone confinement
hypothesis. Take angular apertures \(0\le\omega_0<\omega\le\arctan(1/10)\).
Suppose \(A\) agrees with \(T\) away from the narrower tubes of angular
aperture \(\omega_0\) on the annulus \(R_0\le |x|\le R\), and
that those narrower tubes are binary there. Suppose
\[
 b=\frac{2h}{3(1-r)},\qquad
 R_0\ge\max\left\{\frac{b}{\sin(\omega-\omega_0)},\frac{4h}{1-r}\right\},
 \qquad R\ge \frac{R_0+3h}{r}.                                  \tag{SX4}
\]
Then \(A\) agrees with \(T\) away from tubes of angular aperture
\(\omega\) for all \(|x|\ge R_0\), and those tubes are binary.

In fact let \(K_i(b)\) be the intersection of the two inward unit-normal
halfspaces \(\{n\cdot x\ge b\}\) obtained by enlarging the \(i\)-sector by
angle \(\omega\) at each boundary. By the seed assumption all \(i\)-points
on the annulus lie in \(K_i(b)\), since the normal projection on each
of its two tilted inward normals is at least
\(R_0\sin(\omega-\omega_0)\). Suppose that there is a positive-measure
violation of this containment past \(R\). Take a limit \(x\) of strict
\(i\)-winners outside \(K_i(b)\) at the infimum radius \(s\ge R\) of
the violation. Some defining normal has \(n\cdot x\le b\). Each
\(i\)-source has either \(|y|\le R_0\), \(n\cdot y\ge b\), or
\(|y|\ge s\), up to a null set. The first two source probabilities, for
\(Y=rx+hZ\), are at most \(\overline\Phi(3)\) and
\(\overline\Phi((1-r)b/h)=\overline\Phi(2/3)\).

For the last event, resolve \(Z\) into the radial and tangential
coordinates \(Z_1,Z_2\). On \(|Z_2|\le s/h\) the event \(|Y|\ge s\)
implies either \(Z_1\le-rs/h\) or
\(Z_1\ge (1-r)s/h-(h/s)Z_2^2\), by
\(\sqrt{1-u^2}\ge1-u^2\). The unconditional probability is at most
\[
 \overline\Phi((1-r)s/h)+\phi(0)h/s
                         +\overline\Phi(rs/h)+2\overline\Phi(s/h).
\]
Here \(s/h\ge100/3\), \((1-r)s/h\ge4\), and \(rs/h\ge4\).
The three tails together are at most \(4\overline\Phi(4)<.001\) by
Mills' bound. Use also \(\phi(0)h/s<.012\),
\(\overline\Phi(3)<.002\) by Mills' bound, and
\(\overline\Phi(2/3)<.253\) by the Taylor enclosure above. The
sum is less than \(.268<\theta_*\), contradicting that \(i\) wins
at \(x\). The resulting containment in the three \(K_i(b)\)
proves both assertions about the exterior geometry. For example,
\(\omega=\arctan(1/17)\), \(\omega_0=\arctan(1/34)\) permit
\(R_0=23h/(1-r)\) and \(R=(R_0+3h)/r\).
This wider-aperture propagation uses a longer launch than (SX0),
which is useful when conical confinement is already available.

## Exterior graph from signed surface currents

Assume in this part that the tubes of aperture \(\alpha=1/17\) are
binary and that \(A=T\) off them for \(|x|\ge R/2\), with \(R\)
satisfying (SX0). Let \(\lambda=1/4\). On each tag require
\[
 |N_e\cdot u_e|\le\lambda N_e\cdot n_e
                 \qquad(2R\le |x|\le16R),                     \tag{SX5}
\]
where \(u_e\) is the outward reference ray, \(n_e\) points to the
reference upper label, and \(N_e\) is the actual normal into that
label. Then each exterior tail for \(s\ge2R\) is a unique binary
graph with Lipschitz constant at most \(\lambda\). Its pair-score
gradient is strictly transverse for \(s\ge16R\). The shorter launch
below uses \(R\le |x|\le6R\) and gives a graph from \(s=R\) with
strict transversality past \(s=6R\).

### An arclength estimate from single-tag stability

For any tag \(e\), any \(z\in\mathbb R^2\) and \(c>0\), its
Euclidean arclength in a noise ball satisfies
\[
 \mathcal H^1(\Sigma_e\cap B_{ch}(z))
  \le \sqrt{2\pi}\,h
       \exp\left(2rc^2+\frac{1-r}{2(1+r)}(|z|+ch)^2\right).
                                                               \tag{SX1}
\]
Indeed set \(w(x)=\exp[r|x|^2/(2(1+r))]\), and use
\[
 M_r(x,y)=h^{-2}w(x)w(y)e^{-r|x-y|^2/(2h^2)}.
\]
Apply the nonnegative first extra-coordinate form [(G1)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md) on the
given pair alone, with test speed
\(1_{B_{ch}(z)}(x)/(w(x)\phi_2(x))\).
The weighted quadratic kernel pairing is bounded below by
\(2r h^{-2}e^{-2rc^2}\ell^2\), where \(\ell\) is the desired
arclength and the two is \(d_e\cdot d_e\).
The local term is bounded above by
\[
  \frac{2r\phi(0)}{h}\,2\pi
     \exp\left(\frac{1-r}{2(1+r)}(|z|+ch)^2\right)\ell .
\]
This uses \(a_e\le2r\phi(0)/h\) by the directional Gaussian
derivative bound for a contrast bounded by one. The compact test
is in the form domain since it is bounded with compact support.
Dividing proves (SX1).

### Positive and adverse conditional surface currents

Fix a tube with directions \(u,n\), and let
\(v=(\lambda n\pm u)/\sqrt{1+\lambda^2}\).
At an observation \(x=su+tn\) inside the tube with \(|x|\ge16R\),
write \(S=s/h\). Then
\[
 s\ge15.9R,\qquad S\ge 88,\qquad h/s\le(1-r)/10.6.
\]
On each line parallel to \(v\) whose transverse projection
is within \(h\) of the projection of \(rx\), start at the point
nearest \(rx\), and take both displacements of length
\[
 L=\frac{\sqrt{1+\lambda^2}}{\lambda-\alpha}
                         (2\alpha r s+(2+\alpha)h).
\]
The condition \(L(\lambda-\alpha)/\sqrt{1+\lambda^2}
=2\alpha rs+(2+\alpha)h\) makes the two endpoints lie
on opposite strict sides of the tube. For example, at the
upward endpoint the initial deficit in normal distance costs
at most \(2\alpha rs+(1+\alpha)h\), and change of the
longitudinal tube width costs at most
\(\alpha L/\sqrt{1+\lambda^2}\).
The distance of the segment from \(rx\) is at most \(L+h\).
The coefficient of \(rs\) in \(L+h\) is below \(.635\), and
that of \(h\) is below \(12.2\). Thus
\[
 L+h\le [.635r+(12.2/10.6)(1-r)]s<.70s .
\]
Along these segments the longitudinal coordinate is at least
\(.18s>R/2\), and the absolute normal coordinate is at most
\(\alpha rs+h+\lambda L<.25s\). Their angles from \(u\)
are below \(\pi/3\), so they avoid the two other tubes and the
reference spectator sector. The endpoints have the two
opposite pure labels. Coarea in the transverse projection of
these lines therefore gives
\[
 U_+(x)=\int_{\Sigma_e}M_r(x,y)(v\cdot N_e(y))_+\,d\nu_e(y)
                    \ \ge\ \frac{e^{-.245 S^2}}{\pi h}.
                                                               \tag{SX2}
\]
Here \(M_r(x,y)d\nu_e(y)\) is exactly the conditional
Euclidean Gaussian density times arclength. The integral is
bounded below by one upward crossing for almost every
transverse projection in an interval of length \(2h\).
As usual the orientation sign in (SX2) is the jump from
the lower to the upper label along the line.

Every point on a different tag lies at distance at least
\(.75s\) from \(rx\). Outside \(B_{R/2}\) this follows
from the obtuse separation of the reference tubes, and
inside the core from \(r|x|-R/2>.75s\).
The own-tag points in \(B_{2R}\) also have distance at least
\(.75s\), since \(r|x|-2R\ge(.88-2/15.9)s>.75s\).

For a quantitative tail bound on any single tag, tile the
plane by squares of side \(h\). Put \(D=.75S\) and use shells
\(h(D+j)\le |y-rx|<h(D+j+1)\), \(j\ge0\).
At most \(4(D+j+3)^2\) squares meet the shell. Indeed their
disjoint interiors fit in the ball of radius \(h(D+j+3)\)
about \(rx\). Each such square lies in \(B_h(z)\) for its
center \(z\), with
\[
  |z|+h\le h(1.76S+j+3)\le2.4h(D+j)
\]
because \(|rx|/h\le1.01S\) and \(S\ge88\).
Use \(c=1\) in (SX1), and use
\((1-r)h^2/(2(1+r))=(1-r)^2/2\le .0072\).
The conditional Gaussian density in the shell is at most
\((2\pi h^2)^{-1}e^{-(D+j)^2/2}\). The far conditional
surface mass of this tag is consequently at most
\[
 \frac{4e^2}{\sqrt{2\pi}h}\sum_{j\ge0}
       (D+j+3)^2 e^{-.4585(D+j)^2}
       \ \le\ \frac{100S^2}{h}e^{-.257 S^2}.                 \tag{SX3}
\]
For the last inequality, \(D\ge66\), so
\((D+j+3)^2\le2D^2(1+j)^2\).
Also \(e^{-.4585((D+j)^2-D^2)}\le4^{-j}\),
and \(\sum_{j\ge0}(1+j)^2 4^{-j}<3\).
Finally \(.4585(.75)^2>.257\) and the remaining constant
multiplying \(S^2/h\) is below \(100\).

### The orientation sign and the splice

Let \(q=v\cdot N\) on the tagged surface space. Translation
gives \(Q^{(1)}(q)=0\), and the first extra-coordinate
form is nonnegative. Flip the sign of \(q\) on the negative
part \(D_q\) of tag \(e\) beyond \(B_{16R}\).
The local form term is unchanged. The annular orientation
hypothesis ensures all unflipped negative own-tag points
are in \(B_{2R}\). As in [(EG1)](THREE_CELL_EXTERIOR_BINARY_GRAPH_PROPAGATION.md#stability-sign-test-eg1), at each exterior own-tag
point \(x\) the retained interaction whose sign changes is
bounded below by \(2U_+(x)-2U_{\rm core}(x)-U_{\rm other}(x)\).
Each of the latter three tag integrals is bounded by (SX3).
Thus the adverse part is at most \(400S^2h^{-1}e^{-.257S^2}\).
Its ratio to twice (SX2) is at most
\(200\pi S^2 e^{-.012S^2}<1\) for \(S\ge88\).
For instance this function decreases on that range, and
the endpoint follows using \(e^{.012\cdot88^2}\ge(92)^5/120\)
and \(\pi<22/7\).
The translation form and sign-change identity apply in the
\(L^2(a\,d\nu)\) form domain by (G1)–(G3), or by bounded
truncation there as in (EG1).
Hence \(D_q\) is null for both directions \(v\).
Regularity and continuity extend both inequalities to
the regular tagged arcs, giving the desired normal cone.

For \(s\ge2R\), extend the two indicators past the lateral sides
of the tube by their corresponding pure labels. There is no jump
across a lateral side except a genuine interface with its original
orientation. The directional distributional derivatives of the
extended upper indicator in both \(v_+\) and \(v_-\) are nonnegative.
Vertical slicing gives an upper halfline for almost every \(s\).
Monotonicity in the two directions then gives
\(|g(s_2)-g(s_1)|\le\lambda |s_2-s_1|\) for the corresponding
boundary heights, which defines the unique continuous graph.
For \(s\ge16R\), the same signed current bound gives strict
positivity of both directional derivatives of the upper-minus-lower
conditional score, by differentiation under the conditional kernel.
Thus this part of the graph is analytic by the implicit function
theorem. The graph through the matching annulus is sufficient to
identify any supplied matching tagged arms there.

## Shorter annulus when alignment begins at \(R\)

If the oriented normal cone is supplied on \(R\le |x|\le6R\),
then the conclusion holds for the entire exterior beyond \(R\)
with the same other hypotheses. Apply the sign flip beyond
\(B_{6R}\), and use a coarea window of transverse half-width
\(h/5\) in (SX2). With the same line directions, replace the
half-length \(L\) by
\[
 L=\frac{\sqrt{1+\lambda^2}}{\lambda-\alpha}
              (2\alpha r s+(2+\alpha)h/5).
\]
Now \(s\ge5.98R\), \(S\ge33\), and
\[
 L+h/5\le\bigl(.635r+[2.44/(5.98(2/3))](1-r)\bigr)s
          \le .635s .
\]
The segments stay in the binary neighborhood as before:
their longitudinal coordinate exceeds \(.245s>R/2\),
and their absolute normal coordinate is below \(.23s\).
Therefore the positive current is at least
\((5\pi h)^{-1}e^{-.2016125S^2}\).

The adverse own tag has \(|y|\le R\) and thus distance
at least \((.88-1/5.98)s>.71s\). The other tags are
even farther. Repeat the shell bound with \(D=.71S\).
The relevant square centers now have
\[
       |z|+h\le h(1.72S+j+3)\le2.56h(D+j),
\]
using \(S\ge33\). The shell exponent is bounded above by
\(-.4528(D+j)^2\), and the previous summation still applies
since \(D>23\). Thus the per-tag far bound is
\(100S^2h^{-1}e^{-.228S^2}\).
The total adverse part divided by twice the positive
part is bounded by
\[
              1000\pi S^2 e^{-.026S^2}<1\qquad(S\ge33).
\]
The function decreases on this range. At its left endpoint
one can use \(e^{.026\cdot33^2}>28^{12}/12!\) and
\(\pi<22/7\) to check the strict inequality.
This gives the same uniqueness and slope bound on each
tail, now through all \(s\ge R\). For the smallest allowed
\(R\), the normal-input annulus ends at radius
\(6R=4\sqrt{(1+r)/(1-r)}\), approximately \(17.44\) at
\(r=.9\) and \(24.98\) at \(r=.95\).

## Explicit radial overlap

Use the shorter normal-input annulus and \(R\) as in (SX0). Its
uniquely tagged graphs continue from \(s=R\) and are analytic for
\(s>6R\). A bounded chart through radius \(7R\) overlaps the
analytic part on \(6R<s<(13/2)R\), since the aperture is \(1/17\).
On this overlap and beyond, changing from longitudinal to radial
coordinates about an apex \(p\) with \(|p|\le1/100\) preserves the
required angular bounds. Indeed \(R\ge(2/3)\sqrt{(1+r)/(1-r)}>2\),
and for \(s\ge6R\) the angle is at most
\[
 \arctan\frac{s/17+1/100}{s-1/100}<3/50.
\]
The tangent makes angle at most \(\arctan(1/4)\) with the reference
ray. Its radial projection is positive, and the angular radial
slope is at most
\[
 \frac{1/4+\tan(3/50)}{1-\tan(3/50)/4}<8/25 .
\]
Thus these graphs can splice into the radial-angle and slope
allowances of
[the extra-interface comparison](THREE_CELL_RIGHT_CONTACT_EXTRA_INTERFACES.md).
If using (SX4) to obtain the exterior inputs from scratch, choose
the \(R\) of (SX4) as the radius for the normal-input annulus.
If conical confinement is already known, (SX0) allows the much
shorter launch. Neither criterion derives the finite annular
alignment or the core entry for an arbitrary right contact.

## A local translated-halfplane test for annular entry

Take an actual balanced three-cell maximizing partition at
\(r\ge22/25\). At an observation \(x\), suppose some binary
halfplane partition \(P\) using labels \(i,j\) has conditional
disagreement with \(A\) at most \(1/50\) under \(N(rx,h^2I)\).
Suppose the normal \(n'\) of that halfplane into its upper label
\(j\) makes angle at most \(.06\) with the reference ray normal
\(n\). The intercept and normal of \(P\) may vary with \(x\).
Then the spectator \(k\) cannot be a winner at \(x\).
At an actual \(i/j\) tie at \(x\), the normal satisfies
\(|N\cdot u|\le \frac14 N\cdot n\). In fact both directional
derivatives of \(U_j-U_i\) in the directions
\(v_\pm=(n/4\pm u)/\sqrt{1+1/16}\) are greater than
\[ .008r/h. \tag{SX6} \]

For the first claim \(U_k(x)\le 1/50\), whereas the price bound
used in (SX0) implies \(U_k>1/4\) on the closed winning set of
\(k\). Likewise \(\beta_i>-1/12\) for all three centered prices,
so the price oscillation is at most \(1/4\).
The conditional contrast for \(P\) is \(2\Phi(z)-1\), where
\(z\) is its conditional mean depth in normal standard-deviation
units. The contrast changes by at most twice the conditional
disagreement when \(P\) is replaced by \(A\). Thus at the
actual pair tie
\[
 |2\Phi(z)-1|\le1/4+2/50=.29.
\]
It follows that \(|z|<.4\), since
\(2\Phi(.4)-1\ge .8\phi(.4)>.29\).

Let \(Y=rx+hZ\) and \(D=\{A(Y)\ne P(Y)\}\), with \(Z\)
standard planar Gaussian. Hold this \(P\) fixed when
differentiating its smoothed score at the observation.
For either \(v=v_\pm\), the directional Gaussian derivative
formula gives
\[
 \partial_v(U_j-U_i)(x)
 \ge \frac{2r}{h}
         \left[\phi(z)\,v\cdot n'
                       -\mathbb E(|v\cdot Z|1_D)\right].
\]
The bound \(\angle(n',n)\le .06\) implies
\[
 v\cdot n'
 \ge \frac{\cos(.06)/4-\sin(.06)}{\sqrt{1+1/16}}
 >.1838.
\]
For \(G=v\cdot Z\) standard Gaussian, thresholding \(|G|\)
at two gives
\[
 \mathbb E(|G|1_D)\le2\,\Pr(D)+\mathbb E[(|G|-2)_+]
       \le .04+2\phi(2)-4\bar\Phi(2)
       \le .04+.4\phi(2)<.062 .
\]
This uses the lower Mills bound \(\bar\Phi(2)\ge.4\phi(2)\).
Since \(\phi(.4)>.36\), the stated derivative margin follows.
Both derivatives together give the normal cone by the
stationary score equation. For example, it suffices to fit
\(P\) on \(B_{(7/2)h}(rx)\) with Euclidean mismatch area at
most \(h^2/10\). The conditional error on that ball is at
most \(1/(20\pi)\), and outside it at most \(e^{-49/8}\),
whose sum is less than \(1/50\).
