# Curvature and chords exclude closed binary Gaussian interfaces

Let \(A\) be an actual ordinary balanced planar Gaussian noise
stability maximizer at \(0<r<1\). Put \(\sigma^2=1-r^2\) and
\(\beta=(1-r)/(2(1+r))\). Let \(\Gamma\subset B_R\) be a compact
collection of regular interface pieces, either of one pair tag
or of the two tags incident to one label. Endpoints of the pieces
are allowed. Define
\[
 a(x)=|\nabla(T_r(1_i-1_j))(x)| \quad\text{on tag }ij,\qquad
 d\omega(x)=a(x)^{-1}\exp\left[\frac{r|x|^2}{1+r}\right]d\nu(x),
\]
where \(d\nu=\phi_2\,d\mathcal H^1\). For nonzero surface mass write
\(V_\omega=\int|x-\bar x|^2\,d\omega(x)/\omega(\Gamma)\).
Let \(\mathcal K\) be the total absolute curvature on the regular
pieces, without vertex angles. Then:
\[
 \begin{array}{ll}
 \text{One tag:}&
 \displaystyle \mathcal K\le4\pi r\phi(1)\,
             \exp\left(\beta R^2+rV_\omega/\sigma^2\right),\\[5pt]
 \text{Two tags incident to one label:}&
 \displaystyle \mathcal K\le\frac{16\pi r\phi(1)}3\,
             \exp\left(\beta R^2+\frac{4rV_\omega}{3\sigma^2}\right).
 \end{array}                                                    \tag{KC1}
\]
The two-tag estimate also holds for a single tag. The variance
can be bounded by the squared radius of any enclosing disk,
or by \(D^2/3\), where \(D\) is the Euclidean diameter of
\(\Gamma\).

## Exact stability bound and curvature lower bound

The pair score contrast has operator Hessian bound
\[
 H=4r^2\phi(1)/\sigma^2.
\]
For a unit direction \(v\), differentiating the conditional
Gaussian twice pairs the contrast, which takes values in
\([-1,1]\), with \(r^2((Z\cdot v)^2-1)/\sigma^2\). The
Gaussian expectation of the absolute second factor without the
scale is \(4\phi(1)\). A regular arc is a level set of its
price-adjusted pair score \(g\). If its unit tangent is
\(\tau\), differentiating \(g(x(s))=0\) twice gives
\[
                a(x)|\kappa_{\rm geom}(x)|
                     =|\tau^{\mathsf T}D^2g(x)\tau|\le H .
\]
Since \(d\omega=(2\pi)^{-1}a^{-1}e^{-\beta|x|^2}\,d\mathcal H^1\),
this yields
\[
             \omega(\Gamma)\ge e^{-\beta R^2}\mathcal K/(2\pi H).
                                                               \tag{KC2}
\]

Apply the extra-coordinate stability inequality to the speed
\(a^{-1}\exp(r|x|^2/[2(1+r)])1_\Gamma\). For one tag use a fixed
orientation. For two tags orient both towards their common
label. Their incidence vectors have squared length two and
mutual dot product one. Truncate the reciprocal gradients and
approximate on compact regular arc subpieces before passing to
the limit. The conjugated reciprocal measure is finite on
compact sets by (G20), and the conjugated kernel is bounded.
The exact Gaussian factorization yields
\[
 \omega(\Gamma)\ge
 \frac r{\sigma^2}\iint_{\Gamma^2}
       c(x,y)e^{-r|x-y|^2/(2\sigma^2)}\,d\omega(x)d\omega(y),
 \qquad  c(x,y)=\langle d_{\mathrm{tag}(x)},d_{\mathrm{tag}(y)}\rangle .
\]
For independent \(X,Y\) with the normalized \(\omega\) law,
\(\mathbb E|X-Y|^2=2V_\omega\). For one tag \(c=2\), and
Jensen lower bounds the expected kernel by \(2e^{-rV_\omega/\sigma^2}\).
For two tags, \(\mathbb E c=1+p^2+(1-p)^2\ge3/2\), where
\(p\) is one tag's mass fraction. Also
\(\mathbb E[c|X-Y|^2]\le4V_\omega\). Jensen with the positive
density proportional to \(c\) gives the lower bound
\((3/2)e^{-4rV_\omega/(3\sigma^2)}\). These estimates and (KC2)
prove (KC1).
[Extra-coordinate stability and compact reciprocal bound](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

The variance bound by an enclosing disk is immediate from the
optimality of the mean as a quadratic center. For the diameter
bound, a smallest enclosing disk is supported either by a
diameter pair or by three points whose convex hull contains the
disk center. In the latter case one consecutive central angle
is at least \(120^\circ\), so its chord has length at least
\(\sqrt3\) times the radius. Thus the disk radius is at most
\(D/\sqrt3\), giving the bound for every probability distribution
on the support.

## Binary loops and a single-label core

A regular closed binary interface has total absolute curvature
at least \(2\pi\), by the planar turning theorem. It is
therefore impossible in either of the following situations:

- \(0<r<1\) and the entire loop lies in the centered disk
  \(B_{(17/20)\sigma}\).
- \(.892\le r<1\) and the entire loop lies in \(B_3\) and has
  diameter at most \(5\sigma/4\).

For the first situation the exponent in the first line of (KC1)
is at most \((17/20)^2(1+r^2)/2\le289/400\). For the second,
the exponent is at most \(25r/48+9\beta\), decreasing for
\(r\ge.892\), and already below \(289/400\) at \(r=.892\).
Since \(e^{-289/400}>2\phi(1)\), both contradict
\(\mathcal K\ge2\pi\). This excludes a binary loop even when
its interior is thick in its own scale, and does not require
a long projected strip, prescribed prices or a contact slope.

In particular, suppose one label fills a positive-radius
centered core, a different label fills an enclosing open
annulus with inner radius at most \((17/20)\sigma\), and
the third label is absent almost everywhere inside that
annulus's outer radius. The core and annulus force at least
one genuine interface in the enclosed disk. Every such
interface is of the same pair tag, lies inside the inner
boundary of that annulus and has no genuine triple endpoints.
The analytic regularity and compactness of the interface
make each such component a closed regular curve. It is
excluded by the first condition. These radial purity
assumptions are only on the indicated local disk and annulus.
All other labels and shapes beyond it are unrestricted.

## Mixed-tag boundaries and corner openings

Suppose a label has a bounded component whose boundary is
a \(C^1\) simple closed curve, piecewise \(C^2\) along actual
interfaces. Its two possible adjoining tags have the common
label. Hence the second line of (KC1) excludes this boundary
inside \(B_{.57\sigma}\) for every \(0<r<1\). Indeed the
exponent is at most
\[
 (.57)^2[(1-r)^2/2+4r/3]\le .4332 ,
\]
and \(e^{-.4332}>(8/3)\phi(1)\).

More generally let a bounded component have a piecewise smooth
Jordan boundary with \(m\) corners of interior openings
\(\theta_1,\ldots,\theta_m\). Assume each one-sided tangent
exists and the turning formula applies, as it does for
the nondegenerate piecewise analytic boundaries in question.
Then
\[
 \mathcal K \ \ge\ 2\pi-\sum_{\ell=1}^m(\pi-\theta_\ell).
\]
In particular a two-junction lens has
\(\mathcal K\ge\theta_1+\theta_2\). The second line of (KC1)
therefore excludes any such lens on \([.892,.944]\) with its
boundary in \(B_1\), diameter at most \(\sigma/3\), and
\(\theta_1+\theta_2\ge4\pi/3\). The exponent is at most
\(\beta+4r/81\), and
\(e^{-(27/946+4(118/125)/81)}>4(118/125)\phi(1)\).
This is a restriction on the actual opening angles, since
there is no prescribed Plateau angle at a Gaussian-score
junction.

## Binary loops at arbitrary length inside a fixed physical disk

In fact at every positive correlation there is no regular closed
binary interface contained in the fixed disk \(B_{\sqrt2}\).
More generally the disk radius can be
\[
           R_*(r)=\left[-\frac{1+r}{1-r}\log r\right]^{1/2}.
                                                               \tag{KC6}
\]
This need not be a noise-scale disk.

Let \(L\) be the length of a putative loop \(X(s)\), parametrized
periodically by arclength modulo \(L\). For any tangent shift \(h\),
periodic Fourier expansion gives
\[
 \frac1L\int_0^L|X(s+h)-X(s)|^2\,ds
      \le \frac{L^2}{\pi^2}\sin^2(\pi h/L).
\]
In each \(n\)th Fourier term use
\(|\sin(nz)|\le |n|\,|\sin z|\) and then sum the derivative
norm \(\int |X'|^2/L=1\). Jensen with the positive Gaussian
kernel consequently shows
\[
 \iint_{\Gamma^2}e^{-r|x-y|^2/(2\sigma^2)}\,d\mathcal H^1(x)d\mathcal H^1(y)
          \ge L^2e^{-x_0}I_0(x_0),\qquad
                   x_0=\frac{rL^2}{4\pi^2\sigma^2}.
\]
Test (FM2) with speed \(\exp[|x|^2/(2(1+r))]\) on the loop.
Each interaction factor now has constant arclength density
\(1/(2\pi)\) after conjugation. The local density is at most
\((2\pi)^{-1}e^{\beta R^2}a_{\max}\), with
\(a_{\max}=2r\phi(0)/\sigma\). Cancelling the constants
gives the necessary inequality
\[
       r^{-1/2} e^{-\beta R^2}
                   \sqrt{2\pi x_0}\,e^{-x_0}I_0(x_0)\le1 .
                                                               \tag{KC7}
\]
Before bounding the local gradient by \(a_{\max}\) and its
radius factor by \(e^{\beta R^2}\), the same calculation
in fact gives the weighted score-gradient restriction
\[
  \frac1L\int_\Gamma
          \frac{a(x)}{a_{\max}}e^{\beta|x|^2}\,d\mathcal H^1(x)
       \ge r^{-1/2}\sqrt{2\pi x_0}e^{-x_0}I_0(x_0).
\]
Thus a loop that extends beyond the enclosing radius still
has to pay the same arclength-averaged Gaussian weight and
normal score derivative. A pointwise exterior excursion
alone does not remove this integrated test.

For \(x\ge13/50\) the Bessel factor
\(F(x)=\sqrt{2\pi x}e^{-x}I_0(x)\) is strictly greater than
one. To see the global range, put \(b=I_1/I_0\) and
\(D=(\log F)'=1/(2x)-1+b\).
The Bessel derivative identities give
\(b'=1-b/x-b^2\) (they also follow directly by differentiating
the integrals and integrating by parts in the angle).
At any zero of \(D\) this is \(1/(4x^2)\), so
\(D'=-1/(4x^2)<0\). Since \(D>0\) for \(x\le1/2\),
\(F\) increases and can turn to decrease at most once.
The angular Bessel integral after \(\theta=u/\sqrt x\)
gives \(F(x)\to1\), by dominated convergence using
\(1-\cos\theta\ge2\theta^2/\pi^2\) on \([0,\pi]\).
Finally \(F(13/50)>1\) follows from
\(I_0(x)\ge1+x^2/4\) and the squared rational check below.
This proves the claimed strict bound for every finite
\(x\ge13/50\), and (KC7) is impossible for \(R\le R_*(r)\)
on this range.

If \(x_0<13/50\), the smallest enclosing disk of the loop
has radius at most \(L/4\). For a supporting diameter pair
this is the chord bound \(D\le L/2\). For three support
points on the enclosing circle, their consecutive central
angles sum to \(2\pi\) and are at most \(\pi\). Each chord
is at least \(2R_{\rm enclose}\) times its central angle
divided by \(\pi\), by concavity of sine. The full loop
length is at least the perimeter of that contact triangle
and hence at least \(4R_{\rm enclose}\). Therefore
\(rV_\omega/\sigma^2\le\pi^2 x_0/4<289/400\).
Also \(e^{-\beta R^2}\ge\sqrt r>r\) when \(R\le R_*(r)\).
The one-tag curvature bound (KC1) and
\(e^{-289/400}>2\phi(1)\) now contradict \(\mathcal K\ge2\pi\).
This exhausts every length. Finally
\(-\log r>2(1-r)/(1+r)\) for \(0<r<1\), by the integral or
series for the inverse hyperbolic tangent. Thus \(R_*(r)>\sqrt2\).

The pure-core/enclosing-spectator-shell consequence above
now holds up to this fixed physical radius whenever the
connecting interface is binary.

## Non-strict circles and a persistent minority

Suppose \(B_{R'}\) is binary in the sense that the third
label is not a winner in a neighborhood of its closed disk.
Take \(R'\le R_*(r)\). If one of the two labels \(j\) has an
inner strict win, then it has positive circular strict-winner
width at every larger radius up to \(R'\). Indeed a strict
winner is open. If one circle had no strict \(j\) point,
the connected \(j\) component containing the inner point
could not cross that circle. Its boundary is compact in
the closed disk. In the binary neighborhood every score
zero either separates the two actual labels or is a dormant
tie in an almost-everywhere pure ball. Dormant ties are
excluded by (FC5), whose squared radius is larger than
\(R_*^2(r)\). Every remaining boundary zero is regular
by (G20). Thus the compact boundary contains a closed
binary loop, contradicting (KC6). This also covers a
potential circle on which the adjusted pair score vanishes
identically. The strict third-score margin in (KC3)
supplies the closed-disk neighborhood for its stated
range. The conclusion is invariant under arbitrary
representatives on a null circle.

The at-most-one nondegenerate triple alternative has the
same consequence if the opposing label \(i\) wins strictly
at almost every angle on the chosen circle. Apply the
hypothesis on the closed disk, so a tangency on the bounding
circle cannot conceal an additional triple. The essential
open phase of \(j\) cannot cross a circle on which strict
\(i\) angles are dense. If its enclosed boundary arc meets
the unique triple, its other endpoint cannot be that same
triple, which has only one halfedge of that tag. Thus there
must be either another triple or a forbidden loop. An
injective nondegenerate common score chart on a neighborhood
of the closed disk gives precisely this alternative.
[Dormant ties and their exclusion radius](THREE_CELL_FIRST_CONTACT_VARIATIONS.md#point-transfers-at-a-dormant-interior-score-tie)

## A full logarithmic impurity charge and automatic pure core

Let \(.892\le r\le.944\), \(R=1/25\), and \(r_0=R/256\).
Suppose the closed disk \(B_R\) satisfies binary clearance,
or the at-most-one nondegenerate triple condition above.
If \(j\ne i\) has any strict win in \(B_{r_0}\), then
\[
  \int_{r_0}^R
       \bigl[(1-p_i(t))+5(1-p_i(2t))\bigr]\,\frac{dt}{t}
              \ >\ \log256-\frac{99}{20}\ >\ .59 .             \tag{KC8}
\]
Here \(p_i(t)\) is the circular width of the same majority label,
with physical radius \(t\). No pointwise majority or strict
impurity floor on the intermediate annulus is assumed.

Indeed every circle in \([r_0,R]\) has the opposing strict
minority in the binary case. With the one-triple condition
it suffices that none of those circles is almost everywhere
a strict \(i\) circle, by the preceding topological argument.
Hence \(p_i(t)<1\) for almost every such radius. In the
variable-companion reciprocal-gradient bound of (OG5), take
\(L=2,\ c=4/5\). Then \(K_*=5/2\) and its companion threshold
\(b_c\) is less than \(4/5\). Since \(p_i(t)<1\), the linked
radius indicator is bounded below by
\[
    1-(1-p_i(t))-5(1-p_i(2t)).
\]
To see this directly, failure of \(p_i(t)>0\) is bounded
by \(1-p_i(t)\), and failure of the companion majority
is bounded by \(5(1-p_i(2t))\). The (OG5) upper bound
on linked logarithmic measure is
\[
 \frac{20\pi r\phi(1)}3
      \exp\left[\left(\frac12+\frac{r}{1-r}\right)R^2\right]
    < 4.95
\]
on the full band. Subtracting from \(\log(R/r_0)\)
gives (KC8).
[Variable companion reciprocal-gradient bound](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md#circular-occupancy-with-variable-companions)

For example, \(p_i(t)\ge.99\) almost everywhere on
\([r_0,2R]\) makes the left side at most
\(.06\log256<.336\). Therefore the core \(B_{r_0}\)
must be exactly label \(i\) in the binary case. With the
single-triple chart the same conclusion follows by applying
the argument to whichever other label has a strict inner win.
Thus the test tolerates arbitrarily many exactly pure
subannuli. It rules out positive minority leakage into
the core whenever the one integrated width debit fits
the stated reserve. The binary or single-triple geometric
input is still required.

## A circular mean and angular variance cut on one candidate

Fix \(r\in[.892,.944]\), \(R=(17/20)\sigma\), and distinct
labels \(i,j,k\). Suppose
\[
                 \gamma_2(A_k\cap B_{3\sigma})\le\sigma^2/8 .
                                                               \tag{KC3}
\]
Alternatively use any certificate that \(k\) is absent as an
actual winner in \(B_R\). Let \(W=T_r(1_{A_i}-1_{A_j})\),
\(q(s)=\int W(s\theta)\,d\sigma_{\rm circ}(\theta)\), and let
\(\beta_0\le\beta_i-\beta_j\) be a lower price bound in the
same labeling. For example, on any measurable observation set
\(D\) with \(\gamma_2(A_j\cap D)>0\) the actual winner rule gives
\[
       \beta_0=
       \frac{\langle1_{A_j\cap D},W\rangle}
                    {\gamma_2(A_j\cap D)}\le \beta_i-\beta_j.
\]
Let \(I\subset(0,R]\) be an interval of observation radii and
assume \(i\) has positive mass at radii smaller than \(\inf I\).
For any probability law \(\eta\) on \(I\), a necessary inequality
is
\[
 \int_I\operatorname{Var}_{\theta}W(s\theta)\,d\eta(s)
       \ \ge\ \frac15\int_I(\beta_0-q(s))_+^{5/2}\,d\eta(s)
       \ \ge\ \frac15
             \left(\beta_0-\int_I q(s)\,d\eta(s)\right)_+^{5/2}.
                                                               \tag{KC4}
\]
The three score quantities are taken from the same
partition. \(\eta\) can be the Gaussian radial law conditioned on
the annulus, so the left side is a single local quadratic score
probe and the last mean is a single linear score probe.
Neither pointwise purity of the core nor a majority bound
for either label on the annulus is required.

To see (KC3)'s implication, the relative Mehler density has
pointwise upper bound \(\sigma^{-2}e^{|x|^2/2}\). For
\(|x|\le R\) the conditional source tail outside \(B_{3\sigma}\)
is at most \(e^{-(3-.85)^2/2}<1/10\). The maximal exponent
\(|x|^2/2\) is below \(.08\), so
\[
          U_k(x)\le e^{.08}/8+1/10<1/4 .
\]
An actual winning \(k\) has \(U_k\ge1/3+\beta_k>1/4\)
by the global centered quota-price estimate. Thus label
\(k\) cannot be an active winner there.
[Quota prices and the winner floor](THREE_CELL_SHORT_LENS_SOURCE_CORRIDORS.md#combining-curvature-and-source-occupancy)

For any \(s\in I\), if \(W(s\theta)-(\beta_i-\beta_j)\)
were strictly negative on its whole circle, that circle
would be in the strict region of \(j\). There is an \(i\) win
inside, with no third winner, so the binary part of the actual
boundary contains a closed regular loop inside \(B_s\).
The loop exclusion above makes this impossible. Hence
\(\sup_\theta W(s\theta)\ge\beta_i-\beta_j\) for every \(s\in I\).

Write \(\mu=(\beta_0-q(s))_+\). At a maximum of
\(W(s\theta)-q(s)\), the angular derivative is zero and
the value is at least \(\mu\). The angular Hessian bound is
\[
 \left|\partial_\theta^2 W(s\theta)\right|
 \le s\,\frac r\sigma\sqrt{\frac2\pi}
          +s^2\,\frac{4r^2\phi(1)}{\sigma^2}<1.27,
\]
using \(s\le.85\sigma,\ r\le.944,\ \phi(1)<.243\).
The global quota bound gives \(\beta_i-\beta_j\le1/4\), so
\(0\le\mu\le5/4\). For angular offsets
\(|t|\le\sqrt{2\mu/1.27}<\pi\), the Taylor lower bound on
\(W-q(s)\) is \(\mu-1.27t^2/2\), which is nonnegative.
Integrating the square gives
\[
  \operatorname{Var}_{\theta}W(s\theta)
     \ge \frac{8\sqrt2}{15\pi\sqrt{1.27}}\mu^{5/2}
     >\frac15\mu^{5/2}\qquad(\mu>0).
\]
The zero case is immediate. Integrate and apply Jensen to
obtain (KC4). The premise \(i\) has positive inner mass is
necessary to force the binary component. If (KC4) cannot
contradict the spatial score enclosure, the remaining debt is
genuine angular score variance or failure of third-label
clearing, which a radial mean probe alone cannot control.

There is a second, independent way to discharge third-label
clearance in (KC4) and (KC5). It suffices that \(B_R\) contain
at most one genuine triple junction and that it be a nondegenerate
one if present. Indeed a compact boundary component of label \(i\)
would either have a closed regular binary curve or meet that
junction. In the latter case follow an incident actual arc on
its fixed tag. At a regular point it continues on the same tag,
and a genuine junction is the only possible finite endpoint.
The boundary is confined to the open disk with a strict
losing shell, so the arc cannot escape. It cannot return on the
same tag to its starting junction, because a nondegenerate
junction has one halfedge of each tag. Thus it would need a
second junction. This contradicts the hypothesis. In particular
this argument applies whenever the shared score map
\(F=(U_i-U_j,U_i-U_k)\) is injective with nonzero Jacobian on
\(B_R\). A direct check is
\(\sup_{x\in B_R}\|G^{-1}DF(x)-I\|_{\rm op}<1\) for a fixed
invertible matrix \(G\); integrate along segments for
injectivity. The admissible observation radius can be
smaller than \((17/20)\sigma\). No triple-tie assumption is
needed at the center.

For larger physical observation radii \(R\le\sqrt2\), the
same proof applies whenever the third label is cleared on
the closed disk or the single-triple alternative holds
there. On \([.892,.944]\) the angular Hessian on
\(s\le\sqrt2\) is bounded by \(20\); the coefficient
\(8\sqrt2/(15\pi\sqrt{20})\) is greater than \(1/20\).
Thus the two bounds in (KC4) hold with \(1/20\) in
place of \(1/5\). The corresponding form of (KC5) simply
uses \(1/20\) in its scalar objective as well. The mass
clearance (KC3) is only for the smaller noise-scale disk;
the physical-radius version requires a separate observed
clearance or single-triple condition.

## A two-annulus test with one angular budget

If the pressure is not independently known, take disjoint
centered radial annuli \(D,B\), where \(B\) has radii in
\((0,R]\), an \(i\) win lies inside the inner radius of \(B\),
and \(D\) has positive \(j\) mass. Use normalized Gaussian
averages \(\mathbb E_D,\mathbb E_B\) and define
\[
 a=\mathbb E_D p_j>0,\quad P=\mathbb E_D[p_j(1-p_j)],\quad
 \Delta=\frac{\mathbb E_D[p_jq]}{a}-\mathbb E_Bq,\qquad
 V_D=\mathbb E_D(W-q)^2,\quad V_B=\mathbb E_B(W-q)^2 .
\]
The winner equation anchored on \(A_j\cap D\), followed by
Cauchy--Schwarz in the angular residue, gives
\[
   \beta_i-\beta_j
    \ge\frac{\mathbb E_D(p_jq)}{a}
                     -\frac{\sqrt P}{a}\sqrt{V_D}.
\]
Indeed \(\mathbb E_D[(1_{A_j}-p_j)^2]=P\), and the cross term
with \(W-q\) involves exactly this centered \(j\)-indicator.
No orientation restriction or shellwise choice of new prices is
involved. With third-label clearance as in (KC3), (KC4) gives
the necessary joint bound
\[
 \big\|(I-P_0)W\big\|_{L^2(\gamma_2)}^2
  \ge \inf_{z\ge0}\left\{
   \gamma_2(D)z^2+\frac{\gamma_2(B)}5
        \left(\Delta-\frac{\sqrt P}{a}z\right)_+^{5/2}
                    \right\}.                                  \tag{KC5}
\]
The two annuli can be replaced by any disjoint radial observation
sets satisfying the same conditions. The common angular score
energy must pay both the pressure uncertainty on \(D\) and the
angle variation on \(B\). The right side is a convex
one-variable function. If \(\Delta>0\) and \(P>0\),
its unique minimizer is between \(0\) and
\(\Delta a/\sqrt P\), and can be found by the derivative
\[
  2\gamma_2(D)z-\frac{\gamma_2(B)}2\frac{\sqrt P}{a}
         \left(\Delta-\frac{\sqrt P}{a}z\right)_+^{3/2}.
\]
Thus (KC5) is a conditional exclusion with a scalar replay
and no split into separate worst-case angular scores. The
condition on clearing and the lower bound on \(\Delta\) are
additional spatial obligations for the unclassified regions.

The proof cannot remove arbitrary two-junction lenses. When
a corner is a nearly closed cusp its turn accounts for almost
\(\pi\) without any regular curvature. Two such corners may
account for almost the full \(2\pi\); a purely regular-arc
reciprocal-gradient estimate then has no compulsory lower
bound left. A further argument would have to charge the
rival score geometry or the nonlocal interaction across
these corners. Nor does a pure central disk alone force a
compact binary enclosing loop: it may connect to an
unbounded arm or meet both other labels on its boundary.

[Exact margin replay](check_three_cell_curvature_short_interface_exclusion.py).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_curvature_short_interface_exclusion.py
~~~
