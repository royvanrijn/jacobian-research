# Curvature excludes short closed Gaussian interfaces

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
