# Exterior pair purity and graph propagation

Let \(A\) be a balanced planar Gaussian noise-stability
maximizer, \(9/10\le r<1\), and put \(h=\sqrt{1-r^2}\).
Let \(T\) be the aligned centered regular tripod. In the
reference ray coordinates \((s,t)\), write
\(\mathcal T_e=\{s>0,\ |t|\le\alpha s\}\).
Suppose \(A=T\) outside these three tubes on \(|x|\ge R/2\),
for \(R\ge20\) and \(\alpha\le1/10\).
At radius at least \(R/2\) a *foreign label* in tube \(e\)
is the one that is not incident to the reference ray.
We prove two effects.

* If the annulus \(R/2\le |x|\le R\) is free of foreign
  labels in the tubes, the same is true all the way to
  infinity, under the small-price and central repair
  conditions below.
* Once the tubes are binary, positive oriented normals in
  a bounded graph propagate to the entire exterior.
  More precisely, for a desired small slope \(\lambda>0\),
  it suffices to have \(\alpha\le\lambda/1000\) and the
  slope-\(\lambda\) oriented normal condition on the annulus
  \(2R\le |x|\le4R\). The central normals may be arbitrary.
  At sufficiently high \(r\), the exterior interfaces are
  binary graphs with slope at most \(\lambda\). At the
  confinement aperture \(1/17\), the same mechanism gives
  slope \(1/4\) from the annulus \(2R\le |x|\le8R\).

These results use exterior conical confinement and oriented
normals in a finite annulus. The aperture and the slope are
coupled by the transverse line comparison. Deriving these inputs
in the remaining correlation gap is open.

## Removing a foreign label by a remote balance repair (EG0)

Assume \(h\le10^{-3}\) and
\(\operatorname{osc}\beta\le10^{-4}h\) for the stationary
prices. Use two smooth fields supported on \(B_4\), of
supremum norms at most one and first derivative norms
at most 60, whose Gaussian volume derivative at \(A\)
has inverse norm at most \(2\cdot10^5\) on the centered
mass plane. These bounds are provided by the compact
volume repair used in
[(CF2)](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md#price-control-from-coarse-distance-alone)
under its localization hypothesis.

Fix one tube \(e\) incident to labels \(i,j\), and let \(k\)
be its foreign label. Put
\(C=A_k\cap\mathcal T_e\cap\{|x|>R\}\) and
\(m=\gamma_2(C)\).
For \(x\in C\), all the other \(k\)-label points are at
distance at least \(2R/5\) from \(rx\).
Indeed the compact portion in \(B_{R/2}\) has this
distance because \(r\ge9/10\). The stipulated annulus
contains no \(k\) in the same tube, and the rest of that
tube is in \(C\). Elsewhere outside \(B_{R/2}\), the
only possible \(k\)-points are in the reference
\(k\)-sector or the other tubes. Those directions
make angle greater than \(\pi/2\) with the direction of
\(x\), using \(\alpha\le1/10\).
Consequently
\[
           \langle1_C,T_r1_{A_k\setminus C}\rangle
                     \le m \exp[-(2R/5)^2/(2h^2)] .
\]

Recolor all of \(C\) to \(i\) or all to \(j\). For the
recoloring to \(i\) the exact unpriced stability gain is
\(2\langle1_C,T_r(1_{A_i}-1_{A_k\setminus C})\rangle\);
the two terms with both endpoints in \(C\) cancel.
Taking the larger of the two gains bounds it below by
\[
 m-\langle1_C,T_r1_C\rangle
                -3\langle1_C,T_r1_{A_k\setminus C}\rangle.
\]
The two-set Gaussian noise stability inequality bounds
the self-pairing by that of a halfspace of mass \(m\).
For \(m\le1/3\), write its threshold as
\(a=\Phi^{-1}(1-m)\ge2/5\).
For \(X\) in its first strip \([a,a+h]\) the conditional
probability of leaving the halfspace is at least
\(\Phi(-1)>1/20\).
The Gaussian mass of this strip is at least
\(m(1-e^{-ah})\ge hm/4\), by the shifted Gaussian
tail comparison. Thus \(m-\langle1_C,T_r1_C\rangle
\ge hm/100\).
The two-set inequality is the ordinary Borell comparison
used in [(ASR1)](THREE_CELL_AFFINE_SEPARATION_RIGIDITY.md#rearrangement-of-the-perpendicular-fibers).

For completeness, the balance repair costs \(O(hm^2)\)
beyond its first-order price, uniformly for an arbitrary
measurable actual maximizer. Use the additive maps
\(\varphi_t(x)=x+t_1V_1(x)+t_2V_2(x)\).
On \(|t|\le10^{-14}\), their Jacobians are within
\(10^{-10}\) of one. The mass-map Hessian norm is at
most \(10^6\): on the field supports one has
\(|\varphi_t(x)|\le5\), unit parameter derivatives of
\(\varphi_t\) at most two and of \(D\varphi_t\) at most
100. Differentiating the Gaussian density and the
two-by-two determinant twice bounds the scalar density
derivative by \(3\cdot10^4\phi_2(\varphi_t(x))\).
Its integral is at most \(6\cdot10^4\), since the
Jacobian is at least \(1/2\); the three components fit
the stated norm. The inverse bound at zero then gives
an exact prescribed mass change with
\(|t|\le 6\cdot10^5m\), for the requests
\(m(e_k-e_i)\) and \(m(e_k-e_j)\).
For instance solve by contraction using the linear
inverse, since its norm times the derivative
variation in this parameter ball is below \(1/100\).
The request fits in the ball since
\(m\le e^{-R^2/2}\le e^{-200}\).

To bound the stability Hessian, pull the disagreement
integral of \(\varphi_t(A)\) back to \(A\).
With midpoint \(m_0\) and normalized displacement \(u\),
a nonzero parameter derivative requires at least one
endpoint in \(B_4\), hence \(|m_0|\le4+h|u|/2\).
A unit parameter derivative moves the midpoint by at
most two and the normalized displacement by at most
\(100|u|\). A direct twice differentiation of the
Gaussian density and both Jacobians is bounded by
\(10^7(1+|u|^2)^2\) times the transformed Gaussian
density. For an explicit check the first and second
log-density derivatives are at most
\(250(1+|u|^2)\) and \(12000(1+|u|^2)\) in absolute
value. Each spatial Jacobian, its first derivative,
and its second derivative are bounded by 4, 400,
and \(2\cdot10^4\), respectively.
These bounds give the stated product bound.

Compare to \(r'=2r-1\) in the same midpoint and
normalized displacement coordinates. The displacement
variance at \(r'\) is twice the original variance,
and the midpoint exponent ratio costs at most
\(\exp(.03|m_0|^2)\) before the tiny chart shift.
On the derivative support the transformed density
is therefore at most \(100 e^{-|u|^2/5}\) times
the wider pair density. This also follows directly
from the bi-Lipschitz bound
\(|u_t-u|\le100|t||u|\) and
\(|m_t-m_0|\le2|t|\).
Since \((1+|u|^2)^2e^{-|u|^2/5}<100\), the stability
Hessian is at most \(10^{11}N_{r'}(A)\).
Splitting the rotation angle into two, and using
monotonicity of disagreement with the angle, gives
\(N_{r'}(A)\le2 N_r(A)\le2h\).
In particular a bound \(10^{13}h\) on the Hessian
suffices. The angled step inequality uses
\(\arccos(2r-1)\le2\arccos r\), and the last bound
uses maximality and the simplex ray crossing bound.

Apply this estimate to the price-adjusted functional
\(S_r-2\beta\cdot\mu\). Its first derivative at \(A\)
vanishes by stationarity. Its Hessian adds the bounded mass
second derivative times the small prices.
Thus the exact central repair costs at most
\(10^{27}hm^2\) beyond \(2\beta\cdot m(e_k-e_i)\)
or \(2\beta\cdot m(e_k-e_j)\) in unpriced stability.
The repair is applied first to \(A\).

Now perform the better recoloring after the central
repair. The gain formula changes by at most
\(4m\exp[-(2R/5)^2/(2h^2)]\), because the repair changes
labels only in \(B_4\), that far from every conditional
mean \(rx\) for \(x\in C\). The masses then agree with
those of \(A\) exactly. Combining all costs, the gain is
at least
\[
 hm/100-7m\exp[-(2R/5)^2/(2h^2)]
            -2(\operatorname{osc}\beta)m-10^{27}hm^2 .
\]
This is positive when \(m>0\), for the stated constants.
For example \(e^{-x}\le1/x\) bounds the tail term by
\(7h^2m/32\), and \(m\le e^{-200}\).
Maximality forces \(m=0\). The same proof applies to
each foreign label.

## Propagating the binary graph by translation sign flips

Assume the tubes are now binary for \(|x|\ge R/2\).
Fix a ray \(e\) with reference normal \(n\) into its upper
label and tangent \(u_e\) pointing out. For
\(0<\lambda\le1/10\), use the two fixed unit directions
\[
                 v_\pm=\frac{\lambda n\pm u_e}{\sqrt{1+\lambda^2}} .
\]
Assume that on the \(e\)-interface in \(2R\le |x|\le4R\)
both projections \(v_\pm\cdot N_e\) are nonnegative,
with consistent orientation of \(N_e\) into the same
upper label. Suppose \(\alpha\le\lambda/1000\).
The following argument is for either \(v=v_\pm\).

For \(x=su_e+tn\) in the exterior tube with
\(|x|\ge4R\), consider lines parallel to \(v\) whose
perpendicular projections are within \(h\) of that of
\(rx\). On each such line, start at its nearest point
to \(rx\) and move in both directions a distance
\(10(\alpha s+h)/\lambda\).
If \(h\le\lambda R/1000\), these segments remain
outside \(B_{R/2}\), and their endpoints lie beyond
opposite sides of the binary tube in the respective
pure labels. Their total distance from \(rx\) is
at most \(s/20\): here \(s\ge3.9R\) and the normal
component of \(v\) is at least \(\lambda/2\).
The cone aperture and the small line shift leave
a strict normal margin at each endpoint.
Thus almost every such line has at least one
positive \(v\)-crossing of the \(e\)-interface on this
segment. This is the one-dimensional jump count
between opposite pure endpoints, using coarea on the
regular pair interfaces. The exceptional projections
of singular points or tangencies have measure zero.

The Gaussian surface measure with Mehler weight can
be viewed as the conditional Euclidean density times
arclength:
\(M_r(x,y)\,d\nu_e(y)=\phi_{hI_2}(y-rx)\,d\mathcal H^1(y)\).
Coarea in the direction perpendicular to \(v\) now gives
\[
 U_+(x):=\int_{\Sigma_e}
          M_r(x,y)(v\cdot N_e(y))_+\,d\nu_e(y)
       \ge \frac1{\pi h}\exp[-s^2/(800h^2)] .
\]

There is a uniform projected-density upper bound
for the other tags. Every point of another tag is at
distance at least \(s/2\) from \(rx\).
Outside the compact core the other tags are in their
own tubes, whose directions make an obtuse angle
with \(x\); in the compact core use \(|y|\le R/2\)
and \(s\ge3.9R\).
For the projection count, on any line
\(y=a v^\perp+t v\) an adjusted pair contrast is
entire in \(t\), and satisfies
\(|F_a(z)|\le2e^{r^2(\operatorname{Im}z)^2/(2h^2)}\).
Each of the two other tags includes the spectator of
tube \(e\).
On one end of the line, take a real test point with
\(|t|=100(1+R+|a|)\) in the direction near \(-u_e\).
It is deep in that spectator's reference sector,
outside all tubes. Its conditional source ball of
radius one fourth of its conditional-center norm is
still there. The pure exterior and the small prices
give \(|F_a(t)|\ge1/4\) for both other tags.
Jensen's disk zero bound about this point, on a
disk containing the real segment \([-L,L]\) and its
double disk for the supremum, gives at most
\(C(1+R+|a|+L)^2/h^2\) zeros there.
The growth bound follows by taking the absolute
value in the Gaussian convolution at a complex
normal coordinate. This count includes all regular
crossings on that segment. For tag \(e\) itself, the
other end of the line has direction tilted by
\(\arctan\lambda\) from the ray and is in one of its
two deep adjacent phases. Taking the test distance
\(1000(1+R+|a|)/\lambda\) similarly gives a polynomial
projected count, with a \(\lambda\)-dependent constant.
This also justifies conditional integration by parts
over the full noncompact boundaries below.

By coarea, the \(|v\cdot N|\)-weighted arclength of
either other tag in a ball of radius \(B\) is at most
\(C(1+R+B)^3/h^2\).
Sum the conditional Gaussian on distance annuli
\([s/2+j,s/2+j+1]\) about \(rx\), \(j\ge0\), to get
\[
 U_{\rm other}(x):=
    \sum_{f\ne e}\int_{\Sigma_f}
       M_r(x,y)|v\cdot N_f(y)|\,d\nu_f(y)
       \le C h^{-4}(1+s)^3 e^{-s^2/(8h^2)} .
\]
The factor involving \(R\) in the projected count is absorbed since \(s\ge3.9R\).
Define \(U_{\rm core}(x)\) with the same conditional kernel
but integrate \(|v\cdot N_e|\) over the part of tag \(e\)
in \(B_{2R}\). Its points have distance at least
\(r|x|-2R\ge (2/5)s\) from \(rx\) for \(|x|\ge4R\).
The same-tag projected count and the same summation give
\[
 U_{\rm core}(x)\le C_\lambda h^{-4}(1+s)^3
                                        e^{-2s^2/(25h^2)}.
\]
The two error bounds together give
\(U_{\rm other}(x)+2U_{\rm core}(x)<2U_+(x)\)
uniformly on \(s\ge3.9R\) for sufficiently small \(h\)
depending on \(\lambda,R\).

Let \(q=v\cdot N\) on all tagged interfaces.
## Stability sign test (EG1)

The actual-maximizer translation identities give
\(Q^{(1)}(q)=0\) for the nonnegative form
\[
 Q^{(1)}(f)=\int a f^2\,d\nu
        -r\iint M_r(x,y)(d_{e(x)}\cdot d_{e(y)})
                                   f(x)f(y)\,d\nu(x)d\nu(y).
\]
Use the identities and form domain from
[(G1)–(G3)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md).
Flip the sign of \(q\) on its negative part \(D\)
in tag \(e\) outside \(B_{4R}\).
All unflipped negative points of that tag are in \(B_{2R}\)
up to a null set by the annular normal condition. The local part of \(Q^{(1)}\) is
unchanged. The change in its kernel pairing is
\[
 4\int_D |q(x)|
    \int_{\Sigma\setminus D}
       M_r(x,y)(d_e\cdot d_{e(y)})q(y)\,d\nu(y)\,d\nu(x).
\]
The inner expression is at least
\(2U_+(x)-U_{\rm other}(x)-2U_{\rm core}(x)>0\).
The same-tag and cross-tag integrals are finite
by the single-tag form bound and the translation
identities; one may first truncate the flip and
pass in the \(L^2(a\,d\nu)\) form domain.
Therefore nonnegativity forces \(D\) to be null.

Apply this to both directions \(v_\pm\).
It yields the two-sided normal cone
\(|N_e\cdot u_e|\le\lambda N_e\cdot n\).
The same current domination also gives strict
positivity of the adjusted upper-minus-lower
contrast derivative in each \(v_\pm\) at every
point of the exterior tube with \(s\ge4R\).
Indeed its derivative is \(r\) times the signed
surface pairing, which is positive by the same bound
\(2U_+-U_{\rm other}-2U_{\rm core}>0\). Adding both directions gives
a strictly positive normal derivative. Thus
each vertical segment between the opposite pure
sides has exactly one active zero. Its analytic
implicit graph has slope at most \(\lambda\),
using the two directional derivative signs.

If the bounded chart extends past the start of
these exterior graphs, the overlap identifies
the outgoing branches. The graph in \(s\) is
also a graph over the physical distance from a
small apex \(p\): its radial numerator
\((s-p\cdot u_e)+(g(s)-p\cdot n)g'(s)\)
is strictly positive in this exterior.
The resulting angular slope is bounded by
\(C(\lambda+\alpha+|p|/R)\) by the polar derivative
formula. Thus a bounded coarse chart can supply the complete
radial tail using only the conical support and the
annular orientation conditions.

## The existing confinement aperture (EG2)

Take \(\alpha=1/17\), \(\lambda=1/4\), \(r\ge99/100\),
and retain \(h\le10^{-3}\) from the first part. Suppose
the binary pair interfaces satisfy the slope-\(\lambda\)
normal condition in \(2R\le |x|\le8R\).
The sign test then gives graphs of slope at most \(1/4\)
in the far exterior. The proof uses the following changes
in the lengths and distances.

At a point \(x=su_e+tn\) with \(|x|\ge8R\) in its tube,
\(s>7.9R\). On lines parallel to either test direction within
projected distance \(h\) of \(rx\), use the half-length
\[
 L=\frac{\sqrt{1+\lambda^2}}{\lambda-\alpha}
                  \big(2\alpha r s+(2+\alpha)h\big).
\]
Their two endpoints leave opposite sides of the tube.
Indeed their starting normal coordinates have absolute value
at most \(r\alpha s+h\), and their starting longitudinal
coordinates are at most \(rs+h\). The normal gain after
charging the changing tube width along the line is
\(L(\lambda-\alpha)/\sqrt{1+\lambda^2}\).
Here \(L+h<.66s\), using \(s>7.9R\), \(R\ge20\),
\(\sqrt{1+\lambda^2}<1.04\) and \(\lambda-\alpha>.19\).
The segments remain in the binary neighborhood of this
ray. Their longitudinal coordinates exceed \(.33s\),
and their normal coordinates have absolute value below
\(.23s\), so they avoid the two other tubes and the
compact core. Coarea now gives
\(U_+(x)\ge (\pi h)^{-1}e^{-(.66s)^2/(2h^2)}\).

The other tags are at distance at least \(.9s\) from \(rx\),
using the obtuse cone angles and the compact radius \(R/2\).
A negative point in tag \(e\) that remains unflipped
is in \(B_{2R}\), hence at distance at least
\((r-1/4)|x|>.7s\). The projected-density bounds give
upper bounds of order \(h^{-4}(1+s)^3e^{-(.7s)^2/(2h^2)}\)
for their total adverse current. This is less than
\(2U_+(x)\) for small enough \(h\), uniformly in \(s\).
The sign-flip and contrast derivative arguments from
(EG1) now apply with the cutoff \(8R\).

On the resulting graphs the angle about an apex \(p\)
with \(|p|\le1/100\) has absolute value below \(3/50\).
Use \(|g(s)|\le s/17\) in
\(\arctan((|g(s)|+|p|)/(s-|p|))\), for \(s\ge8R\).
The angular radial slope is the tangent of the difference
between the graph tangent and the radial direction,
so it is bounded by
\[
 \frac{1/4+\tan(3/50)}{1-\tan(3/50)/4}<8/25.
\]
Thus tails from the \(1/17\)-aperture confinement meet
the numerical tolerances in the
[compact-extra-interface comparison](THREE_CELL_RIGHT_CONTACT_EXTRA_INTERFACES.md).
If three matching tagged arms have those tolerances
from a common small apex out to the overlap with the
exterior graphs, the right-contact comparison excludes
the candidate even with extra interfaces in the compact
region. Establishing these bounded arms for arbitrary
maximizers is still required.
